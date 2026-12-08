"""Freeze shared pathway reference and export original assay tables."""
import sys,json,io,re,hashlib
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
from paths import RUNTIME as WORK
sys.path.insert(0,str(WORK/'python_baselines'))
from mummichog.JSON_metabolicModels import metabolicModels

def read_mwtab(path):
 lines=path.read_text(encoding='utf-8-sig').splitlines()
 a=lines.index('MS_METABOLITE_DATA_START');b=lines.index('MS_METABOLITE_DATA_END')
 # The second row contains sample-factor descriptions, not an abundance observation.
 matrix=pd.read_csv(io.StringIO('\n'.join([lines[a+1]]+lines[a+3:b])),sep='\t',index_col=0)
 a=lines.index('METABOLITES_START');b=lines.index('METABOLITES_END')
 annotation=pd.read_csv(io.StringIO('\n'.join(lines[a+1:b])),sep='\t')
 metadata=[]
 for line in lines:
  if line.startswith('SUBJECT_SAMPLE_FACTORS'):
   parts=line.split('\t')
   if len(parts)<4:continue
   record={'subject':parts[1],'sample_id':parts[2]}
   for item in parts[3].split('|'):
    if ':' in item:
     k,v=item.split(':',1);record[k.strip()]=v.strip()
   if len(parts)>4:
    for item in parts[4].split(';'):
     if '=' in item:
      k,v=item.split('=',1);record[k.strip()]=v.strip()
   metadata.append(record)
 return matrix,annotation,pd.DataFrame(metadata)

def main():
 ref=ROOT/'data/reference';ref.mkdir(exist_ok=True)
 model=metabolicModels['human_model_mfn']
 (ref/'human_mfn.json').write_text(json.dumps(model),encoding='utf-8')
 pathways=[]
 for p in model['metabolic_pathways']:
  for m in p['cpds']:pathways.append(dict(pathway=p['name'],metabolite=m))
 pd.DataFrame(pathways).drop_duplicates().to_csv(ref/'pathways.csv',index=False)
 compounds=pd.DataFrame([dict(metabolite=m,**{k:v for k,v in c.items() if k!='adducts'}) for m,c in model['Compounds'].items()])
 compounds.to_csv(ref/'compounds.csv',index=False)
 for assay in ['ST001637_AN002675','ST001637_AN002676','ST001849_AN002993']:
  x,ann,md=read_mwtab(ROOT/'data/public'/f'{assay}.txt')
  out=ROOT/'data'/assay;out.mkdir(exist_ok=True)
  x.T.to_csv(out/'matrix.csv');ann.to_csv(out/'annotation.csv',index=False);md.to_csv(out/'metadata.csv',index=False)
  print(assay,x.shape,ann.shape,len(md))
 # Match author COVID sample labels to Workbench metadata exactly.
 md=pd.read_csv(ROOT/'data/ST001849_AN002993/metadata.csv').set_index('sample_id')
 ad=ROOT/'data/author/covid'
 am=pd.read_csv(ad/'metadata.csv')
 samplekeys=am.sample_id.str.replace(r'_polar_pos\.mzML$','',regex=True)
 enrich=md.loc[samplekeys].reset_index(drop=True)
 am['batch']=enrich['batch'].to_numpy()
 am['sex']=enrich['Sex'].to_numpy()
 am['age']=pd.to_numeric(enrich['Age'],errors='coerce').to_numpy()
 am['stratum']=am.batch.astype(str)+'_'+am.sex.astype(str)
 # Verify the author's ICU labels against official metadata.
 official=(enrich['Admitted to the ICU']=='Yes').astype(int).to_numpy()
 assert np.array_equal(am.condition.to_numpy(),official)
 am.to_csv(ad/'metadata.csv',index=False)
 print('Shared pathways',len(set(p['pathway'] for p in pathways)))

if __name__=='__main__':main()
