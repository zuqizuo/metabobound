"""Use unmodified mummichog 2.7.0 pathway engine, without report/module overhead."""
import sys,random,json,time,contextlib
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]
from paths import RUNTIME
sys.path.insert(0,str(RUNTIME/'python_baselines'))
from mummichog.get_user_data import InputUserData,dispatcher,DataMeetModel
from mummichog.models import metabolicNetwork
from mummichog.JSON_metabolicModels import metabolicModels
from mummichog.functional_analysis import PathwayAnalysis

def run(tag,mode,permutations=4999):
 folder=ROOT/'data'/('author/'+tag if tag in ['covid','hippocampus','thalamus'] else tag)
 stats=pd.read_csv(folder/'feature_statistics.csv')
 stats=stats[stats['mode']==mode]
 out=ROOT/'results/baselines/mummichog'/tag/mode;out.mkdir(parents=True,exist_ok=True)
 # Native parser expects m/z, retention time, p-value, statistic in this order.
 stats[['mz','rt','p.value','statistic']].to_csv(out/'input.tsv',sep='\t',index=False)
 random.seed(42);np.random.seed(42)
 sys.argv=['mummichog','-f',str(out/'input.tsv'),'-o',str(out/'native_output'),
           '-n','human_mfn','-m','pos_default' if mode=='pos' else 'negative',
           '-u','5','-p',str(permutations),'-c','0.05','-d','no']
 start=time.perf_counter()
 with (out/'engine.log').open('w',encoding='utf-8') as log,contextlib.redirect_stdout(log):
  opts=dispatcher();data=InputUserData(opts)
  model=metabolicNetwork(metabolicModels['human_model_mfn'])
  model.update_Compounds_adducts(mode=data.paradict['mode'])
  mixed=DataMeetModel(model,data)
  pa=PathwayAnalysis(mixed.model.metabolic_pathways,mixed);pa.cpd_enrich_test()
  result=[dict(pathway=p.name,p_value=float(p.adjusted_p),fisher_p=float(p.p_FET),
               mapped_empirical_compounds=len(p.EmpiricalCompounds)) for p in pa.resultListOfPathways]
 pd.DataFrame(result).to_csv(out/'pathways.csv',index=False)
 (out/'run.json').write_text(json.dumps(dict(version='2.7.0',dataset=tag,mode=mode,
     permutations=permutations,seed=42,seconds=time.perf_counter()-start,
     features=len(stats),pathways=len(result),engine='Unmodified official pathway engine; native mass matching',
     model='human_model_mfn',ppm=5,feature_cutoff=.05,gamma_fit=False),indent=2),encoding='utf-8')
 print(tag,mode,len(result),'done',flush=True)

if __name__=='__main__':
 tags=sys.argv[1:] or ['standards_pos','standards_neg']
 for tag in tags:
  for mode in (['pos'] if tag=='standards_pos' else ['neg'] if tag=='standards_neg' else ['pos','neg']):run(tag,mode)
