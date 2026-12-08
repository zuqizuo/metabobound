"""Construct an auditable standard-supported, chemically mapped LC-MS panel.

Name cross-references are retained as explicit sets, including unresolved
stereochemistry. No synonym match is represented as a new spectral ID.
"""
import re,json,argparse
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[1]

def normalize(s):
 s=str(s).lower().strip()
 s=re.sub(r'^(l|d)[- ]','',s)
 return re.sub('[^a-z0-9]','',s)

ALIASES={
 'gamma-Aminobutyric Acid (GABA)':'4-Aminobutanoate',
 'Glutathione (reduced)':'Reduced glutathione',
 'o-Phosphocolamine':'Ethanolamine phosphate',
 'TMAO':'Trimethylamine N-oxide',
 'UMP':"Uridine 5'-monophosphate",
 'S-Adenosyl-homocysteine':'S-Adenosyl-L-homocysteine',
 'S-Adenosyl-methionine':'S-Adenosyl-L-methionine',
 '4-Imidazoleacrylic acid':'Urocanate',
 '1-Methylnicotinamide':'N1-Methylnicotinamide',
}

def main(ppm=5,suffix=''):
 compounds=pd.read_csv(ROOT/'data/reference/compounds.csv')
 names={}
 for r in compounds.itertuples():
  for alias in str(r.name).split(';'):
   names.setdefault(normalize(alias),set()).add(r.metabolite)
 mass=compounds.set_index('metabolite').mw.to_dict()
 structural={}
 structurefile=ROOT/'data/reference/structure_crosswalk.csv'
 if structurefile.exists():
  audit=pd.read_csv(structurefile,dtype=str).fillna('')
  structural={(r.assay,r.name):set(r.kegg_via_hmdb.split(';'))-{''} for r in audit.itertuples()}
 allrecords=[]
 for assay,mode in [('ST001637_AN002675','pos'),('ST001637_AN002676','neg')]:
  ann=pd.read_csv(ROOT/'data'/assay/'annotation.csv')
  ann=ann[ann['MSI level']=='authentic standard mzrt, MS/MS matching']
  x=pd.read_csv(ROOT/'data'/assay/'matrix.csv',index_col=0)
  samples=[s for s in x.index if re.match(r'^(AD|EA)_[FM][1-8]_HC$',s)]
  assert len(samples)==32
  candidates=[];gold=[];features=[];kept=[]
  for _,r in ann.iterrows():
   name=r.metabolite_name
   aliases=names.get(normalize(ALIASES.get(name,name)),set())
   adducts=str(r['Adduct type']).split('_')
   mzs=str(r['quantitated m/z avg']).split('_')
   # A single quantified column may aggregate multiple ions; choose its first
   # documented ion only to build a mass-based candidate set, flag in crosswalk.
   try:mz=float(mzs[0])
   except ValueError:continue
   ion=adducts[0]
   neutral=None
   if ion=='[M+H]+':neutral=mz-1.0072764666
   elif ion=='[M-H]-':neutral=mz+1.0072764666
   elif ion=='[M+Na]+':neutral=mz-22.989218
   elif ion=='[Cat]+':neutral=mz+.00054858
   elif ion=='[2M+H]+':neutral=(mz-1.0072764666)/2
   elif ion=='[M+H-NH3]+':neutral=mz-1.0072764666+17.0265491
   elif ion=='[M+H-H2O]+':neutral=mz-1.0072764666+18.0105647
   if neutral is None:
    allrecords.append(dict(assay=assay,ppm=ppm,name=name,source_pubchem=str(r['Pubchem CID']),
      source_inchikey=str(r['INCHIKEY']),adduct=ion,mz=mz,neutral_mass=np.nan,
      reference_name_ids=';'.join(sorted(aliases)),candidate_ids='',reference_ids_in_candidates='',
      retained=False,multi_ion_column=len(adducts)>1,reason='unsupported_adduct'))
    continue
   matched=compounds[(abs(compounds.mw-neutral)/neutral<=ppm*1e-6)&(compounds.mw>0)].metabolite.tolist()
   truth=sorted(aliases & set(matched))
   evidence='name_only_unverified'
   excluded_structure=False
   verified=structural.get((assay,name),set())
   # Preserve the frozen initial name+mass eligibility rule, then audit it.
   # A positive exact-structure contradiction overrides a synonym match.
   if truth and verified:
    truth=sorted(set(truth)&verified)
    evidence='exact_key_to_HMDB_to_KEGG'
    excluded_structure=not bool(truth)
   record=dict(assay=assay,ppm=ppm,name=name,source_pubchem=str(r['Pubchem CID']),source_inchikey=str(r['INCHIKEY']),
               adduct=ion,mz=mz,neutral_mass=neutral,reference_name_ids=';'.join(sorted(aliases)),
               candidate_ids=';'.join(matched),reference_ids_in_candidates=';'.join(truth),
               retained=bool(truth),multi_ion_column=len(adducts)>1,
               truth_evidence=evidence,
               reason='structure_conflict' if excluded_structure else 'retained' if truth else 'no_reference_synonym' if not aliases else 'reference_not_in_mass_candidates')
   allrecords.append(record)
   if not truth:continue
   kept.append(name)
   candidates.extend(dict(group=name,metabolite=m) for m in matched)
   gold.extend(dict(group=name,metabolite=m,evidence=evidence) for m in truth)
   rtcol=next(c for c in ann.columns if 'retention' in c.lower())
   features.append(dict(feature=name,mz=mz,rt=float(str(r[rtcol]).split('_')[0])*60,mode=mode))
  out=ROOT/'data'/('standards_'+mode+suffix);out.mkdir(exist_ok=True)
  values=x.loc[samples,kept].apply(pd.to_numeric,errors='coerce')
  assert values.notna().all().all() and (values>=0).all().all()
  np.log1p(values).to_csv(out/'matrix.csv')
  pd.DataFrame(dict(sample_id=samples,condition=[int(s.startswith('EA')) for s in samples],
                    sex=[s.split('_')[1][0] for s in samples])).to_csv(out/'metadata.csv',index=False)
  pd.DataFrame(candidates).to_csv(out/'candidates.csv',index=False)
  pd.DataFrame(gold).to_csv(out/'reference_identities.csv',index=False)
  pd.DataFrame(features).to_csv(out/'features.csv',index=False)
  print(assay,'strict standards',len(ann),'retained',len(kept),'candidates',len(candidates),flush=True)
 pd.DataFrame(allrecords).to_csv(ROOT/'data/reference'/('standard_crosswalk'+suffix+'.csv'),index=False)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--ppm',type=float,default=5);ap.add_argument('--suffix',default='')
 a=ap.parse_args();main(a.ppm,a.suffix)
