import argparse,json,time,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import ttest_ind
from metabobound import IonAssignmentModel,pathway_test

ROOT=Path(__file__).resolve().parents[1]

def load(tag):
 folder=ROOT/'data'/('author/'+tag if tag in ['covid','hippocampus','thalamus'] else tag)
 x=pd.read_csv(folder/'matrix.csv',index_col=0)
 md=pd.read_csv(folder/'metadata.csv').set_index('sample_id').loc[x.index]
 candidates=pd.read_csv(folder/'candidates.csv')
 if tag in ['hippocampus','thalamus']:x=np.log1p(x)
 keep=x.columns[(x.var(axis=0)>1e-14).to_numpy()]
 x=x.loc[:,keep]
 candidates=candidates[candidates.group.isin(keep)]
 cmap=candidates.groupby('group').metabolite.apply(list).to_dict()
 cmap={g:cmap[g] for g in x.columns}
 model=IonAssignmentModel(cmap,normalize_multiplicity=True)
 ref=pd.read_csv(ROOT/'data/reference/pathways.csv')
 paths=ref.groupby('pathway').metabolite.apply(set).to_dict()
 paths={p:ms for p,ms in paths.items() if sum(bool(set(cs)&ms) for cs in cmap.values())>=3}
 ref[ref.pathway.isin(paths)].to_csv(folder/'pathways.csv',index=False)
 return folder,x,md,model,paths

def run(tag,permutations=4999,seed=42):
 folder,x,md,model,paths=load(tag)
 strata=md.stratum.to_numpy() if 'stratum' in md else md.sex.to_numpy() if 'sex' in md else None
 t,p=ttest_ind(x.loc[md.condition==1],x.loc[md.condition==0],equal_var=False,axis=0)
 feats=pd.read_csv(folder/'features.csv').set_index('feature').loc[x.columns]
 feats['p.value']=p;feats['statistic']=t
 feats.reset_index().to_csv(folder/'feature_statistics.csv',index=False)
 out=ROOT/'results/real'/tag;out.mkdir(parents=True,exist_ok=True)
 started=time.perf_counter()
 rows,witnesses=pathway_test(model,x.to_numpy(),md.condition.to_numpy(),paths,
                             permutations=permutations,seed=seed,strata=strata)
 pd.DataFrame(rows).to_csv(out/'pathways.csv',index=False)
 (out/'witnesses.json').write_text(json.dumps(witnesses,indent=2),encoding='utf-8')
 summary=dict(dataset=tag,samples=len(x),features=x.shape[1],candidate_edges=int(model.allowed.sum()),
     candidate_metabolites=len(model.metabolites),pathways=len(paths),permutations=permutations,
     robust_rejections=sum(r['p_upper_holm']<=.05 for r in rows),
     tightened_paths=sum(r['p_upper']<r['p_upper_separate']-1e-12 for r in rows),
     median_p_reduction=float(np.median([r['p_upper_separate']-r['p_upper'] for r in rows])),
     max_p_reduction=float(max(r['p_upper_separate']-r['p_upper'] for r in rows)),
     seconds=time.perf_counter()-started,seed=seed,permutation_strata=sorted(set(strata)) if strata is not None else None,
     core_sha256=hashlib.sha256((ROOT/'metabobound/core.py').read_bytes()).hexdigest())
 (out/'summary.json').write_text(json.dumps(summary,indent=2),encoding='utf-8')
 print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('tags',nargs='+');ap.add_argument('--permutations',type=int,default=4999)
 a=ap.parse_args()
 for tag in a.tags:run(tag,a.permutations)
