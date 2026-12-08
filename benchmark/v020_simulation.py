"""Global-null calibration and old/coherent envelope power on identical draws."""
import json,time,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from metabobound import IonAssignmentModel
from metabobound.core import feature_scores,permute_labels,holm

def main():
 rng=np.random.default_rng(20261203);records=[];summary=[];start=time.perf_counter();B=999
 paths={f'P{k}':{f'm{i}' for i in range(6*k,6*(k+1))} for k in range(4)}
 for ambiguity in [0.,.5]:
  for effect in [0.,.6,1.2]:
   reps=1000 if effect==0 else 200
   nfalse,nfalseold,power,powerold,poweroracle=[],[],[],[],[]
   for rep in range(reps):
    x=rng.normal(size=(32,24))+.4*rng.normal(size=(32,1));y=np.array([0]*16+[1]*16)
    x[y==1,:6]+=effect
    c={f'g{i}':[f'm{i}'] for i in range(24)}
    for i in rng.choice(24,int(24*ambiguity),replace=False):c[f'g{i}']+=[f'm{rng.integers(24)}',f'decoy{i}']
    model=IonAssignmentModel(c,normalize_multiplicity=True)
    s0=feature_scores(x,y)
    perm=np.array([feature_scores(x,permute_labels(y,rng)) for _ in range(B)])
    l0,u0=model.extrema_many(s0,paths);ls,us=model.extrema_many(perm,paths)
    ld,ud=model.extrema_many(perm-s0,paths)
    pnew=(1+(ud>=-1e-10).sum(0))/(B+1);pold=(1+(us>=l0-1e-10).sum(0))/(B+1)
    plow=(1+(ld>=0).sum(0))/(B+1)
    oracleweights=np.zeros((24,4))
    for i in range(24):oracleweights[i,i//6]=1/model.reference_degrees[f'm{i}']/6
    true0=s0@oracleweights;trueperm=perm@oracleweights
    poracle=(1+((perm-s0)@oracleweights>=-1e-10).sum(0))/(B+1)
    anew=np.array(holm(pnew));aold=np.array(holm(pold));aoracle=np.array(holm(poracle))
    nullidx=np.arange(4) if effect==0 else np.arange(1,4)
    nfalse.append(bool((anew[nullidx]<=.05).any()));nfalseold.append(bool((aold[nullidx]<=.05).any()))
    if effect>0:power.append(anew[0]<=.05);powerold.append(aold[0]<=.05);poweroracle.append(aoracle[0]<=.05)
    for k in range(4):records.append(dict(ambiguity=ambiguity,effect=effect,replicate=rep,pathway=f'P{k}',
     p_coherent=pnew[k],p_separate=pold[k],p_oracle=poracle[k],holm_coherent=anew[k],holm_separate=aold[k],
     score_covered=bool(l0[k]-1e-9<=true0[k]<=u0[k]+1e-9),p_covered=bool(plow[k]<=poracle[k]<=pnew[k]),
     tightened=bool(pnew[k]<=pold[k])))
   ci=binomtest(sum(nfalse),reps).proportion_ci()
   item=dict(ambiguity=ambiguity,effect=effect,reps=reps,fwer=np.mean(nfalse),fwer_separate=np.mean(nfalseold),
             fwer_ci=[ci.low,ci.high],power=np.mean(power) if power else None,
             power_separate=np.mean(powerold) if power else None,power_oracle=np.mean(poweroracle) if power else None)
   summary.append(item);print(json.dumps(item),flush=True)
 out=Path('results/simulation_v020');out.mkdir(exist_ok=True)
 df=pd.DataFrame(records);df.to_csv(out/'replicates.csv',index=False)
 (out/'summary.json').write_text(json.dumps(dict(seed=20261203,permutations=B,seconds=time.perf_counter()-start,
   core_sha256=hashlib.sha256(Path('metabobound/core.py').read_bytes()).hexdigest(),
   scenarios=summary,score_coverage=float(df.score_covered.mean()),p_coverage=float(df.p_covered.mean()),
   hierarchy_fraction=float(df.tightened.mean())),indent=2),encoding='utf-8')

if __name__=='__main__':main()
