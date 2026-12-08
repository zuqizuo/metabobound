"""Reproducible synthetic calibration study. Not a comparison to published tools."""
import argparse
import json
import time
import hashlib
import platform
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binomtest
from metabobound.core import AssignmentModel, pathway_test, feature_scores, permute_labels, holm


def run(replicates=30, permutations=199, seed=20261202):
    rng=np.random.default_rng(seed)
    records=[]
    start=time.perf_counter()
    n,p=32,24
    pathways={f"P{k}":[f"m{i}" for i in range(k*6,(k+1)*6)] for k in range(4)}
    for ambiguity in [0.,.5]:
        for effect in [0.,.6,1.2]:
            for rep in range(replicates):
                # Correlated features and balanced independently sampled subjects.
                x=rng.normal(size=(n,p))+.4*rng.normal(size=(n,1))
                y=np.array([0]*(n//2)+[1]*(n//2))
                x[y==1,:6]+=effect
                candidates={f"g{i}":[f"m{i}"] for i in range(p)}
                for i in rng.choice(p,int(p*ambiguity),replace=False):
                    candidates[f"g{i}"].append(f"m{int(rng.integers(p))}")
                    candidates[f"g{i}"].append(f"decoy{i}")
                model=AssignmentModel(candidates)
                run_seed=int(rng.integers(2**31))
                rows,_=pathway_test(model,x,y,pathways,permutations,run_seed)
                truth_scores=feature_scores(x,y)
                truth_obs=[sum(truth_scores[k*6:(k+1)*6])/6 for k in range(4)]
                counts=np.zeros(4,int)
                perm_rng=np.random.default_rng(run_seed)
                for _ in range(permutations):
                    scores=feature_scores(x,permute_labels(y,perm_rng))
                    for k in range(4):
                        counts[k]+=sum(scores[k*6:(k+1)*6])/6 >= truth_obs[k]-1e-10*max(1.,truth_obs[k])
                oracle_p=(1+counts)/(permutations+1)
                oracle_adjusted=holm(oracle_p)
                for k,row in enumerate(rows):
                    records.append(dict(ambiguity=ambiguity,effect=effect,replicate=rep,
                        **row,oracle_p=float(oracle_p[k]),oracle_holm=oracle_adjusted[k],
                        coverage=(row["score_lower"]-1e-9<=truth_obs[k]<=row["score_upper"]+1e-9),
                        p_coverage=(row["p_lower"]<=oracle_p[k]<=row["p_upper"]),
                        truth_signal=(effect>0 and k==0)))
    df=pd.DataFrame(records)
    summary=[]
    for (a,e),sub in df.groupby(["ambiguity","effect"]):
        calls=sub.p_upper_holm<=.05
        null=sub[~sub.truth_signal]
        fwer=int(null.assign(reject=null.p_upper_holm<=.05).groupby("replicate").reject.any().sum())
        ci=binomtest(fwer,replicates).proportion_ci()
        signal=sub[sub.truth_signal]
        summary.append(dict(ambiguity=a,effect=e,replicates=replicates,
            familywise_false_rejections=fwer,fwer=fwer/replicates,
            fwer_95ci=[ci.low,ci.high],score_coverage=float(sub.coverage.mean()),
            p_envelope_coverage=float(sub.p_coverage.mean()),
            robust_power=float((signal.p_upper_holm<=.05).mean()) if len(signal) else None,
            oracle_power=float((signal.oracle_holm<=.05).mean()) if len(signal) else None))
    return df,dict(seed=seed,replicates=replicates,permutations=permutations,
                   python=platform.python_version(),numpy=np.__version__,
                   core_sha256=hashlib.sha256(Path("metabobound/core.py").read_bytes()).hexdigest(),
                   benchmark_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                   seconds=time.perf_counter()-start,scenarios=summary,
                   scope="Small synthetic sanity study; not empirical superiority or biological validation")


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--replicates",type=int,default=30)
    ap.add_argument("--permutations",type=int,default=199)
    ap.add_argument("--out",default="results/simulation")
    args=ap.parse_args()
    df,summary=run(args.replicates,args.permutations)
    out=Path(args.out); out.mkdir(parents=True,exist_ok=True)
    df.to_csv(out/"replicates.csv",index=False)
    (out/"summary.json").write_text(json.dumps(summary,indent=2),encoding="utf-8")
    print(json.dumps(summary,indent=2))
