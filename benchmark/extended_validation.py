"""Predeclared extensions: real-matrix random-label calibration and sensitivity.

Random-label experiments are conditional randomization checks, not estimates of
biological-null specificity. The original candidate graphs are frozen throughout.
"""
import argparse, json, time, hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from run_real import load
from metabobound import IonAssignmentModel, pathway_test, holm
from metabobound.core import feature_scores, permute_labels

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'results/extended_validation'

def save_run(tag,name,model,x,md,paths,strata,permutations=4999,seed=314159):
    start=time.perf_counter()
    rows,_=pathway_test(model,x.to_numpy(),md.condition.to_numpy(),paths,
                         permutations=permutations,seed=seed,strata=strata)
    frame=pd.DataFrame(rows)
    frame.to_csv(OUT/f'{tag}_{name}.csv',index=False)
    return dict(dataset=tag,analysis=name,features=x.shape[1],pathways=len(paths),
                permutations=permutations,seed=seed,calls=int((frame.p_upper_holm<=.05).sum()),
                seconds=time.perf_counter()-start)

def sensitivity(tags):
    records=[]
    for tag in tags:
        _,x,md,model,paths=load(tag)
        strata=md.stratum.to_numpy() if 'stratum' in md else md.sex.to_numpy()
        # 10-fold larger randomization budget, using an independent schedule.
        records.append(save_run(tag,'mc49999',model,x,md,paths,strata,49999))
        unweighted=IonAssignmentModel(model.candidates,normalize_multiplicity=False)
        records.append(save_run(tag,'unit_weights',unweighted,x,md,paths,strata))
        if tag in ['hippocampus','thalamus']:
            records.append(save_run(tag,'original_scale',model,np.expm1(x),md,paths,strata))
        if tag=='covid':
            ages=pd.to_numeric(md.age,errors='raise')
            assert np.isfinite(ages).all()
            agebins=pd.cut(ages,[-np.inf,40,60,np.inf],right=False,labels=['lt40','40to59','ge60']).astype(str)
            restricted=(md.stratum.astype(str)+'_'+agebins).to_numpy()
            counts=pd.DataFrame({'stratum':restricted,'label':md.condition.to_numpy()}).groupby('stratum').label.agg(['count','sum'])
            counts['movable']=(counts['sum']>0)&(counts['sum']<counts['count'])
            counts.to_csv(OUT/'covid_age_strata.csv')
            records.append(save_run(tag,'age_binned_strata',model,x,md,paths,restricted))
    pd.DataFrame(records).to_csv(OUT/'sensitivity.csv',index=False)
    print(pd.DataFrame(records).to_string(index=False),flush=True)

def calibration(tags,repetitions=200,permutations=4999):
    summaries=[]
    for tag in tags:
        _,x,md,model,paths=load(tag)
        strata=md.stratum.to_numpy() if 'stratum' in md else md.sex.to_numpy()
        labels=md.condition.to_numpy();rng=np.random.default_rng(271828)
        # Independent pseudo-observations and comparison schedules, all from
        # the same allowed randomization orbit. Shared backgrounds correlate
        # repetitions; report descriptive rates, not binomial confidence limits.
        schedules=[permute_labels(labels,rng,strata=strata) for _ in range(permutations+repetitions)]
        scores=np.array([feature_scores(x.to_numpy(),y) for y in schedules])
        background=scores[:permutations];observations=scores[permutations:]
        records=[]
        ls,us=model.extrema_many(background,paths)
        for i,obs in enumerate(observations):
            ld,ud=model.extrema_many(background-obs,paths)
            observed=[model.bounds(obs,ms) for ms in paths.values()]
            upper=np.array([b.upper for b in observed]);lower=np.array([b.lower for b in observed])
            tol=1e-10*np.maximum(1.,np.maximum(abs(us),abs(upper)))
            p=(1+(ud>=-tol).sum(0))/(permutations+1)
            sep=(1+(us>=lower-tol).sum(0))/(permutations+1)
            np.testing.assert_array_less(p,sep+1e-12)
            adj=np.array(holm(p));adjsep=np.array(holm(sep))
            records.append(dict(repetition=i,coherent_calls=int((adj<=.05).sum()),
                                separate_calls=int((adjsep<=.05).sum()),minimum_p_upper=float(p.min())))
        pd.DataFrame(records).to_csv(OUT/f'{tag}_random_label.csv',index=False)
        summaries.append(dict(dataset=tag,repetitions=repetitions,background_permutations=permutations,
          coherent_family_rejections=sum(r['coherent_calls']>0 for r in records),
          separate_family_rejections=sum(r['separate_calls']>0 for r in records),
          interpretation='Conditional random-label calibration; shared background induces dependence'))
        print(summaries[-1],flush=True)
    (OUT/'calibration.json').write_text(json.dumps(summaries,indent=2),encoding='utf-8')

def reference(tags):
    records=[]
    for tag in tags:
        _,x,md,model,paths=load(tag)
        strata=md.stratum.to_numpy() if 'stratum' in md else md.sex.to_numpy()
        records.append(save_run(tag,'same_schedule_reference',model,x,md,paths,strata))
    pd.DataFrame(records).to_csv(OUT/'same_schedule_reference.csv',index=False)
    print(pd.DataFrame(records).to_string(index=False),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['sensitivity','calibration','reference'])
    ap.add_argument('tags',nargs='+');a=ap.parse_args();OUT.mkdir(parents=True,exist_ok=True)
    {'sensitivity':sensitivity,'calibration':calibration,'reference':reference}[a.mode](a.tags)
