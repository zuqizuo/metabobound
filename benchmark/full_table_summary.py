"""Audit native full-table BAUM and compare descriptive outputs on fixed families.

Requires BOTH completed native 5000-iteration chains for all three datasets.
The native BAUM statistics are not the common Welch summaries of other tools.
"""
import sys,json,hashlib,warnings,shutil,subprocess,os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from paths import ROOT,RUNTIME
from metabobound import holm
sys.path.insert(0,str(RUNTIME/'diagnostics'))
sys.path.append(str(RUNTIME/'python_baselines'))
import pyreadr
from arviz_stats import __version__ as arviz_version
from arviz_stats.base import array_stats as azs

TAGS=['covid','hippocampus','thalamus']
def diagnostic(a):
    a=np.asarray(a,dtype=float)
    if np.ptp(a)==0:
        return dict(rhat=np.nan,ess_bulk=np.nan,ess_tail=np.nan,mcse=np.nan,constant=True)
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        return dict(rhat=float(azs.rhat(a)),ess_bulk=float(azs.ess(a,method='bulk')),
                    ess_tail=float(azs.ess(a,method='tail',prob=.05)),mcse=float(azs.mcse(a,method='mean')),constant=False)

def main():
    out=ROOT/'results/summary';diagnostics=[];counts=[];pathrows=[];validation=[]
    # Ancillary traces observed to mix slowly at interim review must remain
    # visible in the final diagnostics; do not silently revert to three traces.
    for tag in TAGS:
        for seed in [42,2026]:
            base=ROOT/'results/baselines/BAUM'/tag/f'seed{seed}_n5000'
            if not all((base/f).exists() for f in ['run.csv','session.txt']):
                raise RuntimeError('Incomplete full-table terminal exports: '+str(base))
    candidates=sorted(Path('C:/Program Files/R').glob('R-*/bin/x64/Rscript.exe'),reverse=True)
    rscript=os.environ.get('METABOBOUND_RSCRIPT') or shutil.which('Rscript') or (str(candidates[0]) if candidates else None)
    if not rscript:raise RuntimeError('Rscript is required to validate the final ancillary parameter traces')
    subprocess.run([rscript,'benchmark/export_full_global_traces.R'],cwd=ROOT,check=True)
    paths=pd.read_csv(ROOT/'data/reference/pathways.csv').groupby('pathway').metabolite.apply(set).to_dict()
    for tag in TAGS:
        bases=[ROOT/'results/baselines/BAUM'/tag/f'seed{s}_n5000' for s in [42,2026]]
        if not all((b/'run.csv').exists() for b in bases):raise RuntimeError('Incomplete full-table chains: '+tag)
        runs=[pd.read_csv(b/'run.csv').iloc[0] for b in bases]
        n=int(runs[0].niter);assert all(int(r.niter)==n for r in runs)
        z=[];traces=[];pips=[]
        for b in bases:
            zi=next(iter(pyreadr.read_r(str(b/'z_samples.rds')).values())).to_numpy()
            trace=pd.read_csv(b/'extended_trace.csv');meta=pd.read_csv(b/'metabolites.csv').set_index('metabolite')
            assert zi.shape==(n,len(meta)) and np.isfinite(zi).all()
            assert np.isfinite(trace.to_numpy()).all() and np.isin(zi,[0,1]).all()
            np.testing.assert_allclose(zi.sum(1),trace.n_selected)
            np.testing.assert_allclose(zi[n//2:].mean(0),meta.pip,atol=1e-12)
            matching=pd.read_csv(b/'matching.csv')
            assert np.isfinite(matching.posterior).all() and matching.posterior.between(0,1).all()
            np.testing.assert_allclose(matching.groupby('group').posterior.sum(),1,atol=1e-12)
            validation.append(dict(dataset=tag,seed=int(pd.read_csv(b/'run.csv').iloc[0].seed),
                z_trace_pip_consistency=True,matching_rows_sum_to_one=True,
                z_sha256=hashlib.sha256((b/'z_samples.rds').read_bytes()).hexdigest()))
            z.append(zi[n//2:]);traces.append(trace.iloc[n//2:]);pips.append(meta)
        for c in ['n_selected','eta0','sigma2','gamma0','native_logscore','mean_eta1']:
            diagnostics.append(dict(dataset=tag,variable=c,kind='global',**diagnostic([t[c].to_numpy() for t in traces])))
        combined=(pips[0].pip+pips[1].pip)/2
        order=combined.sort_values(ascending=False)
        bfdr=((1-order).cumsum()/np.arange(1,len(order)+1)).reindex(combined.index)
        permeta=[]
        for j,m in enumerate(combined.index):
            d=diagnostic(np.array([zi[:,j] for zi in z]))
            permeta.append(dict(metabolite=m,pip_seed42=pips[0].pip[m],pip_seed2026=pips[1].pip[m],
                  pooled_pip=combined[m],pooled_bfdr=bfdr[m],**d))
        pd.DataFrame(permeta).to_csv(out/f'{tag}_full_baum_metabolites.csv',index=False)
        mdiag=pd.DataFrame(permeta)
        mb=pd.read_csv(ROOT/'results/real'/tag/'pathways.csv').set_index('pathway')
        mp=pd.read_csv(ROOT/f'results/baselines/metapone_1.20.0/{tag}/seed42_n4999/pathways.csv',index_col=0)
        mpplus=(1+4999*mp.loc[mb.index,'p_value'].to_numpy())/5000
        mpholm=holm(mpplus)
        modes={mode:pd.read_csv(ROOT/'results/baselines/mummichog'/tag/mode/'pathways.csv').set_index('pathway') for mode in ['pos','neg']}
        # Missing native pathways have no reported test and enter common-family
        # comparison as p=1, explicitly flagged; do not invent a native result.
        mumadj={mode:holm(d.p_value.reindex(mb.index).fillna(1)) for mode,d in modes.items()}
        for j,p in enumerate(mb.index):
            ms=sorted(paths[p]&set(combined.index))
            pathrows.append(dict(dataset=tag,pathway=p,metabobound_p_upper=mb.loc[p,'p_upper'],
                metabobound_holm=mb.loc[p,'p_upper_holm'],metapone_native_p=mp.loc[p,'p_value'],
                metapone_plusone_p=mpplus[j],metapone_holm=mpholm[j],
                mummichog_pos_p=modes['pos'].p_value.get(p,np.nan),mummichog_neg_p=modes['neg'].p_value.get(p,np.nan),
                mummichog_pos_holm=mumadj['pos'][j],mummichog_neg_holm=mumadj['neg'][j],
                baum_mean_pip=float(combined.loc[ms].mean()),baum_mapped_metabolites=len(ms),
                baum_native_statistics=True))
        globaldiag=[r for r in diagnostics if r['dataset']==tag]
        stable=mdiag.loc[~mdiag.constant]
        counts.append(dict(dataset=tag,iterations_per_chain=n,chains=2,native_features=int(runs[0].n_features),
           native_metabolites=len(combined),seconds_sum=float(sum(r.seconds for r in runs)),
           global_max_rhat=max(r['rhat'] for r in globaldiag),global_min_bulk_ess=min(r['ess_bulk'] for r in globaldiag),
           global_min_tail_ess=min(r['ess_tail'] for r in globaldiag),
           pip_mean_absolute_difference=float(abs(pips[0].pip-pips[1].pip).mean()),
           pip_max_absolute_difference=float(abs(pips[0].pip-pips[1].pip).max()),
           pip_spearman=float(spearmanr(pips[0].pip,pips[1].pip).statistic),
           variable_pips=len(stable),constant_pips=int(mdiag.constant.sum()),
           variable_pips_rhat_above_101=int((stable.rhat>1.01).sum()),
           variable_pips_bulk_ess_below_400=int((stable.ess_bulk<400).sum()),
           pooled_bfdr_calls=int((bfdr<=.05).sum()),mb_holm_calls=int((mb.p_upper_holm<=.05).sum()),
           metapone_holm_calls=int((np.array(mpholm)<=.05).sum()),
           mummichog_pos_holm_calls=int((np.array(mumadj['pos'])<=.05).sum()),
           mummichog_neg_holm_calls=int((np.array(mumadj['neg'])<=.05).sum())))
        print(counts[-1],flush=True)
    pd.DataFrame(diagnostics).to_csv(out/'full_baum_global_diagnostics.csv',index=False)
    pd.DataFrame(counts).to_csv(out/'full_table_counts.csv',index=False)
    pd.DataFrame(pathrows).to_csv(out/'full_table_comparison.csv',index=False)
    (out/'full_baum_validation.json').write_text(json.dumps(dict(arviz_stats_version=arviz_version,checks=validation),indent=2),encoding='utf-8')

if __name__=='__main__':main()
