"""Audit completed official MCMC outputs and the shared-map metapone adapter."""
import sys,json,hashlib
from pathlib import Path
import numpy as np
import pandas as pd
from paths import ROOT,RUNTIME

def main():
 sys.path.append(str(RUNTIME/'python_baselines'))
 import pyreadr
 records=[]
 for tag in ['standards_pos','standards_neg']:
  iterations=20000 if all((ROOT/'results/baselines/BAUM'/tag/f'seed{s}_n20000/run.csv').exists() for s in [42,2026]) else 5000
  for seed in [42,2026]:
   base=ROOT/'results/baselines/BAUM'/tag/f'seed{seed}_n{iterations}'
   z=next(iter(pyreadr.read_r(str(base/'z_samples.rds')).values())).to_numpy()
   trace=pd.read_csv(base/'trace.csv');meta=pd.read_csv(base/'metabolites.csv')
   assert len(z)==iterations and len(trace)==iterations
   assert np.isfinite(z).all() and np.isfinite(trace.to_numpy()).all()
   np.testing.assert_allclose(z.sum(1),trace.n_selected.to_numpy())
   np.testing.assert_allclose(z[iterations//2:].mean(0),meta.pip.to_numpy(),atol=1e-12)
   assert np.isfinite(meta.pip).all() and meta.pip.between(0,1).all()
   match=pd.read_csv(base/'matching.csv').groupby('group').posterior.sum()
   np.testing.assert_allclose(match,1,atol=1e-12)
   records.append(dict(method='BAUM',dataset=tag,seed=seed,iterations=iterations,
      z_trace_pip_consistency=True,posterior_rows_sum_to_one=True,
      z_sha256=hashlib.sha256((base/'z_samples.rds').read_bytes()).hexdigest()))
 for tag in ['standards_pos','standards_neg','covid','hippocampus','thalamus']:
  folder=ROOT/'data'/('author/'+tag if tag in ['covid','hippocampus','thalamus'] else tag)
  stats=pd.read_csv(folder/'feature_statistics.csv').set_index('feature')
  edges=pd.read_csv(folder/'candidates.csv')
  edges=edges[edges.group.isin(stats.index)].reset_index(drop=True)
  counts=edges.groupby('group').metabolite.transform('size').clip(upper=10)
  weights=(1/counts.to_numpy())**.5
  # Exactly the official per-feature cap and per-metabolite square-root cap.
  totals=pd.Series(weights).groupby(edges.group).transform('sum').to_numpy()
  weights*=np.minimum(1,2/totals)
  totals=pd.Series(weights).groupby(edges.metabolite).transform('sum').to_numpy()
  weights*=np.where(totals>1,1/np.sqrt(totals),1)
  edges['weight']=weights;edges['significant']=stats.loc[edges.group,'p.value'].to_numpy()<=.05
  pa=pd.read_csv(ROOT/'data/reference/pathways.csv').groupby('pathway').metabolite.apply(set).to_dict()
  native=pd.read_csv(ROOT/f'results/baselines/metapone_1.20.0/{tag}/seed42_n4999/pathways.csv',index_col=0)
  errors=[]
  for pathway,ms in pa.items():
   observed=edges.loc[edges.metabolite.isin(ms)&edges.significant,'weight'].sum()
   errors.append(abs(observed-native.loc[pathway,'n_significant_metabolites']))
  assert max(errors)<1e-10
  records.append(dict(method='metapone1.20 shared-map adapter',dataset=tag,
                      max_observed_weight_discrepancy=max(errors),weight_formula_check=True))
 out=ROOT/'results/summary';out.mkdir(exist_ok=True)
 (out/'baseline_validation.json').write_text(json.dumps(records,indent=2),encoding='utf-8')
 print(json.dumps(records,indent=2))

if __name__=='__main__':main()
