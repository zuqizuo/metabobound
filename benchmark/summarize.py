import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm,rankdata,spearmanr
from metabobound import holm

ROOT=Path(__file__).resolve().parents[1]

def rhat(chains):
 chains=np.array(chains,float)
 half=chains.shape[1]//2
 split=np.concatenate([chains[:,:half],chains[:,-half:]],axis=0)
 def basic(x):
  w=np.mean(x.var(1,ddof=1));b=x.shape[1]*x.mean(1).var(ddof=1)
  return float(np.sqrt(((x.shape[1]-1)/x.shape[1]*w+b/x.shape[1])/w)) if w>0 else 1. if b==0 else float('inf')
 rank=norm.ppf((rankdata(split.ravel()).reshape(split.shape)-.375)/(split.size+.25))
 folded=abs(split-np.median(split))
 folded=norm.ppf((rankdata(folded.ravel()).reshape(split.shape)-.375)/(split.size+.25))
 return max(basic(rank),basic(folded))

def main():
 out=ROOT/'results/summary';out.mkdir(exist_ok=True)
 datasets=[]
 for tag in ['covid','hippocampus','thalamus','standards_pos','standards_neg']:
  summary=json.loads((ROOT/'results/real'/tag/'summary.json').read_text())
  frame=pd.read_csv(ROOT/'results/real'/tag/'pathways.csv')
  summary['separate_rejections']=sum(p<=.05 for p in holm(frame.p_upper_separate))
  datasets.append(summary)
 pd.DataFrame(datasets).to_csv(out/'datasets.csv',index=False)
 diagnostics=[];comparisons=[];global_comparison=[]
 ref=pd.read_csv(ROOT/'data/reference/pathways.csv').groupby('pathway').metabolite.apply(set).to_dict()
 for tag in ['standards_pos','standards_neg']:
  base=ROOT/'results/baselines/BAUM'/tag
  iterations=next(n for n in [20000,5000,2000] if all((base/f'seed{s}_n{n}/run.csv').exists() for s in [42,2026]))
  traces=[pd.read_csv(base/f'seed{s}_n{iterations}/trace.csv').iloc[iterations//2:] for s in [42,2026]]
  pips=[pd.read_csv(base/f'seed{s}_n{iterations}/metabolites.csv').set_index('metabolite') for s in [42,2026]]
  d=dict(dataset=tag,iterations=iterations,**{f'rhat_{c}':rhat([t[c].to_numpy() for t in traces]) for c in ['n_selected','eta0','sigma2']},
    pip_mean_absolute_difference=float(abs(pips[0].pip-pips[1].pip).mean()),
    pip_max_absolute_difference=float(abs(pips[0].pip-pips[1].pip).max()),
    pip_spearman=float(spearmanr(pips[0].pip,pips[1].pip).statistic))
  diagnostics.append(d)
  combined=(pips[0].pip+pips[1].pip)/2
  ordered=combined.sort_values(ascending=False)
  pooled_fdr=((1-ordered).cumsum()/np.arange(1,len(ordered)+1)).reindex(combined.index)
  mb=pd.read_csv(ROOT/'results/real'/tag/'pathways.csv').set_index('pathway')
  meta=pd.read_csv(ROOT/f'results/baselines/metapone_1.20.0/{tag}/seed42_n4999/pathways.csv',index_col=0)
  meta['p_plusone']=(1+4999*meta.p_value)/5000
  mummi=pd.read_csv(ROOT/'results/baselines/mummichog'/tag/('pos' if tag.endswith('pos') else 'neg')/'pathways.csv').set_index('pathway')
  adjusted_meta=holm(meta.loc[mb.index,'p_plusone'])
  adjusted_mummi=holm(mummi.loc[mb.index,'p_value'])
  for k,p in enumerate(mb.index):
   matched=list(ref[p]&set(combined.index))
   comparisons.append(dict(dataset=tag,pathway=p,metabobound_p=mb.loc[p,'p_upper'],
    metabobound_holm=mb.loc[p,'p_upper_holm'],
    metapone_native_p=meta.loc[p,'p_value'],metapone_plusone_p=meta.loc[p,'p_plusone'],metapone_holm=adjusted_meta[k],
    mummichog_native_p=mummi.loc[p,'p_value'],mummichog_holm=adjusted_mummi[k],
    baum_mean_pip=float(combined.loc[matched].mean()),baum_n_mapped=len(matched)))
  part=pd.DataFrame(comparisons).query('dataset==@tag')
  global_comparison.append(dict(dataset=tag,common_pathways=len(mb),mb_holm_calls=int(sum(part.metabobound_holm<=.05)),
    metapone_holm_calls=int(sum(part.metapone_holm<=.05)),mummichog_holm_calls=int(sum(part.mummichog_holm<=.05)),
    baum_metabolites_bfdr_005=int(sum(pooled_fdr<=.05)),
    interpretation='Different nulls and outputs; discovery counts are not comparative accuracy'))
 pd.DataFrame(diagnostics).to_csv(out/'baum_diagnostics.csv',index=False)
 pd.DataFrame(comparisons).to_csv(out/'common_panel_comparison.csv',index=False)
 pd.DataFrame(global_comparison).to_csv(out/'comparison_counts.csv',index=False)
 print(pd.DataFrame(diagnostics).to_string(index=False));print(pd.DataFrame(global_comparison).to_string(index=False))

if __name__=='__main__':main()
