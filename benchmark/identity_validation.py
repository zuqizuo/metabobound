"""Retrospective identity reveals and experimental spike-family analysis."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from metabobound import IonAssignmentModel,pathway_test
from metabobound.core import feature_scores
from run_real import load

ROOT=Path(__file__).resolve().parents[1]

def reveal_curve(tag):
 folder,x,md,model,paths=load(tag)
 scores=feature_scores(x.to_numpy(),md.condition.to_numpy())
 reference=pd.read_csv(folder/'reference_identities.csv')
 if 'evidence' in reference:reference=reference[reference.evidence=='exact_key_to_HMDB_to_KEGG']
 gold=reference.groupby('group').metabolite.apply(set).to_dict()
 lo,hi=model.coefficient_bounds(paths)
 # Sum of observed ambiguity widths across the prespecified pathway family.
 gains=scores*(hi-lo).sum(1)
 eligible=[g for g in model.groups if len(model.candidates[g])>1 and g in gold]
 ranking=sorted(eligible,key=lambda g:(-gains[model.groups.index(g)],g))
 baseline=float((model.extrema_many(scores,paths)[1]-model.extrema_many(scores,paths)[0]).sum())
 def trajectory(order):
  candidates={g:list(cs) for g,cs in model.candidates.items()};curve=[baseline]
  for group in order:
   candidates[group]=[m for m in candidates[group] if m in gold[group]]
   reduced=IonAssignmentModel(candidates,model.reference_universe,True,model.reference_degrees)
   l,u=reduced.extrema_many(scores,paths);curve.append(float((u-l).sum()))
  return np.array(curve)/baseline if baseline else np.zeros(len(order)+1)
 selected=trajectory(ranking);rng=np.random.default_rng(19)
 random_curves=np.array([trajectory(rng.permutation(eligible)) for _ in range(500)])
 rows=pd.DataFrame(dict(budget=np.arange(len(selected)),priority=selected,
   random_mean=random_curves.mean(0),random_lo=np.quantile(random_curves,.025,axis=0),random_hi=np.quantile(random_curves,.975,axis=0)))
 out=ROOT/'results/identity'/tag;out.mkdir(parents=True,exist_ok=True)
 rows.to_csv(out/'reveal_curve.csv',index=False)
 pd.DataFrame(dict(rank=np.arange(1,len(ranking)+1),group=ranking,
    guaranteed_aggregate_width_reduction=[gains[model.groups.index(g)] for g in ranking])).to_csv(out/'priority.csv',index=False)
 print(tag,'ambiguous',len(eligible),'initial_width',baseline,'budget3',rows.iloc[min(3,len(rows)-1)].to_dict(),flush=True)

def spike(mode):
 folder=ROOT/'data'/('spike_'+mode)
 raw=pd.read_csv(folder/'matrix.csv',index_col=0)
 md=pd.read_csv(folder/'metadata.csv').set_index('sample_id').loc[raw.index]
 markers=pd.read_csv(folder/'markers.csv').dropna(subset=['feature.nr'])
 markers['comp']=markers.comp.replace({'que':'querc'})
 markers['feature.nr']=markers['feature.nr'].astype(int)
 # A peak assigned to several coeluting standards can be a mixture rather than
 # one uncertain identity. Exclude it from the one-identity-per-feature test.
 gold=markers.groupby('feature.nr').comp.apply(set).to_dict()
 excluded_mixtures={i:cs for i,cs in gold.items() if len(cs)>1}
 gold={i:cs for i,cs in gold.items() if len(cs)==1}
 candidates={}
 for i,cs in gold.items():
  candidates[str(i)]=set(cs)
  if cs & {'cat','epicat'}:candidates[str(i)]|={'cat','epicat'}
  if cs & {'querc3gal','querc3glc'}:candidates[str(i)]|={'querc3gal','querc3glc'}
 # Identity masking stress test: reference marker feature identities are known;
 # the ambiguity is deliberately retained, not estimated de novo from spectra.
 keep=md['class'].isin(['control','group1'])
 x=np.log1p(raw.loc[keep].iloc[:,np.array(list(gold))-1])
 x.columns=list(candidates)
 y=(md.loc[keep,'class']=='group1').astype(int).to_numpy()
 model=IonAssignmentModel(candidates,normalize_multiplicity=True)
 paths={f'compound:{m}':{m} for m in model.metabolites}
 paths.update({'family:catechin_isomers':{'cat','epicat'},
               'family:quercetin_hexosides':{'querc3gal','querc3glc'},
               'positive_control:all_spiked_compounds':set(model.metabolites)})
 paths={p:ms for p,ms in paths.items() if ms&set(model.metabolites)}
 rows,_=pathway_test(model,x.to_numpy(),y,paths,4999,42)
 out=ROOT/'results/identity'/('spike_'+mode);out.mkdir(parents=True,exist_ok=True)
 pd.DataFrame(rows).to_csv(out/'panels.csv',index=False)
 (out/'design.json').write_text(json.dumps(dict(samples=len(x),independent_controls=10,
    independent_group1_extracts=10,marker_features=x.shape[1],candidate_compounds=len(model.metabolites),
    analysis='Experimental spike matrix with retrospective identity-set masking; chemical panels, not metabolic pathways',
    excluded_multi_standard_features={str(i):sorted(cs) for i,cs in excluded_mixtures.items()}),indent=2),encoding='utf-8')
 print('spike',mode,len(x),x.shape[1],'panels',len(rows),'robust',sum(r['p_upper_holm']<=.05 for r in rows),flush=True)

if __name__=='__main__':
 for tag in ['standards_pos','standards_neg']:reveal_curve(tag)
 for mode in ['pos','neg']:spike(mode)
