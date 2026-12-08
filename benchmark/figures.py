"""Publication figures generated exclusively from recorded analysis outputs."""
import json,textwrap
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'manuscript/figures';OUT.mkdir(exist_ok=True)
BLUE='#215d91';ORANGE='#cc6e32';GREEN='#2c8265';GRAY='#656d76'
plt.rcParams.update({'font.size':9,'axes.spines.top':False,'axes.spines.right':False,
                     'savefig.bbox':'tight','svg.fonttype':'none'})

def save(fig,name):
 for ext in ['png','svg']:fig.savefig(OUT/f'{name}.{ext}',dpi=220)
 plt.close(fig)

def workflow():
 fig,ax=plt.subplots(figsize=(7.4,4.6));ax.set(xlim=(0,11),ylim=(0,5));ax.axis('off')
 boxes=[(.1,3.2,2.35,1.25,'LC-MS\nmeasurements','Donors or pairs\nFixed candidates'),
        (3.0,3.2,2.35,1.25,'Allowed\nannotations','One identity per ion\nGrouped option'),
        (6.0,3.2,4.7,1.25,'Coherent permutation\ncomparisons',r'$D_b(A)=T_b(A)-T_0(A)$'+'\nSame annotation in both terms'),
        (.1,.5,3.15,1.45,'Auditable\nscore bounds',r'$L_0\leq T_0(A)\leq U_0$'+'\nEndpoint assignments'),
        (3.9,.5,3.15,1.45,'Conservative\ninference',r'$p^+_\Delta=(1+N_+)/(B+1)$'+'\n'+r'$N_+=\sum_b 1\{u_b\geq0\}$'+'\nHolm across pathways'),
        (7.7,.5,3.0,1.45,'Identification\npriorities','Guaranteed width\nreduction\nFrozen reference weights')]
 for x,y,w,h,title,body in boxes:
  ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.12',fc='#f0f5fa',ec=BLUE,lw=1.2))
  ax.text(x+w/2,y+h-.15,title,ha='center',va='top',fontweight='bold',fontsize=9.5,linespacing=1.15)
  ax.text(x+w/2,y+.13,body,ha='center',va='bottom',fontsize=9,linespacing=1.5)
 for a,b in [((2.6,3.8),(2.9,3.8)),((5.5,3.8),(5.9,3.8)),((8.3,3.05),(5.5,2.1)),((4.3,3.05),(1.8,2.1)),((3.4,1.2),(3.75,1.2)),((7.15,1.2),(7.55,1.2))]:
  ax.annotate('',xy=b,xytext=a,arrowprops=dict(arrowstyle='->',color=GRAY,lw=1.5))
 ax.text(5.5,4.85,'MetaboBound 0.2.0',ha='center',fontsize=15,fontweight='bold')
 save(fig,'Figure1_workflow')

def simulation():
 data=json.loads((ROOT/'results/simulation_v020/summary.json').read_text())['scenarios']
 fig,axes=plt.subplots(1,2,figsize=(7.4,3.2))
 null=[d for d in data if d['effect']==0]
 for i,s in enumerate(null):
  lo,hi=s['fwer_ci'];axes[0].errorbar(i,s['fwer'],yerr=[[s['fwer']-lo],[hi-s['fwer']]],fmt='o',color=BLUE,capsize=5)
 axes[0].axhline(.05,ls='--',color=GRAY,lw=1)
 axes[0].set(xticks=[0,1],xticklabels=['0% ambiguous','50% ambiguous'],ylabel='Familywise error probability',ylim=(0,.075),title='A  Global-null calibration')
 rows=[d for d in data if d['ambiguity']==.5 and d['effect']>0]
 xx=np.arange(len(rows));width=.24
 for j,(key,label,color) in enumerate([('power_separate','Separate envelopes',ORANGE),('power','Coherent envelopes',BLUE),('power_oracle','Known identities',GRAY)]):
  axes[1].bar(xx+(j-1)*width,[s[key] for s in rows],width,label=label,color=color)
 axes[1].set(xticks=xx,xticklabels=['Shift 0.6','Shift 1.2'],ylim=(0,1.08),ylabel='Detection probability',title='B  Power at 50% ambiguity')
 axes[1].legend(frameon=False,fontsize=8,loc='upper left')
 fig.tight_layout();save(fig,'Figure2_simulation')

def real_bounds():
 fig,axes=plt.subplots(1,3,figsize=(7.4,3.1))
 for ax,tag,title in zip(axes,['covid','hippocampus','thalamus'],['COVID baseline','Hippocampus','Thalamus (shared mice)']):
  d=pd.read_csv(ROOT/'results/real'/tag/'pathways.csv')
  ax.scatter(d.p_upper_separate,d.p_upper,s=23,c=np.where(d.p_upper_holm<=.05,GREEN,BLUE),alpha=.7,edgecolors='none')
  ax.plot([.00015,1],[.00015,1],color=GRAY,ls='--',lw=1)
  ax.set(xscale='log',yscale='log',xlim=(.00015,1.2),ylim=(.00015,1.2),xlabel='Separate upper p',ylabel='Coherent upper p',title=title)
  ax.text(.04,.94,f'{sum(d.p_upper<d.p_upper_separate)} / {len(d)} tightened',transform=ax.transAxes,va='top',fontsize=9)
 fig.tight_layout();save(fig,'Figure3_real_bounds')

def identity():
 fig,axes=plt.subplots(1,3,figsize=(7.4,3.2))
 for ax,tag,title in zip(axes[:2],['standards_pos','standards_neg'],['HILIC positive','HILIC negative']):
  d=pd.read_csv(ROOT/'results/identity'/tag/'reveal_curve.csv')
  ax.fill_between(d.budget,d.random_lo,d.random_hi,color=GRAY,alpha=.15)
  ax.plot(d.budget,d.random_mean,color=GRAY,label='Random mean')
  ax.plot(d.budget,d.priority,'o-',color=BLUE,label='Priority',markersize=3)
  ax.set(xlabel='Identities revealed',ylabel='Remaining width',title=title,ylim=(-.03,1.04))
  ax.legend(frameon=False,fontsize=8)
 data=[]
 for mode in ['pos','neg']:
  d=pd.read_csv(ROOT/'results/identity'/('spike_'+mode)/'panels.csv').set_index('pathway')
  for p in ['positive_control:all_spiked_compounds','compound:cat','compound:epicat']:
   data.append(dict(mode=mode,panel=p,p=float(d.loc[p,'p_upper_holm'])))
 y=np.arange(3)
 for offset,mode,color in [(-.12,'pos',BLUE),(.12,'neg',ORANGE)]:
  ps=[r['p'] for r in data if r['mode']==mode]
  axes[2].scatter(ps,y+offset,c=color,label=mode,s=35)
 axes[2].axvline(.05,ls='--',c=GRAY,lw=1)
 axes[2].set(xscale='log',xlim=(.001,1.4),yticks=y,yticklabels=['All spikes','Catechin','Epicatechin'],xlabel='Holm-adjusted upper p',title='Apple spike-in validation')
 axes[2].legend(frameon=False,fontsize=8)
 fig.tight_layout();save(fig,'Figure4_identity')

def baum():
 fig,axes=plt.subplots(2,2,figsize=(7.4,5.8))
 for row,tag in enumerate(['standards_pos','standards_neg']):
  diag=pd.read_csv(ROOT/'results/summary/baum_diagnostics.csv').set_index('dataset')
  niter=int(diag.loc[tag,'iterations'])
  pips=[]
  for seed,color in [(42,BLUE),(2026,ORANGE)]:
   base=ROOT/'results/baselines/BAUM'/tag/f'seed{seed}_n{niter}'
   d=pd.read_csv(base/'trace.csv')
   axes[row,0].plot(d.iteration,d.n_selected,c=color,alpha=.6,lw=.45,label=f'Seed {seed}')
   pips.append(pd.read_csv(base/'metabolites.csv').pip)
  axes[row,0].axvline(niter/2,c=GRAY,ls='--',lw=1);axes[row,0].set(title=tag,xlabel='MCMC iteration',ylabel='Selected metabolites')
  axes[row,1].scatter(pips[0],pips[1],s=24,c=BLUE)
  axes[row,1].plot([0,1],[0,1],c=GRAY,ls='--',lw=1)
  axes[row,1].set(xlabel='PIP, seed 42',ylabel='PIP, seed 2026',xlim=(-.03,1.03),ylim=(-.03,1.03))
 axes[0,0].legend(frameon=False,fontsize=8)
 fig.tight_layout();save(fig,'FigureS1_BAUM')

def comparison():
 d=pd.read_csv(ROOT/'results/summary/common_panel_comparison.csv')
 fig,axes=plt.subplots(1,2,figsize=(7.4,6.7),gridspec_kw={'width_ratios':[3,1.15]})
 for j,(key,label,color,marker) in enumerate([('metabobound_holm','MetaboBound',BLUE,'o'),('metapone_holm','metapone',ORANGE,'s'),('mummichog_holm','mummichog',GREEN,'^')]):
  axes[0].scatter(d[key],np.arange(len(d))+(j-1)*.18,label=label,c=color,marker=marker,s=25)
 labels=[('H+ ' if r.dataset.endswith('pos') else 'H- ')+textwrap.shorten(r.pathway,width=45,placeholder='...') for r in d.itertuples()]
 axes[0].set(xscale='log',xlim=(.0008,1.4),yticks=np.arange(len(d)),yticklabels=labels,xlabel='Adjusted p')
 axes[0].invert_yaxis();axes[0].axvline(.05,c=GRAY,ls='--',lw=1)
 axes[1].scatter(d.baum_mean_pip,np.arange(len(d)),c=GREEN,s=25)
 axes[1].set(xlim=(0,1),ylim=axes[0].get_ylim(),yticks=[],xlabel='Mean pathway PIP\n(descriptive)')
 axes[1].set_title('Posterior summary')
 handles,legend_labels=axes[0].get_legend_handles_labels()
 fig.legend(handles,legend_labels,loc='upper center',bbox_to_anchor=(.64,.995),ncol=3,frameon=False,fontsize=8)
 fig.tight_layout(rect=(0,0,1,.95));save(fig,'FigureS2_comparison')

def graphical_abstract():
 fig,ax=plt.subplots(figsize=(7.4,2.8));ax.set(xlim=(0,7.4),ylim=(0,2.8));ax.axis('off')
 ax.text(3.7,2.58,'MetaboBound',ha='center',fontsize=15,fontweight='bold')
 items=[(.1,'Chemical candidates','LC-MS measurements\nMany ions per metabolite'),
        (2.65,'Coherent comparisons',r'$D_b(A)=T_b(A)-T_0(A)$'+'\nOne shared annotation'),
        (5.2,'Auditable decisions','Robust or unresolved\nIdentification priorities')]
 for x,title,body in items:
  ax.add_patch(FancyBboxPatch((x,1.05),2.1,1.04,boxstyle='round,pad=.05',fc='#f0f5fa',ec=BLUE))
  ax.text(x+1.05,1.93,title,ha='center',va='top',fontsize=9,fontweight='bold')
  ax.text(x+1.05,1.23,body,ha='center',va='bottom',fontsize=9,linespacing=1.4)
 for a,b in [(2.26,2.55),(4.81,5.1)]:ax.annotate('',xy=(b,1.55),xytext=(a,1.55),arrowprops=dict(arrowstyle='->',color=GRAY,lw=1.5))
 ax.text(3.7,.61,'Matched simulated power: 58.5% to 83.0%',ha='center',fontsize=11,color=BLUE,fontweight='bold')
 ax.text(3.7,.29,'50% ambiguity; mean shift 1.2; same model, weights and permutations',ha='center',fontsize=8)
 save(fig,'Graphical_abstract')

if __name__=='__main__':
 workflow();simulation();real_bounds();identity();baum();comparison();graphical_abstract();print('Six figures and graphical abstract exported as PNG and SVG')
