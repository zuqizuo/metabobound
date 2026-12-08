"""Summarize completed extra validation without treating running BAUM as done."""
import json
import numpy as np
import pandas as pd
from scipy.stats import beta
from paths import ROOT
from metabobound import holm

def main():
    folder=ROOT/'results/extended_validation'
    sensitivity=pd.read_csv(folder/'sensitivity.csv')
    referencefile=folder/'same_schedule_reference.csv'
    matched=None
    if referencefile.exists():
        reference=pd.read_csv(referencefile).set_index('dataset')
        matched=sensitivity[sensitivity.permutations==4999].copy()
        matched['same_schedule_reference_calls']=matched.dataset.map(reference.calls)
        matched['difference_from_reference']=matched.calls-matched.same_schedule_reference_calls
        matched.to_csv(folder/'matched_schedule_sensitivity.csv',index=False)
    calibration=json.loads((folder/'calibration.json').read_text())
    records=[];comparator=[]
    for tag in ['covid','hippocampus','thalamus','standards_pos','standards_neg']:
        d=pd.read_csv(folder/f'{tag}_mc49999.csv');n=49999;k=np.rint(d.p_upper*(n+1)-1).astype(int)
        assert k.between(0,n).all()
        # Bonferroni simultaneous 95% two-sided MC-tail intervals within one
        # tested family. This quantifies simulation precision, not annotations.
        tail=.025/len(d)
        lo=np.where(k==0,0,beta.ppf(tail,k,n-k+1))
        hi=np.where(k==n,1,beta.ppf(1-tail,k+1,n-k))
        d['mc_tail_count']=k;d['mc_tail_ci_lower_simultaneous95']=lo;d['mc_tail_ci_upper_simultaneous95']=hi
        d['mc_plusone_upper_ci']=(1+n*hi)/(n+1)
        d['mc_upper_ci_holm']=holm(d.mc_plusone_upper_ci)
        d.to_csv(folder/f'{tag}_mc_precision.csv',index=False)
        primary=pd.read_csv(ROOT/'results/real'/tag/'pathways.csv')
        old=set(primary.loc[primary.p_upper_holm<=.05,'pathway']);new=set(d.loc[d.p_upper_holm<=.05,'pathway'])
        records.append(dict(dataset=tag,primary_calls=len(old),mc49999_calls=len(new),
            simultaneous_mc_upper_calls=int((d.mc_upper_ci_holm<=.05).sum()),
            retained_calls=len(old&new),gained='; '.join(sorted(new-old)),lost='; '.join(sorted(old-new))))
        if tag in ['covid','hippocampus','thalamus']:
            mp=pd.read_csv(ROOT/f'results/baselines/metapone_1.20.0/{tag}/seed42_n4999/pathways.csv',index_col=0)
            mb=primary.set_index('pathway');family=mb.index
            plus=(1+4999*mp.loc[family,'p_value'])/5000
            adj=holm(plus)
            ms={mode:pd.read_csv(ROOT/f'results/baselines/mummichog/{tag}/{mode}/pathways.csv').set_index('pathway') for mode in ['pos','neg']}
            ma={mode:holm(t.p_value.reindex(family).fillna(1)) for mode,t in ms.items()}
            for i,p in enumerate(family):
                comparator.append(dict(dataset=tag,pathway=p,metabobound_holm=mb.loc[p,'p_upper_holm'],
                 metapone_native_p=mp.loc[p,'p_value'],metapone_plusone_p=plus.loc[p],metapone_holm=adj[i],
                 mummichog_pos_native_p=ms['pos'].p_value.get(p,np.nan),mummichog_neg_native_p=ms['neg'].p_value.get(p,np.nan),
                 mummichog_pos_holm=ma['pos'][i],mummichog_neg_holm=ma['neg'][i],
                 mummichog_pos_native_reported=p in ms['pos'].index,mummichog_neg_native_reported=p in ms['neg'].index))
    pd.DataFrame(records).to_csv(folder/'mc_stability.csv',index=False)
    comp=pd.DataFrame(comparator);comp.to_csv(folder/'full_feature_comparators.csv',index=False)
    counts=[]
    for tag,g in comp.groupby('dataset',sort=False):
        counts.append(dict(dataset=tag,pathways=len(g),**{c:int((g[c]<=.05).sum()) for c in ['metabobound_holm','metapone_holm','mummichog_pos_holm','mummichog_neg_holm']}))
    pd.DataFrame(counts).to_csv(folder/'full_feature_comparator_counts.csv',index=False)
    lines=['# 实质性补充验证（2026-12-03）','',
      '主分析设定保持冻结。新增分析分别检验计算精度、评分约定、粗年龄分层与真实相关结构下的随机标签行为。',
      '原生全表BAUM必须等待两条完整链保存后才能报告后验结果；正在运行的链不计为完成。','',
      '## 置换精度','',pd.DataFrame(records).to_markdown(index=False),'',
      '同时Monte Carlo上界使用通路族内Bonferroni校正的95% Clopper–Pearson区间，量化随机化尾概率的数值精度。它与注释不确定性区间含义不同。','',
      '主分析使用种子42，高预算分析使用314159；两者差异同时包含序列与预算因素。另行提供同一种子、同预算的参考分析，避免将种子变化单独归因于提高置换次数。','',
      '## 评分与协变量敏感性','',sensitivity.to_markdown(index=False),'',
      '固定年龄类别为<40、40–59、≥60岁，与batch×sex交叉。该分析是粗分层敏感性，不能消除全部临床混杂。','',
      '## 随机标签校准','',pd.DataFrame(calibration).drop(columns='interpretation').to_markdown(index=False),'',
      '每个视图200次伪观测标签、4999个共同背景标签。共同背景导致重复间相关，不提供独立二项置信区间；五个视图也不是五个独立队列。','',
      '## 完整特征表的非贝叶斯工具','',pd.DataFrame(counts).to_markdown(index=False),'',
      'mummichog分别运行正负模式，缺失的原生通路条目在共同族中按p=1处理并保留未报告标记。两模式未择优合并；各工具发现数不表示准确率。']
    if matched is not None:
        lines+=['','## 同一随机化序列下的设定对照','',matched.to_markdown(index=False),'',
          '以同一种子314159、4999次置换运行参考设定，分离评分/变换改变与随机种子变化的影响。年龄细分改变了允许的置换轨道，使用相同种子不能使两种分层拥有相同标签序列。']
    clean=ROOT/'results/summary/clean_environment_validation.json'
    if clean.exists():
        evidence=json.loads(clean.read_text())
        lines+=['','## 独立安装包复现','',
          f"全新Windows Python隔离环境通过{evidence['tests_passed']}项检查；正离子标准品面板4999次置换的CLI结果与主分析在1e-12容差内一致。已核对实际导入位置和核心文件SHA256。该检查不包含R环境冷安装或其他操作系统。"]
    (ROOT/'docs/EXTENDED_VALIDATION.md').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print(pd.DataFrame(records).to_string(index=False));print(pd.DataFrame(counts).to_string(index=False))

if __name__=='__main__':main()
