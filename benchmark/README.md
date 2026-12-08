# 复现实证分析

## 2026-12-03 全表扩展

2026-12-05 01:52:43电脑重启，首次全表链在48%–49%处中断且没有可恢复采样快照；这些未完成运行不用于推断。历史日志保存在运行目录 `baum_full/interrupted_20261205/`，公开中断记录位于 `results/extended_validation/interruption_20261205.json`。

重启后的全表链增加了经过验证的迭代边界断点I/O，模型转移和超参数保持官方原样。第1次、每50次及最后一次迭代保存完整状态和R随机数状态；保留当前及上一代快照。在同一环境中重新执行对应的 `run_baum.R` 命令即可从匹配的快照恢复。快照存放在任务运行目录 `baum_checkpoints/`，不打入论文研究包。绑定的采样代码、断点辅助代码、输入文件、R、BAUM、igraph或Matrix版本不匹配时，恢复会拒绝执行。

```powershell
Rscript benchmark/validate_checkpoint.R
```

断点验证使用两个种子、60节点/12特征验证图；对连续运行、中途恢复、最终导出恢复和损坏后回退恢复，全部保存参数与最终随机数状态均逐项完全一致。验证报告和版本绑定元数据位于 `results/summary/checkpoint_validation*`。这项测试不能恢复此前丢失的生产采样结果。

中期诊断采用固定快照，Windows共享读取允许采样器继续轮转快照，不暂停或修改采样链：

```powershell
python benchmark/freeze_baum_interim.py
Rscript benchmark/export_baum_interim.R
python benchmark/diagnose_baum_interim.py
```

诊断与停止筛查方案在数值诊断前写入该轮 `plan.json`；保留原定2500次丢弃，其他窗口仅作敏感性分析。逐轮结果位于 `results/interim_baum/`，最新可读报告为 `docs/BAUM_INTERIM_DIAGNOSTICS.md`。这些记录不构成前瞻性注册，也不以阳性发现数量决定停止。终态验证保留中期发现的全部六项全局轨迹，包括潜在替代效应均值。

稿件编译器依次从 `METABOBOUND_TECTONIC`、运行目录 `tools/tectonic/tectonic.exe`、PATH及历史环境位置查找。当前任务保留了经过编译验证的本地副本，避免应用升级移除旧环境目录后影响最终稿件生成。

新增13项评分与置换敏感性分析、5个数据视图各200次随机标签校准，以及三个完整特征表的metapone和双离子模式mummichog。结果见 `docs/EXTENDED_VALIDATION.md`。

原生全表BAUM使用COVID、海马和丘脑各两条5000次链，种子42和2026；进度与终态见 `results/extended_validation/full_baum_status.json`。只使用完整保存且通过数值审计的终态输出。原作者统计量、完整图、默认超参数与官方采样器保持原样，区别于共同标准品面板的输入。

```powershell
Rscript benchmark/run_baum.R covid 5000 42
Rscript benchmark/run_baum.R covid 5000 2026
Rscript benchmark/run_baum.R hippocampus 5000 42
Rscript benchmark/run_baum.R hippocampus 5000 2026
Rscript benchmark/run_baum.R thalamus 5000 42
Rscript benchmark/run_baum.R thalamus 5000 2026
python benchmark/extended_validation.py sensitivity covid hippocampus thalamus standards_pos standards_neg
python benchmark/extended_validation.py calibration covid hippocampus thalamus standards_pos standards_neg
Rscript benchmark/run_panel_baselines.R covid metapone 4999 42 latest
Rscript benchmark/run_panel_baselines.R hippocampus metapone 4999 42 latest
Rscript benchmark/run_panel_baselines.R thalamus metapone 4999 42 latest
python benchmark/run_mummichog.py thalamus
python benchmark/validate_baselines.py
python benchmark/validate_diagnostics.py
python benchmark/summarize_extension.py
```

已存在的完整BAUM输出不会被覆盖。六条全表链结束后，`finish_full_benchmark.py`执行逐变量诊断、审计、论文更新、PDF生成与研究包校验；任一失败会写入状态文件，不会标记为完成。

```powershell
python benchmark/finish_full_benchmark.py
```

该控制程序用于接续已启动的本地计算。日志保存在任务运行目录的 `baum_full/`；完成后原生采样日志会复制到各结果目录。生成后的PDF页图保留供最终人工检查。重新部署时应先按下文准备环境，并配置控制程序中的Tectonic位置。

本目录执行真实公开 LC-MS 分析。最终主分析与历史试跑、名称初筛结果分别保存。

## 已使用的研究与实验单位

| 研究 | 分析 | 生物学单位 |
|---|---|---|
| ST001849 | 基线 ICU 关联，作者预处理特征 | 269 名受试者，每人一个基线样本 |
| ST001637 | 海马、丘脑；3 周与16 周 | 每个区域32只动物；不同区域共享动物 |
| ST001637 AN002675/676 | 标准品支持的 HILIC 子集 | 同一批动物的两种技术测量 |
| MTBLS59 | 苹果 control 与 group1 | 10个对照与10个独立加标提取物 |

未把小鼠的不同区域、离子模式或苹果的三个加标浓度组当作额外独立样本。

## 环境与输入

测试环境为 Windows、Python3.12.10、R4.6.2；核心依赖见 requirements-tested.txt。BAUM0.1.0、metapone1.20.0、mummichog2.7.0均已实际运行。

在项目根目录运行以下命令准备环境；该步骤需要已安装 Python、R 和 git：

```powershell
powershell -ExecutionPolicy Bypass -File benchmark/bootstrap.ps1
```

脚本使用项目内 `.runtime/` 安装依赖。已有本次下载数据时直接使用快照；从在线数据库重新构建化学映射会产生新的参考版本。严格复现本次数字应使用配套数据快照及其校验清单。

后续命令中的python应使用`.runtime/core_env/Scripts/python.exe`，或先激活该环境。

`acquire.py`下载原始公开处理表；`export_author.R`从固定提交的 BAUM 源仓库导出原生特征图；`export_spike.R`导出官方 BioMark 对象；`prepare.py`解析原始 mwTab 并核对元数据；`standard_panel.py`构建初始名称/质量候选并应用结构审计。

## 主分析

```powershell
python benchmark/run_real.py covid hippocampus thalamus standards_pos standards_neg --permutations 4999
python benchmark/v020_simulation.py
python benchmark/run_mummichog.py standards_pos standards_neg covid hippocampus
python benchmark/identity_validation.py
```

结构审计使用确切 InChIKey→UniChem/HMDB→冻结 KEGG 交叉表。未知链接与查询失败保留为未核实；有明确结构矛盾的 Arabitol 行已排除。只用结构交叉证据支持的身份做回顾性揭示。标准品面板不是全部测量代谢物的完整真值。

## 官方工具对照

以下以已安装 Rscript 为例。Windows中R没有进入PATH时，使用其绝对路径调用。

```powershell
Rscript benchmark/run_panel_baselines.R standards_pos BAUM 20000 42
Rscript benchmark/run_panel_baselines.R standards_pos BAUM 20000 2026
Rscript benchmark/run_panel_baselines.R standards_neg BAUM 5000 42
Rscript benchmark/run_panel_baselines.R standards_neg BAUM 5000 2026
Rscript benchmark/run_panel_baselines.R standards_pos metapone 4999 42 latest
Rscript benchmark/run_panel_baselines.R standards_neg metapone 4999 42 latest
```

BAUM使用官方采样器与默认模型超参数、均匀候选先验，丢弃前半链。其结果为代谢物后验概率，不能当作通路p值。全表50步运行仅用于测时，未当作完成的全表BAUM对照。

metapone使用官方1.20.0检验核心；适配器只替换候选匹配入口，以便共享同一候选图。其原生特征置换、权重与检验保留。提供图边的标记不是物理加合物鉴定。mummichog使用原生质量匹配和官方通路检验，故它的候选层并未被强行替换。

三种工具的零假设与输出不同，发现数量不等于准确率。完整逐通路对照、原生p值、plus-one数值及共同通路族调整结果均保留。

## 汇总与校验

```powershell
python -m unittest discover -s tests -v
python benchmark/validate_baselines.py
python benchmark/summarize.py
python benchmark/build_manuscript_numbers.py
python benchmark/figures.py
```

最终BAUM结果优先选择成对完成的最长链。验证器检查z样本、计数轨迹、PIP的一致性及后验匹配行和；独立重算metapone观测权重。个别PIP混合的不确定性与全局诊断分开报告。

结果组织：

- `results/real/`：最终真实LC-MS主分析；`results/simulation_v020/`：2800次模拟。
- `results/baselines/`：各工具完整输出，按工具、数据和采样长度分开。
- `results/summary/`：最终共同输入比较、诊断和数值审计。
- `results/identity/`：结构支持身份揭示与独立加标化学面板。
- `results/legacy_name_panel/`：结构审计前的负离子结果，仅供追溯。
- `data/reference/`：数据库快照、完整106条标准品资格表、结构查询结果。

## 稿件与复现范围

英文正文和补充材料位于 `manuscript/`，图表有PNG与SVG版本。数字由结果文件自动生成，避免手工转录。

已完成三种全表视图、每种两条5000次原生BAUM链及逐变量诊断；完整结果与采样限制见补充材料和results/summary/full_table_counts.csv。前瞻性化学采集与跨操作系统冷安装不属于本次计算验证。公开软件仓库、永久DOI、作者信息、基金及利益冲突声明由正式提交阶段补齐。


全表扩展：原生BAUM、全表metapone及双模式mummichog的最终结果见 `results/summary/full_table_comparison.csv`；补充数值验证见 `docs/EXTENDED_VALIDATION.md`。所有原生BAUM后验解释同时保留有效样本量、链间差异和收敛筛查结果。
