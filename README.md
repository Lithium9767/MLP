# GvpA 候选结构区域识别与多源证据复核

天津大学机器学习综合实践 · G24 · GV01-03

天然 GvpA 序列缺少可区分功能的可靠标签。本项目以局部窗口的分组、7R1C 结构定位和匹配对照下的模型扰动为三项研究任务。M2 的冻结数据已由 A 验收，最终答辩材料采用 2026 年 12 月 1 日的回顾性冻结口径。[M2 验收 #15](https://github.com/Lithium9767/MLP/issues/15) · [成员与分工](members.md) · [课程交付安排](docs/plans/2026-11-29-final-presentation-plan.md)

## 主要结果

| 研究问题 | 冻结结果 | 证据入口 |
| --- | --- | --- |
| RQ1 区域分组与定位 | 10 aa 分层六簇在 5,276 个已评估保留窗口上的重拟合 ARI 中位数为 0.800，定位 MAE 为 2.477 个残基。全局六簇为 0.723 / 2.489，全局十二簇为 0.754 / 2.869。 | [配对比较](reports/M3/spectral_hierarchy_runs/paired/summary.json) · [重拟合与参数](reports/M3/spectral_handoff.md) |
| RQ2 结构与保守性 | 六簇可定位为候选结构区。β1 至转折的 29–38 位，两种比对的平均保守性均为 0.870。α2 后段使用核心外 MAFFT 补充。 | [六区域结果](reports/M3/c_rq2_evidence_final_20261130.md) · [版本索引](reports/M3/c_rq2_20261130/version_index.md) |
| RQ3 模型扰动 | α1 核心在发现与保留队列的效应分别为 −0.04867 与 −0.04382，窗口变体均为 6/6。α1–β1 交界两个队列均为 2/6，证据弱。 | [四项主检验](support/E/formal_baseline.csv) · [区域证据](support/E/E_region_evidence.csv) · [最终报告 §4](reports/final/report_source.md#4-rq3α1-核心呈稳定负向效应过渡区证据较弱) |

发现集主队列 1,202 条，保留集主队列 519 条，跨两侧同源组交集为零。保留主队列已参与模型对照，另有 104 条特殊保留序列用于敏感性。新同源组的独立确认继续跟踪。六区指具有不同参考位置的候选结构区域，模型位移指标适用于冻结的表示模型和匹配对照。[保留队列使用记录 #27](https://github.com/Lithium9767/MLP/issues/27)

## 目录

| 路径 | 内容 |
| --- | --- |
| [data/](data/) | 数据卡、冻结划分和公开清单。大文件按版本从团队交接包获取。 |
| [preprocessing/](preprocessing/) · [bioinformatics/](bioinformatics/) | B 质控和同源组划分，C 的 PF00741 与 7R1C 坐标检查。 |
| [features/](features/) · [models/](models/) · [configs/](configs/) | 窗口构建、居中特征、分层谱聚类和冻结配置。 |
| [scripts/](scripts/) · [experiments/](experiments/) · [tests/](tests/) | 复现入口、版本台账与测试。 |
| [src/experiments/MLP-E/](src/experiments/MLP-E/) | E 的扰动和匹配对照源码、运行说明及主统计依赖。 |
| [results/](results/) · [support/](support/) | 数据审计、旧 HDBSCAN 对照、E 的紧凑证据表和复跑核验。 |
| [reports/](reports/) | M1–M4 的报告与结果索引，以及 [最终 PDF、PPT 和讲稿](reports/final/)。 |

Git 目录保留旧复跑入口和收据引用使用的相对路径。课程包把代码和依赖放入顶层 `src/`，报告、PPT 和成员表在 ZIP 顶层。答辩 PDF 和 PPT 与 `bcfbb07` 的归档字节一致。[课程包版本与材料入口](support/course_delivery.md)

## 复现 RQ1 分层谱聚类

用 Python 3.14.3。从团队交接取 `MLP_D_for_A_20261201_v3.zip`，核对下方哈希并解压到仓库之外的 `D_v3`。以下命令从本仓库根目录运行，示例使用 PowerShell。将输出设为新目录。

```powershell
python -m pip install -r requirements-m3-spectral.txt biopython==1.88 matplotlib==3.10.8
python support/verify_package.py --package-root ../D_v3 --source . --replay ../D_MAIN_REPLAY
```

脚本校验 D 包的 2,104 个文件，用本检出的配对入口重跑主比较，检查统计和交叉表，并生成主图。若要核对 D v3 原包本身，可在解压目录运行其中的 `python support/verify_package.py --replay D_MAIN_REPLAY`。D 的冻结模型参数种子为 42，八次同源组重拟合使用 9101–9108。数据划分版本为 `homology-8b9005e2d9-s42`，种子 42。[锁定参数](configs/m3_spectral_comparison.json) · [8/10/12/15 aa 和特殊队列](reports/M3/spectral_sensitivity.md)

## 复现 RQ3 四项主检验

另建 Python 3.13.9 环境。从团队取得 `MLP_E_技术修订交接_20261130.zip`，核对哈希并解压到示例路径 `../E_revision`。用于统计的分数和同源组文件在其中的 `inputs/`。主检验固定使用 2,000 次抽样和种子 42，分层数与种子的敏感性组合随结果表保存。

```powershell
python -m pip install -r src/experiments/MLP-E/requirements-replay.txt
python src/experiments/MLP-E/tests/run_tests.py
python src/experiments/MLP-E/scripts/replay_revision.py --inputs ../E_revision/inputs --output ../E_REPLAY
```

核对生成的 `formal_baseline.csv` 与 [归档主检验表](support/E/formal_baseline.csv) 的四行计数、效应和 q 值。最终报告还引用 E 的 12 月 1 日全队列 mask 对照。该轮的源码、环境锁及 `mask_vs_alanine.csv` 仍需从 A 的替换支撑材料前归档核对后纳入仓库。[E 方法与证据入口](support/E/README.md)

## 数据与完整性

数据基线为 `gvpa-recognition-c7f6f005d717`。代表集来自 NCBI RefSeq 及课程所用上游数据，2,078 条候选中 2,076 条通过质控。MMseqs2 用于同源组划分，原始输入与大体积评分随课程包和团队交接流转。[数据卡](data/dataset_card.md) · [B 交接 #24](https://github.com/Lithium9767/MLP/issues/24) · [C 坐标交接](reports/M3/c_rq2_20261130/version_index.md)

| 文件 | SHA-256 |
| --- | --- |
| [split_manifest.csv](data/splits/gvpa_v1/split_manifest.csv) | `0a6bd3b44d284a407e1cc9d5be758f0f9439c28395deb6d62d2c787f95341e9c` |
| MLP_D_for_A_20261201_v3.zip | `91445e5f25c7d7f36f8da86d564f52535784d55812c704b0b8c4c578b3dbab8b` |
| MLP_E_技术修订交接_20261130.zip | `90710c658a6c9bcd98935e1aaf4d349276644df5116760f6fa897ea150d73c48` |
| [report.pptx](reports/final/report.pptx) | `d0f5bf40234deedf7b09ad662b1715626da6ba1bc5f4f6795bb2267d810d40f0` |

```powershell
Get-FileHash data/splits/gvpa_v1/split_manifest.csv,reports/final/report.pptx -Algorithm SHA256
```
