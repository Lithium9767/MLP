# GvpA 潜在功能区域识别与多源证据整合

天津大学《机器学习综合实践》课程项目 · **G24** · **GV01-03**

> 项目交付：[最终报告 PDF](reports/final/report.pdf) · [答辩演示文稿 PPT](reports/final/report.pptx) · [成员与分工](members.md) · [课程包与校验索引](support/course_delivery.md)

## 1. 项目简介与核心结论

天然 GvpA 气囊蛋白序列缺少可靠的功能正负标签。本项目构建了「**同源防泄漏划分 → 局部窗口无监督模式发现 → 结构与进化保守性映射 → 匹配对照残基扰动检验**」的完整分析管线，围绕三项研究问题（RQ1–RQ3）得出以下冻结结论：

| 研究问题 | 方法与实验设定 | 核心量化结论 | 详细结果 |
| --- | --- | --- | --- |
| **RQ1：区域稳定性与定位** | 冻结 ESM-2（480 维）核心居中 + 10 aa 窗口（步长 5）+ 两层谱聚类（3×2），在 5,276 个保留窗口上对比三种方案 | **分层六簇**的重拟合 ARI 中位数为 **0.800**，定位 MAE 为 **2.477** 残基。全局六簇为 0.723 / 2.489，全局十二簇为 0.754 / 2.869。表征消融中，组成基线、原始 ESM-2 和核心居中表征的定位 MAE 分别为 12.024、4.692 和 2.477。 | [三方案配对结果](reports/M3/spectral_hierarchy_runs/paired/summary.json) |
| **RQ2：结构与进化保守性** | 将 17,451 个窗口（174,510 条残基记录）连到原序列、PF00741 HMM 与 PDB 7R1C 作者链 N，结合 MAFFT 保守性和 17 条文献与结构来源记录核对 | 六簇在发现集分别对应 α1 主体（12–20）、α1–β1 交界（18–27）、β1 至转折（29–38，HMM/MAFFT 保守性均为 0.870）、β2 后段（41–50）、α2 前段（48–57）及 α2 后段（53–62）。 | [六区域证据报告](reports/M3/c_rq2_evidence_final_20261130.md) |
| **RQ3：模型扰动响应** | 冻结表示残基扰动 + 同序列相近位置层无放回匹配对照 + BH 多重校正 + 同源组整块重抽样（95% CI） | **α1 主体（簇 3）**在发现集（−0.04867）与保留集（−0.04382）均呈稳定负效应（窗口变体 6/6，q = 0.00133）。**α1–β1 交界（簇 2）**两队列均仅 2/6 通过，判为弱证据。 | [四项主检验表](support/E/formal_baseline.csv) · [报告源码](reports/final/report_source.md) |

**数据规模与防泄漏划分**。2,078 条候选序列中 2,076 条通过质控（478 个 MMseqs2 同源组，序列一致性与覆盖阈值均为 0.8）。主分析发现集 1,202 条 / 275 组，保留集 519 条 / 118 组，跨侧同源组交集为 0。另有 355 条特殊队列序列用于敏感性分析。519 条主保留序列已经用于方案比较。[数据卡](data/dataset_card.md)

## 2. 仓库目录结构

```text
MLP/
├── data/                    # 数据卡、冻结划分清单 (split_manifest.csv) 与敏感性清单
├── preprocessing/           # 序列质控、MMseqs2 同源分组与发现/保留划分代码
├── bioinformatics/          # PF00741 扫描和 PDB 7R1C 坐标映射
├── features/                # 10 aa 滑动窗口构建与核心居中 ESM-2 特征处理
├── models/                  # 分层谱聚类拟合与近邻加权迁移
├── src/experiments/MLP-E/   # 残基扰动、无放回匹配对照与统计检验代码及测试
├── configs/                 # 冻结实验配置文件（参数与随机种子）
├── scripts/                 # 实验运行、模型导出、对比消融与绘图脚本
├── results/                 # 数据审计、旧 HDBSCAN 混杂基线及结构映射汇总结果
├── reports/                 # M1–M4 阶段报告、HMM/MAFFT 保守性图表与 final/ 答辩材料
├── support/                 # 复现校验脚本 (verify_package.py)、证据表与课程交付索引
└── tests/                   # 数据、坐标与模型流程自动化测试
```

## 3. 环境配置与命令行复现

同源划分种子为 `42`（`homology-8b9005e2d9-s42`），分层谱聚类冻结参数种子为 `42`，8 次同源组重拟合种子为 `9101–9108`。扰动匹配对照固定 2,000 次抽样与种子 `42`。[锁定配置](configs/m3_spectral_comparison.json)

### 3.1 复现 RQ1 分层谱聚类与三方案对比（Python 3.14）

将 D v3 交接包解压到示例路径 `../D_v3`，在仓库根目录运行。

```powershell
python -m pip install -r requirements-m3-spectral.txt biopython==1.88 matplotlib==3.10.8
python support/verify_package.py --package-root "../D_v3" --source . --replay ../D_MAIN_REPLAY
```

### 3.2 复现 RQ3 残基扰动四项主检验（Python 3.13）

在单独的 Python 环境中安装依赖，将 E 修订包解压到示例路径 `../E_revision`。

```powershell
python -m pip install -r src/experiments/MLP-E/requirements-replay.txt
python src/experiments/MLP-E/tests/run_tests.py
python src/experiments/MLP-E/scripts/replay_revision.py --inputs "../E_revision/inputs" --output ../E_REPLAY
```

### 3.3 运行仓库自动化测试

```powershell
python -m pytest tests
```

## 4. 团队成员与分工

本组 5 名成员分工协作、交叉复核，负责数据工程、生物信息与结构、表示学习与聚类、扰动检验，以及项目统筹与报告。文件哈希与课程提交包说明见交付索引。[成员贡献](members.md) · [课程交付索引](support/course_delivery.md)
