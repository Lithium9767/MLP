# GvpA 谱聚类的输入对照

分层六簇保持同一套聚类流程，比较氨基酸组成、原始 ESM-2 窗口均值、减去同一蛋白 HMM 核心均值之后的 ESM-2 表征。原始 ESM-2 窗口均值相对组成基线的定位误差从 12.02 降到 4.69 个残基。中心化再降到 2.48 个残基，较原始均值低 **47.2%**，同时重拟合的分组稳定性有所下降。

| 输入表征 | 成功重拟合 | 三组共同成功的 6 对 ARI 中位数 | 定位 MAE（残基） |
|---|---:|---:|---:|
| 20 种氨基酸在窗口中的比例 | 4/8 | 0.127 | 12.02 |
| ESM-2 窗口均值 | 8/8 | **0.863** | 4.69 |
| ESM-2 窗口均值减去 HMM 核心均值 | 8/8 | 0.789 | **2.48** |

单独比较两组 ESM-2 时，可用全部 28 对重拟合。原始均值的 ARI 中位数为 **0.938**，中心化后为 **0.800**。ARI 衡量重拟合后是否仍把相同的验证窗口分到一起。原始均值分得更一致，中心化后簇标签对参考位置的指示更精确。28 对得分共享 8 次拟合，属于描述性比较。[实验汇总](spectral_ablation_runs/summary.json) · [逐对得分](spectral_ablation_runs/paired_refits.csv)

![三种窗口表征在相同分层谱聚类中的稳定性与定位误差](spectral_ablation_runs/representation_comparison.png)

## 组成基线的失败记录

12,175 个发现窗口只有 1,389 种不同的组成向量。三次重拟合分别产生只有 15、19、17 个窗口的大区，低于拟合 19 个 PCA 分量所需的 20 个窗口。另一次有 25 个窗口的大区，但向量全部相同。只打乱全发现集的输入行顺序，三次检查中有一次无法完成二分，另外两次与原分组的 ARI 为 0.201 和 0.131。当前组成基线对行顺序敏感，大量近邻距离相同是可能原因。全量组成模型仍能完成并计算定位误差。[逐次失败](spectral_ablation_runs/refit_failures.json) · [行顺序检查](spectral_ablation_runs/composition_order.csv)

## 分层定位检查

在验证集按全长、注释中的属名代理和 HMM 最后实际匹配残基之后的长度分别分层。后者用于描述 C 端尾段，包含核心之后的序列，不能单独确认延长段的生物学身份。

| 验证子集 | 序列数 | 同源组数 | 原始均值 MAE | 中心化 MAE |
|---|---:|---:|---:|---:|
| 全长 ≤100 aa | 121 | 16 | 10.38 | 3.28 |
| 全长 101–130 aa | 14 | 7 | 6.63 | 2.67 |
| 全长 >130 aa | 384 | 100 | 3.71 | 2.34 |
| Streptomyces 注释 | 291 | 74 | 3.72 | 2.31 |
| 其余有名称的注释 | 172 | 48 | 6.08 | 2.70 |
| HMM 核心后 ≤30 aa | 68 | 7 | 9.92 | 3.49 |
| HMM 核心后 31–70 aa | 66 | 17 | 9.38 | 2.97 |
| HMM 核心后 >70 aa | 385 | 100 | 3.71 | 2.34 |

中心化在记录的 9 个分层中均降低了定位误差，短序列改善尤其明显。分层之间可能共享同源组，全长和尾段长度也相关，这些结果只描述各组的定位表现。纳入的 519 条验证序列每条都有合格窗口。[完整分层数据与覆盖](spectral_ablation_runs/validation_strata.csv) · [后续的窗口宽度和特殊队列检查](spectral_sensitivity.md)

## 方法与复现

- 三种输入使用同一批结构映射筛选出的 10 aa 窗口，步长 5，至少 8 个残基可映射。发现集为 1,202 条序列、275 个同源组、12,175 个窗口。既有验证集为 519 条序列、118 个同源组、5,276 个窗口。跨集合的序列 ID、序列哈希和同源组均无重叠。
- PCA 与谱聚类每次仅在发现集拟合。先分三个大区，再分别二分，维持原有近邻图和冻结标签迁移。ESM-2 保持 PCA20。20 维氨基酸比例和为 1，保留 19 个可能独立的维度。三个方案全量拟合后，用发现集的簇内典型参考位置估计验证窗口位置，误差按同源组、序列、窗口逐级均衡。
- 重用原对照的 8 个种子，每次从 275 个训练同源组中抽 220 组。三组共用每次抽样。失败保留在分母中。中心化特征从原缓存逐元素重建，并复现发现集、验证集的历史标签及原分层六簇指标。本次属于已使用验证队列上的补充比较，验证的是分组和结构定位，功能仍需独立证据。

从仓库根目录运行以下命令。参数对应原实验归档，冻结的元数据与划分文件来自 M2。

```text
python scripts/m3_spectral_ablation.py --discovery core_anchor_mean_probe_run --discovery-mapping alignment_audit/residue_reference_mapping.csv --discovery-embeddings M3_FULL_DISCOVERY_20261022_001/embeddings --validation M3_SPECTRAL_VALIDATION_20261023_001/prepared --validation-mapping M3_SPECTRAL_VALIDATION_20261023_001/prepared/accepted_reference_mapping.csv --validation-embeddings M3_SPECTRAL_VALIDATION_20261023_001/embeddings --metadata gvpa_v1/metadata.csv --split-manifest gvpa_v1/split/split_manifest.csv --output M3_SPECTRAL_ABLATION_CHECK
```

[运行收据与哈希](spectral_ablation_runs/receipt.json) · [实验入口](../../scripts/m3_spectral_ablation.py)
