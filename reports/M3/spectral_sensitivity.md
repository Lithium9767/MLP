# 分层谱聚类的窗口宽度与特殊队列检查

## 8、10、12 和 15 aa 宽度

在同一主队列、相同 ESM-2 嵌入、步长 5 和至少 80% 可映射的规则下重新切窗。谱聚类均先分三个大区、各区再二分，PCA20、图和迁移近邻均为 15。除宽度及其对应的最少映射残基数，各项参数一致。10 aa 的窗口、表征和标签逐项对上历史归档。

| 宽度 | 验证合格窗口 | 成功重拟合 | ARI 中位数 | 定位 MAE（残基） | 同起点 MAE（残基） |
|---|---:|---:|---:|---:|---:|
| 8 aa | 5,211 | 4/8 | 0.601 | — | — |
| **10 aa** | **5,276** | 8/8 | 0.800 | **2.477** | **2.501** |
| 12 aa | 5,039 | 8/8 | 0.703 | 2.552 | 2.564 |
| 15 aa | 4,876 | 8/8 | **0.876** | 2.490 | 2.577 |

15 aa 在重拟合时分组更一致，10 aa 合格窗口更多，定位稍准。将比较限制在四种宽度都保留的 4,690 个验证窗口起点，两者的 ARI 为 0.781 和 0.873，定位误差为 2.501 和 2.577 个残基。这个检查控制了序列和窗口起点，各宽度仍使用相应的窗口中心。保留原 10 aa 作为定位主方案，记录 15 aa 的稳定性优势。

8 aa 在全发现集拟合产生只有 17 个训练窗口的大区，低于后续 PCA20 所需的 21 个窗口。8 次重拟合仅 4 次成功，ARI 来自其中 6 对。其余宽度使用完整 28 对，失败原因和条件得分均保留。[宽度汇总](spectral_sensitivity_runs/widths.csv) · [逐对得分](spectral_sensitivity_runs/width_pairwise.csv) · [运行记录](spectral_sensitivity_runs/receipt.json)

## 特殊队列向原六簇迁移

在 M2 已保留的队列中补算 104 条序列的固定 ESM-2 嵌入。使用冻结坐标、10 aa 窗口和只用发现集主队列拟合出的同一六簇模型。按序列 ID、序列 SHA-256 和同源组核对，与发现集主队列无重叠。所有特殊队列序列达到 HMM 核心锚点要求且都有至少一个合格窗口。

| 既有保留队列 | 序列 | 同源组 | 合格窗口 / 全部窗口 | 定位 MAE（残基） |
|---|---:|---:|---:|---:|
| 主队列 | 519 | 118 | 5,276 / 12,902 | 2.477 |
| 仅 partial | 13 | 6 | 131 / 350 | 2.511 |
| 仅类型冲突 | 78 | 41 | 776 / 2,100 | 2.401 |
| 同时 partial 和类型冲突 | 13 | 9 | 134 / 290 | 2.549 |

各队列误差数量级相近。partial 两组只有 6 和 9 个同源组，结论限于本批序列。不同队列可能共享验证侧的同源组。误差只在通过结构映射筛选的窗口上计算，并未覆盖蛋白所有位置。类型冲突队列的定位结果用于敏感性分析，家族归属和功能仍需独立证据。[各队列六簇计数](spectral_sensitivity_runs/sensitivity_cohorts.csv) · [嵌入收据](spectral_sensitivity_runs/embedding_receipt.json)

## 复跑

使用 D 交付包中的实际目录，运行 `src/scripts/m3_spectral_sensitivity.py`。需要 Python 3.14.3、NumPy 2.4.2、SciPy 1.17.1、scikit-learn 1.8.0 和 Biopython 1.88。104 条序列可用已校验的缓存，重算时使用 `m3_spectral_sensitivity_inputs.py` 和嵌入收据的原 Torch 环境。

解压交付包时，两个入口从包根的 `source_commit.txt` 读取基线提交，并在收据中记录实际脚本的 SHA-256。Git 工作区则读取实际 HEAD。

```text
python src/scripts/m3_spectral_sensitivity.py --metadata data/gvpa_v1/metadata.csv --split-manifest data/gvpa_v1/split/split_manifest.csv --coordinates data/m2/hmm_coordinate_map.csv --reference data/m2/7r1c_residue_hmm_map.csv --discovery data/discovery/prepared --discovery-mapping data/discovery/residue_reference_mapping.csv --discovery-embeddings data/discovery/embeddings --validation data/validation/prepared --validation-mapping data/validation/prepared/accepted_reference_mapping.csv --validation-embeddings data/validation/embeddings --sensitivity-embeddings data/sensitivity/embeddings --output D_SENSITIVITY_REPLAY
```

首次启动发现用于谱聚类的 Python 缺 Biopython，接入 1.88 后继续。首轮程序遇到 8 aa 全量拟合失败而中断，补上失败记录后按同一配置重跑。完整逐序列覆盖表随本地交付包归档。
