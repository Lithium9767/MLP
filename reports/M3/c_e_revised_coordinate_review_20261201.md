# C 组坐标复核｜E 技术修订结果

2026 年 12 月 1 日。**新版两张表的坐标与 C 引用核验通过。** 本次收到的是带成品与收据的 `MLP_E_技术修订交接_20261130.zip`，SHA-256 为 `90710c658a6c9bcd98935e1aaf4d349276644df5116760f6fa897ea150d73c48`。131 项清单哈希通过。E 使用的两张 C 输入表与 PR #25 提交 `dcd92ad` 的文件逐字节相同。评价规则仍待 A 签核。[C 版本索引](c_rq2_20261130/version_index.md) · [第一次复核](c_e_coordinate_review_20261201.md)

## 坐标与引用

| 检查 | 结果 |
| --- | --- |
| 12 行区域表 | 按 `(split, cluster)` 与 C 一一对应。簇名、7R1C 作者区间及 C 窗口数全部相同。β2 后段在发现集为 41–50，在留出集为 40–49。留出集 40–49 区间的 4,304 条计分记录也与汇总相符。 |
| 262 行残基表 | 按 `(split, archived_label, author_chain, author_pos)` 核对，无丢失、新增或重键。C 原有坐标、保守性、结构及文献 ID 逐格相同。183 行其他簇记录原样保留。 |
| 簇 2 和簇 3 | 分别使用 7R1C 作者链 N 的 18–27 和 12–20，两队列边界一致。38 个区间内行的平均原始分数和支持序列数均与输入相符。41 个候选区间外行保留 C 信息，标为 `outside_candidate_band`，E 分数和对照留空。 |
| 整合区域来源 | E 区域表提供评估摘要，C 的覆盖、结构和文献 ID 继续在对应区域表中保存。两张区域表可按队列和簇号一一合并。已生成保留全部来源列的 12 行团队审阅版。 |

两套 E 底表的输入 ID 和同源组与 C 的冻结队列一致。所有已有 E 评分的序列／参考位点键都能在相应队列的映射中找到。合表时保留 [C 区域基准](c_rq2_20261130/c_region_coordinate_evidence.csv)、[C 残基基准](c_rq2_20261130/c_residue_evidence.csv) 和 [公开结构与实验来源](c_rq2_20261130/published_residue_evidence.csv)。

## 判定层级与验收

四项区域判定与残基表区间内所附的区域状态相同。保守性、已发表结构和实验结果保留各自的证据范围。

残基表的 `e_perturbation_score` 是对应位置的平均分数。`e_matched_control_score`、`e_p_adjusted` 和 `e_result_status` 分别沿用该区域的对照均值、BH 校正 q 和区域判定。结果以队列内的坐标带为单位解释。两个候选在留出队列使用同一套位点评分，以各自区间取值。原有 519 条留出序列已有评估记录，补充 mask 尚缺全队列结果。A 签核后再定 RQ3 的汇报口径。

## 结果文件和来源版本

| 交接包内文件 | SHA-256 |
| --- | --- |
| `results/evidence/regions/E_region_evidence.csv` | `41e2efe98107d56ba137e49fd5d27c53158ce493e5dc4271c7e9d33b158915cd` |
| `results/evidence/E_residue_evidence.csv` | `cd4b67ab4b44473cc88089052556471e249a69966088d1c46e9ce98e005785e8` |
| `results/evidence/export_validation.json` | `c4d964fe9c43e6d564249c198e9c9ea4af32bcfe5d6444c5e1fa240f6d7fcb45` |
| `results/evidence/regions/E_region_report_receipt.json` | `35ab163e8cb54bafbb9104ba121eab338e15c1bdd6c82e6dafdc5438c50ddd69` |

四份残基合表收据和一份区域报告收据的输入、输出字节数及哈希均已核对。收据的 Git 提交项为空，当前版本可以通过 ZIP 和源码清单的哈希追溯。正式检验表的匹配率包含相邻位置层回退，需随对照规则说明。C 已核对坐标、范围和来源引用，E 的评分与对照由 D 按分工复核，A 负责评价规则签核。
