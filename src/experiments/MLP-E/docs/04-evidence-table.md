# 区域级 / 残基级证据表规范（与 C 合表）

**对应验收**：M4 第 3 条（"C/E 交付区域级和残基级证据表，逐条关联保守性、
可映射实验、结构和扰动，注明支持、冲突和缺失"）+ RQ3。

**核心约束**：证据表是"证据清单"，不是"结论清单"。缺失就写缺失，
冲突就写冲突，不能只留支持的位点。

---

## 1. 位点级表 `E_residue_evidence.csv`

以 C 原表为底表。实际主键为 `(split, archived_label, 7r1c_author_residue_number)`，合并后保留 262 个原键及原有顺序。

| 列 | 含义 | 提供方 | 缺失时 |
|---|---|---|---|
| `archived_label` | 归档簇号，正式候选为 2 / 3 | A/C | 不允许缺失 |
| `ref_pos` | 7R1C 编号 | C | 不允许缺失 |
| `conservation_score` | 保守性（0–1，方法注明） | C | 留空 |
| `coverage` | 该位点在队列中的映射覆盖率 | C | 留空 |
| `n_mutations` | 可核验文献突变数 | C | 0 |
| `n_loss` / `n_neutral` | 失活 / 中性表型计数 | C | 0 |
| `mutation_sources` | `PMID:...; ...` | C | 空串 |
| `contact_partners` | 结构接触伙伴 | C | 空串 |
| `min_distance` | 最近接触距离（Å） | C | 留空 |
| `effect_dz` | 该位点扰动位移（位点等权前值） | **E** | 留空 |
| `min_p` | 位点级 plus-one p | **E** | 留空 |
| `n_windows` | 覆盖该位点的候选窗口数 | **E** | 0 |
| `evidence_status` | `support / conflict / weak / missing` | 规则判定 | — |
| `rule` | 判定理由（人可读） | 规则判定 | — |
| `n_evidence_types` | 有证据的证据类型数（0–4） | 规则判定 | — |
| `e_match_fraction` | 该 band 的匹配率（< 0.8 直接判 `inconclusive`） | **E** | — |
| `e_p_adjusted` | 4 个正式检验的 BH 校正 p | **E** | — |

区域和残基表共用 `src/status.py::resolve`。有评分且在候选区间内的位点继承区域级判定和校正 p 值。候选区间外记为 `outside_candidate_band`，区间内缺分值记为 `missing`。

---

## 2. 区域级表 `E_region_evidence.csv`

| 列 | 含义 |
|---|---|
| `cluster` | 候选簇 |
| `n_positions` | 区间内位点数 |
| `n_support / n_conflict / n_weak / n_missing` | 四类状态计数 |
| `mean_effect_dz` | 区域平均扰动效应 |
| `mean_conservation` | 区域平均保守性 |
| `n_positions_with_mutation` | 有文献突变的位点数 |
| `n_positions_with_contact` | 有结构接触的位点数 |

区域结论的措辞由四类计数的相对关系决定：

- `support` 占多数且 `conflict` 少 → "多源证据一致支持该区域参与结构作用"
- `support` 与 `conflict` 并存 → "证据不一致，保留候选解释"
- `missing` 占多数 → "证据不足，不作功能推断"

---

## 3. 与 C 的合表流程

```text
C 交付：c_residue_evidence.csv
                    ↓（键：split + archived_label + 7r1c_author_residue_number）
E 交付：四份正式检验摘要、四份逐位点分数及窗口敏感性
                    ↓（逐组更新 C 原表的 E 字段）
E 运行：python scripts/export_revision.py --inputs ... --formal ... --output ...
                    ↓
C 复查：映射与编号（签字）
D 复查：评分与对照（签字）
A 汇总：写入 RQ2/RQ3 正文
```

规则：
1. 按 C 原表行序写回。丢键、加键、重复键或者非目标单元格改变时停止交付。
2. 编号系统不一致（HMM vs 7R1C）直接报错，不做自动换算。
3. 同一 C 主键的文献突变汇总原样保留。
4. 每个位点至少写清"缺哪一类证据"，而不是简单留空。

---

## 4. RQ3 图表规格

**主图（残基轨道图）**，横轴 7R1C 位点，三行共享坐标：

1. `effect_dz` 折线/柱 + 显著位点标记；
2. 保守性色带（连续）；
3. 证据条：失活突变、结构接触、状态颜色（support / conflict / weak / missing）。

要求：
- 图注写明候选区间、队列、n_sequences、匹配率；
- `missing` 位点用灰色，不省略；
- α1 候选的弱证据必须出现在同一张图上，不能挪到附录。

**对照图（零分布）**：观测值竖线 + 实际置换分布直方图，
标注 `p`、`1/(n+1)` 下限、效应量。**不要**画正态拟合曲线（上一轮被点名）。

---

## 5. `support/` 清单

```text
support/E/
├── interface/E_interface_check.json + receipt
├── perturb/E_residue_null_cluster3.json
├── perturb/E_residue_null_cluster2.json
├── perturb/E_perturb_summary_cluster3_validation.json
├── perturb/E_perturb_summary_cluster2_validation.json
├── sensitivity/E_shift_*.json
├── sensitivity/sensitivity_matrix.csv
├── evidence/E_residue_evidence.csv / .md
├── evidence/E_region_evidence.csv
├── figures/RQ3_residue_track.pdf|png
├── figures/RQ3_null_distribution.pdf|png
└── README.md（每份文件的生成命令与 commit）
```

每份 JSON 旁边必须有对应的 `*_receipt.json`；没有收据的结果不进 `support/`。

---

## 6. 复核签字

| 项 | 复核人 | 结论 | 日期 |
|---|---|---|---|
| 坐标映射与编号（表 1 列 1–11） | C | | |
| 扰动评分与对照构造（表 1 列 12–14） | D | | |
| 证据表与 RQ3 图一致性 | A | | |
