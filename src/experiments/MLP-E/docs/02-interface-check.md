# 小样本接口检查｜11-30 至 12-01

**目的**：在花算力跑正式扰动之前，用一小撮序列证明
`token ↔ 原始残基 ↔ 窗口 ↔ PF00741 HMM ↔ 7R1C` 这五套编号在 E 这边读的是同一套。
**非目的**：不产生任何结论、不评估候选、不替代 C/D 的复核。

> 上一轮交付包被打回的核心原因之一，就是坐标层级没对齐就往下算了。
> 这一步的产出是"可以开跑"的凭证，不是结果。

---

## 1. 输入五表

| 表 | 必需列 | 提供方 | 说明 |
|---|---|---|---|
| `windows.csv` | `sequence_id, homolog_group, split, start, end, window_len, window_id, cluster, mapping_coverage, accepted` | D | `start` 为 1-based，`window_len=10`，起点须在 5 aa 网格上 |
| `residues.csv` | `sequence_id, res_index, aa, hmm_pos, ref_pos, mapped` | C | `res_index` 1-based 全长；`hmm_pos`、`ref_pos` 可为空 |
| `scores.csv` | `sequence_id, start, window_len, dz` | D | 覆盖全部候选序列的网格起点；平移敏感性需额外提供平移表 |
| `candidates.csv` | `cluster, region_name, hmm_start, hmm_end, ref_start, ref_end, definition_sha` | C/A | 只登记已定位簇 |
| `groups.csv` | `sequence_id, homolog_group` | B/D | 用于同源组 bootstrap |

---

## 2. 九项检查

| # | 检查 | 断言 | 失败含义 | 责任方 |
|---|---|---|---|---|
| 1 | `sequence_coverage` | 窗口引用的序列全部在残基表；每条序列 `res_index` 从 1 开始 | 窗口表与残基表不是同一批序列 | D |
| 2 | `window_bounds` | `start ≥ 1`、`end ≤ 序列长度`、`end-start+1 == window_len` | 窗口越界或长度定义不一致 | D |
| 3 | `mapping_coverage` | 用残基表重算的覆盖与窗口表登记的 `mapping_coverage` 一致（1e-6） | 覆盖字段与映射表脱节 | C |
| 4 | `start_grid` | `(start-1) % 5 == 0` | 起点基准（0/1-based）或步长不对 | D |
| 5 | `hmm_mapping` | 已映射残基 `hmm_pos` 在范围内且同序列不重复 | HMM 列错位或重复 | C |
| 6 | `reference_mapping` | `mapped=True` 的位点必须有 `ref_pos ≥ 1` | 7R1C 映射缺失 | C |
| 7 | `split_leak` | 同源组不跨 discovery/validation；序列不跨集合 | 泄漏 | B |
| 8 | `candidate_coverage` | 每个出现在窗口表的簇都有候选定义 | 其余四簇（0/1/4/5）未评估属正常；候选簇 2/3 缺失才是问题 | C/A |
| 9 | `score_coverage` | 候选窗口 ≥ 99% 能在打分表取到有限 Δz | 打分表没覆盖冻结窗口 | D |

判定：任一项 `fail` → 不许开跑；只有 `warn` → 记录原因后可开跑。

---

## 3. 小样本方案

不跑全量，只跑一个能暴露坐标问题的最小集合：

- **20 条序列**，覆盖 discovery / validation 两个集合，至少 2 个同源组；
- **≥ 50 个窗口**，cluster 3 与 cluster 2 各有；
- 刻意包含：1 条含未映射残基的序列、1 个 partial 窗口、1 个覆盖 < 0.8 的窗口；
- 用真实残基表，不用演示数据。

预期结果：`overall=pass`（或仅第 8 项 `warn`，且能解释为 cluster 0/2 未定位）。

---

## 4. 运行

```bash
python run_e.py interface-check \
  --windows  <C/D 冻结的 windows.csv> \
  --residues <C 的 residues.csv> \
  --scores   <D 的 scores.csv> \
  --candidates <候选定义.csv> \
  --out out/interface
```

输出：

- `E_interface_check.json`：总体状态 + 9 项检查的明细与反例（各 5 条）；
- `E_interface_check_receipt.json`：命令、commit、环境、输入输出 SHA-256。

存入 `support/` 的路径：`support/E/interface/E_interface_check.json`。

---

## 5. 失败处置

| 失败项 | 先找谁 | 需要对方给什么 | 处理时限 |
|---|---|---|---|
| 1, 2, 4, 9 | D | 重导窗口表 / 打分表；确认 `start` 基准与网格 | 12-01 12:00 前 |
| 3, 5, 6 | C | 映射表补 `hmm_pos` / `ref_pos`；核对覆盖算法 | 12-01 12:00 前 |
| 7 | B | 同源组划分表；确认无跨集合组 | 11-30 当天 |
| 8 | A/C | cluster 3/2 候选定义；其余四簇书面确认"不进入结论" | 12-01 12:00 前 |

跨过时限仍未解决 → 该项写入验收清单"未通过"，不阻塞其他项，但正式结论里对应簇标 `inconclusive`。

---

## 6. 记录模板（贴进启动会纪要）

```
接口检查：overall=pass  fail=0  warn=1（cluster 0/2 未定位，已确认不进入结论）
输入：windows sha256=...  residues sha256=...  scores sha256=...
环境：Python 3.13.x / numpy ... / pandas ...
执行人：E  时间：2026-12-01 10:2x  复核：C（坐标接口）/ D（打分覆盖）
```
