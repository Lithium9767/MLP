# PR: E 模块 — 残基扰动、匹配随机基线与证据表

**建议分支**：`feat/e-residue-perturbation`
**建议提交信息**：`feat(e): add residue perturbation, matched null and evidence tables`
**目录放置**：把整个 `MLP-E/` 放到仓库根下（建议改名 `e_analysis/`），不与其他模块冲突。

---

## 这个 PR 做了什么

对应最终汇报方案中 E 的 11-30 至 12-05 任务，以及 M4 的“冻结后残基扰动 + 匹配随机基线”验收条目。

1. **接口审计**：C 的坐标/标签包与 D 的窗口/特征包逐条比对（窗口键、序列哈希、同源组、区间、残基、标签、跨集合泄漏），并给出零模型的匹配可行性。
2. **特征复现**：用 D 的逐残基嵌入重建冻结窗口表示，与归档 `features.npz` 逐元素比对（12,175 + 5,276 窗口）。
3. **丙氨酸扫描**：单点突变 → 重算残基嵌入 → `Δz = 1 - cos(z_mut, z_wt)`，产出 `sequence_id, ref_pos, dz`。
4. **残基级匹配零模型**（主检验）：同序列、同 10 aa、同 5 aa 网格、同位置层抽样，plus-one p、同源组 bootstrap、Kish ESS、双侧 p。
5. **窗口级零模型**（辅助）、**位置平移敏感性**、**逐位点曲线**、**区域/残基证据表**。
6. 每个子命令写运行收据（commit/命令/环境/输入输出 SHA-256），JSON 严格化（NaN → null）。

## 怎么运行

```bash
python -m pip install -r e_analysis/requirements-e.txt

python e_analysis/run_e.py audit \
  --c-package <C 交接包> --d-package <D 交接包> --out out/real

python e_analysis/run_e.py verify-features --package <D 交接包> --out out/real

python e_analysis/run_e.py fetch-esm --dest .cache/esm2_t12_35M_UR50D --proxy <代理>

python e_analysis/run_e.py mutate-scan \
  --d-package <D 包> --c-package <C 包> \
  --model-dir .cache/esm2_t12_35M_UR50D \
  --split validation --cluster 3 --out out/E1/val_c3

python e_analysis/run_e.py residue-analyze \
  --residue-scores out/E1/val_c3/residue_scores.csv \
  --groups out/E1/val_c3/groups.csv \
  --cluster 3 --ref-start 12 --ref-end 20 \
  --control-start 12 --control-end 27 --n-strata 3 --out out/E1/val_c3
```

## 关键设计

| 项 | 选择 | 理由 |
|---|---|---|
| 主检验层级 | 残基级 | 5,276 个窗口来自 519 条序列，窗口高度重叠；窗口级 p 会高估独立性 |
| 零模型 | 同序列 + 同长度 + 同 5 aa 网格 + 同位置层 | 旧口径只匹配窗口数，未控长度与位置（技术核验第 1 条） |
| 分层数 | 3 层、`min_pool=3` | 实测：3 层时 100% 窗口有 ≥3 个对照；5 层仅 78.8%；10 层 9.7% 为零 |
| p 值 | plus-one，报 `1/(n+1)` 上界 | 禁止 `p=0`（技术核验第 2 条） |
| 对照区 | 默认排除两个候选 band 的并集（12–27） | 两个 band 相邻且重叠，own-band 口径会把他方富集区当对照 |
| 区间 | 同源组 cluster bootstrap | 同源组内序列不独立 |
| 有效样本量 | Kish ESS + 序列/组/窗口三个原始计数 | 519 条序列的 ESS 约 24 个同源组 |

## 与 M4 验收条目的对应

| 验收要求 | 落点 |
|---|---|
| 候选与评价规则冻结后完成正式扰动 | `mutate-scan` 接受冻结的窗口表与模型目录，收据绑定输入哈希 |
| 候选与对照使用同一打分和聚合规则 | 同一个 `Δz` 函数、同一“位点 → 序列”聚合 |
| 报告覆盖率 / 有效样本量 / 效应与不确定性 | `match_fraction`、`effective_sample_size_kish`、`effect_dz`、bootstrap CI |
| 位置 / 队列 / 窗口敏感性 | `shift`、`--split`、窗口宽度参数 |
| C/D 分别复核坐标与计算 | 收据 + `docs` 中的复核签字栏 |
| attention 仅作补充 | 本模块不使用 attention 作为主证据 |

## 文件

| 路径 | 作用 |
|---|---|
| `run_e.py` | 统一入口（15 个子命令） |
| `src/contracts.py` | 输入契约与候选常量 |
| `src/adapters.py` | C/D 真实表 → 统一字段（兼容两种交付布局） |
| `src/audit.py` | 接口审计与匹配可行性 |
| `src/feature_check.py` | 冻结特征复现 |
| `src/mutate.py` | 丙氨酸扫描 |
| `src/null_model.py` | 窗口级匹配零模型 |
| `src/residue_null.py` | 残基级匹配零模型（主） |
| `src/perturbation.py` | Δz、聚合与窗口级装配 |
| `src/position_profile.py` | 逐位点曲线（注意：不能叫 `profile.py`，会遮蔽标准库） |
| `src/sensitivity.py` | 窗口宽度 × 位置平移敏感性矩阵 |
| `src/merge_evidence.py` | 把扰动并入 C 的残基证据表，填 `e_*` 三列 |
| `src/region_report.py` | 六区域 × 两队列的区域级证据表与主图 |
| `src/revision.py` | 复核反例复跑、效应规则对照与修订包 |
| `src/figures.py` | 零分布对照图与残基证据轨道图 |
| `src/pack_support.py` | 整理 `support/E/` 并打 zip |
| `src/evidence.py` | 区域/残基证据表 |
| `src/interface_check.py` | canonical 表四向检查 |
| `src/stats.py` | plus-one p、bootstrap、ESS、BH |
| `src/receipt.py` | 运行收据与严格 JSON |
| `src/fetch_esm.py` | 权重下载与逐文件校验 |
| `tests/run_tests.py` | 43 项自测，无 pytest 依赖 |
| `scripts/*.py` | 与 `run_e.py` 等价的薄包装 |

## 不入库

- ESM-2 权重（约 136 MB）：`.cache/`
- 交接包原始数据：`.tmp/`
- 运行输出：`out/`
- 嵌入缓存、`__pycache__`

`.gitignore` 已覆盖。

## 检查清单

- [x] `python tests/run_tests.py` → 43/43
- [x] `run_e.py audit` 在两套真实交接包上 `verdict=pass`
- [x] `run_e.py verify-features` 两队列 `max|diff| ≈ 1e-6`
- [x] `run_e.py mutate-scan` / `residue-analyze` / `profile` 端到端可跑
- [x] 无个人绝对路径、无网络硬编码（代理为可选参数）
- [x] 严格 JSON：NaN 落成 null
- [ ] 非作者从解压副本复跑（PR 合并前由 A 指派）

## 已知限制

- `mutate-scan` 需要冻结版本的 ESM-2 权重；仓库不存权重，用 `fetch-esm` 获取并校验。
- 本模块只做单点丙氨酸替换，未覆盖双突变与上位效应。
- `Δz` 是模型敏感度，不是功能证据；功能解释仍以 C 的保守性/文献/结构多源证据为主。
