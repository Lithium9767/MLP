# E 模块｜残基扰动与匹配随机基线

E 负责 M4 中的“冻结后残基扰动 + 匹配随机基线”，以及 RQ3 的区域/残基证据表。
本目录是可独立运行的分析代码，输入来自 C 的坐标包与 D 的窗口/特征包。

和本目录同级的《交接说明》记录本次技术修订的实测结果、复现命令及待 A 确认的门槛。

## 安装

```bash
python -m pip install -r requirements-e.txt
```

`mutate-scan` 需要 ESM-2 权重（约 136 MB）。冻结版本是
`facebook/esm2_t12_35M_UR50D@6fbf070e65b0b7291e7bbcd451118c216cff79d8`：

```bash
python run_e.py fetch-esm --dest .cache/esm2_t12_35M_UR50D --proxy http://127.0.0.1:7890
```

下载后逐文件核对 SHA-256，任一不符即失败。

## 快速开始

```bash
# 1) 两套交接包是否逐条对齐（17k 窗口，约 1 分钟）
python run_e.py audit --c-package <C 包> --d-package <D 包> --out out/real

# 2) 用逐残基嵌入复现冻结特征（应与归档 features.npz 差 1e-6）
python run_e.py verify-features --package <D 包> --out out/real

# 3) 单点丙氨酸扫描 → residue_scores.csv
python run_e.py mutate-scan --d-package <D 包> --c-package <C 包> \
  --model-dir .cache/esm2_t12_35M_UR50D \
  --split validation --cluster 3 --out out/E1/val_c3

# 4) 残基级匹配随机基线（主检验）
python run_e.py residue-analyze --residue-scores out/E1/val_c3/residue_scores.csv \
  --groups out/E1/val_c3/groups.csv --cluster 3 --ref-start 12 --ref-end 20 \
  --control-start 12 --control-end 27 --n-strata 3 --out out/E1/val_c3

# 5) 逐位点敏感性曲线
python run_e.py profile --residue-scores out/E1/val_c3/residue_scores.csv --out out/E1/profile
```

每个子命令都会写一份 `*_receipt.json`：代码提交（若在 git 仓库内）、命令、
Python/numpy/pandas 版本、输入输出 SHA-256。

## 子命令

| 子命令 | 作用 | 需要模型 |
|---|---|---|
| `audit` | C↔D 窗口键、序列哈希、同源组、区间、残基、标签、泄漏、匹配可行性 | 否 |
| `verify-features` | 从逐残基嵌入复现冻结窗口表示 | 否 |
| `mutate-scan` | 单点丙氨酸扫描，产出每位点 Δz | 是 |
| `residue-analyze` | 位点级匹配零模型（主） | 否 |
| `analyze` | 窗口级匹配零模型（辅） | 否 |
| `shift` | 位置平移敏感性 | 否 |
| `profile` | 逐位点曲线与作图 | 否（作图需 matplotlib） |
| `sensitivity` | 窗口宽度/平移敏感性矩阵 | 否 |
| `merge-evidence` | 把扰动结果并入 C 的残基证据表 | 否 |
| `region-report` | 六区域 × 两队列的区域级证据表与主图 | 否（作图需 matplotlib） |
| `revision-package` | 复核反例复跑、效应规则对照与修订包 | 否 |
| `figure-null` | 零分布对照图 | 否（需 matplotlib） |
| `figure-evidence` | 残基证据轨道图 | 否（需 matplotlib） |
| `pack-support` | 整理 support/E 并打 zip | 否 |
| `evidence` | 区域级/残基级证据表 | 否 |
| `fetch-esm` | 下载并校验权重 | — |

## 统计口径

- 主检验单位是**序列**，不是窗口；窗口高度重叠。
- 主零模型从同序列位置层无放回抽取对照位点，默认 3 层、`min_pool=3`，排除两个候选区的并集。
- p 值为 plus-one：`(1 + #{null ≥ obs}) / (1 + n)`，零超出时报告 `1/(n+1)` 上界。
- 双侧 p 由上下尾分别计算后取 `2·min`。
- 区间为同源组 cluster bootstrap（2,000 次）。
- 有效样本量为 Kish ESS，同时报序列数、同源组数和候选残基记录数。

详见 `01-freeze-spec.md` 与 `03-method.md`。

## 目录

```text
src/
  contracts.py       输入契约与候选常量
  adapters.py        C/D 真实表 → 统一字段
  audit.py           接口审计与匹配可行性
  feature_check.py   冻结特征复现
  mutate.py          丙氨酸扫描
  null_model.py      窗口级匹配零模型
  residue_null.py    残基级匹配零模型（主）
  perturbation.py    Δz、聚合、窗口级装配
  position_profile.py 逐位点曲线（勿命名为 profile.py：会遮蔽标准库）
  sensitivity.py     窗口/位置敏感性矩阵
  merge_evidence.py  并入 C 的残基证据表
  region_report.py   六区域区域级证据表与主图
  revision.py        复核复跑记录与修订包
  figures.py         零分布图与证据轨道图
  pack_support.py    support/E 打包
  stats.py           plus-one p、bootstrap、ESS、BH
  evidence.py        证据表
  interface_check.py canonical 表检查
  fetch_esm.py       权重下载与校验
  receipt.py         运行收据与严格 JSON
scripts/             批量复跑、验收反例和交接表导出
tests/run_tests.py   自测（无 pytest 依赖）
```

## 测试

```bash
python tests/run_tests.py
```

## 数据与权重不入库

`.gitignore` 已排除 `.tmp/`、`out/`、`.cache/`。权重、嵌入缓存、原始序列都不进 Git。
