# C 组 RQ2 版本索引

结果日期为 2026 年 11 月 30 日，GitHub 复核日期为 12 月 1 日。报告、图和数值表沿用 11 月 30 日的分析。当前评审基准是 D 的草稿提交 `b3e6588a0e7a760b890903f5364c5fae289850cf`，对应 10 aa、步长 5、分层六簇。A 的候选与评价规则正式冻结待登记。[RQ2 最终说明](../c_rq2_evidence_final_20261130.md) · [12 月 1 日坐标复核](../c_e_coordinate_review_20261201.md) · [A 的评审清单](https://github.com/Lithium9767/MLP/issues/6#issuecomment-7298946725)

E 技术修订包的两张成品表已完成 C 坐标和引用核对。[修订结果复核](../c_e_revised_coordinate_review_20261201.md)

## 坐标与队列

| 项目 | 版本或定义 |
| --- | --- |
| 数据和划分 | `gvpa-recognition-c7f6f005d717`、`homology-8b9005e2d9-s42` |
| M2 扫描 | `1b7b249f986713a3b4c8343b898486be822fc16f`，PF00741.24 共有 39 个 match states |
| 结构参照 | 7R1C 作者链 N，88 个登记位置，建模位置 2–66，HMM 核心 11–49 |
| 原始坐标 | 序列和窗口位置从 1 起，起止均包含。逐位键在 `split, internal_id, raw_start, raw_end` 基础上加 `raw_position` |
| 窗口与标签 | 发现集 1,202 条、12,175 个窗口；已用于比较的留出集 519 条、5,276 个窗口。两组归档标签逐窗一致 |
| 底层映射 | 留出集四份归档映射表的哈希逐一复现。发现集对已用窗口的参考位置和共有字段一致，旧全量底表未取得 |
| 保守性统计 | 发现集各队列单独计算，使用等同源组权重。MAFFT 是核心外位置的补充 |
| 团队复跑 | 原提交 `824eb2a92504fe08120c802909c470a607a7c96a` 的三种谱聚类对照另行复跑，三个结果文件的哈希与归档一致 |

[M2 验收](https://github.com/Lithium9767/MLP/issues/15) · [D 的 10 aa 坐标定义](https://github.com/Lithium9767/MLP/blob/b3e6588a0e7a760b890903f5364c5fae289850cf/reports/M3/spectral_handoff.md) · [三方案复跑要求](https://github.com/Lithium9767/MLP/pull/28#issuecomment-7266038092) · [7R1C](https://www.rcsb.org/structure/7R1C)

## 图和数值表

| 文件 | 内容 | SHA-256 |
| --- | --- | --- |
| [conservation_7r1c.png](conservation_7r1c.png) | 7R1C 核心保守性主图 | `59f3087028377e3cbac00ccb7ca2f2322aa52535d03f7d0ef025929e214b1654` |
| [conservation_comparison.png](conservation_comparison.png) | HMM／MAFFT 双方法对照图 | `3f62652b2a2ecac2198de1740e9ecce34a850aead51ebe4075f30d5243f5dde4` |
| [six_region_evidence.csv](six_region_evidence.csv) | 六区和共同核心保守性 | `2d84013223f796892ed5fa9db7225d496ccb5c4ce1b7a61a8404f54c4de6b037` |
| [c_region_coordinate_evidence.csv](c_region_coordinate_evidence.csv) | C 区域基准表，12 行 | `69d8292849539b0f8772235b8c7560145e20b1220188b8b37ed86dbecce8b58f` |
| [c_residue_evidence.csv](c_residue_evidence.csv) | C 残基基准表，262 行 | `90fd7031c9b96353b3bbe3eff2f38207562e238a89d9258e429ff5c3363abe53` |
| [hmm_fixed_bands_by_cohort.csv](hmm_fixed_bands_by_cohort.csv) | 六区 HMM 覆盖与熵，四队列 | `5a09def167d31983c75256c4e3f5dd839e9886d980173ea58a3f86e12c985c07` |
| [hmm_conservation_by_cohort.csv](hmm_conservation_by_cohort.csv) | 39 个核心状态，四队列 | `645552aad673fff6995a3e9573554c0cff1f1fa43cba7d688f8c409bc413370a` |
| [mafft_conservation.csv](mafft_conservation.csv) | 整链 88 位，发现集主队列 | `2bbe7f283a18a528202a0e7741467ebf81b1501347472c7e561fe7527638974e` |
| [mafft_fixed_bands_by_cohort.csv](mafft_fixed_bands_by_cohort.csv) | 六区 MAFFT 覆盖与熵，四队列 | `1667f46ba49a3b7fe86f991d2461f481c4ff4fdfed5c85921e1184900402359c` |
| [mafft_conservation_by_cohort.csv](mafft_conservation_by_cohort.csv) | 整链逐位统计，四队列 | `b3b153622466adb69e62eb7a1c5eee8d22b2599858e1be277d50aebb1c2afe37` |
| [published_residue_evidence.csv](published_residue_evidence.csv) | 17 条公开文献和结构来源 | `6c6c27235473f04192145c5996f2201996a806ecc9dd03b87cbf537c6cec69b6` |

<a id="source-receipts"></a>

## 团队交接与运行收据

通过团队渠道获取 ZIP 并按包内 `manifest.json` 核验。GitHub 上的图和数值表可由上表直接核验。区域表与残基表的 E 字段是等待正式结果的状态。

| 团队文件 | SHA-256 |
| --- | --- |
| `MLP_C_RQ2_evidence_20261130.zip` | `aaa93165816fb01d26121dd922edb955417a5adff9b03cebeea03a0b1bad29c9` |
| `MLP_C_10aa_coordinate_handoff_20261130.zip` | `7e358148c4337de3c2dbf7c8af603e8dd771fc4599a1d1f38182412441aedf58` |
| `spectral_c_windows.csv` | `6b9ab791a657159a57346cd85457567b423d2e1dc52d954b80bb40f3bc216834` |
| `spectral_c_residues.csv` | `80faa1e82afe8f87f6a42340779442b0f53d49c0ae56f87bfcb05250ae702027` |
| `c_spectral_audit_receipt.json` | `8709283308260dd6fc917cdb6a6f2f57385433fde455c752a2301ee46b6d568d` |
| `cohort_conservation_receipt.json` | `a90d341ae5204fd448ba96a674bf10d4cc6855af744594e0b163b1048574c663` |
| `mafft_cohort_receipt.json` | `99b61e1827ed781ec5cf52779ed4c0953939d1cd9bc051921fba152a6620e336` |
| `literature_parent_mapping_receipt.json` | `d16ae877822c0d55cbbdc4fdfb64189b038ea42117f86aa571d23dda2ad79e13` |
| `c_residue_evidence_receipt.json` | `fe29ea0c4f075ec3c3f1a5c269ba13d2fc839c74cc26fa6a5014fc561df81c9d` |
