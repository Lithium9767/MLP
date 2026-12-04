"""验收自检：把历次复核提出的标准做成可执行断言。

读取一次完整重跑的输出目录（默认 out/fullrun），逐条核对：
- 接口审计与特征复现
- 4 项主检验的计数、匹配率、同源组数
- 敏感性三态（ok / not_significant / incomplete）
- 合并的 262 条不变量与候选区外标记
- 区域表计数与主检验同源
- 区域表与残基表判定一致
- 7 份 replay 的结论
- 规格/文档无旧簇号、min_pool 默认为 3
"""
from __future__ import annotations

import glob
import inspect
import json
import os
import re

import pandas as pd

from status import FORMAL_KEYS, sensitivity_check


def _load(path: str) -> dict:
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def _fmt(ok: bool) -> str:
    return "PASS" if ok else "FAIL"


def run_selfcheck(root: str, docs_root: str) -> dict:
    checks: list[dict] = []

    def add(cid: str, requirement: str, ok: bool, detail) -> None:
        checks.append({"id": cid, "requirement": requirement, "ok": bool(ok), "detail": detail})

    # 1. 接口审计与特征复现
    audit_path = os.path.join(root, "audit", "E_real_interface_audit.json")
    audit = _load(audit_path)
    add("audit", "C↔D 接口审计通过", audit["verdict"] == "pass",
        {"verdict": audit["verdict"], "windows": audit["counts"]["c_windows"]})

    feat_path = os.path.join(root, "features", "E_feature_reproduction.json")
    feat = _load(feat_path)
    add("features", "冻结特征逐元素复现（≤1e-5）", feat["verdict"] == "pass",
        {k: v.get("max_abs_difference") for k, v in feat["results"].items()})

    # 2. 4 项主检验
    formal = {}
    for split, cluster in sorted(FORMAL_KEYS):
        p = os.path.join(root, "null", f"{split}_c{cluster}", f"E_residue_null_cluster{cluster}.json")
        formal[(split, cluster)] = _load(p)
    ok_counts = all(
        s["match_fraction"] == 1.0 and s["n_homolog_groups"] >= 30
        for s in formal.values()
    )
    add("null", "匹配率=1、同源组≥30", ok_counts,
        {f"{k[0]}:{k[1]}": {"match": s["match_fraction"], "groups": s["n_homolog_groups"],
                           "ess": round(float(s["effective_sample_size_kish"]), 2)}
         for k, s in formal.items()})

    # 3. 敏感性三态
    states = {}
    for key in sorted(FORMAL_KEYS):
        p = os.path.join(root, "sens", f"{key[0]}_c{key[1]}", "E_sensitivity_matrix.csv")
        states[key] = sensitivity_check(pd.read_csv(p))["state"]
    expected = {("validation", 3): "ok", ("discovery", 3): "ok",
                ("validation", 2): "not_significant", ("discovery", 2): "not_significant"}
    add("sensitivity", "敏感性三态符合预期", states == expected,
        {f"{k[0]}:{k[1]}": v for k, v in states.items()})

    # 4. 合并 262 条不变量 + 区外标记
    merge_details = {}
    merge_ok = True
    for key in sorted(FORMAL_KEYS):
        p = os.path.join(root, "merge", f"{key[0]}_c{key[1]}",
                         f"E_residue_evidence_cluster{key[1]}.json")
        data = _load(p)
        inv = data["invariants"]
        sub = pd.read_csv(p.replace(".json", ".csv"))
        sub = sub[(sub["split"] == key[0]) & (sub["archived_label"].astype(int) == key[1])]
        outside = int((sub["e_result_status"] == "outside_candidate_band").sum())
        inside = int(sub["e_result_status"].isin({"support", "conflict", "weak"}).sum())
        good = inv["ok"] and inv["n_rows_merged"] == 262 and outside > 0
        merge_ok = merge_ok and good
        merge_details[f"cluster{key[1]}"] = {
            "rows": inv["n_rows_merged"], "unique": inv["n_unique_keys_merged"],
            "lost": inv["n_lost"], "dup": inv["n_duplicate_keys"],
            "in_band": inside, "outside": outside,
        }
    add("merge", "262 条零丢失零重复，区外不继承判定", merge_ok, merge_details)

    # 5. 区域表计数同源
    region_json = _load(os.path.join(root, "regions", "E_region_evidence.json"))
    add("region_counts", "区域表计数取自主检验摘要", region_json["counts_ok"],
        region_json["count_checks"])

    # 6. 区域表 vs 残基表判定一致
    region = pd.read_csv(os.path.join(root, "regions", "E_region_evidence.csv"))
    consistent = True
    pairs = {}
    for key in sorted(FORMAL_KEYS):
        row = region[(region["split"] == key[0]) & (region["cluster"] == key[1])]
        rstatus = row["e_status"].iloc[0] if len(row) else None
        mj = _load(os.path.join(root, "merge", f"{key[0]}_c{key[1]}",
                                f"E_residue_evidence_cluster{key[1]}.json"))
        pairs[f"{key[0]}:{key[1]}"] = {"region": rstatus, "residue": mj["band_status"]}
        if rstatus != mj["band_status"]:
            consistent = False
    add("status_consistency", "区域表与残基表判定逐字一致", consistent, pairs)

    # 7. replays
    replay_dir = os.path.join(root, "revision", "replays")
    replays = {}
    replay_ok = True
    for p in sorted(glob.glob(os.path.join(replay_dir, "*.json"))):
        data = _load(p)
        name = os.path.basename(p)
        if "output_status" in data:
            statuses = {v["status"] for v in data["output_status"].values()}
            replays[name] = sorted(statuses)
            if "support" in statuses:
                replay_ok = False
        elif "output_check" in data:
            replays[name] = {"state": data["output_check"]["state"], "passed": data["passed"]}
            if data["passed"]:
                replay_ok = False
    add("replays", "7 份复跑记录均不输出 support / 空表不通过", replay_ok, replays)

    # 8. 文档旧簇号与口径
    stale = []
    patterns = [
        (r"cluster 1\b", "旧簇号 cluster 1"),
        (r"(?<![\d/])1/3(?![\d/])", "旧簇号 1/3"),
        (r"16–39", "旧 HMM 区间 16–39"),
        (r"14–39", "旧 HMM 区间 14–39"),
        (r"有效样本量 < 30", "旧口径"),
    ]
    for md in glob.glob(os.path.join(docs_root, "*.md")):
        text = open(md, encoding="utf-8").read()
        for pattern, label in patterns:
            if re.search(pattern, text):
                stale.append({"file": os.path.basename(md), "pattern": label})
    add("docs", "文档无旧簇号/旧口径", not stale, stale or "clean")

    # 9. min_pool 默认值
    from null_model import null_sequence_means
    from residue_null import run_residue_matched_analysis
    defaults = {
        "residue_null": inspect.signature(run_residue_matched_analysis)
        .parameters["min_pool"].default,
        "null_model": inspect.signature(null_sequence_means)
        .parameters["min_pool"].default,
    }
    add("min_pool", "min_pool 默认 = 3", set(defaults.values()) == {3}, defaults)

    # 10. 收据记录参数
    receipt = _load(os.path.join(root, "null", "validation_c3", "E_residue_null_receipt.json"))
    add("receipt", "收据记录 min_pool/n_strata/n_draws",
        receipt.get("config", {}).get("min_pool") == 3,
        {k: receipt.get("config", {}).get(k) for k in ("min_pool", "n_strata", "n_draws")})

    passed = sum(1 for c in checks if c["ok"])
    return {
        "root": root,
        "n_checks": len(checks),
        "n_passed": passed,
        "n_failed": len(checks) - passed,
        "checks": checks,
    }
