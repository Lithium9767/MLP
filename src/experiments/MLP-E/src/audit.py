"""C↔D 交接包的接口审计。

检查两套独立交付（C 的坐标/标签包与 D 的窗口/特征包）在窗口键、序列身份、
同源组、区间、残基与标签上是否逐条一致，并给出冻结零模型的匹配可行性。
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from adapters import load_c_residues, load_c_windows, load_d_windows, load_region_map, parse_positions
from null_model import stratum_of

STEP = 5
WIDTH = 10
MIN_POOL = 5


def check_join(cw: pd.DataFrame, dw: pd.DataFrame) -> dict:
    keys = ["split", "internal_id", "raw_start", "raw_end"]
    c_set = set(map(tuple, cw[keys].to_numpy()))
    d_set = set(map(tuple, dw[keys].to_numpy()))
    return {
        "n_c_windows": len(c_set),
        "n_d_windows": len(d_set),
        "n_only_in_c": len(c_set - d_set),
        "n_only_in_d": len(d_set - c_set),
        "identical": c_set == d_set,
        "ok": c_set == d_set,
    }


def check_identities(cw: pd.DataFrame, dw: pd.DataFrame) -> dict:
    keys = ["split", "internal_id", "raw_start", "raw_end"]
    m = cw[keys + ["sequence_sha256", "homology_cluster"]].merge(
        dw[keys + ["sequence_sha256", "homology_cluster"]],
        on=keys, suffixes=("_c", "_d"), how="inner",
    )
    sha_mismatch = int((m["sequence_sha256_c"] != m["sequence_sha256_d"]).sum())
    group_mismatch = int((m["homology_cluster_c"] != m["homology_cluster_d"]).sum())
    return {
        "n_joined": int(len(m)),
        "sha_mismatch": sha_mismatch,
        "homology_mismatch": group_mismatch,
        "ok": sha_mismatch == 0 and group_mismatch == 0,
    }


def check_window_ids(cw: pd.DataFrame) -> dict:
    expected = (
        cw["internal_id"].astype(str) + ":" + cw["raw_start"].astype(str)
        + "-" + cw["raw_end"].astype(str)
    )
    bad = int((cw["window_id"].astype(str) != expected).sum())
    return {"n_windows": int(len(cw)), "n_bad_window_id": bad, "ok": bad == 0}


def check_residues(cw: pd.DataFrame, cr: pd.DataFrame) -> dict:
    per_window = cr.groupby("window_id").size()
    bad_count = int((per_window != WIDTH).sum()) + int(len(cw) - len(per_window))
    non_contiguous = 0
    ref_mismatch = 0
    examples: list[dict] = []
    for r in cw.itertuples(index=False):
        grp = cr[cr["window_id"] == r.window_id]
        pos = grp["raw_position"].astype(int).to_numpy()
        if not (len(pos) == WIDTH and np.array_equal(pos, np.arange(r.raw_start, r.raw_start + WIDTH))):
            non_contiguous += 1
            if len(examples) < 5:
                examples.append({"window_id": r.window_id, "positions": pos.tolist()})
        archived = set(parse_positions(r.reference_positions))
        observed = {int(v) for v in grp["7r1c_author_residue_number"].dropna().astype(float)}
        if archived != observed:
            ref_mismatch += 1
            if len(examples) < 10:
                examples.append({"window_id": r.window_id,
                                 "archived": sorted(archived)[:5],
                                 "observed": sorted(observed)[:5]})
    return {
        "n_windows": int(len(cw)),
        "n_wrong_residue_count": bad_count,
        "n_non_contiguous": non_contiguous,
        "n_reference_mismatch": ref_mismatch,
        "examples": examples,
        "ok": bad_count == 0 and non_contiguous == 0 and ref_mismatch == 0,
    }


def check_labels(cw: pd.DataFrame) -> dict:
    counts = cw.groupby(["split", "archived_label"]).size().reset_index(name="n")
    labels = sorted(int(x) for x in cw["archived_label"].unique())
    return {"labels": labels, "counts": counts.to_dict(orient="records"),
            "ok": labels == list(range(6))}


def check_split_leak(cw: pd.DataFrame) -> dict:
    g = cw.groupby("homology_cluster")["split"].nunique()
    return {"n_groups": int(len(g)), "n_cross_split": int((g > 1).sum()), "ok": bool((g == 1).all())}


def cluster_summary(cw: pd.DataFrame, cr: pd.DataFrame, regions: pd.DataFrame) -> list[dict]:
    ref = (
        cr.dropna(subset=["7r1c_author_residue_number"])
        .assign(ref=lambda d: d["7r1c_author_residue_number"].astype(int))
        .groupby("window_id")["ref"]
        .agg(["min", "max", "nunique"])
        .reset_index()
    )
    merged = cw.merge(ref, on="window_id", how="left")
    names = regions.dropna(subset=["cluster"]).set_index("cluster")["region"].to_dict()
    rows = []
    for (split, label), grp in merged.groupby(["split", "archived_label"]):
        rows.append({
            "split": split,
            "cluster": int(label),
            "region": names.get(int(label), ""),
            "n_windows": int(len(grp)),
            "n_sequences": int(grp["internal_id"].nunique()),
            "n_homolog_groups": int(grp["homology_cluster"].nunique()),
            "ref_min": int(grp["min"].min()),
            "ref_max": int(grp["max"].max()),
        })
    return rows


def matching_feasibility(dw: pd.DataFrame, strata_options=(3, 5, 10)) -> dict:
    """同序列 + 同长度 + 同位置层 + 5 aa 网格下的对照池大小（几何上界）。"""
    by_strata = {}
    for n_strata in strata_options:
        pools = []
        for _, grp in dw.groupby("internal_id", sort=False):
            seq_len = int(grp["sequence_length"].iloc[0])
            grid = np.arange(1, seq_len - WIDTH + 2, STEP)
            vals = np.array([stratum_of(int(g), WIDTH, seq_len, n_strata) for g in grid])
            for start in grp["raw_start"].astype(int):
                s = stratum_of(int(start), WIDTH, seq_len, n_strata)
                pools.append(max(int((vals == s).sum()) - 1, 0))
        arr = np.asarray(pools, dtype=int)
        by_strata[str(n_strata)] = {
            "pool_median": float(np.median(arr)) if arr.size else None,
            "pool_p05": float(np.percentile(arr, 5)) if arr.size else None,
            "pool_min": int(arr.min()) if arr.size else None,
            "fraction_pool_ge_2": float((arr >= 2).mean()) if arr.size else None,
            "fraction_pool_ge_3": float((arr >= 3).mean()) if arr.size else None,
            "fraction_pool_ge_5": float((arr >= 5).mean()) if arr.size else None,
            "fraction_pool_zero": float((arr == 0).mean()) if arr.size else None,
        }
    per_seq = dw.groupby("internal_id").size().to_numpy() if len(dw) else np.array([0])
    return {
        "by_strata": by_strata,
        "windows_per_sequence_median": float(np.median(per_seq)),
        "windows_per_sequence_max": int(per_seq.max()),
        "note": "池大小为几何上界，未计入非观测起点的覆盖筛选；实际匹配率以运行结果为准",
    }


def run_audit(c_package: str, d_package: str) -> dict:
    cw = load_c_windows(c_package)
    cr = load_c_residues(c_package)
    dw = load_d_windows(d_package)
    regions = load_region_map(c_package)

    checks = {
        "join_keys": check_join(cw, dw),
        "identities": check_identities(cw, dw),
        "window_id_format": check_window_ids(cw),
        "residues": check_residues(cw, cr),
        "labels": check_labels(cw),
        "split_leak": check_split_leak(cw),
    }
    all_ok = all(v["ok"] for v in checks.values())
    return {
        "stage": "E_real_interface_audit",
        "verdict": "pass" if all_ok else "fail",
        "counts": {
            "c_windows": int(len(cw)),
            "c_residues": int(len(cr)),
            "d_windows": int(len(dw)),
            "c_sequences": int(cw["internal_id"].nunique()),
            "c_groups": int(cw["homology_cluster"].nunique()),
        },
        "checks": checks,
        "clusters": cluster_summary(cw, cr, regions),
        "matching_feasibility": matching_feasibility(dw),
    }


def to_markdown(report: dict) -> str:
    feas = report["matching_feasibility"]
    lines = ["# E 侧接口审计", "",
             f"- 总体：**{report['verdict']}**",
             f"- C 窗口 {report['counts']['c_windows']} / D 窗口 {report['counts']['d_windows']}", "",
             "| 检查 | 结果 |", "|---|---|"]
    for name, value in report["checks"].items():
        lines.append(f"| {name} | {'PASS' if value['ok'] else 'FAIL'} |")
    lines += ["", "## 每簇规模", "", "| 簇 | 区域 | 窗口 | 序列 | 同源组 | 7R1C 范围 |",
              "|---|---|---:|---:|---:|---|"]
    for row in report["clusters"]:
        lines.append(f"| {row['cluster']} | {row['region']} | {row['n_windows']} | "
                     f"{row['n_sequences']} | {row['n_homolog_groups']} | {row['ref_min']}–{row['ref_max']} |")
    lines += ["", "## 匹配可行性（几何上界）", "",
              f"- 每条序列窗口数中位数 {feas['windows_per_sequence_median']}，最大 {feas['windows_per_sequence_max']}", "",
              "| 位置层数 | 池中位数 | 5% 分位 | 最小 | ≥2 | ≥3 | ≥5 | =0 |",
              "|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for k, v in feas["by_strata"].items():
        lines.append(f"| {k} | {v['pool_median']} | {v['pool_p05']} | {v['pool_min']} | "
                     f"{v['fraction_pool_ge_2']:.1%} | {v['fraction_pool_ge_3']:.1%} | "
                     f"{v['fraction_pool_ge_5']:.1%} | {v['fraction_pool_zero']:.1%} |")
    return "\n".join(lines) + "\n"
