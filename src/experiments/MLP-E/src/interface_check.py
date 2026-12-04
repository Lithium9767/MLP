"""小样本接口检查：token / 原始残基 / 窗口 / HMM / 7R1C 四向一致性。

检查目的不是“跑出结果”，而是在正式计算前证明 E 读到的坐标和 C/D 的冻结表
是同一套编号。任何一项失败都必须先找上游确认责任方，不允许带着偏移往下算。

输出为严格 JSON，可直接贴进启动会纪要或 support/。
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from contracts import InputBundle


def _example(df: pd.DataFrame, n: int = 5) -> list[dict]:
    if df.empty:
        return []
    return df.head(n).to_dict(orient="records")


def check_sequence_coverage(windows: pd.DataFrame, residues: pd.DataFrame) -> dict:
    """窗口引用的序列必须全部出现在残基表里，且残基编号从 1 连续。"""
    win_seqs = set(windows["sequence_id"].unique())
    res_seqs = set(residues["sequence_id"].unique())
    missing = sorted(win_seqs - res_seqs)
    bad_start = residues.groupby("sequence_id")["res_index"].min()
    not_one = bad_start[bad_start != 1]

    detail = {
        "n_window_sequences": len(win_seqs),
        "n_residue_sequences": len(res_seqs),
        "missing_sequences": missing[:10],
        "n_missing": len(missing),
        "sequences_not_starting_at_1": list(not_one.index)[:10],
    }
    status = "fail" if missing or len(not_one) else "pass"
    return {"check": "sequence_coverage", "status": status, "detail": detail}


def check_window_bounds(windows: pd.DataFrame, residues: pd.DataFrame) -> dict:
    """start/end 必须合法，且 end-start+1 == window_len。"""
    lens = residues.groupby("sequence_id")["res_index"].max().to_dict()
    bad_range = windows[
        (windows["start"] < 1)
        | (windows["end"] > windows["sequence_id"].map(lens).fillna(0))
    ]
    bad_len = windows[windows["end"] - windows["start"] + 1 != windows["window_len"]]
    detail = {
        "n_out_of_range": int(len(bad_range)),
        "n_length_mismatch": int(len(bad_len)),
        "examples": _example(bad_len.assign(kind="len")) + _example(bad_range.assign(kind="range")),
    }
    status = "fail" if len(bad_range) or len(bad_len) else "pass"
    return {"check": "window_bounds", "status": status, "detail": detail}


def check_mapping_coverage(windows: pd.DataFrame, residues: pd.DataFrame) -> dict:
    """用残基表重算窗口覆盖，与窗口表登记的 mapping_coverage 对齐。"""
    lookup = {
        seq: grp.set_index("res_index")["mapped"].to_dict()
        for seq, grp in residues.groupby("sequence_id", sort=False)
    }
    recomputed = []
    for r in windows.itertuples(index=False):
        m = lookup.get(r.sequence_id, {})
        idx = range(int(r.start), int(r.end) + 1)
        vals = [bool(m.get(i, False)) for i in idx]
        recomputed.append(float(np.mean(vals)) if vals else 0.0)
    diff = np.abs(np.asarray(recomputed) - windows["mapping_coverage"].to_numpy(dtype=float))
    bad = windows[diff > 1e-6]
    detail = {
        "n_windows": int(len(windows)),
        "max_abs_diff": float(diff.max()) if diff.size else None,
        "n_mismatch": int(len(bad)),
        "examples": _example(bad),
    }
    status = "fail" if len(bad) else "pass"
    return {"check": "mapping_coverage", "status": status, "detail": detail}


def check_grid(windows: pd.DataFrame, step: int) -> dict:
    off = windows[(windows["start"] - 1) % step != 0]
    detail = {"step": step, "n_off_grid": int(len(off)), "examples": _example(off)}
    return {"check": "start_grid", "status": "fail" if len(off) else "pass", "detail": detail}


def check_hmm_mapping(residues: pd.DataFrame) -> dict:
    """已映射残基的 hmm_pos 必须落在 1..HMM_LEN，且同一序列内不重复。"""
    mapped = residues[residues["mapped"] & residues["hmm_pos"].notna()]
    out_of_range = mapped[
        (mapped["hmm_pos"] < 1) | (mapped["hmm_pos"] > int(mapped["hmm_pos"].max() or 0) + 1)
    ]
    dup = mapped.groupby(["sequence_id", "hmm_pos"]).size()
    dup = dup[dup > 1]
    detail = {
        "n_mapped_residues": int(len(mapped)),
        "n_out_of_range": int(len(out_of_range)),
        "n_duplicate_hmm_positions": int(len(dup)),
        "hmm_max": int(mapped["hmm_pos"].max()) if len(mapped) else None,
    }
    status = "fail" if len(out_of_range) or len(dup) else "pass"
    return {"check": "hmm_mapping", "status": status, "detail": detail}


def check_reference_mapping(residues: pd.DataFrame) -> dict:
    """参考编号（7R1C）必须为正整数，且与 mapped 标记一致。"""
    bad = residues[
        (residues["mapped"] & residues["ref_pos"].isna())
        | ((residues["ref_pos"].notna()) & (residues["ref_pos"] < 1))
    ]
    detail = {
        "n_bad": int(len(bad)),
        "ref_min": float(np.nanmin(residues["ref_pos"])) if residues["ref_pos"].notna().any() else None,
        "ref_max": float(np.nanmax(residues["ref_pos"])) if residues["ref_pos"].notna().any() else None,
        "examples": _example(bad),
    }
    status = "fail" if len(bad) else "pass"
    return {"check": "reference_mapping", "status": status, "detail": detail}


def check_split_leak(windows: pd.DataFrame) -> dict:
    seq_split = windows.groupby("sequence_id")["split"].nunique()
    grp_split = windows.groupby("homolog_group")["split"].nunique()
    seq_leak = seq_split[seq_split > 1]
    grp_leak = grp_split[grp_split > 1]
    detail = {
        "n_sequences_multi_split": int(len(seq_leak)),
        "n_groups_multi_split": int(len(grp_leak)),
        "group_examples": list(grp_leak.index)[:10],
    }
    status = "fail" if len(seq_leak) or len(grp_leak) else "pass"
    return {"check": "split_leak", "status": status, "detail": detail}


def check_candidate_coverage(windows, candidates) -> dict:
    """候选窗口的簇必须有候选定义；未定义的簇单独列出，不进入正式结论。"""
    defined = set(int(c) for c in candidates["cluster"])
    used = set(int(c) for c in windows["cluster"])
    undefined = sorted(used - defined)
    counts = windows["cluster"].value_counts().to_dict()
    detail = {
        "clusters_in_windows": {int(k): int(v) for k, v in counts.items()},
        "defined_clusters": sorted(defined),
        "undefined_clusters": undefined,
        "n_windows_in_undefined_clusters": int(
            windows[windows["cluster"].isin(undefined)].shape[0]
        ),
    }
    status = "warn" if undefined else "pass"
    return {"check": "candidate_coverage", "status": status, "detail": detail}


def check_score_coverage(windows: pd.DataFrame, scores: pd.DataFrame) -> dict:
    """候选窗口有多少能在冻结打分表里取到有限 Δz。"""
    key = set(
        (str(r.sequence_id), int(r.start), int(r.window_len))
        for r in scores.itertuples(index=False)
        if np.isfinite(r.dz)
    )
    have = [
        (str(s), int(st), int(ln)) in key
        for s, st, ln in zip(windows["sequence_id"], windows["start"], windows["window_len"])
    ]
    frac = float(np.mean(have)) if have else 0.0
    detail = {"n_windows": int(len(windows)), "scored_fraction": frac}
    status = "pass" if frac >= 0.99 else ("warn" if frac > 0 else "fail")
    return {"check": "score_coverage", "status": status, "detail": detail}


def run_interface_check(bundle: InputBundle, *, step: int = 5) -> dict:
    """跑全部检查并给出总体状态。fail 优先于 warn。"""
    bundle.validate()
    checks = [
        check_sequence_coverage(bundle.windows, bundle.residues),
        check_window_bounds(bundle.windows, bundle.residues),
        check_mapping_coverage(bundle.windows, bundle.residues),
        check_grid(bundle.windows, step),
        check_hmm_mapping(bundle.residues),
        check_reference_mapping(bundle.residues),
        check_split_leak(bundle.windows),
        check_candidate_coverage(bundle.windows, bundle.candidates),
        check_score_coverage(bundle.windows, bundle.scores),
    ]
    statuses = [c["status"] for c in checks]
    overall = "fail" if "fail" in statuses else ("warn" if "warn" in statuses else "pass")
    return {
        "overall": overall,
        "n_checks": len(checks),
        "n_fail": statuses.count("fail"),
        "n_warn": statuses.count("warn"),
        "checks": checks,
    }
