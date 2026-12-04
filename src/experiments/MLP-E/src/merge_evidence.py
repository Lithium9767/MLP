"""把 E 的扰动结果并入 C 的残基证据表，填 `e_*` 列。

合并必须满足三条不变量（复核要求）：
1. 行数与唯一键数都等于 C 原表（262 条）；
2. 零丢失、零重复；
3. 非目标行（其他 split / 其他簇）除新增列外，原有列值逐字不变。

判定状态不在这里计算：必须由 `status.resolve` 统一给出（区域表共用同一函数）。
"""
from __future__ import annotations

import json

import numpy as np
import pandas as pd

KEY_COLS = ["split", "archived_label", "7r1c_author_residue_number"]
NEW_COLS = [
    "e_perturbation_score", "e_matched_control_score", "e_p_adjusted",
    "e_match_fraction", "e_result_status", "n_sequences",
]


def band_control(null_summary: dict) -> float:
    """对照值取该 band 匹配零分布的均值，与区域级检验共用同一基线。"""
    return float(null_summary["null_mean_dz"])


def verify_merge(original: pd.DataFrame, merged: pd.DataFrame, *, target=None) -> dict:
    """校验三条不变量；任何违例都返回明细，由调用方拒绝写盘。"""
    orig_keys = set(map(tuple, original[KEY_COLS].astype(str).to_numpy()))
    merged_keys = set(map(tuple, merged[KEY_COLS].astype(str).to_numpy()))
    lost = orig_keys - merged_keys
    added = merged_keys - orig_keys
    dup = int(merged.duplicated(KEY_COLS).sum())

    changed = 0
    changed_cols: set[str] = set()
    if not lost and not added and dup == 0:
        a = original.set_index(KEY_COLS).sort_index()
        b = merged.set_index(KEY_COLS).sort_index()
        for col in a.columns:
            if col not in b.columns:
                changed += len(a)
                changed_cols.add(col)
                continue
            left = a[col].astype("string").fillna("")
            right = b[col].astype("string").fillna("")
            if col in NEW_COLS:
                if target is None:
                    continue
                outside = (a.index.get_level_values("split") != target[0]) | (
                    a.index.get_level_values("archived_label").astype(int) != target[1])
                left, right = left[outside], right[outside]
            diff = int((left != right).sum())
            if diff:
                changed += diff
                changed_cols.add(col)

    return {
        "n_rows_original": int(len(original)),
        "n_rows_merged": int(len(merged)),
        "n_unique_keys_original": len(orig_keys),
        "n_unique_keys_merged": len(merged_keys),
        "n_lost": len(lost),
        "n_added": len(added),
        "n_duplicate_keys": dup,
        "n_changed_cells_in_original_columns": changed,
        "changed_columns": sorted(changed_cols),
        "ok": (len(original) == len(merged) and not lost and not added
               and dup == 0 and changed == 0),
    }


def run_merge(
    c_evidence_csv: str,
    residue_scores_csv: str,
    null_summary_json: str,
    *,
    decision: dict,
    cluster: int,
    ref_start: int,
    ref_end: int,
    control_start: int,
    control_end: int,
    split: str = "validation",
) -> dict:
    evidence = pd.read_csv(c_evidence_csv, dtype=str, keep_default_na=False)
    if evidence.duplicated(KEY_COLS).any():
        raise ValueError("C 原表存在重复键")
    scores = pd.read_csv(residue_scores_csv)
    with open(null_summary_json, encoding="utf-8") as fp:
        null_summary = json.load(fp)

    status = decision["status"]
    p_adjusted = float(decision["p_adjusted"])
    match_fraction = float(decision.get("match_fraction", float("nan")))
    reason = decision.get("reason", "ok")

    observed = scores[np.isfinite(scores["dz"])].groupby("ref_pos")["dz"].agg(["mean", "size"]).reset_index()
    observed.columns = ["ref_pos", "e_perturbation_score", "n_sequences"]
    control_value = band_control(null_summary)

    merged = evidence.copy()
    original_reference = evidence["7r1c_author_residue_number"]
    reference = original_reference.astype(float).astype(int)
    # Keep the historical integer DataFrame interface when the strings are canonical.
    if (original_reference == reference.astype(str)).all():
        evidence["7r1c_author_residue_number"] = reference
        merged["7r1c_author_residue_number"] = reference
    out = merged
    if "e_result_status" not in out.columns:
        out["e_result_status"] = "not_supplied"
    mask = (out["split"] == split) & (out["archived_label"].astype(int) == cluster)
    for col in NEW_COLS:
        if col not in out:
            out[col] = pd.Series(np.nan, index=out.index, dtype=object)
    ref = reference.loc[mask]
    lookup = observed.set_index("ref_pos")
    pert = ref.map(lookup["e_perturbation_score"])
    in_range = ref.between(ref_start, ref_end)
    scored = pert.notna()
    in_band = in_range & scored
    band_rows = in_band[in_band].index
    out.loc[mask, "e_perturbation_score"] = pert.where(in_band)
    out.loc[mask, "n_sequences"] = ref.map(lookup["n_sequences"]).where(in_band)
    out.loc[mask, ["e_matched_control_score", "e_p_adjusted", "e_match_fraction"]] = np.nan
    out.loc[band_rows, "e_matched_control_score"] = control_value
    out.loc[band_rows, "e_p_adjusted"] = p_adjusted
    out.loc[band_rows, "e_match_fraction"] = match_fraction
    out.loc[mask, "e_result_status"] = np.where(in_band, status,
                                               np.where(in_range, "missing", "outside_candidate_band"))

    invariants = verify_merge(evidence, merged, target=(split, cluster))
    if not invariants["ok"]:
        raise ValueError(f"合并违反不变量，拒绝写盘: {invariants}")

    counts = merged[merged["split"] == split].groupby(
        ["archived_label", "e_result_status"], dropna=False
    ).size().reset_index(name="n")

    return {
        "cluster": int(cluster),
        "split": split,
        "band_status": status,
        "status_reason": reason,
        "p_adjusted": p_adjusted,
        "match_fraction": match_fraction,
        "n_homolog_groups": int(decision.get("n_homolog_groups", 0)),
        "n_target_rows": int(mask.sum()),
        "n_with_perturbation": int(in_band.sum()),
        "n_in_band": int(in_range.sum()),
        "n_outside_band_scored": int((~in_range & scored).sum()),
        "status_counts": counts.to_dict(orient="records"),
        "invariants": invariants,
        "table": merged,
    }
