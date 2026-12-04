"""窗口敏感性矩阵：宽度 8/10/12 × 平移 −2…+2。

变体已在丙氨酸扫描的同一次前向中算好，这里只需对每个变体重跑同一套
残基级匹配零模型，检查效应符号与显著性是否稳定。
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from residue_null import run_residue_matched_analysis


def run_sensitivity(
    variants: pd.DataFrame,
    groups: pd.DataFrame,
    *,
    ref_start: int,
    ref_end: int,
    control_start: int | None = None,
    control_end: int | None = None,
    n_draws: int = 2000,
    seed: int = 42,
    n_strata: int = 3,
) -> pd.DataFrame:
    group_map = dict(zip(groups["sequence_id"].astype(str), groups["homolog_group"].astype(str)))
    rows = []
    for (width, shift), grp in variants.groupby(["width", "shift"], sort=True):
        sub = grp.rename(columns={"dz": "dz"})[["sequence_id", "ref_pos", "dz"]]
        res = run_residue_matched_analysis(
            sub, ref_start=ref_start, ref_end=ref_end, group_map=group_map,
            n_draws=n_draws, seed=seed, n_strata=n_strata,
            control_start=control_start, control_end=control_end,
        )
        rows.append({
            "width": int(width),
            "shift": int(shift),
            "effect_dz": res["effect_dz"],
            "effect_ratio": res["effect_ratio"],
            "cohens_d": res["effect_cohens_d"],
            "p_up": res["p_plus_one"],
            "p_two": res["p_two_sided"],
            "ci_low": res["observed_seq_mean_ci95"][0],
            "ci_high": res["observed_seq_mean_ci95"][1],
            "effect_ci_low": res["effect_ci95"][0],
            "effect_ci_high": res["effect_ci95"][1],
            "match_fraction": res["match_fraction"],
            "n_sequences": res["n_sequences"],
            "n_homolog_groups": res["n_homolog_groups"],
            "effective_sample_size_kish": res["effective_sample_size_kish"],
            "null_sampling": res["null_sampling"],
        })

    table = pd.DataFrame(rows).sort_values(["width", "shift"]).reset_index(drop=True)
    main = table[(table["width"] == 10) & (table["shift"] == 0)]
    main_effect = float(main["effect_dz"].iloc[0]) if len(main) else np.nan
    table["same_direction_as_main"] = np.sign(table["effect_dz"]) == np.sign(main_effect)
    return table
