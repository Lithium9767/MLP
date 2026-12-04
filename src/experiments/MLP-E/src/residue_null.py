"""残基层面的匹配随机基线。

窗口零模型回答“候选区的窗口是否比同位置随机窗口更敏感”，
残基零模型回答“候选位点的扰动效应是否比同序列、同位置层的随机位点更强”。

后者才是 E 的主检验，因为它直接对应“残基归因”这一说法，且不会被重叠窗口放大。
两者都报告，结论以残基级为主、窗口级为辅。
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from stats import bootstrap_ci, cohens_d, describe, kish_ess, plus_one_p, resolution_floor


def _stratum(pos: int, lo: int, hi: int, n_strata: int) -> int:
    if hi <= lo or n_strata <= 1:
        return 0
    rel = (pos - lo) / max(hi - lo, 1)
    return int(min(max(rel * n_strata, 0.0), n_strata - 1))


def _disjoint_control_blocks(needs, pools, min_pool):
    """Merge adjacent blocks until each candidate block has enough distinct controls."""
    blocks = [(s, s, int(need), pool) for s, (need, pool) in enumerate(zip(needs, pools))]
    merges = 0
    while True:
        deficient = next((i for i, (_, _, need, values) in enumerate(blocks)
                          if need and len(values) < max(need, min_pool)), None)
        if deficient is None:
            return blocks, merges
        if len(blocks) == 1:
            return [], merges
        neighbors = [i for i in (deficient - 1, deficient + 1) if 0 <= i < len(blocks)]
        # Prefer the adjacent block that adds the most spare controls.
        neighbor = max(neighbors, key=lambda i: (len(blocks[i][3]) - blocks[i][2], -i))
        left, right = sorted((deficient, neighbor))
        a_lo, _, a_need, a_vals = blocks[left]
        _, b_hi, b_need, b_vals = blocks[right]
        blocks[left:right + 1] = [(a_lo, b_hi, a_need + b_need, np.concatenate((a_vals, b_vals)))]
        merges += 1


def _draw_control_sums(values, need, n_draws, rng):
    if len(values) == need:
        return np.full(n_draws, values.sum(), dtype=float)
    ranks = rng.random((n_draws, len(values)))
    picked = np.argpartition(ranks, need - 1, axis=1)[:, :need]
    return values[picked].sum(axis=1)


def run_residue_matched_analysis(
    residue_scores: pd.DataFrame,
    *,
    ref_start: int,
    ref_end: int,
    group_map: dict[str, str],
    n_draws: int = 2000,
    seed: int = 42,
    n_strata: int = 3,
    min_pool: int = 3,
    control_start: int | None = None,
    control_end: int | None = None,
    return_null: bool = False,
) -> dict:
    """候选位点 vs 同序列匹配随机位点的残基级比较。

    residue_scores: sequence_id, ref_pos, dz（每个位点的扰动位移，已按窗口聚合）
    group_map: sequence_id -> homolog_group
    control_start/control_end: 对照池的排除区间；默认与候选区间相同。
        当两个候选区相邻或重叠时，应设为两者的并集，避免对方的富集区混进对照。
    """
    for col in ("sequence_id", "ref_pos", "dz"):
        if col not in residue_scores.columns:
            raise ValueError(f"residue_scores 缺少列 {col}")

    if control_start is None:
        control_start = ref_start
    if control_end is None:
        control_end = ref_end

    if min(n_draws, n_strata, min_pool) < 1:
        raise ValueError("n_draws、n_strata 和 min_pool 必须为正")
    rng = np.random.default_rng(seed)
    table = residue_scores[np.isfinite(residue_scores["dz"])].copy()
    if table.duplicated(["sequence_id", "ref_pos"]).any():
        raise ValueError("同一序列和参考位点存在重复分数")

    seq_ids, observed, null_rows = [], [], []
    matched, unmatched = 0, 0
    pool_sizes: list[int] = []
    fallback: dict[int, int] = {}
    unmatched_sequences: list[str] = []

    for seq_id, grp in table.groupby("sequence_id", sort=False):
        lo, hi = int(grp["ref_pos"].min()), int(grp["ref_pos"].max())
        cand = grp[(grp["ref_pos"] >= ref_start) & (grp["ref_pos"] <= ref_end)]
        elig = grp[(grp["ref_pos"] < control_start) | (grp["ref_pos"] > control_end)]
        if cand.empty:
            continue
        strata_c = cand["ref_pos"].map(lambda p: _stratum(int(p), lo, hi, n_strata))
        strata_e = elig["ref_pos"].map(lambda p: _stratum(int(p), lo, hi, n_strata))
        needs = np.bincount(strata_c.to_numpy(dtype=int), minlength=n_strata)
        pools = [elig.loc[strata_e == s, "dz"].to_numpy(dtype=float) for s in range(n_strata)]
        blocks, merged_count = _disjoint_control_blocks(needs, pools, min_pool)
        if merged_count:
            fallback[merged_count] = fallback.get(merged_count, 0) + 1
        if not blocks:
            unmatched += len(cand)
            unmatched_sequences.append(str(seq_id))
            continue
        sums = np.zeros(n_draws)
        for _, _, need, values in blocks:
            if need:
                sums += _draw_control_sums(values, need, n_draws, rng)
                pool_sizes.append(len(values))

        matched += len(cand)
        seq_ids.append(seq_id)
        observed.append(float(cand["dz"].mean()))
        null_rows.append(sums / len(cand))

    if not observed:
        raise ValueError("没有可比较的序列：候选区间内缺少有限 dz")

    observed_arr = np.asarray(observed, dtype=float)
    null_mat = np.vstack(null_rows)  # (n_seq, n_draws)
    null_stat = np.nanmean(null_mat, axis=0)

    obs_stat = float(observed_arr.mean())
    p_upper = plus_one_p(obs_stat, null_stat)
    n_null = len(null_stat)
    p_lower = (1.0 + float(np.sum(null_stat <= obs_stat))) / (1.0 + n_null)
    p_two = min(1.0, 2.0 * min(p_upper, p_lower))
    effect = obs_stat - float(np.mean(null_stat))
    groups = np.asarray([group_map.get(s, s) for s in seq_ids])
    lo_ci, hi_ci = bootstrap_ci(observed_arr, cluster_ids=groups, n_boot=2000, seed=seed)
    effect_lo, effect_hi = bootstrap_ci(observed_arr - null_mat.mean(axis=1),
                                       cluster_ids=groups, n_boot=2000, seed=seed)

    return {
        "level": "residue",
        "ref_window": [int(ref_start), int(ref_end)],
        "n_sequences": len(seq_ids),
        "n_homolog_groups": int(len(set(groups))),
        "n_candidate_residues": int(matched),
        "n_unmatched_residues": int(unmatched),
        "unmatched_sequence_examples": unmatched_sequences[:10],
        "match_fraction": float(matched / (matched + unmatched)) if (matched + unmatched) else 0.0,
        "effective_sample_size_kish": float(kish_ess(groups)),
        "observed_mean_dz": obs_stat,
        "null_mean_dz": float(np.mean(null_stat)),
        "effect_dz": effect,
        "effect_ratio": obs_stat / float(np.mean(null_stat)) if np.mean(null_stat) else None,
        "effect_cohens_d": cohens_d(observed_arr, np.nanmean(null_mat, axis=1)),
        "p_plus_one": p_upper,
        "p_lower_tail": p_lower,
        "p_two_sided": p_two,
        "p_resolution_floor": resolution_floor(len(null_stat)),
        "observed_seq_mean_ci95": [float(lo_ci), float(hi_ci)],
        "effect_ci95": [float(effect_lo), float(effect_hi)],
        "sequence_level": describe(observed_arr),
        "null_percentiles": {
            "p50": float(np.percentile(null_stat, 50)),
            "p95": float(np.percentile(null_stat, 95)),
            "p99": float(np.percentile(null_stat, 99)),
        },
        "median_pool_size": float(np.median(pool_sizes)) if pool_sizes else None,
        "fallback_strata": {str(k): int(v) for k, v in sorted(fallback.items())},
        "n_draws": int(n_draws),
        "seed": int(seed),
        "n_strata": int(n_strata),
        "min_pool": int(min_pool),
        "null_sampling": "disjoint_strata_without_replacement",
        **({"null_stat": [float(x) for x in null_stat]} if return_null else {}),
    }
