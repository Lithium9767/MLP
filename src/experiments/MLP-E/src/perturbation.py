"""残基扰动与匹配随机基线的分析装配层。

主评分（冻结口径）
    Δz = 1 - cos(z_mut, z_wt)
其中 z 为 480 维窗口表示（ESM-2 窗口均值减去该蛋白实际 HMM 匹配残基均值）。

次级评分（仅作补充）
    fixed_cluster_share = 15 近邻中落在目标簇的比例
这是一个有界、可达的固定簇分数；它**不是**校准概率，窗口跳到别的簇时含义会变，
因此不进入主结论，只在冻结规格里登记为辅助量。

统计口径
    窗口 → 序列（等权）→ 同源组（bootstrap 重抽）。
    主检验统计量 = 序列级 Δz 的等权均值；零分布 = 每次抽样重算同一统计量。
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from null_model import build_sequence_index, null_sequence_means
from stats import bootstrap_ci, cohens_d, describe, kish_ess, plus_one_p, resolution_floor


def cosine_displacement(z_wt, z_mut) -> np.ndarray:
    """1 - 余弦相似度，逐行计算。两向量都为 0 时返回 nan。"""
    a = np.atleast_2d(np.asarray(z_wt, dtype=float))
    b = np.atleast_2d(np.asarray(z_mut, dtype=float))
    if a.shape != b.shape:
        raise ValueError(f"表示维度不一致: {a.shape} vs {b.shape}")
    na = np.linalg.norm(a, axis=1)
    nb = np.linalg.norm(b, axis=1)
    denom = na * nb
    out = np.full(a.shape[0], np.nan, dtype=float)
    good = denom > 0
    out[good] = 1.0 - np.sum(a[good] * b[good], axis=1) / denom[good]
    return out


def l2_displacement(z_wt, z_mut) -> np.ndarray:
    a = np.atleast_2d(np.asarray(z_wt, dtype=float))
    b = np.atleast_2d(np.asarray(z_mut, dtype=float))
    if a.shape != b.shape:
        raise ValueError(f"表示维度不一致: {a.shape} vs {b.shape}")
    return np.linalg.norm(a - b, axis=1)


def fixed_cluster_share(neighbor_labels, target_cluster: int) -> float:
    """目标簇在 15 个训练近邻中的占比；0..1，可达且有界。"""
    labels = np.asarray(list(neighbor_labels))
    if labels.size == 0:
        raise ValueError("空近邻列表")
    return float(np.mean(labels == target_cluster))


def build_score_lookup(scores: pd.DataFrame) -> dict[tuple[str, int, int], float]:
    for col in ("sequence_id", "start", "window_len", "dz"):
        if col not in scores.columns:
            raise ValueError(f"scores 缺少列 {col}")
    return {
        (str(r.sequence_id), int(r.start), int(r.window_len)): float(r.dz)
        for r in scores.itertuples(index=False)
    }


def run_matched_analysis(
    windows: pd.DataFrame,
    residues: pd.DataFrame,
    scores: pd.DataFrame,
    *,
    n_draws: int = 1000,
    seed: int = 42,
    n_strata: int = 5,
    coverage_floor: float = 0.8,
    mode: str = "position",
    min_pool: int = 3,
) -> dict:
    """对一份已筛选好的候选窗口表做观测 vs 匹配零分布的比较。"""
    if windows.empty:
        raise ValueError("候选窗口表为空")

    need = {"sequence_id", "homolog_group", "split", "start", "window_len", "cluster"}
    miss = need - set(windows.columns)
    if miss:
        raise ValueError(f"windows 缺少列: {sorted(miss)}")

    lookup = build_score_lookup(scores)
    index = build_sequence_index(
        residues[residues["sequence_id"].isin(windows["sequence_id"].unique())]
    )

    res = null_sequence_means(
        windows, index, lookup,
        n_draws=n_draws, seed=seed, n_strata=n_strata,
        coverage_floor=coverage_floor, mode=mode, min_pool=min_pool,
    )
    observed = res["observed"]
    null_seq = res["null_seq"]

    ok = np.isfinite(observed)
    groups = (
        windows.drop_duplicates("sequence_id")
        .set_index("sequence_id")
        .loc[res["seq_ids"], "homolog_group"]
        .to_numpy()
    )

    obs_mean = float(np.nanmean(observed))
    null_stat = np.nanmean(null_seq, axis=0)
    null_stat = null_stat[np.isfinite(null_stat)]

    p = plus_one_p(obs_mean, null_stat)
    effect = obs_mean - float(np.mean(null_stat))
    ratio = obs_mean / float(np.mean(null_stat)) if np.mean(null_stat) != 0 else None

    lo, hi = bootstrap_ci(observed[ok], cluster_ids=groups[ok], n_boot=2000, seed=seed)
    null_seq_means = np.nanmean(null_seq[:, ok], axis=0)
    seq_deltas = observed[ok] - null_seq_means

    clusters = sorted(pd.unique(windows["cluster"]))
    splits = sorted(pd.unique(windows["split"]))

    return {
        "cluster": [int(c) for c in clusters],
        "split": splits,
        "n_windows": int(len(windows)),
        "n_sequences": int(ok.sum()),
        "n_homolog_groups": int(len(set(groups[ok]))),
        "effective_sample_size_kish": float(kish_ess(groups[ok])),
        "observed_mean_dz": obs_mean,
        "null_mean_dz": float(np.mean(null_stat)),
        "null_sd_dz": float(np.std(null_stat, ddof=1)) if null_stat.size > 1 else None,
        "effect_dz": effect,
        "effect_ratio": ratio,
        "effect_cohens_d_sequence": cohens_d(observed[ok], null_seq_means),
        "p_plus_one": p,
        "p_resolution_floor": resolution_floor(len(null_stat)),
        "null_percentiles": {
            "p50": float(np.percentile(null_stat, 50)),
            "p95": float(np.percentile(null_stat, 95)),
            "p99": float(np.percentile(null_stat, 99)),
        },
        "observed_seq_mean_ci95": [float(lo), float(hi)],
        "sequence_level_deltas": describe(seq_deltas),
        "null_model": res["details"],
        "n_draws": int(n_draws),
        "seed": int(seed),
    }


def apply_shift(windows: pd.DataFrame, scores: pd.DataFrame, shift: int) -> pd.DataFrame:
    """位置敏感性：把窗口整体平移 shift 个残基，从同一置换打分表取 Δz。

    取不到分数的窗口保留但 dz 记 NaN，由汇总层计入未匹配，不允许静默丢弃。
    """
    lookup = build_score_lookup(scores)
    out = windows.copy()
    out["start"] = out["start"].astype(int) + int(shift)
    out["end"] = out["end"].astype(int) + int(shift)
    out["dz"] = [
        lookup.get((str(s), int(st), int(ln)), np.nan)
        for s, st, ln in zip(out["sequence_id"], out["start"], out["window_len"])
    ]
    return out


def summarize_shift_table(shifted: pd.DataFrame) -> dict:
    """给出平移后仍能取到分数、且落在参考覆盖范围内的窗口比例。"""
    n = len(shifted)
    got = shifted["dz"].notna()
    return {
        "n_windows": int(n),
        "n_scored": int(got.sum()),
        "scored_fraction": float(got.mean()) if n else 0.0,
        "mean_dz_on_scored": float(shifted.loc[got, "dz"].mean()) if got.any() else None,
    }
