"""统计口径：plus-one 置换 p 值、同源组 bootstrap、效应量与有效样本量。

设计约束（来自 reports/M3/e_handoff_technical_check.md 的 5 条修正）：
- 零置换不能报 p=0.000，必须 plus-one 或写明确上界；
- 窗口高度重叠，不能把窗口当独立样本，主检验单位是序列，区间按同源组重抽；
- 报告有效样本量，而不是只报窗口数。
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def resolution_floor(n_perm: int) -> float:
    """n 次置换能达到的最小可报 p 值。"""
    if n_perm < 1:
        raise ValueError("n_perm 必须 >= 1")
    return 1.0 / (n_perm + 1.0)


def plus_one_p(observed: float, null_values) -> float:
    """p = (1 + #{null >= observed}) / (1 + n)。

    零超出时返回 1/(n+1) 而不是 0，并在结果里同时给出上界。
    """
    arr = np.asarray(list(null_values), dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        raise ValueError("空置换分布，无法计算 p 值")
    exceed = float(np.sum(arr >= observed))
    return (1.0 + exceed) / (1.0 + arr.size)


def kish_ess(cluster_ids) -> float:
    """同源组层面的有效样本量：ESS = (Σ n_c)² / Σ n_c²。"""
    counts = pd.Series(list(cluster_ids)).value_counts().to_numpy(dtype=float)
    if counts.size == 0:
        return 0.0
    return float(counts.sum() ** 2 / np.sum(counts ** 2))


def bootstrap_ci(
    values,
    *,
    cluster_ids=None,
    stat=np.mean,
    n_boot: int = 2000,
    alpha: float = 0.05,
    seed: int = 42,
) -> tuple[float, float]:
    """百分位 bootstrap。给定 cluster_ids 时按组整块重抽（cluster bootstrap）。"""
    vals = np.asarray(list(values), dtype=float)
    if vals.size == 0:
        raise ValueError("空样本，无法 bootstrap")

    rng = np.random.default_rng(seed)
    if cluster_ids is None:
        idx = rng.integers(0, vals.size, size=(n_boot, vals.size))
        boot = np.array([stat(vals[i]) for i in idx])
    else:
        groups = pd.DataFrame({"v": vals, "g": list(cluster_ids)})
        keys = groups["g"].unique()
        buckets = {k: groups.loc[groups["g"] == k, "v"].to_numpy(dtype=float) for k in keys}
        boot = np.empty(n_boot, dtype=float)
        n_keys = len(keys)
        for b in range(n_boot):
            pick = rng.integers(0, n_keys, size=n_keys)
            merged = np.concatenate([buckets[keys[p]] for p in pick])
            boot[b] = stat(merged)

    lo = float(np.quantile(boot, alpha / 2))
    hi = float(np.quantile(boot, 1 - alpha / 2))
    return lo, hi


def cohens_d(treatment, control) -> float:
    """合并标准差的标准均差。分母为 0 时返回 0 并应由调用方标注。"""
    a = np.asarray(list(treatment), dtype=float)
    b = np.asarray(list(control), dtype=float)
    na, nb = a.size, b.size
    if na < 2 or nb < 2:
        return 0.0
    pooled = np.sqrt(((na - 1) * a.var(ddof=1) + (nb - 1) * b.var(ddof=1)) / (na + nb - 2))
    if pooled == 0 or not np.isfinite(pooled):
        return 0.0
    return float((a.mean() - b.mean()) / pooled)


def bh_adjust(pvals) -> np.ndarray:
    """Benjamini–Hochberg。候选只有 2 个，用于给出校正后的参考值。"""
    p = np.asarray(list(pvals), dtype=float)
    n = p.size
    order = np.argsort(p)
    ranked = p[order]
    adjusted = ranked * n / np.arange(1, n + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(adjusted, 0.0, 1.0)
    return out


def describe(values) -> dict:
    """一组标量的描述统计，全部转成可严格 JSON 化的 float。"""
    v = np.asarray(list(values), dtype=float)
    v = v[np.isfinite(v)]
    if v.size == 0:
        return {"n": 0, "mean": None, "sd": None, "median": None, "min": None, "max": None}
    return {
        "n": int(v.size),
        "mean": float(v.mean()),
        "sd": float(v.std(ddof=1)) if v.size > 1 else None,
        "median": float(np.median(v)),
        "min": float(v.min()),
        "max": float(v.max()),
    }
