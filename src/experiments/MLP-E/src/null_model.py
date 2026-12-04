"""匹配随机对照的构造。

针对技术核验第 1、2 条修正：
- 旧做法只在“簇内窗口数”上匹配，随机窗口取自全部发现集窗口，未控制长度、位置和
  重叠窗口依赖，p 值只检验了无条件窗口零假设；
- 新做法要求：同一序列、同一窗口长度、同一 5 aa 起点网格、同一覆盖等级，
  并在位置分层内抽样；不能匹配的窗口单独计数，不允许悄悄丢掉。

零模型分三档，主结论只用 N1：
- N0 uniform  同序列内任意合法网格起点（控制序列与长度，不控制位置）；
- N1 position 同序列 + 同位置分层 + 同长度（主零模型，控制长度与粗位置）；
- N2 global   跨序列全局抽样（复刻旧口径，只作为“旧结论为何不可用”的对照）。
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from contracts import START_STEP_AA

MODES = ("position", "uniform", "global")


class SequenceIndex:
    """单条序列的残基映射与网格覆盖索引。"""

    __slots__ = ("sequence_id", "length", "mapped", "_prefix")

    def __init__(self, sequence_id: str, res_index, mapped):
        res_index = np.asarray(res_index, dtype=int)
        mapped = np.asarray(mapped, dtype=bool)
        self.sequence_id = sequence_id
        self.length = int(res_index.max()) if res_index.size else 0
        self.mapped = np.zeros(self.length + 2, dtype=bool)
        self.mapped[res_index] = mapped
        self._prefix = np.concatenate([[0], np.cumsum(self.mapped[1:self.length + 1])])

    def coverage(self, start: int, window_len: int) -> float:
        end = start + window_len - 1
        if start < 1 or end > self.length:
            return 0.0
        return float((self._prefix[end] - self._prefix[start - 1]) / window_len)

    def grid_starts(self, window_len: int, step: int = START_STEP_AA) -> list[int]:
        last = self.length - window_len + 1
        if last < 1:
            return []
        return list(range(1, last + 1, step))


def build_sequence_index(residues: pd.DataFrame) -> dict[str, SequenceIndex]:
    if "mapped" not in residues.columns:
        raise ValueError("residues 缺少 mapped 列")
    out = {}
    for seq_id, grp in residues.groupby("sequence_id", sort=False):
        out[seq_id] = SequenceIndex(seq_id, grp["res_index"], grp["mapped"])
    return out


def stratum_of(start: int, window_len: int, seq_len: int, n_strata: int) -> int:
    """按窗口中心相对位置分箱，用于 N1 的位置匹配。"""
    if n_strata <= 1 or seq_len <= window_len:
        return 0
    center = start + (window_len - 1) / 2.0
    rel = (center - window_len / 2.0) / max(seq_len - window_len, 1)
    return int(min(max(rel * n_strata, 0.0), n_strata - 1))


def build_pools(
    windows: pd.DataFrame,
    index: dict[str, SequenceIndex],
    score_lookup: dict[tuple[str, int, int], float],
    *,
    n_strata: int = 5,
    coverage_floor: float = 0.8,
) -> dict[tuple[str, int, int], np.ndarray]:
    """为每个 (sequence, stratum, window_len) 预构造合法起点池。

    池内只保留：网格上、覆盖达标、且在置换打分表里能查到有限分数的起点。
    """
    raw: dict[tuple[str, int, int], list[int]] = {}
    for seq_id, grp in windows.groupby("sequence_id", sort=False):
        idx = index.get(seq_id)
        if idx is None:
            continue
        for window_len in sorted(grp["window_len"].astype(int).unique()):
            for s in idx.grid_starts(int(window_len)):
                if idx.coverage(s, int(window_len)) < coverage_floor:
                    continue
                if not np.isfinite(score_lookup.get((seq_id, s, int(window_len)), np.nan)):
                    continue
                st = stratum_of(s, int(window_len), idx.length, n_strata)
                raw.setdefault((seq_id, st, int(window_len)), []).append(s)
    return {k: np.asarray(sorted(v), dtype=int) for k, v in raw.items()}


def _sequence_pool(
    pools: dict[tuple[str, int, int], np.ndarray],
    seq_id: str,
    window_len: int,
    stratum: int | None,
) -> np.ndarray:
    """取出某序列同长度的候选起点；stratum=None 表示跨所有位置层合并。"""
    parts = [
        v for (s, st, ln), v in pools.items()
        if s == seq_id and ln == window_len and (stratum is None or st == stratum)
    ]
    return np.concatenate(parts) if parts else np.array([], dtype=int)


def _matched_pool(
    pools: dict[tuple[str, int, int], np.ndarray],
    seq_id: str,
    window_len: int,
    stratum: int,
    n_strata: int,
    observed: int,
    *,
    min_pool: int = 3,
) -> tuple[np.ndarray, int]:
    """按位置分层取匹配池；池太小就逐层向外合并，并记录合并层级。

    返回 (pool, level)。level=0 表示严格同层；>0 表示合并了邻居层；
    -1 表示退化到全序列。任何退化都进 details，不能静默发生。
    """
    order = [stratum]
    for d in range(1, n_strata):
        for cand in (stratum - d, stratum + d):
            if 0 <= cand < n_strata and cand not in order:
                order.append(cand)

    collected: list[np.ndarray] = []
    for level, st in enumerate(order):
        arr = _sequence_pool(pools, seq_id, window_len, st)
        arr = arr[arr != observed]
        if arr.size >= min_pool:
            return arr, level
        collected.append(arr)

    merged = np.unique(np.concatenate(collected)) if collected else np.array([], dtype=int)
    merged = merged[merged != observed]
    if merged.size:
        return merged, len(order)

    allp = _sequence_pool(pools, seq_id, window_len, None)
    return allp[allp != observed], -1


def _global_dz_pool(score_lookup, window_len: int) -> np.ndarray:
    return np.asarray(
        [v for (_, _, ln), v in score_lookup.items() if ln == window_len and np.isfinite(v)],
        dtype=float,
    )


def null_sequence_means(
    windows: pd.DataFrame,
    index: dict[str, SequenceIndex],
    score_lookup: dict[tuple[str, int, int], float],
    *,
    n_draws: int = 1000,
    seed: int = 42,
    n_strata: int = 5,
    coverage_floor: float = 0.8,
    mode: str = "position",
    min_pool: int = 3,
    collect_draws: bool = False,
) -> dict:
    """逐窗口抽匹配的随机起点，聚合到序列层面，得到零分布。

    返回:
        null_seq   shape (n_draws, n_sequences)
        observed   shape (n_sequences,)
        seq_ids
        details    匹配/未匹配计数、候选池大小
    """
    if mode not in MODES:
        raise ValueError(f"未知 mode: {mode}, 可选 {MODES}")
    if n_strata < 1:
        raise ValueError("n_strata 必须 >= 1")

    w = windows.copy()
    w["window_len"] = w["window_len"].astype(int)

    pools = build_pools(w, index, score_lookup, n_strata=n_strata, coverage_floor=coverage_floor)
    global_cache = {int(ln): _global_dz_pool(score_lookup, int(ln)) for ln in w["window_len"].unique()}

    seq_ids = sorted(w["sequence_id"].unique())
    seq_pos = {s: i for i, s in enumerate(seq_ids)}
    null_seq = np.full((n_draws, len(seq_ids)), np.nan, dtype=float)
    observed = np.full(len(seq_ids), np.nan, dtype=float)

    rng = np.random.default_rng(seed)
    matched = 0
    unmatched = 0
    pool_sizes: list[int] = []
    unmatched_examples: list[dict] = []
    draw_log: list[dict] = []
    fallback_counts: dict[int, int] = {}

    for seq_id, grp in w.groupby("sequence_id", sort=False):
        idx = index.get(seq_id)
        grp = grp.reset_index(drop=True)
        if idx is None:
            unmatched += len(grp)
            continue

        block = np.full((len(grp), n_draws), np.nan, dtype=float)
        obs_vals = np.full(len(grp), np.nan, dtype=float)
        ok_rows: list[int] = []

        for r, row in grp.iterrows():
            window_len = int(row["window_len"])
            start = int(row["start"])
            obs = score_lookup.get((seq_id, start, window_len), np.nan)
            obs_vals[r] = obs

            starts: np.ndarray | None = None
            level = 0
            if mode == "global":
                dz_pool = global_cache.get(window_len, np.array([], dtype=float))
            else:
                stratum = stratum_of(start, window_len, idx.length, n_strata)
                if mode == "position":
                    starts, level = _matched_pool(
                        pools, seq_id, window_len, stratum, n_strata, start,
                        min_pool=min_pool,
                    )
                else:  # uniform
                    allp = _sequence_pool(pools, seq_id, window_len, None)
                    starts = allp[allp != start]

                dz_pool = np.asarray(
                    [score_lookup.get((seq_id, int(s), window_len), np.nan) for s in starts],
                    dtype=float,
                )
                finite = np.isfinite(dz_pool)
                dz_pool = dz_pool[finite]
                starts = starts[finite]

            if dz_pool.size == 0 or not np.isfinite(obs):
                unmatched += 1
                if len(unmatched_examples) < 20:
                    unmatched_examples.append(
                        {"sequence_id": seq_id, "start": start,
                         "window_len": window_len, "pool_size": int(dz_pool.size)}
                    )
                continue

            matched += 1
            pool_sizes.append(int(dz_pool.size))
            fallback_counts[level] = fallback_counts.get(level, 0) + 1
            picks = rng.integers(0, dz_pool.size, size=n_draws)
            block[r, :] = dz_pool[picks]
            ok_rows.append(r)

            if collect_draws:
                draw_log.append(
                    {
                        "sequence_id": seq_id,
                        "window_len": window_len,
                        "observed_start": start,
                        "stratum": stratum_of(start, window_len, idx.length, n_strata),
                        "pool_level": level,
                        "null_starts": [int(s) for s in starts[picks]] if starts is not None else None,
                        "null_dz": [float(v) for v in dz_pool[picks]],
                    }
                )

        if ok_rows:
            i = seq_pos[seq_id]
            null_seq[:, i] = np.nanmean(block[ok_rows, :], axis=0)
            observed[i] = np.nanmean(obs_vals[ok_rows])

    total = int(len(w))
    details = {
        "mode": mode,
        "n_windows": total,
        "n_matched_windows": int(matched),
        "n_unmatched_windows": int(unmatched),
        "match_fraction": float(matched / total) if total else 0.0,
        "median_pool_size": float(np.median(pool_sizes)) if pool_sizes else None,
        "min_pool_size": int(min(pool_sizes)) if pool_sizes else None,
        "n_sequences": len(seq_ids),
        "n_draws": int(n_draws),
        "fallback_level_counts": {str(k): int(v) for k, v in sorted(fallback_counts.items())},
        "unmatched_examples": unmatched_examples,
    }
    return {
        "null_seq": null_seq,
        "observed": observed,
        "seq_ids": seq_ids,
        "details": details,
        "draws": draw_log,
    }
