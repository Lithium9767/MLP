"""用逐残基嵌入复现冻结窗口特征，并与归档 features.npz 逐元素比对。

冻结口径（D 的 features/spectral_windows.py::build_window_features）：
    background = mean( embedding[HMM 实际匹配残基] )
    z_w        = mean( embedding[start-1:end] ) - background
只保留 accepted_mapping_count >= 8 的窗口。
"""
from __future__ import annotations

import glob
import os

import numpy as np
import pandas as pd

WIDTH = 10
MIN_ACCEPTED = 8
DIM = 480


def load_anchor_map(path: str) -> dict[str, dict[int, int]]:
    df = pd.read_csv(path, usecols=["internal_id", "raw_position", "hmm_match_state"])
    df = df[df["hmm_match_state"].notna()]
    out: dict[str, dict[int, int]] = {}
    for r in df.itertuples(index=False):
        out.setdefault(r.internal_id, {})[int(r.hmm_match_state)] = int(r.raw_position)
    return out


def cache_index(cache_root: str) -> dict[str, str]:
    files = glob.glob(os.path.join(cache_root, "**", "*.npz"), recursive=True)
    return {os.path.basename(f): f for f in files}


def window_table_path(pkg: str, split: str) -> str:
    candidates = [
        os.path.join(pkg, "data", split, "prepared", "core_windows.csv"),
        os.path.join(pkg, "data", split, "prepared", "windows.csv"),
        os.path.join(pkg, split, "core_windows.csv"),
        os.path.join(pkg, split, "windows.csv"),
    ]
    for path in candidates:
        if os.path.isfile(path):
            return path
    raise FileNotFoundError(f"找不到 {split} 的窗口表")


def features_path(pkg: str, split: str) -> str:
    candidates = [os.path.join(pkg, "data", split, "prepared", "features.npz"),
                  os.path.join(pkg, split, "features.npz")]
    for path in candidates:
        if os.path.isfile(path):
            return path
    raise FileNotFoundError(f"找不到 {split} 的 features.npz")


def embeddings_manifest_path(pkg: str, split: str) -> str:
    candidates = [os.path.join(pkg, "data", split, "embeddings", "embedding_manifest.csv"),
                  os.path.join(pkg, split, "embeddings", "embedding_manifest.csv")]
    for path in candidates:
        if os.path.isfile(path):
            return path
    raise FileNotFoundError(f"找不到 {split} 的 embedding_manifest.csv")


def embeddings_cache_dir(pkg: str, split: str) -> str:
    candidates = [os.path.join(pkg, "data", split, "embeddings", "cache"),
                  os.path.join(pkg, split, "embeddings", "cache")]
    for path in candidates:
        if os.path.isdir(path):
            return path
    raise FileNotFoundError(f"找不到 {split} 的 embeddings/cache")


def reproduce(
    features: np.ndarray,
    feature_ids: np.ndarray,
    feature_starts: np.ndarray,
    anchors: dict[str, dict[int, int]],
    cache: dict[str, str],
    seq_sha: dict[str, str],
) -> dict:
    expected = pd.DataFrame({"internal_id": feature_ids, "raw_start": feature_starts})
    expected["row"] = np.arange(len(expected))

    max_abs = 0.0
    checked = 0
    missing_cache: list[str] = []
    missing_anchor: list[str] = []

    for sid, grp in expected.groupby("internal_id", sort=True):
        sha = seq_sha.get(sid)
        path = cache.get(f"{sha}.npz") if sha else None
        if path is None:
            missing_cache.append(sid)
            continue
        if sid not in anchors:
            missing_anchor.append(sid)
            continue
        with np.load(path, allow_pickle=False) as z:
            emb = z["residue_embedding"]
        anchor_pos = np.array([anchors[sid][h] for h in sorted(anchors[sid])], dtype=int)
        background = emb[anchor_pos - 1].mean(axis=0)
        cum = np.concatenate([np.zeros((1, emb.shape[1]), dtype=np.float64),
                              np.cumsum(emb, axis=0, dtype=np.float64)])
        starts = grp["raw_start"].to_numpy(dtype=int)
        recomputed = ((cum[starts - 1 + WIDTH] - cum[starts - 1]) / WIDTH - background).astype(np.float32)
        max_abs = max(max_abs, float(np.abs(recomputed - features[grp["row"].to_numpy()]).max()))
        checked += len(grp)

    return {
        "n_windows_checked": int(checked),
        "max_abs_difference": max_abs,
        "missing_cache_sequences": missing_cache,
        "missing_anchor_sequences": missing_anchor,
    }


def run_verify(package: str, anchors_path: str | None = None, tolerance: float = 1e-5) -> dict:
    anchor_path = anchors_path or os.path.join(package, "data", "m2", "hmm_coordinate_map.csv")
    anchors = load_anchor_map(anchor_path)

    results = {}
    for split in ("discovery", "validation"):
        try:
            win = pd.read_csv(window_table_path(package, split))
            manifest = pd.read_csv(embeddings_manifest_path(package, split))
            cache = cache_index(embeddings_cache_dir(package, split))
            with np.load(features_path(package, split), allow_pickle=False) as z:
                features = z["features"]
                ids = z["internal_id"].astype(str)
                starts = z["raw_start"].astype(int)
        except FileNotFoundError as exc:
            results[split] = {"status": "missing_inputs", "error": str(exc)}
            continue

        if "accepted_mapping_count" in win.columns:
            win = win[win["accepted_mapping_count"] >= MIN_ACCEPTED]
        seq_sha = dict(zip(manifest["internal_id"].astype(str),
                           manifest["sequence_sha256"].astype(str)))
        res = reproduce(features, ids, starts, anchors, cache, seq_sha)
        res["n_features"] = int(features.shape[0])
        res["features_dtype"] = str(features.dtype)
        res["status"] = "exact" if res["max_abs_difference"] <= tolerance and not res["missing_cache_sequences"] else "mismatch"
        results[split] = res

    return {
        "stage": "E_feature_reproduction",
        "width": WIDTH,
        "min_accepted": MIN_ACCEPTED,
        "tolerance": tolerance,
        "results": results,
        "verdict": "pass" if all(r.get("status") == "exact" for r in results.values()) else "fail",
    }
