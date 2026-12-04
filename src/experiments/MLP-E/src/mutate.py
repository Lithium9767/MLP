"""单点丙氨酸扫描：计算每个映射残基的表示位移 Δz。

    z_w   = mean( ESM-2 残基嵌入[start-1:end] ) - mean( ESM-2 残基嵌入[锚点] )
    Δz(r) = 1 - cos( z_mut(r), z_wt )

位点敏感性在该序列的**全部** 10 aa 窗口上聚合，候选区外的对照位点才有分可比。
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

from adapters import load_c_windows, load_d_windows
from contracts import START_STEP_AA, WINDOW_LEN_AA

WIDTH = WINDOW_LEN_AA
# (宽度, 平移)：一次前向覆盖全部窗口敏感性变体
VARIANTS = ((10, 0), (8, 0), (12, 0), (10, -2), (10, -1), (10, 1), (10, 2))


def cosine_disp(z_mut: np.ndarray, z_wt: np.ndarray, eps: float = 1e-12) -> np.ndarray:
    num = np.sum(z_mut * z_wt, axis=1)
    den = np.linalg.norm(z_mut, axis=1) * np.linalg.norm(z_wt, axis=1)
    return 1.0 - num / np.maximum(den, eps)


def load_sequences(path: str) -> pd.DataFrame:
    df = pd.read_csv(path, usecols=["internal_id", "sequence", "sequence_length"])
    df = df.drop_duplicates("internal_id")
    df["sequence"] = df["sequence"].astype(str)
    return df.set_index("internal_id")


def load_anchor_positions(path: str) -> dict[str, np.ndarray]:
    df = pd.read_csv(path, usecols=["internal_id", "raw_position", "hmm_match_state"])
    df = df[df["hmm_match_state"].notna()]
    return {sid: np.sort(grp["raw_position"].astype(int).to_numpy())
            for sid, grp in df.groupby("internal_id", sort=False)}


def load_reference_positions(path: str) -> dict[str, dict[int, int]]:
    df = pd.read_csv(path, usecols=["internal_id", "raw_position", "reference_position"])
    df = df[df["reference_position"].notna()]
    out: dict[str, dict[int, int]] = {}
    for r in df.itertuples(index=False):
        out.setdefault(r.internal_id, {})[int(r.raw_position)] = int(r.reference_position)
    return out


def reference_map_path(package: str, split: str) -> str:
    candidates = [
        os.path.join(package, "data", split, "prepared", "accepted_reference_mapping.csv"),
        os.path.join(package, "data", split, "residue_reference_mapping.csv"),
    ]
    for path in candidates:
        if os.path.isfile(path):
            return path
    raise FileNotFoundError(f"找不到 {split} 的参考映射表")


def build_jobs(package: str, c_package: str, split: str, cluster: int | tuple[int, ...],
               limit: int | None = None):
    """返回该簇涉及序列的**全部**窗口（带归档特征），用于位点级聚合。"""
    cw = load_c_windows(c_package)
    dw = load_d_windows(package)
    keys = ["split", "internal_id", "raw_start", "raw_end"]
    merged = cw[keys + ["archived_label", "homology_cluster"]].merge(
        dw[keys + ["sequence_length"]], on=keys, how="inner"
    )

    clusters = (cluster,) if isinstance(cluster, int) else cluster
    sel = merged[(merged["split"] == split) & merged["archived_label"].isin(clusters)]
    seq_ids = sorted(sel["internal_id"].unique())
    if limit:
        seq_ids = seq_ids[:limit]
    sel = merged[(merged["split"] == split) & merged["internal_id"].isin(seq_ids)].reset_index(drop=True)

    feat = os.path.join(package, "data", split, "prepared", "features.npz")
    if not os.path.isfile(feat):
        feat = os.path.join(package, split, "features.npz")
    with np.load(feat, allow_pickle=False) as z:
        ids = z["internal_id"].astype(str)
        starts = z["raw_start"].astype(int)
        feats = z["features"]
    lookup = {(i, int(s)): feats[k] for k, (i, s) in enumerate(zip(ids, starts))}
    sel["z_archived"] = [lookup.get((i, int(s))) for i, s in zip(sel["internal_id"], sel["raw_start"])]
    return sel[sel["z_archived"].notna()].reset_index(drop=True)


def coverage_extension(starts, seq_length, reference_positions):
    """Same 5-residue grid, adding windows with six or seven accepted mappings."""
    archived = set(starts)
    return np.array([
        start for start in range(1, seq_length - WIDTH + 2, START_STEP_AA)
        if start not in archived
        and 6 <= sum(pos in reference_positions for pos in range(start, start + WIDTH)) < 8
    ], dtype=int)


def run_scan(
    *,
    package: str,
    c_package: str,
    model_dir: str,
    split: str,
    cluster: int | tuple[int, ...],
    out_dir: str,
    device: str = "cuda",
    limit: int | None = None,
    coverage60: bool = False,
    forward=None,
    progress=None,
) -> dict:
    import torch
    from transformers import AutoModel, AutoTokenizer

    os.makedirs(out_dir, exist_ok=True)
    windows = build_jobs(package, c_package, split, cluster, limit)
    if windows.empty:
        raise ValueError("没有匹配的窗口")

    seqs = load_sequences(os.path.join(package, "data", "gvpa_v1", "metadata.csv"))
    anchors = load_anchor_positions(os.path.join(package, "data", "m2", "hmm_coordinate_map.csv"))
    refmap = load_reference_positions(reference_map_path(package, split))

    torch_device = torch.device(device if torch.cuda.is_available() else "cpu")
    tokenizer = AutoTokenizer.from_pretrained(model_dir, local_files_only=True)
    if forward is None:
        model = AutoModel.from_pretrained(
            model_dir, local_files_only=True, use_safetensors=True
        ).eval().to(torch_device)
        def forward(encoding):
            with torch.inference_mode():
                return model(**encoding).last_hidden_state

    rows: list[dict] = []
    variant_rows: list[dict] = []
    coverage_rows: list[dict] = []
    wt_checks: list[float] = []
    n_added_windows = 0
    n_sequences_added_windows = 0
    n_skipped_same = 0

    for number, (sid, grp) in enumerate(windows.groupby("internal_id", sort=True), 1):
        if sid not in seqs.index or sid not in anchors or sid not in refmap:
            continue
        seq = seqs.loc[sid, "sequence"]
        anchor_pos = anchors[sid]
        ref_of = refmap[sid]
        if len(anchor_pos) == 0:
            continue

        anchor_idx = torch.as_tensor(anchor_pos - 1, dtype=torch.long, device=torch_device)
        starts = grp["raw_start"].astype(int).to_numpy()
        ends = grp["raw_end"].astype(int).to_numpy()
        z_arch = np.stack(grp["z_archived"].to_numpy())

        targets = [int(p) for p in sorted(ref_of) if 1 <= int(p) <= len(seq)]
        kept, mutated = [], []
        for p in targets:
            if seq[p - 1] == "A":
                n_skipped_same += 1
                continue
            kept.append(p)
            mutated.append(seq[: p - 1] + "A" + seq[p:])
        if not kept:
            continue

        enc = tokenizer([seq] + mutated, return_tensors="pt", padding=True).to(torch_device)
        hidden = forward(enc)
        L = len(seq)
        emb = hidden[:, 1 : L + 1, :]
        background = emb[:, anchor_idx, :].mean(dim=1)
        wt = emb[0].cpu().numpy().astype(np.float32)
        mut = emb[1:].cpu().numpy().astype(np.float32)
        bg_wt = background[0].cpu().numpy().astype(np.float32)
        bg_mut = background[1:].cpu().numpy().astype(np.float32)

        z_wt = np.stack([wt[s - 1 : e].mean(axis=0) - bg_wt for s, e in zip(starts, ends)])
        wt_checks.append(float(np.abs(z_wt - z_arch).max()))

        kept_arr = np.asarray(kept)
        covers = (kept_arr[:, None] >= starts[None, :]) & (kept_arr[:, None] <= ends[None, :])
        added_starts = coverage_extension(starts, len(seq), ref_of) if coverage60 else np.array([], dtype=int)
        n_added_windows += len(added_starts)
        n_sequences_added_windows += bool(len(added_starts))

        # 一次前向内算出全部窗口变体：宽度 8/10/12，平移 -2..+2。
        # 残基与窗口的配对沿用原始 10 aa 定义，只改窗口区间，从而单独考察窗口参数。
        for width, shift in VARIANTS:
            s2 = starts + shift
            e2 = s2 + width - 1
            valid = (s2 >= 1) & (e2 <= len(seq))
            dz = np.full((len(kept), len(starts)), np.nan, dtype=np.float32)
            if valid.any():
                z_wt_v = np.stack([wt[a - 1 : b].mean(axis=0) - bg_wt
                                   for a, b in zip(s2[valid], e2[valid])])
                for jj, j in enumerate(np.where(valid)[0]):
                    z_mut = mut[:, s2[j] - 1 : e2[j], :].mean(axis=1) - bg_mut
                    dz[:, j] = cosine_disp(z_mut, np.repeat(z_wt_v[jj][None, :], len(kept), axis=0))

            baseline = (width, shift) == (WIDTH, 0)
            if baseline and coverage60:
                expanded = [dz]
                expanded_covers = [covers]
                for start in added_starts:
                    end = start + WIDTH - 1
                    wt_feature = wt[start - 1:end].mean(axis=0) - bg_wt
                    mut_features = mut[:, start - 1:end].mean(axis=1) - bg_mut
                    expanded.append(cosine_disp(mut_features, wt_feature[None, :])[:, None])
                    expanded_covers.append(((kept_arr >= start) & (kept_arr <= end))[:, None])
                coverage_scores = np.concatenate(expanded, axis=1)
                coverage_selected = np.concatenate(expanded_covers, axis=1)
            for i, p in enumerate(kept):
                if baseline and coverage60:
                    keep = coverage_selected[i] & np.isfinite(coverage_scores[i])
                    if keep.any():
                        coverage_rows.append({
                            "sequence_id": sid, "ref_pos": int(ref_of[p]),
                            "dz": float(coverage_scores[i, keep].mean()), "n_windows": int(keep.sum()),
                        })
                sel = covers[i] & np.isfinite(dz[i])
                if not sel.any():
                    continue
                row = {"sequence_id": sid, "ref_pos": int(ref_of[p]),
                       "width": int(width), "shift": int(shift),
                       "dz": float(dz[i, sel].mean()), "n_windows": int(sel.sum()),
                       "raw_position": int(p)}
                if baseline:
                    rows.append(dict(row))
                variant_rows.append(dict(row))
        if progress is not None:
            progress(number)

    scores = pd.DataFrame(rows)
    if scores.empty:
        raise ValueError("没有产生任何残基分数")
    scores = (
        scores.groupby(["sequence_id", "ref_pos"], as_index=False)
        .agg(dz=("dz", "mean"), n_windows=("n_windows", "sum"))
    )
    scores_path = os.path.join(out_dir, "residue_scores.csv")
    scores.to_csv(scores_path, index=False)

    variants_path = None
    variants = pd.DataFrame(variant_rows)
    if not variants.empty:
        variants = (
            variants.groupby(["sequence_id", "ref_pos", "width", "shift"], as_index=False)
            .agg(dz=("dz", "mean"), n_windows=("n_windows", "sum"))
        )
        variants_path = os.path.join(out_dir, "residue_scores_variants.csv")
        variants.to_csv(variants_path, index=False)

    coverage_paths = {}
    if coverage60:
        coverage_path = os.path.join(out_dir, "residue_scores_coverage60.csv")
        (pd.DataFrame(coverage_rows).groupby(["sequence_id", "ref_pos"], as_index=False)
         .agg(dz=("dz", "mean"), n_windows=("n_windows", "sum"))
         .to_csv(coverage_path, index=False))
        coverage_paths["residue_scores_coverage60"] = coverage_path

    groups = (
        windows.drop_duplicates("internal_id")[["internal_id", "homology_cluster"]]
        .rename(columns={"internal_id": "sequence_id", "homology_cluster": "homolog_group"})
    )
    groups_path = os.path.join(out_dir, "groups.csv")
    groups.to_csv(groups_path, index=False)

    return {
        "split": split,
        "cluster": cluster,
        "n_sequences": int(scores["sequence_id"].nunique()),
        "n_residue_scores": int(len(scores)),
        "n_skipped_already_alanine": int(n_skipped_same),
        "max_abs_wt_vs_archived": float(np.max(wt_checks)) if wt_checks else None,
        "device": str(torch_device),
        "model_dir": os.path.abspath(model_dir),
        "coverage_60_added_windows": int(n_added_windows),
        "coverage_60_sequences_with_added_windows": int(n_sequences_added_windows),
        "paths": ({"residue_scores": scores_path, "groups": groups_path, **coverage_paths,
                   **({"residue_scores_variants": variants_path} if variants_path else {})}),
        "n_variants": int(len(VARIANTS)),
        "n_variant_rows": int(len(variants)),
        "dz_summary": {
            "mean": float(scores["dz"].mean()),
            "sd": float(scores["dz"].std(ddof=1)),
            "min": float(scores["dz"].min()),
            "max": float(scores["dz"].max()),
        },
    }
