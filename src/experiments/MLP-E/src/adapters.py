"""适配 C / D 真实交接包，映射到 E 侧统一字段。

真实列名（2026-11-30 交接）：
- C `spectral_c_windows.csv`: split, window_id, internal_id, sequence_sha256,
  homology_cluster, raw_start, raw_end, archived_label, parent, child, ...
- C `spectral_c_residues.csv`: split, window_id, internal_id, raw_position,
  hmm_match_state, hmm_mapping_status, 7r1c_author_residue_number, 7r1c_modeled, ...
- D `discovery/core_windows.csv` / `validation/windows.csv`: internal_id,
  sequence_sha256, homology_cluster, split, sequence_length, window_length,
  raw_start, raw_end, accepted_mapping_count, reference_positions, ...

对接键：`split, internal_id, raw_start, raw_end`（窗口），`raw_position`（残基）。
窗口起止为 1-based 闭区间。
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

C_ROOT = "data/processed/m3_c"
C_WINDOWS = f"{C_ROOT}/spectral_c_audit_final_20261130/spectral_c_windows.csv"
C_RESIDUES = f"{C_ROOT}/spectral_c_audit_final_20261130/spectral_c_residues.csv"
C_REGION_EVIDENCE = f"{C_ROOT}/c_final_evidence_20261130/c_region_coordinate_evidence.csv"
C_RESIDUE_EVIDENCE = f"{C_ROOT}/c_final_evidence_20261130/c_residue_evidence.csv"
D_DISCOVERY_WINDOWS = "discovery/core_windows.csv"
D_VALIDATION_WINDOWS = "validation/windows.csv"


def parse_positions(value) -> list[int]:
    """把 '13;14;15' 解析成整数列表；空值返回空列表。"""
    if value is None or (isinstance(value, float) and np.isnan(value)):
        return []
    text = str(value).strip()
    if not text or text.lower() == "nan":
        return []
    return [int(x) for x in text.split(";") if x.strip()]


def load_c_windows(base: str) -> pd.DataFrame:
    df = pd.read_csv(os.path.join(base, C_WINDOWS))
    df["archived_label"] = df["archived_label"].astype(int)
    return df


def load_c_residues(base: str) -> pd.DataFrame:
    return pd.read_csv(os.path.join(base, C_RESIDUES), low_memory=False)


def _resolve(base: str, *relatives: str) -> str:
    """兼容两种交付布局：D 原包在根下，D2 完整包在 data/ 下。"""
    for rel in relatives:
        path = os.path.join(base, rel)
        if os.path.isfile(path):
            return path
    raise FileNotFoundError(f"在 {base} 下找不到: {' / '.join(relatives)}")


def load_d_windows(base: str) -> pd.DataFrame:
    disc = pd.read_csv(_resolve(base, "data/discovery/prepared/core_windows.csv",
                                "discovery/core_windows.csv"))
    val = pd.read_csv(_resolve(base, "data/validation/prepared/windows.csv",
                               "validation/windows.csv"))
    disc["split"] = "discovery"
    val["split"] = "validation"
    return pd.concat([disc, val], ignore_index=True)


def load_region_map(base: str) -> pd.DataFrame:
    """归档簇号 → 区域名 / 7R1C 区间。字符串区间形如 '53–62'。"""
    df = pd.read_csv(os.path.join(base, C_REGION_EVIDENCE))
    rows = []
    for _, r in df.iterrows():
        span = str(r["7r1c_author_span"])
        lo, hi = [int(x) for x in span.replace("–", "-").split("-")]
        rows.append(
            {
                "cluster": int(r["archived_label"]),
                "region": r["region"],
                "ref_start": lo,
                "ref_end": hi,
                "split": r["split"],
            }
        )
    return pd.DataFrame(rows).drop_duplicates(["cluster", "ref_start", "ref_end"]).reset_index(drop=True)


def canonical_windows(cw: pd.DataFrame, dw: pd.DataFrame) -> pd.DataFrame:
    """返回 E 侧规范窗口表（仅保留审计通过所需字段）。"""
    keys = ["split", "internal_id", "raw_start", "raw_end"]
    merged = cw[keys + ["window_id", "sequence_sha256", "homology_cluster",
                        "archived_label", "parent", "child", "accepted_reference_fraction"]].merge(
        dw[keys + ["sequence_length", "window_length", "accepted_mapping_count", "reference_positions"]],
        on=keys, how="inner", suffixes=("_c", "_d"),
    )
    out = pd.DataFrame(
        {
            "split": merged["split"],
            "sequence_id": merged["internal_id"],
            "homolog_group": merged["homology_cluster"],
            "start": merged["raw_start"].astype(int),
            "end": merged["raw_end"].astype(int),
            "window_len": merged["window_length"].astype(int),
            "seq_len": merged["sequence_length"].astype(int),
            "window_id": merged["window_id"],
            "cluster": merged["archived_label"].astype(int),
            "parent": merged["parent"],
            "child": merged["child"],
            "mapping_coverage": merged["accepted_reference_fraction"].astype(float),
            "accepted_mapping_count": merged["accepted_mapping_count"],
        }
    )
    return out


def canonical_residues(cr: pd.DataFrame) -> pd.DataFrame:
    out = pd.DataFrame(
        {
            "split": cr["split"],
            "window_id": cr["window_id"],
            "sequence_id": cr["internal_id"],
            "res_index": cr["raw_position"].astype(int),
            "hmm_pos": pd.to_numeric(cr["hmm_match_state"], errors="coerce"),
            "ref_pos": pd.to_numeric(cr["7r1c_author_residue_number"], errors="coerce"),
            "mapped": cr["hmm_mapping_status"].eq("match"),
            "mapping_source": cr["reference_mapping_source"],
            "modeled": cr["7r1c_modeled"],
        }
    )
    return out
