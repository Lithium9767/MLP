"""答辩用图：零分布对照图与残基证据轨道图。"""
from __future__ import annotations

import numpy as np
import pandas as pd

CONSERVATION_CANDIDATES = (
    "discovery_primary_weighted_conservation",
    "discovery_primary_mafft_weighted_conservation",
    "conservation_score",
)


def plot_null(summary: dict, null_values, path: str) -> str:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    null = np.asarray(null_values, dtype=float)
    null = null[np.isfinite(null)]
    observed = float(summary["observed_mean_dz"])
    p_up = float(summary["p_plus_one"])
    floor = float(summary["p_resolution_floor"])

    fig, ax = plt.subplots(figsize=(7.2, 3.4), dpi=170)
    ax.hist(null, bins=40, color="#8fb3d9", edgecolor="none", label="matched null draws")
    ax.axvline(observed, color="#c0392b", lw=2.0, label=f"observed = {observed:.4f}")
    ax.set_xlabel("sequence-level mean Δz")
    ax.set_ylabel("draws")
    ax.set_title(
        f"matched random baseline (n={len(null)} draws)\n"
        f"p_upper={p_up:.4g}; p_two={float(summary.get('p_two_sided', float('nan'))):.4g}; "
        f"floor={floor:.4g}",
        fontsize=9,
    )
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return path


def _conservation_column(table: pd.DataFrame) -> str | None:
    for name in CONSERVATION_CANDIDATES:
        if name in table.columns and table[name].notna().any():
            return name
    return None


def plot_evidence_track(
    table: pd.DataFrame, *, cluster: int, band: tuple[int, int], path: str
) -> str:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sub = table[(table["archived_label"].astype(int) == cluster)].copy()
    sub["ref_pos"] = pd.to_numeric(sub["7r1c_author_residue_number"], errors="coerce")
    sub = sub.dropna(subset=["ref_pos"]).sort_values("ref_pos")

    fig, (ax1, ax2) = plt.subplots(
        2, 1, figsize=(8.6, 4.4), dpi=170, sharex=True,
        gridspec_kw={"height_ratios": [2, 1]},
    )
    ax1.bar(sub["ref_pos"], sub["e_perturbation_score"], width=0.75,
            color="#2e6da4", label="observed Δz")
    ax1.plot(sub["ref_pos"], sub["e_matched_control_score"], color="#e67e22",
             lw=1.4, marker="o", ms=2.4, label="matched control")
    ax1.axvspan(band[0] - 0.5, band[1] + 0.5, color="#d62728", alpha=0.08, lw=0)
    ax1.set_ylabel("mean Δz")
    ax1.set_title(f"cluster {cluster}: residue-level perturbation", fontsize=9)
    ax1.legend(fontsize=7, loc="upper right")

    cons = _conservation_column(sub)
    if cons:
        ax2.plot(sub["ref_pos"], sub[cons], color="#27ae60", lw=1.4)
        ax2.set_ylabel("conservation")
    else:
        ax2.axhline(0, color="grey", lw=0.5)
        ax2.set_ylabel("(no conservation column)")
    ax2.axvspan(band[0] - 0.5, band[1] + 0.5, color="#d62728", alpha=0.08, lw=0)
    ax2.set_xlabel("7R1C reference position")

    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return path


def make_null_figure(summary_json: str, draws_npz: str, out_path: str) -> str:
    import json

    with open(summary_json, encoding="utf-8") as f:
        summary = json.load(f)
    with np.load(draws_npz, allow_pickle=False) as z:
        null = z["null_stat"]
    return plot_null(summary, null, out_path)


def make_evidence_figure(table_csv: str, cluster: int, band: tuple[int, int], out_path: str) -> str:
    table = pd.read_csv(table_csv, low_memory=False)
    return plot_evidence_track(table, cluster=cluster, band=band, path=out_path)
