"""逐位点敏感性曲线与作图（描述性，不做统计检验）。"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd


def position_profile(scores: pd.DataFrame) -> pd.DataFrame:
    prof = (
        scores.groupby("ref_pos")["dz"]
        .agg(n="size", mean="mean", sd="std", median="median")
        .reset_index()
        .sort_values("ref_pos")
    )
    prof["sem"] = prof["sd"] / np.sqrt(prof["n"])
    return prof


def band_summary(prof: pd.DataFrame, bands: list[tuple[int, int, str]]) -> list[dict]:
    return [
        {"band": name, "n_positions": int(((prof.ref_pos >= lo) & (prof.ref_pos <= hi)).sum()),
         "mean_dz": float(prof.loc[(prof.ref_pos >= lo) & (prof.ref_pos <= hi), "mean"].mean())}
        for lo, hi, name in bands
    ]


def plot_profile(prof: pd.DataFrame, bands: list[tuple[int, int, str]], path: str) -> str:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    overall = float(np.average(prof["mean"], weights=prof["n"]))
    fig, ax = plt.subplots(figsize=(9, 3.6), dpi=160)
    ax.plot(prof["ref_pos"], prof["mean"], color="#1f4e79", lw=1.4, label="mean Δz")
    ax.fill_between(prof["ref_pos"], prof["mean"] - prof["sem"], prof["mean"] + prof["sem"],
                    color="#1f4e79", alpha=0.18, lw=0)
    ax.axhline(overall, color="grey", ls="--", lw=0.9, label="global mean")
    for (lo, hi, name), color in zip(bands, ["#d62728", "#2ca02c", "#9467bd"]):
        ax.axvspan(lo - 0.5, hi + 0.5, color=color, alpha=0.10)
        ax.text((lo + hi) / 2, ax.get_ylim()[1], name, ha="center", va="top", fontsize=7, color=color)
    ax.set_xlabel("7R1C reference position")
    ax.set_ylabel("mean Δz (alanine scan)")
    ax.legend(fontsize=7, loc="lower right")
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return path


def run_profile(residue_scores: str, out_dir: str, bands_spec: str = "12-20,18-27") -> dict:
    os.makedirs(out_dir, exist_ok=True)
    scores = pd.read_csv(residue_scores)
    prof = position_profile(scores)
    csv_path = os.path.join(out_dir, "E_position_profile.csv")
    prof.to_csv(csv_path, index=False)

    bands = []
    for item in bands_spec.split(","):
        lo, hi = item.split("-")
        bands.append((int(lo), int(hi), item))

    fig_path = os.path.join(out_dir, "E_position_profile.png")
    try:
        plot_profile(prof, bands, fig_path)
        plotted = True
    except Exception:  # noqa: BLE001  图形可选，缺 matplotlib 不阻断
        plotted = False

    return {
        "n_positions": int(len(prof)),
        "global_mean_dz": float(np.average(prof["mean"], weights=prof["n"])),
        "bands": band_summary(prof, bands),
        "top_positions": prof.nlargest(10, "mean")[["ref_pos", "n", "mean"]].to_dict("records"),
        "low_positions": prof.nsmallest(10, "mean")[["ref_pos", "n", "mean"]].to_dict("records"),
        "paths": {"profile_csv": csv_path, "profile_png": fig_path if plotted else None},
    }
