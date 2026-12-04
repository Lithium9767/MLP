"""区域级证据：六个结构区 × 两个队列的位点级匹配检验与汇总图。

候选区（cluster 3 / 2）仍以冻结规格的判定为准（对照排除两区并集 12–27）；
其余四个区按探索性分析处理，对照只排除自身 band，并在表里显式标注。
"""
from __future__ import annotations

import json
import os

import numpy as np
import pandas as pd

from residue_null import run_residue_matched_analysis
from status import resolve as resolve_statuses

# C 的 c_region_coordinate_evidence.csv 里的六个区（7R1C band）
BANDS = {
    0: (53, 62, "α2 rear"),
    1: (48, 57, "α2 front"),
    2: (18, 27, "α1–β1 transition"),
    3: (12, 20, "α1 core"),
    4: (41, 50, "β2 exit"),
    5: (29, 38, "β1 to turn"),
}
CANDIDATES = {2, 3}


def _group_map(groups: pd.DataFrame) -> dict[str, str]:
    return dict(zip(groups["sequence_id"].astype(str), groups["homolog_group"].astype(str)))


def run_bands(
    residue_scores: str,
    groups: str,
    *,
    n_draws: int = 1000,
    n_strata: int = 3,
    seed: int = 42,
    bands: dict | None = None,
) -> dict[int, dict]:
    paths = [residue_scores] if isinstance(residue_scores, str) else list(residue_scores)
    frames = [pd.read_csv(p) for p in paths]
    scores = pd.concat(frames, ignore_index=True).drop_duplicates(["sequence_id", "ref_pos"])
    gm = _group_map(pd.read_csv(groups))
    out = {}
    for cluster, (lo, hi, name) in (bands or BANDS).items():
        res = run_residue_matched_analysis(
            scores, ref_start=lo, ref_end=hi, group_map=gm,
            n_draws=n_draws, seed=seed, n_strata=n_strata,
        )
        res["region"] = name
        res["band"] = [lo, hi]
        out[cluster] = res
    return out




def build_table(
    c_region_csv: str | pd.DataFrame,
    val_bands: dict[int, dict],
    disc_bands: dict[int, dict],
    decisions: dict,
    formal: dict,
) -> pd.DataFrame:
    """把 C 的区域表与本轮位点级结果合并，一区域一行。

    候选区使用正式口径（对照排除 12–27 并集）的数值与判定；
    其余区为探索性分析（对照只排除自身 band）。
    """
    c = pd.read_csv(c_region_csv) if isinstance(c_region_csv, str) else c_region_csv.copy()
    rows = []
    for _, r in c.iterrows():
        split = r["split"]
        cluster = int(r["archived_label"])
        band = val_bands if split == "validation" else disc_bands
        res = band.get(cluster)
        if res is None:
            continue
        key = (split, cluster)
        is_candidate = cluster in CANDIDATES
        decision = decisions.get(key, {})
        src = formal.get(key, res)
        rows.append({
            "split": split,
            "cluster": cluster,
            "region": r["region"],
            "ref_band": r["7r1c_author_span"],
            "n_windows_c": int(r["n_audited_windows"]),
            "e_n_positions": int(src["n_candidate_residues"]),
            "e_n_sequences": int(src["n_sequences"]),
            "e_observed_dz": float(src["observed_mean_dz"]),
            "e_control_dz": float(src["null_mean_dz"]),
            "e_effect_dz": float(src["effect_dz"]),
            "e_p_two": float(src["p_two_sided"]),
            "e_p_adjusted": float(decision.get("p_adjusted", np.nan)),
            "e_match_fraction": float(src["match_fraction"]),
            "e_n_homolog_groups": src.get("n_homolog_groups"),
            "e_effective_sample_size_kish": src.get("effective_sample_size_kish"),
            "e_effect_ci95_low": src.get("effect_ci95", [None, None])[0],
            "e_effect_ci95_high": src.get("effect_ci95", [None, None])[1],
            "e_status": decision.get("status", "inconclusive") if is_candidate else "exploratory",
            "e_status_reason": decision.get("reason", "missing_formal_summary") if is_candidate
            else "outside_formal_candidate_set",
        })
    return pd.DataFrame(rows).sort_values(["split", "cluster"]).reset_index(drop=True)


def plot_regions(table: pd.DataFrame, path: str, *, split: str = "validation") -> str:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    sub = table[table["split"] == split].sort_values("cluster", ascending=False)
    colors = ["#1E5C90" if c in CANDIDATES else "#90989F" for c in sub["cluster"]]
    fig, ax = plt.subplots(figsize=(8.2, 3.6), dpi=170)
    y = np.arange(len(sub))
    ax.barh(y, sub["e_effect_dz"], color=colors, height=0.6)
    ax.hlines(y, sub["e_effect_ci95_low"], sub["e_effect_ci95_high"], color="#202020", lw=0.9)
    ax.scatter(sub["e_effect_dz"], y, s=10, c=colors, edgecolors="#202020", linewidths=0.4, zorder=3)
    ax.axvline(0, color="black", lw=0.8)
    ax.set_yticks(y)
    ax.set_yticklabels([f"{r.region} ({int(r.cluster)})" for r in sub.itertuples()], fontsize=8)
    ax.set_xlabel("band mean Δz − matched control")
    ax.set_title(
        f"Regional perturbation contrast ({split})\n"
        "Blue: formal candidate    Grey: exploratory    Lines: 95% intervals",
        fontsize=9,
    )
    for yi, row in zip(y, sub.itertuples()):
        right_edge = row.e_effect_ci95_high if np.isfinite(row.e_effect_ci95_high) else row.e_effect_dz
        x = max(0.0, row.e_effect_dz, right_edge) + 0.003
        p_label = f"q={row.e_p_adjusted:.3g}" if row.cluster in CANDIDATES else f"p={row.e_p_two:.3g}"
        ax.text(
            x, yi,
            f"{row.e_effect_dz:+.4f}  {p_label}  n={row.e_n_positions}",
            va="center", ha="left", fontsize=7,
        )
    ax.margins(x=0.35)
    x_left, x_right = ax.get_xlim()
    ax.set_xlim(x_left, x_right + 0.17 * (x_right - x_left))
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return path


def run_region_report(
    *,
    val_scores: str,
    val_groups: str,
    disc_scores: str,
    disc_groups: str,
    c_region_csv: str,
    formal_jsons: dict[tuple[str, int], str],
    out_dir: str,
    n_draws: int = 1000,
    sensitivity: dict | None = None,
    min_effect: float = 0.0,
) -> dict:
    os.makedirs(out_dir, exist_ok=True)
    coordinates = pd.read_csv(c_region_csv)
    bands_by_split = {}
    for split, rows in coordinates.groupby("split"):
        bands_by_split[split] = {}
        for row in rows.to_dict(orient="records"):
            lo, hi = map(int, str(row["7r1c_author_span"]).replace("–", "-").split("-"))
            cluster = int(row["archived_label"])
            if cluster in bands_by_split[split]:
                raise ValueError("C 区域表有重复的 split / cluster")
            bands_by_split[split][cluster] = (lo, hi, str(row["region"]))
    val_bands = run_bands(val_scores, val_groups, n_draws=n_draws, bands=bands_by_split["validation"])
    disc_bands = run_bands(disc_scores, disc_groups, n_draws=n_draws, bands=bands_by_split["discovery"])

    formal: dict[tuple[str, int], dict] = {}
    for (split, cluster), path in formal_jsons.items():
        with open(path, encoding="utf-8") as f:
            formal[(split, cluster)] = json.load(f)
        if formal[(split, cluster)]["ref_window"] != list(bands_by_split[split][cluster][:2]):
            raise ValueError(f"{split}:{cluster} 正式检验区间和 C 区域表不一致")

    decisions = resolve_statuses(formal, sensitivity=sensitivity, min_effect=min_effect)
    table = build_table(coordinates, val_bands, disc_bands, decisions, formal)
    csv_path = os.path.join(out_dir, "E_region_evidence.csv")
    table.to_csv(csv_path, index=False)

    fig_path = os.path.join(out_dir, "E_region_effects.png")
    plot_regions(table, fig_path)
    fig_disc = os.path.join(out_dir, "E_region_effects_discovery.png")
    plot_regions(table, fig_disc, split="discovery")

    count_checks = []
    for key in sorted(formal):
        row = table[(table["split"] == key[0]) & (table["cluster"] == key[1])]
        if row.empty:
            continue
        f = formal[key]
        ok = (int(row["e_n_sequences"].iloc[0]) == int(f["n_sequences"])
              and int(row["e_n_positions"].iloc[0]) == int(f["n_candidate_residues"]))
        count_checks.append({
            "key": f"{key[0]}:{key[1]}",
            "table_sequences": int(row["e_n_sequences"].iloc[0]),
            "formal_sequences": int(f["n_sequences"]),
            "table_positions": int(row["e_n_positions"].iloc[0]),
            "formal_positions": int(f["n_candidate_residues"]),
            "ok": ok,
        })

    summary = {
        "n_rows": int(len(table)),
        "count_checks": count_checks,
        "counts_ok": all(c["ok"] for c in count_checks),
        "n_candidates": int((table["cluster"].isin(CANDIDATES)).sum()),
        "formal_status": {f"{k[0]}:{k[1]}": v["status"] for k, v in sorted(decisions.items())},
        "formal_p_adjusted": {f"{k[0]}:{k[1]}": v["p_adjusted"] for k, v in sorted(decisions.items())},
        "paths": {"table": csv_path, "figure_validation": fig_path,
                  "figure_discovery": fig_disc},
    }
    with open(os.path.join(out_dir, "E_region_evidence.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    return summary
