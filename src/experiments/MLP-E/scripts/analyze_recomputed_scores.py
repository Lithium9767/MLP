"""Evaluate the recomputed site scores with the revised matched-control protocol."""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from contracts import CONTROL_BAND, FORMAL_BANDS, SPLITS
from residue_null import run_residue_matched_analysis
from sensitivity import run_sensitivity
from stats import bh_adjust
from status import resolve, sensitivity_check


def replay(scores_dir, inputs, formal, output, split, cluster):
    label = f"{split}_cluster{cluster}"
    start, end = FORMAL_BANDS[cluster]
    control_start, control_end = CONTROL_BAND
    params = {"ref_start": start, "ref_end": end, "control_start": control_start, "control_end": control_end,
              "n_draws": 2000, "seed": 42, "n_strata": 3}
    groups = pd.read_csv(inputs / f"{split}_groups.csv", dtype=str)
    group_map = dict(zip(groups["sequence_id"], groups["homolog_group"]))
    variants = pd.read_csv(scores_dir / split / f"{label}_variants.csv")
    coverage60 = pd.read_csv(scores_dir / split / f"{label}_coverage60.csv")
    if not (set(variants["sequence_id"]) | set(coverage60["sequence_id"])) <= set(group_map):
        raise ValueError(f"Score IDs outside the frozen cohort: {label}")
    matrix = run_sensitivity(variants, groups, **params)
    check = sensitivity_check(matrix)
    if check["state"] == "incomplete":
        raise ValueError(f"{label}: {check}")
    q = {(r["width"], r["shift"]): r["p_adjusted"] for r in check["variants"]}
    matrix["p_bh_six_variants"] = [q.get((w, s)) for w, s in zip(matrix["width"], matrix["shift"])]
    matrix.to_csv(output / "windows" / f"{label}.csv", index=False)

    base = json.loads((formal / f"{label}.json").read_text(encoding="utf-8"))
    matrix_base = matrix[(matrix["width"] == 10) & (matrix["shift"] == 0)].iloc[0]
    assert np.isclose(matrix_base["effect_dz"], base["effect_dz"], rtol=0, atol=1e-12)
    assert np.isclose(matrix_base["p_two"], base["p_two_sided"], rtol=0, atol=1e-12)

    original = pd.read_csv(inputs / f"{label}.csv")
    joined = coverage60.merge(original[["sequence_id", "ref_pos", "n_windows"]],
                             on=["sequence_id", "ref_pos"], how="outer",
                             suffixes=("", "_original"), indicator=True, validate="one_to_one")
    if (joined["_merge"] == "right_only").any() or (joined["n_windows"] < joined["n_windows_original"]).any():
        raise ValueError(f"Lower coverage threshold removed archived windows: {label}")
    changed = (joined["n_windows"] != joined["n_windows_original"]).sum()
    lower = run_residue_matched_analysis(coverage60, group_map=group_map, **params)
    (output / "coverage" / f"{label}_coverage60.json").write_text(
        json.dumps(lower, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    coverage_rows = [{
        "split": split, "cluster": cluster, "coverage_floor": floor,
        "n_sequences": result["n_sequences"], "n_candidate_residues": result["n_candidate_residues"],
        "n_unmatched_residues": result["n_unmatched_residues"],
        "n_homolog_groups": result["n_homolog_groups"], "ess": result["effective_sample_size_kish"],
        "effect_dz": result["effect_dz"], "ci_low": result["effect_ci95"][0],
        "ci_high": result["effect_ci95"][1], "p_two": result["p_two_sided"],
        "match_fraction": result["match_fraction"],
        "site_scores_with_added_windows": int(changed) if floor == 0.6 else 0,
        "site_scores_new": int((joined["_merge"] == "left_only").sum()) if floor == 0.6 else 0,
    } for floor, result in [(0.8, base), (0.6, lower)]]
    return (split, cluster), base, check, coverage_rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--scores", required=True, type=Path)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--formal", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    paths = [p.resolve() for p in (args.scores, args.inputs, args.formal, args.output)]
    output = paths[-1]
    (output / "windows").mkdir(parents=True, exist_ok=True)
    (output / "coverage").mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=4) as executor:
        jobs = [executor.submit(replay, *paths, split, cluster)
                for split in SPLITS for cluster in FORMAL_BANDS]
        results = [job.result() for job in jobs]
    summaries = {key: base for key, base, _, _ in results}
    sensitivity = {key: check for key, _, check, _ in results}
    coverage = pd.DataFrame([row for _, _, _, rows in results for row in rows])
    coverage["q_bh_four_tests"] = coverage.groupby("coverage_floor")["p_two"].transform(
        lambda p: bh_adjust(p.to_numpy())
    )
    coverage.to_csv(output / "coverage_sensitivity.csv", index=False)
    by_effect = {minimum: resolve(summaries, sensitivity=sensitivity, min_effect=minimum)
                 for minimum in (0.0, 0.01)}
    using_ess = resolve({
        key: {**value, "n_homolog_groups": int(value["effective_sample_size_kish"])}
        for key, value in summaries.items()
    }, sensitivity=sensitivity)
    decisions = []
    for split, cluster in summaries:
        key = (split, cluster)
        primary = by_effect[0.0][key]
        decisions.append({
            "split": split, "cluster": cluster, **primary,
            "window_variants_passed_of_6": sensitivity[key]["n_consistent"],
            "status_if_min_effect_0_01": by_effect[0.01][key]["status"],
            "status_if_kish_ess_gate_30": using_ess[key]["status"],
        })
    pd.DataFrame(decisions).to_csv(output / "sensitivity_and_rule_comparison.csv", index=False)
    print(pd.DataFrame(decisions)[[
        "split", "cluster", "status", "window_variants_passed_of_6",
        "status_if_min_effect_0_01", "status_if_kish_ess_gate_30"
    ]].to_string(index=False))


if __name__ == "__main__":
    main()
