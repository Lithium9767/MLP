"""Replay the four RQ3 tests and the sensitivity checks available from score tables."""
from __future__ import annotations

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from contracts import CONTROL_BAND, FORMAL_BANDS, SPLITS
from residue_null import run_residue_matched_analysis
from stats import bh_adjust


SETTINGS = [(3, 42), (5, 42), (10, 42), (3, 7), (3, 13), (3, 2026)]


def replay(inputs: Path, output: Path, split: str, cluster: int) -> list[dict]:
    scores = pd.read_csv(inputs / f"{split}_cluster{cluster}.csv")
    groups = pd.read_csv(inputs / f"{split}_groups.csv", dtype=str)
    if groups["sequence_id"].duplicated().any() or groups["homolog_group"].isna().any():
        raise ValueError(f"Invalid frozen group map for {split}")
    group_map = dict(zip(groups["sequence_id"], groups["homolog_group"]))
    if not set(scores["sequence_id"]) <= set(group_map):
        raise ValueError(f"Score IDs outside frozen {split} group map")
    start, end = FORMAL_BANDS[cluster]
    control_start, control_end = CONTROL_BAND
    rows = []
    for strata, seed in SETTINGS:
        baseline = (strata, seed) == SETTINGS[0]
        summary = run_residue_matched_analysis(
            scores, ref_start=start, ref_end=end, group_map=group_map,
            control_start=control_start, control_end=control_end, n_draws=2000, seed=seed,
            n_strata=strata, min_pool=3, return_null=baseline,
        )
        if baseline:
            name = f"{split}_cluster{cluster}"
            np.savez_compressed(output / f"{name}_null.npz", null_stat=summary.pop("null_stat"))
            (output / f"{name}.json").write_text(
                json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8"
            )
        rows.append({
            "split": split, "cluster": cluster, "n_strata": strata, "seed": seed,
            "n_sequences": summary["n_sequences"], "n_groups": summary["n_homolog_groups"],
            "effective_n_kish": summary["effective_sample_size_kish"],
            "n_candidate_residues": summary["n_candidate_residues"],
            "n_unmatched_residues": summary["n_unmatched_residues"],
            "match_fraction": summary["match_fraction"], "effect_dz": summary["effect_dz"],
            "effect_ci_low": summary["effect_ci95"][0], "effect_ci_high": summary["effect_ci95"][1],
            "p_two": summary["p_two_sided"],
        })
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(max_workers=4) as executor:
        jobs = [
            executor.submit(replay, args.inputs.resolve(), output, split, cluster)
            for split in SPLITS for cluster in FORMAL_BANDS
        ]
        rows = [row for job in jobs for row in job.result()]
    table = pd.DataFrame(rows)
    table["q_bh_four_tests"] = table.groupby(["n_strata", "seed"], sort=False)["p_two"].transform(
        lambda p: bh_adjust(p.to_numpy())
    )
    table.to_csv(output / "strata_and_seed_sensitivity.csv", index=False)
    table[(table["n_strata"] == 3) & (table["seed"] == 42)].to_csv(
        output / "formal_baseline.csv", index=False
    )
    print(f"Replayed {len(table)} comparisons including 4 formal baseline tests.")


if __name__ == "__main__":
    main()
