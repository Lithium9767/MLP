"""Replay the E acceptance counterexamples through the production command."""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from export_revision import ROOT, read_table, row_key

sys.path.insert(0, str(ROOT / "src"))
from contracts import FORMAL_BANDS, SPLITS
from residue_null import _draw_control_sums, run_residue_matched_analysis
from mutate import coverage_extension


def check_sampling():
    draws = _draw_control_sums(np.array([0., 1., 2.]), 2, 2000, np.random.default_rng(42))
    assert set(draws) == {1., 2., 3.}
    sites = pd.DataFrame(
        [(seq, pos, float(pos)) for seq, positions in {"match": range(1, 8),
         "unmatched": [1, 2, 3]}.items() for pos in positions],
        columns=["sequence_id", "ref_pos", "dz"],
    )
    summary = run_residue_matched_analysis(
        sites, ref_start=1, ref_end=2, group_map={"match": "a", "unmatched": "b"}
    )
    assert summary["n_unmatched_residues"] == 2
    assert summary["match_fraction"] == 0.5
    assert coverage_extension([1], 22, set(range(1, 13))).tolist() == [6]
    return {"distinct_control_sums": sorted(set(draws)), "unmatched_residues": 2,
            "match_fraction_in_fixture": 0.5, "coverage_grid_check": True}


def cli_cases(inputs: Path, formal: Path, scratch: Path):
    c_table = inputs / "c_residue_evidence.csv"
    columns, c_rows = read_table(c_table)
    c_by_key = {row_key(row): row for row in c_rows}
    assert len(c_by_key) == len(c_rows) == 262
    keys = [(10, 0), (8, 0), (12, 0), (10, -1), (10, -2), (10, 1), (10, 2)]
    significant = [(width, shift, 0.06, 0.001) for width, shift in keys]
    nonsignificant = [(width, shift, 0.06, 0.9) for width, shift in keys]
    duplicates = [*nonsignificant[1:], (10, 0, 0.06, 0.9), (8, 0, 0.06, 0.001)]
    flipped = [(width, shift, -0.06, 0.001) for width, shift in keys]
    bad_p = [*significant[:-1], (*keys[-1], 0.06, 1.01)]
    cases = [
        ("complete_support_control", significant, "support"),
        ("one_formal_test", significant, "inconclusive"),
        ("missing_sensitivity", None, "inconclusive"),
        ("only_header", [], "inconclusive"),
        ("absent_variant", significant[:-1], "inconclusive"),
        ("all_p_equal_0_9", nonsignificant, "weak"),
        ("duplicate_variant", duplicates, "inconclusive"),
        ("opposite_baseline", flipped, "inconclusive"),
        ("p_outside_range", bad_p, "inconclusive"),
    ]
    fake_summaries = {}
    for split in SPLITS:
        for cluster in FORMAL_BANDS:
            summary = json.loads((formal / f"{split}_cluster{cluster}.json").read_text(encoding="utf-8"))
            summary.update(effect_dz=0.06, p_two_sided=0.001, match_fraction=1.0)
            path = scratch / f"{split}_{cluster}.json"
            path.write_text(json.dumps(summary), encoding="utf-8")
            fake_summaries[split, cluster] = path
    def run(case):
        name, rows, expected = case
        target = scratch / name
        target.mkdir()
        matrix = target / "variants.csv"
        group_keys = list(fake_summaries)
        if rows is not None:
            with matrix.open("w", encoding="utf-8", newline="") as fp:
                writer = csv.writer(fp)
                writer.writerow(["width", "shift", "effect_dz", "p_two"])
                writer.writerows(rows)
        if name == "one_formal_test":
            group_keys = [("validation", 3)]
        cmd = [
            sys.executable, str(ROOT / "run_e.py"), "merge-evidence",
            "--c-evidence", str(c_table), "--residue-scores", str(inputs / "validation_cluster3.csv"),
            "--null-summary", str(fake_summaries["validation", 3]), "--split", "validation",
            "--cluster", "3", "--ref-start", "12", "--ref-end", "20",
            "--control-start", "12", "--control-end", "27", "--out", str(target),
            "--formal", *[f"{s}:{c}={fake_summaries[s,c]}" for s, c in group_keys],
        ]
        if rows is not None:
            cmd += ["--sensitivity", *[f"{s}:{c}={matrix}" for s, c in fake_summaries]]
        replay = subprocess.run(cmd, check=True, capture_output=True, encoding="utf-8")
        path = target / "E_residue_evidence_cluster3.json"
        record = json.loads(path.read_text(encoding="utf-8"))
        assert record["band_status"] == expected, (name, record, replay.stdout)
        assert record["invariants"]["ok"]
        _, merged = read_table(path.with_suffix(".csv"))
        assert list(map(row_key, merged)) == list(c_by_key)
        for row in merged:
            key = row_key(row)
            if key[:2] != ("validation", "3"):
                assert all(c_by_key[key][col] == row[col] for col in columns), key
            elif not 12 <= int(key[2]) <= 20:
                assert row["e_result_status"] == "outside_candidate_band"
                assert row["e_p_adjusted"] == ""
        return {"case": name, "expected": expected, "actual": record["band_status"],
                "reason": record["status_reason"]}

    with ThreadPoolExecutor(max_workers=3) as executor:
        return list(executor.map(run, cases))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--formal", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="e_acceptance_") as folder:
        result = {
            "sampling": check_sampling(),
            "production_cli_cases": cli_cases(args.inputs.resolve(), args.formal.resolve(), Path(folder)),
        }
    args.output.write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(f"Passed {len(result['production_cli_cases'])} formal CLI cases and sampling checks.")


if __name__ == "__main__":
    main()
