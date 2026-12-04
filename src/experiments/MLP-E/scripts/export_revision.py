"""Build the regional and combined C/E evidence tables from the replay."""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
import subprocess
import sys


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from contracts import CONTROL_BAND, FORMAL_BANDS, SPLITS

KEY = ("split", "archived_label", "7r1c_author_residue_number")
E_FIELDS = {"e_perturbation_score", "e_matched_control_score", "e_p_adjusted",
            "e_match_fraction", "e_result_status", "n_sequences"}


def read_table(path: Path) -> tuple[list[str], list[dict]]:
    with path.open(encoding="utf-8-sig", newline="") as fp:
        reader = csv.DictReader(fp)
        return reader.fieldnames, list(reader)


def call(*args) -> None:
    subprocess.run([sys.executable, str(ROOT / "run_e.py"), *map(str, args)], check=True)


def row_key(row: dict) -> tuple:
    return tuple(row[col] for col in KEY)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", required=True, type=Path)
    parser.add_argument("--formal", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--window-sensitivity", type=Path,
                        help="Directory of the four matrices recomputed from site-level variant scores")
    args = parser.parse_args()
    inputs, formal, output = args.inputs.resolve(), args.formal.resolve(), args.output.resolve()
    pairs = [(split, cluster) for split in SPLITS for cluster in FORMAL_BANDS]
    scores = {(s, c): inputs / f"{s}_cluster{c}.csv" for s, c in pairs}
    summaries = {(s, c): formal / f"{s}_cluster{c}.json" for s, c in pairs}
    formal_flags = ["--formal", *[f"{s}:{c}={path}" for (s, c), path in summaries.items()]]
    sensitivity_flags = []
    if args.window_sensitivity:
        matrix_dir = args.window_sensitivity.resolve()
        sensitivity_flags = ["--sensitivity", *[
            f"{s}:{c}={matrix_dir / f'{s}_cluster{c}.csv'}" for s, c in pairs
        ]]
    call(
        "region-report", "--val-scores", scores["validation", 2], scores["validation", 3],
        "--val-groups", inputs / "validation_groups.csv",
        "--disc-scores", scores["discovery", 2], scores["discovery", 3],
        "--disc-groups", inputs / "discovery_groups.csv",
        "--c-region", inputs / "c_region_coordinate_evidence.csv",
        *formal_flags, *sensitivity_flags, "--out", output / "regions",
    )
    regions = json.loads((output / "regions/E_region_evidence.json").read_text(encoding="utf-8"))
    assert regions["counts_ok"] and len(regions["count_checks"]) == len(pairs)
    c_evidence = inputs / "c_residue_evidence.csv"
    fields, original = read_table(c_evidence)
    original_by_key = {row_key(row): row for row in original}
    assert len(original_by_key) == len(original) == 262
    combined = {key: before.copy() for key, before in original_by_key.items()}
    checks = {}
    for split, cluster in pairs:
        target = output / "individual_merges" / f"{split}_cluster{cluster}"
        start, end = FORMAL_BANDS[cluster]
        call(
            "merge-evidence", "--c-evidence", c_evidence, "--residue-scores", scores[split, cluster],
            "--null-summary", summaries[split, cluster], "--cluster", cluster, "--split", split,
            "--ref-start", start, "--ref-end", end,
            "--control-start", CONTROL_BAND[0], "--control-end", CONTROL_BAND[1],
            *formal_flags, *sensitivity_flags, "--out", target,
        )
        file = target / f"E_residue_evidence_cluster{cluster}.csv"
        columns, merged = read_table(file)
        assert list(map(row_key, merged)) == list(original_by_key)
        other_rows = 0
        for row in merged:
            key = row_key(row)
            before = original_by_key[key]
            is_target = key[:2] == (split, str(cluster))
            allowed = E_FIELDS if is_target else set()
            assert all(before[col] == row[col] for col in fields if col not in allowed), key
            if is_target:
                combined[key].update({col: row[col] for col in E_FIELDS})
                if not start <= int(key[2]) <= end:
                    assert row["e_result_status"] == "outside_candidate_band", key
            else:
                other_rows += 1
        for col in columns:
            if col not in fields and col not in E_FIELDS:
                raise ValueError(f"Unexpected extra column: {col}")
        tag = f"{split}:{cluster}"
        record = json.loads(file.with_suffix(".json").read_text(encoding="utf-8"))
        assert record["band_status"] == regions["formal_status"][tag]
        checks[tag] = {"non_target_rows_exact": other_rows, **record["invariants"]}
    all_fields = fields + sorted(E_FIELDS - set(fields))
    dest = output / "E_residue_evidence.csv"
    with dest.open("w", encoding="utf-8", newline="") as fp:
        writer = csv.DictWriter(fp, fieldnames=all_fields)
        writer.writeheader()
        writer.writerows(combined.values())
    _, final = read_table(dest)
    targets = {(s, str(c)) for s, c in pairs}
    assert list(map(row_key, final)) == list(original_by_key)
    untouched = 0
    for row in final:
        key = row_key(row)
        before = original_by_key[key]
        is_target = key[:2] in targets
        allowed = E_FIELDS if is_target else set()
        assert all(row[col] == before[col] for col in fields if col not in allowed), key
        untouched += not is_target
    validation = {
        "rows": len(final), "unique_keys": len(set(map(row_key, final))),
        "non_target_rows_exact": untouched, "lost": 0, "added": 0, "duplicate": 0,
        "per_merge": checks, "regional_counts": regions["count_checks"],
        "formal_status": regions["formal_status"],
    }
    (output / "export_validation.json").write_text(
        json.dumps(validation, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(validation, ensure_ascii=False))


if __name__ == "__main__":
    main()
