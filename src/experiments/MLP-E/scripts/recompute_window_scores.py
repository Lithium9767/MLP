"""Recompute the window-variant and coverage score inputs on the frozen cohorts."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
from time import perf_counter

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from adapters import load_c_windows
from mutate import run_scan


def openvino_forward(model_dir: str):
    import openvino as ov
    import torch
    from transformers import AutoModel, AutoTokenizer

    class ExportEmbedding(torch.nn.Module):
        def __init__(self, model):
            super().__init__()
            self.model = model

        def forward(self, input_ids, attention_mask):
            return self.model(input_ids=input_ids, attention_mask=attention_mask).last_hidden_state

    model = AutoModel.from_pretrained(model_dir, local_files_only=True, use_safetensors=True).eval()
    tokenizer = AutoTokenizer.from_pretrained(model_dir, local_files_only=True)
    sample = tokenizer(["MALVKSTKQQV" * 15] * 12, return_tensors="pt")
    with torch.inference_mode():
        ir = ov.convert_model(
            ExportEmbedding(model).eval(), example_input=(sample["input_ids"], sample["attention_mask"]),
            input=[[-1, -1], [-1, -1]],
        )
    core = ov.Core()
    graph = core.compile_model(ir, "GPU", {"INFERENCE_PRECISION_HINT": "f32"})
    backend = core.get_property("GPU", "FULL_DEVICE_NAME")

    def forward(encoding):
        tokens = encoding["input_ids"].cpu().numpy()
        mask = encoding["attention_mask"].cpu().numpy()
        hidden = graph([tokens, mask])[0]
        return torch.from_numpy(hidden)

    return forward, {"backend": backend, "runtime": ov.__version__, "precision": "f32"}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--d-package", required=True)
    parser.add_argument("--c-package", required=True)
    parser.add_argument("--model-dir", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--split", choices=["validation", "discovery"], nargs="+", required=True)
    parser.add_argument("--accelerator", choices=["cpu", "cuda", "openvino"], default="cpu")
    parser.add_argument("--compare-inputs", required=True, type=Path)
    parser.add_argument("--limit", type=int, help="Smoke test only")
    parser.add_argument("--openvino-path", type=Path)
    args = parser.parse_args()
    if args.openvino_path:
        sys.path.append(str(args.openvino_path.resolve()))
    import torch
    torch.set_num_threads(4)
    torch.set_num_interop_threads(1)
    forward, runtime = None, {"backend": args.accelerator, "runtime": torch.__version__}
    device = args.accelerator
    if args.accelerator == "openvino":
        forward, runtime = openvino_forward(args.model_dir)
        device = "cpu"
    audited = load_c_windows(args.c_package)
    for split in args.split:
        subset = audited[audited["split"] == split]
        folder = args.output / split
        started = perf_counter()
        def progress(number):
            if number % 25 == 0:
                print(f"{split}: {number} sequences, {perf_counter() - started:.1f} s", flush=True)
        report = run_scan(
            package=args.d_package, c_package=args.c_package, model_dir=args.model_dir,
            split=split, cluster=(2, 3), out_dir=str(folder), device=device,
            limit=args.limit, forward=forward, coverage60=True, progress=progress,
        )
        report["runtime"] = runtime
        report["elapsed_seconds"] = perf_counter() - started
        report["baseline_checks"] = {}
        paths = report["paths"]
        baseline, variants, coverage = [
            pd.read_csv(paths[key]) for key in (
                "residue_scores", "residue_scores_variants", "residue_scores_coverage60"
            )
        ]
        keys = ["sequence_id", "ref_pos"]
        for cluster in (2, 3):
            label = f"{split}_cluster{cluster}"
            cohort = subset.loc[subset["archived_label"] == cluster, "internal_id"].unique()
            original = pd.read_csv(args.compare_inputs / f"{label}.csv")
            fresh = baseline[baseline["sequence_id"].isin(cohort)]
            if args.limit:
                original = original[original["sequence_id"].isin(fresh["sequence_id"])]
            check = original.merge(fresh, on=keys, how="outer", indicator=True, validate="one_to_one")
            assert (check["_merge"] == "both").all(), check["_merge"].value_counts()
            assert (check["n_windows_x"] == check["n_windows_y"]).all()
            difference = (check["dz_x"] - check["dz_y"]).abs()
            assert difference.max() <= 1e-4, difference.describe()
            report["baseline_checks"][label] = {
                "rows": len(check), "sequences": fresh["sequence_id"].nunique(),
                "max_abs_score_difference": difference.max(),
                "mean_abs_score_difference": difference.mean(),
            }
            subset_variants = variants[variants["sequence_id"].isin(cohort)].copy()
            # Preserve the delivered FP32 baseline exactly after verifying against it.
            subset_variants = subset_variants.merge(original[keys + ["dz"]], how="left", on=keys,
                                                    suffixes=("", "_original"))
            baseline_rows = (subset_variants["width"] == 10) & (subset_variants["shift"] == 0)
            subset_variants.loc[baseline_rows, "dz"] = subset_variants.loc[baseline_rows, "dz_original"]
            subset_variants.drop(columns="dz_original").to_csv(folder / f"{label}_variants.csv", index=False)
            coverage[coverage["sequence_id"].isin(cohort)].to_csv(
                folder / f"{label}_coverage60.csv", index=False
            )
        (folder / "scan_report.json").write_text(
            json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
        )
        print(json.dumps(report["baseline_checks"]), flush=True)


if __name__ == "__main__":
    main()
