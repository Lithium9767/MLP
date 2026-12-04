"""生成一套与真实表同构的演示输入，用于冒烟测试和答辩预演。

数据是合成的，只用来证明流程能跑通；**不能**用作任何结论。
真实运行时，五张表由 C/D 按 12 月 1 日冻结版本提供。

    python tests/make_demo.py .tmp/demo
"""
from __future__ import annotations

import os
import sys

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "src")))

import numpy as np
import pandas as pd

from contracts import DEFAULT_CANDIDATES


def build(outdir: str) -> dict[str, str]:
    os.makedirs(outdir, exist_ok=True)
    seqs = [("GVP_A", "hg1", "discovery"), ("GVP_B", "hg1", "discovery"),
            ("GVP_C", "hg2", "validation"), ("GVP_D", "hg2", "validation")]

    residues = []
    for s, g, sp in seqs:
        for i in range(1, 61):
            residues.append(
                {"sequence_id": s, "res_index": i, "aa": "A",
                 "hmm_pos": i if i <= 39 else None,
                 "ref_pos": i if i <= 39 else None,
                 "mapped": i <= 39}
            )
    residues = pd.DataFrame(residues)

    windows, scores = [], []
    grid = list(range(1, 61 - 10 + 2, 5))
    for s, g, sp in seqs:
        # 打分表覆盖全部起点：位置敏感性（±1/±2）要求 D 交付平移后的打分
        for st in range(1, 61 - 10 + 2):
            dz = 0.20 + 0.01 * st + (0.05 if s in {"GVP_A", "GVP_C"} else 0.0)
            scores.append({"sequence_id": s, "start": st, "window_len": 10, "dz": dz})
        for st in grid:
            coverage = sum(1 for i in range(st, st + 10) if i <= 39) / 10.0
            windows.append(
                {"sequence_id": s, "homolog_group": g, "split": sp,
                 "start": st, "end": st + 9, "window_len": 10,
                 "window_id": f"{s}_{st}", "cluster": 3 if st < 20 else 2,
                 "mapping_coverage": coverage, "accepted": True}
            )
    windows = pd.DataFrame(windows)
    scores = pd.DataFrame(scores)

    cand = pd.DataFrame(
        [{"cluster": k, "definition_sha": "demo", **v} for k, v in DEFAULT_CANDIDATES.items()]
    )

    paths = {
        "windows": os.path.join(outdir, "windows.csv"),
        "residues": os.path.join(outdir, "residues.csv"),
        "scores": os.path.join(outdir, "scores.csv"),
        "candidates": os.path.join(outdir, "candidates.csv"),
        "conservation": os.path.join(outdir, "conservation.csv"),
        "perturbation": os.path.join(outdir, "perturbation.csv"),
        "structure": os.path.join(outdir, "structure.csv"),
        "mutations": os.path.join(outdir, "mutations.csv"),
        "residue_scores": os.path.join(outdir, "residue_scores.csv"),
        "groups": os.path.join(outdir, "groups.csv"),
    }
    windows.to_csv(paths["windows"], index=False)
    residues.to_csv(paths["residues"], index=False)
    scores.to_csv(paths["scores"], index=False)
    cand.to_csv(paths["candidates"], index=False)

    # 残基级位移（演示：候选区 12–20 略高，其余为背景）
    residue_scores = residues[residues["mapped"]].copy()
    residue_scores["dz"] = np.where(
        residue_scores["ref_pos"].between(12, 20),
        0.02 + 0.01 * (residue_scores["ref_pos"] - 12),
        0.02,
    )
    residue_scores[["sequence_id", "ref_pos", "dz"]].to_csv(paths["residue_scores"], index=False)
    pd.DataFrame([{"sequence_id": s, "homolog_group": g} for s, g, _ in seqs]).to_csv(
        paths["groups"], index=False
    )

    pd.DataFrame(
        [{"cluster": 1, "ref_pos": 16, "conservation_score": 0.82, "coverage": 0.95},
         {"cluster": 1, "ref_pos": 18, "conservation_score": 0.44, "coverage": 0.95},
         {"cluster": 1, "ref_pos": 20, "conservation_score": 0.71, "coverage": 0.95},
         {"cluster": 3, "ref_pos": 22, "conservation_score": 0.67, "coverage": 0.9}]
    ).to_csv(paths["conservation"], index=False)

    pd.DataFrame(
        [{"cluster": 1, "ref_pos": 16, "effect_dz": 0.031, "p_value": 0.008, "n_windows": 12},
         {"cluster": 1, "ref_pos": 18, "effect_dz": 0.022, "p_value": 0.03, "n_windows": 12},
         {"cluster": 1, "ref_pos": 20, "effect_dz": -0.004, "p_value": 0.61, "n_windows": 12},
         {"cluster": 3, "ref_pos": 22, "effect_dz": 0.018, "p_value": 0.04, "n_windows": 9}]
    ).to_csv(paths["perturbation"], index=False)

    pd.DataFrame(
        [{"cluster": 1, "ref_pos": 16, "contact_partner": "GvpF", "min_distance": 3.8},
         {"cluster": 3, "ref_pos": 22, "contact_partner": "GvpA", "min_distance": 4.2}]
    ).to_csv(paths["structure"], index=False)

    pd.DataFrame(
        [{"cluster": 1, "ref_pos": 18, "aa_from": "S", "aa_to": "A",
          "phenotype": "loss", "source": "PMID:demo"}]
    ).to_csv(paths["mutations"], index=False)

    return paths


if __name__ == "__main__":
    target = sys.argv[1] if len(sys.argv) > 1 else ".tmp/demo"
    for k, v in build(target).items():
        print(f"{k}: {v}")
