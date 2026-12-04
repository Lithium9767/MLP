"""区域级 / 残基级证据表的装配。

M4 要求 C/E 交付“区域级和残基级证据表，逐条关联保守性、可映射实验、结构和扰动，
注明支持、冲突和缺失”。本模块把这条要求固化成可复算的表：

- 每一行 = 一个 (cluster, ref_pos) 残基位点；
- 每一类证据单独成列，缺失就留空，**不用默认值填充**；
- `evidence_status` 由冻结规格里预先写死的规则判定，规则本身写进输出，便于复核。
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

STATUSES = ("support", "conflict", "weak", "missing")

# 结构接触的默认距离阈值（Å）；冻结前需与 C 确认
DEFAULT_CONTACT_CUTOFF = 4.5


def _ensure(df: pd.DataFrame | None, cols: list[str], name: str) -> pd.DataFrame:
    if df is None or len(df) == 0:
        return pd.DataFrame({c: pd.Series(dtype="float64" if c not in {"source", "pmid", "condition",
                                                                    "phenotype", "contact_partner",
                                                                    "method", "aa_from", "aa_to"} else "object")
                             for c in cols})
    missing = [c for c in cols if c not in df.columns]
    if missing:
        raise ValueError(f"{name} 缺少列: {missing}")
    return df[cols].copy()


def build_residue_evidence(
    *,
    conservation: pd.DataFrame | None = None,
    mutations: pd.DataFrame | None = None,
    structure: pd.DataFrame | None = None,
    perturbation: pd.DataFrame | None = None,
    contact_cutoff: float = DEFAULT_CONTACT_CUTOFF,
) -> pd.DataFrame:
    """合并四类证据，逐位点给出状态与理由。

    列约定（全部以 cluster + ref_pos 为键，ref_pos 为 7R1C 编号）：
      conservation: cluster, ref_pos, conservation_score, coverage, entropy
      mutations:    cluster, ref_pos, aa_from, aa_to, phenotype, source, pmid, condition
      structure:    cluster, ref_pos, contact_partner, min_distance
      perturbation: cluster, ref_pos, effect_dz, p_value, n_windows, direction
    """
    cons = _ensure(conservation, ["cluster", "ref_pos", "conservation_score", "coverage"], "conservation")
    muts = _ensure(mutations, ["cluster", "ref_pos", "aa_from", "aa_to", "phenotype", "source"], "mutations")
    stru = _ensure(structure, ["cluster", "ref_pos", "contact_partner", "min_distance"], "structure")
    pert = _ensure(perturbation, ["cluster", "ref_pos", "effect_dz", "p_value", "n_windows"], "perturbation")

    keys = pd.concat([d[["cluster", "ref_pos"]] for d in (cons, muts, stru, pert) if len(d)])
    if keys.empty:
        return pd.DataFrame(columns=["cluster", "ref_pos", "evidence_status", "rule"])
    keys = keys.drop_duplicates().sort_values(["cluster", "ref_pos"]).reset_index(drop=True)

    cons_g = cons.groupby(["cluster", "ref_pos"]).agg(
        conservation_score=("conservation_score", "max"),
        coverage=("coverage", "max"),
    ).reset_index() if len(cons) else keys.assign(conservation_score=np.nan, coverage=np.nan)

    if len(muts):
        mut_g = (
            muts.groupby(["cluster", "ref_pos"])
            .agg(
                n_mutations=("phenotype", "size"),
                n_loss=("phenotype", lambda s: int(np.sum(np.asarray(s) == "loss"))),
                n_neutral=("phenotype", lambda s: int(np.sum(np.asarray(s) == "neutral"))),
                mutation_sources=("source", lambda s: "; ".join(sorted({str(x) for x in s}))),
            )
            .reset_index()
        )
    else:
        mut_g = keys.assign(n_mutations=0, n_loss=0, n_neutral=0, mutation_sources="")

    if len(stru):
        stru_g = (
            stru.groupby(["cluster", "ref_pos"])
            .agg(
                min_distance=("min_distance", "min"),
                contact_partners=("contact_partner", lambda s: "; ".join(sorted({str(x) for x in s}))),
            )
            .reset_index()
        )
    else:
        stru_g = keys.assign(min_distance=np.nan, contact_partners="")

    pert_g = (
        pert.groupby(["cluster", "ref_pos"])
        .agg(effect_dz=("effect_dz", "mean"), min_p=("p_value", "min"), n_windows=("n_windows", "sum"))
        .reset_index()
        if len(pert)
        else keys.assign(effect_dz=np.nan, min_p=np.nan, n_windows=0)
    )

    tab = (
        keys.merge(cons_g, on=["cluster", "ref_pos"], how="left")
        .merge(mut_g, on=["cluster", "ref_pos"], how="left")
        .merge(stru_g, on=["cluster", "ref_pos"], how="left")
        .merge(pert_g, on=["cluster", "ref_pos"], how="left")
    )
    for c in ("n_mutations", "n_loss", "n_neutral", "n_windows"):
        tab[c] = tab[c].fillna(0).astype(int)
    tab["mutation_sources"] = tab["mutation_sources"].fillna("")
    tab["contact_partners"] = tab["contact_partners"].fillna("")

    med = tab["conservation_score"].median(skipna=True)
    tab["conservation_high"] = tab["conservation_score"] >= med if pd.notna(med) else False
    tab["has_contact"] = tab["min_distance"] <= contact_cutoff
    tab["perturbed_up"] = tab["effect_dz"].notna() & (tab["effect_dz"] > 0)
    tab["perturbed_sig"] = tab["min_p"].notna() & (tab["min_p"] <= 0.05)

    def classify(row) -> tuple[str, str]:
        have_pert = pd.notna(row["effect_dz"])
        have_cons = pd.notna(row["conservation_score"])
        have_mut = row["n_mutations"] > 0
        have_stru = bool(row["has_contact"])

        if not have_pert:
            return "missing", "无扰动结果"
        if not have_cons:
            return "missing", "无保守性结果"
        if not (row["perturbed_sig"] and row["perturbed_up"]):
            return "weak", "扰动不显著或方向不符"
        if row["conservation_high"] and (row["n_loss"] > 0 or have_stru):
            return "support", "显著扰动 + 高保守 + 失活突变/结构接触"
        if (not row["conservation_high"]) or row["n_neutral"] > 0 and row["n_loss"] == 0:
            return "conflict", "显著扰动但保守性低或无失活证据"
        return "weak", "显著扰动但辅助证据不足"

    classified = tab.apply(classify, axis=1, result_type="expand")
    tab["evidence_status"] = classified[0]
    tab["rule"] = classified[1]
    tab["n_evidence_types"] = (
        tab["conservation_score"].notna().astype(int)
        + (tab["n_mutations"] > 0).astype(int)
        + tab["has_contact"].astype(int)
        + tab["effect_dz"].notna().astype(int)
    )
    return tab.sort_values(["cluster", "ref_pos"]).reset_index(drop=True)


def region_rollup(table: pd.DataFrame) -> pd.DataFrame:
    """区域级汇总：每个候选簇的证据构成与方向。"""
    if table.empty:
        return pd.DataFrame(columns=["cluster", "n_positions", "n_support", "n_conflict", "n_weak", "n_missing"])
    g = table.groupby("cluster")
    out = pd.DataFrame(
        {
            "n_positions": g.size(),
            "n_support": g["evidence_status"].apply(lambda s: int(np.sum(np.asarray(s) == "support"))),
            "n_conflict": g["evidence_status"].apply(lambda s: int(np.sum(np.asarray(s) == "conflict"))),
            "n_weak": g["evidence_status"].apply(lambda s: int(np.sum(np.asarray(s) == "weak"))),
            "n_missing": g["evidence_status"].apply(lambda s: int(np.sum(np.asarray(s) == "missing"))),
            "mean_effect_dz": g["effect_dz"].mean(),
            "mean_conservation": g["conservation_score"].mean(),
            "n_positions_with_mutation": g["n_mutations"].apply(lambda s: int(np.sum(np.asarray(s) > 0))),
            "n_positions_with_contact": g["has_contact"].apply(lambda s: int(np.sum(np.asarray(s)))),
        }
    ).reset_index()
    return out


def to_markdown(table: pd.DataFrame, *, top: int = 40) -> str:
    """把证据表渲染成可直接进报告/PPT 的 Markdown 片段。"""
    cols = [
        "cluster", "ref_pos", "evidence_status", "rule",
        "conservation_score", "n_mutations", "n_loss", "min_distance",
        "effect_dz", "min_p", "n_evidence_types",
    ]
    cols = [c for c in cols if c in table.columns]
    head = "| " + " | ".join(cols) + " |"
    sep = "|" + "|".join(["---"] * len(cols)) + "|"
    rows = []
    for _, r in table.head(top).iterrows():
        cells = []
        for c in cols:
            v = r[c]
            if isinstance(v, float):
                cells.append("" if not np.isfinite(v) else f"{v:.3g}")
            else:
                cells.append(str(v))
        rows.append("| " + " | ".join(cells) + " |")
    return "\n".join([head, sep, *rows])


def write_tables(table: pd.DataFrame, rollup: pd.DataFrame, outdir: str) -> dict[str, str]:
    os.makedirs(outdir, exist_ok=True)
    paths = {
        "residue_evidence": os.path.join(outdir, "E_residue_evidence.csv"),
        "region_evidence": os.path.join(outdir, "E_region_evidence.csv"),
        "residue_evidence_md": os.path.join(outdir, "E_residue_evidence.md"),
    }
    table.to_csv(paths["residue_evidence"], index=False, encoding="utf-8")
    rollup.to_csv(paths["region_evidence"], index=False, encoding="utf-8")
    with open(paths["residue_evidence_md"], "w", encoding="utf-8", newline="\n") as f:
        f.write(to_markdown(table))
        f.write("\n")
    return paths
