"""统一的证据判定规则（区域表与残基表共用）。

判定闸门（与冻结规格第 8 节一致）：
- 匹配率 ≥ 0.8
- 同源组数 ≥ 30（Kish ESS 只作精度报告）
- BH 校正后 p < 0.05（校正族固定为 4 项正式检验）
- 敏感性检查：1 个基准 + 6 个变体齐全；6 个中至少 3 个方向一致且校正后显著
- 方向为正判 support，为负判 conflict，其余 weak

敏感性检查是三态，不同状态给不同结论：
- `incomplete`：空表、缺规定变体、表结构不对 → **inconclusive**（注明缺项）
- `not_significant`：材料齐全但未达显著性 → **weak**
- `ok`：正常参与判定

并强制：4 项正式检验必须一次齐全，否则全部 `inconclusive`。
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from stats import bh_adjust

MIN_MATCH = 0.8
MIN_GROUPS = 30
ALPHA = 0.05
MIN_SIGNIFICANT_VARIANTS = 3
BASELINE_VARIANT = (10, 0)
REQUIRED_VARIANTS = frozenset({
    BASELINE_VARIANT, (8, 0), (12, 0), (10, -2), (10, -1), (10, 1), (10, 2),
})
FORMAL_KEYS = frozenset({
    ("discovery", 2), ("discovery", 3),
    ("validation", 2), ("validation", 3),
})
SENSITIVITY_STATES = ("ok", "incomplete", "not_significant")


def decide(
    effect: float,
    p_value: float,
    match_fraction: float,
    n_homolog_groups: int,
    *,
    min_effect: float = 0.0,
) -> str:
    """返回 support / conflict / weak / inconclusive（不含敏感性，敏感性在 resolve 处理）。"""
    if match_fraction < MIN_MATCH:
        return "inconclusive"
    if n_homolog_groups < MIN_GROUPS:
        return "inconclusive"
    if p_value >= ALPHA or effect == 0:
        return "weak"
    if min_effect > 0 and abs(effect) < min_effect:
        return "weak"
    return "support" if effect > 0 else "conflict"


def sensitivity_check(variants: pd.DataFrame | None) -> dict:
    """三态核验：ok / incomplete / not_significant。"""
    incomplete = {
        "state": "incomplete", "ok": False,
        "reason": "missing_required_variants",
        "n_variants": 0, "n_same_direction": 0, "n_consistent": 0,
        "missing_variants": [], "variants": [],
    }
    if variants is None or variants.empty:
        return incomplete
    need = {"width", "shift", "effect_dz", "p_two"}
    if not need <= set(variants.columns):
        return {**incomplete, "reason": "malformed_variants_table"}

    table = variants[["width", "shift", "effect_dz", "p_two"]].apply(pd.to_numeric, errors="coerce")
    if not np.isfinite(table.to_numpy()).all() or not table["p_two"].between(0, 1).all():
        return {**incomplete, "reason": "invalid_variant_value", "n_variants": len(table)}
    if table.duplicated(["width", "shift"]).any():
        return {**incomplete, "reason": "duplicate_variant", "n_variants": len(table)}
    present = set(zip(table["width"], table["shift"]))
    missing = sorted(REQUIRED_VARIANTS - present)
    if missing:
        return {**incomplete, "reason": "missing_required_variants",
                "missing_variants": [f"w{w}{s:+d}" for w, s in missing],
                "n_variants": int(len(table))}
    if present != REQUIRED_VARIANTS:
        return {**incomplete, "reason": "unexpected_variant", "n_variants": len(table)}

    main = table[(table["width"] == 10) & (table["shift"] == 0)]
    main_effect = float(main["effect_dz"].iloc[0])
    main_sign = np.sign(main_effect)
    others = table[~((table["width"] == 10) & (table["shift"] == 0))].copy()
    adjusted = bh_adjust(others["p_two"].to_numpy(dtype=float))
    others["p_adjusted"] = adjusted
    others["same_direction"] = (main_sign != 0) & (np.sign(others["effect_dz"].to_numpy(dtype=float)) == main_sign)
    others["significant"] = others["p_adjusted"] < ALPHA
    others["consistent"] = others["same_direction"] & others["significant"]

    n_same = int(others["same_direction"].sum())
    n_consistent = int(others["consistent"].sum())
    state = "ok" if n_consistent >= MIN_SIGNIFICANT_VARIANTS else "not_significant"
    details = [
        {"width": int(r.width), "shift": int(r.shift), "effect_dz": float(r.effect_dz),
         "p_two": float(r.p_two), "p_adjusted": float(r.p_adjusted),
         "same_direction": bool(r.same_direction), "significant": bool(r.significant)}
        for r in others.itertuples(index=False)
    ]
    return {
        "state": state,
        "ok": state == "ok",
        "reason": "ok" if state == "ok" else "variants_not_significant",
        "n_variants": int(len(table)),
        "n_same_direction": n_same,
        "n_consistent": n_consistent,
        "missing_variants": [],
        "baseline_effect": main_effect,
        "variants": details,
    }


def normalize_state(value) -> str:
    if isinstance(value, dict):
        value = value.get("state")
    if value is True:
        return "ok"
    if value is False:
        return "not_significant"
    if value in SENSITIVITY_STATES:
        return value
    return "incomplete"


def _incomplete(summary: dict | None, reason: str) -> dict:
    return {
        "status": "inconclusive",
        "reason": reason,
        "effect": float(summary["effect_dz"]) if summary else float("nan"),
        "p_two": float(summary["p_two_sided"]) if summary else float("nan"),
        "p_adjusted": float("nan"),
        "match_fraction": float(summary["match_fraction"]) if summary else float("nan"),
        "n_homolog_groups": int(summary["n_homolog_groups"]) if summary else 0,
        "effective_sample_size": float(summary.get("effective_sample_size_kish", float("nan")))
        if summary else float("nan"),
        "gate_basis": "n_homolog_groups",
        "sensitivity_state": "incomplete",
    }


def resolve(
    summaries: dict,
    *,
    sensitivity: dict | None = None,
    min_effect: float = 0.0,
) -> dict:
    """对 4 项正式检验做 BH 校正并给出统一判定。

    CLI 传入四项各自的变体审核结果。早期 Python 调用也支持仅传状态值。
    """
    keys = set(summaries)
    if keys != set(FORMAL_KEYS):
        return {k: _incomplete(summaries.get(k), "incomplete_formal_set") for k in keys}

    details = sensitivity or {}
    states = {k: normalize_state(details.get(k)) for k in FORMAL_KEYS}
    ordered = sorted(FORMAL_KEYS)
    raw = np.array([float(summaries[k]["p_two_sided"]) for k in ordered], dtype=float)
    if not np.isfinite(raw).all() or np.any((raw < 0) | (raw > 1)):
        return {k: _incomplete(summaries[k], "invalid_formal_p_value") for k in keys}
    adjusted = bh_adjust(raw)
    if any(v == "incomplete" for v in states.values()):
        return {
            k: {**_incomplete(summaries[k], "sensitivity_incomplete"
                             if not isinstance(details.get(k), dict) or states[k] != "incomplete"
                             else details[k].get("reason", "sensitivity_incomplete")),
                "p_adjusted": float(p_adj)}
            for k, p_adj in zip(ordered, adjusted)
        }
    out = {}
    for key, p_adj in zip(ordered, adjusted):
        s = summaries[key]
        effect = float(s["effect_dz"])
        match_fraction = float(s["match_fraction"])
        if not np.isfinite(effect) or not np.isfinite(match_fraction) or not 0 <= match_fraction <= 1:
            out[key] = {**_incomplete(s, "invalid_formal_metrics"), "p_adjusted": float(p_adj)}
            continue
        review = details.get(key)
        if isinstance(review, dict) and np.sign(review.get("baseline_effect", np.nan)) != np.sign(effect):
            out[key] = {**_incomplete(s, "sensitivity_baseline_direction_mismatch"),
                        "p_adjusted": float(p_adj)}
            continue
        base = decide(
            effect, float(p_adj), match_fraction,
            int(s["n_homolog_groups"]), min_effect=min_effect,
        )
        # 材料齐全但敏感性不显著：只能降级为 weak，不能保留 support/conflict
        if states[key] == "not_significant" and base in {"support", "conflict"}:
            base = "weak"
        out[key] = {
            "status": base,
            "reason": "ok" if states[key] == "ok" else "sensitivity_not_significant",
            "effect": float(s["effect_dz"]),
            "p_two": float(s["p_two_sided"]),
            "p_adjusted": float(p_adj),
            "match_fraction": float(s["match_fraction"]),
            "n_homolog_groups": int(s["n_homolog_groups"]),
            "effective_sample_size": float(s.get("effective_sample_size_kish", float("nan"))),
            "gate_basis": "n_homolog_groups",
            "sensitivity_state": states[key],
        }
    return out
