"""E 侧自测：不依赖 pytest，直接 python tests/run_tests.py。

覆盖技术核验点名的几类问题：坐标 join、未映射簇、跨集合泄漏、匹配零假设构造、
严格 JSON、统计口径。
"""
from __future__ import annotations

import contextlib
import json
import os
import sys
import traceback

import numpy as np
import pandas as pd

SRC = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", "src"))
sys.path.insert(0, SRC)

from contracts import ContractError, InputBundle  # noqa: E402
from evidence import build_residue_evidence, region_rollup, write_tables  # noqa: E402
from interface_check import run_interface_check  # noqa: E402
from null_model import build_sequence_index, null_sequence_means  # noqa: E402
from perturbation import (  # noqa: E402
    apply_shift,
    build_score_lookup,
    cosine_displacement,
    fixed_cluster_share,
    run_matched_analysis,
    summarize_shift_table,
)
from receipt import assert_strict_json, build_receipt, write_json_strict  # noqa: E402
from audit import matching_feasibility  # noqa: E402
from feature_check import reproduce  # noqa: E402
from mutate import cosine_disp as mutate_cosine  # noqa: E402
from position_profile import band_summary, position_profile  # noqa: E402
from residue_null import run_residue_matched_analysis  # noqa: E402
from stats import (  # noqa: E402
    bh_adjust,
    bootstrap_ci,
    cohens_d,
    kish_ess,
    plus_one_p,
    resolution_floor,
)

SEQ_LEN = 40
GRID = list(range(1, SEQ_LEN - 10 + 2, 5))  # 1,6,11,16,21,26,31

# 沙箱里系统临时目录不可写，测试统一落到工作区内的 .tmp
TMP_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".tmp"))


def workdir(name: str) -> str:
    path = os.path.join(TMP_ROOT, name)
    os.makedirs(path, exist_ok=True)
    return path


@contextlib.contextmanager
def workdir_ctx(name: str):
    yield workdir(name)


def make_fixture():
    seqs = [
        ("s1", "g1", "discovery"),
        ("s2", "g1", "discovery"),
        ("s3", "g2", "validation"),
    ]
    residues = []
    for s, g, sp in seqs:
        for i in range(1, SEQ_LEN + 1):
            residues.append(
                {"sequence_id": s, "res_index": i, "aa": "A",
                 "hmm_pos": i, "ref_pos": i, "mapped": True}
            )
    residues = pd.DataFrame(residues)

    starts_by_seq = {"s1": [6, 11, 16], "s2": [6, 11], "s3": [6, 11, 16]}
    windows = []
    for s, g, sp in seqs:
        for st in starts_by_seq[s]:
            windows.append(
                {"sequence_id": s, "homolog_group": g, "split": sp,
                 "start": st, "end": st + 9, "window_len": 10,
                 "window_id": f"{s}_{st}", "cluster": 1,
                 "mapping_coverage": 1.0, "accepted": True}
            )
    windows = pd.DataFrame(windows)

    scores = []
    for s, g, sp in seqs:
        for st in GRID:
            scores.append({"sequence_id": s, "start": st, "window_len": 10,
                           "dz": 0.05 * st + 0.01 * len(s)})
    scores = pd.DataFrame(scores)

    candidates = pd.DataFrame(
        [{"cluster": 1, "region_name": "alpha1_body", "hmm_start": 16, "hmm_end": 39,
          "ref_start": 12, "ref_end": 20, "definition_sha": "test"}]
    )
    return windows, residues, scores, candidates


def make_bundle():
    w, r, s, c = make_fixture()
    return InputBundle(windows=w, residues=r, scores=s, candidates=c, paths={})


# ---------------------------------------------------------------- stats
def test_plus_one():
    assert abs(plus_one_p(1.0, [0, 0, 0]) - 0.25) < 1e-12
    assert plus_one_p(-1.0, [0, 0, 0]) == 1.0
    assert plus_one_p(0.0, [0, 0, 0]) == 1.0


def test_plus_one_empty_raises():
    try:
        plus_one_p(1.0, [])
    except ValueError:
        return
    raise AssertionError("空置换分布应抛 ValueError")


def test_resolution_floor():
    assert abs(resolution_floor(999) - 0.001) < 1e-12
    try:
        resolution_floor(0)
    except ValueError:
        return
    raise AssertionError("n_perm=0 应抛 ValueError")


def test_kish_ess():
    assert abs(kish_ess(["a", "a", "a", "b"]) - 1.6) < 1e-12


def test_bootstrap_ci():
    lo, hi = bootstrap_ci([1, 2, 3, 4, 5], n_boot=500, seed=1)
    assert lo < hi
    lo2, hi2 = bootstrap_ci([1, 2, 3, 4], cluster_ids=["a", "a", "b", "b"], n_boot=300, seed=2)
    assert lo2 < hi2


def test_cohens_d_sign():
    assert cohens_d([3, 4, 5], [1, 2, 3]) > 0
    assert cohens_d([1, 2, 3], [3, 4, 5]) < 0
    assert cohens_d([1], [2]) == 0.0


def test_bh_adjust():
    adj = bh_adjust([0.01, 0.04])
    assert np.all(adj >= np.array([0.01, 0.04]) - 1e-12)
    assert np.all(adj <= 1.0)


# ---------------------------------------------------------------- contracts
def test_contract_off_grid():
    b = make_bundle()
    b.windows.loc[0, "start"] = 7
    b.windows.loc[0, "end"] = 16
    try:
        b.validate()
    except ContractError:
        return
    raise AssertionError("非 5 aa 网格的窗口应被拒绝")


def test_contract_cross_split():
    b = make_bundle()
    extra = b.windows.iloc[[0]].copy()
    extra["split"] = "validation"
    b.windows = pd.concat([b.windows, extra], ignore_index=True)
    try:
        b.validate()
    except ContractError:
        return
    raise AssertionError("同源组跨集合应被拒绝")


# ---------------------------------------------------------------- null model
def test_null_invariants():
    b = make_bundle()
    b.validate()
    index = build_sequence_index(b.residues)
    lookup = build_score_lookup(b.scores)
    res = null_sequence_means(
        b.windows, index, lookup, n_draws=25, seed=7, collect_draws=True
    )
    assert res["details"]["match_fraction"] == 1.0, res["details"]
    assert len(res["draws"]) == len(b.windows)

    for d in res["draws"]:
        starts = d["null_starts"]
        assert all(s != d["observed_start"] for s in starts)
        assert all((s - 1) % 5 == 0 for s in starts)
        assert all(1 <= s <= SEQ_LEN - 9 for s in starts)
        assert "pool_level" in d
        if len(starts) > 1:
            assert len(set(starts)) > 1, "零分布不应退化成一个常数"

    assert res["null_seq"].shape == (25, 3)
    assert res["details"]["fallback_level_counts"], "退化到外层抽样时必须记账"


def test_null_unmatched_accounted():
    b = make_bundle()
    index = build_sequence_index(b.residues)
    # 只保留 s1 观测起点上的分数，池为空 -> 必须计入未匹配，而不是静默跳过
    weak = b.scores[~((b.scores["sequence_id"] == "s1") & (b.scores["start"] != 6))]
    lookup = build_score_lookup(weak)
    res = null_sequence_means(b.windows, index, lookup, n_draws=10, seed=3)
    assert res["details"]["n_unmatched_windows"] > 0
    assert res["details"]["match_fraction"] < 1.0


# ---------------------------------------------------------------- analysis
def test_run_matched_analysis():
    b = make_bundle()
    out = run_matched_analysis(
        b.windows, b.residues, b.scores, n_draws=200, seed=11
    )
    assert 0 < out["p_plus_one"] <= 1
    assert out["n_sequences"] == 3
    assert out["n_homolog_groups"] == 2
    assert out["null_model"]["match_fraction"] == 1.0
    assert out["effect_cohens_d_sequence"] is not None

    with workdir_ctx("scratch") as tmp:
        path = os.path.join(tmp, "summary.json")
        write_json_strict(out, path)
        with open(path, encoding="utf-8") as f:
            back = json.load(f)
        assert back["p_plus_one"] == out["p_plus_one"]


def test_apply_shift():
    b = make_bundle()
    shifted = apply_shift(b.windows, b.scores, 5)
    row = shifted[(shifted["sequence_id"] == "s1") & (shifted["start"] == 11)].iloc[0]
    expect = b.scores[(b.scores["sequence_id"] == "s1") & (b.scores["start"] == 11)]["dz"].iloc[0]
    assert abs(row["dz"] - expect) < 1e-12

    far = apply_shift(b.windows, b.scores, -100)
    assert far["dz"].isna().all()
    assert summarize_shift_table(far)["scored_fraction"] == 0.0


def test_displacement_helpers():
    z1 = np.array([[1.0, 0.0], [0.0, 1.0]])
    z2 = np.array([[1.0, 0.0], [1.0, 0.0]])
    d = cosine_displacement(z1, z2)
    assert abs(d[0]) < 1e-12
    assert abs(d[1] - 1.0) < 1e-12
    assert fixed_cluster_share([1, 1, 3, 3], 1) == 0.5


# ---------------------------------------------------------------- interface
def test_interface_clean():
    b = make_bundle()
    out = run_interface_check(b)
    assert out["overall"] == "pass", out


def test_interface_hmm_fail():
    b = make_bundle()
    rows = b.residues[(b.residues["sequence_id"] == "s1") & (b.residues["res_index"].isin([5, 6]))]
    b.residues.loc[rows.index[1], "hmm_pos"] = b.residues.loc[rows.index[0], "hmm_pos"]
    out = run_interface_check(b)
    assert out["overall"] == "fail"
    assert any(c["check"] == "hmm_mapping" and c["status"] == "fail" for c in out["checks"])


def test_interface_undefined_cluster_warn():
    b = make_bundle()
    extra = b.windows.iloc[[0]].copy()
    extra["cluster"] = 9
    extra["window_id"] = "s1_x"
    b.windows = pd.concat([b.windows, extra], ignore_index=True)
    out = run_interface_check(b)
    assert out["overall"] == "warn"
    assert any(c["check"] == "candidate_coverage" and c["status"] == "warn" for c in out["checks"])


# ---------------------------------------------------------------- residue null
def test_residue_null_detects_enrichment():
    rows = []
    for s in ["s1", "s2", "s3", "s4"]:
        for pos in range(1, 41):
            dz = 0.02 + (0.05 if 12 <= pos <= 20 else 0.0)
            rows.append({"sequence_id": s, "ref_pos": pos, "dz": dz})
    df = pd.DataFrame(rows)
    groups = {"s1": "g1", "s2": "g1", "s3": "g2", "s4": "g2"}
    out = run_residue_matched_analysis(
        df, ref_start=12, ref_end=20, group_map=groups, n_draws=400, seed=5
    )
    assert out["p_plus_one"] < 0.05, out["p_plus_one"]
    assert out["effect_dz"] > 0
    assert out["match_fraction"] == 1.0
    assert out["n_candidate_residues"] == 4 * 9
    assert out["n_homolog_groups"] == 2

    with workdir_ctx("scratch") as tmp:
        path = os.path.join(tmp, "residue_null.json")
        write_json_strict(out, path)
        with open(path, encoding="utf-8") as f:
            assert json.load(f)["p_plus_one"] == out["p_plus_one"]


def test_residue_null_needs_control_pool():
    rows = [
        {"sequence_id": "s1", "ref_pos": pos, "dz": 0.02}
        for pos in range(10, 21)
    ]
    try:
        run_residue_matched_analysis(
            pd.DataFrame(rows), ref_start=10, ref_end=20,
            group_map={"s1": "g1"}, n_draws=50, seed=1,
        )
    except ValueError:
        return
    raise AssertionError("候选区间覆盖全部位点时应报错，而不是编造零分布")


# ---------------------------------------------------------------- new modules
def test_mutate_cosine_disp():
    a = np.array([[1.0, 0.0], [0.0, 1.0]])
    b = np.array([[1.0, 0.0], [1.0, 0.0]])
    d = mutate_cosine(a, b)
    assert abs(d[0]) < 1e-12
    assert abs(d[1] - 1.0) < 1e-12


def test_feature_reproduce_is_exact():
    tmp = workdir("feat")
    rng = np.random.default_rng(0)
    emb = rng.normal(size=(20, 480)).astype(np.float32)
    cache_path = os.path.join(tmp, "abc.npz")
    np.savez(cache_path, residue_embedding=emb)

    anchors = {"s1": {h: h + 1 for h in range(1, 11)}}
    starts = np.array([1, 6, 11])
    anchor_idx = np.array([anchors["s1"][h] for h in sorted(anchors["s1"])]) - 1
    background = emb[anchor_idx].mean(axis=0)
    feats = np.stack([emb[s - 1 : s - 1 + 10].mean(axis=0) - background for s in starts]).astype(np.float32)

    res = reproduce(
        feats, np.array(["s1"] * 3), starts, anchors,
        {"abc.npz": cache_path}, {"s1": "abc"},
    )
    assert res["n_windows_checked"] == 3
    assert res["max_abs_difference"] < 1e-6, res["max_abs_difference"]


def test_profile_aggregation():
    df = pd.DataFrame({"ref_pos": [1, 1, 2, 2, 3], "dz": [0.1, 0.3, 0.2, 0.2, 0.5]})
    prof = position_profile(df)
    assert list(prof["ref_pos"]) == [1, 2, 3]
    assert abs(prof.loc[prof.ref_pos == 1, "mean"].iloc[0] - 0.2) < 1e-12
    bands = band_summary(prof, [(1, 2, "1-2")])
    assert bands[0]["n_positions"] == 2
    assert abs(bands[0]["mean_dz"] - 0.2) < 1e-12


def test_matching_feasibility_shape():
    dw = pd.DataFrame({
        "internal_id": ["s1"] * 3,
        "sequence_length": [60] * 3,
        "raw_start": [1, 6, 11],
    })
    res = matching_feasibility(dw, strata_options=(3,))
    assert res["windows_per_sequence_median"] == 3
    assert res["by_strata"]["3"]["pool_median"] is not None
    assert res["by_strata"]["3"]["fraction_pool_zero"] == 0.0


def test_status_rules_single_source():
    """复核反例：匹配率 20% 时任何表都必须判 inconclusive。"""
    from status import decide

    assert decide(0.05, 0.001, 0.20, 100) == "inconclusive"
    assert decide(0.05, 0.001, 0.90, 100) == "support"
    assert decide(-0.05, 0.001, 0.90, 100) == "conflict"
    assert decide(0.001, 0.001, 0.90, 100) == "support"  # 规格无效应量门槛
    assert decide(0.05, 0.50, 0.90, 100) == "weak"
    assert decide(0.05, 0.001, 0.90, 10) == "inconclusive"


def _mock_summaries():
    return {
        ("discovery", 2): {"effect_dz": -0.002, "p_two_sided": 0.006,
                           "match_fraction": 1.0, "n_homolog_groups": 275},
        ("discovery", 3): {"effect_dz": -0.046, "p_two_sided": 0.001,
                           "match_fraction": 1.0, "n_homolog_groups": 274},
        ("validation", 2): {"effect_dz": -0.0002, "p_two_sided": 0.827,
                            "match_fraction": 1.0, "n_homolog_groups": 118},
        ("validation", 3): {"effect_dz": -0.042, "p_two_sided": 0.001,
                            "match_fraction": 1.0, "n_homolog_groups": 118},
    }


def test_incomplete_formal_set_never_supports():
    """反例 1：只给 1 项检验，不得输出 support。"""
    from status import resolve

    one = {("validation", 3): _mock_summaries()[("validation", 3)]}
    out = resolve(one, sensitivity={("validation", 3): True})
    assert all(v["status"] == "inconclusive" for v in out.values())
    assert all(v["reason"] == "incomplete_formal_set" for v in out.values())
    assert "support" not in {v["status"] for v in out.values()}


def test_missing_sensitivity_never_supports():
    """反例 2：4 项齐全但缺敏感性结果，不得输出 support。"""
    from status import resolve

    out = resolve(_mock_summaries())
    assert all(v["status"] == "inconclusive" for v in out.values())
    assert all(v["reason"] == "sensitivity_incomplete" for v in out.values())
    assert "support" not in {v["status"] for v in out.values()}


def test_full_formal_set_with_sensitivity():
    from status import resolve

    summaries = _mock_summaries()
    sens = {k: True for k in summaries}
    out = resolve(summaries, sensitivity=sens)
    assert out[("validation", 3)]["status"] == "conflict"
    assert out[("discovery", 3)]["status"] == "conflict"
    assert out[("validation", 2)]["status"] == "weak"
    assert out[("validation", 3)]["p_adjusted"] >= 0.001


def _variant_table(p_values, effects):
    widths = [10, 8, 12, 10, 10, 10, 10]
    shifts = [0, 0, 0, -2, -1, 1, 2]
    return pd.DataFrame({
        "width": widths, "shift": shifts,
        "effect_dz": effects, "p_two": p_values,
    })


def test_sensitivity_rejects_header_only_csv():
    """反例 1：只有表头的 CSV 不得通过敏感性检查。"""
    from status import sensitivity_check

    empty = pd.DataFrame(columns=["width", "shift", "effect_dz", "p_two"])
    out = sensitivity_check(empty)
    assert out["ok"] is False
    assert out["reason"] == "missing_required_variants"


def test_sensitivity_rejects_all_non_significant_variants():
    """反例 2：各变体 p 值都是 0.9，不得通过敏感性检查。"""
    from status import sensitivity_check

    table = _variant_table([0.9] * 7, [-0.04, -0.03, -0.03, -0.03, -0.03, -0.03, -0.03])
    out = sensitivity_check(table)
    assert out["ok"] is False
    assert out["reason"] == "variants_not_significant"
    assert out["n_consistent"] == 0


def test_sensitivity_requires_all_seven_variants():
    from status import sensitivity_check

    table = pd.DataFrame({
        "width": [10, 8, 12, 10, 10, 10],
        "shift": [0, 0, 0, -2, -1, 1],
        "effect_dz": [-0.04] * 6,
        "p_two": [0.001] * 6,
    })  # 缺 (10, +2)
    out = sensitivity_check(table)
    assert out["ok"] is False
    assert out["reason"] == "missing_required_variants"


def test_sensitivity_accepts_consistent_significant_variants():
    from status import sensitivity_check

    table = _variant_table([0.001] * 7, [-0.04, -0.03, -0.03, -0.03, -0.03, -0.03, -0.03])
    out = sensitivity_check(table)
    assert out["ok"] is True
    assert out["n_consistent"] == 6


def test_sensitivity_incomplete_maps_to_inconclusive():
    """材料缺失（空表/缺变体）→ inconclusive，并注明缺项。"""
    from status import sensitivity_check, resolve, FORMAL_KEYS

    empty = pd.DataFrame(columns=["width", "shift", "effect_dz", "p_two"])
    assert sensitivity_check(empty)["state"] == "incomplete"
    out = resolve(_mock_summaries(), sensitivity={k: "incomplete" for k in FORMAL_KEYS})
    assert all(v["status"] == "inconclusive" for v in out.values())
    assert all(v["reason"] == "sensitivity_incomplete" for v in out.values())


def test_sensitivity_not_significant_maps_to_weak():
    """材料齐全但敏感性不显著 → weak，不得保留 support/conflict。"""
    from status import sensitivity_check, resolve, FORMAL_KEYS

    table = _variant_table([0.9] * 7, [-0.04] * 7)
    assert sensitivity_check(table)["state"] == "not_significant"
    out = resolve(_mock_summaries(), sensitivity={k: "not_significant" for k in FORMAL_KEYS})
    assert all(v["status"] == "weak" for v in out.values())
    assert "support" not in {v["status"] for v in out.values()}
    assert "conflict" not in {v["status"] for v in out.values()}


def test_region_table_counts_come_from_formal_summary():
    """区域表的计数必须与主检验摘要一致，不能取自另一份运行。"""
    from region_report import build_table

    c = pd.DataFrame({
        "split": ["discovery"], "archived_label": [2], "region": ["x"],
        "7r1c_author_span": ["18–27"], "n_audited_windows": [1872],
    })
    formal = {("discovery", 2): {
        "n_sequences": 1202, "n_candidate_residues": 12014,
        "observed_mean_dz": 0.1326, "null_mean_dz": 0.1328,
        "effect_dz": -0.0018, "p_two_sided": 0.006, "match_fraction": 1.0,
        "n_homolog_groups": 275,
    }}
    decisions = {("discovery", 2): {"status": "weak", "p_adjusted": 0.008}}
    band_res = {2: {"n_sequences": 1201, "n_candidate_residues": 12004,
                    "observed_mean_dz": 0.1, "null_mean_dz": 0.1,
                    "effect_dz": 0.0, "p_two_sided": 0.5, "match_fraction": 1.0}}
    table = build_table(c, {}, band_res, decisions, formal)
    assert int(table.loc[0, "e_n_sequences"]) == 1202
    assert int(table.loc[0, "e_n_positions"]) == 12014
    assert table.loc[0, "e_status"] == "weak"


def test_merge_status_only_inside_candidate_band():
    """候选区外的评分记录不得继承正式判定。"""
    from merge_evidence import run_merge

    tmp = workdir("merge_band")
    evidence = pd.DataFrame({
        "split": ["validation"] * 4,
        "archived_label": [3] * 4,
        "7r1c_author_residue_number": [2, 13, 19, 25],
        "region": ["a"] * 4,
    })
    scores = pd.DataFrame({"sequence_id": ["s1"] * 4, "ref_pos": [2, 13, 19, 25],
                           "dz": [0.05, 0.09, 0.08, 0.04]})
    ev = os.path.join(tmp, "ev.csv"); evidence.to_csv(ev, index=False)
    sc = os.path.join(tmp, "sc.csv"); scores.to_csv(sc, index=False)
    ns = os.path.join(tmp, "ns.json")
    with open(ns, "w", encoding="utf-8") as f:
        f.write('{"null_mean_dz": 0.12}')

    result = run_merge(
        ev, sc, ns, decision={"status": "conflict", "p_adjusted": 0.01,
                              "match_fraction": 1.0, "n_homolog_groups": 118},
        cluster=3, ref_start=12, ref_end=20, control_start=12, control_end=27,
    )
    table = result["table"].set_index("7r1c_author_residue_number")
    assert table.loc[13, "e_result_status"] == "conflict"
    assert table.loc[19, "e_result_status"] == "conflict"
    assert table.loc[2, "e_result_status"] == "outside_candidate_band"
    assert table.loc[25, "e_result_status"] == "outside_candidate_band"
    assert pd.isna(table.loc[2, "e_p_adjusted"])
    assert result["n_in_band"] == 2
    assert result["n_outside_band_scored"] == 2


def test_merge_invariants_detects_loss_and_duplicates():
    from merge_evidence import verify_merge

    cols = ["split", "archived_label", "7r1c_author_residue_number", "region"]
    original = pd.DataFrame({
        "split": ["validation", "validation", "discovery"],
        "archived_label": [3, 3, 3],
        "7r1c_author_residue_number": [12, 13, 12],
        "region": ["a", "a", "a"],
    })[cols]
    assert verify_merge(original, original.copy())["ok"] is True

    dropped = original.iloc[:2].copy()
    assert verify_merge(original, dropped)["n_lost"] == 1

    dup = pd.concat([original, original.iloc[[0]]], ignore_index=True)
    assert verify_merge(original, dup)["n_duplicate_keys"] == 1


def test_no_duplicate_status_implementations():
    """区域表与残基表不得各自实现判定。"""
    import merge_evidence
    import region_report

    assert not hasattr(merge_evidence, "band_status")
    assert not hasattr(region_report, "_status_from_summary")


def test_min_pool_default_is_frozen_value():
    """冻结规格是 min_pool=3；默认值漏成 5 是本轮被点名的问题。"""
    import inspect

    from null_model import null_sequence_means
    from perturbation import run_matched_analysis
    from residue_null import run_residue_matched_analysis

    assert inspect.signature(run_residue_matched_analysis).parameters["min_pool"].default == 3
    assert inspect.signature(null_sequence_means).parameters["min_pool"].default == 3
    assert inspect.signature(run_matched_analysis).parameters["min_pool"].default == 3


def test_pack_support_roundtrip():
    from pack_support import pack_support

    tmp = workdir("pack")
    src = workdir("pack_src")
    f1 = os.path.join(src, "a.json")
    f2 = os.path.join(src, "b_receipt.json")
    for f in (f1, f2):
        with open(f, "w", encoding="utf-8") as fh:
            fh.write("{}")
    res = pack_support({"perturb": [f1, f2]}, tmp)
    assert res["n_files"] == 2
    assert os.path.isfile(res["zip"])
    assert res["zip_bytes"] > 0


# ---------------------------------------------------------------- evidence
def test_evidence_status():
    conservation = pd.DataFrame(
        [
            {"cluster": 1, "ref_pos": 10, "conservation_score": 0.9, "coverage": 1.0},
            {"cluster": 1, "ref_pos": 11, "conservation_score": 0.2, "coverage": 1.0},
            {"cluster": 1, "ref_pos": 12, "conservation_score": 0.8, "coverage": 1.0},
        ]
    )
    perturbation = pd.DataFrame(
        [
            {"cluster": 1, "ref_pos": 10, "effect_dz": 0.30, "p_value": 0.01, "n_windows": 5},
            {"cluster": 1, "ref_pos": 11, "effect_dz": 0.25, "p_value": 0.02, "n_windows": 5},
            {"cluster": 1, "ref_pos": 12, "effect_dz": np.nan, "p_value": np.nan, "n_windows": 0},
        ]
    )
    mutations = pd.DataFrame(
        [{"cluster": 1, "ref_pos": 10, "aa_from": "A", "aa_to": "V",
          "phenotype": "loss", "source": "PMID:1"}]
    )
    structure = pd.DataFrame(
        [{"cluster": 1, "ref_pos": 10, "contact_partner": "GvpF", "min_distance": 3.5}]
    )
    table = build_residue_evidence(
        conservation=conservation, mutations=mutations,
        structure=structure, perturbation=perturbation,
    )
    status = table.set_index("ref_pos")["evidence_status"].to_dict()
    assert status[10] == "support", status
    assert status[11] == "conflict", status
    assert status[12] == "missing", status

    roll = region_rollup(table)
    assert int(roll.loc[0, "n_support"]) == 1


def test_evidence_write():
    b = make_bundle()
    table = build_residue_evidence(
        conservation=pd.DataFrame(
            [{"cluster": 1, "ref_pos": 16, "conservation_score": 0.7, "coverage": 1.0}]
        ),
        perturbation=pd.DataFrame(
            [{"cluster": 1, "ref_pos": 16, "effect_dz": 0.1, "p_value": 0.2, "n_windows": 3}]
        ),
    )
    with workdir_ctx("scratch") as tmp:
        paths = write_tables(table, region_rollup(table), tmp)
        for p in paths.values():
            assert os.path.isfile(p) and os.path.getsize(p) > 0


# ---------------------------------------------------------------- receipt
def test_strict_json_rejects_nan():
    try:
        assert_strict_json({"x": float("nan")})
    except ValueError:
        pass
    else:
        raise AssertionError("assert_strict_json 应拒绝 NaN")

    with workdir_ctx("scratch") as tmp:
        path = os.path.join(tmp, "ok.json")
        write_json_strict({"x": np.float32(1.5), "y": float("nan"), "z": [1, 2]}, path)
        with open(path, encoding="utf-8") as f:
            data = json.load(f)
        assert data["x"] == 1.5
        assert data["y"] is None, "NaN 必须落成 null，不能写出非法 JSON"
        assert data["z"] == [1, 2]


def test_build_receipt():
    with workdir_ctx("scratch") as tmp:
        inp = os.path.join(tmp, "in.csv")
        with open(inp, "w", encoding="utf-8") as f:
            f.write("a\n1\n")
        rec = build_receipt(
            stage="E_interface_check",
            command="python run.py --seed 42",
            inputs={"windows": inp},
            config={"seed": 42},
        )
        assert rec["inputs"]["windows"]["sha256"]
        assert rec["environment"]["numpy"]
        write_json_strict(rec, os.path.join(tmp, "receipt.json"))


def main() -> int:
    tests = [(n, f) for n, f in sorted(globals().items()) if n.startswith("test_") and callable(f)]
    failed = 0
    for name, fn in tests:
        try:
            fn()
        except Exception:  # noqa: BLE001
            failed += 1
            print(f"FAIL  {name}")
            traceback.print_exc()
        else:
            print(f"ok    {name}")
    print(f"\n{len(tests) - failed}/{len(tests)} passed")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
