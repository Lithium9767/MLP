"""统一命令行入口：所有 E 侧子命令的解析与调度。

被 `run_e.py` 与 `scripts/*.py` 薄包装复用，避免两套参数定义漂移。
"""
from __future__ import annotations

import argparse
import json
import os
import sys

import pandas as pd

from audit import run_audit, to_markdown
from contracts import InputBundle
from evidence import build_residue_evidence, region_rollup, write_tables
from feature_check import run_verify
from fetch_esm import fetch as fetch_esm
from figures import make_evidence_figure, make_null_figure
from interface_check import run_interface_check
from merge_evidence import run_merge
from mutate import run_scan
from pack_support import pack_support
from perturbation import apply_shift, run_matched_analysis, summarize_shift_table
from position_profile import run_profile
from receipt import build_receipt, write_json_strict
from region_report import run_region_report
from residue_null import run_residue_matched_analysis
from revision import build_revision_package
from selfcheck import run_selfcheck
from sensitivity import run_sensitivity
from status import resolve as resolve_statuses, sensitivity_check


def _read(path: str) -> pd.DataFrame:
    return pd.read_csv(path)


def _bundle(args) -> InputBundle:
    return InputBundle(
        windows=_read(args.windows),
        residues=_read(args.residues),
        scores=_read(args.scores),
        candidates=_read(args.candidates),
        paths={"windows": args.windows, "residues": args.residues,
               "scores": args.scores, "candidates": args.candidates},
    )


def _receipt(args, stage: str, outputs: dict[str, str], config: dict,
             extra_inputs: dict[str, str] | None = None) -> str:
    inputs = {k: v for k, v in vars(args).items() if isinstance(v, str) and os.path.isfile(v)}
    inputs.update(extra_inputs or {})
    rec = build_receipt(
        stage=stage,
        command=" ".join([os.path.basename(sys.argv[0]), *sys.argv[1:]]),
        inputs=inputs,
        outputs=outputs,
        config=config,
        cwd=os.getcwd(),
    )
    path = os.path.join(args.out, f"{stage}_receipt.json")
    write_json_strict(rec, path)
    return path


def _parse_keyed(items) -> dict:
    """把 `validation:3=path` 解析成 {(split, cluster): path}。"""
    out = {}
    for item in items or []:
        key, path = item.split("=", 1)
        split, cluster = key.split(":", 1)
        parsed = (split, int(cluster))
        if parsed in out:
            raise SystemExit(f"重复指定检验 {key}")
        out[parsed] = path
    return out


def _load_formal(mapping: dict) -> dict:
    import json

    formal = {}
    for key, path in mapping.items():
        with open(path, encoding="utf-8") as f:
            formal[key] = json.load(f)
    return formal


def _sensitivity_map(mapping: dict) -> dict:
    return {
        key: sensitivity_check(_read(path))
        for key, path in mapping.items()
    }


# ------------------------------------------------------------------ 合成接口（canonical 表）
def cmd_interface(args) -> int:
    os.makedirs(args.out, exist_ok=True)
    result = run_interface_check(_bundle(args))
    path = os.path.join(args.out, "E_interface_check.json")
    write_json_strict(result, path)
    _receipt(args, "E_interface_check", {"report": path}, {"step": 5})
    print(f"overall={result['overall']} fail={result['n_fail']} warn={result['n_warn']} -> {path}")
    return 0 if result["overall"] != "fail" else 2


def cmd_analyze(args) -> int:
    os.makedirs(args.out, exist_ok=True)
    bundle = _bundle(args)
    bundle.validate()
    w = bundle.windows[bundle.windows["accepted"].astype(bool)]
    if args.cluster is not None:
        w = w[w["cluster"] == args.cluster]
    if args.split:
        w = w[w["split"] == args.split]

    summary = run_matched_analysis(
        w, bundle.residues, bundle.scores,
        n_draws=args.n_draws, seed=args.seed, n_strata=args.n_strata,
        coverage_floor=args.coverage_floor, mode=args.null_mode,
        min_pool=args.min_pool,
    )
    path = os.path.join(args.out, f"E_perturb_summary_cluster{args.cluster}_{args.split or 'all'}.json")
    write_json_strict(summary, path)
    _receipt(args, "E_perturbation", {"summary": path},
             {"cluster": args.cluster, "split": args.split, "n_draws": args.n_draws,
              "seed": args.seed, "n_strata": args.n_strata,
              "coverage_floor": args.coverage_floor, "null_mode": args.null_mode})
    print(f"p={summary['p_plus_one']:.4g} effect={summary['effect_dz']:.4f} "
          f"match={summary['null_model']['match_fraction']:.3f} -> {path}")
    return 0


def cmd_shift(args) -> int:
    os.makedirs(args.out, exist_ok=True)
    shifted = apply_shift(_read(args.windows), _read(args.scores), args.shift)
    summary = summarize_shift_table(shifted)
    path = os.path.join(args.out, f"E_shift_{args.shift:+d}.json")
    write_json_strict(summary, path)
    write_json_strict(
        {"shift": args.shift,
         "per_window": shifted[["sequence_id", "start", "dz"]].to_dict("records")},
        os.path.join(args.out, f"E_shift_{args.shift:+d}_table.json"),
    )
    print(f"shift={args.shift:+d} scored={summary['scored_fraction']:.3f} -> {path}")
    return 0


def cmd_evidence(args) -> int:
    os.makedirs(args.out, exist_ok=True)
    opt = lambda p: _read(p) if p else None  # noqa: E731
    table = build_residue_evidence(
        conservation=opt(args.conservation), mutations=opt(args.mutations),
        structure=opt(args.structure), perturbation=opt(args.perturbation),
        contact_cutoff=args.contact_cutoff,
    )
    rollup = region_rollup(table)
    paths = write_tables(table, rollup, args.out)
    _receipt(args, "E_evidence", paths, {"contact_cutoff": args.contact_cutoff})
    print(f"positions={len(table)} clusters={len(rollup)} -> {args.out}")
    return 0


def cmd_residue(args) -> int:
    os.makedirs(args.out, exist_ok=True)
    scores = _read(args.residue_scores)
    groups = _read(args.groups)
    if not {"sequence_id", "homolog_group"} <= set(groups.columns):
        raise SystemExit("groups 表需要 sequence_id, homolog_group 两列")
    group_map = dict(zip(groups["sequence_id"].astype(str), groups["homolog_group"].astype(str)))

    summary = run_residue_matched_analysis(
        scores, ref_start=args.ref_start, ref_end=args.ref_end,
        group_map=group_map, n_draws=args.n_draws, seed=args.seed,
        n_strata=args.n_strata, min_pool=args.min_pool,
        control_start=args.control_start, control_end=args.control_end,
        return_null=args.save_null,
    )
    if args.save_null:
        import numpy as np

        draws = summary.pop("null_stat")
        np.savez(
            os.path.join(args.out, f"E_residue_null_cluster{args.cluster}_draws.npz"),
            null_stat=np.asarray(draws, dtype=float),
        )
    path = os.path.join(args.out, f"E_residue_null_cluster{args.cluster}.json")
    write_json_strict(summary, path)
    _receipt(args, "E_residue_null", {"summary": path},
             {"cluster": args.cluster, "ref_start": args.ref_start, "ref_end": args.ref_end,
              "control_start": args.control_start, "control_end": args.control_end,
              "n_draws": args.n_draws, "seed": args.seed, "n_strata": args.n_strata,
              "min_pool": args.min_pool})
    print(f"p_up={summary['p_plus_one']:.4g} p_two={summary['p_two_sided']:.4g} "
          f"effect={summary['effect_dz']:+.4f} match={summary['match_fraction']:.3f} -> {path}")
    return 0


def cmd_sensitivity(args) -> int:
    os.makedirs(args.out, exist_ok=True)
    table = run_sensitivity(
        _read(args.variants), _read(args.groups),
        ref_start=args.ref_start, ref_end=args.ref_end,
        control_start=args.control_start, control_end=args.control_end,
        n_draws=args.n_draws, seed=args.seed, n_strata=args.n_strata,
    )
    check = sensitivity_check(table)
    detail = pd.DataFrame(check["variants"])
    if not detail.empty:
        keep = ["width", "shift", "p_adjusted", "same_direction", "significant"]
        detail = detail[keep]
        merged = table.merge(detail, on=["width", "shift"], how="left")
    else:
        merged = table
    csv_path = os.path.join(args.out, "E_sensitivity_matrix.csv")
    merged.to_csv(csv_path, index=False)
    json_path = os.path.join(args.out, "E_sensitivity_matrix.json")
    write_json_strict({"n_variants": int(len(table)), "check": check,
                       "rows": merged.to_dict("records")}, json_path)
    _receipt(args, "E_sensitivity", {"matrix": csv_path, "summary": json_path},
             {"ref_start": args.ref_start, "ref_end": args.ref_end,
              "control_start": args.control_start, "control_end": args.control_end,
              "n_strata": args.n_strata, "n_draws": args.n_draws,
              "sensitivity_ok": check["ok"], "sensitivity_reason": check["reason"]})
    print(f"variants={len(table)} state={check['state']} reason={check['reason']} "
          f"consistent={check['n_consistent']} -> {csv_path}")
    return 0


def cmd_merge_evidence(args) -> int:
    os.makedirs(args.out, exist_ok=True)
    formal_paths = _parse_keyed(args.formal)
    formal = _load_formal(formal_paths)
    sensitivity_paths = _parse_keyed(args.sensitivity)
    sens = _sensitivity_map(sensitivity_paths)
    decisions = resolve_statuses(formal, sensitivity=sens, min_effect=args.min_effect)
    key = (args.split, args.cluster)
    if key not in decisions:
        raise SystemExit(f"--formal 里缺少 {args.split}:{args.cluster}，无法判定")
    with open(args.null_summary, encoding="utf-8") as fp:
        merge_summary = json.load(fp)
    if merge_summary != formal[key]:
        raise SystemExit("--null-summary 必须与当前 split / cluster 的正式检验摘要一致")
    if merge_summary.get("ref_window") != [args.ref_start, args.ref_end]:
        raise SystemExit("证据表的候选区间必须与正式检验摘要一致")

    result = run_merge(
        args.c_evidence, args.residue_scores, args.null_summary,
        decision=decisions[key],
        cluster=args.cluster, ref_start=args.ref_start, ref_end=args.ref_end,
        control_start=args.control_start, control_end=args.control_end,
        split=args.split,
    )
    table = result.pop("table")
    csv_path = os.path.join(args.out, f"E_residue_evidence_cluster{args.cluster}.csv")
    table.to_csv(csv_path, index=False)
    json_path = os.path.join(args.out, f"E_residue_evidence_cluster{args.cluster}.json")
    write_json_strict({**result, "decision": decisions[key], "path": csv_path}, json_path)
    _receipt(args, "E_evidence_merge", {"table": csv_path, "summary": json_path},
             {"cluster": args.cluster, "ref_start": args.ref_start, "ref_end": args.ref_end,
              "control_start": args.control_start, "control_end": args.control_end,
              "decision": decisions[key]},
             extra_inputs={**{f"formal_{s}_{c}": p for (s, c), p in formal_paths.items()},
                           **{f"sensitivity_{s}_{c}": p for (s, c), p in sensitivity_paths.items()}})
    inv = result["invariants"]
    print(f"cluster={args.cluster} status={result['band_status']} "
          f"p_adj={result['p_adjusted']:.4g} "
          f"target={result['n_target_rows']} with_pert={result['n_with_perturbation']} "
          f"invariants ok={inv['ok']} (rows {inv['n_rows_merged']}/{inv['n_rows_original']}, "
          f"lost={inv['n_lost']}, dup={inv['n_duplicate_keys']}) -> {csv_path}")
    return 0


def cmd_figure_null(args) -> int:
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    path = make_null_figure(args.summary, args.draws, args.out)
    print("figure:", path)
    return 0


def cmd_figure_evidence(args) -> int:
    os.makedirs(os.path.dirname(os.path.abspath(args.out)), exist_ok=True)
    path = make_evidence_figure(args.table, args.cluster,
                                (args.band_start, args.band_end), args.out)
    print("figure:", path)
    return 0


def cmd_pack_support(args) -> int:
    os.makedirs(args.out, exist_ok=True)

    def files_in(directory: str) -> list[str]:
        if not directory or not os.path.isdir(directory):
            return []
        return [os.path.join(directory, n) for n in sorted(os.listdir(directory))
                if os.path.isfile(os.path.join(directory, n))]

    groups = {
        "interface": files_in(args.audit_dir),
        "features": files_in(args.feature_dir),
        "perturb": [f for d in (args.perturb_dir or []) for f in files_in(d)],
        "sensitivity": [args.sensitivity] if args.sensitivity else [],
        "evidence": [f for f in (args.evidence or []) if os.path.isfile(f)],
        "figures": [f for f in (args.figure or []) if os.path.isfile(f)],
    }
    result = pack_support(groups, args.out, max_bytes=int(args.max_mb * 1_000_000))
    _receipt(args, "E_support_pack", {"zip": result["zip"]},
             {"n_files": result["n_files"]})
    print(f"files={result['n_files']} zip={result['zip_bytes']:,}B -> {result['zip']}")
    return 0


def cmd_revision_package(args) -> int:
    formal = _load_formal(_parse_keyed(args.formal))
    sens_paths = _parse_keyed(args.sensitivity)
    merge_checks = {int(k): v for k, v in
                    (item.split("=", 1) for item in args.merge_check)}

    result = build_revision_package(
        formal=formal,
        sensitivity_paths=sens_paths,
        merge_check_json=merge_checks,
        out_dir=args.out,
        root=os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
        artifacts={item.split("=", 1)[0]: item.split("=", 1)[1] for item in (args.artifact or [])},
    )
    print(f"zip={result['zip']} recommended={result['recommended_rule']} "
          f"invariants_ok={result['invariants_ok']}")
    for name, statuses in result["replays"].items():
        supports = [k for k, v in statuses.items()
                    if isinstance(v, dict) and v.get("status") == "support"]
        print(f"  {name}: support={supports or 'none'}")
    return 0


def cmd_selfcheck(args) -> int:
    os.makedirs(args.out, exist_ok=True)
    result = run_selfcheck(args.root, args.docs)
    write_json_strict(result, os.path.join(args.out, "E_selfcheck.json"))
    lines = ["# 验收自检", "",
             f"- 通过 {result['n_passed']}/{result['n_checks']}", "",
             "| # | 验收项 | 结果 | 细节 |", "|---|---|---|---|"]
    for c in result["checks"]:
        lines.append(f"| {c['id']} | {c['requirement']} | {'PASS' if c['ok'] else 'FAIL'} | "
                     f"`{json.dumps(c['detail'], ensure_ascii=False)[:160]}` |")
    with open(os.path.join(args.out, "E_selfcheck.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")
    print(f"selfcheck: {result['n_passed']}/{result['n_checks']} passed")
    for c in result["checks"]:
        if not c["ok"]:
            print(f"  FAIL {c['id']}: {c['requirement']} -> {c['detail']}")
    return 0 if result["n_failed"] == 0 else 2


def cmd_region_report(args) -> int:
    os.makedirs(args.out, exist_ok=True)
    formal_paths = _parse_keyed(args.formal)
    sensitivity_paths = _parse_keyed(args.sensitivity)
    sens = _sensitivity_map(sensitivity_paths)
    summary = run_region_report(
        val_scores=args.val_scores, val_groups=args.val_groups,
        disc_scores=args.disc_scores, disc_groups=args.disc_groups,
        c_region_csv=args.c_region, formal_jsons=formal_paths,
        out_dir=args.out, n_draws=args.n_draws, sensitivity=sens,
        min_effect=args.min_effect,
    )
    _receipt(args, "E_region_report", summary["paths"],
             {"n_draws": args.n_draws,
              "formal_status": summary["formal_status"],
              "formal_p_adjusted": summary["formal_p_adjusted"]},
             extra_inputs={"c_region": args.c_region,
                           **{f"formal_{s}_{c}": p for (s, c), p in formal_paths.items()},
                           **{f"sensitivity_{s}_{c}": p for (s, c), p in sensitivity_paths.items()},
                           **{f"validation_scores_{i}": p for i, p in enumerate(args.val_scores, 1)},
                           **{f"discovery_scores_{i}": p for i, p in enumerate(args.disc_scores, 1)}})
    print(f"rows={summary['n_rows']} candidates={summary['n_candidates']} -> {summary['paths']['table']}")
    for k, v in summary["formal_status"].items():
        print(f"  {k}: {v}")
    return 0


# ------------------------------------------------------------------ 真实交付包
def cmd_audit(args) -> int:
    os.makedirs(args.out, exist_ok=True)
    report = run_audit(args.c_package, args.d_package)
    json_path = os.path.join(args.out, "E_real_interface_audit.json")
    md_path = os.path.join(args.out, "E_real_interface_audit.md")
    write_json_strict(report, json_path)
    with open(md_path, "w", encoding="utf-8", newline="\n") as f:
        f.write(to_markdown(report))
    _receipt(args, "E_real_interface_audit", {"report": json_path, "summary": md_path},
             {"c_package": args.c_package, "d_package": args.d_package})
    print(f"verdict={report['verdict']} -> {json_path}")
    return 0 if report["verdict"] == "pass" else 2


def cmd_verify_features(args) -> int:
    os.makedirs(args.out, exist_ok=True)
    report = run_verify(args.package, args.anchors, args.tolerance)
    path = os.path.join(args.out, "E_feature_reproduction.json")
    write_json_strict(report, path)
    _receipt(args, "E_feature_reproduction", {"report": path},
             {"package": args.package, "tolerance": args.tolerance})
    for split, res in report["results"].items():
        print(f"{split}: {res.get('status')} checked={res.get('n_windows_checked')} "
              f"max|diff|={res.get('max_abs_difference'):.3e}"
              if res.get("n_windows_checked") else f"{split}: {res.get('status')}")
    print("verdict:", report["verdict"])
    return 0 if report["verdict"] == "pass" else 2


def cmd_mutate(args) -> int:
    os.makedirs(args.out, exist_ok=True)
    summary = run_scan(
        package=args.d_package, c_package=args.c_package, model_dir=args.model_dir,
        split=args.split, cluster=args.cluster, out_dir=args.out,
        device=args.device, limit=args.limit,
    )
    write_json_strict(summary, os.path.join(args.out, "mutate_summary.json"))
    _receipt(args, f"E_alanine_scan_{args.split}_cluster{args.cluster}",
             summary["paths"], {"split": args.split, "cluster": args.cluster,
                                "device": args.device, "mutation": "single_alanine"})
    print(f"sequences={summary['n_sequences']} residues={summary['n_residue_scores']} "
          f"wt_max_diff={summary['max_abs_wt_vs_archived']:.2e}")
    return 0


def cmd_profile(args) -> int:
    os.makedirs(args.out, exist_ok=True)
    report = run_profile(args.residue_scores, args.out, args.bands)
    write_json_strict(report, os.path.join(args.out, "E_position_profile.json"))
    _receipt(args, "E_position_profile", report["paths"], {"bands": args.bands})
    print(f"global_mean_dz={report['global_mean_dz']:.4f} -> {args.out}")
    return 0


def cmd_fetch_esm(args) -> int:
    manifest = fetch_esm(args.dest, proxy=args.proxy, mirror=args.mirror)
    print("all_verified:", manifest["all_verified"], "->", args.dest)
    return 0 if manifest["all_verified"] else 2


# ------------------------------------------------------------------ parser
def add_common(p: argparse.ArgumentParser) -> None:
    p.add_argument("--out", default="out")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="E: 残基扰动、匹配随机基线与证据表")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("interface-check", help="canonical 表的四向一致性检查")
    p.add_argument("--windows", required=True)
    p.add_argument("--residues", required=True)
    p.add_argument("--scores", required=True)
    p.add_argument("--candidates", required=True)
    add_common(p)
    p.set_defaults(func=cmd_interface)

    p = sub.add_parser("audit", help="C-D 真实交付包的接口审计")
    p.add_argument("--c-package", required=True)
    p.add_argument("--d-package", required=True)
    add_common(p)
    p.set_defaults(func=cmd_audit)

    p = sub.add_parser("verify-features", help="用逐残基嵌入复现冻结窗口特征")
    p.add_argument("--package", required=True)
    p.add_argument("--anchors", default=None)
    p.add_argument("--tolerance", type=float, default=1e-5)
    add_common(p)
    p.set_defaults(func=cmd_verify_features)

    p = sub.add_parser("fetch-esm", help="下载并校验冻结的 ESM-2 权重")
    p.add_argument("--dest", default=".cache/esm2_t12_35M_UR50D")
    p.add_argument("--proxy", default=None, help="例如 http://127.0.0.1:7890")
    p.add_argument("--mirror", action="store_true", help="改用 hf-mirror.com")
    p.set_defaults(func=cmd_fetch_esm)

    p = sub.add_parser("mutate-scan", help="单点丙氨酸扫描，产出 residue_scores")
    p.add_argument("--d-package", required=True)
    p.add_argument("--c-package", required=True)
    p.add_argument("--model-dir", required=True)
    p.add_argument("--split", default="validation", choices=["validation", "discovery"])
    p.add_argument("--cluster", type=int, required=True)
    p.add_argument("--device", default="cuda")
    p.add_argument("--limit", type=int, default=None)
    add_common(p)
    p.set_defaults(func=cmd_mutate)

    p = sub.add_parser("residue-analyze", help="残基级匹配随机基线")
    p.add_argument("--residue-scores", required=True)
    p.add_argument("--groups", required=True)
    p.add_argument("--cluster", type=int, required=True)
    p.add_argument("--ref-start", type=int, required=True)
    p.add_argument("--ref-end", type=int, required=True)
    p.add_argument("--control-start", type=int, default=None)
    p.add_argument("--control-end", type=int, default=None)
    p.add_argument("--n-draws", type=int, default=2000)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--n-strata", type=int, default=3)
    p.add_argument("--min-pool", type=int, default=3, help="每层最小对照数，冻结规格为 3")
    p.add_argument("--save-null", action="store_true", help="另存置换分布 npz，供作图")
    add_common(p)
    p.set_defaults(func=cmd_residue)

    p = sub.add_parser("analyze", help="窗口级匹配随机基线（辅助）")
    p.add_argument("--windows", required=True)
    p.add_argument("--residues", required=True)
    p.add_argument("--scores", required=True)
    p.add_argument("--candidates", required=True)
    p.add_argument("--cluster", type=int, default=None)
    p.add_argument("--split", choices=["discovery", "validation"], default=None)
    p.add_argument("--n-draws", type=int, default=1000)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--n-strata", type=int, default=5)
    p.add_argument("--coverage-floor", type=float, default=0.8)
    p.add_argument("--min-pool", type=int, default=3)
    p.add_argument("--null-mode", choices=["position", "uniform", "global"], default="position")
    add_common(p)
    p.set_defaults(func=cmd_analyze)

    p = sub.add_parser("shift", help="位置敏感性（±n 残基）")
    p.add_argument("--windows", required=True)
    p.add_argument("--scores", required=True)
    p.add_argument("--shift", type=int, required=True)
    add_common(p)
    p.set_defaults(func=cmd_shift)

    p = sub.add_parser("evidence", help="区域级/残基级证据表")
    p.add_argument("--conservation")
    p.add_argument("--mutations")
    p.add_argument("--structure")
    p.add_argument("--perturbation")
    p.add_argument("--contact-cutoff", type=float, default=4.5)
    add_common(p)
    p.set_defaults(func=cmd_evidence)

    p = sub.add_parser("profile", help="逐位点敏感性曲线")
    p.add_argument("--residue-scores", required=True)
    p.add_argument("--bands", default="12-20,18-27")
    add_common(p)
    p.set_defaults(func=cmd_profile)

    p = sub.add_parser("sensitivity", help="窗口宽度/位置平移敏感性矩阵")
    p.add_argument("--variants", required=True, help="mutate-scan 产出的 residue_scores_variants.csv")
    p.add_argument("--groups", required=True)
    p.add_argument("--ref-start", type=int, required=True)
    p.add_argument("--ref-end", type=int, required=True)
    p.add_argument("--control-start", type=int, default=None)
    p.add_argument("--control-end", type=int, default=None)
    p.add_argument("--n-draws", type=int, default=2000)
    p.add_argument("--seed", type=int, default=42)
    p.add_argument("--n-strata", type=int, default=3)
    add_common(p)
    p.set_defaults(func=cmd_sensitivity)

    p = sub.add_parser("merge-evidence", help="把扰动结果并入 C 的残基证据表")
    p.add_argument("--c-evidence", required=True)
    p.add_argument("--residue-scores", required=True)
    p.add_argument("--null-summary", required=True)
    p.add_argument("--cluster", type=int, required=True)
    p.add_argument("--ref-start", type=int, required=True)
    p.add_argument("--ref-end", type=int, required=True)
    p.add_argument("--control-start", type=int, required=True)
    p.add_argument("--control-end", type=int, required=True)
    p.add_argument("--split", default="validation")
    p.add_argument("--formal", nargs="+", required=True, help="形如 validation:3=path")
    p.add_argument("--sensitivity", nargs="*", help="形如 validation:3=path/to/matrix.csv")
    p.add_argument("--min-effect", type=float, default=0.0,
                   help="效应量门槛；规格默认 0，是否设 0.01 待 A 冻结")
    add_common(p)
    p.set_defaults(func=cmd_merge_evidence)

    p = sub.add_parser("figure-null", help="零分布对照图")
    p.add_argument("--summary", required=True)
    p.add_argument("--draws", required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_figure_null)

    p = sub.add_parser("figure-evidence", help="残基证据轨道图")
    p.add_argument("--table", required=True)
    p.add_argument("--cluster", type=int, required=True)
    p.add_argument("--band-start", type=int, required=True)
    p.add_argument("--band-end", type=int, required=True)
    p.add_argument("--out", required=True)
    p.set_defaults(func=cmd_figure_evidence)

    p = sub.add_parser("pack-support", help="整理 support/E 并打 zip")
    p.add_argument("--audit-dir")
    p.add_argument("--feature-dir")
    p.add_argument("--perturb-dir", nargs="*")
    p.add_argument("--sensitivity")
    p.add_argument("--evidence", nargs="*")
    p.add_argument("--figure", nargs="*")
    p.add_argument("--max-mb", type=float, default=1.0, help="单文件大小上限，超出跳过")
    add_common(p)
    p.set_defaults(func=cmd_pack_support)

    p = sub.add_parser("selfcheck", help="按历次验收标准自检一次完整重跑")
    p.add_argument("--root", required=True, help="完整重跑的输出目录")
    p.add_argument("--docs", required=True, help="规格/文档所在目录")
    add_common(p)
    p.set_defaults(func=cmd_selfcheck)

    p = sub.add_parser("revision-package", help="复核反例复跑、效应规则对照与修订包")
    p.add_argument("--formal", nargs="+", required=True)
    p.add_argument("--sensitivity", nargs="+", required=True)
    p.add_argument("--merge-check", nargs="+", required=True, help="形如 3=path/to/merged.json")
    p.add_argument("--artifact", nargs="*", help="形如 detail/foo.csv=path，随修订包提交")
    add_common(p)
    p.set_defaults(func=cmd_revision_package)

    p = sub.add_parser("region-report", help="六区域 × 两队列的区域级证据表与主图")
    p.add_argument("--val-scores", nargs="+", required=True)
    p.add_argument("--val-groups", required=True)
    p.add_argument("--disc-scores", nargs="+", required=True)
    p.add_argument("--disc-groups", required=True)
    p.add_argument("--c-region", required=True)
    p.add_argument("--formal", nargs="*", help="形如 validation:3=path/to/json")
    p.add_argument("--sensitivity", nargs="*", help="形如 validation:3=path/to/matrix.csv")
    p.add_argument("--n-draws", type=int, default=1000)
    p.add_argument("--min-effect", type=float, default=0.0)
    add_common(p)
    p.set_defaults(func=cmd_region_report)

    return parser


def main(argv=None) -> int:
    args = build_parser().parse_args(argv)
    return args.func(args)
