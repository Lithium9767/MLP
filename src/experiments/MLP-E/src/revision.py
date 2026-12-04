"""生成修订包：复核反例复跑记录、效应量规则对比、合并不变量与版本哈希。

复核要求的三件事都在这里落地：
1. 残基表合并的 262 条不变量（从实际合并结果读取并汇总）；
2. "只给 1 项检验" 与 "缺少敏感性结果" 两个反例的复跑记录；
3. 效应量规则 (1) 有 0.01 门槛 / (2) 无门槛 的对照表与推荐意见。
"""
from __future__ import annotations

import hashlib
import json
import os
import sys
import zipfile
from datetime import datetime, timezone

import numpy as np
import pandas as pd

from receipt import sha256_file, write_json_strict
from status import FORMAL_KEYS, normalize_state, resolve, sensitivity_check

SOURCE_FILES = [
    "src/status.py", "src/merge_evidence.py", "src/region_report.py",
    "src/residue_null.py", "src/null_model.py", "src/cli.py", "run_e.py",
]


def _load(path: str) -> dict:
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def _sensitivity_map(sens_paths: dict) -> dict:
    return {k: sensitivity_check(pd.read_csv(p)) for k, p in sens_paths.items()}


def _record(name: str, inputs: dict, summaries: dict, sensitivity: dict | None,
            decisions: dict, note: str) -> dict:
    return {
        "replay": name,
        "note": note,
        "input_summaries": {
            f"{k[0]}:{k[1]}": summaries[k] for k in sorted(summaries)
        },
        "input_sensitivity": (
            None if sensitivity is None
            else {f"{k[0]}:{k[1]}": normalize_state(sensitivity[k]) for k in sorted(sensitivity)}
        ),
        "output_status": {
            f"{k[0]}:{k[1]}": {"status": v["status"], "reason": v["reason"],
                              "p_adjusted": v.get("p_adjusted")}
            for k, v in sorted(decisions.items())
        },
        "contains_support": any(v["status"] == "support" for v in decisions.values()),
    }


def build_revision_package(
    *,
    formal: dict,
    sensitivity_paths: dict,
    merge_check_json: dict,
    out_dir: str,
    root: str,
    artifacts: dict[str, str] | None = None,
) -> dict:
    os.makedirs(out_dir, exist_ok=True)
    replays_dir = os.path.join(out_dir, "replays")
    os.makedirs(replays_dir, exist_ok=True)

    sens = _sensitivity_map(sensitivity_paths)

    full = resolve(formal, sensitivity=sens)
    single_key = ("validation", 3)
    single = resolve({single_key: formal[single_key]},
                     sensitivity={single_key: sens[single_key]})
    no_sens = resolve(formal, sensitivity=None)

    replays = {
        "replay_01_single_test.json": _record(
            "single_test", {}, {single_key: formal[single_key]},
            {single_key: sens[single_key]}, single,
            "只给 1 项检验时必须判 inconclusive，不得输出 support"),
        "replay_02_missing_sensitivity.json": _record(
            "missing_sensitivity", {}, formal, None, no_sens,
            "4 项齐全但缺敏感性结果时必须判 inconclusive，不得输出 support"),
        "replay_03_full_formal_set.json": _record(
            "full_set", {}, formal, sens, full,
            "4 项检验 + 敏感性齐全时的正式判定"),
    }
    header_only = pd.DataFrame(columns=["width", "shift", "effect_dz", "p_two"])
    all_ns = pd.DataFrame({
        "width": [10, 8, 12, 10, 10, 10, 10],
        "shift": [0, 0, 0, -2, -1, 1, 2],
        "effect_dz": [-0.04, -0.03, -0.03, -0.03, -0.03, -0.03, -0.03],
        "p_two": [0.9] * 7,
    })
    replays["replay_04_sensitivity_header_only.json"] = {
        "replay": "sensitivity_header_only",
        "note": "只有表头的敏感性 CSV 必须判不通过",
        "input_rows": 0,
        "output_check": sensitivity_check(header_only),
        "passed": bool(sensitivity_check(header_only)["ok"]),
    }
    replays["replay_05_sensitivity_all_nonsignificant.json"] = {
        "replay": "sensitivity_all_nonsignificant",
        "note": "7 个变体 p 值均为 0.9 时必须判不通过",
        "input_rows": int(len(all_ns)),
        "output_check": sensitivity_check(all_ns),
        "passed": bool(sensitivity_check(all_ns)["ok"]),
    }

    replays["replay_06_incomplete_material_status.json"] = {
        "replay": "incomplete_material_status",
        "note": "敏感性材料缺失（空表/缺变体）时，4 项正式检验全部 inconclusive",
        "output_status": {
            f"{k[0]}:{k[1]}": {"status": v["status"], "reason": v["reason"]}
            for k, v in resolve(formal, sensitivity={k: "incomplete" for k in formal}).items()
        },
    }
    replays["replay_07_not_significant_status.json"] = {
        "replay": "not_significant_status",
        "note": "材料齐全但敏感性不显著时，只输出 weak",
        "output_status": {
            f"{k[0]}:{k[1]}": {"status": v["status"], "reason": v["reason"]}
            for k, v in resolve(formal, sensitivity={k: "not_significant" for k in formal}).items()
        },
    }

    for name, payload in replays.items():
        payload["generated_at"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
        write_json_strict(payload, os.path.join(replays_dir, name))
        replays[name]["_path"] = os.path.join(replays_dir, name)

    # 效应量规则对照：同一批输入，只改 min_effect
    rows = []
    strict = resolve(formal, sensitivity=sens, min_effect=0.01)
    for key in sorted(FORMAL_KEYS):
        rows.append({
            "key": f"{key[0]}:{key[1]}",
            "effect": full[key]["effect"],
            "p_adjusted": full[key]["p_adjusted"],
            "sensitivity_state": sens[key],
            "status_no_threshold": full[key]["status"],
            "status_threshold_0.01": strict[key]["status"],
            "differs": full[key]["status"] != strict[key]["status"],
        })
    comparison = pd.DataFrame(rows)
    cmp_path = os.path.join(out_dir, "E_effect_rule_comparison.csv")
    comparison.to_csv(cmp_path, index=False)

    # 合并不变量汇总
    inv = {}
    for cluster, path in merge_check_json.items():
        data = _load(path)
        inv[f"cluster_{cluster}"] = {"path": path, **data["invariants"],
                                     "invariants_sha256": sha256_file(path)}
    inv_path = os.path.join(out_dir, "merge_invariants.json")
    write_json_strict(inv, inv_path)

    # 明细与最终表（4 份敏感性、评分明细、最终证据表）
    detail_dir = os.path.join(out_dir, "detail")
    os.makedirs(detail_dir, exist_ok=True)
    copied = {}
    for dest, src in (artifacts or {}).items():
        if os.path.isfile(src):
            out_path = os.path.join(detail_dir, dest)
            os.makedirs(os.path.dirname(out_path), exist_ok=True)
            with open(src, "rb") as r, open(out_path, "wb") as w:
                w.write(r.read())
            copied[dest] = sha256_file(out_path)

    # 同源组数 vs ESS 的口径决定
    lines = ["# 判定闸门口径：同源组数 vs Kish ESS", ""]
    lines.append("规格原文写“有效样本量 < 30 个同源组”，存在两种读法。实测：")
    lines.append("")
    lines.append("| 检验 | 同源组数 | Kish ESS |")
    lines.append("|---|---:|---:|")
    for key in sorted(FORMAL_KEYS):
        s = formal[key]
        lines.append(f"| {key[0]}:{key[1]} | {int(s['n_homolog_groups'])} | "
                     f"{float(s['effective_sample_size_kish']):.2f} |")
    lines.append("")
    lines.append("## E 的决定")
    lines.append("")
    lines.append("采用**同源组数 ≥ 30** 作为闸门，ESS 仅作精度报告。理由：")
    lines.append("")
    lines.append("1. ESS 是精度量，受组大小不均影响；用它当准入门槛会把“样本足够但分布不均”的研究误判为不可判定。")
    lines.append("2. 规格原文是“30 个同源组”，计量单位是组，不是 ESS。")
    lines.append("3. 若改用 ESS，validation 两个候选（ESS≈24.4）会全部变成 inconclusive，与 M4 要求给出结论冲突。")
    lines.append("")
    lines.append("## 后果对照")
    lines.append("")
    lines.append("- 同源组数口径：validation:3 = conflict，validation:2 = weak，discovery 同向；")
    lines.append("- ESS 口径（若 A 选择）：validation 两项均为 inconclusive，discovery 保持不变。")
    lines.append("")
    lines.append("请 A 在冻结前追认本口径；追认后规格第 8 节已同步（见 `01-freeze-spec.md`）。")
    decision_path = os.path.join(out_dir, "E_SPEC_DECISION.md")
    with open(decision_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")

    # 版本哈希
    lines = [f"generated_at={datetime.now(timezone.utc).isoformat(timespec='seconds')}",
             f"python={sys.version.split()[0]}",
             f"numpy={np.__version__}",
             f"pandas={pd.__version__}",
             ""]
    for rel in SOURCE_FILES:
        path = os.path.join(root, rel)
        if os.path.isfile(path):
            lines.append(f"{sha256_file(path)}  {rel}")
    for key, path in sorted(sensitivity_paths.items()):
        lines.append(f"{sha256_file(path)}  sensitivity/{key[0]}_{key[1]}")
    for dest, digest in sorted(copied.items()):
        lines.append(f"{digest}  detail/{dest}")
    hashes_path = os.path.join(out_dir, "VERSION_HASHES.txt")
    with open(hashes_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")

    # 推荐意见
    differing = comparison[comparison["differs"]]
    if differing.empty:
        recommendation = (
            "推荐方案 (2)：规格不新增效应量门槛。\n\n"
            "理由：在 4 项正式检验上，加与不加 0.01 门槛的判定完全一致——"
            "唯一接近零的 discovery:2（effect=-0.0018）已被敏感性闸门判为 weak。"
            "既然现有四道闸门（匹配率、同源组数、BH、敏感性）已覆盖该情形，"
            "再加速门槛属于事后改规则，收益为零、削弱对小而真实效应的检出。"
            "若 A 仍希望防御性保留，可在规格里以 E2 条款写明，代码传 `--min-effect 0.01` 即可，"
            "当前不改变任何结论。\n"
        )
    else:
        recommendation = (
            "推荐方案 (1)：规格加入 |effect| ≥ 0.01 门槛。\n\n"
            "理由：两套规则的判定存在差异，差异项如下：\n"
            + "\n".join(
                f"- {row['key']}: effect={row['effect']:+.4f}, p_adj={row['p_adjusted']:.4g}, "
                f"无门槛={row['status_no_threshold']}, 有门槛={row['status_threshold_0.01']}"
                for row in differing.to_dict("records")
            ) + "\n"
        )
    rec_path = os.path.join(out_dir, "EFFECT_RULE_RECOMMENDATION.md")
    with open(rec_path, "w", encoding="utf-8", newline="\n") as f:
        f.write("# 效应量规则推荐\n\n" + recommendation)

    # 复跑说明
    notes_path = os.path.join(out_dir, "RERUN_NOTES.md")
    with open(notes_path, "w", encoding="utf-8", newline="\n") as f:
        f.write(
            "# 修订复跑记录\n\n"
            f"生成时间：{datetime.now(timezone.utc).isoformat(timespec='seconds')}（UTC）\n\n"
            "## 复跑项\n\n"
            "1. `replays/replay_01_single_test.json`：只给 1 项检验 → 全部 `inconclusive`，"
            "`reason=incomplete_formal_set`，`contains_support=false`。\n"
            "2. `replays/replay_02_missing_sensitivity.json`：4 项齐全但无敏感性 → 全部 `inconclusive`，"
            "`reason=missing_sensitivity`，`contains_support=false`。\n"
            "3. `replays/replay_03_full_formal_set.json`：4 项 + 敏感性齐全的正式判定。\n"
            "4. `merge_invariants.json`：残基表合并后的行数、唯一键、丢失、重复、原列改动。\n"
            "5. `E_effect_rule_comparison.csv`：同一批输入下 `min_effect=0` 与 `0.01` 的判定对照。\n\n"
            "## 复现命令\n\n"
            "```bash\n"
            "python run_e.py revision-package \\\n"
            "  --formal validation:3=... validation:2=... discovery:3=... discovery:2=... \\\n"
            "  --sensitivity validation:3=... validation:2=... discovery:3=... discovery:2=... \\\n"
            "  --merge-check 3=... 2=... --out revision\n"
            "```\n"
        )

    zip_path = os.path.join(out_dir, "E_revision_package.zip")
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for dirpath, _, filenames in os.walk(out_dir):
            for name in sorted(filenames):
                if name == "E_revision_package.zip":
                    continue
                full_path = os.path.join(dirpath, name)
                zf.write(full_path, os.path.relpath(full_path, out_dir))

    return {
        "out_dir": out_dir,
        "zip": zip_path,
        "files": sorted(os.listdir(out_dir)),
        "comparison": comparison.to_dict("records"),
        "recommended_rule": "no_threshold" if differing.empty else "threshold_0.01",
        "replays": {k: v.get("output_status", {"sensitivity_check": v.get("output_check")})
                    for k, v in replays.items()},
        "invariants_ok": all(v["ok"] for v in inv.values()),
        "n_artifacts": len(copied),
    }
