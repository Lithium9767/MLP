"""把 E 的交付物整理进 `support/E/` 并打 zip。

目录结构固定，便于 A 汇总与答辩机离线取用：
    support/E/{interface,features,perturb,sensitivity,evidence,figures}/
每份 JSON 旁边保留对应收据；没有收据的结果标记为 `no_receipt`。
"""
from __future__ import annotations

import os
import shutil
import zipfile

from receipt import sha256_file

INDEX_HEADER = "# E 交付物索引\n\n本目录由 `run_e.py pack-support` 生成。\n\n"


def _copy(src: str, dst_dir: str) -> dict:
    os.makedirs(dst_dir, exist_ok=True)
    dst = os.path.join(dst_dir, os.path.basename(src))
    shutil.copy2(src, dst)
    return {"path": os.path.relpath(dst, os.path.dirname(dst_dir)),
            "bytes": os.path.getsize(dst), "sha256": sha256_file(dst)}


def pack_support(groups: dict[str, list[str]], out_dir: str, *, max_bytes: int = 1_000_000) -> dict:
    """groups: 子目录名 -> 源文件列表。返回清单与 zip 路径。

    超过 `max_bytes` 的原始结果（如逐位点分数表）跳过，只收汇总与收据，
    避免 support/ 被几 MB 的中间表撑爆。
    """
    root = os.path.join(out_dir, "E")
    if os.path.isdir(root):
        shutil.rmtree(root)
    os.makedirs(root, exist_ok=True)

    manifest: list[dict] = []
    skipped: list[dict] = []
    lines = [INDEX_HEADER]
    for sub, files in sorted(groups.items()):
        if not files:
            continue
        dst_dir = os.path.join(root, sub)
        lines.append(f"## {sub}\n")
        for src in sorted(files):
            if not os.path.isfile(src):
                continue
            size = os.path.getsize(src)
            if size > max_bytes:
                skipped.append({"path": os.path.basename(src), "bytes": size})
                continue
            rec = _copy(src, dst_dir)
            rec["group"] = sub
            manifest.append(rec)
            lines.append(f"- `{os.path.basename(src)}` — {rec['bytes']:,} B — `{rec['sha256'][:16]}…`")
            if "receipt" not in os.path.basename(src).lower():
                sibling = os.path.join(
                    os.path.dirname(src),
                    os.path.basename(src).replace(".json", "_receipt.json")
                    if src.endswith(".json") else "",
                )
                if src.endswith(".json") and not os.path.isfile(sibling):
                    lines.append("  - 无对应收据（no_receipt）")
        lines.append("")

    with open(os.path.join(root, "README.md"), "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines))

    zip_path = os.path.join(out_dir, "E_support.zip")
    with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for dirpath, _, filenames in os.walk(root):
            for name in sorted(filenames):
                full = os.path.join(dirpath, name)
                zf.write(full, os.path.relpath(full, out_dir))

    return {
        "root": root,
        "zip": zip_path,
        "zip_bytes": os.path.getsize(zip_path),
        "n_files": len(manifest),
        "files": manifest,
        "n_skipped": len(skipped),
        "skipped": skipped,
    }
