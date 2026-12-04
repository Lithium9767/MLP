"""运行收据与严格 JSON。

技术核验反复指出的问题：交付包里没有可核对的运行出处——没有代码提交 SHA、
没有命令、没有输入输出哈希，NaN 还会写出非法 JSON。本模块把这几件事固定下来。
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import platform
import subprocess
import sys
from datetime import datetime, timezone


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def git_commit(cwd: str = ".") -> str | None:
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=cwd, capture_output=True, text=True, timeout=10, check=False,
        )
    except (OSError, subprocess.SubprocessError):
        return None
    sha = out.stdout.strip()
    return sha if out.returncode == 0 and sha else None


def _clean(obj):
    """递归把 numpy 标量转成 Python 标量，NaN/Inf 转 None。"""
    if isinstance(obj, dict):
        return {str(k): _clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_clean(v) for v in obj]
    if isinstance(obj, (bool, str)) or obj is None:
        return obj
    if hasattr(obj, "item") and not isinstance(obj, (str, bytes)):
        try:
            obj = obj.item()
        except (ValueError, AttributeError):
            pass
    if isinstance(obj, float):
        return obj if math.isfinite(obj) else None
    if isinstance(obj, int):
        return int(obj)
    return obj


def assert_strict_json(obj) -> None:
    """一旦结果里还有 NaN/Inf 就直接失败，避免再次产出非法 JSON。"""
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"结果包含非有限浮点数: {obj}")
    elif isinstance(obj, dict):
        for v in obj.values():
            assert_strict_json(v)
    elif isinstance(obj, (list, tuple)):
        for v in obj:
            assert_strict_json(v)


def write_json_strict(obj, path: str, *, indent: int = 2) -> str:
    clean = _clean(obj)
    assert_strict_json(clean)
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(clean, f, ensure_ascii=False, indent=indent, allow_nan=False)
        f.write("\n")
    return sha256_file(path)


def environment() -> dict:
    import numpy
    import pandas

    return {
        "python": sys.version.split()[0],
        "python_implementation": platform.python_implementation(),
        "platform": platform.platform(),
        "numpy": numpy.__version__,
        "pandas": pandas.__version__,
    }


def build_receipt(
    *,
    stage: str,
    command: str,
    inputs: dict[str, str],
    outputs: dict[str, str] | None = None,
    config: dict | None = None,
    storage_uri: str | None = None,
    note: str | None = None,
    cwd: str = ".",
) -> dict:
    """组装可放入 support/ 的运行收据。

    inputs/outputs 用 {逻辑名: 绝对路径或 URI}，函数会就地补哈希。
    """
    in_records = {}
    for name, path in inputs.items():
        rec = {"path": path}
        if os.path.isfile(path):
            rec["sha256"] = sha256_file(path)
            rec["bytes"] = os.path.getsize(path)
        in_records[name] = rec

    out_records = {}
    for name, path in (outputs or {}).items():
        rec = {"path": path}
        if os.path.isfile(path):
            rec["sha256"] = sha256_file(path)
            rec["bytes"] = os.path.getsize(path)
        out_records[name] = rec

    return _clean(
        {
            "stage": stage,
            "commit": git_commit(cwd),
            "command": command,
            "created_at_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "environment": environment(),
            "config": config or {},
            "inputs": in_records,
            "outputs": out_records,
            "storage_uri": storage_uri,
            "note": note,
        }
    )
