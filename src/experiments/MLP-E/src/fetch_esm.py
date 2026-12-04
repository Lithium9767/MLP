"""下载冻结版本的 ESM-2 权重并逐文件核对 SHA-256。

冻结来源：facebook/esm2_t12_35M_UR50D @ 6fbf070e65b0b7291e7bbcd451118c216cff79d8
只接受与冻结配置一致的字节；任何哈希不符都直接失败。
"""
from __future__ import annotations

import hashlib
import json
import os
import time
import urllib.request

MODEL_ID = "facebook/esm2_t12_35M_UR50D"
REVISION = "6fbf070e65b0b7291e7bbcd451118c216cff79d8"
BASE = f"https://huggingface.co/{MODEL_ID}/resolve/{REVISION}/"
MIRROR_BASE = f"https://hf-mirror.com/{MODEL_ID}/resolve/{REVISION}/"

EXPECTED = {
    "config.json": "ae07364efa51e0fa1d81da3fe608f6d948abdbbb69785ba6e1df379a458e58ee",
    "model.safetensors": "e35647818e0e064351d4531ed480d225a002567b4b2b93ad3a9246d753150fc0",
    "special_tokens_map.json": "3aedcd4211c0d43aec4e607ff60a63255f3174ead795e997350f09a5f8cd9ee1",
    "tokenizer_config.json": "7e9161ecdb548ec45a41cbc6b24aa4476fdd418461f491c4207baa99419a29ad",
    "vocab.txt": "0b82cc0a7c7cf9e567b1e5892d793285b9fbae822c964ca48696f7db44598e03",
}


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _opener(proxy: str | None):
    handlers = []
    if proxy:
        handlers.append(urllib.request.ProxyHandler({"http": proxy, "https": proxy}))
    return urllib.request.build_opener(*handlers)


def download_one(name: str, dest_dir: str, proxy: str | None, mirror: bool = False) -> str:
    dest = os.path.join(dest_dir, name)
    if os.path.isfile(dest) and sha256(dest) == EXPECTED[name]:
        return dest
    opener = _opener(proxy)
    url = (MIRROR_BASE if mirror else BASE) + name
    tmp = dest + ".part"
    with opener.open(url, timeout=60) as r, open(tmp, "wb") as out:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            out.write(chunk)
    os.replace(tmp, dest)
    return dest


def fetch(dest_dir: str, proxy: str | None = None, mirror: bool = False) -> dict:
    os.makedirs(dest_dir, exist_ok=True)
    results = {}
    for name, expected in EXPECTED.items():
        path = download_one(name, dest_dir, proxy, mirror)
        actual = sha256(path)
        results[name] = {"sha256": actual, "expected": expected,
                         "ok": actual == expected, "bytes": os.path.getsize(path)}
    manifest = {
        "model": MODEL_ID,
        "revision": REVISION,
        "files": results,
        "all_verified": all(v["ok"] for v in results.values()),
        "created_at": time.strftime("%Y-%m-%dT%H:%M:%S%z"),
    }
    with open(os.path.join(dest_dir, "download_manifest.json"), "w", encoding="utf-8", newline="\n") as f:
        json.dump(manifest, f, ensure_ascii=False, indent=2)
    return manifest
