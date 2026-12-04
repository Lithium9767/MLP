"""E 侧命令行入口。

    python run_e.py --help

常用子命令：
    audit             C↔D 真实交付包的接口审计
    verify-features   用逐残基嵌入复现冻结窗口特征
    mutate-scan       单点丙氨酸扫描，产出 residue_scores
    residue-analyze   残基级匹配随机基线（主检验）
    analyze           窗口级匹配随机基线（辅助）
    profile           逐位点敏感性曲线
    evidence          区域级/残基级证据表
    fetch-esm         下载并校验冻结的 ESM-2 权重
"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "src"))

try:  # 控制台可能是 GBK；帮助文本含中文时避免 UnicodeEncodeError
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.stderr.reconfigure(encoding="utf-8", errors="replace")
except (AttributeError, ValueError):
    pass

from cli import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
