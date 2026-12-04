"""薄包装：`python scripts/e_position_profile.py ...` == `run_e.py profile ...`。"""
from __future__ import annotations

import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "src"))

from cli import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main(["profile", *sys.argv[1:]]))
