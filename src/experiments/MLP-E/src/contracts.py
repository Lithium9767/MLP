"""输入契约、列名与常量。

所有 E 侧脚本只通过本模块访问字段名和常量，上游改名时应当在这里失败，
而不是在 5 万行窗口里静默算错。
"""
from __future__ import annotations

from dataclasses import dataclass

import pandas as pd

# ---- 与上游冻结事实绑定的常量 -------------------------------------------
WINDOW_LEN_AA = 10          # 谱聚类核心窗口长度
START_STEP_AA = 5           # D 的观测窗口起点步长；随机对照必须落在同一网格
EMBED_DIM = 480             # ESM-2 窗口表示维度
HMM_LEN = 39                # PF00741 HMM 长度（证据脚手架 1..39）
SPLITS = ("discovery", "validation")

# ---- 表契约 ---------------------------------------------------------------
WINDOW_COLS = [
    "sequence_id", "homolog_group", "split",
    "start", "end", "window_len", "window_id",
    "cluster", "mapping_coverage", "accepted",
]
RESIDUE_COLS = [
    "sequence_id", "res_index", "aa", "hmm_pos", "ref_pos", "mapped",
]
CANDIDATE_COLS = [
    "cluster", "region_name", "hmm_start", "hmm_end",
    "ref_start", "ref_end", "definition_sha",
]
SCORE_COLS = ["sequence_id", "start", "window_len", "dz"]

# 候选定义（来自 C 的 c_region_coordinate_evidence.csv 与归档六簇标签）
# 真实谱聚类归档簇号：3 = α1 core，2 = α1–β1 transition。
# 7R1C 区间取 C 报告的 band；观测窗口因 10 aa 宽度会向两侧延伸。
# 注意：HMM 区间留空。上一轮技术核验里的 16–39 / 14–39 属于 HDBSCAN 时代的编号，
# 与现有谱聚类簇号不可混用；现行评估一律以 7R1C band 为准。
DEFAULT_CANDIDATES = {
    3: dict(region_name="alpha1_core", hmm_start=None, hmm_end=None, ref_start=12, ref_end=20),
    2: dict(region_name="alpha1_beta1_transition", hmm_start=None, hmm_end=None, ref_start=18, ref_end=27),
}
FORMAL_BANDS = {
    cluster: (candidate["ref_start"], candidate["ref_end"])
    for cluster, candidate in sorted(DEFAULT_CANDIDATES.items())
}
CONTROL_BAND = (
    min(start for start, _ in FORMAL_BANDS.values()),
    max(end for _, end in FORMAL_BANDS.values()),
)


class ContractError(ValueError):
    """输入表不满足契约时抛出，附带可读的字段级说明。"""


def missing_columns(df: pd.DataFrame, required: list[str], name: str) -> list[str]:
    return [c for c in required if c not in df.columns]


def require_columns(df: pd.DataFrame, required: list[str], name: str) -> None:
    miss = missing_columns(df, required, name)
    if miss:
        raise ContractError(f"{name} 缺少列: {', '.join(miss)}; 实际列: {list(df.columns)}")


@dataclass
class InputBundle:
    """一次分析所需的全部输入，路径与哈希由 receipt 记录。"""

    windows: pd.DataFrame
    residues: pd.DataFrame
    scores: pd.DataFrame
    candidates: pd.DataFrame
    paths: dict[str, str]

    def validate(self) -> None:
        require_columns(self.windows, WINDOW_COLS, "windows")
        require_columns(self.residues, RESIDUE_COLS, "residues")
        require_columns(self.scores, SCORE_COLS, "scores")
        require_columns(self.candidates, CANDIDATE_COLS, "candidates")

        for col in ("start", "end", "window_len", "cluster", "mapping_coverage"):
            if not pd.api.types.is_numeric_dtype(self.windows[col]):
                raise ContractError(f"windows.{col} 必须是数值列")
        if not pd.api.types.is_numeric_dtype(self.residues["res_index"]):
            raise ContractError("residues.res_index 必须是数值列")

        bad_split = set(self.windows["split"].unique()) - set(SPLITS)
        if bad_split:
            raise ContractError(f"windows.split 出现未知取值: {bad_split}")

        # 观测窗口必须落在 5 aa 网格上，否则随机对照的匹配前提不成立
        off_grid = self.windows[(self.windows["start"] - 1) % START_STEP_AA != 0]
        if len(off_grid):
            raise ContractError(
                f"{len(off_grid)} 个观测窗口起点不在 {START_STEP_AA} aa 网格上，"
                "请先与 D 核对 start 的基准（1-based 与网格偏移）"
            )

        if (self.windows["window_len"] != WINDOW_LEN_AA).any():
            raise ContractError("存在非 10 aa 窗口，窗口长度从窗口表或配置读取，勿隐式混用")

        # 同源组不得跨集合：泄漏检查的最低要求
        cross = self.windows.groupby("homolog_group")["split"].nunique()
        leaked = cross[cross > 1]
        if len(leaked):
            raise ContractError(f"{len(leaked)} 个同源组跨 discovery/validation: {list(leaked.index)[:5]}")

    def candidate_for(self, cluster: int) -> dict:
        row = self.candidates[self.candidates["cluster"] == cluster]
        if row.empty:
            raise ContractError(f"cluster {cluster} 没有候选定义")
        return row.iloc[0].to_dict()
