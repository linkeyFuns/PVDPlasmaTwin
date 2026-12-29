"""CSV/JSON import and export helpers."""

from __future__ import annotations

from dataclasses import is_dataclass, asdict
import json
from pathlib import Path
from typing import Any, IO

import numpy as np
import pandas as pd

from pvdstatelab.data.cases import CHANNEL_INFO, DEFAULT_NOISE
from pvdstatelab.data.protocols import Protocol

OBSERVATION_COLUMNS = [
    "protocol_id",
    "dataset",
    "q_init_sccm",
    "initial_branch",
    "time_s",
    "q_sccm",
    "p_Pa",
    "rel_flux",
    "oes",
]


def to_jsonable(obj: Any) -> Any:
    """Recursively convert numpy/pandas/dataclass objects into JSON-safe values."""
    if obj is None or isinstance(obj, (str, bool, int)):
        return obj
    if isinstance(obj, float):
        return None if not np.isfinite(obj) else float(obj)
    if isinstance(obj, (np.floating,)):
        value = float(obj)
        return None if not np.isfinite(value) else value
    if isinstance(obj, (np.integer,)):
        return int(obj)
    if isinstance(obj, np.bool_):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return [to_jsonable(v) for v in obj.tolist()]
    if isinstance(obj, complex):
        return {"real": float(obj.real), "imag": float(obj.imag)}
    if isinstance(obj, Path):
        return str(obj)
    if is_dataclass(obj):
        return to_jsonable(asdict(obj))
    if isinstance(obj, dict):
        return {str(k): to_jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple, set)):
        return [to_jsonable(v) for v in obj]
    if hasattr(obj, "item"):
        try:
            return to_jsonable(obj.item())
        except Exception:
            pass
    return str(obj)


def save_json(path: str | Path, obj: Any) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(to_jsonable(obj), ensure_ascii=False, indent=2), encoding="utf-8")
    return path


def load_json(path: str | Path) -> Any:
    return json.loads(Path(path).read_text(encoding="utf-8"))


def observation_frame(df: pd.DataFrame) -> pd.DataFrame:
    """Validate and normalize an observation table in the standard wide format."""
    if df is None or len(df) == 0:
        raise ValueError("观测数据为空")
    out = df.copy()
    missing = [col for col in ("protocol_id", "time_s", "q_sccm") if col not in out.columns]
    if missing:
        raise ValueError(f"观测 CSV 缺少必需列: {missing}")
    channels = [ch for ch in CHANNEL_INFO if ch in out.columns]
    if not channels:
        raise ValueError("观测 CSV 至少需要包含 p_Pa、rel_flux、oes 中的一列")
    if "dataset" not in out.columns:
        out["dataset"] = "train"
    out["dataset"] = out["dataset"].fillna("train").astype(str)
    if "initial_branch" not in out.columns:
        out["initial_branch"] = "low_p"
    out["initial_branch"] = out["initial_branch"].fillna("low_p").astype(str)
    out["protocol_id"] = out["protocol_id"].astype(str)
    out["time_s"] = pd.to_numeric(out["time_s"], errors="coerce")
    out["q_sccm"] = pd.to_numeric(out["q_sccm"], errors="coerce")
    if out["time_s"].isna().any() or out["q_sccm"].isna().any():
        raise ValueError("time_s 与 q_sccm 必须是数值")
    if (out["time_s"] < 0).any() or (out["q_sccm"] < 0).any():
        raise ValueError("time_s 与 q_sccm 必须非负")
    for ch in channels:
        out[ch] = pd.to_numeric(out[ch], errors="coerce")

    if "q_init_sccm" not in out.columns:
        out["q_init_sccm"] = np.nan
    out["q_init_sccm"] = pd.to_numeric(out["q_init_sccm"], errors="coerce")

    normalized: list[pd.DataFrame] = []
    for pid, group in out.groupby("protocol_id", sort=False):
        group = group.sort_values("time_s", kind="mergesort").copy()
        if group["time_s"].duplicated().any():
            raise ValueError(
                f"协议 {pid} 内存在重复时间点；阶跃请用 q_init_sccm 表示，时间点须严格递增"
            )
        if group["q_init_sccm"].isna().all():
            group["q_init_sccm"] = float(group["q_sccm"].iloc[0])
        else:
            group["q_init_sccm"] = group["q_init_sccm"].ffill().bfill()
        normalized.append(group)
    out = pd.concat(normalized, ignore_index=True)
    ordered = [c for c in OBSERVATION_COLUMNS if c in out.columns]
    ordered += [c for c in out.columns if c not in ordered]
    return out[ordered]


def protocols_from_observations(
    df: pd.DataFrame,
    *,
    dataset: str | None = None,
) -> list[Protocol]:
    """Rebuild protocol objects from a normalized wide observation table."""
    frame = observation_frame(df)
    if dataset is not None:
        frame = frame[frame["dataset"] == dataset]
    if len(frame) == 0:
        raise ValueError(f"没有 dataset={dataset!r} 的观测数据")
    protocols: list[Protocol] = []
    for pid, group in frame.groupby("protocol_id", sort=False):
        group = group.sort_values("time_s", kind="mergesort")
        protocols.append(
            Protocol(
                name=str(pid),
                time_s=group["time_s"].to_numpy(dtype=float),
                q_sccm=group["q_sccm"].to_numpy(dtype=float),
                initial_q_sccm=float(group["q_init_sccm"].iloc[0]),
                initial_branch=str(group["initial_branch"].iloc[0]),
                dataset=str(group["dataset"].iloc[0]),
                description="从观测表重建的协议",
            )
        )
    return protocols


def load_observations_csv(source: str | Path | IO[str] | IO[bytes]) -> pd.DataFrame:
    return observation_frame(pd.read_csv(source))


def export_observations_csv(df: pd.DataFrame, path: str | Path) -> Path:
    frame = observation_frame(df)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8-sig")
    return path


def export_frame_csv(df: pd.DataFrame, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, index=False, encoding="utf-8-sig")
    return path


def default_noise_json() -> dict[str, dict[str, float]]:
    return {k: dict(v) for k, v in DEFAULT_NOISE.items()}
