"""Flow protocols used by dynamic simulation and inference."""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np

from pvdstatelab.physics.parameters import BergParameters
from pvdstatelab.solver.steady import compute_steady_branch


@dataclass(frozen=True)
class Protocol:
    """A reactive-gas flow program q(t) and its initial equilibration condition.

    time_s must be strictly increasing.  Between sample times the flow is
    linearly interpolated; a step after equilibration is represented by a
    constant flow array with initial_q_sccm set to the pre-step flow.
    """

    name: str
    time_s: np.ndarray
    q_sccm: np.ndarray
    initial_q_sccm: float
    initial_branch: str = "low_p"
    dataset: str = "train"
    description: str = ""

    def __post_init__(self) -> None:
        t = np.asarray(self.time_s, dtype=float)
        q = np.asarray(self.q_sccm, dtype=float)
        if t.ndim != 1 or q.ndim != 1 or t.size != q.size:
            raise ValueError("time_s and q_sccm must be 1-D arrays of equal length")
        if t.size == 0:
            raise ValueError("protocol needs at least one time point")
        if np.any(~np.isfinite(t)) or np.any(~np.isfinite(q)):
            raise ValueError("protocol values must be finite")
        if t[0] < 0.0:
            raise ValueError("time_s must be non-negative")
        if t.size > 1 and np.any(np.diff(t) <= 0.0):
            raise ValueError("time_s must be strictly increasing")
        if np.any(q < 0.0):
            raise ValueError("q_sccm must be >= 0")
        if self.initial_branch not in {"low_p", "high_p", "auto"}:
            raise ValueError("initial_branch must be 'low_p', 'high_p' or 'auto'")
        object.__setattr__(self, "time_s", t)
        object.__setattr__(self, "q_sccm", q)
        object.__setattr__(self, "initial_q_sccm", float(self.initial_q_sccm))

    def q_of_t(self, t):
        return np.interp(t, self.time_s, self.q_sccm)


def constant_protocol(
    name: str,
    q_sccm: float,
    *,
    initial_q_sccm: float | None = None,
    duration_s: float = 10.0,
    n_points: int = 41,
    initial_branch: str = "low_p",
    dataset: str = "train",
    description: str = "",
) -> Protocol:
    """Constant flow after equilibration at initial_q_sccm (step if values differ)."""
    t = np.linspace(0.0, float(duration_s), int(n_points))
    q = np.full_like(t, float(q_sccm))
    q0 = float(q_sccm) if initial_q_sccm is None else float(initial_q_sccm)
    return Protocol(
        name=name,
        time_s=t,
        q_sccm=q,
        initial_q_sccm=q0,
        initial_branch=initial_branch,
        dataset=dataset,
        description=description,
    )


def ramp_protocol(
    name: str,
    q_start_sccm: float,
    q_end_sccm: float,
    *,
    initial_q_sccm: float | None = None,
    duration_s: float = 200.0,
    n_points: int = 121,
    initial_branch: str = "low_p",
    dataset: str = "train",
    description: str = "",
) -> Protocol:
    """Linear flow ramp from q_start to q_end."""
    t = np.linspace(0.0, float(duration_s), int(n_points))
    q = np.linspace(float(q_start_sccm), float(q_end_sccm), int(n_points))
    q0 = float(q_start_sccm) if initial_q_sccm is None else float(initial_q_sccm)
    return Protocol(
        name=name,
        time_s=t,
        q_sccm=q,
        initial_q_sccm=q0,
        initial_branch=initial_branch,
        dataset=dataset,
        description=description,
    )


def build_default_protocols(params: BergParameters) -> tuple[list[Protocol], dict[str, float]]:
    """Build training and held-out validation protocols around the hysteresis region.

    Training: step up, step down, slow ramp up.
    Validation (never used for fitting): step into the hysteresis window from the
    metal side (path-dependent hold) and slow ramp down.
    """
    branch = compute_steady_branch(params)
    m = branch.metrics
    if not m["has_hysteresis"]:
        raise ValueError("Default protocols require a parameter set with hysteresis")
    q_lower_fold = float(m["q_flow_lower_fold_sccm"])
    q_upper_fold = float(m["q_flow_upper_fold_sccm"])
    q_low = 0.35 * q_lower_fold
    q_mid = 0.5 * (q_lower_fold + q_upper_fold)
    q_high = 1.70 * q_upper_fold

    tau_gas = params.chamber_volume_m3 / params.pumping_speed_m3_s
    ramp_duration = max(120.0, 100.0 * tau_gas)
    step_duration = max(25.0, 12.0 * tau_gas)

    train = [
        constant_protocol(
            "train_step_up",
            q_high,
            initial_q_sccm=q_low,
            duration_s=step_duration,
            n_points=61,
            initial_branch="low_p",
            dataset="train",
            description="从金属态平衡出发，流量阶跃至化合物态以上",
        ),
        constant_protocol(
            "train_step_down",
            q_low,
            initial_q_sccm=q_high,
            duration_s=step_duration,
            n_points=61,
            initial_branch="high_p",
            dataset="train",
            description="从化合物态平衡出发，流量阶跃至金属态以下",
        ),
        ramp_protocol(
            "train_ramp_up",
            q_low,
            q_high,
            initial_q_sccm=q_low,
            duration_s=ramp_duration,
            n_points=121,
            initial_branch="low_p",
            dataset="train",
            description="正向慢扫描，穿越金属态→化合物态跃迁",
        ),
    ]
    validation = [
        constant_protocol(
            "val_step_into_window",
            q_mid,
            initial_q_sccm=q_low,
            duration_s=step_duration,
            n_points=61,
            initial_branch="low_p",
            dataset="validation",
            description="从金属态阶跃到迟滞窗口内部，验证路径依赖保持",
        ),
        ramp_protocol(
            "val_ramp_down",
            q_high,
            q_low,
            initial_q_sccm=q_high,
            duration_s=ramp_duration,
            n_points=121,
            initial_branch="high_p",
            dataset="validation",
            description="反向慢扫描，穿越化合物态→金属态跃迁",
        ),
    ]
    info = {
        "q_low_sccm": q_low,
        "q_mid_sccm": q_mid,
        "q_high_sccm": q_high,
        "q_lower_fold_sccm": q_lower_fold,
        "q_upper_fold_sccm": q_upper_fold,
        "ramp_duration_s": ramp_duration,
        "step_duration_s": step_duration,
        "tau_gas_s": tau_gas,
    }
    return train + validation, info
