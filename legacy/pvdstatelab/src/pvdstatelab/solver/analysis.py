"""Hysteresis scans, solver sensitivity and parameter-influence analysis."""

from __future__ import annotations

from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd

from pvdstatelab.data.protocols import Protocol, ramp_protocol
from pvdstatelab.physics.parameters import PARAMETER_METADATA, BergParameters
from pvdstatelab.solver.dynamic import DEFAULT_ATOL, SimulationResult, simulate_protocol
from pvdstatelab.solver.steady import (
    SteadyBranch,
    compute_steady_branch,
    find_steady_states,
)

UI_UNIT_TO_SI: dict[str, float] = {
    "L/s": 1.0e-3,
    "L": 1.0e-3,
    "cm^2": 1.0e-4,
    "mA/cm^2": 10.0,
    "g/mol": 1.0e-3,
    "K": 1.0,
    "1": 1.0,
    "atoms/ion": 1.0,
    "formula units/ion": 1.0,
    "1e19 m^-2": 1.0e19,
}


def parameter_to_ui(field: str, si_value: float) -> float:
    unit = PARAMETER_METADATA[field]["ui_unit"]
    return float(si_value) / UI_UNIT_TO_SI[unit]


def parameter_from_ui(field: str, ui_value: float) -> float:
    unit = PARAMETER_METADATA[field]["ui_unit"]
    return float(ui_value) * UI_UNIT_TO_SI[unit]


def run_bidirectional_scan(
    params: BergParameters,
    q_low_sccm: float,
    q_high_sccm: float,
    *,
    duration_s: float = 200.0,
    n_points: int = 201,
    method: str = "LSODA",
    rtol: float = 1.0e-8,
    atol=DEFAULT_ATOL,
    max_step: float = np.inf,
    compute_budget: bool = False,
) -> dict[str, Any]:
    """Forward (metal->compound) and reverse (compound->metal) linear flow scans."""
    if not 0.0 <= q_low_sccm < q_high_sccm:
        raise ValueError("require 0 <= q_low_sccm < q_high_sccm")
    forward_protocol = ramp_protocol(
        "forward_scan",
        q_low_sccm,
        q_high_sccm,
        initial_q_sccm=q_low_sccm,
        duration_s=duration_s,
        n_points=n_points,
        initial_branch="low_p",
        description="正向扫描：从低流量金属态平衡出发",
    )
    reverse_protocol = ramp_protocol(
        "reverse_scan",
        q_high_sccm,
        q_low_sccm,
        initial_q_sccm=q_high_sccm,
        duration_s=duration_s,
        n_points=n_points,
        initial_branch="high_p",
        description="反向扫描：从高流量化合物态平衡出发",
    )
    forward = simulate_protocol(
        params,
        forward_protocol,
        method=method,
        rtol=rtol,
        atol=atol,
        max_step=max_step,
        compute_budget=compute_budget,
    )
    reverse = simulate_protocol(
        params,
        reverse_protocol,
        method=method,
        rtol=rtol,
        atol=atol,
        max_step=max_step,
        compute_budget=compute_budget,
    )
    return {
        "forward": forward,
        "reverse": reverse,
        "q_low_sccm": float(q_low_sccm),
        "q_high_sccm": float(q_high_sccm),
        "duration_s": float(duration_s),
        "n_points": int(n_points),
    }


def _jump_metrics(sim: SimulationResult, direction: int) -> dict[str, float | None]:
    theta = sim.theta_target
    t = sim.time_s
    if theta.size < 3 or t[-1] <= t[0]:
        return {
            "jump_time_s": None,
            "jump_flow_sccm": None,
            "jump_p_Pa": None,
            "theta_before": None,
            "theta_after": None,
            "rel_flux_before": None,
            "rel_flux_after": None,
            "max_coverage_rate_per_s": None,
        }
    rate = np.gradient(theta, t)
    score = direction * rate
    idx = int(np.argmax(score))
    peak = float(score[idx])
    left = idx
    right = idx
    if peak > 0.0:
        keep = 0.10 * peak
        while left > 0 and score[left - 1] > keep:
            left -= 1
        while right < theta.size - 1 and score[right + 1] > keep:
            right += 1
    lo = max(0, left - 1)
    hi = min(theta.size - 1, right + 1)
    return {
        "jump_time_s": float(t[idx]),
        "jump_flow_sccm": float(sim.q_sccm[idx]),
        "jump_p_Pa": float(sim.p_Pa[idx]),
        "transition_onset_flow_sccm": float(sim.q_sccm[left]),
        "transition_end_flow_sccm": float(sim.q_sccm[right]),
        "theta_before": float(theta[lo]),
        "theta_after": float(theta[hi]),
        "rel_flux_before": float(sim.derived["relative_deposition_flux"][lo]),
        "rel_flux_after": float(sim.derived["relative_deposition_flux"][hi]),
        "max_coverage_rate_per_s": float(rate[idx]),
    }


def analyze_scan(scan: Mapping[str, Any], branch: SteadyBranch) -> dict[str, Any]:
    """Compare dynamic jump locations with mathematical steady-branch folds."""
    forward = scan["forward"]
    reverse = scan["reverse"]
    fwd = _jump_metrics(forward, +1)
    rev = _jump_metrics(reverse, -1)
    m = branch.metrics
    static_upper = m.get("q_flow_upper_fold_sccm")
    static_lower = m.get("q_flow_lower_fold_sccm")
    static_width = float(m.get("hysteresis_width_sccm", 0.0) or 0.0)
    dynamic_width = None
    if fwd["jump_flow_sccm"] is not None and rev["jump_flow_sccm"] is not None:
        dynamic_width = float(fwd["jump_flow_sccm"] - rev["jump_flow_sccm"])
    forward_lag = (
        float(fwd["jump_flow_sccm"] - static_upper)
        if fwd["jump_flow_sccm"] is not None and static_upper is not None
        else None
    )
    reverse_lag = (
        float(rev["jump_flow_sccm"] - static_lower)
        if rev["jump_flow_sccm"] is not None and static_lower is not None
        else None
    )
    metrics: dict[str, Any] = {
        "forward": fwd,
        "reverse": rev,
        "static_q_upper_fold_sccm": static_upper,
        "static_q_lower_fold_sccm": static_lower,
        "static_hysteresis_width_sccm": static_width,
        "dynamic_hysteresis_width_sccm": dynamic_width,
        "forward_finite_rate_lag_sccm": forward_lag,
        "reverse_finite_rate_lag_sccm": reverse_lag,
        "ramp_duration_s": scan["duration_s"],
        "ramp_rate_sccm_per_s": float(
            (scan["q_high_sccm"] - scan["q_low_sccm"]) / max(scan["duration_s"], 1.0e-12)
        ),
    }
    if dynamic_width is not None and static_width > 0.0:
        metrics["width_ratio_dynamic_over_static"] = float(dynamic_width / static_width)
    else:
        metrics["width_ratio_dynamic_over_static"] = None
    return metrics


def run_scan_rate_study(
    params: BergParameters,
    branch: SteadyBranch,
    q_low_sccm: float,
    q_high_sccm: float,
    *,
    base_duration_s: float = 200.0,
    n_points: int = 401,
    durations: Sequence[float] | None = None,
    method: str = "LSODA",
    rtol: float = 1.0e-8,
    atol=DEFAULT_ATOL,
    max_step: float = np.inf,
) -> pd.DataFrame:
    """Run forward/reverse scans for several durations and record dynamic jumps."""
    if durations is None:
        durations = [
            max(10.0, 0.25 * base_duration_s),
            max(15.0, 0.5 * base_duration_s),
            float(base_duration_s),
            2.0 * base_duration_s,
        ]
    rows: list[dict[str, Any]] = []
    for duration in sorted(set(float(d) for d in durations)):
        scan = run_bidirectional_scan(
            params,
            q_low_sccm,
            q_high_sccm,
            duration_s=duration,
            n_points=n_points,
            method=method,
            rtol=rtol,
            atol=atol,
            max_step=max_step,
        )
        analysis = analyze_scan(scan, branch)
        rows.append(
            {
                "duration_s": duration,
                "ramp_rate_sccm_per_s": analysis["ramp_rate_sccm_per_s"],
                "forward_jump_sccm": analysis["forward"]["jump_flow_sccm"],
                "reverse_jump_sccm": analysis["reverse"]["jump_flow_sccm"],
                "forward_jump_time_s": analysis["forward"]["jump_time_s"],
                "reverse_jump_time_s": analysis["reverse"]["jump_time_s"],
                "forward_theta_before": analysis["forward"]["theta_before"],
                "forward_theta_after": analysis["forward"]["theta_after"],
                "reverse_theta_before": analysis["reverse"]["theta_before"],
                "reverse_theta_after": analysis["reverse"]["theta_after"],
                "static_q_upper_fold_sccm": analysis["static_q_upper_fold_sccm"],
                "static_q_lower_fold_sccm": analysis["static_q_lower_fold_sccm"],
                "forward_finite_rate_lag_sccm": analysis["forward_finite_rate_lag_sccm"],
                "reverse_finite_rate_lag_sccm": analysis["reverse_finite_rate_lag_sccm"],
                "dynamic_hysteresis_width_sccm": analysis["dynamic_hysteresis_width_sccm"],
                "static_hysteresis_width_sccm": analysis["static_hysteresis_width_sccm"],
            }
        )
    return pd.DataFrame(rows)


def scans_to_frame(scan: Mapping[str, Any]) -> pd.DataFrame:
    frames = []
    for key, label in (("forward", "forward_scan"), ("reverse", "reverse_scan")):
        df = scan[key].to_frame()
        df["scan_direction"] = label
        frames.append(df)
    return pd.concat(frames, ignore_index=True)


def steady_consistency_for_simulation(params: BergParameters, sim: SimulationResult) -> dict[str, float | None]:
    """Compare the final state of a simulation with the nearest steady state at q_final."""
    q_final = float(sim.q_sccm[-1])
    if q_final <= 0.0:
        return {
            "steady_p_error_Pa": None,
            "steady_theta_target_error": None,
            "steady_theta_collector_error": None,
            "steady_relative_flux_error": None,
            "final_q_sccm": q_final,
        }
    states = find_steady_states(params, q_final)
    final = np.array([sim.p_Pa[-1], sim.theta_target[-1], sim.theta_collector[-1]])
    best = None
    best_dist = np.inf
    for state in states:
        vec = np.array([state.p_Pa, state.theta_target, state.theta_collector])
        scale = np.array([max(state.p_Pa, 1.0e-8), 1.0, 1.0])
        dist = float(np.linalg.norm((final - vec) / scale))
        if dist < best_dist:
            best_dist = dist
            best = state
    rel_flux_final = float(sim.derived["relative_deposition_flux"][-1])
    return {
        "steady_p_error_Pa": float(abs(final[0] - best.p_Pa)),
        "steady_theta_target_error": float(abs(final[1] - best.theta_target)),
        "steady_theta_collector_error": float(abs(final[2] - best.theta_collector)),
        "steady_relative_flux_error": float(abs(rel_flux_final - best.relative_deposition_flux)),
        "final_q_sccm": q_final,
        "nearest_steady_p_Pa": float(best.p_Pa),
        "nearest_steady_stable": bool(best.stable),
    }


def solver_sensitivity_study(
    params: BergParameters,
    protocol: Protocol,
    *,
    reference_kwargs: Mapping[str, Any] | None = None,
    variants: Sequence[Mapping[str, Any]] | None = None,
) -> pd.DataFrame:
    """Compare solver/tolerance/max-step variants against a tight reference."""
    ref_kwargs = {
        "method": "Radau",
        "rtol": 1.0e-10,
        "atol": (1.0e-12, 1.0e-13, 1.0e-13),
        "max_step": 0.25,
    }
    if reference_kwargs:
        ref_kwargs.update(reference_kwargs)
    ref = simulate_protocol(params, protocol, **ref_kwargs)
    if variants is None:
        variants = [
            {"label": "LSODA tol 1e-6", "method": "LSODA", "rtol": 1.0e-6},
            {"label": "LSODA tol 1e-8", "method": "LSODA", "rtol": 1.0e-8},
            {"label": "LSODA tol 1e-10", "method": "LSODA", "rtol": 1.0e-10},
            {"label": "Radau tol 1e-6", "method": "Radau", "rtol": 1.0e-6},
            {"label": "Radau tol 1e-8", "method": "Radau", "rtol": 1.0e-8},
            {"label": "BDF tol 1e-8", "method": "BDF", "rtol": 1.0e-8},
            {"label": "LSODA max_step=2 s", "method": "LSODA", "rtol": 1.0e-8, "max_step": 2.0},
            {"label": "LSODA max_step=0.5 s", "method": "LSODA", "rtol": 1.0e-8, "max_step": 0.5},
            {"label": "Radau tol 1e-8 max_step=0.5 s", "method": "Radau", "rtol": 1.0e-8, "max_step": 0.5},
        ]
    rows: list[dict[str, Any]] = []
    for variant in variants:
        v = dict(variant)
        label = v.pop("label", "")
        v.setdefault("rtol", 1.0e-8)
        v.setdefault("atol", DEFAULT_ATOL)
        sim = simulate_protocol(params, protocol, **v)
        rows.append(
            {
                "variant": label,
                "method": sim.method,
                "rtol": sim.rtol,
                "atol_p": float(sim.atol[0]),
                "max_step": sim.max_step,
                "nfev": sim.nfev,
                "max_abs_p_error_Pa": float(np.max(np.abs(sim.p_Pa - ref.p_Pa))),
                "max_abs_theta_t_error": float(np.max(np.abs(sim.theta_target - ref.theta_target))),
                "max_abs_theta_s_error": float(np.max(np.abs(sim.theta_collector - ref.theta_collector))),
                "max_abs_rel_flux_error": float(
                    np.max(
                        np.abs(
                            sim.derived["relative_deposition_flux"]
                            - ref.derived["relative_deposition_flux"]
                        )
                    )
                ),
                "final_p_error_Pa": float(abs(sim.p_Pa[-1] - ref.p_Pa[-1])),
                "final_theta_t_error": float(abs(sim.theta_target[-1] - ref.theta_target[-1])),
            }
        )
    return pd.DataFrame(rows)


def default_sweep_values(params: BergParameters, field: str, n_points: int = 15) -> np.ndarray:
    """UI-unit sweep values centered on the base case."""
    base_ui = parameter_to_ui(field, getattr(params, field))
    if field in {"alpha_target", "alpha_collector"}:
        lo = max(0.01, 0.3 * base_ui)
        hi = min(1.0, 2.2 * base_ui)
    elif field == "ion_current_density_A_m2":
        lo = 0.35 * base_ui
        hi = 2.0 * base_ui
    elif field in {"pumping_speed_m3_s", "collector_area_m2"}:
        lo = 0.3 * base_ui
        hi = 2.2 * base_ui
    else:
        lo = 0.4 * base_ui
        hi = 2.0 * base_ui
    return np.linspace(lo, hi, int(n_points))


def sweep_hysteresis_parameter(
    params: BergParameters,
    field: str,
    ui_values: Sequence[float] | None = None,
    *,
    n_points: int = 15,
) -> pd.DataFrame:
    """Sweep one parameter (in UI units) and record fold flows and hysteresis width."""
    if field not in PARAMETER_METADATA:
        raise ValueError(f"未知参数: {field!r}")
    values = (
        np.asarray(ui_values, dtype=float)
        if ui_values is not None
        else default_sweep_values(params, field, n_points)
    )
    rows: list[dict[str, Any]] = []
    for ui_value in values:
        si_value = parameter_from_ui(field, float(ui_value))
        candidate = params.with_updates(**{field: si_value})
        branch = compute_steady_branch(candidate)
        m = branch.metrics
        rows.append(
            {
                "parameter": field,
                "ui_value": float(ui_value),
                "ui_unit": PARAMETER_METADATA[field]["ui_unit"],
                "si_value": float(si_value),
                "has_hysteresis": bool(m["has_hysteresis"]),
                "q_lower_fold_sccm": m["q_flow_lower_fold_sccm"],
                "q_upper_fold_sccm": m["q_flow_upper_fold_sccm"],
                "hysteresis_width_sccm": m["hysteresis_width_sccm"],
                "forward_jump_p_Pa": m["forward_jump_p_Pa"],
                "reverse_jump_p_Pa": m["reverse_jump_p_Pa"],
                "forward_jump_theta_target": m["forward_jump_theta_target"],
                "reverse_jump_theta_target": m["reverse_jump_theta_target"],
            }
        )
    return pd.DataFrame(rows)
