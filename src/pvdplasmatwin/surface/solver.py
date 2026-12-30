"""Steady-branch, fold, dynamic and scan solvers for the Berg surface model."""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

from pvdplasmatwin.surface.berg import (
    classify_mode,
    derived_outputs,
    extended_berg_jacobian,
    extended_berg_rhs,
    berg_jacobian,
    make_extended_jacobian,
    make_extended_rhs,
    make_jacobian,
    make_rhs,
    reactive_budget_from_extended,
    surface_feedback_descriptors,
)
from pvdplasmatwin.surface.parameters import KB, SCCM_TO_PA_M3_S, BergParameters
from pvdplasmatwin.surface.protocols import Protocol, ramp_protocol

DEFAULT_ATOL = (1.0e-11, 1.0e-12, 1.0e-12)


@dataclass
class SteadyState:
    p_Pa: float
    theta_target: float
    theta_collector: float
    q_sccm: float
    relative_deposition_flux: float
    stable: bool
    eigenvalues: np.ndarray
    max_real_eigenvalue: float
    mode: str
    metal_yield_factor: float = 1.0

    def to_row(self) -> dict[str, float | str | bool]:
        return {
            "p_Pa": self.p_Pa,
            "theta_target": self.theta_target,
            "theta_collector": self.theta_collector,
            "q_sccm": self.q_sccm,
            "relative_deposition_flux": self.relative_deposition_flux,
            "metal_yield_factor": self.metal_yield_factor,
            "stable": self.stable,
            "max_real_eigenvalue": self.max_real_eigenvalue,
            "mode": self.mode,
            "mode_zh": {"metal": "金属态", "transition": "过渡态", "compound": "化合物态"}[self.mode],
        }

    def feedback(self, params: BergParameters, *, compound_to_metal_see_ratio: float = 0.7) -> dict[str, float]:
        return surface_feedback_descriptors(
            params,
            self.p_Pa,
            self.theta_target,
            self.theta_collector,
            compound_to_metal_see_ratio=compound_to_metal_see_ratio,
        )


@dataclass
class SteadyBranch:
    p_Pa: np.ndarray
    q_sccm: np.ndarray
    theta_target: np.ndarray
    theta_collector: np.ndarray
    relative_deposition_flux: np.ndarray
    max_real_eigenvalue: np.ndarray
    stable: np.ndarray
    folds: dict[str, dict[str, float | str]] = field(default_factory=dict)
    metrics: dict[str, float | bool | None] = field(default_factory=dict)


def _steady_coverages(params: BergParameters, p_pa):
    p = np.asarray(p_pa, dtype=float)
    kappa_eff = params.effective_flux_coefficient_m2_s_pa
    gamma = kappa_eff * p
    phi = params.ion_flux_m2_s
    r_area = params.target_area_m2 / params.collector_area_m2
    z = params.stoichiometry_z
    t_num = (2.0 / z) * params.alpha_target * gamma
    t_den = t_num + phi * params.yield_compound
    theta_t = np.where(t_den > 0.0, t_num / np.where(t_den > 0.0, t_den, 1.0), 0.0)
    f_comp = r_area * phi * params.yield_compound * theta_t
    f_metal = r_area * phi * params.yield_metal * (1.0 - theta_t)
    s_num = (2.0 / z) * params.alpha_collector * gamma + f_comp
    s_den = s_num + f_metal
    theta_s = np.where(s_den > 0.0, s_num / np.where(s_den > 0.0, s_den, 1.0), 0.0)
    return theta_t, theta_s, gamma


def steady_state_from_p(params: BergParameters, p_pa: float, q_sccm: float | None = None) -> SteadyState:
    """Closed-form steady state at a prescribed reactive-gas pressure."""
    p = float(p_pa)
    if p < 0.0:
        raise ValueError("pressure must be non-negative")
    theta_t, theta_s, _ = _steady_coverages(params, p)
    tt = float(theta_t)
    ts = float(theta_s)
    kappa_eff = params.effective_flux_coefficient_m2_s_pa
    gamma = kappa_eff * p
    q_pa = params.pumping_speed_m3_s * p + KB * params.gas_temperature_K * gamma * (
        params.alpha_target * params.target_area_m2 * (1.0 - tt)
        + params.alpha_collector * params.collector_area_m2 * (1.0 - ts)
    )
    q_value = float(q_pa / SCCM_TO_PA_M3_S) if q_sccm is None else float(q_sccm)
    out = derived_outputs(params, p, tt, ts)
    eig = np.linalg.eigvals(berg_jacobian(0.0, [p, tt, ts], params, q_value))
    max_real = float(np.max(eig.real))
    return SteadyState(
        p_Pa=p,
        theta_target=tt,
        theta_collector=ts,
        q_sccm=float(q_pa / SCCM_TO_PA_M3_S),
        relative_deposition_flux=float(out["relative_deposition_flux"]),
        stable=bool(max_real < 0.0),
        eigenvalues=eig,
        max_real_eigenvalue=max_real,
        mode=classify_mode(tt),
        metal_yield_factor=float(out["target_effective_metal_yield_factor"]),
    )


def steady_q_of_p_sccm(params: BergParameters, p_pa):
    """Steady reactive-gas flow required at pressure p (S-shaped curve)."""
    p = np.asarray(p_pa, dtype=float)
    theta_t, theta_s, gamma = _steady_coverages(params, p)
    q_pa = params.pumping_speed_m3_s * p + KB * params.gas_temperature_K * gamma * (
        params.alpha_target * params.target_area_m2 * (1.0 - theta_t)
        + params.alpha_collector * params.collector_area_m2 * (1.0 - theta_s)
    )
    return q_pa / SCCM_TO_PA_M3_S


def compute_steady_branch(
    params: BergParameters,
    p_min_Pa: float = 1.0e-7,
    p_max_Pa: float = 1.0e2,
    n_points: int = 1600,
) -> SteadyBranch:
    """Parametric steady branch Q(p) with stability and saddle-node folds."""
    if p_min_Pa <= 0.0 or p_max_Pa <= p_min_Pa:
        raise ValueError("require 0 < p_min_Pa < p_max_Pa")
    p = np.geomspace(p_min_Pa, p_max_Pa, int(n_points))
    q = steady_q_of_p_sccm(params, p)
    theta_t, theta_s, gamma = _steady_coverages(params, p)
    kappa_eff = params.effective_flux_coefficient_m2_s_pa
    phi = params.ion_flux_m2_s
    r_area = params.target_area_m2 / params.collector_area_m2
    z = params.stoichiometry_z
    out = derived_outputs(params, p, theta_t, theta_s)
    rel_flux = out["relative_deposition_flux"]

    n = p.size
    jac = np.zeros((n, 3, 3), dtype=float)
    kbt = KB * params.gas_temperature_K
    c_t = (2.0 / z) * params.alpha_target * kappa_eff
    c_s = (2.0 / z) * params.alpha_collector * kappa_eff
    loss_t = phi * params.yield_compound
    m_metal = r_area * phi * params.yield_metal
    n_comp = r_area * phi * params.yield_compound
    jac[:, 0, 0] = -(
        params.pumping_speed_m3_s
        + kbt * kappa_eff * (
            params.alpha_target * params.target_area_m2 * (1.0 - theta_t)
            + params.alpha_collector * params.collector_area_m2 * (1.0 - theta_s)
        )
    ) / params.chamber_volume_m3
    jac[:, 0, 1] = kbt * kappa_eff * p * params.alpha_target * params.target_area_m2 / params.chamber_volume_m3
    jac[:, 0, 2] = kbt * kappa_eff * p * params.alpha_collector * params.collector_area_m2 / params.chamber_volume_m3
    jac[:, 1, 0] = c_t * (1.0 - theta_t) / params.site_density_target_m2
    jac[:, 1, 1] = -(c_t * p + loss_t) / params.site_density_target_m2
    jac[:, 2, 0] = c_s * (1.0 - theta_s) / params.site_density_collector_m2
    jac[:, 2, 1] = (n_comp * (1.0 - theta_s) + m_metal * theta_s) / params.site_density_collector_m2
    jac[:, 2, 2] = (-(c_s * p + n_comp * theta_t) - m_metal * (1.0 - theta_t)) / params.site_density_collector_m2
    eig = np.linalg.eigvals(jac)
    max_real = np.max(eig.real, axis=1)
    stable = max_real < 0.0

    dx = math.log(p[1] / p[0])
    local_max = np.where((q[1:-1] > q[:-2]) & (q[1:-1] > q[2:]))[0] + 1
    local_min = np.where((q[1:-1] < q[:-2]) & (q[1:-1] < q[2:]))[0] + 1

    def refine(index: int, is_max: bool) -> dict[str, float | str]:
        x0 = math.log(p[index])
        sign = -1.0 if is_max else 1.0

        def objective(x):
            return sign * float(steady_q_of_p_sccm(params, math.exp(x)))

        result = minimize_scalar(
            objective,
            bounds=(x0 - 2.0 * dx, x0 + 2.0 * dx),
            method="bounded",
            options={"xatol": 1.0e-12},
        )
        p_fold = math.exp(float(result.x))
        state = steady_state_from_p(params, p_fold)
        return {
            "kind": "local_max" if is_max else "local_min",
            "q_sccm": float(state.q_sccm),
            "p_Pa": float(p_fold),
            "theta_target": float(state.theta_target),
            "theta_collector": float(state.theta_collector),
            "mode": state.mode,
        }

    folds: dict[str, dict[str, float | str]] = {}
    upper = None
    lower = None
    if local_max.size > 0:
        candidates = [refine(int(i), True) for i in local_max]
        upper = max(candidates, key=lambda item: float(item["q_sccm"]))
        folds["upper_flow_fold"] = upper
    if local_min.size > 0:
        candidates = [refine(int(i), False) for i in local_min]
        lower = min(candidates, key=lambda item: float(item["q_sccm"]))
        folds["lower_flow_fold"] = lower
    has_hysteresis = upper is not None and lower is not None and float(upper["q_sccm"]) > float(lower["q_sccm"])
    metrics: dict[str, float | bool | None] = {
        "has_hysteresis": bool(has_hysteresis),
        "q_flow_upper_fold_sccm": float(upper["q_sccm"]) if upper is not None else None,
        "q_flow_lower_fold_sccm": float(lower["q_sccm"]) if lower is not None else None,
        "hysteresis_width_sccm": (
            float(upper["q_sccm"]) - float(lower["q_sccm"]) if has_hysteresis else 0.0
        ),
        "forward_jump_p_Pa": float(upper["p_Pa"]) if upper is not None else None,
        "forward_jump_theta_target": float(upper["theta_target"]) if upper is not None else None,
        "reverse_jump_p_Pa": float(lower["p_Pa"]) if lower is not None else None,
        "reverse_jump_theta_target": float(lower["theta_target"]) if lower is not None else None,
    }
    if has_hysteresis and upper is not None and lower is not None:
        metrics["q_mid_hysteresis_sccm"] = 0.5 * (float(upper["q_sccm"]) + float(lower["q_sccm"]))
    else:
        metrics["q_mid_hysteresis_sccm"] = None
    return SteadyBranch(
        p_Pa=p,
        q_sccm=q,
        theta_target=theta_t,
        theta_collector=theta_s,
        relative_deposition_flux=rel_flux,
        max_real_eigenvalue=max_real,
        stable=stable,
        folds=folds,
        metrics=metrics,
    )


def find_steady_states(
    params: BergParameters,
    q_sccm: float,
    p_min_Pa: float = 1.0e-9,
    p_max_Pa: float = 1.0e3,
    n_scan: int = 1200,
) -> list[SteadyState]:
    """Find all steady states at a given reactive-gas flow, sorted by pressure."""
    q = float(q_sccm)
    if q < 0.0:
        raise ValueError("q_sccm must be >= 0")
    if q == 0.0:
        return [steady_state_from_p(params, 0.0, q_sccm=0.0)]
    p_grid = np.geomspace(p_min_Pa, p_max_Pa, int(n_scan))
    f = steady_q_of_p_sccm(params, p_grid) - q

    def residual(log_p: float) -> float:
        return float(steady_q_of_p_sccm(params, math.exp(log_p)) - q)

    roots: list[float] = []
    for i in range(p_grid.size - 1):
        fi, fj = f[i], f[i + 1]
        if not np.isfinite(fi) or not np.isfinite(fj):
            continue
        if fi == 0.0:
            roots.append(float(p_grid[i]))
        elif fi * fj < 0.0:
            root = brentq(
                residual,
                math.log(p_grid[i]),
                math.log(p_grid[i + 1]),
                xtol=1.0e-13,
                rtol=1.0e-13,
                maxiter=200,
            )
            roots.append(math.exp(float(root)))
    if f[-1] == 0.0:
        roots.append(float(p_grid[-1]))
    if not roots:
        raise ValueError(f"No steady state found for q={q} sccm within p=[{p_min_Pa}, {p_max_Pa}] Pa")
    deduped: list[float] = []
    for root in sorted(roots):
        if not deduped or abs(root - deduped[-1]) > 1.0e-8 * max(1.0, root):
            deduped.append(root)
    return [steady_state_from_p(params, root, q_sccm=q) for root in deduped]


def select_steady_state(states: Sequence[SteadyState], branch: str = "low_p") -> SteadyState:
    if not states:
        raise ValueError("states must not be empty")
    if branch == "low_p":
        return min(states, key=lambda s: s.p_Pa)
    if branch == "high_p":
        return max(states, key=lambda s: s.p_Pa)
    if branch == "auto":
        return states[0] if len(states) == 1 else min(states, key=lambda s: s.p_Pa)
    raise ValueError(f"Unknown branch {branch!r}; use 'low_p', 'high_p' or 'auto'")


def steady_state_at_q(params: BergParameters, q_sccm: float, branch: str = "low_p") -> SteadyState:
    return select_steady_state(find_steady_states(params, q_sccm), branch)


def _atol_vector(atol) -> np.ndarray:
    arr = np.asarray(atol, dtype=float)
    if arr.ndim == 0:
        return np.full(3, float(arr))
    if arr.shape != (3,):
        raise ValueError("atol must be a scalar or length-3 sequence for [p, theta_t, theta_s]")
    return arr


@dataclass
class SimulationResult:
    protocol_name: str
    dataset: str
    time_s: np.ndarray
    q_sccm: np.ndarray
    states: np.ndarray
    derived: dict[str, np.ndarray]
    observations: dict[str, np.ndarray]
    initial_state: np.ndarray
    success: bool
    message: str
    nfev: int
    method: str
    rtol: float
    atol: np.ndarray
    max_step: float
    budget: dict[str, np.ndarray] | None = field(default=None)

    @property
    def p_Pa(self) -> np.ndarray:
        return self.states[:, 0]

    @property
    def theta_target(self) -> np.ndarray:
        return self.states[:, 1]

    @property
    def theta_collector(self) -> np.ndarray:
        return self.states[:, 2]

    @property
    def mode(self) -> np.ndarray:
        return classify_mode(self.theta_target)

    def to_frame(self) -> pd.DataFrame:
        out = self.derived
        return pd.DataFrame(
            {
                "protocol_id": self.protocol_name,
                "dataset": self.dataset,
                "time_s": self.time_s,
                "q_sccm": self.q_sccm,
                "p_Pa": self.p_Pa,
                "theta_target": self.theta_target,
                "theta_collector": self.theta_collector,
                "relative_deposition_flux": out["relative_deposition_flux"],
                "film_compound_fraction_proxy": out["film_compound_fraction_proxy"],
                "target_metal_sputter_flux_m2_s": out["target_metal_sputter_flux_m2_s"],
                "target_compound_sputter_flux_m2_s": out["target_compound_sputter_flux_m2_s"],
                "collector_metal_deposition_flux_m2_s": out["collector_metal_deposition_flux_m2_s"],
                "collector_compound_deposition_flux_m2_s": out["collector_compound_deposition_flux_m2_s"],
                "target_chemisorption_molecules_s": out["target_chemisorption_molecules_s"],
                "collector_chemisorption_molecules_s": out["collector_chemisorption_molecules_s"],
                "pump_molecules_s": out["pump_molecules_s"],
                "mode": self.mode,
            }
        )

    def summary(self) -> dict[str, float | str | bool | int]:
        return {
            "protocol_name": self.protocol_name,
            "dataset": self.dataset,
            "success": bool(self.success),
            "method": self.method,
            "nfev": int(self.nfev),
            "p_final_Pa": float(self.p_Pa[-1]),
            "theta_target_final": float(self.theta_target[-1]),
            "theta_collector_final": float(self.theta_collector[-1]),
            "relative_flux_final": float(self.derived["relative_deposition_flux"][-1]),
            "mode_final": str(self.mode[-1]),
            "min_p_Pa": float(np.min(self.p_Pa)),
            "max_p_Pa": float(np.max(self.p_Pa)),
            "min_theta_target": float(np.min(self.theta_target)),
            "max_theta_target": float(np.max(self.theta_target)),
        }


def simulate_protocol(
    params: BergParameters,
    protocol: Protocol,
    *,
    method: str = "LSODA",
    rtol: float = 1.0e-8,
    atol=DEFAULT_ATOL,
    max_step: float = np.inf,
    compute_budget: bool = False,
) -> SimulationResult:
    """Equilibrate at protocol.initial_q_sccm, then integrate q(t)."""
    states0 = find_steady_states(params, protocol.initial_q_sccm)
    initial = select_steady_state(states0, protocol.initial_branch)
    y0 = np.array([initial.p_Pa, initial.theta_target, initial.theta_collector], dtype=float)
    eval_times = protocol.time_s
    t_end = float(eval_times[-1])
    atol_vec = _atol_vector(atol)
    if compute_budget:
        rhs = make_extended_rhs(params, protocol.q_of_t)
        jac = make_extended_jacobian(params)
        y0_solve = np.concatenate([y0, np.zeros(3)])
        atol_solve = np.concatenate([atol_vec, np.full(3, 1.0e-6)])
    else:
        rhs = make_rhs(params, protocol.q_of_t)
        jac = make_jacobian(params)
        y0_solve = y0
        atol_solve = atol_vec

    if t_end <= 0.0:
        ext_arr = y0_solve[None, :]
        sol_y = y0[:, None]
        success, message, nfev = True, "initial state only (t_end=0)", 0
    else:
        sol = solve_ivp(
            rhs,
            (0.0, t_end),
            y0_solve,
            method=method,
            t_eval=eval_times,
            jac=jac,
            rtol=float(rtol),
            atol=atol_solve,
            max_step=float(max_step),
        )
        if not sol.success:
            raise RuntimeError(f"Dynamic integration failed for {protocol.name}: {sol.message}")
        if compute_budget:
            ext_arr = np.asarray(sol.y, dtype=float).T
            sol_y = np.asarray(sol.y[:3], dtype=float)
        else:
            ext_arr = None
            sol_y = sol.y
        success, message, nfev = bool(sol.success), str(sol.message), int(sol.nfev)

    state_arr = np.asarray(sol_y, dtype=float).T.reshape(-1, 3)
    p, tt, ts = state_arr[:, 0], state_arr[:, 1], state_arr[:, 2]
    derived = derived_outputs(params, p, tt, ts)
    observations = {
        "p_Pa": p.copy(),
        "rel_flux": derived["relative_deposition_flux"].copy(),
        "oes": (1.0 - tt).copy(),
    }
    q_eval = np.asarray(protocol.q_of_t(eval_times), dtype=float)
    budget = reactive_budget_from_extended(params, eval_times, ext_arr, q_eval) if compute_budget else None
    return SimulationResult(
        protocol_name=protocol.name,
        dataset=protocol.dataset,
        time_s=np.asarray(eval_times, dtype=float).copy(),
        q_sccm=q_eval,
        states=state_arr,
        derived=derived,
        observations=observations,
        initial_state=y0,
        success=success,
        message=message,
        nfev=nfev,
        method=method,
        rtol=float(rtol),
        atol=atol_vec,
        max_step=float(max_step),
        budget=budget,
    )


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
    )
    reverse_protocol = ramp_protocol(
        "reverse_scan",
        q_high_sccm,
        q_low_sccm,
        initial_q_sccm=q_high_sccm,
        duration_s=duration_s,
        n_points=n_points,
        initial_branch="high_p",
    )
    forward = simulate_protocol(
        params, forward_protocol, method=method, rtol=rtol, atol=atol,
        max_step=max_step, compute_budget=compute_budget,
    )
    reverse = simulate_protocol(
        params, reverse_protocol, method=method, rtol=rtol, atol=atol,
        max_step=max_step, compute_budget=compute_budget,
    )
    return {
        "forward": forward,
        "reverse": reverse,
        "q_low_sccm": float(q_low_sccm),
        "q_high_sccm": float(q_high_sccm),
        "duration_s": float(duration_s),
        "n_points": int(n_points),
    }


def analyze_scan(scan: Mapping[str, Any], branch: SteadyBranch) -> dict[str, Any]:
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


def steady_consistency_for_simulation(params: BergParameters, sim: SimulationResult) -> dict[str, float | bool | None]:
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
