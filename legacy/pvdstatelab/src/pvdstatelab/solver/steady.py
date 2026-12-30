"""Steady-state branches, root finding, folds and linear stability."""

from __future__ import annotations

from dataclasses import dataclass, field
import math

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from pvdstatelab.physics.berg import (
    classify_mode,
    derived_outputs,
    berg_jacobian,
    sccm_to_pa_m3_s,
    theta_target_steady_at_pressure,
)
from pvdstatelab.physics.parameters import KB, SCCM_TO_PA_M3_S, BergParameters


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

    def to_row(self) -> dict[str, float | str | bool]:
        return {
            "p_Pa": self.p_Pa,
            "theta_target": self.theta_target,
            "theta_collector": self.theta_collector,
            "q_sccm": self.q_sccm,
            "relative_deposition_flux": self.relative_deposition_flux,
            "stable": self.stable,
            "max_real_eigenvalue": self.max_real_eigenvalue,
            "mode": self.mode,
            "mode_zh": {"metal": "金属态", "transition": "过渡态", "compound": "化合物态"}[self.mode],
        }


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


def steady_state_from_p(params: BergParameters, p_pa: float, q_sccm: float | None = None) -> SteadyState:
    """Closed-form steady state at a prescribed reactive-gas pressure."""
    p = float(p_pa)
    if p < 0.0:
        raise ValueError("pressure must be non-negative")
    kappa = params.flux_coefficient_m2_s_pa
    gamma = kappa * p
    phi = params.ion_flux_m2_s
    r_area = params.target_area_m2 / params.collector_area_m2
    z = params.stoichiometry_z

    t_num = (2.0 / z) * params.alpha_target * gamma
    t_den = t_num + phi * params.yield_compound
    theta_t = t_num / t_den if t_den > 0.0 else 0.0

    f_comp = r_area * phi * params.yield_compound * theta_t
    f_metal = r_area * phi * params.yield_metal * (1.0 - theta_t)
    s_num = (2.0 / z) * params.alpha_collector * gamma + f_comp
    s_den = s_num + f_metal
    theta_s = s_num / s_den if s_den > 0.0 else 0.0

    q_pa = params.pumping_speed_m3_s * p + KB * params.gas_temperature_K * gamma * (
        params.alpha_target * params.target_area_m2 * (1.0 - theta_t)
        + params.alpha_collector * params.collector_area_m2 * (1.0 - theta_s)
    )
    q_value = float(q_pa / SCCM_TO_PA_M3_S) if q_sccm is None else float(q_sccm)

    out = derived_outputs(params, p, theta_t, theta_s)
    eig = np.linalg.eigvals(berg_jacobian(0.0, [p, theta_t, theta_s], params, q_value))
    max_real = float(np.max(eig.real))
    return SteadyState(
        p_Pa=p,
        theta_target=float(theta_t),
        theta_collector=float(theta_s),
        q_sccm=float(q_pa / SCCM_TO_PA_M3_S),
        relative_deposition_flux=float(out["relative_deposition_flux"]),
        stable=bool(max_real < 0.0),
        eigenvalues=eig,
        max_real_eigenvalue=max_real,
        mode=classify_mode(theta_t),
    )


def steady_q_of_p_sccm(params: BergParameters, p_pa):
    """Steady reactive-gas flow required at pressure p (S-shaped curve)."""
    p = np.asarray(p_pa, dtype=float)
    kappa = params.flux_coefficient_m2_s_pa
    gamma = kappa * p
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

    kappa = params.flux_coefficient_m2_s_pa
    gamma = kappa * p
    phi = params.ion_flux_m2_s
    r_area = params.target_area_m2 / params.collector_area_m2
    z = params.stoichiometry_z
    t_num = (2.0 / z) * params.alpha_target * gamma
    theta_t = t_num / (t_num + phi * params.yield_compound)

    f_comp = r_area * phi * params.yield_compound * theta_t
    f_metal = r_area * phi * params.yield_metal * (1.0 - theta_t)
    s_num = (2.0 / z) * params.alpha_collector * gamma + f_comp
    theta_s = s_num / (s_num + f_metal)

    out = derived_outputs(params, p, theta_t, theta_s)
    rel_flux = out["relative_deposition_flux"]

    n = p.size
    jac = np.zeros((n, 3, 3), dtype=float)
    kbt = KB * params.gas_temperature_K
    c_t = (2.0 / z) * params.alpha_target * kappa
    c_s = (2.0 / z) * params.alpha_collector * kappa
    loss_t = phi * params.yield_compound
    m_metal = r_area * phi * params.yield_metal
    n_comp = r_area * phi * params.yield_compound

    jac[:, 0, 0] = -(
        params.pumping_speed_m3_s
        + kbt * kappa * (
            params.alpha_target * params.target_area_m2 * (1.0 - theta_t)
            + params.alpha_collector * params.collector_area_m2 * (1.0 - theta_s)
        )
    ) / params.chamber_volume_m3
    jac[:, 0, 1] = kbt * kappa * p * params.alpha_target * params.target_area_m2 / params.chamber_volume_m3
    jac[:, 0, 2] = kbt * kappa * p * params.alpha_collector * params.collector_area_m2 / params.chamber_volume_m3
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
        metrics["q_mid_hysteresis_sccm"] = 0.5 * (
            float(upper["q_sccm"]) + float(lower["q_sccm"])
        )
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
        state = steady_state_from_p(params, 0.0, q_sccm=0.0)
        return [state]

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
        raise ValueError(
            f"No steady state found for q={q} sccm within p=[{p_min_Pa}, {p_max_Pa}] Pa"
        )

    deduped: list[float] = []
    for root in sorted(roots):
        if not deduped or abs(root - deduped[-1]) > 1.0e-8 * max(1.0, root):
            deduped.append(root)
    return [steady_state_from_p(params, root, q_sccm=q) for root in deduped]


def select_steady_state(states: list[SteadyState], branch: str = "low_p") -> SteadyState:
    """Select a steady branch by pressure ordering or uniqueness.

    branch='low_p'  -> lowest-pressure state (metal-side branch when bistable)
    branch='high_p' -> highest-pressure state (compound-side branch when bistable)
    branch='auto'   -> the single state if unique, otherwise the low-pressure state
    """
    if not states:
        raise ValueError("states must not be empty")
    if branch == "low_p":
        return min(states, key=lambda s: s.p_Pa)
    if branch == "high_p":
        return max(states, key=lambda s: s.p_Pa)
    if branch == "auto":
        if len(states) == 1:
            return states[0]
        return min(states, key=lambda s: s.p_Pa)
    raise ValueError(f"Unknown branch {branch!r}; use 'low_p', 'high_p' or 'auto'")


def steady_state_at_q(params: BergParameters, q_sccm: float, branch: str = "low_p") -> SteadyState:
    return select_steady_state(find_steady_states(params, q_sccm), branch)
