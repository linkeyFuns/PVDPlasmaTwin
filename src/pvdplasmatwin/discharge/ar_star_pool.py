"""Online effective Ar* pool with Penning ionization of Cu (Phase 14 WP3).

The pool tracks an effective Ar* population and Cu neutral/ion conversion:

    d n_* / dt = k_exc n_e n_Ar - (k_step n_e + nu_q + nu_wall) n_*
                 - k_pen n_* n_Cu
    d n_Cu / dt = -k_pen n_* n_Cu
    d n_Cu+ / dt = +k_pen n_* n_Cu

All rate coefficients and quenching frequencies are explicit caller-supplied
model parameters.  The validation records them as effective model assumptions
unless traceable evaluated data are cited separately.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp


@dataclass(frozen=True)
class ArStarPoolParameters:
    """Explicit effective Ar* + Cu Penning pool parameters (SI, eV)."""

    electron_density_m3: float
    argon_ground_density_m3: float
    excitation_rate_m3_s: float
    stepwise_ionization_rate_m3_s: float = 0.0
    quenching_frequency_per_s: float = 0.0
    wall_loss_frequency_per_s: float = 0.0
    penning_rate_m3_s: float = 0.0
    electron_temperature_eV: float = 2.0
    star_excitation_energy_eV: float = 11.55
    copper_ionization_energy_eV: float = 7.726

    def __post_init__(self) -> None:
        if self.electron_density_m3 <= 0.0 or self.argon_ground_density_m3 <= 0.0:
            raise ValueError("electron and Ar ground densities must be positive")
        if self.excitation_rate_m3_s < 0.0 or not np.isfinite(self.excitation_rate_m3_s):
            raise ValueError("excitation_rate_m3_s must be finite and >= 0")
        for name in (
            "stepwise_ionization_rate_m3_s", "quenching_frequency_per_s",
            "wall_loss_frequency_per_s", "penning_rate_m3_s",
        ):
            value = float(getattr(self, name))
            if value < 0.0 or not np.isfinite(value):
                raise ValueError(f"{name} must be finite and >= 0")
        if self.electron_temperature_eV <= 0.0:
            raise ValueError("electron_temperature_eV must be positive")


def ar_star_pool_rhs(t: float, state: np.ndarray, params: ArStarPoolParameters) -> dict[str, Any]:
    arr = np.asarray(state, dtype=float).reshape(-1)
    if arr.size != 3 or not np.all(np.isfinite(arr)):
        raise ValueError("Ar* pool state must be finite with length 3 [n_star, n_Cu, n_Cu+]")
    n_star, n_cu, n_cu_plus = (float(v) for v in arr)
    if n_star < 0.0 or n_cu < 0.0 or n_cu_plus < 0.0:
        raise ValueError("Ar* pool populations must be non-negative")
    source_exc = params.excitation_rate_m3_s * params.electron_density_m3 * params.argon_ground_density_m3
    loss_step = params.stepwise_ionization_rate_m3_s * params.electron_density_m3 * n_star
    loss_quench = params.quenching_frequency_per_s * n_star
    loss_wall = params.wall_loss_frequency_per_s * n_star
    penning = params.penning_rate_m3_s * n_star * n_cu
    dn_star = source_exc - loss_step - loss_quench - loss_wall - penning
    dn_cu = -penning
    dn_cu_plus = penning
    return {
        "f": np.array([dn_star, dn_cu, dn_cu_plus], dtype=float),
        "excitation_source_m3_s": source_exc,
        "stepwise_loss_m3_s": loss_step,
        "quenching_loss_m3_s": loss_quench,
        "wall_loss_m3_s": loss_wall,
        "penning_source_m3_s": penning,
    }


def ar_star_qss(
    params: ArStarPoolParameters,
    n_cu_ground_m3: float,
) -> dict[str, float]:
    """Algebraic steady-state Ar* and Penning source for comparison."""
    source_exc = params.excitation_rate_m3_s * params.electron_density_m3 * params.argon_ground_density_m3
    loss_coeff = (
        params.stepwise_ionization_rate_m3_s * params.electron_density_m3
        + params.quenching_frequency_per_s
        + params.wall_loss_frequency_per_s
        + params.penning_rate_m3_s * float(n_cu_ground_m3)
    )
    n_star = source_exc / loss_coeff if loss_coeff > 0.0 else float("inf")
    return {
        "n_star_qss_m3": n_star,
        "penning_source_qss_m3_s": params.penning_rate_m3_s * n_star * float(n_cu_ground_m3),
    }


def simulate_ar_star_pool(
    params: ArStarPoolParameters,
    initial_state: np.ndarray,
    *,
    window_s: float,
    n_output: int = 101,
    rtol: float = 1.0e-6,
) -> dict[str, Any]:
    y0 = np.asarray(initial_state, dtype=float).reshape(-1)
    if y0.size != 3 or not np.all(np.isfinite(y0)) or np.any(y0 < 0.0):
        raise ValueError("initial Ar* pool state must be finite, non-negative and length 3")
    if y0[1] + y0[2] <= 0.0:
        raise ValueError("initial Cu neutral + Cu+ population must be positive")
    times = np.linspace(0.0, float(window_s), int(n_output))
    sol = solve_ivp(
        lambda t, y: ar_star_pool_rhs(t, y, params)["f"],
        (0.0, float(window_s)),
        y0,
        method="BDF",
        t_eval=times,
        dense_output=True,
        rtol=float(rtol),
        atol=1.0e-6,
    )
    if not sol.success:
        raise RuntimeError(f"Ar* pool integration failed: {sol.message}")
    states = sol.y.T
    dense_t = np.linspace(0.0, float(window_s), 2001)
    dense_states = sol.sol(dense_t).T
    diags = [ar_star_pool_rhs(float(t), dense_states[i], params) for i, t in enumerate(dense_t)]
    ar_star_change = float(states[-1, 0] - states[0, 0])
    ar_star_sources = np.array([
        d["excitation_source_m3_s"]
        - d["stepwise_loss_m3_s"] - d["quenching_loss_m3_s"]
        - d["wall_loss_m3_s"] - d["penning_source_m3_s"]
        for d in diags
    ])
    copper_total_change = float(
        (states[-1, 1] + states[-1, 2]) - (states[0, 1] + states[0, 2])
    )
    penning_integral = float(np.trapezoid([d["penning_source_m3_s"] for d in diags], dense_t))
    qss = ar_star_qss(params, float(states[-1, 1]))
    return {
        "times_s": times,
        "states": states,
        "peak_n_star_m3": float(np.max(states[:, 0])),
        "final_n_star_m3": float(states[-1, 0]),
        "final_n_cu_ground_m3": float(states[-1, 1]),
        "final_n_cu_plus_m3": float(states[-1, 2]),
        "integrated_penning_source_m3": penning_integral,
        "ar_star_balance_residual_m3": float(ar_star_change - np.trapezoid(ar_star_sources, dense_t)),
        "copper_nuclei_balance_residual_m3": copper_total_change,
        "qss_comparison": qss,
        "nfev": int(sol.nfev),
    }
