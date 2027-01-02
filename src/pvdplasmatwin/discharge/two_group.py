"""Two-group (cold/hot) electron particle and energy balance (Phase 14 WP3).

This is an explicit reduced two-group closure: cold and hot electron groups
have separate particle and energy equations with ionization/excitation energy
losses, inter-group elastic energy exchange, external power input and optional
wall losses.  Rate coefficients and channel energies are caller-supplied model
parameters; they are not silently inferred from evaluated data.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

from pvdplasmatwin.constants import ELEMENTARY_CHARGE_C

TWO_GROUP_STATE_NAMES = (
    "neutral_gas_density_m3",
    "cold_electron_density_m3",
    "hot_electron_density_m3",
    "cold_electron_energy_density_J_m3",
    "hot_electron_energy_density_J_m3",
)


@dataclass(frozen=True)
class TwoGroupParameters:
    """Explicit two-group electron closure parameters (SI, eV for thresholds)."""

    ionization_threshold_eV: float = 15.7596119
    excitation_threshold_eV: float = 11.55
    cold_ionization_rate_m3_s: float = 0.0
    hot_ionization_rate_m3_s: float = 0.0
    cold_excitation_rate_m3_s: float = 0.0
    hot_excitation_rate_m3_s: float = 0.0
    intergroup_energy_exchange_frequency_per_s: float = 0.0
    input_power_density_W_m3: float = 0.0
    input_hot_fraction: float = 0.0
    cold_wall_loss_frequency_per_s: float = 0.0
    hot_wall_loss_frequency_per_s: float = 0.0
    cold_wall_energy_eV: float = 0.0
    hot_wall_energy_eV: float = 0.0

    def __post_init__(self) -> None:
        if self.ionization_threshold_eV <= 0.0 or self.excitation_threshold_eV <= 0.0:
            raise ValueError("channel threshold energies must be positive")
        if not 0.0 <= self.input_hot_fraction <= 1.0:
            raise ValueError("input_hot_fraction must lie in [0, 1]")
        for name in (
            "cold_ionization_rate_m3_s", "hot_ionization_rate_m3_s",
            "cold_excitation_rate_m3_s", "hot_excitation_rate_m3_s",
            "intergroup_energy_exchange_frequency_per_s", "input_power_density_W_m3",
            "cold_wall_loss_frequency_per_s", "hot_wall_loss_frequency_per_s",
            "cold_wall_energy_eV", "hot_wall_energy_eV",
        ):
            value = float(getattr(self, name))
            if value < 0.0 or not np.isfinite(value):
                raise ValueError(f"{name} must be finite and >= 0")


def two_group_rhs(t: float, state: np.ndarray, params: TwoGroupParameters) -> dict[str, Any]:
    arr = np.asarray(state, dtype=float).reshape(-1)
    if arr.size != 5 or not np.all(np.isfinite(arr)):
        raise ValueError("two-group state must be finite with length 5")
    n_g, n_c, n_h, w_c, w_h = (float(v) for v in arr)
    if n_g <= 0.0 or n_c <= 0.0 or n_h <= 0.0 or w_c <= 0.0 or w_h <= 0.0:
        raise ValueError("two-group densities and energy densities must be positive")
    te_c = 2.0 * w_c / (3.0 * n_c * ELEMENTARY_CHARGE_C)
    te_h = 2.0 * w_h / (3.0 * n_h * ELEMENTARY_CHARGE_C)
    e = ELEMENTARY_CHARGE_C

    s_iz_c = params.cold_ionization_rate_m3_s * n_g * n_c
    s_iz_h = params.hot_ionization_rate_m3_s * n_g * n_h
    s_iz = s_iz_c + s_iz_h
    s_exc_c = params.cold_excitation_rate_m3_s * n_g * n_c
    s_exc_h = params.hot_excitation_rate_m3_s * n_g * n_h

    q_exchange = (
        params.intergroup_energy_exchange_frequency_per_s
        * (n_c * n_h / (n_c + n_h))
        * 1.5
        * (te_h - te_c)
        * e
    )

    wall_c = params.cold_wall_loss_frequency_per_s * n_c
    wall_h = params.hot_wall_loss_frequency_per_s * n_h
    p_in_c = (1.0 - params.input_hot_fraction) * params.input_power_density_W_m3
    p_in_h = params.input_hot_fraction * params.input_power_density_W_m3

    dn_g = -s_iz
    dn_c = s_iz - wall_c
    dn_h = -wall_h
    dw_c = (
        p_in_c
        + q_exchange
        - s_iz_c * params.ionization_threshold_eV * e
        - s_exc_c * params.excitation_threshold_eV * e
        - wall_c * (1.5 * te_c + params.cold_wall_energy_eV) * e
    )
    dw_h = (
        p_in_h
        - q_exchange
        - s_iz_h * params.ionization_threshold_eV * e
        - s_exc_h * params.excitation_threshold_eV * e
        - wall_h * (1.5 * te_h + params.hot_wall_energy_eV) * e
    )
    return {
        "f": np.array([dn_g, dn_c, dn_h, dw_c, dw_h], dtype=float),
        "Te_cold_eV": te_c,
        "Te_hot_eV": te_h,
        "ionization_source_m3_s": s_iz,
        "excitation_loss_cold_W_m3": s_exc_c * params.excitation_threshold_eV * e,
        "excitation_loss_hot_W_m3": s_exc_h * params.excitation_threshold_eV * e,
        "ionization_loss_W_m3": s_iz * params.ionization_threshold_eV * e,
        "intergroup_exchange_W_m3": q_exchange,
        "input_power_cold_W_m3": p_in_c,
        "input_power_hot_W_m3": p_in_h,
        "wall_loss_cold_W_m3": wall_c * (1.5 * te_c + params.cold_wall_energy_eV) * e,
        "wall_loss_hot_W_m3": wall_h * (1.5 * te_h + params.hot_wall_energy_eV) * e,
        "wall_loss_cold_m3_s": wall_c,
        "wall_loss_hot_m3_s": wall_h,
    }


def simulate_two_group_electrons(
    params: TwoGroupParameters,
    initial_state: np.ndarray,
    *,
    window_s: float,
    n_output: int = 101,
    rtol: float = 1.0e-6,
) -> dict[str, Any]:
    y0 = np.asarray(initial_state, dtype=float).reshape(-1)
    if y0.size != 5 or not np.all(np.isfinite(y0)) or np.any(y0 <= 0.0):
        raise ValueError("initial two-group state must be finite, positive and length 5")
    times = np.linspace(0.0, float(window_s), int(n_output))
    sol = solve_ivp(
        lambda t, y: two_group_rhs(t, y, params)["f"],
        (0.0, float(window_s)),
        y0,
        method="BDF",
        t_eval=times,
        dense_output=True,
        rtol=float(rtol),
        atol=1.0e-12,
    )
    if not sol.success:
        raise RuntimeError(f"two-group integration failed: {sol.message}")
    states = sol.y.T
    dense_t = np.linspace(0.0, float(window_s), 2001)
    dense_states = sol.sol(dense_t).T
    diags = [two_group_rhs(float(t), dense_states[i], params) for i, t in enumerate(dense_t)]
    ionization_int = float(np.trapezoid([d["ionization_source_m3_s"] for d in diags], dense_t))
    wall_particles_int = float(np.trapezoid(
        [d["wall_loss_cold_m3_s"] + d["wall_loss_hot_m3_s"] for d in diags], dense_t
    ))
    energy_sources = np.array([
        d["input_power_cold_W_m3"] + d["input_power_hot_W_m3"]
        - d["ionization_loss_W_m3"]
        - d["excitation_loss_cold_W_m3"] - d["excitation_loss_hot_W_m3"]
        - d["wall_loss_cold_W_m3"] - d["wall_loss_hot_W_m3"]
        for d in diags
    ])
    expected_energy = float(np.trapezoid(energy_sources, dense_t))
    electron_change = float(
        (states[-1, 1] + states[-1, 2]) - (states[0, 1] + states[0, 2])
    )
    particle_source = ionization_int - wall_particles_int
    # Electron-particle balance avoids cancellation against the much larger
    # background neutral density.  Neutral depletion is constrained by the same
    # ionization source in the ODE.
    energy_change = float(
        states[-1, 3] + states[-1, 4] - states[0, 3] - states[0, 4]
    )
    te_c = 2.0 * states[:, 3] / (3.0 * states[:, 1] * ELEMENTARY_CHARGE_C)
    te_h = 2.0 * states[:, 4] / (3.0 * states[:, 2] * ELEMENTARY_CHARGE_C)
    return {
        "times_s": times,
        "states": states,
        "Te_cold_eV": te_c,
        "Te_hot_eV": te_h,
        "peak_Te_cold_eV": float(np.max(te_c)),
        "peak_Te_hot_eV": float(np.max(te_h)),
        "final_Te_cold_eV": float(te_c[-1]),
        "final_Te_hot_eV": float(te_h[-1]),
        "particle_balance_residual_m3": float(electron_change - particle_source),
        "energy_balance_residual_J_m3": float(energy_change - expected_energy),
        "integrated_ionization_source_m3": ionization_int,
        "integrated_wall_loss_m3": wall_particles_int,
        "integrated_energy_input_J_m3": float(np.trapezoid(
            [d["input_power_cold_W_m3"] + d["input_power_hot_W_m3"] for d in diags], dense_t
        )),
        "nfev": int(sol.nfev),
    }
