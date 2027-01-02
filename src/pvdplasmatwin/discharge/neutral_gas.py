"""Two-zone neutral-gas particle/thermal-energy closure (Phase 14 WP2).

This module provides an optional, conservative 0D neutral-Ar gas model for
the IR and bulk control volumes.  It tracks neutral Ar densities and gas
internal energy densities, with explicit reservoir refill, pressure-driven
IR-bulk exchange, and sputter-wind momentum/energy deposition.  All transport
and wind coupling coefficients are explicit model parameters; no calibrated
device coefficient is implied.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable

import numpy as np
from scipy.integrate import solve_ivp

from pvdplasmatwin.constants import KB_J_PER_K

NEUTRAL_GAS_STATE_NAMES = (
    "ir_neutral_ar_density_m3",
    "bulk_neutral_ar_density_m3",
    "ir_gas_internal_energy_density_J_m3",
    "bulk_gas_internal_energy_density_J_m3",
)


@dataclass(frozen=True)
class NeutralGasParameters:
    """Explicit 0D neutral-gas closure parameters (SI units)."""

    volume_ir_m3: float
    volume_bulk_m3: float
    target_area_m2: float
    reservoir_density_m3: float
    reservoir_temperature_K: float = 300.0
    refill_frequency_per_s: float = 1000.0
    pressure_exchange_volume_flow_m3_s: float = 1.0e-4
    sputter_wind_thermalization_efficiency: float = 0.1
    sputter_wind_speed_m_s: float = 1.0e4
    metal_atom_mass_kg: float = 63.546e-3 / 6.02214076e23
    gas_heating_power_ir_W_m3: float = 0.0
    gas_heating_power_bulk_W_m3: float = 0.0
    wall_energy_loss_frequency_per_s: float = 0.0

    def __post_init__(self) -> None:
        positive = (
            self.volume_ir_m3,
            self.volume_bulk_m3,
            self.target_area_m2,
            self.reservoir_density_m3,
            self.reservoir_temperature_K,
        )
        if any(float(v) <= 0.0 or not np.isfinite(float(v)) for v in positive):
            raise ValueError("volumes, target area, reservoir density and temperature must be positive")
        nonnegative = (
            self.refill_frequency_per_s,
            self.pressure_exchange_volume_flow_m3_s,
            self.sputter_wind_thermalization_efficiency,
            self.sputter_wind_speed_m_s,
            self.metal_atom_mass_kg,
            self.gas_heating_power_ir_W_m3,
            self.gas_heating_power_bulk_W_m3,
            self.wall_energy_loss_frequency_per_s,
        )
        if any(float(v) < 0.0 or not np.isfinite(float(v)) for v in nonnegative):
            raise ValueError("gas closure rates, efficiencies and heating sources must be non-negative")

    def gas_temperature_K(self, state: np.ndarray) -> tuple[float, float]:
        arr = np.asarray(state, dtype=float).reshape(-1)
        if arr.size != 4:
            raise ValueError("neutral gas state must have length 4")
        n_ir, n_b, e_ir, e_b = (float(v) for v in arr)
        if n_ir <= 0.0 or n_b <= 0.0 or e_ir <= 0.0 or e_b <= 0.0:
            raise ValueError("neutral densities and gas internal energies must be positive")
        t_ir = 2.0 * e_ir / (3.0 * n_ir * KB_J_PER_K)
        t_b = 2.0 * e_b / (3.0 * n_b * KB_J_PER_K)
        return t_ir, t_b


def _wind_source(
    params: NeutralGasParameters,
    sputter_flux_m2_s: float,
    heating_power_ir_W_m3: float | None = None,
) -> tuple[float, float]:
    """Return (volumetric heating W/m^3 in IR, incident wind momentum flux N/m^2)."""
    wind_momentum_flux = max(float(sputter_flux_m2_s), 0.0) * params.metal_atom_mass_kg * params.sputter_wind_speed_m_s
    wind_energy_flux = 0.5 * max(float(sputter_flux_m2_s), 0.0) * params.metal_atom_mass_kg * (
        params.sputter_wind_speed_m_s ** 2
    )
    power_ir = (
        params.gas_heating_power_ir_W_m3
        if heating_power_ir_W_m3 is None
        else float(heating_power_ir_W_m3)
    )
    wind_heating_m3 = (
        params.sputter_wind_thermalization_efficiency
        * wind_energy_flux
        * params.target_area_m2
        / params.volume_ir_m3
    )
    return power_ir + wind_heating_m3, wind_momentum_flux


def neutral_gas_rhs(
    t: float,
    state: np.ndarray,
    params: NeutralGasParameters,
    *,
    sputter_flux_m2_s: float | Callable[[float], float] = 0.0,
    heating_power_ir_W_m3: float | Callable[[float], float] | None = None,
) -> dict[str, Any]:
    n_ir, n_b, e_ir, e_b = (float(v) for v in np.asarray(state, dtype=float).reshape(-1))
    if n_ir <= 0.0 or n_b <= 0.0 or e_ir <= 0.0 or e_b <= 0.0:
        raise ValueError("neutral densities and gas internal energies must be positive")
    t_ir = 2.0 * e_ir / (3.0 * n_ir * KB_J_PER_K)
    t_b = 2.0 * e_b / (3.0 * n_b * KB_J_PER_K)
    sputter_flux = (
        float(sputter_flux_m2_s(t)) if callable(sputter_flux_m2_s) else float(sputter_flux_m2_s)
    )
    heating_arg = (
        heating_power_ir_W_m3(t) if callable(heating_power_ir_W_m3) else heating_power_ir_W_m3
    )
    heat_ir, wind_momentum_flux = _wind_source(
        params, sputter_flux, None if heating_arg is None else float(heating_arg)
    )

    # Number flows in m^3/s: Q = conductance * pressure difference.
    p_ir = n_ir * KB_J_PER_K * t_ir
    p_b = n_b * KB_J_PER_K * t_b
    # Conductance [m^3/s] times equivalent density difference [m^-3]
    # gives a particle flow [particles/s] in this 0D convention.
    n_diff_equiv = (p_ir - p_b) / (KB_J_PER_K * params.reservoir_temperature_K)
    q_exchange = params.pressure_exchange_volume_flow_m3_s * n_diff_equiv
    q_refill_ir = params.volume_ir_m3 * params.refill_frequency_per_s * (
        params.reservoir_density_m3 - n_ir
    )
    q_refill_b = params.volume_bulk_m3 * params.refill_frequency_per_s * (
        params.reservoir_density_m3 - n_b
    )

    dn_ir = (q_refill_ir - q_exchange) / params.volume_ir_m3
    dn_b = (q_refill_b + q_exchange) / params.volume_bulk_m3

    e_res = 1.5 * params.reservoir_density_m3 * KB_J_PER_K * params.reservoir_temperature_K
    u_res = e_res / params.reservoir_density_m3
    u_ir = e_ir / n_ir
    u_b = e_b / n_b
    # Each transfer carries the donor specific internal energy so reverse flow
    # uses the upstream temperature.
    u_exchange = u_ir if q_exchange >= 0.0 else u_b
    u_refill_ir = u_res if q_refill_ir >= 0.0 else u_ir
    u_refill_b = u_res if q_refill_b >= 0.0 else u_b
    refill_energy_ir_W = q_refill_ir * u_refill_ir
    refill_energy_b_W = q_refill_b * u_refill_b
    de_ir = (
        heat_ir
        + (q_refill_ir / params.volume_ir_m3) * u_refill_ir
        - (q_exchange / params.volume_ir_m3) * u_exchange
        - params.wall_energy_loss_frequency_per_s * (e_ir - 1.5 * n_ir * KB_J_PER_K * params.reservoir_temperature_K)
    )
    de_b = (
        params.gas_heating_power_bulk_W_m3
        + (q_refill_b / params.volume_bulk_m3) * u_refill_b
        + (q_exchange / params.volume_bulk_m3) * u_exchange
        - params.wall_energy_loss_frequency_per_s * (e_b - 1.5 * n_b * KB_J_PER_K * params.reservoir_temperature_K)
    )
    return {
        "f": np.array([dn_ir, dn_b, de_ir, de_b], dtype=float),
        "T_g_ir_K": t_ir,
        "T_g_bulk_K": t_b,
        "pressure_ir_Pa": p_ir,
        "pressure_bulk_Pa": p_b,
        "exchange_number_flow_m3_s": q_exchange,
        "refill_number_flow_ir_m3_s": q_refill_ir,
        "refill_number_flow_bulk_m3_s": q_refill_b,
        "exchange_donor_temperature_K": t_ir if q_exchange >= 0.0 else t_b,
        "refill_donor_temperature_ir_K": params.reservoir_temperature_K if q_refill_ir >= 0.0 else t_ir,
        "refill_donor_temperature_bulk_K": params.reservoir_temperature_K if q_refill_b >= 0.0 else t_b,
        "refill_energy_transfer_W": refill_energy_ir_W + refill_energy_b_W,
        "wind_momentum_flux_N_m2": wind_momentum_flux,
        "wind_heating_ir_W_m3": heat_ir - (
            params.gas_heating_power_ir_W_m3 if heating_arg is None else float(heating_arg)
        ),
        "gas_heating_ir_W_m3": heat_ir,
        "reservoir_internal_energy_density_J_m3": e_res,
    }


def simulate_neutral_gas_pulse(
    params: NeutralGasParameters,
    initial_state: np.ndarray,
    *,
    window_s: float,
    sputter_flux_m2_s: float | Callable[[float], float] = 0.0,
    heating_power_ir_W_m3: float | Callable[[float], float] | None = None,
    n_output: int = 101,
    rtol: float = 1.0e-6,
) -> dict[str, Any]:
    """Integrate the conservative neutral-gas closure over one pulse window."""
    y0 = np.asarray(initial_state, dtype=float).reshape(-1)
    if y0.size != 4:
        raise ValueError("initial neutral gas state must have length 4")
    if not np.all(np.isfinite(y0)) or np.any(y0 <= 0.0):
        raise ValueError("initial neutral gas state must be positive and finite")
    times = np.linspace(0.0, float(window_s), int(n_output))
    sol = solve_ivp(
        lambda t, y: neutral_gas_rhs(
            t, y, params, sputter_flux_m2_s=sputter_flux_m2_s, heating_power_ir_W_m3=heating_power_ir_W_m3,
        )["f"],
        (0.0, float(window_s)),
        y0,
        method="BDF",
        t_eval=times,
        dense_output=True,
        rtol=float(rtol),
        atol=1.0e-9,
    )
    if not sol.success:
        raise RuntimeError(f"neutral gas integration failed: {sol.message}")
    states = sol.y.T
    t_gas = np.array([params.gas_temperature_K(row) for row in states])
    dense_t = np.linspace(0.0, float(window_s), 2001)
    dense_states = sol.sol(dense_t).T
    rates = [
        neutral_gas_rhs(
            float(tt), dense_states[i], params,
            sputter_flux_m2_s=sputter_flux_m2_s, heating_power_ir_W_m3=heating_power_ir_W_m3,
        )
        for i, tt in enumerate(dense_t)
    ]
    refill_rate = np.array([
        d["refill_number_flow_ir_m3_s"] + d["refill_number_flow_bulk_m3_s"] for d in rates
    ])
    heat_rate_W = np.array([
        d["gas_heating_ir_W_m3"] * params.volume_ir_m3
        + params.gas_heating_power_bulk_W_m3 * params.volume_bulk_m3
        for d in rates
    ])
    refill_energy_W = np.array([d["refill_energy_transfer_W"] for d in rates])
    wall_energy_W = np.array([
        -params.volume_ir_m3 * params.wall_energy_loss_frequency_per_s * (
            dense_states[i, 2] - 1.5 * dense_states[i, 0] * KB_J_PER_K * params.reservoir_temperature_K
        )
        - params.volume_bulk_m3 * params.wall_energy_loss_frequency_per_s * (
            dense_states[i, 3] - 1.5 * dense_states[i, 1] * KB_J_PER_K * params.reservoir_temperature_K
        )
        for i in range(dense_t.size)
    ])
    particle_source = float(np.trapezoid(refill_rate, dense_t))
    expected_energy_change = float(np.trapezoid(heat_rate_W + refill_energy_W + wall_energy_W, dense_t))
    n_ir = states[:, 0]
    n_b = states[:, 1]
    e_ir = states[:, 2]
    e_b = states[:, 3]
    particle_change = (
        n_ir[-1] * params.volume_ir_m3 + n_b[-1] * params.volume_bulk_m3
        - (n_ir[0] * params.volume_ir_m3 + n_b[0] * params.volume_bulk_m3)
    )
    energy_change = (
        e_ir[-1] * params.volume_ir_m3 + e_b[-1] * params.volume_bulk_m3
        - (e_ir[0] * params.volume_ir_m3 + e_b[0] * params.volume_bulk_m3)
    )
    return {
        "times_s": times,
        "states": states,
        "T_g_ir_K": t_gas[:, 0],
        "T_g_bulk_K": t_gas[:, 1],
        "argon_depletion_ir": 1.0 - n_ir / params.reservoir_density_m3,
        "peak_T_g_ir_K": float(np.max(t_gas[:, 0])),
        "peak_T_g_bulk_K": float(np.max(t_gas[:, 1])),
        "final_T_g_ir_K": float(t_gas[-1, 0]),
        "final_T_g_bulk_K": float(t_gas[-1, 1]),
        "final_argon_depletion_ir": float(1.0 - n_ir[-1] / params.reservoir_density_m3),
        "particle_balance_residual_m3": float(particle_change - particle_source),
        "energy_balance_residual_J": float(energy_change - expected_energy_change),
        "energy_change_J": float(energy_change),
        "integrated_net_refill_m3": float(particle_source),
        "integrated_heat_input_J": float(np.trapezoid(heat_rate_W, dense_t)),
        "nfev": int(sol.nfev),
    }
