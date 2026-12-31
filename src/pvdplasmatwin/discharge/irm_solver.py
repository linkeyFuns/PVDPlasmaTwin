"""Periodic steady-state solver for the Phase 3 two-zone HiPIMS IRM."""

from __future__ import annotations

from dataclasses import dataclass
import math
import time as _time
from typing import Any, Sequence

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.interpolate import PchipInterpolator

from pvdplasmatwin.discharge.irm import (
    IRM_CUMULATIVE_NAMES,
    IRM_STATE_NAMES,
    IRM_ZONE_IDS,
    HipimsIrmModel,
)

DEFAULT_PERIODIC_TOLERANCE = 1.0e-4
DEFAULT_PERIODIC_CLOSURE_TOLERANCE = 1.0e-5
DEFAULT_PERIODIC_MAX_PERIODS = 40
DEFAULT_IRM_RTOL = 1.0e-6
DEFAULT_IRM_FINAL_RTOL = 1.0e-7
DEFAULT_IRM_OUTPUTS_PER_PERIOD = 201
LOG_STATE_ATOL = 1.0e-9
CUMULATIVE_PARTICLE_ATOL = 1.0e6
CUMULATIVE_ENERGY_ATOL = 1.0e-10


class HipimsPeriodicSolveError(RuntimeError):
    """Periodic steady-state iteration failed to converge or integration failed."""


@dataclass(frozen=True)
class HipimsPeriodicSolution:
    waveform: Any
    period_s: float
    time_s: np.ndarray
    states: np.ndarray
    state_names: tuple[str, ...]
    zone_ids: tuple[str, str]
    diagnostics: pd.DataFrame
    cumulative_time_series: np.ndarray
    cumulative_names: tuple[str, ...]
    period_summaries: pd.DataFrame
    period_metrics: dict[str, Any]
    summary: dict[str, Any]
    initial_state: np.ndarray
    final_state: np.ndarray
    converged: bool
    n_periods: int
    periodic_tolerance: float
    closure_tolerance: float
    rtol: float
    final_rtol: float
    method: str
    total_nfev: int
    final_nfev: int
    message: str
    wall_time_s: float

    @property
    def n_times(self) -> int:
        return int(self.time_s.size)

    @property
    def n_zones(self) -> int:
        return 2

    @property
    def electron_density_m3(self) -> np.ndarray:
        return np.column_stack(
            [
                self.states[:, 1] + self.states[:, 3],
                self.states[:, 6] + self.states[:, 8],
            ]
        )

    @property
    def electron_temperature_eV(self) -> np.ndarray:
        n_e = self.electron_density_m3
        w = np.column_stack([self.states[:, 4], self.states[:, 9]])
        return (2.0 / (3.0 * 1.602176634e-19)) * w / n_e

    @property
    def mean_electron_energy_eV(self) -> np.ndarray:
        return 1.5 * self.electron_temperature_eV

    @property
    def final_electron_temperature_eV(self) -> float:
        return float(self.electron_temperature_eV[-1, 0])

    def zone_array(self, values: np.ndarray) -> np.ndarray:
        """Reshape a (n_times, 10) state array into (n_times, 2) zones (5 each)."""
        arr = np.asarray(values, dtype=float)
        if arr.ndim == 2 and arr.shape[1] == 10:
            return arr.reshape(arr.shape[0], 2, 5)
        if arr.ndim == 3 and arr.shape[1:] == (2, 5):
            return arr
        raise ValueError("values must have shape (n_times, 10) or (n_times, 2, 5)")

    def to_frame(self) -> pd.DataFrame:
        data: dict[str, Any] = {"time_s": self.time_s}
        for index, name in enumerate(self.state_names):
            data[name] = self.states[:, index]
        te = self.electron_temperature_eV
        ne = self.electron_density_m3
        data["electron_temperature_ir_eV"] = te[:, 0]
        data["electron_temperature_bulk_eV"] = te[:, 1]
        data["electron_density_ir_m3"] = ne[:, 0]
        data["electron_density_bulk_m3"] = ne[:, 1]
        for column in self.diagnostics.columns:
            if column in ("time_s",) or column in data:
                continue
            data[column] = self.diagnostics[column].to_numpy()
        return pd.DataFrame(data)


def _global_totals(model: HipimsIrmModel, y: np.ndarray) -> np.ndarray:
    p = model.params
    v_ir, v_b = p.volume_ir_m3, p.volume_bulk_m3
    return np.array(
        [
            v_ir * (y[1] + y[3]) + v_b * (y[6] + y[8]),
            v_ir * (y[0] + y[1]) + v_b * (y[5] + y[6]),
            v_ir * (y[2] + y[3]) + v_b * (y[7] + y[8]),
            v_ir * y[4] + v_b * y[9],
        ],
        dtype=float,
    )


def _period_closure_metrics(
    model: HipimsIrmModel,
    y_start: np.ndarray,
    y_end: np.ndarray,
    cumulative_end: np.ndarray,
) -> dict[str, float]:
    q0 = _global_totals(model, y_start)
    q1 = _global_totals(model, y_end)
    delta = q1 - q0
    c = np.asarray(cumulative_end, dtype=float).reshape(-1)
    if c.size != 7:
        raise ValueError("cumulative_end must contain 7 global cumulative entries")
    predicted = np.array(
        [
            c[0] - c[1],   # electron number
            c[2],          # Ar nuclei (reservoir exchange)
            c[3] - c[4],   # metal nuclei
            c[5] - c[6],   # electron thermal energy
        ],
        dtype=float,
    )
    scales = np.array(
        [
            max(abs(c[0]), abs(c[1]), abs(q0[0]), 1.0),
            max(abs(c[2]), abs(q0[1]), 1.0),
            max(abs(c[3]), abs(c[4]), abs(q0[2]), 1.0),
            max(abs(c[5]), abs(c[6]), abs(q0[3]), 1.0e-30),
        ],
        dtype=float,
    )
    residuals = np.abs(delta - predicted) / scales
    energy_scale = max(abs(c[5]), abs(c[6]), abs(delta[3]), 1.0e-30)
    energy_input = float(c[5])
    energy_loss = float(c[6])
    energy_imbalance_relative = abs(energy_input - energy_loss) / max(
        abs(energy_input), abs(energy_loss), 1.0e-30
    )
    return {
        "electron_particle_closure_relative": float(residuals[0]),
        "argon_nuclei_closure_relative": float(residuals[1]),
        "metal_nuclei_closure_relative": float(residuals[2]),
        "electron_energy_closure_relative": float(residuals[3]),
        "max_closure_relative": float(np.max(residuals)),
        "pulse_energy_input_J": energy_input,
        "pulse_energy_loss_J": energy_loss,
        "pulse_energy_delta_stored_J": float(delta[3]),
        "pulse_energy_imbalance_relative": float(energy_imbalance_relative),
        "pulse_energy_closure_relative": float(
            abs(delta[3] - (energy_input - energy_loss)) / energy_scale
        ),
    }


def _integrate_one_period(
    model: HipimsIrmModel,
    y_start: np.ndarray,
    *,
    rtol: float,
    t_eval: Sequence[float] | None,
    method: str = "BDF",
) -> tuple[np.ndarray, np.ndarray, int, str]:
    period = model.waveform.period_s
    y0 = np.asarray(y_start, dtype=float)
    model.rhs(0.0, y0)

    def augmented_rhs(t: float, z: np.ndarray) -> np.ndarray:
        y = np.exp(z[:10])
        rhs, terms = model.rhs_and_balance(t, y)
        return np.concatenate([rhs / y, terms["global_source_vector"]])

    z0 = np.concatenate([np.log(y0), np.zeros(7)])
    atol = np.concatenate(
        [
            np.full(10, LOG_STATE_ATOL),
            np.full(5, CUMULATIVE_PARTICLE_ATOL),
            np.full(2, CUMULATIVE_ENERGY_ATOL),
        ]
    )
    try:
        result = solve_ivp(
            augmented_rhs,
            (0.0, period),
            z0,
            method=method,
            t_eval=None if t_eval is None else np.asarray(t_eval, dtype=float),
            rtol=float(rtol),
            atol=atol,
        )
    except Exception as exc:  # solve_ivp can raise several integration errors
        raise HipimsPeriodicSolveError(f"periodic integration failed: {exc}") from exc
    if not result.success:
        raise HipimsPeriodicSolveError(f"periodic integration failed: {result.message}")
    if result.y.ndim != 2 or result.y.shape[0] != 17:
        raise HipimsPeriodicSolveError("unexpected augmented solution shape")
    states = np.exp(result.y[:10, :].T)
    cumulative = result.y[10:, :].T
    if not np.all(np.isfinite(states)) or not np.all(np.isfinite(cumulative)):
        raise HipimsPeriodicSolveError("periodic integration produced non-finite values")
    return states, cumulative, int(result.nfev), str(result.message)


def _build_diagnostics_frame(
    model: HipimsIrmModel, times: np.ndarray, states: np.ndarray
) -> pd.DataFrame:
    rows = []
    for t, y in zip(times, states):
        diag = model.diagnostics(float(t), y).to_dict()
        rows.append(
            {
                key: value
                for key, value in diag.items()
                if not isinstance(value, dict)
            }
        )
    return pd.DataFrame(rows)


def solve_periodic_hipims(
    model: HipimsIrmModel,
    *,
    initial_state: Sequence[float] | None = None,
    periodic_tolerance: float = DEFAULT_PERIODIC_TOLERANCE,
    closure_tolerance: float = DEFAULT_PERIODIC_CLOSURE_TOLERANCE,
    max_periods: int = DEFAULT_PERIODIC_MAX_PERIODS,
    rtol: float = DEFAULT_IRM_RTOL,
    final_rtol: float = DEFAULT_IRM_FINAL_RTOL,
    outputs_per_period: int = DEFAULT_IRM_OUTPUTS_PER_PERIOD,
    method: str = "BDF",
) -> HipimsPeriodicSolution:
    """Iterate whole periods to a periodic steady state and return one resolved period."""
    if not isinstance(model, HipimsIrmModel):
        raise TypeError("model must be a HipimsIrmModel")
    tolerance = float(periodic_tolerance)
    closure_tol = float(closure_tolerance)
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ValueError("periodic_tolerance must be finite and > 0")
    if not math.isfinite(closure_tol) or closure_tol <= 0.0:
        raise ValueError("closure_tolerance must be finite and > 0")
    max_p = int(max_periods)
    if max_p < 2:
        raise ValueError("max_periods must be >= 2")
    n_out = int(outputs_per_period)
    if n_out < 3:
        raise ValueError("outputs_per_period must be >= 3")
    rtol_value = float(rtol)
    final_rtol_value = float(final_rtol)
    if not (math.isfinite(rtol_value) and rtol_value > 0.0):
        raise ValueError("rtol must be finite and > 0")
    if not (math.isfinite(final_rtol_value) and final_rtol_value > 0.0):
        raise ValueError("final_rtol must be finite and > 0")
    if str(method) not in ("BDF", "Radau", "LSODA"):
        raise ValueError("method must be one of BDF, Radau, LSODA")

    if initial_state is None:
        y = model.initial_state_guess()
    else:
        y = np.asarray(initial_state, dtype=float)
        model.rhs(0.0, y)
    start_time = _time.perf_counter()
    period = model.waveform.period_s
    period_rows: list[dict[str, Any]] = []
    total_nfev = 0
    converged = False
    last_metrics: dict[str, float] = {}
    final_end_state = y
    message = ""

    for period_index in range(1, max_p + 1):
        try:
            states, cumulative, nfev, message = _integrate_one_period(
                model, y, rtol=rtol_value, t_eval=None, method=method
            )
        except HipimsPeriodicSolveError as exc:
            raise HipimsPeriodicSolveError(f"period {period_index}/{max_p}: {exc}") from exc
        total_nfev += nfev
        y_end = states[-1]
        cum_end = cumulative[-1]
        log_change = float(np.max(np.abs(np.log(y_end / y))))
        closures = _period_closure_metrics(model, y, y_end, cum_end)
        last_metrics = closures
        row = {
            "period_index": period_index,
            "nfev": nfev,
            "max_log_state_change": log_change,
            **closures,
            "converged": False,
        }
        period_rows.append(row)
        final_end_state = y_end
        if (
            log_change <= tolerance
            and closures["max_closure_relative"] <= closure_tol
            and closures["pulse_energy_imbalance_relative"] <= closure_tol
        ):
            converged = True
            row["converged"] = True
            break
        y = y_end

    if not converged:
        last_change = period_rows[-1]["max_log_state_change"] if period_rows else float("nan")
        last_closure = last_metrics.get("max_closure_relative", float("nan"))
        raise HipimsPeriodicSolveError(
            f"periodic IRM did not converge within {max_p} periods: "
            f"last max log state change={last_change:.3e} (tol {tolerance:g}), "
            f"max closure={last_closure:.3e} (tol {closure_tol:g})"
        )

    # Final resolved period with tighter tolerance, starting from the converged end state.
    times = np.linspace(0.0, period, n_out)
    final_start = final_end_state.copy()
    final_states, final_cumulative, final_nfev, final_message = _integrate_one_period(
        model, final_start, rtol=min(final_rtol_value, rtol_value), t_eval=times, method=method
    )
    total_nfev += final_nfev
    final_end = final_states[-1]
    final_closures = _period_closure_metrics(model, final_start, final_end, final_cumulative[-1])
    final_log_change = float(np.max(np.abs(np.log(final_end / final_start))))
    if final_closures["max_closure_relative"] > closure_tol:
        raise HipimsPeriodicSolveError(
            f"final resolved period closure {final_closures['max_closure_relative']:.3e} "
            f"exceeds tolerance {closure_tol:g}; tighten rtol/final_rtol"
        )
    if final_closures["pulse_energy_imbalance_relative"] > max(10.0 * closure_tol, 1.0e-5):
        raise HipimsPeriodicSolveError(
            f"final resolved period energy imbalance {final_closures['pulse_energy_imbalance_relative']:.3e} "
            "exceeds periodic energy tolerance"
        )

    diagnostics = _build_diagnostics_frame(model, times, final_states)
    cumulative_frame = final_cumulative
    summaries = pd.DataFrame(period_rows)
    wall_time = _time.perf_counter() - start_time

    # Period metrics combine convergence and final resolved period diagnostics.
    period_metrics = {
        "converged": True,
        "n_periods_iterated": int(len(period_rows)),
        "periodic_tolerance": tolerance,
        "closure_tolerance": closure_tol,
        "last_iteration_max_log_state_change": float(period_rows[-1]["max_log_state_change"]),
        "final_resolved_max_log_state_change": final_log_change,
        "nfev_iterations": int(sum(row["nfev"] for row in period_rows)),
        "nfev_final_period": int(final_nfev),
        "rtol_iteration": rtol_value,
        "rtol_final_period": float(min(final_rtol_value, rtol_value)),
        **final_closures,
        "final_period_message": final_message,
    }

    # Energy-weighted summary quantities use a dense independent grid so the
    # short pulse ramps are resolved for integration (the output grid may be coarser).
    fine_points = 4001
    fine_times = np.linspace(0.0, period, fine_points + 1)
    fine_voltage, fine_current = model.waveform.sampled(fine_times)
    # Use the solved IR ion composition for the composition-weighted SEE yield
    # in the dense energy summary, matching the state-dependent RHS/cumulative terms.
    ir_ar = final_states[:, 1]
    ir_metal = final_states[:, 3]
    ir_total = ir_ar + ir_metal
    ir_metal_fraction = np.where(ir_total > 0.0, ir_metal / ir_total, 0.0)
    fine_metal_fraction = np.clip(
        PchipInterpolator(times, ir_metal_fraction, extrapolate=True)(fine_times),
        0.0,
        1.0,
    )
    fine_power = {
        "electrical_power_W": np.empty(fine_times.size),
        "ion_target_power_W": np.empty(fine_times.size),
        "see_sheath_power_W": np.empty(fine_times.size),
        "plasma_potential_power_W": np.empty(fine_times.size),
        "see_heating_power_W": np.empty(fine_times.size),
        "other_heating_power_W": np.empty(fine_times.size),
        "absorbed_heating_power_W": np.empty(fine_times.size),
    }
    for index in range(fine_times.size):
        terms = model.electrical_terms(
            float(fine_voltage[index]),
            float(fine_current[index]),
            metal_ion_fraction=float(fine_metal_fraction[index]),
        )
        for key in fine_power:
            fine_power[key][index] = terms[key]

    def fine_integral(key: str) -> float:
        return float(np.trapezoid(fine_power[key], fine_times))

    elec_energy = fine_integral("electrical_power_W")
    absorbed_energy = fine_integral("absorbed_heating_power_W")
    see_heating_energy = fine_integral("see_heating_power_W")
    see_sheath_energy = fine_integral("see_sheath_power_W")
    ion_target_energy = fine_integral("ion_target_power_W")
    plasma_pot_energy = fine_integral("plasma_potential_power_W")
    other_heating_energy = fine_integral("other_heating_power_W")
    summary = {
        "period_s": float(period),
        "outputs_per_period": int(n_out),
        "peak_Te_ir_eV": float(diagnostics["Te_ir_eV"].max()),
        "min_Te_ir_eV": float(diagnostics["Te_ir_eV"].min()),
        "peak_Te_bulk_eV": float(diagnostics["Te_bulk_eV"].max()),
        "min_Te_bulk_eV": float(diagnostics["Te_bulk_eV"].min()),
        "peak_ne_ir_m3": float(diagnostics["n_e_ir"].max()),
        "peak_ne_bulk_m3": float(diagnostics["n_e_bulk"].max()),
        "peak_metal_ion_fraction_ir": float(diagnostics["metal_ion_fraction_ir"].max()),
        "peak_metal_ion_fraction_bulk": float(diagnostics["metal_ion_fraction_bulk"].max()),
        "min_ir_argon_depletion_fraction": float(diagnostics["ir_argon_depletion_fraction"].min()),
        "max_ir_argon_depletion_fraction": float(diagnostics["ir_argon_depletion_fraction"].max()),
        "peak_self_sputter_fraction": float(diagnostics["self_sputter_fraction"].max()),
        "peak_effective_sputter_yield": float(diagnostics["sputter_yield_effective"].max()),
        "peak_secondary_electron_yield": float(diagnostics["secondary_electron_yield"].max()),
        "peak_electrical_power_W": float(diagnostics["electrical_power_W"].max()),
        "peak_absorbed_heating_power_W": float(diagnostics["absorbed_heating_power_W"].max()),
        "peak_see_heating_power_W": float(diagnostics["see_heating_power_W"].max()),
        "peak_ion_target_power_W": float(diagnostics["ion_target_power_W"].max()),
        "peak_target_ion_flux_m2_s": float(diagnostics["target_ion_flux_m2_s"].max()),
        "peak_rarefaction_frequency_per_s": float(diagnostics["rarefaction_frequency_per_s"].max()),
        "electrical_energy_per_pulse_J": elec_energy,
        "absorbed_heating_energy_per_pulse_J": absorbed_energy,
        "other_heating_energy_per_pulse_J": other_heating_energy,
        "see_heating_energy_per_pulse_J": see_heating_energy,
        "see_sheath_energy_per_pulse_J": see_sheath_energy,
        "ion_target_energy_per_pulse_J": ion_target_energy,
        "plasma_potential_energy_per_pulse_J": plasma_pot_energy,
        "absorbed_fraction_of_electrical_energy": (
            absorbed_energy / elec_energy if elec_energy > 0.0 else 0.0
        ),
        "see_heating_fraction_of_absorbed_energy": (
            see_heating_energy / absorbed_energy if absorbed_energy > 0.0 else 0.0
        ),
        "see_sheath_fraction_of_electrical_energy": (
            see_sheath_energy / elec_energy if elec_energy > 0.0 else 0.0
        ),
        "ion_target_fraction_of_electrical_energy": (
            ion_target_energy / elec_energy if elec_energy > 0.0 else 0.0
        ),
        "plasma_potential_fraction_of_electrical_energy": (
            plasma_pot_energy / elec_energy if elec_energy > 0.0 else 0.0
        ),
        "within_rates_validity_fraction_all_zones": float(diagnostics["within_rates_validity"].mean()),
        "time_averaged_absorbed_power_W": absorbed_energy / period,
        "time_averaged_electrical_power_W": elec_energy / period,
        "waveform": model.waveform.to_dict(),
        "wall_time_s": float(wall_time),
        "nfev_total": int(total_nfev),
        "within_rates_validity": bool(diagnostics["within_rates_validity"].all()),
        "energy_integration_grid_points": int(fine_times.size),
        "ode_pulse_energy_input_J": float(final_closures["pulse_energy_input_J"]),
        "ode_pulse_energy_loss_J": float(final_closures["pulse_energy_loss_J"]),
        "fine_grid_vs_ode_input_relative_difference": float(
            abs(absorbed_energy - final_closures["pulse_energy_input_J"])
            / max(abs(absorbed_energy), abs(final_closures["pulse_energy_input_J"]), 1.0e-30)
        ),
    }

    return HipimsPeriodicSolution(
        waveform=model.waveform,
        period_s=float(period),
        time_s=times,
        states=final_states,
        state_names=IRM_STATE_NAMES,
        zone_ids=IRM_ZONE_IDS,
        diagnostics=diagnostics,
        cumulative_time_series=cumulative_frame,
        cumulative_names=IRM_CUMULATIVE_NAMES,
        period_summaries=summaries,
        period_metrics=period_metrics,
        summary=summary,
        initial_state=final_start,
        final_state=final_end,
        converged=True,
        n_periods=int(len(period_rows)),
        periodic_tolerance=tolerance,
        closure_tolerance=closure_tol,
        rtol=rtol_value,
        final_rtol=float(min(final_rtol_value, rtol_value)),
        method=str(method),
        total_nfev=int(total_nfev),
        final_nfev=int(final_nfev),
        message=str(message),
        wall_time_s=float(wall_time),
    )
