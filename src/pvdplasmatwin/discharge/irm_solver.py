"""Periodic steady-state solver for the Phase 3 two-zone HiPIMS IRM."""

from __future__ import annotations

from dataclasses import dataclass
import math
from pathlib import Path
import time as _time
from typing import Any, Callable, Mapping, Sequence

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
NONPHYSICAL_MIN_ELECTRON_DENSITY_M3 = 1.0e8
NONPHYSICAL_MIN_ELECTRON_TEMPERATURE_EV = 5.0e-3
LOG_STATE_ATOL = 1.0e-9
CUMULATIVE_PARTICLE_ATOL = 1.0e6
CUMULATIVE_ENERGY_ATOL = 1.0e-10


class HipimsPeriodicSolveError(RuntimeError):
    """Periodic steady-state iteration failed to converge or integration failed.

    The exception carries a pre-failure snapshot when available so callers can
    log non-convergence or non-physical operating conditions without losing the
    last physical state.
    """

    def __init__(
        self,
        message: str,
        *,
        last_state: Sequence[float] | np.ndarray | None = None,
        last_time_s: float | None = None,
        period_index: int | None = None,
        event: str | None = None,
        period_rows: Sequence[Mapping[str, Any]] | None = None,
        period_closure: Mapping[str, Any] | None = None,
    ) -> None:
        super().__init__(str(message))
        self.last_state = None if last_state is None else np.asarray(last_state, dtype=float).copy()
        self.last_time_s = None if last_time_s is None else float(last_time_s)
        self.period_index = None if period_index is None else int(period_index)
        self.event = None if event is None else str(event)
        self.period_rows = [dict(row) for row in (period_rows or [])]
        self.period_closure = None if period_closure is None else dict(period_closure)


def failure_snapshot(error: BaseException) -> dict[str, Any]:
    """Serialisable snapshot of a periodic-solve failure."""
    if not isinstance(error, HipimsPeriodicSolveError):
        return {"error_type": type(error).__name__, "message": str(error)}
    state = None if error.last_state is None else [float(v) for v in error.last_state]
    return {
        "error_type": type(error).__name__,
        "message": str(error),
        "period_index": error.period_index,
        "last_time_s": error.last_time_s,
        "event": error.event,
        "last_state": state,
        "state_names": list(IRM_STATE_NAMES) if state is not None else [],
        "period_rows": error.period_rows,
        "last_period_closure": error.period_closure,
    }


def save_failure_snapshot(error: BaseException, path: str | Path) -> Path:
    """Write the pre-failure state/period diagnostics as JSON."""
    import json

    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(failure_snapshot(error), ensure_ascii=False, indent=2, default=str) + "\n", encoding="utf-8")
    return out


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
    te_floor = max(NONPHYSICAL_MIN_ELECTRON_TEMPERATURE_EV, 0.0)

    def _state_arrays(z: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        y = np.exp(np.clip(z[:10], -700.0, 700.0))
        ne_ir = y[1] + y[3]
        ne_b = y[6] + y[8]
        te_ir = (2.0 / (3.0 * 1.602176634e-19)) * y[4] / max(ne_ir, 1.0e-300)
        te_b = (2.0 / (3.0 * 1.602176634e-19)) * y[9] / max(ne_b, 1.0e-300)
        return y, np.array([ne_ir, ne_b]), np.array([te_ir, te_b])

    def density_floor_event(t: float, z: np.ndarray) -> float:
        _, ne, _ = _state_arrays(z)
        return float(np.min(ne) - NONPHYSICAL_MIN_ELECTRON_DENSITY_M3)

    def te_floor_event(t: float, z: np.ndarray) -> float:
        _, _, te = _state_arrays(z)
        return float(np.min(te) - te_floor)

    density_floor_event.terminal = True  # type: ignore[attr-defined]
    density_floor_event.direction = -1.0  # type: ignore[attr-defined]
    te_floor_event.terminal = True  # type: ignore[attr-defined]
    te_floor_event.direction = -1.0  # type: ignore[attr-defined]

    # Check the initial state before solving; events only fire on crossings.
    y_init, ne_init, te_init = _state_arrays(z0)
    if np.min(ne_init) <= NONPHYSICAL_MIN_ELECTRON_DENSITY_M3:
        raise HipimsPeriodicSolveError(
            f"non-physical state before integration: electron density {np.min(ne_init):.3e} m^-3 "
            f"<= floor {NONPHYSICAL_MIN_ELECTRON_DENSITY_M3:.1e} m^-3",
            last_state=y_init,
            last_time_s=0.0,
            event="electron_density_floor",
        )
    if np.min(te_init) <= te_floor:
        raise HipimsPeriodicSolveError(
            f"non-physical state before integration: electron temperature {np.min(te_init):.3e} eV "
            f"<= floor {te_floor:.3g} eV",
            last_state=y_init,
            last_time_s=0.0,
            event="electron_temperature_floor",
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
            events=[density_floor_event, te_floor_event],
        )
    except Exception as exc:  # solve_ivp can raise several integration errors
        raise HipimsPeriodicSolveError(
            f"periodic integration failed: {exc}", last_state=y0, last_time_s=0.0
        ) from exc
    if not result.success:
        last_state = None
        if getattr(result, "y", None) is not None and result.y.ndim == 2 and result.y.shape[0] >= 10 and result.y.shape[1] >= 1:
            last_state = np.exp(result.y[:10, -1])
        raise HipimsPeriodicSolveError(
            f"periodic integration failed: {result.message}",
            last_state=last_state,
            last_time_s=float(result.t[-1]) if result.t.size else None,
        )
    events = getattr(result, "t_events", None) or []
    event_names = ("electron_density_floor", "electron_temperature_floor")
    for event_index, event_times in enumerate(events):
        if event_times is not None and len(event_times) > 0:
            t_event = float(event_times[0])
            last_state = np.exp(result.y[:10, -1])
            raise HipimsPeriodicSolveError(
                f"non-physical operating condition detected: {event_names[event_index]} at t={t_event:.3e} s "
                f"(density floor={NONPHYSICAL_MIN_ELECTRON_DENSITY_M3:.1e} m^-3, Te floor={te_floor:.3g} eV)",
                last_state=last_state,
                last_time_s=t_event,
                event=event_names[event_index],
            )
    if result.y.ndim != 2 or result.y.shape[0] != 17:
        raise HipimsPeriodicSolveError("unexpected augmented solution shape", last_state=y0)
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
            last_state = exc.last_state if exc.last_state is not None else y
            raise HipimsPeriodicSolveError(
                f"period {period_index}/{max_p}: {exc}",
                last_state=last_state,
                last_time_s=exc.last_time_s,
                period_index=period_index,
                event=exc.event,
                period_rows=period_rows,
                period_closure=last_metrics,
            ) from exc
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
            f"max closure={last_closure:.3e} (tol {closure_tol:g})",
            last_state=final_end_state,
            last_time_s=float(period),
            period_index=int(len(period_rows)),
            period_rows=period_rows,
            period_closure=last_metrics,
        )

    # Final resolved period with tighter tolerance, starting from the converged end state.
    times = np.linspace(0.0, period, n_out)
    final_start = final_end_state.copy()
    try:
        final_states, final_cumulative, final_nfev, final_message = _integrate_one_period(
            model, final_start, rtol=min(final_rtol_value, rtol_value), t_eval=times, method=method
        )
    except HipimsPeriodicSolveError as exc:
        last_state = exc.last_state if exc.last_state is not None else final_start
        raise HipimsPeriodicSolveError(
            f"final resolved period: {exc}",
            last_state=last_state,
            last_time_s=exc.last_time_s,
            period_index=int(len(period_rows)),
            event=exc.event,
            period_rows=period_rows,
            period_closure=last_metrics,
        ) from exc
    total_nfev += final_nfev
    final_end = final_states[-1]
    final_closures = _period_closure_metrics(model, final_start, final_end, final_cumulative[-1])
    final_log_change = float(np.max(np.abs(np.log(final_end / final_start))))
    if final_closures["max_closure_relative"] > closure_tol:
        raise HipimsPeriodicSolveError(
            f"final resolved period closure {final_closures['max_closure_relative']:.3e} "
            f"exceeds tolerance {closure_tol:g}; tighten rtol/final_rtol",
            last_state=final_end,
            last_time_s=float(period),
            period_index=int(len(period_rows)),
            period_rows=period_rows,
            period_closure=final_closures,
        )
    if final_closures["pulse_energy_imbalance_relative"] > max(10.0 * closure_tol, 1.0e-5):
        raise HipimsPeriodicSolveError(
            f"final resolved period energy imbalance {final_closures['pulse_energy_imbalance_relative']:.3e} "
            "exceeds periodic energy tolerance",
            last_state=final_end,
            last_time_s=float(period),
            period_index=int(len(period_rows)),
            period_rows=period_rows,
            period_closure=final_closures,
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
    fine_ir_n_iA = np.maximum(
        PchipInterpolator(times, final_states[:, 1], extrapolate=True)(fine_times), 0.0
    )
    fine_ir_n_iM = np.maximum(
        PchipInterpolator(times, final_states[:, 3], extrapolate=True)(fine_times), 0.0
    )
    fine_te_ir = np.maximum(
        PchipInterpolator(times, diagnostics["Te_ir_eV"].to_numpy(), extrapolate=True)(fine_times), 0.0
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
    fine_effective_current = np.empty(fine_times.size)
    fine_bohm_supply = np.empty(fine_times.size)
    fine_current_limited = np.zeros(fine_times.size, dtype=bool)
    for index in range(fine_times.size):
        effective_current, bohm_supply, _ = model.effective_target_current(
            float(fine_voltage[index]),
            float(fine_current[index]),
            n_iA_ir=float(fine_ir_n_iA[index]),
            n_iM_ir=float(fine_ir_n_iM[index]),
            te_ir=float(fine_te_ir[index]),
            metal_ion_fraction=float(fine_metal_fraction[index]),
        )
        effective_current = float(effective_current)
        terms = model.electrical_terms(
            float(fine_voltage[index]),
            effective_current,
            metal_ion_fraction=float(fine_metal_fraction[index]),
        )
        fine_effective_current[index] = effective_current
        fine_bohm_supply[index] = float(bohm_supply)
        fine_current_limited[index] = bool(
            float(fine_current[index]) > 0.0
            and effective_current < float(fine_current[index]) - 1.0e-12 * max(float(fine_current[index]), 1.0)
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
    active_current_mask = fine_current > 0.0
    if np.any(active_current_mask):
        ratio_active = fine_bohm_supply[active_current_mask] / fine_current[active_current_mask]
        current_limited_fraction = float(np.mean(fine_current_limited[active_current_mask]))
        min_ratio_active = float(np.min(ratio_active))
        mean_ratio_active = float(np.mean(ratio_active))
    else:
        current_limited_fraction = 0.0
        min_ratio_active = float("nan")
        mean_ratio_active = float("nan")
    summary = {
        "period_s": float(period),
        "current_closure": str(model.params.current_closure),
        "current_limited_any": bool(np.any(fine_current_limited)),
        "current_limited_fraction_during_active_current": current_limited_fraction,
        "peak_input_current_A": float(np.max(fine_current)),
        "peak_effective_current_A": float(np.max(fine_effective_current)),
        "peak_bohm_supply_current_A": float(np.max(fine_bohm_supply)),
        "min_current_maintenance_ratio_during_active_current": min_ratio_active,
        "mean_current_maintenance_ratio_during_active_current": mean_ratio_active,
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
        "power_deposition_model": str(model.params.power_deposition_model),
        "peak_fast_secondary_heating_power_W": float(
            (diagnostics["fast_secondary_ir_power_W"] + diagnostics["fast_secondary_bulk_power_W"]).max()
        ),
        "peak_bulk_thermal_heating_power_W": float(diagnostics["bulk_thermal_heating_power_W"].max()),
        "peak_ir_thermal_heating_power_W": float(diagnostics["ir_thermal_heating_power_W"].max()),
        "min_ne_ir_m3": float(diagnostics["n_e_ir"].min()),
        "min_ne_bulk_m3": float(diagnostics["n_e_bulk"].min()),
        "current_maintained_full_waveform": bool(current_limited_fraction == 0.0),
        "nonphysical_condition_detected": bool(not diagnostics["within_rates_validity"].all()),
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


@dataclass(frozen=True)
class ContinuationAttempt:
    parameter_value: float
    status: str
    converged: bool
    elapsed_s: float
    n_periods: int | None = None
    error_type: str | None = None
    error_message: str | None = None
    event: str | None = None
    period_index: int | None = None
    last_time_s: float | None = None
    last_state: tuple[float, ...] | None = None
    selected_summary: dict[str, Any] | None = None


@dataclass(frozen=True)
class ContinuationResult:
    attempts: tuple[ContinuationAttempt, ...]
    converged: bool
    start_parameter: float
    target_parameter: float
    reached_parameter: float
    last_converged_solution: HipimsPeriodicSolution | None
    last_converged_state: np.ndarray | None
    message: str


def solve_periodic_hipims_continuation(
    model_factory: Callable[[float], HipimsIrmModel],
    *,
    start: float,
    target: float,
    initial_state: Sequence[float] | None = None,
    initial_step: float | None = None,
    min_step: float | None = None,
    max_step: float | None = None,
    max_total_attempts: int = 200,
    solve_kwargs: Mapping[str, Any] | None = None,
) -> ContinuationResult:
    """Sequential parameter continuation with step halving and state carry-over.

    At each accepted continuation step the converged end state is used as the
    initial state for the next parameter value.  Failed steps halve the step
    and record the error's pre-failure state snapshot instead of silently
    discarding it.  ``converged`` is true only when ``target`` itself is reached.
    """
    start_value = float(start)
    target_value = float(target)
    if not (math.isfinite(start_value) and math.isfinite(target_value)):
        raise ValueError("start and target must be finite")
    if max_total_attempts < 1:
        raise ValueError("max_total_attempts must be >= 1")
    kwargs = dict(solve_kwargs or {})
    span = abs(target_value - start_value)
    if start_value == target_value:
        default_step = 1.0
    else:
        default_step = span / 8.0
    step = float(initial_step) if initial_step is not None else default_step
    min_step_value = float(min_step) if min_step is not None else max(span / 1000.0, 1.0e-6)
    max_step_value = float(max_step) if max_step is not None else max(span / 2.0, step)
    if not (math.isfinite(step) and step > 0.0):
        raise ValueError("initial_step must be finite and > 0")
    if not (math.isfinite(min_step_value) and min_step_value > 0.0):
        raise ValueError("min_step must be finite and > 0")
    if not (math.isfinite(max_step_value) and max_step_value >= step):
        raise ValueError("max_step must be finite and >= initial_step")
    direction = 1.0 if target_value >= start_value else -1.0
    current_state = None if initial_state is None else np.asarray(initial_state, dtype=float).copy()
    last_solution: HipimsPeriodicSolution | None = None
    last_converged_parameter = start_value
    attempts: list[ContinuationAttempt] = []
    selected_keys = (
        "peak_Te_ir_eV",
        "min_Te_ir_eV",
        "peak_ne_ir_m3",
        "peak_metal_ion_fraction_ir",
        "peak_self_sputter_fraction",
        "peak_bohm_supply_current_A",
        "current_limited_any",
        "current_limited_fraction_during_active_current",
        "mean_current_maintenance_ratio_during_active_current",
        "min_current_maintenance_ratio_during_active_current",
        "absorbed_fraction_of_electrical_energy",
    )
    pending_target = start_value
    converged = False
    message = ""
    while len(attempts) < max_total_attempts:
        if not attempts:
            next_parameter = start_value
        else:
            if abs(target_value - pending_target) <= 1.0e-15 * max(1.0, abs(target_value)):
                converged = True
                message = f"continuation reached target parameter {target_value:g}"
                break
            remaining = abs(target_value - pending_target)
            if remaining <= step * (1.0 + 1.0e-12):
                next_parameter = target_value
            else:
                next_parameter = pending_target + direction * step
        t0 = _time.perf_counter()
        try:
            model = model_factory(float(next_parameter))
            if not isinstance(model, HipimsIrmModel):
                raise TypeError("model_factory must return a HipimsIrmModel")
            solution = solve_periodic_hipims(model, initial_state=current_state, **kwargs)
        except HipimsPeriodicSolveError as exc:
            snapshot_state = exc.last_state if exc.last_state is not None else current_state
            attempts.append(
                ContinuationAttempt(
                    parameter_value=float(next_parameter),
                    status="non_physical" if exc.event else "integration_failed_or_not_converged",
                    converged=False,
                    elapsed_s=_time.perf_counter() - t0,
                    n_periods=None,
                    error_type=type(exc).__name__,
                    error_message=str(exc),
                    event=exc.event,
                    period_index=exc.period_index,
                    last_time_s=exc.last_time_s,
                    last_state=None if snapshot_state is None else tuple(float(v) for v in snapshot_state),
                )
            )
            if len(attempts) == 1 and next_parameter == start_value:
                message = f"continuation baseline parameter {start_value:g} failed: {exc}"
                break
            step *= 0.5
            if step < min_step_value:
                message = (
                    f"continuation stopped before target {target_value:g}: failed at parameter {next_parameter:g} "
                    f"and step {step:.3e} < min_step {min_step_value:.3e}"
                )
                break
            continue
        except Exception as exc:
            attempts.append(
                ContinuationAttempt(
                    parameter_value=float(next_parameter),
                    status="error",
                    converged=False,
                    elapsed_s=_time.perf_counter() - t0,
                    error_type=type(exc).__name__,
                    error_message=str(exc),
                )
            )
            step *= 0.5
            if step < min_step_value:
                message = f"continuation stopped on error at parameter {next_parameter:g}: {exc}"
                break
            continue
        summary = {key: solution.summary.get(key) for key in selected_keys}
        attempts.append(
            ContinuationAttempt(
                parameter_value=float(next_parameter),
                status="converged",
                converged=True,
                elapsed_s=_time.perf_counter() - t0,
                n_periods=int(solution.n_periods),
                selected_summary=summary,
            )
        )
        last_solution = solution
        last_converged_parameter = float(next_parameter)
        current_state = solution.final_state.copy()
        pending_target = float(next_parameter)
        step = min(step * 1.5, max_step_value)
        if abs(target_value - pending_target) <= 1.0e-15 * max(1.0, abs(target_value)):
            converged = True
            message = f"continuation reached target parameter {target_value:g}"
            break
    else:
        message = f"continuation stopped after max_total_attempts={max_total_attempts}"
    if not converged and not message:
        message = "continuation did not reach target"
    return ContinuationResult(
        attempts=tuple(attempts),
        converged=bool(converged),
        start_parameter=start_value,
        target_parameter=target_value,
        reached_parameter=float(last_converged_parameter),
        last_converged_solution=last_solution,
        last_converged_state=current_state,
        message=message,
    )
