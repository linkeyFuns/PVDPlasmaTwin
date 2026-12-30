"""Steady-state and transient solvers for the Phase 1 pure-Ar global model (W3).

Numerical strategy
------------------
- Steady state: bounded nonlinear least squares in log-state coordinates
  (densities, excited pool and electron energy density stay strictly positive),
  with residual rows scaled by physical balance terms.  Generated physically
  motivated initial guesses are tried if the user guess fails; a log-state
  polish step is applied when needed.  Linear stability uses the model Jacobian.
- Transient: implicit/multi-step ``solve_ivp`` integration.  When all initial
  state components are positive, integration is performed in log-state
  coordinates; when Ar* starts at exactly zero, physical coordinates are used.
  Optional cumulative diagnostic states (particle source/wall loss, energy
  input/loss) give direct transient closure errors.

This module is a numerical solver layer; it does not add new physical closures.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
import math
import warnings
from typing import Any, Sequence

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

from pvdplasmatwin.constants import ELEMENTARY_CHARGE_C
from pvdplasmatwin.data.rates import RateDataset, RateIntegrationWarning
from pvdplasmatwin.discharge.global_ar import (
    ArGlobalModel,
    ArGlobalParameters,
    GlobalModelDiagnostics,
)

DEFAULT_STEADY_RESIDUAL_TOLERANCE = 1.0e-8
DEFAULT_STEADY_LOG_SPAN = 8.0
DEFAULT_STEADY_MAX_NFEV = 300
DEFAULT_TRANSIENT_RTOL = 1.0e-7
DEFAULT_TRANSIENT_MAX_STEP = np.inf

STEADY_SCAN_PARAMETERS = frozenset(
    {
        "absorbed_power_W",
        "gas_pressure_Pa",
        "gas_exchange_frequency_per_s",
        "effective_wall_loss_area_m2",
        "volume_m3",
        "edge_to_center_ratio",
        "wall_kinetic_energy_factor",
        "wall_sheath_energy_eV",
        "star_quench_frequency_per_s",
    }
)


class SteadySolveError(RuntimeError):
    """No positive steady state met the residual tolerance."""


class TransientSolveError(RuntimeError):
    """Transient integration failed."""


@dataclass(frozen=True)
class SteadySolution:
    state: np.ndarray
    electron_temperature_eV: float
    mean_electron_energy_eV: float
    absorbed_power_W: float
    relative_residual: float
    residual_tolerance: float
    success: bool
    message: str
    nfev: int
    stable: bool
    eigenvalues: np.ndarray
    max_real_eigenvalue: float
    diagnostics: GlobalModelDiagnostics

    def to_row(self) -> dict[str, Any]:
        d = self.diagnostics
        return {
            "success": self.success,
            "message": self.message,
            "nfev": self.nfev,
            "relative_residual": self.relative_residual,
            "stable": self.stable,
            "max_real_eigenvalue_per_s": self.max_real_eigenvalue,
            "electron_density_m3": float(self.state[0]),
            "ground_ar_density_m3": float(self.state[1]),
            "excited_ar_density_m3": float(d.excited_ar_density_m3),
            "electron_energy_density_J_m3": float(self.state[-1]),
            "electron_temperature_eV": self.electron_temperature_eV,
            "mean_electron_energy_eV": self.mean_electron_energy_eV,
            "total_argon_density_m3": d.total_argon_density_m3,
            "absorbed_power_W": self.absorbed_power_W,
            "absorbed_power_density_W_m3": d.absorbed_power_density_W_m3,
            "total_loss_power_density_W_m3": d.total_loss_power_W_m3,
            "inelastic_ground_power_density_W_m3": d.inelastic_ground_power_W_m3,
            "stepwise_inelastic_power_density_W_m3": d.stepwise_inelastic_power_W_m3,
            "elastic_power_density_W_m3": d.elastic_power_W_m3,
            "wall_power_density_W_m3": d.wall_power_W_m3,
            "wall_loss_frequency_per_s": d.wall_loss_frequency_per_s,
            "electron_particle_source_m3_s": d.electron_particle_source_m3_s,
            "electron_wall_loss_m3_s": d.electron_wall_loss_m3_s,
            "argon_refill_m3_s": d.ground_refill_m3_s,
            "within_rates_validity": d.within_rates_validity,
        }


@dataclass(frozen=True)
class TransientSolution:
    time_s: np.ndarray
    states: np.ndarray
    state_names: tuple[str, ...]
    electron_temperature_eV: np.ndarray
    mean_electron_energy_eV: np.ndarray
    cumulative_source_m3: np.ndarray | None
    cumulative_wall_loss_m3: np.ndarray | None
    cumulative_energy_in_J_m3: np.ndarray | None
    cumulative_energy_loss_J_m3: np.ndarray | None
    particle_balance_error_m3: np.ndarray | None
    energy_balance_error_J_m3: np.ndarray | None
    particle_closure_relative: np.ndarray | None
    energy_closure_relative: np.ndarray | None
    success: bool
    message: str
    nfev: int
    method: str
    rtol: float
    atol: np.ndarray
    max_step: float
    used_log_state: bool
    initial_state: np.ndarray

    @property
    def final_state(self) -> np.ndarray:
        return self.states[-1]

    @property
    def final_electron_temperature_eV(self) -> float:
        return float(self.electron_temperature_eV[-1])

    def to_frame(self) -> pd.DataFrame:
        data: dict[str, Any] = {"time_s": self.time_s}
        for index, name in enumerate(self.state_names):
            data[name] = self.states[:, index]
        data["electron_temperature_eV"] = self.electron_temperature_eV
        data["mean_electron_energy_eV"] = self.mean_electron_energy_eV
        if self.cumulative_source_m3 is not None:
            data["cumulative_source_m3"] = self.cumulative_source_m3
            data["cumulative_wall_loss_m3"] = self.cumulative_wall_loss_m3
            data["cumulative_energy_in_J_m3"] = self.cumulative_energy_in_J_m3
            data["cumulative_energy_loss_J_m3"] = self.cumulative_energy_loss_J_m3
            data["particle_balance_error_m3"] = self.particle_balance_error_m3
            data["energy_balance_error_J_m3"] = self.energy_balance_error_J_m3
            data["particle_closure_relative"] = self.particle_closure_relative
            data["energy_closure_relative"] = self.energy_closure_relative
        return pd.DataFrame(data)


# ---------------------------------------------------------------------------
# Shared helpers
# ---------------------------------------------------------------------------


def _validate_model(model: ArGlobalModel) -> ArGlobalModel:
    if not isinstance(model, ArGlobalModel):
        raise TypeError("model must be an ArGlobalModel")
    return model


def _row_scales(model: ArGlobalModel, y: np.ndarray) -> np.ndarray:
    """Physical scale of each balance row at state y (used for row scaling)."""
    _, terms = model.rhs_and_balance(0.0, y)
    scales = [
        max(abs(terms["source_e"]), abs(terms["wall_loss"]), 1.0),
        max(
            abs(terms["refill"]),
            terms["ground_ion_loss"],
            terms["ground_exc_loss"],
            abs(terms["wall_loss"]),
            abs(terms["star_quench_return"]),
            1.0,
        ),
    ]
    if model.include_excited_pool:
        scales.append(
            max(
                terms["ground_exc_loss"],
                terms["star_stepwise_loss"],
                abs(terms["star_quench_return"]),
                1.0,
            )
        )
    scales.append(max(abs(terms["p_abs_density"]), terms["total_loss"], 1.0))
    return np.asarray(scales, dtype=float)


def _relative_residual(model: ArGlobalModel, y: np.ndarray, rhs: np.ndarray | None = None) -> float:
    if rhs is None:
        rhs = model.rhs(0.0, y)
    scales = _row_scales(model, y)
    return float(np.max(np.abs(rhs) / scales))


def _process_energy_losses(model: ArGlobalModel) -> tuple[float, float, float]:
    p = model.params
    e_iz = model.rates.process(p.ionization_process_id).energy_loss_eV
    e_exc = model.rates.process(p.excitation_process_id).energy_loss_eV
    e_sw = 0.0
    if p.stepwise_ionization_process_id is not None:
        e_sw = model.rates.process(p.stepwise_ionization_process_id).energy_loss_eV
    return e_iz, e_exc, e_sw


def _candidate_guesses(
    model: ArGlobalModel,
    initial_guess: np.ndarray | None,
    te_guesses: Sequence[float] | None,
) -> list[np.ndarray]:
    guesses: list[np.ndarray] = []
    if initial_guess is not None:
        guess = np.asarray(initial_guess, dtype=float)
        # Validate the user guess explicitly; invalid user input is an error, not a fallback.
        model.rhs_and_balance(0.0, guess)
        guesses.append(guess.copy())

    p = model.params
    if te_guesses is None:
        if model.rates_validity_electron_temperature_eV is not None:
            lo, hi = model.rates_validity_electron_temperature_eV
            te_list = list(np.linspace(lo, hi, 5))
        else:
            te_list = [1.5, 2.5, 3.5, 5.0]
    else:
        te_list = [float(v) for v in te_guesses]
    valid_tes = [te for te in te_list if math.isfinite(te) and te > 0.0]
    if not valid_tes:
        raise ValueError("te_guesses must contain at least one finite positive temperature")
    e_iz, e_exc, _ = _process_energy_losses(model)
    n_res = p.reservoir_density_m3
    p_density = p.absorbed_power_W / p.volume_m3
    for te in valid_tes:
        rates = model.rate_coefficients(te)
        denom = n_res * ELEMENTARY_CHARGE_C * (rates["ionization"] * e_iz + rates["excitation"] * e_exc)
        n_e0 = p_density / denom if denom > 0.0 else 1.0e16
        n_e0 = float(np.clip(n_e0, 1.0e10, 1.0e23))
        w0 = 1.5 * n_e0 * ELEMENTARY_CHARGE_C * te
        if model.include_excited_pool:
            nu_q = p.star_quench_frequency_per_s
            sink_rate = rates["stepwise"] * n_e0 + nu_q
            n_star0 = rates["excitation"] * n_e0 * n_res / sink_rate if sink_rate > 0.0 else 0.0
            n_star0 = max(n_star0, max(n_e0 * 1.0e-12, 1.0))
            guess = np.array([n_e0, n_res, n_star0, w0], dtype=float)
        else:
            guess = np.array([n_e0, n_res, w0], dtype=float)
        try:
            model.rhs_and_balance(0.0, guess)
        except ValueError:
            continue
        # Skip exact duplicates of guesses already queued (e.g. user guess equals generated).
        if not any(np.allclose(np.log(guess), np.log(existing), rtol=0.0, atol=1.0e-9) for existing in guesses):
            guesses.append(guess)
    return guesses


def _least_squares_steady(
    model: ArGlobalModel,
    y0: np.ndarray,
    scales: np.ndarray,
    *,
    log_span: float,
    max_nfev: int,
) -> tuple[np.ndarray, float, int, str]:
    z0 = np.log(y0)
    lower = z0 - log_span
    upper = z0 + log_span

    def objective(z: np.ndarray) -> np.ndarray:
        y = np.exp(z)
        return model.rhs(0.0, y) / scales

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RateIntegrationWarning)
        result = least_squares(
            objective,
            z0,
            bounds=(lower, upper),
            method="trf",
            x_scale="jac",
            ftol=1.0e-13,
            xtol=1.0e-13,
            gtol=1.0e-13,
            max_nfev=max_nfev,
        )
    y = np.exp(result.x)
    relative = _relative_residual(model, y)
    return y, relative, int(result.nfev), str(result.message)


# ---------------------------------------------------------------------------
# Steady-state solver
# ---------------------------------------------------------------------------


def solve_steady(
    model: ArGlobalModel,
    *,
    initial_guess: np.ndarray | None = None,
    te_guesses: Sequence[float] | None = None,
    residual_tolerance: float = DEFAULT_STEADY_RESIDUAL_TOLERANCE,
    log_span: float = DEFAULT_STEADY_LOG_SPAN,
    max_nfev: int = DEFAULT_STEADY_MAX_NFEV,
) -> SteadySolution:
    """Find a positive steady state with relative balance residual <= tolerance.

    For the Phase 1 pure-Ar model the positive steady state in the tested domain is
    treated as unique; attempts return the first converged, polished root.
    """
    model = _validate_model(model)
    tol = float(residual_tolerance)
    if not math.isfinite(tol) or tol <= 0.0:
        raise ValueError("residual_tolerance must be finite and > 0")
    span = float(log_span)
    if not math.isfinite(span) or span <= 0.0:
        raise ValueError("log_span must be finite and > 0")
    if int(max_nfev) < 10:
        raise ValueError("max_nfev must be >= 10")
    if model.params.absorbed_power_W <= 0.0:
        raise SteadySolveError(
            "absorbed_power_W must be > 0 for a positive steady discharge; "
            "zero power has no positive steady state"
        )

    guesses = _candidate_guesses(model, initial_guess, te_guesses)
    if not guesses:
        raise SteadySolveError("no valid initial guess could be constructed")

    total_nfev = 0
    best: tuple[float, np.ndarray, str] | None = None
    for guess in guesses:
        scales = _row_scales(model, guess)
        try:
            y, relative, nfev, message = _least_squares_steady(
                model, guess, scales, log_span=span, max_nfev=int(max_nfev)
            )
            total_nfev += nfev
            # Polish with scales refreshed at the candidate root if tolerance is not yet met.
            if relative > tol:
                scales2 = _row_scales(model, y)
                y2, rel2, nfev2, message2 = _least_squares_steady(
                    model, y, scales2, log_span=max(2.0, 0.5 * span), max_nfev=int(max_nfev)
                )
                total_nfev += nfev2
                y, relative, message = y2, rel2, f"{message2} (polished)"
        except (ValueError, FloatingPointError) as exc:
            best = (float("inf"), guess, f"attempt failed: {exc}") if best is None else best
            continue
        if np.all(np.isfinite(y)) and relative <= tol:
            rhs = model.rhs(0.0, y)
            jac = model.jacobian(0.0, y)
            eigenvalues = np.linalg.eigvals(jac)
            max_real = float(np.max(eigenvalues.real))
            diag = model.diagnostics(y)
            quantities = model.state_quantities(y)
            return SteadySolution(
                state=y,
                electron_temperature_eV=float(quantities["electron_temperature_eV"]),
                mean_electron_energy_eV=float(quantities["mean_electron_energy_eV"]),
                absorbed_power_W=float(model.params.absorbed_power_W),
                relative_residual=float(relative),
                residual_tolerance=tol,
                success=True,
                message=f"{message}; {len(guesses)} candidate guess(es) queued",
                nfev=total_nfev,
                stable=bool(max_real < 0.0),
                eigenvalues=eigenvalues,
                max_real_eigenvalue=max_real,
                diagnostics=diag,
            )
        if best is None or relative < best[0]:
            best = (relative, y, message)

    rel_txt = "n/a" if best is None else f"{best[0]:.3e}"
    raise SteadySolveError(
        f"steady solver failed for absorbed_power_W={model.params.absorbed_power_W:g}, "
        f"gas_pressure_Pa={model.params.gas_pressure_Pa:g}: best relative residual {rel_txt} "
        f"> tolerance {tol:g} ({len(guesses)} attempt(s))"
    )


def run_steady_scan(
    rates: RateDataset,
    base_params: ArGlobalParameters,
    parameter: str,
    values: Sequence[float],
    *,
    initial_guess: np.ndarray | None = None,
    residual_tolerance: float = DEFAULT_STEADY_RESIDUAL_TOLERANCE,
    log_span: float = DEFAULT_STEADY_LOG_SPAN,
    max_nfev: int = DEFAULT_STEADY_MAX_NFEV,
) -> pd.DataFrame:
    """Scan one parameter with steady continuation; failed points are recorded, not raised."""
    if parameter not in STEADY_SCAN_PARAMETERS:
        raise ValueError(
            f"unsupported scan parameter {parameter!r}; supported: {sorted(STEADY_SCAN_PARAMETERS)}"
        )
    grid = np.asarray(values, dtype=float)
    if grid.ndim != 1 or grid.size == 0 or np.any(~np.isfinite(grid)):
        raise ValueError("values must be a non-empty 1-D finite sequence")
    rows: list[dict[str, Any]] = []
    previous_state = None if initial_guess is None else np.asarray(initial_guess, dtype=float)
    for value in grid:
        candidate_params = replace(base_params, **{parameter: float(value)})
        model = ArGlobalModel(rates, candidate_params)
        try:
            solution = solve_steady(
                model,
                initial_guess=previous_state,
                residual_tolerance=residual_tolerance,
                log_span=log_span,
                max_nfev=max_nfev,
            )
            row = solution.to_row()
            row.update({"parameter": parameter, "value": float(value), "success": True})
            previous_state = solution.state
        except SteadySolveError as exc:
            row = {
                "parameter": parameter,
                "value": float(value),
                "success": False,
                "message": str(exc),
            }
        rows.append(row)
    frame = pd.DataFrame(rows)
    front = ["parameter", "value", "success", "message"]
    return frame[front + [column for column in frame.columns if column not in front]]


# ---------------------------------------------------------------------------
# Transient solver
# ---------------------------------------------------------------------------


def _default_atol(
    model: ArGlobalModel,
    y0: np.ndarray,
    used_log_state: bool,
    track_conservation: bool,
) -> np.ndarray:
    k = model.state_size
    if used_log_state and track_conservation:
        return np.concatenate([np.full(k, 1.0e-10), np.array([1.0e3, 1.0e3, 1.0e-12, 1.0e-12])])
    if used_log_state:
        return np.full(k, 1.0e-10)
    base = np.maximum(np.abs(y0) * 1.0e-12, 1.0e-12)
    if track_conservation:
        return np.concatenate([base, np.array([1.0e3, 1.0e3, 1.0e-12, 1.0e-12])])
    return base


def simulate_transient(
    model: ArGlobalModel,
    initial_state,
    time_s: Sequence[float],
    *,
    method: str = "Radau",
    rtol: float = DEFAULT_TRANSIENT_RTOL,
    atol: float | Sequence[float] | None = None,
    max_step: float = DEFAULT_TRANSIENT_MAX_STEP,
    track_conservation: bool = True,
) -> TransientSolution:
    """Integrate the global model from ``initial_state`` over ``time_s``.

    If ``track_conservation`` is True, four cumulative diagnostic states are
    integrated alongside the physical state so particle and electron-energy
    closure errors can be evaluated without post-hoc quadrature.
    """
    model = _validate_model(model)
    y0 = np.asarray(initial_state, dtype=float)
    model.rhs_and_balance(0.0, y0)  # validates shape/physical domain
    y0 = y0.copy()
    times = np.asarray(time_s, dtype=float)
    if times.ndim != 1 or times.size == 0:
        raise ValueError("time_s must be a non-empty 1-D sequence")
    if np.any(~np.isfinite(times)) or times[0] < 0.0 or (times.size > 1 and np.any(np.diff(times) <= 0.0)):
        raise ValueError("time_s must be finite, non-negative and strictly increasing")
    rtol_value = float(rtol)
    if not math.isfinite(rtol_value) or rtol_value <= 0.0:
        raise ValueError("rtol must be finite and > 0")
    max_step_value = float(max_step)
    if math.isnan(max_step_value) or max_step_value <= 0.0:
        raise ValueError("max_step must be > 0 (use inf for no limit)")

    k = model.state_size
    used_log_state = bool(np.all(y0 > 0.0))
    t_end = float(times[-1])

    if atol is None:
        atol_vec = _default_atol(model, y0, used_log_state, track_conservation)
    elif np.ndim(atol) == 0:
        atol_scalar = float(atol)
        if not math.isfinite(atol_scalar) or atol_scalar <= 0.0:
            raise ValueError("atol must be finite and > 0")
        total_dim = k + (4 if track_conservation else 0)
        atol_vec = np.full(total_dim, atol_scalar, dtype=float)
    else:
        atol_vec = np.asarray(atol, dtype=float)
        total_dim = k + (4 if track_conservation else 0)
        if atol_vec.shape != (total_dim,):
            raise ValueError(f"atol sequence must have length {total_dim} for the integrated state")
        if np.any(~np.isfinite(atol_vec)) or np.any(atol_vec <= 0.0):
            raise ValueError("atol entries must be finite and > 0")

    if t_end <= 0.0:
        # Single output at t=0: return the initial state with zero cumulative diagnostics.
        states_out = y0[None, :]
        te = 2.0 * states_out[:, -1] / (3.0 * ELEMENTARY_CHARGE_C * states_out[:, 0])
        zeros = np.zeros(1, dtype=float)
        if track_conservation:
            src = wall = ein = eloss = zeros
            pb_err = np.zeros(1)
            eb_err = np.zeros(1)
            pb_rel = np.zeros(1)
            eb_rel = np.zeros(1)
        else:
            src = wall = ein = eloss = pb_err = eb_err = pb_rel = eb_rel = None
        return TransientSolution(
            time_s=times.copy(),
            states=states_out,
            state_names=model.state_names,
            electron_temperature_eV=te,
            mean_electron_energy_eV=1.5 * te,
            cumulative_source_m3=src,
            cumulative_wall_loss_m3=wall,
            cumulative_energy_in_J_m3=ein,
            cumulative_energy_loss_J_m3=eloss,
            particle_balance_error_m3=pb_err,
            energy_balance_error_J_m3=eb_err,
            particle_closure_relative=pb_rel,
            energy_closure_relative=eb_rel,
            success=True,
            message="initial state only (t_end=0)",
            nfev=0,
            method=method,
            rtol=rtol_value,
            atol=atol_vec,
            max_step=max_step_value,
            used_log_state=used_log_state,
            initial_state=y0,
        )

    if track_conservation:
        zeros = np.zeros(4, dtype=float)
        if used_log_state:
            q0 = np.concatenate([np.log(y0), zeros])

            def ext_rhs(t: float, q: np.ndarray) -> np.ndarray:
                y = np.exp(q[:k])
                rhs, terms = model.rhs_and_balance(t, y)
                return np.concatenate(
                    [
                        rhs / y,
                        np.array(
                            [terms["source_e"], terms["wall_loss"], terms["p_abs_density"], terms["total_loss"]],
                            dtype=float,
                        ),
                    ]
                )
        else:
            q0 = np.concatenate([y0, zeros])

            def ext_rhs(t: float, q: np.ndarray) -> np.ndarray:
                y = q[:k]
                rhs, terms = model.rhs_and_balance(t, y)
                return np.concatenate(
                    [
                        rhs,
                        np.array(
                            [terms["source_e"], terms["wall_loss"], terms["p_abs_density"], terms["total_loss"]],
                            dtype=float,
                        ),
                    ]
                )

        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RateIntegrationWarning)
                sol = solve_ivp(
                    ext_rhs,
                    (0.0, t_end),
                    q0,
                    method=method,
                    t_eval=times,
                    rtol=rtol_value,
                    atol=atol_vec,
                    max_step=max_step_value,
                )
        except Exception as exc:  # noqa: BLE001
            raise TransientSolveError(f"transient integration failed: {exc}") from exc
        if not sol.success:
            raise TransientSolveError(f"transient integration failed: {sol.message}")
        q_out = np.asarray(sol.y, dtype=float).T
        states_out = np.exp(q_out[:, :k]) if used_log_state else q_out[:, :k]
        cumulative = q_out[:, k:]
        cum_source = cumulative[:, 0]
        cum_wall_loss = cumulative[:, 1]
        cum_energy_in = cumulative[:, 2]
        cum_energy_loss = cumulative[:, 3]
        particle_err = (states_out[:, 0] - y0[0]) - (cum_source - cum_wall_loss)
        energy_err = (states_out[:, -1] - y0[-1]) - (cum_energy_in - cum_energy_loss)
        particle_scale = np.maximum.reduce(
            [np.abs(states_out[:, 0]), np.abs(cum_source), np.abs(cum_wall_loss), np.ones(times.size)]
        )
        energy_scale = np.maximum.reduce(
            [np.abs(states_out[:, -1]), np.abs(cum_energy_in), np.abs(cum_energy_loss), np.ones(times.size)]
        )
        particle_rel = np.abs(particle_err) / particle_scale
        energy_rel = np.abs(energy_err) / energy_scale
        nfev = int(sol.nfev)
        message = str(sol.message)
    else:
        if used_log_state:

            def log_rhs(t: float, z: np.ndarray) -> np.ndarray:
                y = np.exp(z)
                return model.rhs(t, y) / y

            q0 = np.log(y0)

            def log_jac(t: float, z: np.ndarray) -> np.ndarray:
                y = np.exp(z)
                jac = model.jacobian(t, y)
                rhs = model.rhs(t, y)
                scale = np.maximum(y, 1.0e-300)
                # d(f_i(y)/y_i)/d(ln y_j) = J_ij y_j / y_i - (f_i / y_i) delta_ij
                return jac * (scale[None, :] / scale[:, None]) - np.diag(rhs / scale)

            rhs_fun, jac_fun = log_rhs, log_jac
        else:
            q0 = y0.copy()
            rhs_fun, jac_fun = model.rhs, model.jacobian
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RateIntegrationWarning)
                sol = solve_ivp(
                    rhs_fun,
                    (0.0, t_end),
                    q0,
                    method=method,
                    t_eval=times,
                    jac=jac_fun,
                    rtol=rtol_value,
                    atol=atol_vec,
                    max_step=max_step_value,
                )
        except Exception as exc:  # noqa: BLE001
            raise TransientSolveError(f"transient integration failed: {exc}") from exc
        if not sol.success:
            raise TransientSolveError(f"transient integration failed: {sol.message}")
        q_out = np.asarray(sol.y, dtype=float).T
        states_out = np.exp(q_out) if used_log_state else q_out
        cum_source = cum_wall_loss = cum_energy_in = cum_energy_loss = None
        particle_err = energy_err = particle_rel = energy_rel = None
        nfev = int(sol.nfev)
        message = str(sol.message)

    states_out = np.atleast_2d(states_out)
    te = 2.0 * states_out[:, -1] / (3.0 * ELEMENTARY_CHARGE_C * states_out[:, 0])
    return TransientSolution(
        time_s=times.copy(),
        states=states_out,
        state_names=model.state_names,
        electron_temperature_eV=te,
        mean_electron_energy_eV=1.5 * te,
        cumulative_source_m3=cum_source,
        cumulative_wall_loss_m3=cum_wall_loss,
        cumulative_energy_in_J_m3=cum_energy_in,
        cumulative_energy_loss_J_m3=cum_energy_loss,
        particle_balance_error_m3=particle_err,
        energy_balance_error_J_m3=energy_err,
        particle_closure_relative=particle_rel,
        energy_closure_relative=energy_rel,
        success=True,
        message=message,
        nfev=nfev,
        method=method,
        rtol=rtol_value,
        atol=atol_vec,
        max_step=max_step_value,
        used_log_state=used_log_state,
        initial_state=y0,
    )


def steady_transient_consistency(
    model: ArGlobalModel,
    steady: SteadySolution,
    duration_s: float,
    *,
    method: str = "Radau",
    rtol: float = DEFAULT_TRANSIENT_RTOL,
    max_step: float = DEFAULT_TRANSIENT_MAX_STEP,
) -> dict[str, Any]:
    """Integrate a long hold from a steady state and report deviations from it."""
    model = _validate_model(model)
    if not isinstance(steady, SteadySolution):
        raise TypeError("steady must be a SteadySolution")
    duration = float(duration_s)
    if not math.isfinite(duration) or duration <= 0.0:
        raise ValueError("duration_s must be finite and > 0")
    transient = simulate_transient(
        model,
        steady.state,
        [0.0, duration],
        method=method,
        rtol=rtol,
        max_step=max_step,
        track_conservation=True,
    )
    final = transient.final_state
    reference = steady.state
    denom = np.maximum(np.abs(reference), 1.0)
    relative_errors = np.abs(final - reference) / denom
    result: dict[str, Any] = {
        "duration_s": duration,
        "final_state": final,
        "abs_state_errors": np.abs(final - reference),
        "relative_state_errors": relative_errors,
        "max_relative_state_error": float(np.max(relative_errors)),
        "electron_temperature_eV": transient.final_electron_temperature_eV,
        "electron_temperature_error_eV": float(
            abs(transient.final_electron_temperature_eV - steady.electron_temperature_eV)
        ),
        "final_particle_closure_relative": float(transient.particle_closure_relative[-1]),
        "final_energy_closure_relative": float(transient.energy_closure_relative[-1]),
        "nfev": transient.nfev,
    }
    names = model.state_names
    for index, name in enumerate(names):
        result[f"{name}_relative_error"] = float(relative_errors[index])
    return result
