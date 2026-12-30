"""Steady/transient solvers and Mode B helpers for the Phase 2 Ar-metal model."""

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
from pvdplasmatwin.data.metal_targets import MetalTarget
from pvdplasmatwin.data.rates import RateDataset, RateIntegrationWarning
from pvdplasmatwin.discharge.global_ar_metal import (
    ArMetalDiagnostics,
    ArMetalGlobalModel,
    ArMetalParameters,
    dcms_electrical_operating_point,
)

DEFAULT_STEADY_RESIDUAL_TOLERANCE = 1.0e-8
DEFAULT_STEADY_LOG_SPAN = 8.0
DEFAULT_STEADY_MAX_NFEV = 400
DEFAULT_TRANSIENT_RTOL = 1.0e-7


class MetalSteadySolveError(RuntimeError):
    """No positive Ar-metal steady state met the residual tolerance."""


class MetalTransientSolveError(RuntimeError):
    """Ar-metal transient integration failed."""


@dataclass(frozen=True)
class ArMetalSteadySolution:
    state: np.ndarray
    electron_density_m3: float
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
    diagnostics: ArMetalDiagnostics

    def to_row(self) -> dict[str, Any]:
        d = self.diagnostics
        return {
            "success": self.success,
            "message": self.message,
            "nfev": self.nfev,
            "relative_residual": self.relative_residual,
            "stable": self.stable,
            "max_real_eigenvalue_per_s": self.max_real_eigenvalue,
            "electron_density_m3": self.electron_density_m3,
            "electron_temperature_eV": self.electron_temperature_eV,
            "mean_electron_energy_eV": self.mean_electron_energy_eV,
            "ground_ar_density_m3": float(self.state[0]),
            "ar_ion_density_m3": float(self.state[1]),
            "metal_neutral_density_m3": float(self.state[2]),
            "metal_ion_density_m3": float(self.state[3]),
            "electron_energy_density_J_m3": float(self.state[4]),
            "total_ar_density_m3": d.total_ar_density_m3,
            "total_metal_density_m3": d.total_metal_density_m3,
            "metal_ion_fraction": d.metal_ion_fraction,
            "metal_neutral_fraction_of_electrons": d.metal_neutral_fraction_of_electrons,
            "absorbed_power_W": self.absorbed_power_W,
            "absorbed_power_density_W_m3": d.absorbed_power_density_W_m3,
            "total_loss_power_density_W_m3": d.total_loss_W_m3,
            "p_inelastic_ar_W_m3": d.p_inelastic_ar_W_m3,
            "p_inelastic_metal_W_m3": d.p_inelastic_metal_W_m3,
            "p_elastic_ar_W_m3": d.p_elastic_ar_W_m3,
            "p_wall_W_m3": d.p_wall_W_m3,
            "ion_impact_energy_eV": d.ion_impact_energy_eV,
            "sputter_yield": d.sputter_yield,
            "secondary_electron_yield": d.secondary_electron_yield,
            "target_ion_flux_m2_s": d.target_ion_flux_m2_s,
            "target_ion_loss_per_volume_m3_s": d.target_ion_loss_per_volume_m3_s,
            "target_sputtered_metal_source_m3_s": d.target_sputtered_metal_source_m3_s,
            "target_current_from_flux_A": d.target_current_from_flux_A,
            "target_bohm_current_A": d.target_bohm_current_A,
            "target_current_ratio_bohm_to_measured": d.target_current_ratio_bohm_to_measured,
            "wall_loss_ar_m3_s": d.wall_loss_ar_m3_s,
            "wall_loss_metal_m3_s": d.wall_loss_metal_m3_s,
            "target_loss_ar_m3_s": d.target_loss_ar_m3_s,
            "target_loss_metal_m3_s": d.target_loss_metal_m3_s,
            "ionization_source_ar_m3_s": d.ionization_source_ar_m3_s,
            "ionization_source_metal_m3_s": d.ionization_source_metal_m3_s,
            "metal_total_loss_m3_s": d.metal_total_loss_m3_s,
            "within_rates_validity": d.within_rates_validity,
            "electron_particle_balance_residual_m3_s": d.electron_particle_balance_residual_m3_s,
            "argon_nuclei_balance_residual_m3_s": d.argon_nuclei_balance_residual_m3_s,
            "metal_nuclei_balance_residual_m3_s": d.metal_nuclei_balance_residual_m3_s,
            "electron_energy_balance_residual_W_m3": d.electron_energy_balance_residual_W_m3,
        }


@dataclass(frozen=True)
class ArMetalTransientSolution:
    time_s: np.ndarray
    states: np.ndarray
    state_names: tuple[str, ...]
    electron_density_m3: np.ndarray
    electron_temperature_eV: np.ndarray
    cumulative_electron_source_m3: np.ndarray
    cumulative_electron_loss_m3: np.ndarray
    cumulative_argon_exchange_m3: np.ndarray
    cumulative_metal_source_m3: np.ndarray
    cumulative_metal_loss_m3: np.ndarray
    cumulative_energy_in_J_m3: np.ndarray
    cumulative_energy_loss_J_m3: np.ndarray
    electron_particle_closure_error_m3: np.ndarray
    argon_nuclei_closure_error_m3: np.ndarray
    metal_nuclei_closure_error_m3: np.ndarray
    energy_closure_error_J_m3: np.ndarray
    electron_particle_closure_relative: np.ndarray
    argon_nuclei_closure_relative: np.ndarray
    metal_nuclei_closure_relative: np.ndarray
    energy_closure_relative: np.ndarray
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
        data["electron_density_m3"] = self.electron_density_m3
        data["electron_temperature_eV"] = self.electron_temperature_eV
        data["cumulative_electron_source_m3"] = self.cumulative_electron_source_m3
        data["cumulative_electron_loss_m3"] = self.cumulative_electron_loss_m3
        data["cumulative_argon_exchange_m3"] = self.cumulative_argon_exchange_m3
        data["cumulative_metal_source_m3"] = self.cumulative_metal_source_m3
        data["cumulative_metal_loss_m3"] = self.cumulative_metal_loss_m3
        data["cumulative_energy_in_J_m3"] = self.cumulative_energy_in_J_m3
        data["cumulative_energy_loss_J_m3"] = self.cumulative_energy_loss_J_m3
        data["electron_particle_closure_relative"] = self.electron_particle_closure_relative
        data["argon_nuclei_closure_relative"] = self.argon_nuclei_closure_relative
        data["metal_nuclei_closure_relative"] = self.metal_nuclei_closure_relative
        data["energy_closure_relative"] = self.energy_closure_relative
        return pd.DataFrame(data)


def _row_scales(model: ArMetalGlobalModel, y: np.ndarray) -> np.ndarray:
    _, terms = model.rhs_and_balance(0.0, y)
    return np.array(
        [
            max(
                abs(terms["refill"]),
                terms["ionization_source_ar"],
                abs(terms["f_ground_ar"]),
                1.0,
            ),
            max(
                terms["ionization_source_ar"],
                terms["wall_loss_ar"],
                terms["target_loss_ar"],
                1.0,
            ),
            max(
                terms["target_sputtered_metal_source"],
                terms["ionization_source_metal"],
                terms["metal_neutral_loss"],
                1.0,
            ),
            max(
                terms["ionization_source_metal"],
                terms["wall_loss_metal"],
                terms["target_loss_metal"],
                1.0,
            ),
            max(abs(terms["p_abs_density"]), terms["total_loss"], 1.0),
        ],
        dtype=float,
    )


def _relative_residual(model: ArMetalGlobalModel, y: np.ndarray) -> float:
    rhs = model.rhs(0.0, y)
    scales = _row_scales(model, y)
    return float(np.max(np.abs(rhs) / scales))


def _candidate_guesses(
    model: ArMetalGlobalModel,
    initial_guess: np.ndarray | None,
    te_guesses: Sequence[float] | None,
) -> list[np.ndarray]:
    guesses: list[np.ndarray] = []
    if initial_guess is not None:
        guess = np.asarray(initial_guess, dtype=float)
        model.rhs_and_balance(0.0, guess)
        guesses.append(guess.copy())

    p = model.params
    if te_guesses is None:
        validity = model.rates_validity_electron_temperature_eV
        te_list = list(np.linspace(validity[0], validity[1], 5)) if validity else [1.5, 2.5, 3.5, 5.0]
    else:
        te_list = [float(v) for v in te_guesses]
    valid_tes = [te for te in te_list if math.isfinite(te) and te > 0.0]
    if not valid_tes:
        raise ValueError("te_guesses must contain at least one finite positive temperature")

    n_res = p.reservoir_density_m3
    p_density = p.absorbed_power_W / p.volume_m3
    r_t = model.target_loss_per_volume_m3_s
    s_m = model.metal_source_per_volume_m3_s
    energy_loss = model._energy_loss_eV
    for te in valid_tes:
        rates = model.rate_coefficients(te)
        k_el = rates["ar_elastic"]
        k_iz_ar = rates["ar_ionization"]
        k_exc = rates["ar_excitation"]
        k_iz_m = rates["metal_ionization"]
        u_b_ar = model._bohm_ar * math.sqrt(te)
        u_b_m = model._bohm_metal * math.sqrt(te)
        nu_wall_ar = model._wall_prefactor_ar * u_b_ar
        nu_wall_m = model._wall_prefactor_metal * u_b_m
        eps_wall = p.wall_kinetic_energy_factor * te + p.wall_sheath_energy_eV
        loss_per_e_ar = n_res * ELEMENTARY_CHARGE_C * (
            k_iz_ar * energy_loss["ar_ionization"] + k_exc * energy_loss["ar_excitation"]
        )
        elastic_per_e = 1.5 * te * ELEMENTARY_CHARGE_C * model._alpha_elastic_ar * k_el * n_res
        wall_per_e = ELEMENTARY_CHARGE_C * eps_wall * nu_wall_ar
        target_floor = ELEMENTARY_CHARGE_C * eps_wall * r_t
        denom = loss_per_e_ar + elastic_per_e + wall_per_e
        n_e0 = (p_density - target_floor) / denom if denom > 0.0 else 1.0e10
        n_e0 = float(np.clip(n_e0, 1.0e11, 1.0e23))
        n_m0 = s_m / (k_iz_m * n_e0 + p.metal_loss_frequency_per_s)
        n_m0 = max(float(n_m0), max(n_e0 * 1.0e-12, 1.0))
        source_m = k_iz_m * n_e0 * n_m0
        metal_ion_loss_freq = nu_wall_m + r_t / n_e0
        n_iM0 = source_m / metal_ion_loss_freq if metal_ion_loss_freq > 0.0 else 0.0
        n_iM0 = float(np.clip(n_iM0, n_e0 * 1.0e-9, 0.5 * n_e0))
        n_iA0 = max(n_e0 - n_iM0, 0.5 * n_e0)
        w0 = 1.5 * n_e0 * ELEMENTARY_CHARGE_C * te
        guess = np.array([n_res, n_iA0, n_m0, n_iM0, w0], dtype=float)
        try:
            model.rhs_and_balance(0.0, guess)
        except ValueError:
            continue
        if not any(
            np.allclose(np.log(guess), np.log(existing), rtol=0.0, atol=1.0e-9)
            for existing in guesses
        ):
            guesses.append(guess)
    return guesses


def _least_squares_steady(
    model: ArMetalGlobalModel,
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
        return model.rhs(0.0, np.exp(z)) / scales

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
    return y, _relative_residual(model, y), int(result.nfev), str(result.message)


def solve_steady_metal(
    model: ArMetalGlobalModel,
    *,
    initial_guess: np.ndarray | None = None,
    te_guesses: Sequence[float] | None = None,
    residual_tolerance: float = DEFAULT_STEADY_RESIDUAL_TOLERANCE,
    log_span: float = DEFAULT_STEADY_LOG_SPAN,
    max_nfev: int = DEFAULT_STEADY_MAX_NFEV,
) -> ArMetalSteadySolution:
    """Find a positive Ar-metal steady state with scaled residual <= tolerance."""
    if not isinstance(model, ArMetalGlobalModel):
        raise TypeError("model must be an ArMetalGlobalModel")
    tol = float(residual_tolerance)
    if not math.isfinite(tol) or tol <= 0.0:
        raise ValueError("residual_tolerance must be finite and > 0")
    span = float(log_span)
    if not math.isfinite(span) or span <= 0.0:
        raise ValueError("log_span must be finite and > 0")
    if int(max_nfev) < 10:
        raise ValueError("max_nfev must be >= 10")
    if model.params.absorbed_power_W <= 0.0:
        raise MetalSteadySolveError("absorbed_power_W must be > 0 for a positive steady state")

    guesses = _candidate_guesses(model, initial_guess, te_guesses)
    if not guesses:
        raise MetalSteadySolveError("no valid initial guess could be constructed")

    total_nfev = 0
    best: tuple[float, str] | None = None
    for guess in guesses:
        scales = _row_scales(model, guess)
        try:
            y, relative, nfev, message = _least_squares_steady(
                model, guess, scales, log_span=span, max_nfev=int(max_nfev)
            )
            total_nfev += nfev
            if relative > tol:
                scales2 = _row_scales(model, y)
                y2, rel2, nfev2, message2 = _least_squares_steady(
                    model, y, scales2, log_span=max(2.0, 0.5 * span), max_nfev=int(max_nfev)
                )
                total_nfev += nfev2
                y, relative, message = y2, rel2, f"{message2} (polished)"
        except (ValueError, FloatingPointError, np.linalg.LinAlgError) as exc:
            if best is None:
                best = (float("inf"), f"attempt failed: {exc}")
            continue
        if np.all(np.isfinite(y)) and relative <= tol:
            jac = model.jacobian(0.0, y)
            eigenvalues = np.linalg.eigvals(jac)
            max_real = float(np.max(eigenvalues.real))
            diag = model.diagnostics(y)
            quantities = model.state_quantities(y)
            return ArMetalSteadySolution(
                state=y,
                electron_density_m3=float(quantities["electron_density_m3"]),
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
            best = (relative, message)

    rel_txt = "n/a" if best is None else f"{best[0]:.3e}"
    raise MetalSteadySolveError(
        f"Ar-metal steady solver failed (V={model.params.ion_impact_energy_eV:g} eV, "
        f"P_abs={model.params.absorbed_power_W:g} W, p={model.params.gas_pressure_Pa:g} Pa): "
        f"best relative residual {rel_txt} > tolerance {tol:g} ({len(guesses)} attempt(s))"
    )


def build_mode_b_model(
    ar_rates: RateDataset,
    metal_rates: RateDataset,
    target: MetalTarget,
    *,
    voltage_V: float,
    current_A: float,
    target_area_m2: float,
    volume_m3: float,
    effective_wall_loss_area_m2: float,
    gas_pressure_Pa: float,
    gas_temperature_K: float,
    gas_exchange_frequency_per_s: float,
    metal_loss_frequency_per_s: float,
    power_coupling_efficiency: float = 1.0,
    plasma_potential_V: float = 0.0,
    edge_to_center_ratio: float = 1.0,
    target_edge_to_center_ratio: float = 1.0,
    wall_kinetic_energy_factor: float = 2.0,
    wall_sheath_energy_eV: float = 0.0,
    elastic_process_id: str = "ar_elastic_momentum_transfer",
    ionization_process_id: str = "ar_ionization",
    excitation_process_id: str = "ar_excitation_lumped",
    eedf_n_points: int = 600,
) -> tuple[ArMetalGlobalModel, ArMetalParameters, dict[str, float]]:
    """Build a Mode B model and parameters from DC V/I and target geometry."""
    operating_point = dcms_electrical_operating_point(
        target,
        voltage_V=voltage_V,
        current_A=current_A,
        target_area_m2=target_area_m2,
        power_coupling_efficiency=power_coupling_efficiency,
        plasma_potential_V=plasma_potential_V,
    )
    params = ArMetalParameters(
        volume_m3=volume_m3,
        effective_wall_loss_area_m2=effective_wall_loss_area_m2,
        target_area_m2=target_area_m2,
        absorbed_power_W=operating_point["absorbed_power_W"],
        target_ion_flux_m2_s=operating_point["target_ion_flux_m2_s"],
        ion_impact_energy_eV=operating_point["ion_impact_energy_eV"],
        gas_pressure_Pa=gas_pressure_Pa,
        gas_temperature_K=gas_temperature_K,
        gas_exchange_frequency_per_s=gas_exchange_frequency_per_s,
        metal_loss_frequency_per_s=metal_loss_frequency_per_s,
        edge_to_center_ratio=edge_to_center_ratio,
        target_edge_to_center_ratio=target_edge_to_center_ratio,
        wall_kinetic_energy_factor=wall_kinetic_energy_factor,
        wall_sheath_energy_eV=wall_sheath_energy_eV,
        elastic_process_id=elastic_process_id,
        ionization_process_id=ionization_process_id,
        excitation_process_id=excitation_process_id,
        eedf_n_points=eedf_n_points,
    )
    model = ArMetalGlobalModel(ar_rates, metal_rates, target, params)
    return model, params, operating_point


def run_metal_voltage_scan(
    ar_rates: RateDataset,
    metal_rates: RateDataset,
    target: MetalTarget,
    voltages_V: Sequence[float],
    *,
    current_A: float,
    target_area_m2: float,
    volume_m3: float,
    effective_wall_loss_area_m2: float,
    gas_pressure_Pa: float,
    gas_temperature_K: float,
    gas_exchange_frequency_per_s: float,
    metal_loss_frequency_per_s: float,
    power_coupling_efficiency: float = 1.0,
    plasma_potential_V: float = 0.0,
    edge_to_center_ratio: float = 1.0,
    target_edge_to_center_ratio: float = 1.0,
    wall_kinetic_energy_factor: float = 2.0,
    wall_sheath_energy_eV: float = 0.0,
    residual_tolerance: float = DEFAULT_STEADY_RESIDUAL_TOLERANCE,
    log_span: float = DEFAULT_STEADY_LOG_SPAN,
    max_nfev: int = DEFAULT_STEADY_MAX_NFEV,
) -> pd.DataFrame:
    """Mode B voltage scan at fixed DC current with steady continuation."""
    grid = np.asarray(voltages_V, dtype=float)
    if grid.ndim != 1 or grid.size == 0 or np.any(~np.isfinite(grid)):
        raise ValueError("voltages_V must be a non-empty 1-D finite sequence")
    rows: list[dict[str, Any]] = []
    previous_state: np.ndarray | None = None
    for voltage in grid:
        try:
            model, _, op = build_mode_b_model(
                ar_rates,
                metal_rates,
                target,
                voltage_V=float(voltage),
                current_A=current_A,
                target_area_m2=target_area_m2,
                volume_m3=volume_m3,
                effective_wall_loss_area_m2=effective_wall_loss_area_m2,
                gas_pressure_Pa=gas_pressure_Pa,
                gas_temperature_K=gas_temperature_K,
                gas_exchange_frequency_per_s=gas_exchange_frequency_per_s,
                metal_loss_frequency_per_s=metal_loss_frequency_per_s,
                power_coupling_efficiency=power_coupling_efficiency,
                plasma_potential_V=plasma_potential_V,
                edge_to_center_ratio=edge_to_center_ratio,
                target_edge_to_center_ratio=target_edge_to_center_ratio,
                wall_kinetic_energy_factor=wall_kinetic_energy_factor,
                wall_sheath_energy_eV=wall_sheath_energy_eV,
            )
            solution = solve_steady_metal(
                model,
                initial_guess=previous_state,
                residual_tolerance=residual_tolerance,
                log_span=log_span,
                max_nfev=max_nfev,
            )
            row = solution.to_row()
            row.update(
                {
                    "voltage_V": float(voltage),
                    "current_A": float(current_A),
                    "absorbed_power_W": op["absorbed_power_W"],
                    "electrical_power_W": op["electrical_power_W"],
                    "power_coupling_efficiency": op["power_coupling_efficiency"],
                    "mode": "B",
                }
            )
            previous_state = solution.state
        except (MetalSteadySolveError, ValueError) as exc:
            row = {
                "voltage_V": float(voltage),
                "current_A": float(current_A),
                "mode": "B",
                "success": False,
                "message": str(exc),
            }
        rows.append(row)
    frame = pd.DataFrame(rows)
    front = ["voltage_V", "current_A", "mode", "success", "message"]
    return frame[front + [column for column in frame.columns if column not in front]]


# ---------------------------------------------------------------------------
# Transient integration with cumulative closure diagnostics
# ---------------------------------------------------------------------------


def _cumulative_rates(terms: dict[str, float]) -> np.ndarray:
    return np.array(
        [
            terms["electron_source"],
            terms["electron_loss"],
            terms["refill"],
            terms["target_sputtered_metal_source"],
            terms["metal_total_loss"],
            terms["p_abs_density"],
            terms["total_loss"],
        ],
        dtype=float,
    )


def simulate_metal_transient(
    model: ArMetalGlobalModel,
    initial_state,
    time_s: Sequence[float],
    *,
    method: str = "BDF",
    rtol: float = DEFAULT_TRANSIENT_RTOL,
    atol: np.ndarray | None = None,
    max_step: float = np.inf,
    track_conservation: bool = True,
) -> ArMetalTransientSolution:
    """Integrate the Ar-metal model with optional cumulative closure diagnostics."""
    if not isinstance(model, ArMetalGlobalModel):
        raise TypeError("model must be an ArMetalGlobalModel")
    times = np.asarray(time_s, dtype=float)
    if times.ndim != 1 or times.size < 2 or np.any(~np.isfinite(times)):
        raise ValueError("time_s must be a finite 1-D array with at least two points")
    if np.any(np.diff(times) <= 0.0):
        raise ValueError("time_s must be strictly increasing")
    y0 = np.asarray(initial_state, dtype=float)
    model.rhs(0.0, y0)
    rtol = float(rtol)
    if not math.isfinite(rtol) or rtol <= 0.0:
        raise ValueError("rtol must be finite and > 0")
    max_step = float(max_step)
    if not (max_step > 0.0):
        raise ValueError("max_step must be > 0")
    used_log_state = bool(np.all(y0 > 0.0))
    n_cum = 7 if track_conservation else 0
    if atol is None:
        if used_log_state:
            state_atol = np.full(5, 1.0e-10)
        else:
            state_atol = np.maximum(np.abs(y0) * 1.0e-12, 1.0e-12)
        if track_conservation:
            atol_arr = np.concatenate([state_atol, np.array([1.0e3, 1.0e3, 1.0e3, 1.0e3, 1.0e3, 1.0e-12, 1.0e-12])])
        else:
            atol_arr = state_atol
    else:
        atol_arr = np.asarray(atol, dtype=float)
        if atol_arr.ndim == 1 and atol_arr.size == 5 and track_conservation:
            atol_arr = np.concatenate([atol_arr, np.array([1.0e3, 1.0e3, 1.0e3, 1.0e3, 1.0e3, 1.0e-12, 1.0e-12])])
        elif atol_arr.size != 5 + n_cum:
            raise ValueError("atol must match state size (5) or augmented size (5 + cumulative states)")

    def decode(z: np.ndarray) -> tuple[np.ndarray, np.ndarray | None]:
        state = np.exp(z[:5]) if used_log_state else z[:5]
        cum = z[5:] if track_conservation else None
        return state, cum

    def augmented_rhs(t: float, z: np.ndarray) -> np.ndarray:
        state, _ = decode(z)
        rhs, terms = model.rhs_and_balance(t, state)
        if used_log_state:
            dstate = rhs / state
        else:
            dstate = rhs
        if track_conservation:
            return np.concatenate([dstate, _cumulative_rates(terms)])
        return dstate

    z0 = np.concatenate([np.log(y0) if used_log_state else y0, np.zeros(n_cum)])
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            result = solve_ivp(
                augmented_rhs,
                (float(times[0]), float(times[-1])),
                z0,
                method=method,
                t_eval=times,
                rtol=rtol,
                atol=atol_arr,
                max_step=max_step,
            )
    except Exception as exc:  # solve_ivp may raise several integration errors
        raise MetalTransientSolveError(f"transient integration failed: {exc}") from exc
    if (not result.success) or result.y.shape[1] != times.size:
        raise MetalTransientSolveError(f"transient integration failed: {result.message}")

    states = np.empty((times.size, 5), dtype=float)
    cumulative = np.empty((times.size, n_cum), dtype=float)
    for index in range(times.size):
        state, cum = decode(result.y[:, index])
        states[index] = state
        if cum is not None:
            cumulative[index] = cum
    states = np.maximum(states, 0.0)
    n_e = states[:, 1] + states[:, 3]
    te = (2.0 / (3.0 * ELEMENTARY_CHARGE_C)) * states[:, 4] / n_e

    if track_conservation:
        c_e_src = cumulative[:, 0]
        c_e_loss = cumulative[:, 1]
        c_ar_ext = cumulative[:, 2]
        c_m_src = cumulative[:, 3]
        c_m_loss = cumulative[:, 4]
        c_energy_in = cumulative[:, 5]
        c_energy_loss = cumulative[:, 6]
        e_err = (n_e - n_e[0]) - (c_e_src - c_e_loss)
        ar_err = (states[:, 0] + states[:, 1] - (states[0, 0] + states[0, 1])) - c_ar_ext
        m_err = (states[:, 2] + states[:, 3] - (states[0, 2] + states[0, 3])) - (c_m_src - c_m_loss)
        en_err = (states[:, 4] - states[0, 4]) - (c_energy_in - c_energy_loss)
        e_scale = np.maximum.reduce(
            [np.abs(n_e - n_e[0]), np.abs(c_e_src), np.abs(c_e_loss), np.full_like(n_e, n_e[0]), np.full_like(n_e, 1.0e12)]
        )
        ar_scale = np.maximum.reduce(
            [
                np.abs(states[:, 0] + states[:, 1] - (states[0, 0] + states[0, 1])),
                np.abs(c_ar_ext),
                states[:, 0] + states[:, 1],
                np.full_like(n_e, 1.0e12),
            ]
        )
        m_scale = np.maximum.reduce(
            [
                np.abs(states[:, 2] + states[:, 3] - (states[0, 2] + states[0, 3])),
                np.abs(c_m_src),
                np.abs(c_m_loss),
                states[:, 2] + states[:, 3],
                np.full_like(n_e, 1.0),
            ]
        )
        en_scale = np.maximum.reduce(
            [
                np.abs(states[:, 4] - states[0, 4]),
                np.abs(c_energy_in),
                np.abs(c_energy_loss),
                np.abs(states[:, 4]),
                np.full_like(n_e, 1.0e-6),
            ]
        )
        e_rel = np.abs(e_err) / e_scale
        ar_rel = np.abs(ar_err) / ar_scale
        m_rel = np.abs(m_err) / m_scale
        en_rel = np.abs(en_err) / en_scale
    else:
        c_e_src = c_e_loss = c_ar_ext = c_m_src = c_m_loss = c_energy_in = c_energy_loss = None
        e_err = ar_err = m_err = en_err = None
        e_rel = ar_rel = m_rel = en_rel = None

    return ArMetalTransientSolution(
        time_s=times,
        states=states,
        state_names=model.state_names,
        electron_density_m3=n_e,
        electron_temperature_eV=te,
        cumulative_electron_source_m3=c_e_src,
        cumulative_electron_loss_m3=c_e_loss,
        cumulative_argon_exchange_m3=c_ar_ext,
        cumulative_metal_source_m3=c_m_src,
        cumulative_metal_loss_m3=c_m_loss,
        cumulative_energy_in_J_m3=c_energy_in,
        cumulative_energy_loss_J_m3=c_energy_loss,
        electron_particle_closure_error_m3=e_err,
        argon_nuclei_closure_error_m3=ar_err,
        metal_nuclei_closure_error_m3=m_err,
        energy_closure_error_J_m3=en_err,
        electron_particle_closure_relative=e_rel,
        argon_nuclei_closure_relative=ar_rel,
        metal_nuclei_closure_relative=m_rel,
        energy_closure_relative=en_rel,
        success=True,
        message=str(result.message),
        nfev=int(result.nfev),
        method=str(method),
        rtol=rtol,
        atol=atol_arr,
        max_step=max_step,
        used_log_state=used_log_state,
        initial_state=y0,
    )
