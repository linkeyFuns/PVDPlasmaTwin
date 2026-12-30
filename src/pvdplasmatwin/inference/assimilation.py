"""Phase 5 Mode C multi-observation data assimilation for Ar-Al DCMS.

Observables are synthetic instrument proxies at a reference DC operating point:
  - ``electrical_current_A``        : Bohm target-current diagnostic from PlasmaState
  - ``oes_ar_au``                   : Ar I excitation-emission proxy
                                      (K_OES * n_e * n_g * k_exc,Ar(Te), arbitrary calibrated units)
  - ``metal_absorption_density_m3`` : metal-neutral density from an absorption/other diagnostic

Unknown closure parameters (relative/absolute effective closure):
    [eta_abs, wall_loss_area_scale, sputter_yield_ref_scale]

The bounded-domain Chebyshev response surrogate is used for search/profile
acceleration; final parameters, covariance and exported Mode C PlasmaState are
computed/verified with the baseline physics model.  A physics-only baseline
fit is run for comparison (error/speed evidence).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, replace
import json
import math
from pathlib import Path
import time
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd

from pvdplasmatwin.data.metal_targets import MetalTarget
from pvdplasmatwin.data.rates import RateDataset
from pvdplasmatwin.discharge.metal_solver import (
    ArMetalSteadySolution,
    build_mode_b_model,
    solve_steady_metal,
)
from pvdplasmatwin.export import metal_steady_to_plasma_state
from pvdplasmatwin.inference.least_squares import (
    LeastSquaresResult,
    least_squares_identifiability,
    profile_interval,
    profile_likelihood,
)
from pvdplasmatwin.inference.surrogate import (
    ChebyshevResponseSurrogate,
    SurrogateDomainError,
    SurrogateTrainingError,
    benchmark_surrogate_speed,
    evaluate_surrogate_errors,
)
from pvdplasmatwin.state import PlasmaState

PARAMETER_NAMES = ("eta_abs", "wall_loss_area_scale", "sputter_yield_ref_scale")
OBSERVATION_CHANNELS = (
    "electrical_current_A",
    "oes_ar_au",
    "metal_absorption_density_m3",
)
SURROGATE_OUTPUT_NAMES = (
    "electrical_current_A",
    "oes_ar_au",
    "metal_absorption_density_m3",
    "electron_temperature_eV",
    "electron_density_m3",
    "metal_ion_fraction",
)
DEFAULT_RELATIVE_SIGMA = {
    "electrical_current_A": 0.02,
    "oes_ar_au": 0.03,
    "metal_absorption_density_m3": 0.04,
}
# Synthetic effective OES instrument calibration constant (arbitrary units per m^-3 s^-1).
OES_AR_CALIBRATION = 1.0e-22


AL_REFERENCE_CONDITION: dict[str, float] = {
    "voltage_V": -350.0,
    "current_A": 2.0,
    "target_area_m2": 0.005,
    "volume_m3": 0.01,
    "effective_wall_loss_area_m2": 0.05,
    "gas_pressure_Pa": 0.5,
    "gas_temperature_K": 300.0,
    "gas_exchange_frequency_per_s": 50.0,
    "metal_loss_frequency_per_s": 200.0,
    "edge_to_center_ratio": 0.5,
    "target_edge_to_center_ratio": 0.92,
}
DEFAULT_HELDOUT_CONDITIONS: tuple[dict[str, Any], ...] = (
    {"name": "ho_v300_i2", "voltage_V": -300.0, "current_A": 2.0},
    {"name": "ho_v400_i2", "voltage_V": -400.0, "current_A": 2.0},
    {"name": "ho_v350_i160", "voltage_V": -350.0, "current_A": 1.60},
    {"name": "ho_v350_i240", "voltage_V": -350.0, "current_A": 2.40},
    {"name": "ho_v320_i230", "voltage_V": -320.0, "current_A": 2.30},
    {"name": "ho_v380_i170", "voltage_V": -380.0, "current_A": 1.70},
)


def default_assimilation_config(**overrides: Any) -> AssimilationConfig:
    """Return a ready-to-run synthetic Phase 5 Mode C study configuration."""
    kwargs: dict[str, Any] = {
        "reference_condition": dict(AL_REFERENCE_CONDITION),
        "heldout_conditions": DEFAULT_HELDOUT_CONDITIONS,
    }
    kwargs.update(overrides)
    return AssimilationConfig(**kwargs)


@dataclass(frozen=True)
class AssimilationConfig:
    reference_condition: Mapping[str, Any]
    parameter_bounds: tuple[tuple[float, float], ...] = (
        (0.55, 0.85),
        (0.70, 1.40),
        (0.80, 1.20),
    )
    truth_parameters: tuple[float, float, float] = (0.70, 1.00, 1.00)
    initial_parameters: tuple[float, float, float] = (0.60, 1.18, 0.92)
    relative_sigma: Mapping[str, float] = None  # type: ignore[assignment]
    channels: tuple[str, ...] = OBSERVATION_CHANNELS
    training_seed: int = 20261230
    validation_seed: int = 20261231
    training_replicates: int = 3
    heldout_conditions: tuple[Mapping[str, Any], ...] = ()
    surrogate_nodes: int = 3
    surrogate_test_seed: int = 20261232
    surrogate_test_points: int = 12
    profile_grid_points: int = 13
    mc_samples: int = 400
    baseline_max_nfev: int = 90

    def __post_init__(self) -> None:
        object.__setattr__(self, "reference_condition", dict(self.reference_condition))
        bounds = tuple((float(lo), float(hi)) for lo, hi in self.parameter_bounds)
        if len(bounds) != 3:
            raise ValueError("parameter_bounds must contain three (lo, hi) pairs")
        for lo, hi in bounds:
            if not (math.isfinite(lo) and math.isfinite(hi) and lo < hi):
                raise ValueError("each parameter bound must be finite with lo < hi")
        object.__setattr__(self, "parameter_bounds", bounds)
        truth = tuple(float(v) for v in self.truth_parameters)
        if len(truth) != 3:
            raise ValueError("truth_parameters must have three entries")
        for value, (lo, hi) in zip(truth, bounds):
            if not lo <= value <= hi:
                raise ValueError("truth_parameters must lie inside parameter_bounds")
        object.__setattr__(self, "truth_parameters", truth)
        initial = tuple(float(v) for v in self.initial_parameters)
        for value, (lo, hi) in zip(initial, bounds):
            if not lo <= value <= hi:
                raise ValueError("initial_parameters must lie inside parameter_bounds")
        object.__setattr__(self, "initial_parameters", initial)
        sigma = dict(DEFAULT_RELATIVE_SIGMA if self.relative_sigma is None else self.relative_sigma)
        for channel in self.channels:
            if channel not in OBSERVATION_CHANNELS:
                raise ValueError(f"unsupported observation channel {channel!r}")
            if channel not in sigma or float(sigma[channel]) <= 0.0:
                raise ValueError(f"relative_sigma must provide a positive value for {channel!r}")
        object.__setattr__(self, "relative_sigma", sigma)
        object.__setattr__(self, "channels", tuple(self.channels))
        heldout = tuple(dict(item) for item in self.heldout_conditions)
        object.__setattr__(self, "heldout_conditions", heldout)
        if int(self.surrogate_nodes) < 2:
            raise ValueError("surrogate_nodes must be >= 2")
        object.__setattr__(self, "surrogate_nodes", int(self.surrogate_nodes))
        if int(self.training_replicates) < 1:
            raise ValueError("training_replicates must be >= 1")
        object.__setattr__(self, "training_replicates", int(self.training_replicates))
        if int(self.profile_grid_points) < 5:
            raise ValueError("profile_grid_points must be >= 5")
        object.__setattr__(self, "profile_grid_points", int(self.profile_grid_points))
        if int(self.mc_samples) < 20:
            raise ValueError("mc_samples must be >= 20")
        object.__setattr__(self, "mc_samples", int(self.mc_samples))


class ModeCObservationModel:
    """Synthetic observation operator for Phase 5 Ar-Al DCMS Mode C assimilation."""

    def __init__(
        self,
        ar_rates: RateDataset,
        metal_rates: RateDataset,
        target: MetalTarget,
        reference_condition: Mapping[str, Any],
    ):
        if not isinstance(ar_rates, RateDataset) or not isinstance(metal_rates, RateDataset):
            raise TypeError("ar_rates and metal_rates must be RateDataset instances")
        if not isinstance(target, MetalTarget):
            raise TypeError("target must be a MetalTarget")
        self.ar_rates = ar_rates
        self.metal_rates = metal_rates
        self.target = target
        self.reference_condition = self._validate_condition(reference_condition)

    @staticmethod
    def _validate_condition(condition: Mapping[str, Any]) -> dict[str, Any]:
        required = (
            "voltage_V",
            "current_A",
            "target_area_m2",
            "volume_m3",
            "effective_wall_loss_area_m2",
            "gas_pressure_Pa",
            "gas_temperature_K",
            "gas_exchange_frequency_per_s",
            "metal_loss_frequency_per_s",
            "edge_to_center_ratio",
            "target_edge_to_center_ratio",
        )
        cfg = dict(condition)
        missing = [key for key in required if key not in cfg]
        if missing:
            raise ValueError(f"condition missing required keys: {missing}")
        if float(cfg["target_area_m2"]) <= 0.0 or float(cfg["current_A"]) <= 0.0:
            raise ValueError("target_area_m2 and current_A must be > 0")
        return cfg

    def merged_condition(self, condition: Mapping[str, Any] | None = None) -> dict[str, Any]:
        cfg = dict(self.reference_condition)
        if condition:
            for key in ("voltage_V", "current_A", "target_area_m2", "volume_m3", "effective_wall_loss_area_m2", "gas_pressure_Pa", "gas_temperature_K", "gas_exchange_frequency_per_s", "metal_loss_frequency_per_s", "edge_to_center_ratio", "target_edge_to_center_ratio", "wall_kinetic_energy_factor", "wall_sheath_energy_eV"):
                if key in condition:
                    cfg[key] = condition[key]
        return cfg

    def _build_model(
        self,
        params_vec: Sequence[float],
        condition: Mapping[str, Any] | None = None,
    ):
        theta = np.asarray(params_vec, dtype=float).reshape(-1)
        if theta.size != 3 or np.any(~np.isfinite(theta)):
            raise ValueError("parameter vector must be finite with length 3")
        eta_abs, wall_scale, yield_scale = (float(v) for v in theta)
        if eta_abs <= 0.0 or wall_scale <= 0.0 or yield_scale <= 0.0:
            raise ValueError("all closure parameters must be > 0")
        cfg = self.merged_condition(condition)
        target_eff = replace(
            self.target,
            sputter_yield_ref=self.target.sputter_yield_ref * yield_scale,
        )
        effective_wall = float(cfg["effective_wall_loss_area_m2"]) * wall_scale
        model, model_params, op = build_mode_b_model(
            self.ar_rates,
            self.metal_rates,
            target_eff,
            voltage_V=float(cfg["voltage_V"]),
            current_A=float(cfg["current_A"]),
            target_area_m2=float(cfg["target_area_m2"]),
            volume_m3=float(cfg["volume_m3"]),
            effective_wall_loss_area_m2=effective_wall,
            gas_pressure_Pa=float(cfg["gas_pressure_Pa"]),
            gas_temperature_K=float(cfg["gas_temperature_K"]),
            gas_exchange_frequency_per_s=float(cfg["gas_exchange_frequency_per_s"]),
            metal_loss_frequency_per_s=float(cfg["metal_loss_frequency_per_s"]),
            power_coupling_efficiency=eta_abs,
            edge_to_center_ratio=float(cfg["edge_to_center_ratio"]),
            target_edge_to_center_ratio=float(cfg["target_edge_to_center_ratio"]),
            wall_kinetic_energy_factor=float(cfg.get("wall_kinetic_energy_factor", 2.0)),
            wall_sheath_energy_eV=float(cfg.get("wall_sheath_energy_eV", 0.0)),
        )
        return model, model_params, op, cfg

    def build_steady(
        self,
        params_vec: Sequence[float],
        condition: Mapping[str, Any] | None = None,
    ) -> tuple[Any, Any, ArMetalSteadySolution, dict[str, Any]]:
        model, model_params, op, cfg = self._build_model(params_vec, condition)
        steady = solve_steady_metal(model)
        return model, model_params, steady, cfg

    def predict(
        self,
        params_vec: Sequence[float],
        condition: Mapping[str, Any] | None = None,
    ) -> dict[str, float]:
        model, _, steady, _ = self.build_steady(params_vec, condition)
        d = steady.diagnostics
        n_e = steady.electron_density_m3
        n_g = float(steady.state[0])
        k_exc_ar = model.rate_coefficients(steady.electron_temperature_eV)["ar_excitation"]
        return {
            "electrical_current_A": float(d.target_bohm_current_A),
            "oes_ar_au": float(OES_AR_CALIBRATION * n_e * n_g * k_exc_ar),
            "metal_absorption_density_m3": float(steady.state[2]),
            "electron_temperature_eV": float(steady.electron_temperature_eV),
            "electron_density_m3": float(n_e),
            "metal_ion_fraction": float(d.metal_ion_fraction),
            "absorbed_power_W": float(steady.absorbed_power_W),
            "base_ar_density_m3": n_g,
            "metal_ion_density_m3": float(steady.state[3]),
            "relative_residual": float(steady.relative_residual),
            "stable": bool(steady.stable),
            "within_rates_validity": bool(d.within_rates_validity),
        }

    def predict_vector(
        self,
        params_vec: Sequence[float],
        condition: Mapping[str, Any] | None = None,
    ) -> np.ndarray:
        out = self.predict(params_vec, condition=condition)
        return np.array([out[name] for name in SURROGATE_OUTPUT_NAMES], dtype=float)


def observation_sigma(channel: str, value: float, relative_sigma: Mapping[str, float]) -> float:
    return float(relative_sigma[channel]) * abs(float(value))


def generate_synthetic_observations(
    model: ModeCObservationModel,
    truth_parameters: Sequence[float],
    condition: Mapping[str, Any],
    *,
    channels: Sequence[str] = OBSERVATION_CHANNELS,
    relative_sigma: Mapping[str, float] | None = None,
    seed: int = 0,
    dataset: str = "train",
    condition_id: str = "reference",
) -> pd.DataFrame:
    sigma_cfg = dict(DEFAULT_RELATIVE_SIGMA if relative_sigma is None else relative_sigma)
    truth = model.predict(truth_parameters, condition=condition)
    rng = np.random.default_rng(int(seed))
    rows = []
    for channel in channels:
        if channel not in truth:
            raise ValueError(f"unknown channel {channel!r}")
        true_value = float(truth[channel])
        sigma = observation_sigma(channel, true_value, sigma_cfg)
        observed = float(true_value + rng.normal(0.0, sigma))
        rows.append(
            {
                "dataset": dataset,
                "condition_id": condition_id,
                "channel": channel,
                "truth": true_value,
                "observed": observed,
                "sigma": sigma,
                "relative_sigma": float(sigma_cfg[channel]),
                "voltage_V": float(condition.get("voltage_V", model.reference_condition["voltage_V"])),
                "current_A": float(condition.get("current_A", model.reference_condition["current_A"])),
            }
        )
    return pd.DataFrame(rows)


def observation_arrays(
    frame: pd.DataFrame, channels: Sequence[str], condition_id: str | None = None
) -> dict[str, np.ndarray]:
    data = frame if condition_id is None else frame[frame["condition_id"] == condition_id]
    observed = {}
    for channel in channels:
        subset = data[data["channel"] == channel]
        if subset.empty:
            raise ValueError(f"channel {channel!r} missing in observations")
        observed[channel] = subset["observed"].to_numpy(dtype=float)
    return observed


def make_residual_fn(
    predictor,
    observed: Mapping[str, np.ndarray],
    channels: Sequence[str],
    relative_sigma: Mapping[str, float],
):
    channel_list = tuple(channels)

    def residual(theta: np.ndarray) -> np.ndarray:
        try:
            raw = predictor(np.asarray(theta, dtype=float))
        except Exception:
            total = sum(int(np.asarray(observed[c]).size) for c in channel_list)
            return np.full(total, 1.0e6, dtype=float)
        values = raw if isinstance(raw, Mapping) else {
            name: float(v) for name, v in zip(SURROGATE_OUTPUT_NAMES, np.asarray(raw, dtype=float).reshape(-1))
        }
        pieces = []
        for channel in channel_list:
            obs = np.asarray(observed[channel], dtype=float)
            pred = np.full_like(obs, float(values[channel]))
            sigma = np.maximum(float(relative_sigma[channel]) * np.abs(obs), 1.0e-15)
            pieces.append((pred - obs) / sigma)
        return np.concatenate(pieces)

    return residual


def _covariance_and_identifiability(
    jacobian: np.ndarray,
    *,
    relative_rank_tolerance: float = 1.0e-8,
) -> dict[str, Any]:
    j = np.asarray(jacobian, dtype=float)
    if j.ndim != 2:
        raise ValueError("jacobian must be 2-D")
    m, n = j.shape
    singular_values = np.linalg.svd(j, compute_uv=False)
    smax = float(singular_values[0]) if singular_values.size else 0.0
    tol = relative_rank_tolerance * smax if smax > 0.0 else 0.0
    rank = int(np.sum(singular_values > tol))
    identifiable = bool(rank == n and singular_values.size >= n)
    condition = float(singular_values[0] / singular_values[-1]) if identifiable and singular_values[-1] > 0.0 else float("inf")
    cov = np.linalg.pinv(j.T @ j, rcond=1.0e-12, hermitian=True)
    diag = np.maximum(np.diag(cov), 0.0)
    std = np.sqrt(diag) if identifiable else np.full(n, np.nan)
    corr = np.full((n, n), np.nan)
    denom = np.sqrt(np.outer(diag, diag))
    mask = denom > 0.0
    corr[mask] = cov[mask] / denom[mask]
    np.fill_diagonal(corr, 1.0)
    return {
        "jacobian": j,
        "m": int(m),
        "n": int(n),
        "singular_values": singular_values,
        "rank": rank,
        "identifiable": identifiable,
        "condition_number": condition,
        "covariance": cov,
        "std_errors": std,
        "correlation": corr,
    }


def physics_sensitivities(
    model: ModeCObservationModel,
    theta: Sequence[float],
    channels: Sequence[str],
    relative_sigma: Mapping[str, float],
    observed: Mapping[str, np.ndarray] | None = None,
    condition: Mapping[str, Any] | None = None,
    *,
    rel_step: float = 1.0e-4,
) -> dict[str, Any]:
    """Physics central-difference sensitivities of observables and full output vector."""
    x = np.asarray(theta, dtype=float).reshape(-1)
    n = x.size
    base = model.predict(x, condition=condition)
    output_names = SURROGATE_OUTPUT_NAMES
    y0 = np.array([base[name] for name in output_names], dtype=float)
    d_outputs = np.zeros((len(output_names), n), dtype=float)
    h_vec = []
    for j in range(n):
        hj = rel_step * max(abs(x[j]), 1.0e-3)
        xp = x.copy()
        xm = x.copy()
        xp[j] += hj
        xm[j] -= hj
        h_vec.append(hj)
        yp = model.predict(xp, condition=condition)
        ym = model.predict(xm, condition=condition)
        vp = np.array([yp[name] for name in output_names], dtype=float)
        vm = np.array([ym[name] for name in output_names], dtype=float)
        d_outputs[:, j] = (vp - vm) / (2.0 * hj)
    rel_sensitivity = np.zeros_like(d_outputs)  # d ln y / d ln theta
    for j in range(n):
        rel_sensitivity[:, j] = d_outputs[:, j] * x[j] / np.where(np.abs(y0) > 0.0, y0, 1.0)
    channel_list = tuple(channels)
    idx = [output_names.index(c) for c in channel_list]
    if observed is None:
        obs_values = np.array([base[c] for c in channel_list], dtype=float)
    else:
        obs_values = np.array(
            [float(np.mean(np.asarray(observed[c], dtype=float))) for c in channel_list], dtype=float
        )
    weighted_jac = np.zeros((len(channel_list), n), dtype=float)
    for row_i, channel in enumerate(channel_list):
        sigma = max(float(relative_sigma[channel]) * abs(obs_values[row_i]), 1.0e-15)
        weighted_jac[row_i, :] = d_outputs[idx[row_i], :] / sigma
    return {
        "theta": x,
        "base_outputs": base,
        "output_names": output_names,
        "output_values": y0,
        "d_outputs_d_theta": d_outputs,
        "relative_sensitivity": pd.DataFrame(
            rel_sensitivity, index=list(output_names), columns=list(PARAMETER_NAMES)
        ),
        "weighted_jacobian": weighted_jac,
        "observed_values": obs_values,
        "step_sizes": h_vec,
    }


def fit_physics_baseline(
    model: ModeCObservationModel,
    observed: Mapping[str, np.ndarray],
    config: AssimilationConfig,
    *,
    initial_parameters: Sequence[float] | None = None,
    max_nfev: int | None = None,
) -> dict[str, Any]:
    """Physics-only reference NLS fit (for accuracy/speed comparison)."""
    start = time.perf_counter()
    residual_fn = make_residual_fn(
        lambda x: model.predict(x),
        observed,
        config.channels,
        config.relative_sigma,
    )
    lb = [b[0] for b in config.parameter_bounds]
    ub = [b[1] for b in config.parameter_bounds]
    x0 = config.initial_parameters if initial_parameters is None else initial_parameters
    result = least_squares_identifiability(
        residual_fn,
        x0,
        lb,
        ub,
        parameter_names=PARAMETER_NAMES,
        max_nfev=int(config.baseline_max_nfev if max_nfev is None else max_nfev),
    )
    elapsed = time.perf_counter() - start
    return {
        "result": result,
        "x": result.x.copy(),
        "residual": result.residual.copy(),
        "cost": float(result.cost),
        "chi2": float(2.0 * result.cost),
        "time_s": float(elapsed),
        "nfev": int(result.nfev),
        "std_errors": result.standard_errors.copy(),
        "correlation": result.parameter_correlation.copy(),
        "singular_values": result.singular_values.copy(),
        "rank": int(result.rank),
        "condition_number": float(result.condition_number),
        "identifiable": bool(result.identifiable),
    }


@dataclass
class SurrogateAssistedFit:
    x: np.ndarray
    parameter_names: tuple[str, ...]
    lower: np.ndarray
    upper: np.ndarray
    residual: np.ndarray
    cost: float
    chi2: float
    dof: int
    reduced_chi2: float
    jacobian: np.ndarray
    singular_values: np.ndarray
    rank: int
    identifiable: bool
    condition_number: float
    covariance: np.ndarray
    std_errors: np.ndarray
    relative_std_errors: np.ndarray
    correlation: np.ndarray
    truth: np.ndarray
    truth_relative_errors: np.ndarray
    truth_z_scores: np.ndarray
    relative_sensitivity: pd.DataFrame
    base_outputs: dict[str, float]
    surrogate: ChebyshevResponseSurrogate
    surrogate_fit: LeastSquaresResult
    refinement_history: pd.DataFrame
    timing: dict[str, float]
    observed: dict[str, np.ndarray]
    config: AssimilationConfig

    def param_dict(self) -> dict[str, float]:
        return {name: float(v) for name, v in zip(self.parameter_names, self.x)}

    def summary(self) -> dict[str, Any]:
        return {
            "parameters": self.param_dict(),
            "lower": self.lower.tolist(),
            "upper": self.upper.tolist(),
            "truth": self.truth.tolist(),
            "truth_relative_errors": self.truth_relative_errors.tolist(),
            "truth_z_scores": self.truth_z_scores.tolist(),
            "std_errors": self.std_errors.tolist(),
            "relative_std_errors": self.relative_std_errors.tolist(),
            "correlation": self.correlation.tolist(),
            "singular_values": self.singular_values.tolist(),
            "rank": int(self.rank),
            "identifiable": bool(self.identifiable),
            "condition_number": float(self.condition_number),
            "cost": float(self.cost),
            "chi2": float(self.chi2),
            "dof": int(self.dof),
            "reduced_chi2": float(self.reduced_chi2),
            "base_outputs": dict(self.base_outputs),
            "timing": dict(self.timing),
            "surrogate": self.surrogate.metadata(),
            "refinement_history": self.refinement_history.to_dict(orient="records"),
        }


def _surrogate_jacobian(residual_fn, x: np.ndarray, lb: np.ndarray, ub: np.ndarray, rel_step: float = 1.0e-4) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    f0 = residual_fn(x)
    jac = np.zeros((f0.size, x.size), dtype=float)
    for j in range(x.size):
        h = rel_step * max(abs(x[j]), 1.0e-3)
        xp = x.copy()
        xm = x.copy()
        xp[j] = min(x[j] + h, ub[j])
        xm[j] = max(x[j] - h, lb[j])
        denom = xp[j] - xm[j]
        if denom <= 0.0:
            raise ValueError("degenerate parameter bounds in surrogate Jacobian")
        jac[:, j] = (residual_fn(xp) - residual_fn(xm)) / denom
    return jac


def _refine_with_surrogate_jacobian(
    x_start: np.ndarray,
    physics_residual_fn,
    surrogate_residual_fn,
    lb: np.ndarray,
    ub: np.ndarray,
    *,
    max_steps: int = 4,
    tol: float = 1.0e-8,
) -> tuple[np.ndarray, np.ndarray, pd.DataFrame, int]:
    """Damped Gauss-Newton steps using cheap surrogate Jacobian and physics residuals."""
    x = np.clip(np.asarray(x_start, dtype=float), lb, ub)
    history = []
    n_phys = 0
    r = np.asarray(physics_residual_fn(x), dtype=float)
    n_phys += 1
    cost = 0.5 * float(np.dot(r, r))
    for step in range(1, int(max_steps) + 1):
        j_sur = _surrogate_jacobian(surrogate_residual_fn, x, lb, ub)
        jtj = j_sur.T @ j_sur
        gradient = j_sur.T @ r
        try:
            delta = np.linalg.solve(jtj + 1.0e-12 * np.eye(x.size), -gradient)
        except np.linalg.LinAlgError:
            delta = np.linalg.lstsq(jtj + 1.0e-10 * np.eye(x.size), -gradient, rcond=None)[0]
        if not np.all(np.isfinite(delta)):
            break
        accepted = False
        best = (cost, x, r)
        alpha = 1.0
        for _ in range(8):
            x_candidate = np.clip(x + alpha * delta, lb, ub)
            step_size = float(np.max(np.abs(np.log(x_candidate / x))))
            if step_size < 1e-12:
                alpha *= 0.5
                continue
            r_candidate = np.asarray(physics_residual_fn(x_candidate), dtype=float)
            n_phys += 1
            cost_candidate = 0.5 * float(np.dot(r_candidate, r_candidate))
            if cost_candidate < cost:
                best = (cost_candidate, x_candidate, r_candidate)
                accepted = True
                break
            alpha *= 0.5
        history.append(
            {
                "step": step,
                "alpha": float(alpha),
                "cost_before": float(cost),
                "cost_after": float(best[0]),
                "max_log_step": float(np.max(np.abs(np.log(best[1] / x)))),
                "accepted": bool(accepted),
                "physics_evaluations": int(n_phys),
            }
        )
        if not accepted:
            break
        cost_old = cost
        x_old = x
        x, r = best[1], best[2]
        cost = best[0]
        accepted_step = float(np.max(np.abs(np.log(x / x_old))))
        if accepted_step <= tol or abs(cost_old - cost) <= tol * max(1.0, cost_old):
            break
    return x, r, pd.DataFrame(history), n_phys


def build_response_surrogate(
    model: ModeCObservationModel,
    config: AssimilationConfig,
) -> ChebyshevResponseSurrogate:
    surrogate = ChebyshevResponseSurrogate(
        bounds=config.parameter_bounds,
        output_names=SURROGATE_OUTPUT_NAMES,
        forward_fn=lambda x: model.predict_vector(x),
        parameter_names=PARAMETER_NAMES,
        node_count=config.surrogate_nodes,
        log_outputs=True,
    )
    surrogate.train()
    return surrogate


def surrogate_assisted_fit(
    model: ModeCObservationModel,
    observed: Mapping[str, np.ndarray],
    config: AssimilationConfig,
    *,
    surrogate: ChebyshevResponseSurrogate | None = None,
    initial_parameters: Sequence[float] | None = None,
    max_refinement_steps: int = 4,
) -> SurrogateAssistedFit:
    """Surrogate search followed by physics-residual refinement and physics covariance."""
    if surrogate is None:
        surrogate = build_response_surrogate(model, config)
    if not surrogate.is_trained:
        raise SurrogateTrainingError("surrogate is not trained")
    training_time = float(surrogate.training_time_s or 0.0)
    lb = np.array([b[0] for b in config.parameter_bounds], dtype=float)
    ub = np.array([b[1] for b in config.parameter_bounds], dtype=float)
    x0 = np.clip(
        np.asarray(config.initial_parameters if initial_parameters is None else initial_parameters, dtype=float),
        lb,
        ub,
    )
    surrogate_predictor = lambda theta: {
        name: float(v)
        for name, v in zip(SURROGATE_OUTPUT_NAMES, surrogate.predict(theta))
    }
    sur_res_fn = make_residual_fn(surrogate_predictor, observed, config.channels, config.relative_sigma)
    phys_res_fn = make_residual_fn(
        lambda theta: model.predict(theta),
        observed,
        config.channels,
        config.relative_sigma,
    )
    t0 = time.perf_counter()
    surrogate_fit = least_squares_identifiability(
        sur_res_fn, x0, lb, ub, parameter_names=PARAMETER_NAMES, max_nfev=120
    )
    surrogate_fit_time = time.perf_counter() - t0
    t1 = time.perf_counter()
    x_ref, r_phys, history, n_phys_refine = _refine_with_surrogate_jacobian(
        surrogate_fit.x, phys_res_fn, sur_res_fn, lb, ub, max_steps=max_refinement_steps
    )
    refinement_time = time.perf_counter() - t1

    # Physics Jacobian / covariance / full output sensitivities at the refined estimate.
    t2 = time.perf_counter()
    sens = physics_sensitivities(
        model,
        x_ref,
        config.channels,
        config.relative_sigma,
        observed=observed,
        condition=config.reference_condition,
    )
    covariance_info = _covariance_and_identifiability(sens["weighted_jacobian"])
    n_phys_jac = 2 * x_ref.size
    physics_jac_time = time.perf_counter() - t2
    r_final = np.asarray(phys_res_fn(x_ref), dtype=float)
    chi2 = float(np.dot(r_final, r_final))
    dof = int(r_final.size - x_ref.size)
    truth = np.asarray(config.truth_parameters, dtype=float)
    std = covariance_info["std_errors"]
    relative_std = std / np.abs(x_ref)
    with np.errstate(invalid="ignore", divide="ignore"):
        z_scores = (x_ref - truth) / std
    timing = {
        "surrogate_training_time_s": float(training_time),
        "surrogate_fit_time_s": float(surrogate_fit_time),
        "refinement_time_s": float(refinement_time),
        "physics_jacobian_time_s": float(physics_jac_time),
        "assisted_fit_only_time_s": float(surrogate_fit_time + refinement_time + physics_jac_time),
        "assisted_including_training_s": float(training_time + surrogate_fit_time + refinement_time + physics_jac_time),
        "physics_evaluations_refinement": int(n_phys_refine),
        "physics_evaluations_jacobian": int(n_phys_jac),
        "surrogate_training_nodes": int(surrogate.n_basis),
    }
    return SurrogateAssistedFit(
        x=x_ref,
        parameter_names=PARAMETER_NAMES,
        lower=lb,
        upper=ub,
        residual=r_final,
        cost=0.5 * chi2,
        chi2=chi2,
        dof=dof,
        reduced_chi2=chi2 / dof if dof > 0 else float("nan"),
        jacobian=covariance_info["jacobian"],
        singular_values=covariance_info["singular_values"],
        rank=covariance_info["rank"],
        identifiable=covariance_info["identifiable"],
        condition_number=covariance_info["condition_number"],
        covariance=covariance_info["covariance"],
        std_errors=std,
        relative_std_errors=relative_std,
        correlation=covariance_info["correlation"],
        truth=truth,
        truth_relative_errors=(x_ref - truth) / np.where(np.abs(truth) > 0.0, truth, 1.0),
        truth_z_scores=z_scores,
        relative_sensitivity=sens["relative_sensitivity"],
        base_outputs=dict(sens["base_outputs"]),
        surrogate=surrogate,
        surrogate_fit=surrogate_fit,
        refinement_history=history,
        timing=timing,
        observed=dict(observed),
        config=config,
    )


def fusion_identifiability_study(
    model: ModeCObservationModel,
    config: AssimilationConfig,
) -> dict[str, Any]:
    """Progressive fusion table: electrical only -> +OES -> +metal absorption."""
    subsets = [
        ("electrical_only", (OBSERVATION_CHANNELS[0],)),
        ("electrical_plus_oes", (OBSERVATION_CHANNELS[0], OBSERVATION_CHANNELS[1])),
        ("full_fusion", OBSERVATION_CHANNELS),
    ]
    truth = np.asarray(config.truth_parameters, dtype=float)
    rows = []
    details: dict[str, Any] = {}
    for label, channels in subsets:
        observed = {c: np.array([model.predict(truth)[c]], dtype=float) for c in channels}
        sens = physics_sensitivities(model, truth, channels, config.relative_sigma, observed=observed)
        # Use relative-sensitivity weighted by relative sigma for a clean dimensionless comparison.
        S = sens["relative_sensitivity"].loc[list(channels), list(PARAMETER_NAMES)].to_numpy(dtype=float)
        rel_sigma = np.array([config.relative_sigma[c] for c in channels], dtype=float)
        Jw = S / rel_sigma[:, None]
        info = _covariance_and_identifiability(Jw)
        std_rel = info["std_errors"]  # covariance in log-parameter space => relative std errors
        row = {
            "subset": label,
            "n_observations": len(channels),
            "n_parameters": len(PARAMETER_NAMES),
            "channels": "+".join(channels),
            "rank": info["rank"],
            "identifiable": info["identifiable"],
            "condition_number": info["condition_number"],
            "singular_values": info["singular_values"].tolist(),
            "max_abs_correlation": float(np.nanmax(np.abs(info["correlation"] - np.eye(len(PARAMETER_NAMES)))))
            if np.all(np.isfinite(info["correlation"]))
            else None,
        }
        for j, name in enumerate(PARAMETER_NAMES):
            row[f"relative_std_{name}"] = float(std_rel[j])
        rows.append(row)
        details[label] = {
            "channels": list(channels),
            "relative_sensitivity_matrix": S.tolist(),
            "singular_values": info["singular_values"].tolist(),
            "rank": info["rank"],
            "identifiable": info["identifiable"],
            "condition_number": info["condition_number"],
            "correlation": info["correlation"].tolist(),
        }
    return {"table": pd.DataFrame(rows), "details": details}


def profile_likelihood_study_with_observations(
    model: ModeCObservationModel,
    config: AssimilationConfig,
    observed: Mapping[str, np.ndarray],
    x_fit: Sequence[float],
    surrogate: ChebyshevResponseSurrogate,
    *,
    threshold: float = 3.841458820694124,
) -> dict[str, Any]:
    lb = [b[0] for b in config.parameter_bounds]
    ub = [b[1] for b in config.parameter_bounds]
    x_fit_arr = np.asarray(x_fit, dtype=float)
    grid = np.linspace(lb[0], ub[0], int(config.profile_grid_points))
    surrogate_predictor = lambda theta: {
        name: float(v) for name, v in zip(SURROGATE_OUTPUT_NAMES, surrogate.predict(theta))
    }
    subsets = [
        ("electrical_only", (OBSERVATION_CHANNELS[0],)),
        ("electrical_plus_oes", (OBSERVATION_CHANNELS[0], OBSERVATION_CHANNELS[1])),
        ("full_fusion", OBSERVATION_CHANNELS),
    ]
    profiles = {}
    intervals = {}
    for label, channels in subsets:
        obs_subset = {c: observed[c] for c in channels}
        res_fn = make_residual_fn(surrogate_predictor, obs_subset, channels, config.relative_sigma)
        frame = profile_likelihood(
            res_fn,
            x_fit_arr,
            PARAMETER_NAMES,
            "eta_abs",
            grid,
            lb,
            ub,
            reference_cost=None,
            max_nfev=80,
        )
        intervals[label] = profile_interval(frame, threshold=threshold)
        profiles[label] = frame
    return {"profiles": profiles, "intervals": intervals, "threshold": threshold, "grid": grid}


def heldout_validation(
    model: ModeCObservationModel,
    fitted_parameters: Sequence[float],
    config: AssimilationConfig,
    heldout_frame: pd.DataFrame,
    truth_parameters: Sequence[float] | None = None,
) -> dict[str, Any]:
    truth = np.asarray(config.truth_parameters if truth_parameters is None else truth_parameters, dtype=float)
    fitted = np.asarray(fitted_parameters, dtype=float)
    rows = []
    for condition_id, group in heldout_frame.groupby("condition_id", sort=False):
        condition = next(
            (item for item in config.heldout_conditions if item.get("name") == condition_id),
            None,
        )
        if condition is None:
            condition = {"name": condition_id}
        # Strip the human-readable name before merging.
        cond_override = {k: v for k, v in condition.items() if k != "name"}
        pred_fit = model.predict(fitted, condition=cond_override)
        pred_truth = model.predict(truth, condition=cond_override)
        for _, obs_row in group.iterrows():
            channel = str(obs_row["channel"])
            sigma = float(obs_row["sigma"])
            pred = float(pred_fit[channel])
            err = pred - float(obs_row["observed"])
            rows.append(
                {
                    "condition_id": condition_id,
                    "dataset": "validation",
                    "channel": channel,
                    "observed": float(obs_row["observed"]),
                    "predicted_fit": pred,
                    "predicted_truth": float(pred_truth[channel]),
                    "truth": float(obs_row["truth"]),
                    "sigma": sigma,
                    "residual": err,
                    "standardized_residual": err / sigma if sigma > 0.0 else float("nan"),
                    "voltage_V": float(obs_row["voltage_V"]),
                    "current_A": float(obs_row["current_A"]),
                }
            )
    frame = pd.DataFrame(rows)
    std_res = frame["standardized_residual"].to_numpy(dtype=float)
    per_condition = (
        frame.groupby("condition_id", as_index=False)["standardized_residual"]
        .agg(rmse_over_sigma=lambda s: float(np.sqrt(np.mean(np.square(s)))), n="count")
    )
    overall = {
        "n": int(std_res.size),
        "chi2": float(np.dot(std_res, std_res)),
        "rmse_over_sigma": float(np.sqrt(np.mean(std_res**2))) if std_res.size else float("nan"),
        "mae_over_sigma": float(np.mean(np.abs(std_res))) if std_res.size else float("nan"),
        "max_abs_standardized_residual": float(np.max(np.abs(std_res))) if std_res.size else float("nan"),
    }
    return {"frame": frame, "per_condition": per_condition, "overall": overall}


def uncertainty_analysis(
    model: ModeCObservationModel,
    fit: SurrogateAssistedFit,
    config: AssimilationConfig,
    *,
    seed: int = 20261233,
) -> dict[str, Any]:
    """Parameter covariance, local linear state/output UQ and Monte Carlo surrogate check."""
    output_names = SURROGATE_OUTPUT_NAMES
    S_rel = fit.relative_sensitivity  # rows outputs, cols parameters; dln y/dln theta
    cov_theta = fit.covariance
    theta = fit.x
    S_phys = np.zeros((len(output_names), len(PARAMETER_NAMES)), dtype=float)
    for j, name in enumerate(PARAMETER_NAMES):
        S_phys[:, j] = S_rel[name].to_numpy(dtype=float) / theta[j]  # d ln y / d theta
    rel_sigma_linear = {}
    base = model.predict(theta)
    for i, name in enumerate(output_names):
        var = float(S_phys[i] @ cov_theta @ S_phys[i])
        rel_sigma_linear[name] = math.sqrt(max(var, 0.0))
    # Linear relative sensitivity for derived metal-ion density and metal neutral density.
    # metal neutral density is directly an output; metal ion density = ne * fion => d ln(nMi) = d ln ne + d ln fion.
    temp = fit.relative_sensitivity.loc["electron_temperature_eV"].to_numpy(dtype=float)
    # Monte Carlo from fitted Gaussian in parameter space, evaluated by surrogate (fast).
    rng = np.random.default_rng(int(seed))
    lb = np.array([b[0] for b in config.parameter_bounds])
    ub = np.array([b[1] for b in config.parameter_bounds])
    covariance = fit.covariance
    # Symmetrise and add tiny jitter for numerical sampling safety.
    cov_sym = 0.5 * (covariance + covariance.T)
    samples = rng.multivariate_normal(theta, cov_sym, size=int(config.mc_samples))
    # Partial parameter samples can fall outside the surrogate box; clip to bounds (declared domain).
    in_domain_fraction = float(np.mean(np.all((samples >= lb) & (samples <= ub), axis=1)))
    samples = np.clip(samples, lb, ub)
    preds = np.array([fit.surrogate.predict(sample) for sample in samples], dtype=float)
    mc_std = np.std(preds, axis=0, ddof=1)
    mc_mean = np.mean(preds, axis=0)
    rows = []
    truth_prediction = model.predict(config.truth_parameters)
    for i, name in enumerate(output_names):
        truth_value = float(truth_prediction[name])
        rel_lin = float(rel_sigma_linear[name])
        rel_mc = float(mc_std[i] / max(abs(base[name]), 1.0e-30))
        sigma_abs = rel_lin * abs(base[name])
        rows.append(
            {
                "output": name,
                "baseline": float(base[name]),
                "relative_sigma_linear": rel_lin,
                "relative_sigma_mc_surrogate": rel_mc,
                "mc_to_linear_ratio": rel_mc / rel_lin if rel_lin > 0.0 else float("nan"),
                "mc_mean": float(mc_mean[i]),
                "mc_p05": float(np.quantile(preds[:, i], 0.05)),
                "mc_p95": float(np.quantile(preds[:, i], 0.95)),
                "truth": truth_value,
                "truth_in_2sigma_linear": bool(abs(truth_value - base[name]) <= 2.0 * sigma_abs),
                "truth_in_mc_90pct": bool(
                    np.quantile(preds[:, i], 0.05) <= truth_value <= np.quantile(preds[:, i], 0.95)
                ),
            }
        )
    # Parameter values and linear intervals.
    parameter_rows = []
    for j, name in enumerate(PARAMETER_NAMES):
        parameter_rows.append(
            {
                "parameter": name,
                "truth": float(fit.truth[j]),
                "estimate": float(theta[j]),
                "std_error": float(fit.std_errors[j]),
                "relative_std_error": float(fit.relative_std_errors[j]),
                "lower_95_linear": float(theta[j] - 1.959963984540054 * fit.std_errors[j]),
                "upper_95_linear": float(theta[j] + 1.959963984540054 * fit.std_errors[j]),
                "truth_inside_95_linear": bool(
                    abs(fit.truth[j] - theta[j]) <= 1.959963984540054 * fit.std_errors[j]
                ),
                "z_score": float(fit.truth_z_scores[j]),
            }
        )
    # Additional derived metal-ion density uncertainty from log propagation.
    sens_lnne = S_rel.loc["electron_density_m3"].to_numpy(dtype=float)
    sens_lnfion = S_rel.loc["metal_ion_fraction"].to_numpy(dtype=float)
    theta_vec = fit.x
    sens_lnnmi = (sens_lnne + sens_lnfion) / theta_vec  # d ln(n_e fion)/d theta
    rel_sigma_metal_ion_density = math.sqrt(max(float(sens_lnnmi @ cov_theta @ sens_lnnmi), 0.0))
    return {
        "parameter_table": pd.DataFrame(parameter_rows),
        "output_table": pd.DataFrame(rows),
        "in_domain_mc_fraction": in_domain_fraction,
        "metal_ion_density_relative_sigma_linear": float(rel_sigma_metal_ion_density),
        "mc_samples": int(config.mc_samples),
    }


def export_mode_c_state(
    model: ModeCObservationModel,
    fit: SurrogateAssistedFit,
    uq: Mapping[str, Any],
    *,
    state_id: str = "phase5-ar-al-assimilated-mode-c",
    heldout_overall: Mapping[str, Any] | None = None,
    profiles: Mapping[str, Any] | None = None,
    applicability_extra: Mapping[str, Any] | None = None,
) -> PlasmaState:
    """Build physics state at fitted parameters and export as Mode C PlasmaState with UQ."""
    model_obj, params_obj, steady, cfg = model.build_steady(fit.x)
    base = model.predict(fit.x)
    out_table = uq["output_table"].set_index("output")
    rel_ne = float(out_table.loc["electron_density_m3", "relative_sigma_linear"])
    rel_te = float(out_table.loc["electron_temperature_eV", "relative_sigma_linear"])
    rel_nm = float(out_table.loc["metal_absorption_density_m3", "relative_sigma_linear"])
    rel_nmi = float(uq["metal_ion_density_relative_sigma_linear"])
    uncertainty = {
        "electron_density_m3": np.array([[rel_ne * steady.electron_density_m3]], dtype=float),
        "electron_temperature_eV": np.array([[rel_te * steady.electron_temperature_eV]], dtype=float),
        "species/Al": np.array([[rel_nm * float(steady.state[2])]], dtype=float),
        "species/Al+": np.array([[rel_nmi * float(steady.state[3])]], dtype=float),
    }
    parameter_summary = uq["parameter_table"].to_dict(orient="records")
    provenance_extra = {
        "mode_c_assimilation": {
            "observations_origin": "synthetic",
            "channels": list(fit.config.channels),
            "relative_sigma": dict(fit.config.relative_sigma),
            "oes_calibration_au": OES_AR_CALIBRATION,
            "reference_condition": dict(fit.config.reference_condition),
            "training_seed": int(fit.config.training_seed),
            "parameters_fitted": fit.param_dict(),
            "parameter_names": list(PARAMETER_NAMES),
            "parameter_truth_synthetic": fit.truth.tolist(),
            "truth_relative_errors": fit.truth_relative_errors.tolist(),
            "std_errors": fit.std_errors.tolist(),
            "relative_std_errors": fit.relative_std_errors.tolist(),
            "correlation": fit.correlation.tolist(),
            "covariance": fit.covariance.tolist(),
            "singular_values": fit.singular_values.tolist(),
            "rank": int(fit.rank),
            "identifiable": bool(fit.identifiable),
            "condition_number": fit.condition_number,
            "chi2": fit.chi2,
            "dof": fit.dof,
            "reduced_chi2": fit.reduced_chi2,
            "refinement": "surrogate_chebyshev_search_plus_physics_gauss_newton_refinement",
            "surrogate": fit.surrogate.metadata(),
            "timing": dict(fit.timing),
            "refinement_history": fit.refinement_history.to_dict(orient="records"),
            "parameter_uq": parameter_summary,
            "output_uq": uq["output_table"].to_dict(orient="records"),
            "heldout_validation": dict(heldout_overall) if heldout_overall is not None else None,
            "profiles": {
                key: {"interval_95": dict(value)} for key, value in (profiles or {}).items()
            },
            "notes": (
                "Synthetic Mode C assimilation demonstration: observations are synthetic instrument proxies; "
                "final parameters/state are computed by the physics baseline model; the Chebyshev surrogate "
                "is only a bounded-domain search accelerator (not an end-to-end black-box process->state model)."
            ),
        },
    }
    applicability = {
        "status": "synthetic_benchmark",
        "assimilation_mode": "C",
        "observations_origin": "synthetic",
        "observation_channels": list(fit.config.channels),
        "surrogate_used": "bounded_domain_chebyshev_then_physics_refined",
        "notes": (
            "Mode C assimilated state from synthetic electrical + Ar OES + metal absorption observables; "
            "no real experiment or real device closed-loop control."
        ),
    }
    if applicability_extra:
        applicability.update(dict(applicability_extra))
    return metal_steady_to_plasma_state(
        model_obj,
        steady,
        mode="C",
        state_id=state_id,
        voltage_V=float(cfg["voltage_V"]),
        current_A=float(cfg["current_A"]),
        power_coupling_efficiency=float(fit.x[0]),
        uncertainty=uncertainty,
        applicability=applicability,
        provenance_extra=provenance_extra,
    )


def run_assimilation_study(config: AssimilationConfig) -> dict[str, Any]:
    """Run the full synthetic Mode C study and return all artifacts as objects."""
    from pvdplasmatwin.data import (
        get_bundled_synthetic_target,
        load_bundled_synthetic_dataset,
        load_bundled_synthetic_metal_dataset,
    )

    ar_rates = load_bundled_synthetic_dataset()
    metal_rates = load_bundled_synthetic_metal_dataset()
    target = get_bundled_synthetic_target("Al")
    model = ModeCObservationModel(ar_rates, metal_rates, target, config.reference_condition)
    train_frames = []
    for replicate in range(int(config.training_replicates)):
        rep_frame = generate_synthetic_observations(
            model,
            config.truth_parameters,
            config.reference_condition,
            channels=config.channels,
            relative_sigma=config.relative_sigma,
            seed=int(config.training_seed) + replicate,
            dataset="train",
            condition_id="reference",
        )
        rep_frame["replicate"] = int(replicate)
        train_frames.append(rep_frame)
    train_frame = pd.concat(train_frames, ignore_index=True)
    train_obs = observation_arrays(train_frame, config.channels, condition_id="reference")
    # Generate held-out observations at truth with independent noise.
    heldout_frames = []
    for idx, condition in enumerate(config.heldout_conditions):
        cond_override = {k: v for k, v in dict(condition).items() if k != "name"}
        cond_id = str(condition.get("name", f"heldout_{idx + 1}"))
        heldout_frames.append(
            generate_synthetic_observations(
                model,
                config.truth_parameters,
                cond_override,
                channels=config.channels,
                relative_sigma=config.relative_sigma,
                seed=config.validation_seed + idx,
                dataset="validation",
                condition_id=cond_id,
            )
        )
    heldout_frame = pd.concat(heldout_frames, ignore_index=True) if heldout_frames else pd.DataFrame()

    # Fusion identifiability and surrogate
    fusion = fusion_identifiability_study(model, config)
    surrogate = build_response_surrogate(model, config)
    assisted = surrogate_assisted_fit(model, train_obs, config, surrogate=surrogate)
    baseline = fit_physics_baseline(model, train_obs, config)

    # Surrogate error on independent random points inside the declared box
    rng = np.random.default_rng(int(config.surrogate_test_seed))
    test_points = np.column_stack(
        [
            rng.uniform(lo, hi, size=int(config.surrogate_test_points))
            for lo, hi in config.parameter_bounds
        ]
    )
    # Avoid points too close to truth? no need; random interior points.
    errors = evaluate_surrogate_errors(
        surrogate,
        test_points,
        lambda x: model.predict_vector(x),
    )
    rel_cols = [c for c in errors.columns if c.startswith("rel_error_")]
    error_summary = pd.DataFrame(
        {
            "output": [c.replace("rel_error_", "") for c in rel_cols],
            "max_relative_error": [float(errors[c].max()) for c in rel_cols],
            "mean_relative_error": [float(errors[c].mean()) for c in rel_cols],
        }
    )
    speed = benchmark_surrogate_speed(
        surrogate,
        lambda x: model.predict_vector(x),
        test_points,
        n_surrogate_evaluations=200,
        n_physics_evaluations=8,
    )
    # Profile likelihoods using the surrogate with the same training observations.
    profiles = profile_likelihood_study_with_observations(
        model, config, train_obs, assisted.x, surrogate
    )
    # Held-out validation with fitted physics parameters
    validation = heldout_validation(model, assisted.x, config, heldout_frame) if not heldout_frame.empty else None
    uq = uncertainty_analysis(model, assisted, config)
    return {
        "config": config,
        "model": model,
        "target": target,
        "ar_rates": ar_rates,
        "metal_rates": metal_rates,
        "train_frame": train_frame,
        "train_observations": train_obs,
        "heldout_frame": heldout_frame,
        "fusion": fusion,
        "surrogate": surrogate,
        "assisted_fit": assisted,
        "baseline_fit": baseline,
        "surrogate_errors": errors,
        "surrogate_error_summary": error_summary,
        "surrogate_speed": speed,
        "profiles": profiles,
        "heldout_validation": validation,
        "uq": uq,
    }
