"""Berg synthetic observations, inversion, validation and OES-only benchmark.

Built on the shared ``pvdplasmatwin.inference`` bounded-NLS / profile helpers.
The legacy regression fixture in ``results/phase4/tables`` was generated from
the archived PVDStateLab implementation; this module does not import legacy.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Iterable, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from pvdplasmatwin.inference.least_squares import (
    LeastSquaresResult,
    least_squares_identifiability,
    profile_interval,
    profile_likelihood,
)
from pvdplasmatwin.surface.berg import theta_target_steady_at_pressure
from pvdplasmatwin.surface.parameters import BergParameters
from pvdplasmatwin.surface.protocols import Protocol
from pvdplasmatwin.surface.solver import DEFAULT_ATOL, SimulationResult, _atol_vector, simulate_protocol

ALL_CHANNELS = ("p_Pa", "rel_flux", "oes")
CHANNEL_INFO: dict[str, dict[str, str]] = {
    "p_Pa": {"label": "反应气体分压 p", "unit": "Pa", "virtual_sensor": "质谱/电容薄膜规等效混合腔分压"},
    "rel_flux": {"label": "相对沉积通量 Φ_rel", "unit": "1", "virtual_sensor": "石英微天平/沉积速率等效归一化金属原子通量"},
    "oes": {"label": "归一化金属发射强度（OES 代理）", "unit": "1", "virtual_sensor": "与靶面金属分数 (1-theta_t) 成正比的已校准虚拟光发射信号"},
}
DEFAULT_NOISE: dict[str, dict[str, float]] = {
    "p_Pa": {"relative": 0.02, "absolute": 1.0e-5},
    "rel_flux": {"relative": 0.015, "absolute": 1.0e-4},
    "oes": {"relative": 0.015, "absolute": 1.0e-4},
}
FIT_PARAM_NAMES = ["alpha_target", "alpha_collector", "yield_compound"]
FIT_METHOD = "LSODA"
FIT_RTOL = 1.0e-8
FIT_ATOL = (1.0e-10, 1.0e-11, 1.0e-11)
PENALTY_RESIDUAL = 1.0e6


def noise_sigma(channel: str, values, noise: Mapping[str, Mapping[str, float]] | None = None):
    cfg_all = DEFAULT_NOISE if noise is None else noise
    cfg = cfg_all.get(channel, DEFAULT_NOISE[channel])
    rel = float(cfg.get("relative", 0.0))
    absolute = float(cfg.get("absolute", 0.0))
    value = np.asarray(values, dtype=float)
    return np.sqrt((rel * np.abs(value)) ** 2 + absolute**2)


def generate_synthetic_observations(
    params: BergParameters,
    protocols: Sequence[Protocol],
    *,
    channels: Iterable[str] = ALL_CHANNELS,
    noise: Mapping[str, Mapping[str, float]] | None = None,
    seed: int = 42,
    include_truth: bool = False,
    method: str = "LSODA",
    rtol: float = 1.0e-8,
) -> pd.DataFrame:
    """Simulate protocols, add independent Gaussian noise and return a wide table."""
    channels = list(channels)
    for channel in channels:
        if channel not in CHANNEL_INFO:
            raise ValueError(f"Unknown observation channel {channel!r}")
    noise_cfg = DEFAULT_NOISE if noise is None else noise
    rng = np.random.default_rng(int(seed))
    frames: list[pd.DataFrame] = []
    for protocol in protocols:
        sim = simulate_protocol(params, protocol, method=method, rtol=rtol)
        data: dict[str, Any] = {
            "protocol_id": protocol.name,
            "dataset": protocol.dataset,
            "q_init_sccm": protocol.initial_q_sccm,
            "initial_branch": protocol.initial_branch,
            "time_s": sim.time_s,
            "q_sccm": sim.q_sccm,
        }
        for channel in channels:
            truth = sim.observations[channel]
            sigma = noise_sigma(channel, truth, noise_cfg)
            data[channel] = truth + rng.normal(0.0, sigma)
            if include_truth:
                data[f"{channel}_true"] = truth
                data[f"{channel}_sigma"] = sigma
        frames.append(pd.DataFrame(data))
    return pd.concat(frames, ignore_index=True)


@dataclass
class PreparedObservations:
    dataset: str | None
    channels: list[str]
    items: list[dict[str, Any]]
    n_residuals: int


def select_protocols(protocols: Sequence[Protocol], dataset: str | None) -> list[Protocol]:
    if dataset is None:
        return list(protocols)
    return [protocol for protocol in protocols if protocol.dataset == dataset]


def prepare_observations(
    observations: pd.DataFrame,
    protocols: Sequence[Protocol],
    channels: Sequence[str],
    *,
    noise: Mapping[str, Mapping[str, float]] | None = None,
    dataset: str | None = "train",
) -> PreparedObservations:
    channel_list = list(channels)
    if not channel_list:
        raise ValueError("at least one observation channel is required")
    for channel in channel_list:
        if channel not in CHANNEL_INFO:
            raise ValueError(f"unknown observation channel {channel!r}")
    noise_cfg = DEFAULT_NOISE if noise is None else noise
    frame = observations.copy()
    selected = select_protocols(protocols, dataset)
    names = {protocol.name for protocol in selected}
    frame = frame[frame["protocol_id"].isin(names)]
    if len(frame) == 0:
        raise ValueError(f"no observations for dataset={dataset!r}")
    items: list[dict[str, Any]] = []
    total = 0
    for protocol in selected:
        group = frame[frame["protocol_id"] == protocol.name].sort_values("time_s", kind="mergesort")
        if len(group) == 0:
            continue
        times_all = group["time_s"].to_numpy(dtype=float)
        entries = []
        for channel in channel_list:
            if channel not in group.columns:
                continue
            values = group[channel].to_numpy(dtype=float)
            mask = np.isfinite(values)
            if not np.any(mask):
                continue
            obs = values[mask]
            times = times_all[mask]
            sigma = np.maximum(noise_sigma(channel, obs, noise_cfg), 1.0e-15)
            entries.append({"channel": channel, "times": times, "observed": obs, "sigma": sigma})
            total += int(times.size)
        if entries:
            items.append(
                {
                    "protocol": protocol,
                    "channels": entries,
                    "t_min": float(times_all[0]),
                    "t_max": float(times_all[-1]),
                }
            )
    if total == 0:
        raise ValueError("selected channels have no valid observations")
    return PreparedObservations(dataset=dataset, channels=channel_list, items=items, n_residuals=total)


def residuals_for_params(
    params: BergParameters,
    prepared: PreparedObservations,
    *,
    method: str = FIT_METHOD,
    rtol: float = FIT_RTOL,
    atol=FIT_ATOL,
) -> np.ndarray:
    atol_vec = _atol_vector(atol)
    pieces: list[np.ndarray] = []
    for item in prepared.items:
        protocol: Protocol = item["protocol"]
        try:
            sim = simulate_protocol(params, protocol, method=method, rtol=rtol, atol=atol_vec)
        except Exception:
            return np.full(prepared.n_residuals, PENALTY_RESIDUAL, dtype=float)
        for entry in item["channels"]:
            channel = entry["channel"]
            pred = np.interp(entry["times"], sim.time_s, sim.observations[channel])
            pieces.append((pred - entry["observed"]) / entry["sigma"])
    residual = np.concatenate(pieces) if pieces else np.empty(0)
    if residual.size != prepared.n_residuals or np.any(~np.isfinite(residual)):
        return np.full(prepared.n_residuals, PENALTY_RESIDUAL, dtype=float)
    return residual


def params_from_x(base: BergParameters, param_names: Sequence[str], x: Sequence[float]) -> BergParameters:
    return base.with_updates(**{name: float(value) for name, value in zip(param_names, x)})


@dataclass
class BergFitResult:
    result: LeastSquaresResult
    prepared: PreparedObservations
    base_params: BergParameters
    param_names: tuple[str, ...]
    residual_fn: Any

    @property
    def x(self) -> np.ndarray:
        return self.result.x

    @property
    def success(self) -> bool:
        return self.result.success

    @property
    def n_residuals(self) -> int:
        return int(self.prepared.n_residuals)

    @property
    def chi2(self) -> float:
        return float(2.0 * self.result.cost)

    @property
    def dof(self) -> int:
        return int(self.n_residuals - len(self.param_names))

    @property
    def reduced_chi2(self) -> float:
        return float(self.chi2 / self.dof) if self.dof > 0 else float("nan")

    @property
    def identifiable(self) -> bool:
        return bool(self.result.identifiable)

    @property
    def rank(self) -> int:
        return int(self.result.rank)

    @property
    def condition_number(self) -> float:
        return float(self.result.condition_number)

    @property
    def standard_errors(self) -> np.ndarray:
        return self.result.standard_errors

    @property
    def correlation(self) -> np.ndarray:
        return self.result.parameter_correlation

    def param_dict(self) -> dict[str, float]:
        return {name: float(value) for name, value in zip(self.param_names, self.result.x)}

    def std_error_dict(self) -> dict[str, float]:
        return {name: float(value) for name, value in zip(self.param_names, self.result.standard_errors)}

    def to_frame(self, true_values: Mapping[str, float] | None = None) -> pd.DataFrame:
        rows = []
        for i, name in enumerate(self.param_names):
            row: dict[str, Any] = {
                "parameter": name,
                "estimate": float(self.result.x[i]),
                "std_error": float(self.result.standard_errors[i]),
                "lower_bound": float(self.result.lower[i]),
                "upper_bound": float(self.result.upper[i]),
            }
            if true_values is not None and name in true_values:
                truth = float(true_values[name])
                row["true_value"] = truth
                row["abs_error"] = float(self.result.x[i] - truth)
                row["rel_error"] = float((self.result.x[i] - truth) / truth) if truth != 0.0 else np.nan
                std = float(self.result.standard_errors[i])
                row["z_score"] = float((self.result.x[i] - truth) / std) if np.isfinite(std) and std > 0.0 else np.nan
            rows.append(row)
        return pd.DataFrame(rows)


def fit_berg_parameters(
    base_params: BergParameters,
    observations: pd.DataFrame,
    protocols: Sequence[Protocol],
    param_names: Sequence[str],
    lower: Mapping[str, float],
    upper: Mapping[str, float],
    *,
    channels: Sequence[str] = ("p_Pa", "rel_flux"),
    initial: Mapping[str, float],
    noise: Mapping[str, Mapping[str, float]] | None = None,
    dataset: str = "train",
    method: str = FIT_METHOD,
    rtol: float = FIT_RTOL,
    atol: float | Sequence[float] = FIT_ATOL,
    max_nfev: int = 90,
) -> BergFitResult:
    names = tuple(str(name) for name in param_names)
    prepared = prepare_observations(
        observations, protocols, channels, noise=noise, dataset=dataset
    )
    x0 = [float(initial[name]) for name in names]
    lb = [float(lower[name]) for name in names]
    ub = [float(upper[name]) for name in names]

    def residual_fn(x: np.ndarray) -> np.ndarray:
        params = params_from_x(base_params, names, x)
        return residuals_for_params(params, prepared, method=method, rtol=rtol, atol=atol)

    result = least_squares_identifiability(
        residual_fn, x0, lb, ub, parameter_names=names, max_nfev=int(max_nfev)
    )
    return BergFitResult(
        result=result,
        prepared=prepared,
        base_params=base_params,
        param_names=names,
        residual_fn=residual_fn,
    )


def profile_berg_parameter(
    fit: BergFitResult,
    parameter: str,
    *,
    n_points: int = 11,
    span_sigma: float = 4.0,
    threshold: float = 3.84,
    max_nfev: int = 50,
) -> dict[str, Any]:
    """Profile likelihood around a Berg fit using the shared inference utilities."""
    names = list(fit.param_names)
    if parameter not in names:
        raise ValueError(f"unknown parameter {parameter!r}")
    idx = names.index(parameter)
    x_hat = fit.x
    sigma = float(fit.standard_errors[idx])
    lb = fit.result.lower
    ub = fit.result.upper
    if np.isfinite(sigma) and sigma > 0.0:
        lo = max(float(lb[idx]), float(x_hat[idx] - span_sigma * sigma))
        hi = min(float(ub[idx]), float(x_hat[idx] + span_sigma * sigma))
    else:
        lo = float(lb[idx])
        hi = float(ub[idx])
    grid = np.linspace(lo, hi, int(n_points))
    # Profile residual: use least_squares with fixed parameter; reference cost = fit cost.
    frame = profile_likelihood(
        fit.residual_fn,
        x_hat,
        names,
        parameter,
        grid,
        lb,
        ub,
        reference_cost=fit.result.cost,
        max_nfev=int(max_nfev),
    )
    frame = frame.rename(columns={"value": "fixed_value", "cost": "cost", "delta_cost": "delta_chi2"})
    frame["delta_chi2"] = 2.0 * frame["delta_chi2"]
    interval = profile_interval(frame, threshold=threshold, delta_column="delta_chi2")
    return {
        "parameter": parameter,
        "frame": frame,
        "threshold": float(threshold),
        "interval": interval,
    }


def evaluate_berg_predictions(
    params: BergParameters,
    observations: pd.DataFrame,
    protocols: Sequence[Protocol],
    channels: Sequence[str],
    *,
    noise: Mapping[str, Mapping[str, float]] | None = None,
    dataset: str | None = "validation",
    method: str = FIT_METHOD,
    rtol: float = FIT_RTOL,
    atol: float | Sequence[float] = FIT_ATOL,
) -> dict[str, Any]:
    noise_cfg = DEFAULT_NOISE if noise is None else noise
    selected = select_protocols(protocols, dataset)
    names = {protocol.name for protocol in selected}
    frame = observations[observations["protocol_id"].isin(names)]
    if dataset is not None and "dataset" in frame.columns:
        frame = frame[frame["dataset"] == dataset]
    if len(frame) == 0:
        raise ValueError(f"no observations for dataset={dataset!r}")
    atol_vec = _atol_vector(atol)
    pieces: list[pd.DataFrame] = []
    rows: list[dict[str, Any]] = []
    all_std: list[np.ndarray] = []
    for protocol in selected:
        group = frame[frame["protocol_id"] == protocol.name].sort_values("time_s", kind="mergesort")
        if len(group) == 0:
            continue
        sim: SimulationResult = simulate_protocol(params, protocol, method=method, rtol=rtol, atol=atol_vec)
        times_all = group["time_s"].to_numpy(dtype=float)
        for channel in channels:
            if channel not in group.columns:
                continue
            values = group[channel].to_numpy(dtype=float)
            mask = np.isfinite(values)
            if not np.any(mask):
                continue
            obs = values[mask]
            times = times_all[mask]
            pred = np.interp(times, sim.time_s, sim.observations[channel])
            sigma = np.maximum(noise_sigma(channel, obs, noise_cfg), 1.0e-15)
            std_res = (pred - obs) / sigma
            all_std.append(std_res)
            err = pred - obs
            ss_res = float(np.sum(err**2))
            ss_tot = float(np.sum((obs - np.mean(obs)) ** 2))
            rows.append(
                {
                    "protocol_id": protocol.name,
                    "channel": channel,
                    "n": int(obs.size),
                    "rmse": float(np.sqrt(np.mean(err**2))),
                    "mae": float(np.mean(np.abs(err))),
                    "bias": float(np.mean(err)),
                    "rmse_over_sigma": float(np.sqrt(np.mean(std_res**2))),
                    "r2": 1.0 - ss_res / ss_tot if ss_tot > 0.0 else np.nan,
                }
            )
            pieces.append(
                pd.DataFrame(
                    {
                        "protocol_id": protocol.name,
                        "dataset": protocol.dataset,
                        "channel": channel,
                        "time_s": times,
                        "observed": obs,
                        "predicted": pred,
                        "standardized_residual": std_res,
                    }
                )
            )
    stacked = np.concatenate(all_std) if all_std else np.empty(0)
    overall = {
        "n": int(stacked.size),
        "chi2": float(np.dot(stacked, stacked)),
        "rmse_over_sigma": float(np.sqrt(np.mean(stacked**2))) if stacked.size else float("nan"),
        "mean_abs_standardized_residual": float(np.mean(np.abs(stacked))) if stacked.size else float("nan"),
    }
    return {
        "predictions": pd.concat(pieces, ignore_index=True) if pieces else pd.DataFrame(),
        "metrics": pd.DataFrame(rows),
        "overall": overall,
    }


def fit_steady_oes_benchmark(
    true_params: BergParameters,
    *,
    p_min_Pa: float = 1.0e-4,
    p_max_Pa: float = 0.05,
    n_points: int = 40,
    alpha_bounds: tuple[float, float] = (0.05, 0.5),
    yield_bounds: tuple[float, float] = (0.02, 0.3),
    starts: Sequence[tuple[float, float]] = ((0.3, 0.2), (0.075, 0.05)),
) -> dict[str, Any]:
    """Steady target-OES-only benchmark (pressure prescribed): only Y_c/alpha_t is identifiable."""
    p_grid = np.geomspace(float(p_min_Pa), float(p_max_Pa), int(n_points))
    observed = np.asarray(theta_target_steady_at_pressure(true_params, p_grid), dtype=float)
    names = ("alpha_target", "yield_compound")
    lb = np.array([alpha_bounds[0], yield_bounds[0]], dtype=float)
    ub = np.array([alpha_bounds[1], yield_bounds[1]], dtype=float)

    def make_residual():
        def residual(x: np.ndarray) -> np.ndarray:
            candidate = true_params.with_updates(alpha_target=float(x[0]), yield_compound=float(x[1]))
            pred = np.asarray(theta_target_steady_at_pressure(candidate, p_grid), dtype=float)
            return pred - observed

        return residual

    fits = []
    for start in starts:
        residual = make_residual()
        result = least_squares(
            residual,
            np.array(start, dtype=float),
            bounds=(lb, ub),
            method="trf",
            jac="3-point",
            x_scale="jac",
            ftol=1e-13,
            xtol=1e-13,
            gtol=1e-13,
            max_nfev=150,
        )
        fits.append(result)
    # Build a generic fit wrapper for the first start to reuse profile helper.
    residual = make_residual()
    result0 = least_squares_identifiability(
        residual,
        np.array(starts[0]),
        lb,
        ub,
        parameter_names=names,
        relative_rank_tolerance=1.0e-6,
        max_nfev=150,
    )
    fit_wrapper = BergFitResult(
        result=result0,
        prepared=PreparedObservations(dataset="steady_pressure_controlled", channels=["steady_target_oes"], items=[], n_residuals=int(p_grid.size)),
        base_params=true_params,
        param_names=names,
        residual_fn=residual,
    )
    # For a structurally flat benchmark, use the full bounded grid instead of a sigma-based window.
    grid = np.linspace(alpha_bounds[0], alpha_bounds[1], 21)
    frame = profile_likelihood(
        residual, result0.x, names, "alpha_target", grid, lb, ub, reference_cost=result0.cost, max_nfev=100
    )
    frame = frame.rename(columns={"value": "fixed_value"})
    frame["delta_chi2"] = 2.0 * frame["delta_cost"]
    interval = profile_interval(
        frame.rename(columns={"fixed_value": "value"}),
        threshold=3.841458820694124,
        delta_column="delta_chi2",
    )

    def p_star(alpha: float, y_comp: float) -> float:
        return float(
            (true_params.stoichiometry_z / 2.0)
            * true_params.ion_flux_m2_s
            * y_comp
            / (alpha * true_params.effective_flux_coefficient_m2_s_pa)
        )

    return {
        "p_grid_Pa": p_grid,
        "observed_theta_target": observed,
        "fits": fits,
        "fit_a": result0,
        "rank": int(result0.rank),
        "identifiable": bool(result0.identifiable),
        "correlation": result0.parameter_correlation,
        "singular_values": result0.singular_values,
        "condition_number": float(result0.condition_number),
        "p_star_true_Pa": p_star(true_params.alpha_target, true_params.yield_compound),
        "p_star_fits_Pa": [p_star(float(fit.x[0]), float(fit.x[1])) for fit in fits],
        "profile": frame,
        "interval_95": interval,
        "fit_wrapper": fit_wrapper,
    }
