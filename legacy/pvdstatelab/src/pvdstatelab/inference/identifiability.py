"""Profile likelihood, sensitivity diagnostics and identifiability verdicts."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Callable, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from scipy.stats import chi2 as chi2_dist

from pvdstatelab.data.protocols import Protocol
from pvdstatelab.inference.least_squares import (
    DIFF_STEP,
    PENALTY_RESIDUAL,
    FitResult,
    fit_parameters,
    params_from_x,
    prepare_observations,
    residuals_for_params,
)
from pvdstatelab.physics.parameters import BergParameters

PROFILE_THRESHOLD_95 = float(chi2_dist.ppf(0.95, 1))


@dataclass
class ProfileResult:
    parameter: str
    param_names: list[str]
    fixed_values: np.ndarray
    chi2: np.ndarray
    delta_chi2: np.ndarray
    ci_low: float
    ci_high: float
    ci_bounded_low: bool
    ci_bounded_high: bool
    threshold: float = PROFILE_THRESHOLD_95
    n_optimizations: int = 0
    n_failed: int = 0
    free_estimates: list[dict[str, float]] | None = None

    def to_frame(self) -> pd.DataFrame:
        data: dict[str, Any] = {
            "parameter": self.parameter,
            "fixed_value": self.fixed_values,
            "chi2": self.chi2,
            "delta_chi2": self.delta_chi2,
        }
        if self.free_estimates:
            names = list(self.free_estimates[0].keys())
            for name in names:
                data[f"fit_{name}"] = [row.get(name, np.nan) for row in self.free_estimates]
        return pd.DataFrame(data)

    def summary_dict(self) -> dict[str, Any]:
        return {
            "parameter": self.parameter,
            "fixed_values": self.fixed_values,
            "chi2": self.chi2,
            "delta_chi2": self.delta_chi2,
            "ci_low": self.ci_low,
            "ci_high": self.ci_high,
            "ci_bounded_low": self.ci_bounded_low,
            "ci_bounded_high": self.ci_bounded_high,
            "threshold": self.threshold,
            "n_optimizations": self.n_optimizations,
            "n_failed": self.n_failed,
            "free_estimates": self.free_estimates,
        }


def _profile_grid(
    x_hat: float,
    lower: float,
    upper: float,
    se: float,
    n_points: int,
    span_sigma: float,
    fixed_grid: Sequence[float] | None,
) -> np.ndarray:
    if fixed_grid is not None:
        grid = np.asarray(sorted(float(v) for v in fixed_grid), dtype=float)
        if grid.size < 2 or np.any(grid < lower) or np.any(grid > upper):
            raise ValueError("fixed_grid 至少两点且必须位于参数边界内")
        return grid
    if np.isfinite(se) and se > 0.0:
        half = span_sigma * se
        lo = max(lower, x_hat - half)
        hi = min(upper, x_hat + half)
        if hi - lo < 1.0e-12 * (upper - lower):
            return np.linspace(lower, upper, int(n_points))
        # Keep the resolution tied to the local standard error; never widen to a
        # fraction of the parameter bounds, which would coarsen the CI crossing.
        grid = np.linspace(lo, hi, int(n_points) - 1)
        grid = np.unique(np.clip(np.append(grid, x_hat), lower, upper))
        return grid
    return np.linspace(lower, upper, int(n_points))


def profile_likelihood_generic(
    residual_fun: Callable[[np.ndarray], np.ndarray],
    x_hat: np.ndarray,
    lower: np.ndarray,
    upper: np.ndarray,
    param_names: Sequence[str],
    *,
    chi2_min: float | None = None,
    se_by_param: Mapping[str, float] | None = None,
    parameter: str,
    n_points: int = 11,
    span_sigma: float = 4.0,
    fixed_grid: Sequence[float] | None = None,
    max_nfev: int = 50,
    diff_step: float = DIFF_STEP,
) -> ProfileResult:
    """One-parameter profile likelihood with all other parameters re-optimized."""
    names = list(param_names)
    x_hat = np.asarray(x_hat, dtype=float)
    lo = np.asarray(lower, dtype=float)
    hi = np.asarray(upper, dtype=float)
    if parameter not in names:
        raise ValueError(f"未知参数 {parameter!r}")
    j = names.index(parameter)
    if chi2_min is None:
        r0 = residual_fun(x_hat)
        chi2_min = float(np.dot(r0, r0))
    se_j = float(se_by_param.get(parameter, np.inf)) if se_by_param else np.inf
    grid = _profile_grid(x_hat[j], lo[j], hi[j], se_j, n_points, span_sigma, fixed_grid)

    free = [k for k in range(len(names)) if k != j]
    chi2_values = np.empty(grid.size, dtype=float)
    free_estimates: list[dict[str, float]] = []
    n_opt = 0
    n_failed = 0
    for idx, value in enumerate(grid):
        x_full = x_hat.copy()
        x_full[j] = value
        if not free:
            res = residual_fun(x_full)
            chi2_values[idx] = float(np.dot(res, res))
            free_estimates.append({})
            continue

        x0_free = np.clip(x_hat[free], lo[free], hi[free])

        def objective(z: np.ndarray) -> np.ndarray:
            trial = x_full.copy()
            trial[free] = z
            return residual_fun(trial)

        result = least_squares(
            objective,
            x0_free,
            bounds=(lo[free], hi[free]),
            method="trf",
            jac="3-point",
            diff_step=diff_step,
            x_scale="jac",
            ftol=1.0e-8,
            xtol=1.0e-8,
            gtol=1.0e-8,
            max_nfev=int(max_nfev),
        )
        n_opt += 1
        r = np.asarray(result.fun, dtype=float)
        if (not result.success) and (not np.all(np.isfinite(r))):
            n_failed += 1
        chi2_values[idx] = float(np.dot(r, r))
        estimates = {parameter: float(value)}
        for name, fitted_value in zip([names[k] for k in free], result.x):
            estimates[name] = float(fitted_value)
        free_estimates.append(estimates)

    delta = np.maximum(chi2_values - float(chi2_min), 0.0)
    k_min = int(np.argmin(delta))
    threshold = PROFILE_THRESHOLD_95
    if delta[k_min] > threshold:
        ci_low, ci_high = float("nan"), float("nan")
        bounded_low, bounded_high = False, False
    else:
        left = k_min
        while left > 0 and delta[left - 1] <= threshold:
            left -= 1
        if left == 0:
            ci_low = float(grid[0])
            bounded_low = False
        else:
            x0, x1 = grid[left - 1], grid[left]
            y0, y1 = delta[left - 1], delta[left]
            frac = (threshold - y0) / (y1 - y0) if y1 != y0 else 1.0
            ci_low = float(x0 + frac * (x1 - x0))
            bounded_low = True

        right = k_min
        while right < grid.size - 1 and delta[right + 1] <= threshold:
            right += 1
        if right == grid.size - 1:
            ci_high = float(grid[-1])
            bounded_high = False
        else:
            x0, x1 = grid[right], grid[right + 1]
            y0, y1 = delta[right], delta[right + 1]
            frac = (threshold - y0) / (y1 - y0) if y1 != y0 else 0.0
            ci_high = float(x0 + frac * (x1 - x0))
            bounded_high = True

    return ProfileResult(
        parameter=parameter,
        param_names=names,
        fixed_values=grid,
        chi2=chi2_values,
        delta_chi2=delta,
        ci_low=ci_low,
        ci_high=ci_high,
        ci_bounded_low=bool(bounded_low),
        ci_bounded_high=bool(bounded_high),
        threshold=threshold,
        n_optimizations=n_opt,
        n_failed=n_failed,
        free_estimates=free_estimates,
    )


def profile_likelihood(
    fit: FitResult,
    base_params: BergParameters,
    observations: pd.DataFrame,
    protocols: Sequence[Protocol],
    *,
    parameter: str,
    noise: Mapping[str, Mapping[str, float]] | None = None,
    n_points: int = 11,
    span_sigma: float = 4.0,
    fixed_grid: Sequence[float] | None = None,
    max_nfev: int = 50,
) -> ProfileResult:
    """Profile likelihood for a fit produced by fit_parameters."""
    cfg = fit.config
    noise_cfg = noise if noise is not None else cfg.get("noise")
    prepared = prepare_observations(
        observations,
        protocols,
        fit.channels,
        noise=noise_cfg,
        dataset=fit.dataset,
    )
    method = cfg.get("method", "LSODA")
    rtol = float(cfg.get("rtol", 1.0e-8))
    atol = cfg.get("atol", (1.0e-10, 1.0e-11, 1.0e-11))
    diff_step = float(cfg.get("diff_step", DIFF_STEP))

    def residual_fun(x: np.ndarray) -> np.ndarray:
        candidate = params_from_x(base_params, fit.param_names, x)
        return residuals_for_params(candidate, prepared, method=method, rtol=rtol, atol=atol)

    return profile_likelihood_generic(
        residual_fun,
        fit.x,
        fit.lower,
        fit.upper,
        fit.param_names,
        chi2_min=fit.chi2,
        se_by_param=fit.std_error_dict(),
        parameter=parameter,
        n_points=n_points,
        span_sigma=span_sigma,
        fixed_grid=fixed_grid,
        max_nfev=max_nfev,
        diff_step=diff_step,
    )


def run_profiles(
    fit: FitResult,
    base_params: BergParameters,
    observations: pd.DataFrame,
    protocols: Sequence[Protocol],
    *,
    noise: Mapping[str, Mapping[str, float]] | None = None,
    n_points: int = 11,
    span_sigma: float = 4.0,
    max_nfev: int = 50,
    parameters: Sequence[str] | None = None,
) -> dict[str, ProfileResult]:
    names = list(parameters) if parameters is not None else list(fit.param_names)
    return {
        name: profile_likelihood(
            fit,
            base_params,
            observations,
            protocols,
            parameter=name,
            noise=noise,
            n_points=n_points,
            span_sigma=span_sigma,
            max_nfev=max_nfev,
        )
        for name in names
    }


def identifiability_summary(
    fit: FitResult,
    profiles: Mapping[str, ProfileResult] | None = None,
    *,
    correlation_threshold: float = 0.98,
    condition_threshold: float = 1.0e5,
    profile_width_fraction_threshold: float = 0.5,
) -> dict[str, Any]:
    """Combine sensitivity-matrix, correlation and profile diagnostics."""
    names = list(fit.param_names)
    n_par = len(names)
    corr = np.asarray(fit.correlation, dtype=float)
    max_corr = 0.0
    max_pair: list[str] | None = None
    has_valid_corr = corr.size == n_par * n_par and np.all(np.isfinite(corr))
    if has_valid_corr and n_par > 1:
        for i in range(n_par):
            for j in range(i + 1, n_par):
                value = abs(float(corr[i, j]))
                if value > max_corr:
                    max_corr = value
                    max_pair = [names[i], names[j]]

    s_rel = np.asarray(fit.relative_singular_values, dtype=float)
    practical_rank_tolerance = 1.0e-6
    practical_rank = (
        int(np.sum(s_rel > practical_rank_tolerance * s_rel[0]))
        if s_rel.size and s_rel[0] > 0.0
        else 0
    )
    rank_deficient = (fit.relative_rank < n_par) or (practical_rank < n_par)
    ill_conditioned = (not np.isfinite(fit.condition_number)) or fit.condition_number > condition_threshold
    strong_correlation = has_valid_corr and max_corr > correlation_threshold

    profile_flags: dict[str, bool] = {}
    profile_info: dict[str, dict[str, Any]] = {}
    if profiles:
        for name, profile in profiles.items():
            lo = fit.lower[names.index(name)]
            hi = fit.upper[names.index(name)]
            span = hi - lo
            unbounded = (not profile.ci_bounded_low) or (not profile.ci_bounded_high)
            if np.isfinite(profile.ci_low) and np.isfinite(profile.ci_high) and span > 0:
                width_fraction = (profile.ci_high - profile.ci_low) / span
            else:
                width_fraction = np.inf
            wide = bool(unbounded or width_fraction > profile_width_fraction_threshold)
            profile_flags[name] = wide
            profile_info[name] = {
                "ci_low": profile.ci_low,
                "ci_high": profile.ci_high,
                "ci_bounded_low": profile.ci_bounded_low,
                "ci_bounded_high": profile.ci_bounded_high,
                "ci_width_fraction_of_bounds": width_fraction,
                "weak": wide,
            }
    profile_weak = any(profile_flags.values())
    identifiable = not (rank_deficient or ill_conditioned or strong_correlation or profile_weak)

    reasons: list[str] = []
    if rank_deficient:
        reasons.append("灵敏度矩阵相对秩亏，存在不可辨识方向")
    if ill_conditioned:
        reasons.append("相对灵敏度矩阵病态（条件数过大）")
    if strong_correlation:
        reasons.append(f"参数强相关（|r|={max_corr:.3f}，{max_pair}）")
    if profile_weak:
        weak_names = [k for k, v in profile_flags.items() if v]
        reasons.append(f"轮廓似然区间过宽或触及边界：{weak_names}")
    if identifiable:
        verdict = "在当前观测通道、工况与噪声假设下可辨识（合成数据方法验证）"
    else:
        verdict = "不可辨识或弱可辨识：" + "；".join(reasons)

    return {
        "identifiable": bool(identifiable),
        "verdict": verdict,
        "reasons": reasons,
        "flags": {
            "rank_deficient": bool(rank_deficient),
            "ill_conditioned": bool(ill_conditioned),
            "strong_correlation": bool(strong_correlation),
            "profile_weak": bool(profile_weak),
        },
        "relative_rank": int(fit.relative_rank),
        "practical_rank": int(practical_rank),
        "practical_rank_relative_tolerance": practical_rank_tolerance,
        "n_parameters": int(n_par),
        "relative_singular_values": [float(v) for v in fit.relative_singular_values],
        "min_relative_singular_value": float(fit.relative_singular_values[-1]),
        "condition_number": float(fit.condition_number),
        "max_abs_correlation": float(max_corr),
        "max_correlation_pair": max_pair,
        "correlation": fit.correlation,
        "profiles": profile_info,
    }
