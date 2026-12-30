"""Bounded nonlinear least-squares inversion of Berg-model parameters."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from pvdstatelab.data.cases import CHANNEL_INFO, DEFAULT_NOISE
from pvdstatelab.data.io import observation_frame, to_jsonable
from pvdstatelab.data.protocols import Protocol
from pvdstatelab.data.synthetic import noise_sigma
from pvdstatelab.physics.parameters import BergParameters
from pvdstatelab.solver.dynamic import DEFAULT_ATOL, _atol_vector, simulate_protocol

FIT_METHOD = "LSODA"
FIT_RTOL = 1.0e-8
FIT_ATOL = (1.0e-10, 1.0e-11, 1.0e-11)
DIFF_STEP = 1.0e-3
PENALTY_RESIDUAL = 1.0e6


@dataclass
class PreparedObservations:
    dataset: str | None
    channels: list[str]
    items: list[dict[str, Any]]
    n_residuals: int


@dataclass
class FitResult:
    param_names: list[str]
    x0: np.ndarray
    x: np.ndarray
    lower: np.ndarray
    upper: np.ndarray
    channels: list[str]
    dataset: str | None
    success: bool
    status: int
    message: str
    nfev: int
    njev: int
    chi2: float
    dof: int
    reduced_chi2: float
    n_residuals: int
    residual_vector: np.ndarray
    jacobian: np.ndarray
    covariance: np.ndarray
    std_errors: np.ndarray
    covariance_scaled: np.ndarray
    std_errors_scaled: np.ndarray
    correlation: np.ndarray
    singular_values: np.ndarray
    relative_singular_values: np.ndarray
    relative_rank: int
    condition_number: float
    config: dict[str, Any] = field(default_factory=dict)

    def param_dict(self) -> dict[str, float]:
        return {name: float(value) for name, value in zip(self.param_names, self.x)}

    def std_error_dict(self) -> dict[str, float]:
        return {name: float(value) for name, value in zip(self.param_names, self.std_errors)}

    def to_frame(self, true_values: Mapping[str, float] | None = None) -> pd.DataFrame:
        rows = []
        for i, name in enumerate(self.param_names):
            row: dict[str, Any] = {
                "parameter": name,
                "x0": float(self.x0[i]),
                "estimate": float(self.x[i]),
                "std_error": float(self.std_errors[i]),
                "std_error_scaled": float(self.std_errors_scaled[i]),
                "relative_std_error": (
                    float(self.std_errors[i] / abs(self.x[i])) if self.x[i] != 0 else np.inf
                ),
                "lower_bound": float(self.lower[i]),
                "upper_bound": float(self.upper[i]),
            }
            if true_values is not None and name in true_values:
                truth = float(true_values[name])
                row["true_value"] = truth
                row["abs_error"] = float(self.x[i] - truth)
                row["rel_error"] = float((self.x[i] - truth) / truth) if truth != 0 else np.nan
                z = (self.x[i] - truth) / self.std_errors[i] if self.std_errors[i] > 0 else np.nan
                row["z_score"] = float(z)
            rows.append(row)
        return pd.DataFrame(rows)

    def summary_dict(self) -> dict[str, Any]:
        return {
            "param_names": self.param_names,
            "x0": self.x0,
            "x": self.x,
            "lower": self.lower,
            "upper": self.upper,
            "channels": self.channels,
            "dataset": self.dataset,
            "success": self.success,
            "status": self.status,
            "message": self.message,
            "nfev": self.nfev,
            "njev": self.njev,
            "chi2": self.chi2,
            "dof": self.dof,
            "reduced_chi2": self.reduced_chi2,
            "n_residuals": self.n_residuals,
            "std_errors": self.std_errors,
            "std_errors_scaled": self.std_errors_scaled,
            "relative_singular_values": self.relative_singular_values,
            "relative_rank": self.relative_rank,
            "condition_number": self.condition_number,
            "correlation": self.correlation,
            "config": self.config,
        }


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
    channels = list(channels)
    if not channels:
        raise ValueError("至少选择一个观测通道")
    for channel in channels:
        if channel not in CHANNEL_INFO:
            raise ValueError(f"未知观测通道: {channel!r}")
    noise = DEFAULT_NOISE if noise is None else noise
    frame = observation_frame(observations)
    selected_protocols = select_protocols(protocols, dataset)
    names = {protocol.name for protocol in selected_protocols}
    frame = frame[frame["protocol_id"].isin(names)]
    if len(frame) == 0:
        raise ValueError(f"数据集中没有 dataset={dataset!r} 的有效观测")

    items: list[dict[str, Any]] = []
    total = 0
    for protocol in selected_protocols:
        group = frame[frame["protocol_id"] == protocol.name].sort_values("time_s", kind="mergesort")
        if len(group) == 0:
            continue
        channel_entries: list[dict[str, Any]] = []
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
            sigma = np.maximum(noise_sigma(channel, obs, dict(noise)), 1.0e-15)
            channel_entries.append(
                {
                    "channel": channel,
                    "times": times,
                    "observed": obs,
                    "sigma": sigma,
                }
            )
            total += int(times.size)
        if channel_entries:
            items.append(
                {
                    "protocol": protocol,
                    "channels": channel_entries,
                    "t_min": float(times_all[0]),
                    "t_max": float(times_all[-1]),
                }
            )
    if total == 0:
        raise ValueError("选定通道与数据集中没有有效观测值")
    return PreparedObservations(dataset=dataset, channels=channels, items=items, n_residuals=total)


def residuals_for_params(
    params: BergParameters,
    prepared: PreparedObservations,
    *,
    method: str = FIT_METHOD,
    rtol: float = FIT_RTOL,
    atol=FIT_ATOL,
) -> np.ndarray:
    """Whitened residual vector (prediction - observation) / sigma."""
    atol_vec = _atol_vector(atol)
    pieces: list[np.ndarray] = []
    for item in prepared.items:
        protocol: Protocol = item["protocol"]
        try:
            sim = simulate_protocol(
                params,
                protocol,
                method=method,
                rtol=rtol,
                atol=atol_vec,
            )
        except Exception:
            return np.full(prepared.n_residuals, PENALTY_RESIDUAL, dtype=float)
        for entry in item["channels"]:
            channel = entry["channel"]
            pred_curve = sim.observations[channel]
            pred = np.interp(entry["times"], sim.time_s, pred_curve)
            pieces.append((pred - entry["observed"]) / entry["sigma"])
    residual = np.concatenate(pieces) if pieces else np.empty(0)
    if residual.size != prepared.n_residuals or np.any(~np.isfinite(residual)):
        return np.full(prepared.n_residuals, PENALTY_RESIDUAL, dtype=float)
    return residual


def params_from_x(base: BergParameters, param_names: Sequence[str], x: Sequence[float]) -> BergParameters:
    return base.with_updates(**{name: float(value) for name, value in zip(param_names, x)})


def _central_difference_jacobian(
    fun,
    x: np.ndarray,
    lower: np.ndarray,
    upper: np.ndarray,
    rel_step: float = DIFF_STEP,
) -> np.ndarray:
    x = np.asarray(x, dtype=float)
    f0 = fun(x)
    jac = np.zeros((f0.size, x.size), dtype=float)
    span = upper - lower
    for j in range(x.size):
        h = rel_step * max(abs(x[j]), 1.0e-3)
        h = min(h, 0.45 * span[j])
        if h <= 0.0:
            raise ValueError("degenerate parameter bounds")
        xp = x.copy()
        xm = x.copy()
        upper_ok = x[j] + h <= upper[j]
        lower_ok = x[j] - h >= lower[j]
        if upper_ok and lower_ok:
            xp[j] = x[j] + h
            xm[j] = x[j] - h
            jac[:, j] = (fun(xp) - fun(xm)) / (2.0 * h)
        elif upper_ok:
            xp[j] = x[j] + h
            jac[:, j] = (fun(xp) - f0) / h
        else:
            xm[j] = x[j] - h
            jac[:, j] = (f0 - fun(xm)) / h
    return jac


def _covariance_from_jacobian(
    jac: np.ndarray, x: np.ndarray, reduced_chi2: float, dof: int
) -> tuple[
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    int,
    float,
]:
    n_res, n_par = jac.shape
    u, s, vt = np.linalg.svd(jac, full_matrices=False)
    _, s_rel, _ = np.linalg.svd(jac * x[None, :], full_matrices=False)
    eps = np.finfo(float).eps
    tol = max(n_res, n_par) * eps * (s[0] if s.size else 0.0)
    rank = int(np.sum(s > tol))
    tol_rel = max(n_res, n_par) * eps * (s_rel[0] if s_rel.size else 0.0)
    rel_rank = int(np.sum(s_rel > tol_rel))
    condition = (
        float(s_rel[0] / s_rel[-1])
        if s_rel.size == n_par and s_rel[-1] > 0.0
        else float("inf")
    )

    if rank == n_par:
        inv_s2 = 1.0 / (s**2)
        cov = (vt.T * inv_s2) @ vt
        se = np.sqrt(np.maximum(np.diag(cov), 0.0))
        scale = max(float(reduced_chi2), 0.0) if dof > 0 and np.isfinite(reduced_chi2) else 1.0
        cov_scaled = cov * scale
        se_scaled = se * np.sqrt(scale)
        denom = np.outer(se, se)
        corr = np.where(denom > 0.0, cov / np.where(denom > 0.0, denom, 1.0), np.nan)
        np.fill_diagonal(corr, 1.0)
    else:
        cov = np.full((n_par, n_par), np.nan)
        se = np.full(n_par, np.inf)
        cov_scaled = np.full((n_par, n_par), np.nan)
        se_scaled = np.full(n_par, np.inf)
        corr = np.full((n_par, n_par), np.nan)
    return cov, se, cov_scaled, se_scaled, corr, s, s_rel, vt, u, rel_rank, condition


def fit_parameters(
    base_params: BergParameters,
    observations: pd.DataFrame,
    protocols: Sequence[Protocol],
    param_names: Sequence[str],
    lower: Mapping[str, float],
    upper: Mapping[str, float],
    *,
    channels: Sequence[str],
    initial: Mapping[str, float] | None = None,
    noise: Mapping[str, Mapping[str, float]] | None = None,
    dataset: str | None = "train",
    method: str = FIT_METHOD,
    rtol: float = FIT_RTOL,
    atol=FIT_ATOL,
    diff_step: float = DIFF_STEP,
    max_nfev: int = 100,
    verbose: int = 0,
) -> FitResult:
    """Fit selected Berg parameters with bounded trust-region least squares."""
    names = list(param_names)
    if not names:
        raise ValueError("至少选择一个待反演参数")
    valid_fields = set(base_params.to_dict())
    for name in names:
        if name not in valid_fields:
            raise ValueError(f"未知参数: {name!r}")
        if name not in lower or name not in upper:
            raise ValueError(f"缺少参数 {name!r} 的边界")
    lo = np.array([float(lower[name]) for name in names], dtype=float)
    hi = np.array([float(upper[name]) for name in names], dtype=float)
    if np.any(lo >= hi):
        raise ValueError("每个参数的下界必须严格小于上界")
    if initial is None:
        x0 = np.array([getattr(base_params, name) for name in names], dtype=float)
    else:
        x0 = np.array([float(initial[name]) for name in names], dtype=float)
    if np.any(x0 < lo) or np.any(x0 > hi):
        raise ValueError("初始猜测必须位于边界内")

    prepared = prepare_observations(
        observations, protocols, channels, noise=noise, dataset=dataset
    )

    def fun(x: np.ndarray) -> np.ndarray:
        candidate = params_from_x(base_params, names, x)
        return residuals_for_params(candidate, prepared, method=method, rtol=rtol, atol=atol)

    result = least_squares(
        fun,
        x0,
        bounds=(lo, hi),
        method="trf",
        jac="3-point",
        diff_step=diff_step,
        x_scale="jac",
        ftol=1.0e-9,
        xtol=1.0e-9,
        gtol=1.0e-9,
        max_nfev=int(max_nfev),
        verbose=int(verbose),
    )
    x = np.asarray(result.x, dtype=float)
    residual = np.asarray(result.fun, dtype=float)
    if residual.size and np.max(np.abs(residual)) >= PENALTY_RESIDUAL * 0.99:
        raise RuntimeError("反演过程中正演积分失败，请检查参数边界或初始猜测")
    chi2 = float(np.dot(residual, residual))
    n_res = int(residual.size)
    dof = n_res - len(names)
    reduced_chi2 = float(chi2 / dof) if dof > 0 else float("nan")
    jac = _central_difference_jacobian(fun, x, lo, hi, rel_step=diff_step)
    cov, se, cov_scaled, se_scaled, corr, s, s_rel, _, _, rel_rank, condition = (
        _covariance_from_jacobian(jac, x, reduced_chi2, dof)
    )
    config = {
        "method": method,
        "rtol": float(rtol),
        "atol": [float(v) for v in _atol_vector(atol)],
        "diff_step": float(diff_step),
        "max_nfev": int(max_nfev),
        "noise": to_jsonable(noise if noise is not None else DEFAULT_NOISE),
        "lower": {k: float(v) for k, v in zip(names, lo)},
        "upper": {k: float(v) for k, v in zip(names, hi)},
        "channels": list(channels),
        "dataset": dataset,
        "n_observations": int(prepared.n_residuals),
    }
    return FitResult(
        param_names=names,
        x0=x0,
        x=x,
        lower=lo,
        upper=hi,
        channels=list(channels),
        dataset=dataset,
        success=bool(result.success),
        status=int(result.status),
        message=str(result.message),
        nfev=int(result.nfev),
        njev=int(result.njev),
        chi2=chi2,
        dof=int(dof),
        reduced_chi2=reduced_chi2,
        n_residuals=n_res,
        residual_vector=residual,
        jacobian=jac,
        covariance=cov,
        std_errors=se,
        covariance_scaled=cov_scaled,
        std_errors_scaled=se_scaled,
        correlation=corr,
        singular_values=s,
        relative_singular_values=s_rel,
        relative_rank=int(rel_rank),
        condition_number=float(condition),
        config=config,
    )
