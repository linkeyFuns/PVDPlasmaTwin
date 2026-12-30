"""Bounded nonlinear least squares with local identifiability diagnostics.

Residual functions supplied to these helpers must already be weighted by the
measurement uncertainties (whitened residuals), so that the Gauss-Newton
Jacobian ``J`` yields covariance ``(J^T J)^-1`` under the local linear
approximation.  Rank-deficient problems are reported explicitly rather than
hidden behind a pseudo-unique estimate.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any, Callable, Sequence

import numpy as np
import pandas as pd
from scipy.optimize import least_squares


@dataclass(frozen=True)
class LeastSquaresResult:
    x: np.ndarray
    parameter_names: tuple[str, ...]
    residual: np.ndarray
    cost: float
    success: bool
    message: str
    nfev: int
    jacobian: np.ndarray
    singular_values: np.ndarray
    rank: int
    condition_number: float
    pseudo_covariance: np.ndarray
    parameter_correlation: np.ndarray
    standard_errors: np.ndarray
    identifiable: bool
    lower: np.ndarray
    upper: np.ndarray

    def to_dict(self) -> dict[str, Any]:
        return {
            "x": self.x.tolist(),
            "parameter_names": list(self.parameter_names),
            "cost": self.cost,
            "success": self.success,
            "message": self.message,
            "nfev": self.nfev,
            "singular_values": self.singular_values.tolist(),
            "rank": self.rank,
            "condition_number": self.condition_number,
            "standard_errors": self.standard_errors.tolist(),
            "identifiable": self.identifiable,
        }


def _default_names(n: int) -> tuple[str, ...]:
    return tuple(f"parameter_{i}" for i in range(n))


def least_squares_identifiability(
    residual_fn: Callable[[np.ndarray], np.ndarray],
    x0: Sequence[float],
    lower: Sequence[float],
    upper: Sequence[float],
    *,
    parameter_names: Sequence[str] | None = None,
    rank_tolerance: float | None = None,
    relative_rank_tolerance: float | None = None,
    ftol: float = 1.0e-12,
    xtol: float = 1.0e-12,
    gtol: float = 1.0e-12,
    max_nfev: int = 300,
) -> LeastSquaresResult:
    """Solve a bounded NLS problem and diagnose local identifiability at the solution."""
    x0_arr = np.asarray(x0, dtype=float)
    lb = np.asarray(lower, dtype=float)
    ub = np.asarray(upper, dtype=float)
    if x0_arr.ndim != 1 or x0_arr.size == 0:
        raise ValueError("x0 must be a non-empty 1-D sequence")
    n = x0_arr.size
    if lb.shape != (n,) or ub.shape != (n,):
        raise ValueError("lower and upper must match x0 shape")
    if np.any(~np.isfinite(x0_arr)) or np.any(~np.isfinite(lb)) or np.any(~np.isfinite(ub)):
        raise ValueError("x0, lower and upper must be finite")
    if np.any(lb >= ub):
        raise ValueError("lower bounds must be strictly less than upper bounds")
    if rank_tolerance is not None and relative_rank_tolerance is not None:
        raise ValueError("provide at most one of rank_tolerance and relative_rank_tolerance")
    if relative_rank_tolerance is not None:
        rel_tol_value = float(relative_rank_tolerance)
        if not math.isfinite(rel_tol_value) or rel_tol_value <= 0.0:
            raise ValueError("relative_rank_tolerance must be finite and > 0")
    if parameter_names is None:
        names = _default_names(n)
    else:
        names = tuple(str(name) for name in parameter_names)
        if len(names) != n:
            raise ValueError("parameter_names length must match x0")
    x0_clipped = np.clip(x0_arr, lb, ub)

    result = least_squares(
        residual_fn,
        x0_clipped,
        bounds=(lb, ub),
        method="trf",
        jac="3-point",
        x_scale="jac",
        ftol=ftol,
        xtol=xtol,
        gtol=gtol,
        max_nfev=max_nfev,
    )
    r = np.asarray(result.fun, dtype=float)
    jac = np.asarray(result.jac, dtype=float)
    if jac.ndim == 1:
        jac = jac.reshape(-1, 1)
    # scipy's '3-point' Jacobian is returned directly.
    jtj = jac.T @ jac
    singular_values = np.linalg.svd(jac, compute_uv=False)
    if rank_tolerance is None:
        smax = float(singular_values[0]) if singular_values.size else 0.0
        if relative_rank_tolerance is not None:
            tol = float(relative_rank_tolerance) * smax
        else:
            tol = max(jac.shape) * np.finfo(float).eps * smax
    else:
        tol = float(rank_tolerance)
    rank = int(np.sum(singular_values > tol))
    identifiable = bool(rank == n and np.all(singular_values > tol))
    if identifiable and singular_values.size >= n and singular_values[-1] > tol and singular_values[0] > 0.0:
        condition = float(singular_values[0] / singular_values[-1])
    else:
        condition = float("inf")
    pseudo_cov = np.linalg.pinv(jtj, rcond=1.0e-12, hermitian=True)
    diag = np.maximum(np.diag(pseudo_cov), 0.0)
    if identifiable:
        std_errors = np.sqrt(diag)
    else:
        std_errors = np.full(n, np.nan)
    corr = np.full((n, n), np.nan)
    denom = np.sqrt(np.outer(diag, diag))
    mask = denom > 0.0
    corr[mask] = pseudo_cov[mask] / denom[mask]
    np.fill_diagonal(corr, 1.0)
    return LeastSquaresResult(
        x=np.asarray(result.x, dtype=float),
        parameter_names=names,
        residual=r,
        cost=float(result.cost),
        success=bool(result.success),
        message=str(result.message),
        nfev=int(result.nfev),
        jacobian=jac,
        singular_values=singular_values,
        rank=rank,
        condition_number=condition,
        pseudo_covariance=pseudo_cov,
        parameter_correlation=corr,
        standard_errors=std_errors,
        identifiable=identifiable,
        lower=lb,
        upper=ub,
    )


def profile_likelihood(
    residual_fn: Callable[[np.ndarray], np.ndarray],
    x_hat: Sequence[float],
    parameter_names: Sequence[str],
    parameter: str | int,
    grid: Sequence[float],
    lower: Sequence[float],
    upper: Sequence[float],
    *,
    reference_cost: float | None = None,
    rank_tolerance: float | None = None,
    max_nfev: int = 200,
) -> pd.DataFrame:
    """Profile one parameter, re-optimising all other parameters along the grid."""
    xh = np.asarray(x_hat, dtype=float)
    lb = np.asarray(lower, dtype=float)
    ub = np.asarray(upper, dtype=float)
    names = tuple(str(name) for name in parameter_names)
    n = xh.size
    if isinstance(parameter, str):
        if parameter not in names:
            raise ValueError(f"unknown parameter {parameter!r}")
        index = names.index(parameter)
    else:
        index = int(parameter)
        if not 0 <= index < n:
            raise ValueError("parameter index out of range")
    values = np.asarray(grid, dtype=float)
    if values.ndim != 1 or values.size == 0 or np.any(~np.isfinite(values)):
        raise ValueError("grid must be a non-empty finite 1-D sequence")
    if n == 1:
        if np.any(values < lb[0]) or np.any(values > ub[0]):
            raise ValueError("grid values must lie within parameter bounds")
    free = [i for i in range(n) if i != index]
    rows: list[dict[str, Any]] = []
    previous_free: np.ndarray | None = None
    for value in values:
        x_fixed = xh.copy()
        x_fixed[index] = float(value)
        if n == 1:
            r = np.asarray(residual_fn(x_fixed), dtype=float)
            rows.append(
                {
                    "parameter": names[index],
                    "value": float(value),
                    "success": True,
                    "cost": 0.5 * float(np.dot(r, r)),
                    "residual_norm": float(np.linalg.norm(r)),
                    "nfev": 0,
                    "message": "fixed parameter (no free parameters)",
                    "x": x_fixed.tolist(),
                }
            )
            continue

        lb_free = lb[free]
        ub_free = ub[free]

        def sub_residual(z: np.ndarray) -> np.ndarray:
            candidate = x_fixed.copy()
            candidate[free] = z
            return np.asarray(residual_fn(candidate), dtype=float)

        if previous_free is not None:
            z0 = np.clip(previous_free, lb_free, ub_free)
        else:
            z0 = np.clip(xh[free], lb_free, ub_free)
        try:
            res = least_squares(
                sub_residual,
                z0,
                bounds=(lb_free, ub_free),
                method="trf",
                jac="3-point",
                x_scale="jac",
                ftol=1.0e-12,
                xtol=1.0e-12,
                gtol=1.0e-12,
                max_nfev=max_nfev,
            )
            x_full = x_fixed.copy()
            x_full[free] = res.x
            r = np.asarray(res.fun, dtype=float)
            cost = 0.5 * float(np.dot(r, r))
            rows.append(
                {
                    "parameter": names[index],
                    "value": float(value),
                    "success": bool(res.success),
                    "cost": cost,
                    "residual_norm": float(np.linalg.norm(r)),
                    "nfev": int(res.nfev),
                    "message": str(res.message),
                    "x": x_full.tolist(),
                }
            )
            previous_free = np.asarray(res.x, dtype=float)
        except Exception as exc:  # keep profiling; failed points are explicit
            rows.append(
                {
                    "parameter": names[index],
                    "value": float(value),
                    "success": False,
                    "cost": float("inf"),
                    "residual_norm": float("inf"),
                    "nfev": 0,
                    "message": str(exc),
                    "x": x_fixed.tolist(),
                }
            )
    frame = pd.DataFrame(rows)
    ref = float(frame["cost"].min()) if reference_cost is None else float(reference_cost)
    frame["delta_cost"] = frame["cost"] - ref
    for i, name in enumerate(names):
        frame[f"x_{name}"] = [row["x"][i] for row in rows]
    frame = frame.drop(columns=["x"])
    return frame


def profile_interval(
    profile: pd.DataFrame,
    *,
    threshold: float = 1.0,
    delta_column: str = "delta_cost",
) -> dict[str, Any]:
    """Infer a profile-likelihood interval where delta cost <= threshold.

    ``threshold=1.0`` corresponds to a one-parameter 1-sigma interval for
    whitened Gaussian residuals; ``3.84`` corresponds to 95% confidence.
    A flat profile returns the full grid with bounded_lower/upper False.
    """
    if delta_column not in profile.columns or "value" not in profile.columns:
        raise ValueError("profile must contain 'value' and delta_cost columns")
    ok = profile[np.isfinite(profile[delta_column]) & (profile[delta_column] <= float(threshold))]
    if ok.empty:
        return {
            "lower": float("nan"),
            "upper": float("nan"),
            "bounded_lower": False,
            "bounded_upper": False,
            "threshold": float(threshold),
            "n_inside": 0,
        }
    vals = profile["value"].to_numpy(dtype=float)
    full_min = float(np.nanmin(vals))
    full_max = float(np.nanmax(vals))
    lo = float(ok["value"].min())
    hi = float(ok["value"].max())
    tol = 1.0e-12 * max(1.0, abs(full_max - full_min))
    return {
        "lower": lo,
        "upper": hi,
        "bounded_lower": bool(lo > full_min + tol),
        "bounded_upper": bool(hi < full_max - tol),
        "threshold": float(threshold),
        "n_inside": int(ok.shape[0]),
    }
