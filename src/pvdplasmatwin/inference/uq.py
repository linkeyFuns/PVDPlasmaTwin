"""Local sensitivity and first-order uncertainty propagation helpers."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Callable, Mapping, Sequence

import numpy as np
import pandas as pd


@dataclass(frozen=True)
class SensitivityResult:
    baseline: pd.Series
    sensitivity: pd.DataFrame
    absolute_sensitivity: pd.DataFrame
    parameter_values: pd.Series

    def uq(self, relative_sigma: Mapping[str, float]) -> pd.DataFrame:
        """First-order independent relative-uncertainty propagation."""
        missing = set(self.sensitivity.columns) - set(relative_sigma)
        if missing:
            raise ValueError(f"relative_sigma missing parameters: {sorted(missing)}")
        sigmas = np.array(
            [float(relative_sigma[col]) for col in self.sensitivity.columns], dtype=float
        )
        if np.any(~np.isfinite(sigmas)) or np.any(sigmas < 0.0):
            raise ValueError("relative_sigma values must be finite and >= 0")
        sens = self.sensitivity.to_numpy(dtype=float)
        combined = np.sqrt(np.sum((sens * sigmas[None, :]) ** 2, axis=1))
        base = self.baseline.to_numpy(dtype=float)
        return pd.DataFrame(
            {
                "output": self.baseline.index,
                "baseline": base,
                "relative_sigma_combined": combined,
                "absolute_sigma": np.abs(base) * combined,
            }
        )


def local_sensitivity(
    function: Callable[[np.ndarray], Sequence[float] | np.ndarray | Mapping[str, float]],
    x: Sequence[float],
    parameter_names: Sequence[str],
    output_names: Sequence[str] | None = None,
    *,
    relative: bool = True,
    rel_step: float = 1.0e-4,
) -> SensitivityResult:
    """Central finite-difference local sensitivity at x.

    When ``relative=True`` returns dimensionless elasticities
    S_ij = (x_j / y_i) * dy_i/dx_j (absolute derivative is used instead when
    x_j == 0 or y_i == 0).
    """
    x_arr = np.asarray(x, dtype=float)
    names = tuple(str(name) for name in parameter_names)
    if x_arr.ndim != 1 or x_arr.size != len(names):
        raise ValueError("x and parameter_names must have matching 1-D length")
    if np.any(~np.isfinite(x_arr)):
        raise ValueError("x must be finite")
    step = float(rel_step)
    if not math.isfinite(step) or step <= 0.0:
        raise ValueError("rel_step must be finite and > 0")

    base_raw = function(x_arr)
    if isinstance(base_raw, Mapping):
        out_names = tuple(str(k) for k in base_raw.keys()) if output_names is None else tuple(output_names)
        base = np.array([float(base_raw[name]) for name in out_names], dtype=float)
    else:
        base = np.asarray(base_raw, dtype=float).reshape(-1)
        out_names = (
            tuple(f"output_{i}" for i in range(base.size))
            if output_names is None
            else tuple(str(n) for n in output_names)
        )
        if len(out_names) != base.size:
            raise ValueError("output_names length must match function output")

    abs_sens = np.zeros((base.size, x_arr.size), dtype=float)
    rel_sens = np.zeros_like(abs_sens)
    for j in range(x_arr.size):
        h = step * max(abs(x_arr[j]), 1.0e-12)
        xp = x_arr.copy()
        xm = x_arr.copy()
        xp[j] += h
        xm[j] -= h
        fp_raw = function(xp)
        fm_raw = function(xm)
        if isinstance(base_raw, Mapping):
            fp = np.array([float(fp_raw[name]) for name in out_names], dtype=float)
            fm = np.array([float(fm_raw[name]) for name in out_names], dtype=float)
        else:
            fp = np.asarray(fp_raw, dtype=float).reshape(-1)
            fm = np.asarray(fm_raw, dtype=float).reshape(-1)
        deriv = (fp - fm) / (2.0 * h)
        abs_sens[:, j] = deriv
        if relative:
            elasticity = np.zeros_like(deriv)
            nonzero_y = np.abs(base) > 0.0
            elasticity[nonzero_y] = deriv[nonzero_y] * x_arr[j] / base[nonzero_y]
            elasticity[~nonzero_y] = deriv[~nonzero_y]
            rel_sens[:, j] = elasticity
        else:
            rel_sens[:, j] = deriv

    baseline = pd.Series(base, index=list(out_names), name="baseline")
    sens_df = pd.DataFrame(rel_sens, index=list(out_names), columns=list(names))
    abs_df = pd.DataFrame(abs_sens, index=list(out_names), columns=list(names))
    return SensitivityResult(
        baseline=baseline,
        sensitivity=sens_df,
        absolute_sensitivity=abs_df,
        parameter_values=pd.Series(x_arr, index=list(names), name="parameter_value"),
    )
