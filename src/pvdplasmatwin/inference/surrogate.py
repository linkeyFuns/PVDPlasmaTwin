"""Bounded-domain Chebyshev response surrogate for multi-fidelity inference.

This is a deterministic physics-generated response surface (not a trained
end-to-end black-box process->Te/ne model).  It is used only as an accelerator
for search/initialisation inside a declared parameter box; final reported
parameters and states are refined/verified with the baseline physics model,
and predictions outside the box raise ``SurrogateDomainError`` so callers can
fall back to physics.  Output transforms default to log-space for positive
quantities.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product
import math
import time
from typing import Any, Callable, Sequence

import numpy as np
import pandas as pd


class SurrogateDomainError(ValueError):
    """Prediction point lies outside the declared surrogate training box."""


class SurrogateTrainingError(RuntimeError):
    """Training failed at one or more Chebyshev grid nodes."""


@dataclass
class SurrogateSpeedReport:
    n_surrogate_evaluations: int
    n_physics_evaluations: int
    surrogate_time_s: float
    physics_time_s: float
    surrogate_per_eval_s: float
    physics_per_eval_s: float
    speedup: float

    def to_dict(self) -> dict[str, Any]:
        return dict(self.__dict__)


class ChebyshevResponseSurrogate:
    """Tensor-product Chebyshev interpolant on a bounded parameter box."""

    def __init__(
        self,
        bounds: Sequence[Sequence[float]],
        output_names: Sequence[str],
        forward_fn: Callable[[np.ndarray], Sequence[float] | np.ndarray],
        *,
        parameter_names: Sequence[str] | None = None,
        node_count: int = 3,
        log_outputs: bool = True,
    ):
        bounds_arr = np.asarray(bounds, dtype=float)
        if bounds_arr.ndim != 2 or bounds_arr.shape[0] == 0 or bounds_arr.shape[1] != 2:
            raise ValueError("bounds must have shape (n_parameters, 2)")
        if np.any(~np.isfinite(bounds_arr)) or np.any(bounds_arr[:, 0] >= bounds_arr[:, 1]):
            raise ValueError("each bound must satisfy lo < hi and be finite")
        self.bounds = bounds_arr
        self.dim = int(bounds_arr.shape[0])
        self.output_names = tuple(str(name) for name in output_names)
        if not self.output_names:
            raise ValueError("output_names must not be empty")
        self.parameter_names = (
            tuple(f"parameter_{i}" for i in range(self.dim))
            if parameter_names is None
            else tuple(str(name) for name in parameter_names)
        )
        if len(self.parameter_names) != self.dim:
            raise ValueError("parameter_names length must match bounds")
        if not callable(forward_fn):
            raise TypeError("forward_fn must be callable")
        self.forward_fn = forward_fn
        n_nodes = int(node_count)
        if n_nodes < 2:
            raise ValueError("node_count must be >= 2")
        self.node_count = n_nodes
        self.log_outputs = bool(log_outputs)
        self._coeffs: np.ndarray | None = None
        self.training_time_s: float | None = None
        self.training_grid_physical: np.ndarray | None = None
        self.training_outputs: np.ndarray | None = None

    @property
    def is_trained(self) -> bool:
        return self._coeffs is not None

    @property
    def n_parameters(self) -> int:
        return self.dim

    @property
    def n_basis(self) -> int:
        return int(self.node_count**self.dim)

    def _normalize(self, x: np.ndarray) -> np.ndarray:
        arr = np.asarray(x, dtype=float).reshape(-1)
        if arr.size != self.dim or np.any(~np.isfinite(arr)):
            raise ValueError(f"x must be a finite vector of length {self.dim}")
        lo = self.bounds[:, 0]
        hi = self.bounds[:, 1]
        return 2.0 * (arr - lo) / (hi - lo) - 1.0

    def in_domain(self, x: Sequence[float], tolerance: float = 1.0e-10) -> bool:
        arr = np.asarray(x, dtype=float).reshape(-1)
        if arr.size != self.dim or np.any(~np.isfinite(arr)):
            return False
        return bool(
            np.all(arr >= self.bounds[:, 0] - tolerance) and np.all(arr <= self.bounds[:, 1] + tolerance)
        )

    def _basis(self, u: np.ndarray) -> np.ndarray:
        basis = np.array([1.0], dtype=float)
        degree = self.node_count - 1
        for value in u:
            v = np.polynomial.chebyshev.chebvander(np.array([float(value)]), degree)[0]
            basis = np.kron(basis, v)
        return basis

    def train(self) -> "ChebyshevResponseSurrogate":
        n = self.node_count
        nodes = np.cos((2.0 * np.arange(n) + 1.0) * np.pi / (2.0 * n))
        axes = [
            self.bounds[j, 0] + (self.bounds[j, 1] - self.bounds[j, 0]) * (nodes + 1.0) / 2.0
            for j in range(self.dim)
        ]
        grid = np.array(list(product(*axes)), dtype=float)
        self.training_grid_physical = grid
        start = time.perf_counter()
        rows: list[np.ndarray] = []
        for point in grid:
            try:
                raw = self.forward_fn(point)
                values = np.asarray(raw, dtype=float).reshape(-1)
            except Exception as exc:
                raise SurrogateTrainingError(f"forward model failed at {point.tolist()}: {exc}") from exc
            if values.size != len(self.output_names):
                raise SurrogateTrainingError(
                    f"forward model returned {values.size} outputs, expected {len(self.output_names)}"
                )
            if np.any(~np.isfinite(values)):
                raise SurrogateTrainingError(f"non-finite forward output at {point.tolist()}")
            if self.log_outputs:
                if np.any(values <= 0.0):
                    raise SurrogateTrainingError(
                        f"log_outputs=True requires strictly positive outputs; got {values.tolist()}"
                    )
                values = np.log(values)
            rows.append(values)
        y = np.asarray(rows, dtype=float)
        self.training_outputs = y
        v = np.polynomial.chebyshev.chebvander(nodes, n - 1)
        phi = v
        for _ in range(self.dim - 1):
            phi = np.kron(phi, v)
        try:
            coeffs = np.linalg.solve(phi, y)
        except np.linalg.LinAlgError as exc:
            raise SurrogateTrainingError(f"Chebyshev coefficient solve failed: {exc}") from exc
        self._coeffs = coeffs
        self.training_time_s = time.perf_counter() - start
        return self

    def predict(self, x: Sequence[float]) -> np.ndarray:
        if self._coeffs is None:
            raise SurrogateTrainingError("surrogate must be trained before predict()")
        if not self.in_domain(x):
            raise SurrogateDomainError(
                f"point {list(map(float, np.asarray(x).reshape(-1)))} lies outside surrogate domain "
                f"{self.bounds.tolist()}"
            )
        u = self._normalize(x)
        basis = self._basis(u)
        values = basis @ self._coeffs
        if self.log_outputs:
            values = np.exp(values)
        return np.asarray(values, dtype=float)

    def predict_with_fallback(
        self, x: Sequence[float], fallback_fn: Callable[[np.ndarray], Sequence[float] | np.ndarray]
    ) -> tuple[np.ndarray, bool]:
        """Predict with surrogate when in-domain; otherwise call fallback physics."""
        if self.in_domain(x):
            try:
                return self.predict(x), True
            except Exception:
                pass
        raw = fallback_fn(np.asarray(x, dtype=float))
        return np.asarray(raw, dtype=float).reshape(-1), False

    def metadata(self) -> dict[str, Any]:
        return {
            "kind": "chebyshev_response_surface",
            "parameter_names": list(self.parameter_names),
            "output_names": list(self.output_names),
            "bounds": self.bounds.tolist(),
            "node_count_per_dimension": self.node_count,
            "n_training_nodes": int(self.training_grid_physical.shape[0]) if self.training_grid_physical is not None else 0,
            "log_outputs": self.log_outputs,
            "training_time_s": None if self.training_time_s is None else float(self.training_time_s),
            "trained": self.is_trained,
            "usage_boundary": (
                "bounded-domain physics-generated response surface for search/initialisation only; "
                "outside domain raises or falls back to physics; final reported results refined by physics model"
            ),
        }


def evaluate_surrogate_errors(
    surrogate: ChebyshevResponseSurrogate,
    test_points: Sequence[Sequence[float]],
    physics_forward_fn: Callable[[np.ndarray], Sequence[float] | np.ndarray],
) -> pd.DataFrame:
    """Evaluate relative errors of a trained surrogate against physics on test points."""
    rows = []
    for point in test_points:
        x = np.asarray(point, dtype=float).reshape(-1)
        truth = np.asarray(physics_forward_fn(x), dtype=float).reshape(-1)
        pred = surrogate.predict(x)
        rel = np.abs(pred - truth) / np.maximum(np.abs(truth), 1.0e-30)
        row: dict[str, Any] = {"test_index": len(rows)}
        for j, name in enumerate(surrogate.parameter_names):
            row[f"x_{name}"] = float(x[j])
        for name, err in zip(surrogate.output_names, rel):
            row[f"rel_error_{name}"] = float(err)
        rows.append(row)
    return pd.DataFrame(rows)


def benchmark_surrogate_speed(
    surrogate: ChebyshevResponseSurrogate,
    physics_forward_fn: Callable[[np.ndarray], Sequence[float] | np.ndarray],
    points: Sequence[Sequence[float]],
    *,
    n_surrogate_evaluations: int = 200,
    n_physics_evaluations: int = 8,
) -> SurrogateSpeedReport:
    """Measure surrogate vs physics forward-evaluation speed on in-domain points."""
    pts = np.asarray(points, dtype=float)
    if pts.ndim != 2 or pts.shape[1] != surrogate.dim or pts.shape[0] == 0:
        raise ValueError("points must have shape (n_points, n_parameters)")
    # Warm up both paths once.
    _ = surrogate.predict(pts[0])
    _ = physics_forward_fn(pts[0])
    start = time.perf_counter()
    for i in range(int(n_surrogate_evaluations)):
        surrogate.predict(pts[i % pts.shape[0]])
    sur_time = time.perf_counter() - start
    start = time.perf_counter()
    for i in range(int(n_physics_evaluations)):
        physics_forward_fn(pts[i % pts.shape[0]])
    phys_time = time.perf_counter() - start
    sur_per = sur_time / max(int(n_surrogate_evaluations), 1)
    phys_per = phys_time / max(int(n_physics_evaluations), 1)
    speedup = phys_per / sur_per if sur_per > 0.0 else float("inf")
    return SurrogateSpeedReport(
        n_surrogate_evaluations=int(n_surrogate_evaluations),
        n_physics_evaluations=int(n_physics_evaluations),
        surrogate_time_s=float(sur_time),
        physics_time_s=float(phys_time),
        surrogate_per_eval_s=float(sur_per),
        physics_per_eval_s=float(phys_per),
        speedup=float(speedup),
    )
