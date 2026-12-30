"""Phase 2 Mode B identifiability counterexample and local UQ for Ar-Al/Cu DCMS.

Electrical-only experiment:
  Data are one synthetic DC operating point (V, I) generated from a
  self-consistent Mode B solution.  The forward model consumes V and I to set
  P_abs = eta_abs * |V| * I and target ion flux.  Two effective closure
  parameters are unknown: eta_abs and a wall-loss-area scale.  The predicted
  electrical observable is the Bohm target current I_bohm from the plasma
  state.  With one electrical datum and two unknowns the parameters are
  structurally non-identifiable; a profile likelihood for eta_abs is flat when
  the wall-loss scale is re-optimised, even though model states differ.

  Adding a second observable (electron temperature, e.g. from OES) breaks the
  degeneracy in this synthetic case and yields rank 2.  All sigma values are
  illustrative synthetic uncertainties, not experimental error bars.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
import math
from typing import Any

import numpy as np
import pandas as pd

from pvdplasmatwin.data.metal_targets import MetalTarget, get_bundled_synthetic_target
from pvdplasmatwin.data.rates import (
    RateDataset,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
)
from pvdplasmatwin.discharge.metal_solver import (
    MetalSteadySolveError,
    build_mode_b_model,
    solve_steady_metal,
)
from pvdplasmatwin.inference.least_squares import (
    LeastSquaresResult,
    least_squares_identifiability,
    profile_interval,
    profile_likelihood,
)
from pvdplasmatwin.inference.uq import local_sensitivity

ELECTRICAL_ONLY_PARAMETERS = ("eta_abs", "wall_loss_area_scale")
ELECTRICAL_UQ_PARAMETERS = (
    "eta_abs",
    "wall_loss_area_scale",
    "metal_loss_frequency_per_s",
    "sputter_yield_ref",
    "gamma_see_ref",
)
UQ_RELATIVE_SIGMA = {
    "eta_abs": 0.10,
    "wall_loss_area_scale": 0.10,
    "metal_loss_frequency_per_s": 0.20,
    "sputter_yield_ref": 0.15,
    "gamma_see_ref": 0.20,
}
UQ_OUTPUT_NAMES = (
    "electron_density_m3",
    "electron_temperature_eV",
    "metal_neutral_density_m3",
    "metal_ion_density_m3",
    "metal_ion_fraction",
    "target_bohm_current_A",
    "absorbed_power_W",
)


@dataclass(frozen=True)
class ElectricalStudyConfig:
    target_element: str = "Al"
    voltage_V: float = -350.0
    current_A: float = 2.0
    target_area_m2: float = 0.005
    volume_m3: float = 0.01
    effective_wall_loss_area_m2: float = 0.05
    gas_pressure_Pa: float = 0.5
    gas_temperature_K: float = 300.0
    gas_exchange_frequency_per_s: float = 50.0
    metal_loss_frequency_per_s: float = 200.0
    edge_to_center_ratio: float = 0.5
    truth_eta_abs: float = 0.70
    truth_wall_loss_area_scale: float = 1.0
    electrical_relative_sigma: float = 0.02
    electron_temperature_relative_sigma: float = 0.05
    eta_bounds: tuple[float, float] = (0.20, 1.0)
    wall_loss_area_scale_bounds: tuple[float, float] = (0.20, 3.0)
    profile_eta_grid: tuple[float, ...] = tuple(float(v) for v in np.linspace(0.30, 1.0, 13))
    ensemble_eta_values: tuple[float, ...] = (0.40, 0.90)
    fit_initial_x: tuple[float, float] = (0.55, 1.20)

    def __post_init__(self) -> None:
        if self.electrical_relative_sigma <= 0.0 or not math.isfinite(self.electrical_relative_sigma):
            raise ValueError("electrical_relative_sigma must be finite and > 0")
        if (
            self.electron_temperature_relative_sigma <= 0.0
            or not math.isfinite(self.electron_temperature_relative_sigma)
        ):
            raise ValueError("electron_temperature_relative_sigma must be finite and > 0")
        if not 0.0 < self.truth_eta_abs <= 1.0:
            raise ValueError("truth_eta_abs must lie in (0, 1]")
        if self.truth_wall_loss_area_scale <= 0.0:
            raise ValueError("truth_wall_loss_area_scale must be > 0")
        if self.eta_bounds[0] >= self.eta_bounds[1] or self.wall_loss_area_scale_bounds[0] >= self.wall_loss_area_scale_bounds[1]:
            raise ValueError("parameter bounds must be strictly ordered")
        if not (self.eta_bounds[0] <= self.truth_eta_abs <= self.eta_bounds[1]):
            raise ValueError("truth_eta_abs must lie inside eta_bounds")
        if not (
            self.wall_loss_area_scale_bounds[0]
            <= self.truth_wall_loss_area_scale
            <= self.wall_loss_area_scale_bounds[1]
        ):
            raise ValueError("truth_wall_loss_area_scale must lie inside wall-loss bounds")
        if len(self.fit_initial_x) != 2:
            raise ValueError("fit_initial_x must contain two values")
        for value in self.profile_eta_grid:
            if not (self.eta_bounds[0] <= float(value) <= self.eta_bounds[1]):
                raise ValueError("profile_eta_grid must lie inside eta_bounds")
        for value in self.ensemble_eta_values:
            if not (self.eta_bounds[0] <= float(value) <= self.eta_bounds[1]):
                raise ValueError("ensemble_eta_values must lie inside eta_bounds")


class _ElectricalStudy:
    def __init__(
        self,
        config: ElectricalStudyConfig,
        ar_rates: RateDataset,
        metal_rates: RateDataset,
        target: MetalTarget,
    ):
        self.config = config
        self.ar_rates = ar_rates
        self.metal_rates = metal_rates
        self.target = target
        self._base_kwargs = {
            "voltage_V": config.voltage_V,
            "current_A": config.current_A,
            "target_area_m2": config.target_area_m2,
            "volume_m3": config.volume_m3,
            "gas_pressure_Pa": config.gas_pressure_Pa,
            "gas_temperature_K": config.gas_temperature_K,
            "gas_exchange_frequency_per_s": config.gas_exchange_frequency_per_s,
            "edge_to_center_ratio": config.edge_to_center_ratio,
        }
        self._last_state: np.ndarray | None = None
        self._target_edge_ratio, self._truth_outputs = self._determine_self_consistent_truth()

    def _forward_outputs(
        self,
        eta_abs: float,
        wall_loss_area_scale: float,
        *,
        target_edge_to_center_ratio: float,
        metal_loss_frequency_per_s: float | None = None,
        target: MetalTarget | None = None,
        ar_rates: RateDataset | None = None,
        metal_rates: RateDataset | None = None,
    ) -> dict[str, float]:
        cfg = self.config
        tgt = self.target if target is None else target
        model, _, _ = build_mode_b_model(
            self.ar_rates if ar_rates is None else ar_rates,
            self.metal_rates if metal_rates is None else metal_rates,
            tgt,
            power_coupling_efficiency=float(eta_abs),
            effective_wall_loss_area_m2=cfg.effective_wall_loss_area_m2 * float(wall_loss_area_scale),
            target_edge_to_center_ratio=float(target_edge_to_center_ratio),
            metal_loss_frequency_per_s=(
                cfg.metal_loss_frequency_per_s
                if metal_loss_frequency_per_s is None
                else float(metal_loss_frequency_per_s)
            ),
            **self._base_kwargs,
        )
        try:
            solution = solve_steady_metal(model, initial_guess=self._last_state)
        except MetalSteadySolveError:
            solution = solve_steady_metal(model)
        self._last_state = solution.state.copy()
        d = solution.diagnostics
        return {
            "electron_density_m3": solution.electron_density_m3,
            "electron_temperature_eV": solution.electron_temperature_eV,
            "ground_ar_density_m3": float(solution.state[0]),
            "ar_ion_density_m3": float(solution.state[1]),
            "metal_neutral_density_m3": float(solution.state[2]),
            "metal_ion_density_m3": float(solution.state[3]),
            "metal_ion_fraction": d.metal_ion_fraction,
            "target_bohm_current_A": d.target_bohm_current_A,
            "target_current_from_flux_A": d.target_current_from_flux_A,
            "absorbed_power_W": solution.absorbed_power_W,
            "sputter_yield": d.sputter_yield,
            "secondary_electron_yield": d.secondary_electron_yield,
            "relative_residual": solution.relative_residual,
        }

    def _determine_self_consistent_truth(self) -> tuple[float, dict[str, float]]:
        cfg = self.config
        raw = self._forward_outputs_ratio_h(cfg.edge_to_center_ratio)
        if raw["target_bohm_current_A"] <= 0.0:
            raise RuntimeError("truth operating point has non-positive Bohm current")
        target_edge_ratio = cfg.edge_to_center_ratio * cfg.current_A / raw["target_bohm_current_A"]
        if not 0.0 < target_edge_ratio <= 1.0:
            raise RuntimeError(
                f"self-consistent target_edge_to_center_ratio={target_edge_ratio:.3f} lies outside (0, 1]; "
                "choose a different operating point or wall/geometry closure"
            )
        truth = self._forward_outputs(
            cfg.truth_eta_abs,
            cfg.truth_wall_loss_area_scale,
            target_edge_to_center_ratio=target_edge_ratio,
        )
        return float(target_edge_ratio), truth

    def _forward_outputs_ratio_h(self, target_edge_ratio: float) -> dict[str, float]:
        cfg = self.config
        return self._forward_outputs(
            cfg.truth_eta_abs,
            cfg.truth_wall_loss_area_scale,
            target_edge_to_center_ratio=target_edge_ratio,
        )

    @property
    def truth_outputs(self) -> dict[str, float]:
        return dict(self._truth_outputs)

    @property
    def target_edge_to_center_ratio(self) -> float:
        return self._target_edge_ratio

    @property
    def current_observed_A(self) -> float:
        return float(self._truth_outputs["target_bohm_current_A"])

    @property
    def te_observed_eV(self) -> float:
        return float(self._truth_outputs["electron_temperature_eV"])

    def residual_electrical_only(self, x: np.ndarray) -> np.ndarray:
        cfg = self.config
        try:
            out = self._forward_outputs(
                float(x[0]),
                float(x[1]),
                target_edge_to_center_ratio=self._target_edge_ratio,
            )
            return np.array(
                [
                    (out["target_bohm_current_A"] - self.current_observed_A)
                    / (cfg.electrical_relative_sigma * self.current_observed_A)
                ],
                dtype=float,
            )
        except Exception:
            return np.array([1.0e6], dtype=float)

    def residual_electrical_plus_te(self, x: np.ndarray) -> np.ndarray:
        cfg = self.config
        try:
            out = self._forward_outputs(
                float(x[0]),
                float(x[1]),
                target_edge_to_center_ratio=self._target_edge_ratio,
            )
            return np.array(
                [
                    (out["target_bohm_current_A"] - self.current_observed_A)
                    / (cfg.electrical_relative_sigma * self.current_observed_A),
                    (out["electron_temperature_eV"] - self.te_observed_eV)
                    / (cfg.electron_temperature_relative_sigma * self.te_observed_eV),
                ],
                dtype=float,
            )
        except Exception:
            return np.array([1.0e6, 1.0e6], dtype=float)


def _bounds(config: ElectricalStudyConfig) -> tuple[list[float], list[float]]:
    lower = [config.eta_bounds[0], config.wall_loss_area_scale_bounds[0]]
    upper = [config.eta_bounds[1], config.wall_loss_area_scale_bounds[1]]
    return lower, upper


def run_electrical_identifiability_study(
    config: ElectricalStudyConfig | None = None,
    *,
    ar_rates: RateDataset | None = None,
    metal_rates: RateDataset | None = None,
    target: MetalTarget | None = None,
) -> dict[str, Any]:
    """Run the synthetic electrical-only vs electrical+Te identifiability study."""
    cfg = config or ElectricalStudyConfig()
    ar = load_bundled_synthetic_dataset() if ar_rates is None else ar_rates
    mr = load_bundled_synthetic_metal_dataset() if metal_rates is None else metal_rates
    tgt = get_bundled_synthetic_target(cfg.target_element) if target is None else target
    study = _ElectricalStudy(cfg, ar, mr, tgt)
    lower, upper = _bounds(cfg)
    x0 = np.asarray(cfg.fit_initial_x, dtype=float)

    fit_el = least_squares_identifiability(
        study.residual_electrical_only,
        x0,
        lower,
        upper,
        parameter_names=ELECTRICAL_ONLY_PARAMETERS,
    )
    fit_el_te = least_squares_identifiability(
        study.residual_electrical_plus_te,
        x0,
        lower,
        upper,
        parameter_names=ELECTRICAL_ONLY_PARAMETERS,
    )
    grid = list(cfg.profile_eta_grid)
    profile_el = profile_likelihood(
        study.residual_electrical_only,
        fit_el.x,
        ELECTRICAL_ONLY_PARAMETERS,
        "eta_abs",
        grid,
        lower,
        upper,
        reference_cost=fit_el.cost,
    )
    profile_el_te = profile_likelihood(
        study.residual_electrical_plus_te,
        fit_el_te.x,
        ELECTRICAL_ONLY_PARAMETERS,
        "eta_abs",
        grid,
        lower,
        upper,
        reference_cost=fit_el_te.cost,
    )
    interval_el = profile_interval(profile_el, threshold=1.0)
    interval_el_te = profile_interval(profile_el_te, threshold=1.0)
    interval_el_te_95 = profile_interval(profile_el_te, threshold=3.84)

    pairs: list[dict[str, Any]] = []
    for eta_value in cfg.ensemble_eta_values:
        prof = profile_likelihood(
            study.residual_electrical_only,
            np.array([eta_value, cfg.truth_wall_loss_area_scale], dtype=float),
            ELECTRICAL_ONLY_PARAMETERS,
            "eta_abs",
            [eta_value],
            lower,
            upper,
            reference_cost=0.0,
            max_nfev=200,
        )
        row = prof.iloc[0]
        x = [float(row["x_eta_abs"]), float(row["x_wall_loss_area_scale"])]
        out = study._forward_outputs(x[0], x[1], target_edge_to_center_ratio=study.target_edge_to_center_ratio)
        pairs.append(
            {
                "eta_abs": x[0],
                "wall_loss_area_scale": x[1],
                "electrical_residual_cost": float(row["cost"]),
                "electrical_residual_norm": float(row["residual_norm"]),
                "profile_success": bool(row["success"]),
                **out,
            }
        )
    degenerate_pairs = pd.DataFrame(pairs)

    return {
        "config": cfg,
        "truth": study.truth_outputs,
        "truth_eta_abs": cfg.truth_eta_abs,
        "truth_wall_loss_area_scale": cfg.truth_wall_loss_area_scale,
        "self_consistent_target_edge_to_center_ratio": study.target_edge_to_center_ratio,
        "current_observed_A": study.current_observed_A,
        "te_observed_eV": study.te_observed_eV,
        "electrical_relative_sigma": cfg.electrical_relative_sigma,
        "electron_temperature_relative_sigma": cfg.electron_temperature_relative_sigma,
        "fit_electrical": fit_el,
        "fit_electrical_plus_te": fit_el_te,
        "profile_electrical": profile_el,
        "profile_electrical_plus_te": profile_el_te,
        "interval_electrical": interval_el,
        "interval_electrical_plus_te": interval_el_te,
        "interval_electrical_plus_te_95": interval_el_te_95,
        "degenerate_pairs": degenerate_pairs,
        "study": study,
    }


def run_mode_b_local_uq(
    config: ElectricalStudyConfig | None = None,
    *,
    ar_rates: RateDataset | None = None,
    metal_rates: RateDataset | None = None,
    target: MetalTarget | None = None,
) -> dict[str, Any]:
    """Local finite-difference sensitivity and first-order UQ at the truth Mode B point."""
    cfg = config or ElectricalStudyConfig()
    ar = load_bundled_synthetic_dataset() if ar_rates is None else ar_rates
    mr = load_bundled_synthetic_metal_dataset() if metal_rates is None else metal_rates
    tgt = get_bundled_synthetic_target(cfg.target_element) if target is None else target
    study = _ElectricalStudy(cfg, ar, mr, tgt)
    base_x = np.array(
        [
            cfg.truth_eta_abs,
            cfg.truth_wall_loss_area_scale,
            cfg.metal_loss_frequency_per_s,
            tgt.sputter_yield_ref,
            tgt.gamma_see_ref,
        ],
        dtype=float,
    )

    def evaluate(x: np.ndarray) -> dict[str, float]:
        eta, wall_scale, metal_loss, yield_ref, gamma_ref = (float(v) for v in x)
        if gamma_ref > tgt.gamma_see_max:
            raise ValueError("gamma_see_ref perturbation exceeds gamma_see_max")
        perturbed_target = replace(
            tgt,
            sputter_yield_ref=yield_ref,
            gamma_see_ref=gamma_ref,
        )
        out = study._forward_outputs(
            eta,
            wall_scale,
            target_edge_to_center_ratio=study.target_edge_to_center_ratio,
            metal_loss_frequency_per_s=metal_loss,
            target=perturbed_target,
        )
        return {name: float(out[name]) for name in UQ_OUTPUT_NAMES}

    sensitivity = local_sensitivity(
        evaluate,
        base_x,
        ELECTRICAL_UQ_PARAMETERS,
        output_names=UQ_OUTPUT_NAMES,
        relative=True,
        rel_step=1.0e-4,
    )
    uq_table = sensitivity.uq(UQ_RELATIVE_SIGMA)
    return {
        "config": cfg,
        "base_x": base_x,
        "baseline": sensitivity.baseline,
        "sensitivity": sensitivity.sensitivity,
        "uq_table": uq_table,
        "relative_sigma": dict(UQ_RELATIVE_SIGMA),
        "self_consistent_target_edge_to_center_ratio": study.target_edge_to_center_ratio,
        "truth_outputs": study.truth_outputs,
    }
