"""Bidirectional coupling between PlasmaState discharge states and Berg surface chemistry.

Phase 4 coupling uses a ``PlasmaState`` to provide:
  - target ion flux (reconstructed from state current/voltage and the target
    closure recorded in provenance, or from provenance target_ion_flux),
  - ion impact energy,
  - gas rarefaction factor (for two-zone IR/bulk states: Ar density in the IR
    zone divided by the bulk zone density, clipped to (0, 1]; unity for
    single-zone states),
and feeds surface descriptors back to the discharge:
  - total sputtered metal-atom yield factor
    ``(1 - theta_t) + (Y_c / Y_m) theta_t`` scaling the target metal yield,
  - effective ion-induced secondary-electron yield factor
    ``(1 - theta_t) + r_see theta_t`` scaling the target SEE closure.

The reactive gas (N2) partial pressure and surface coverages are not part of
PlasmaState v0.1 (no N/N2 species fields); they are returned in the coupled
result and recorded in the exported PlasmaState provenance/applicability.  No
schema change is made (ADR-0006).
"""

from __future__ import annotations

from dataclasses import dataclass, fields, replace
import math
from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd

from pvdplasmatwin.constants import ELEMENTARY_CHARGE_C
from pvdplasmatwin.data.credibility import surface_credential
from pvdplasmatwin.data.metal_targets import MetalTarget
from pvdplasmatwin.data.rates import RateDataset
from pvdplasmatwin.discharge.global_ar_metal import ArMetalGlobalModel
from pvdplasmatwin.discharge.metal_solver import (
    ArMetalSteadySolution,
    build_mode_b_model,
    solve_steady_metal,
)
from pvdplasmatwin.export import metal_steady_to_plasma_state
from pvdplasmatwin.state import PlasmaState
from pvdplasmatwin.surface.parameters import CASE_INFO, KB, SCCM_TO_PA_M3_S, BergParameters
from pvdplasmatwin.surface.solver import (
    SteadyState,
    find_steady_states,
    select_steady_state,
)


class CoupledSolveError(RuntimeError):
    """Plasma-surface coupling failed to converge or a boundary input was invalid."""


@dataclass(frozen=True)
class PlasmaBoundaryInputs:
    state_id: str
    zone_id: str
    time_s: np.ndarray
    ion_flux_m2_s: np.ndarray
    ion_impact_energy_eV: np.ndarray
    rarefaction_factor: np.ndarray
    gas_pressure_Pa: np.ndarray
    target_area_m2: float
    aggregation: str
    effective_ion_flux_m2_s: float
    effective_ion_impact_energy_eV: float
    effective_rarefaction_factor: float
    effective_gas_pressure_Pa: float
    ion_flux_source: str
    ion_energy_source: str
    rarefaction_source: str
    notes: tuple[str, ...] = ()

    @property
    def n_times(self) -> int:
        return int(self.time_s.size)

    def to_dict(self) -> dict[str, Any]:
        return {
            "state_id": self.state_id,
            "zone_id": self.zone_id,
            "n_times": int(self.time_s.size),
            "time_s_range": [float(self.time_s[0]), float(self.time_s[-1])],
            "target_area_m2": self.target_area_m2,
            "aggregation": self.aggregation,
            "effective_ion_flux_m2_s": self.effective_ion_flux_m2_s,
            "effective_ion_impact_energy_eV": self.effective_ion_impact_energy_eV,
            "effective_rarefaction_factor": self.effective_rarefaction_factor,
            "effective_gas_pressure_Pa": self.effective_gas_pressure_Pa,
            "ion_flux_range_m2_s": [float(np.min(self.ion_flux_m2_s)), float(np.max(self.ion_flux_m2_s))],
            "ion_energy_range_eV": [
                float(np.min(self.ion_impact_energy_eV)),
                float(np.max(self.ion_impact_energy_eV)),
            ],
            "rarefaction_range": [
                float(np.min(self.rarefaction_factor)),
                float(np.max(self.rarefaction_factor)),
            ],
            "ion_flux_source": self.ion_flux_source,
            "ion_energy_source": self.ion_energy_source,
            "rarefaction_source": self.rarefaction_source,
            "notes": list(self.notes),
        }


def _series(value: float | Sequence[float] | np.ndarray, n_times: int, name: str) -> np.ndarray:
    arr = np.asarray(value, dtype=float)
    if arr.ndim == 0:
        arr = np.full(n_times, float(arr), dtype=float)
    arr = arr.reshape(-1)
    if arr.size != n_times:
        raise ValueError(f"{name} must be a scalar or length-{n_times}; got {arr.size}")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must be finite")
    return arr


def extract_plasma_boundary_inputs(
    state: PlasmaState,
    *,
    zone_id: str | None = None,
    ion_flux_m2_s: float | Sequence[float] | None = None,
    ion_impact_energy_eV: float | Sequence[float] | None = None,
    rarefaction_factor: float | Sequence[float] | None = None,
    aggregation: str = "flux_weighted_mean",
) -> PlasmaBoundaryInputs:
    """Extract target ion flux, ion energy and gas rarefaction from a PlasmaState."""
    if not isinstance(state, PlasmaState):
        raise TypeError("state must be a PlasmaState")
    state.validate()
    if aggregation not in ("flux_weighted_mean", "mean", "peak"):
        raise ValueError("aggregation must be 'flux_weighted_mean', 'mean' or 'peak'")
    zone_ids = list(state.zone_ids)
    if zone_id is None:
        zone = "IR" if "IR" in zone_ids else zone_ids[0]
    else:
        zone = str(zone_id)
    if zone not in zone_ids:
        raise ValueError(f"zone_id {zone!r} not in state zones {zone_ids}")
    z = zone_ids.index(zone)
    zone_obj = state.zones[z]
    target_area = zone_obj.target_area_m2
    times = np.asarray(state.time_s, dtype=float)
    n_times = times.size
    notes: list[str] = []

    current = None if state.current_A is None else state.current_A[:, z]
    voltage = None if state.voltage_V is None else state.voltage_V[:, z]
    provenance = dict(state.provenance)
    param_prov = dict(provenance.get("parameters", {}) or {})
    op_prov = dict(provenance.get("electrical_operating_point", {}) or {})
    v_plasma = float(op_prov.get("plasma_potential_V", param_prov.get("plasma_potential_V", 0.0)))

    target_dict = provenance.get("target")
    target_obj: MetalTarget | None = None
    if isinstance(target_dict, Mapping):
        valid = {field.name for field in fields(MetalTarget)}
        try:
            target_obj = MetalTarget(**{k: v for k, v in target_dict.items() if k in valid})
        except Exception:
            target_obj = None

    # Ion flux
    if ion_flux_m2_s is not None:
        flux = _series(ion_flux_m2_s, n_times, "ion_flux_m2_s")
        flux_source = "explicit_override"
        if np.any(flux < 0.0):
            raise ValueError("ion_flux_m2_s must be >= 0")
    elif current is not None and voltage is not None and target_obj is not None and target_area is not None and target_area > 0.0:
        abs_v = np.abs(voltage)
        impact = np.maximum(0.0, abs_v - v_plasma)
        gamma = np.array(
            [target_obj.secondary_electron_yield(float(e)) if e > 0.0 else 0.0 for e in impact],
            dtype=float,
        )
        magnitude = np.abs(current)
        flux = np.where(
            magnitude > 0.0,
            magnitude / (ELEMENTARY_CHARGE_C * float(target_area) * (1.0 + gamma)),
            0.0,
        )
        flux_source = "target_closure_from_state_waveform_and_target_provenance"
        notes.append("target ion flux reconstructed as |I| / (e A_t (1 + gamma_see(E_i))) from PlasmaState current/voltage and target closure in provenance")
    elif op_prov.get("target_ion_flux_m2_s") is not None:
        flux = _series(op_prov["target_ion_flux_m2_s"], n_times, "provenance target_ion_flux_m2_s")
        flux_source = "provenance_electrical_operating_point"
    else:
        raise ValueError(
            "cannot derive target ion flux from PlasmaState: provide ion_flux_m2_s explicitly or export a state "
            "with current/voltage + target provenance or electrical_operating_point provenance"
        )

    # Ion impact energy
    if ion_impact_energy_eV is not None:
        energy = _series(ion_impact_energy_eV, n_times, "ion_impact_energy_eV")
        energy_source = "explicit_override"
    elif voltage is not None:
        energy = np.maximum(0.0, np.abs(voltage) - v_plasma)
        energy_source = "voltage_minus_plasma_potential"
    elif op_prov.get("ion_impact_energy_eV") is not None:
        energy = _series(op_prov["ion_impact_energy_eV"], n_times, "provenance ion_impact_energy_eV")
        energy_source = "provenance_electrical_operating_point"
    else:
        raise ValueError("cannot derive ion impact energy from PlasmaState; provide ion_impact_energy_eV explicitly")

    # Gas rarefaction
    if rarefaction_factor is not None:
        rare = _series(rarefaction_factor, n_times, "rarefaction_factor")
        rare_source = "explicit_override"
        if np.any(rare <= 0.0):
            raise ValueError("rarefaction_factor must be > 0")
    elif "IR" in zone_ids and "bulk" in zone_ids and "Ar" in state.species_densities_m3:
        ir_idx = zone_ids.index("IR")
        bulk_idx = zone_ids.index("bulk")
        ar = state.species_densities_m3["Ar"]
        n_ir = ar[:, ir_idx]
        n_bulk = ar[:, bulk_idx]
        ratio = np.ones(n_times, dtype=float)
        mask = n_bulk > 0.0
        ratio[mask] = n_ir[mask] / n_bulk[mask]
        rare = np.clip(ratio, 1.0e-6, 1.0)
        rare_source = "ir_ar_density_over_bulk_ar_density_clipped_to_1"
        notes.append("effective gas rarefaction factor = n_Ar(IR)/n_Ar(bulk), clipped to (0, 1]; applied to reactive-gas Hertz-Knudsen flux at surfaces")
    else:
        rare = np.ones(n_times, dtype=float)
        rare_source = "unity_single_zone_or_missing_dual_ar"
        # If state has single zone with Ar and gas pressure, still no rarefaction reference; use unity.

    gas_pressure = state.gas_pressure_Pa[:, z]
    # Effective aggregation
    if n_times == 1:
        eff_flux = float(max(flux[0], 0.0))
        eff_energy = float(max(energy[0], 0.0))
        eff_rare = float(rare[0])
        eff_pressure = float(gas_pressure[0])
    elif aggregation == "peak":
        eff_flux = float(np.max(flux))
        active = flux > 0.0
        eff_energy = float(np.max(energy[active])) if np.any(active) else float(np.mean(energy))
        eff_rare = float(np.min(rare))
        eff_pressure = float(np.mean(gas_pressure))
    elif aggregation == "mean":
        eff_flux = float(np.trapezoid(flux, times) / (times[-1] - times[0]))
        eff_energy = float(np.trapezoid(energy, times) / (times[-1] - times[0]))
        eff_rare = float(np.trapezoid(rare, times) / (times[-1] - times[0]))
        eff_pressure = float(np.trapezoid(gas_pressure, times) / (times[-1] - times[0]))
    else:  # flux_weighted_mean
        period = float(times[-1] - times[0])
        eff_flux = float(np.trapezoid(flux, times) / period)
        weight = float(np.trapezoid(flux, times))
        if weight > 0.0:
            eff_energy = float(np.trapezoid(flux * energy, times) / weight)
            eff_rare = float(np.trapezoid(flux * rare, times) / weight)
            eff_pressure = float(np.trapezoid(flux * gas_pressure, times) / weight)
        else:
            eff_energy = float(np.mean(energy))
            eff_rare = float(np.mean(rare))
            eff_pressure = float(np.mean(gas_pressure))
        notes.append("effective boundary scalars use flux-weighted averages over the state time grid; ion flux is the time average")
    if not (eff_flux > 0.0):
        raise ValueError("effective target ion flux must be > 0")
    if not (eff_energy > 0.0):
        raise ValueError("effective ion impact energy must be > 0")
    if not (eff_rare > 0.0):
        raise ValueError("effective rarefaction factor must be > 0")
    if target_area is None:
        target_area = 0.0
    return PlasmaBoundaryInputs(
        state_id=state.state_id,
        zone_id=zone,
        time_s=times.copy(),
        ion_flux_m2_s=flux,
        ion_impact_energy_eV=energy,
        rarefaction_factor=rare,
        gas_pressure_Pa=gas_pressure.copy(),
        target_area_m2=float(target_area),
        aggregation=aggregation,
        effective_ion_flux_m2_s=eff_flux,
        effective_ion_impact_energy_eV=eff_energy,
        effective_rarefaction_factor=eff_rare,
        effective_gas_pressure_Pa=eff_pressure,
        ion_flux_source=flux_source,
        ion_energy_source=energy_source,
        rarefaction_source=rare_source,
        notes=tuple(notes),
    )


def effective_berg_parameters(
    base_params: BergParameters,
    boundary: PlasmaBoundaryInputs,
    target: MetalTarget,
    *,
    reference_ion_energy_eV: float = 300.0,
    scale_surface_yields_by_ion_energy: bool = True,
) -> BergParameters:
    """Build effective Berg parameters driven by PlasmaState boundary inputs."""
    if not isinstance(base_params, BergParameters):
        raise TypeError("base_params must be BergParameters")
    if not isinstance(boundary, PlasmaBoundaryInputs):
        raise TypeError("boundary must be PlasmaBoundaryInputs")
    if not isinstance(target, MetalTarget):
        raise TypeError("target must be a MetalTarget")
    if scale_surface_yields_by_ion_energy:
        ref_energy = float(reference_ion_energy_eV)
        if not math.isfinite(ref_energy) or ref_energy <= 0.0:
            raise ValueError("reference_ion_energy_eV must be finite and > 0")
        yield_ref = target.sputter_yield(ref_energy)
        if yield_ref <= 0.0:
            raise ValueError("reference_ion_energy_eV must give a positive target sputter yield")
        yield_energy = target.sputter_yield(boundary.effective_ion_impact_energy_eV)
        energy_factor = float(yield_energy / yield_ref)
        if energy_factor <= 0.0:
            raise ValueError(
                "effective ion impact energy is below the target sputter threshold; cannot scale surface yields"
            )
    else:
        energy_factor = 1.0
    return replace(
        base_params,
        ion_current_density_A_m2=ELEMENTARY_CHARGE_C * boundary.effective_ion_flux_m2_s,
        secondary_electron_yield=0.0,
        yield_metal=base_params.yield_metal * energy_factor,
        yield_compound=base_params.yield_compound * energy_factor,
        surface_rarefaction_factor=base_params.surface_rarefaction_factor * boundary.effective_rarefaction_factor,
    )


@dataclass(frozen=True)
class SurfaceResponse:
    boundary: PlasmaBoundaryInputs
    berg_parameters_effective: BergParameters
    berg_states: tuple[SteadyState, ...]
    berg_state: SteadyState
    feedback: dict[str, float]
    reactive_gas_flow_sccm: float
    branch: str
    conservation: dict[str, float]

    def summary(self) -> dict[str, Any]:
        return {
            "boundary": self.boundary.to_dict(),
            "berg_state": self.berg_state.to_row(),
            "feedback": dict(self.feedback),
            "berg_parameters_effective": self.berg_parameters_effective.to_dict(),
            "reactive_gas_flow_sccm": float(self.reactive_gas_flow_sccm),
            "branch": self.branch,
            "conservation": dict(self.conservation),
        }


def _berg_steady_conservation(
    params: BergParameters, state: SteadyState, q_sccm: float
) -> dict[str, float]:
    p = float(state.p_Pa)
    tt = float(state.theta_target)
    ts = float(state.theta_collector)
    q_pa = float(q_sccm) * SCCM_TO_PA_M3_S
    # Pa m3/s balance: Q - S_p p - kBT * Gamma_eff * (...)
    kbt = KB * params.gas_temperature_K
    gamma = params.effective_flux_coefficient_m2_s_pa * p
    consumption_pa_m3_s = kbt * gamma * (
        params.alpha_target * params.target_area_m2 * (1.0 - tt)
        + params.alpha_collector * params.collector_area_m2 * (1.0 - ts)
    )
    gas_residual = abs(q_pa - params.pumping_speed_m3_s * p - consumption_pa_m3_s) / max(abs(q_pa), 1.0e-30)
    phi = params.ion_flux_m2_s
    r_area = params.target_area_m2 / params.collector_area_m2
    z = params.stoichiometry_z
    target_prod = (2.0 / z) * params.alpha_target * gamma * (1.0 - tt)
    target_loss = phi * params.yield_compound * tt
    target_balance = abs(target_prod - target_loss) / max(target_prod, target_loss, 1.0)
    collector_prod = (2.0 / z) * params.alpha_collector * gamma * (1.0 - ts)
    collector_loss = r_area * phi * params.yield_metal * (1.0 - tt) * ts
    collector_gain = r_area * phi * params.yield_compound * tt * (1.0 - ts)
    collector_balance = abs(collector_prod - collector_loss + collector_gain) / max(
        collector_prod, collector_loss, collector_gain, 1.0
    )
    return {
        "reactive_gas_balance_relative": float(gas_residual),
        "target_coverage_balance_relative": float(target_balance),
        "collector_coverage_balance_relative": float(collector_balance),
        "max_balance_relative": float(max(gas_residual, target_balance, collector_balance)),
    }


def surface_response_from_plasma_state(
    plasma_state: PlasmaState,
    gas_params: BergParameters,
    target: MetalTarget,
    reactive_gas_flow_sccm: float,
    *,
    branch: str = "low_p",
    compound_to_metal_see_ratio: float = 0.7,
    reference_ion_energy_eV: float = 300.0,
    scale_surface_yields_by_ion_energy: bool = True,
    aggregation: str = "flux_weighted_mean",
) -> SurfaceResponse:
    """Compute Berg surface response and feedback descriptors from a given PlasmaState."""
    boundary = extract_plasma_boundary_inputs(plasma_state, aggregation=aggregation)
    eff = effective_berg_parameters(
        gas_params,
        boundary,
        target,
        reference_ion_energy_eV=reference_ion_energy_eV,
        scale_surface_yields_by_ion_energy=scale_surface_yields_by_ion_energy,
    )
    try:
        states = find_steady_states(eff, float(reactive_gas_flow_sccm))
    except ValueError as exc:
        raise CoupledSolveError(f"Berg steady state not found at q={reactive_gas_flow_sccm}: {exc}") from exc
    selected = select_steady_state(states, branch)
    feedback = selected.feedback(eff, compound_to_metal_see_ratio=compound_to_metal_see_ratio)
    conservation = _berg_steady_conservation(eff, selected, float(reactive_gas_flow_sccm))
    return SurfaceResponse(
        boundary=boundary,
        berg_parameters_effective=eff,
        berg_states=tuple(states),
        berg_state=selected,
        feedback=feedback,
        reactive_gas_flow_sccm=float(reactive_gas_flow_sccm),
        branch=branch,
        conservation=conservation,
    )


@dataclass(frozen=True)
class CoupledPlasmaSurfaceResult:
    plasma_state: PlasmaState
    plasma_model: ArMetalGlobalModel
    discharge_steady: ArMetalSteadySolution
    discharge_target_effective: MetalTarget
    discharge_config: dict[str, Any]
    berg_parameters_reference: BergParameters
    surface_response: SurfaceResponse
    iterations: pd.DataFrame
    residual: float
    tolerance: float
    converged: bool
    n_iterations: int
    reactive_gas_flow_sccm: float
    branch: str
    compound_to_metal_see_ratio: float

    def summary(self) -> dict[str, Any]:
        d = self.discharge_steady.diagnostics
        fb = self.surface_response.feedback
        bs = self.surface_response.berg_state
        return {
            "converged": bool(self.converged),
            "n_iterations": int(self.n_iterations),
            "residual": float(self.residual),
            "tolerance": float(self.tolerance),
            "reactive_gas_flow_sccm": float(self.reactive_gas_flow_sccm),
            "branch": self.branch,
            "compound_to_metal_see_ratio": float(self.compound_to_metal_see_ratio),
            "surface": {
                "theta_target": float(fb["theta_target"]),
                "theta_collector": float(fb["theta_collector"]),
                "reactive_partial_pressure_Pa": float(fb["reactive_partial_pressure_Pa"]),
                "metal_yield_factor": float(fb["metal_yield_factor"]),
                "see_yield_factor": float(fb["see_yield_factor"]),
                "relative_deposition_flux": float(fb["relative_deposition_flux"]),
                "compound_fraction_proxy": float(fb["compound_fraction_proxy"]),
                "mode": str(bs.mode),
                "stable": bool(bs.stable),
            },
            "discharge": {
                "Te_eV": float(self.discharge_steady.electron_temperature_eV),
                "ne_m3": float(self.discharge_steady.electron_density_m3),
                "metal_ion_fraction": float(d.metal_ion_fraction),
                "absorbed_power_W": float(self.discharge_steady.absorbed_power_W),
                "relative_residual": float(self.discharge_steady.relative_residual),
                "stable": bool(self.discharge_steady.stable),
            },
            "boundary": self.surface_response.boundary.to_dict(),
            "feedback": dict(self.surface_response.feedback),
            "berg_conservation": dict(self.surface_response.conservation),
        }


def solve_coupled_plasma_surface(
    ar_rates: RateDataset,
    metal_rates: RateDataset,
    base_target: MetalTarget,
    discharge_config: Mapping[str, Any],
    gas_params: BergParameters,
    reactive_gas_flow_sccm: float,
    *,
    branch: str = "low_p",
    compound_to_metal_see_ratio: float = 0.7,
    reference_ion_energy_eV: float = 300.0,
    scale_surface_yields_by_ion_energy: bool = True,
    max_iterations: int = 25,
    tolerance: float = 1.0e-5,
    relaxation: float = 1.0,
    state_id: str | None = None,
    surface_case: str = "al_n2_synthetic",
    surface_case_info: Mapping[str, Any] | None = None,
) -> CoupledPlasmaSurfaceResult:
    """Iterate Phase 2 Mode B discharge <-> Berg surface until feedback converges."""
    cfg = dict(discharge_config)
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
        "power_coupling_efficiency",
    )
    missing = [key for key in required if key not in cfg]
    if missing:
        raise ValueError(f"discharge_config missing keys: {missing}")
    if not math.isclose(
        float(cfg["target_area_m2"]), float(gas_params.target_area_m2), rel_tol=1.0e-9, abs_tol=1.0e-12
    ):
        raise ValueError(
            "discharge_config target_area_m2 must match gas_params.target_area_m2 for coupled geometry consistency"
        )
    if not (0.0 < float(relaxation) <= 1.0):
        raise ValueError("relaxation must lie in (0, 1]")
    tol = float(tolerance)
    if not math.isfinite(tol) or tol <= 0.0:
        raise ValueError("tolerance must be finite and > 0")
    max_it = int(max_iterations)
    if max_it < 2:
        raise ValueError("max_iterations must be >= 2")
    if not 0.0 <= float(compound_to_metal_see_ratio) <= 1.0:
        raise ValueError("compound_to_metal_see_ratio must lie in [0, 1]")

    case_info = dict(surface_case_info or CASE_INFO.get(surface_case, CASE_INFO["al_n2_synthetic"]))
    surface_component = surface_credential(gas_params, case_info=case_info)
    metal_factor = 1.0
    see_factor = 1.0
    prev_state: PlasmaState | None = None
    prev_ne = prev_te = None
    rows: list[dict[str, Any]] = []
    final_payload: dict[str, Any] | None = None
    converged = False
    residual = float("inf")

    for iteration in range(1, max_it + 1):
        target_eff = replace(
            base_target,
            sputter_yield_ref=base_target.sputter_yield_ref * metal_factor,
            gamma_see_ref=base_target.gamma_see_ref * see_factor,
        )
        model, params, op = build_mode_b_model(ar_rates, metal_rates, target_eff, **cfg)
        steady = solve_steady_metal(model)
        provisional = metal_steady_to_plasma_state(
            model,
            steady,
            mode="B",
            state_id=f"coupled-iteration-{iteration}",
            voltage_V=float(cfg["voltage_V"]),
            current_A=float(cfg["current_A"]),
            power_coupling_efficiency=float(cfg["power_coupling_efficiency"]),
            provenance_extra={
                "plasma_surface_coupling": {
                    "iteration": iteration,
                    "status": "provisional_iteration_state",
                    "metal_yield_factor": metal_factor,
                    "see_yield_factor": see_factor,
                }
            },
        )
        boundary = extract_plasma_boundary_inputs(provisional)
        berg_eff = effective_berg_parameters(
            gas_params,
            boundary,
            base_target,
            reference_ion_energy_eV=reference_ion_energy_eV,
            scale_surface_yields_by_ion_energy=scale_surface_yields_by_ion_energy,
        )
        try:
            states = find_steady_states(berg_eff, float(reactive_gas_flow_sccm))
        except ValueError as exc:
            raise CoupledSolveError(
                f"iteration {iteration}: Berg steady state not found at q={reactive_gas_flow_sccm}: {exc}"
            ) from exc
        berg_state = select_steady_state(states, branch)
        feedback = berg_state.feedback(berg_eff, compound_to_metal_see_ratio=compound_to_metal_see_ratio)
        new_metal = float(feedback["metal_yield_factor"])
        new_see = float(feedback["see_yield_factor"])
        residual = float(max(abs(new_metal - metal_factor), abs(new_see - see_factor)))
        plasma_change = float("inf")
        if prev_state is not None:
            d_now = steady.diagnostics
            ne_rel = abs(d_now.n_e - prev_ne) / max(prev_ne, 1.0)
            te_rel = abs(steady.electron_temperature_eV - prev_te) / max(prev_te, 1.0e-12)
            plasma_change = float(max(ne_rel, te_rel))
        row = {
            "iteration": iteration,
            "metal_yield_factor_used": metal_factor,
            "see_yield_factor_used": see_factor,
            "theta_target": float(berg_state.theta_target),
            "theta_collector": float(berg_state.theta_collector),
            "reactive_partial_pressure_Pa": float(berg_state.p_Pa),
            "metal_yield_factor_feedback": new_metal,
            "see_yield_factor_feedback": new_see,
            "feedback_change": residual,
            "plasma_change": plasma_change,
            "plasma_Te_eV": float(steady.electron_temperature_eV),
            "plasma_ne_m3": float(steady.electron_density_m3),
            "plasma_metal_ion_fraction": float(steady.diagnostics.metal_ion_fraction),
            "effective_ion_flux_m2_s": boundary.effective_ion_flux_m2_s,
            "effective_ion_energy_eV": boundary.effective_ion_impact_energy_eV,
            "effective_rarefaction_factor": boundary.effective_rarefaction_factor,
            "berg_metal_sputter_source_m3_s": float(steady.diagnostics.target_sputtered_metal_source_m3_s),
            "converged": False,
        }
        rows.append(row)
        final_payload = {
            "model": model,
            "params": params,
            "operating_point": op,
            "target_eff": target_eff,
            "steady": steady,
            "boundary": boundary,
            "berg_eff": berg_eff,
            "berg_states": states,
            "berg_state": berg_state,
            "feedback": feedback,
            "feedback_change": residual,
            "plasma_change": plasma_change,
        }
        if residual <= tol and (iteration == 1 or plasma_change <= max(10.0 * tol, 1.0e-4)):
            converged = True
            row["converged"] = True
            break
        metal_factor = float(np.clip(metal_factor + relaxation * (new_metal - metal_factor), 1.0e-9, 10.0))
        see_factor = float(np.clip(see_factor + relaxation * (new_see - see_factor), 1.0e-9, 10.0))
        prev_state = provisional
        prev_ne = steady.electron_density_m3
        prev_te = steady.electron_temperature_eV

    if not converged or final_payload is None:
        last = rows[-1] if rows else {}
        raise CoupledSolveError(
            f"plasma-surface coupling did not converge in {max_it} iterations: "
            f"residual={residual:.3e}, plasma_change={last.get('plasma_change')}"
        )

    model = final_payload["model"]
    steady = final_payload["steady"]
    target_eff = final_payload["target_eff"]
    boundary = final_payload["boundary"]
    berg_eff = final_payload["berg_eff"]
    berg_state = final_payload["berg_state"]
    feedback = final_payload["feedback"]
    conservation = _berg_steady_conservation(berg_eff, berg_state, float(reactive_gas_flow_sccm))
    frames = pd.DataFrame(rows)
    # Final PlasmaState with complete coupling provenance/applicability.
    coupling_provenance = {
        "coupled": True,
        "converged": True,
        "n_iterations": int(len(rows)),
        "residual": float(residual),
        "tolerance": float(tol),
        "relaxation": float(relaxation),
        "reactive_gas_flow_sccm": float(reactive_gas_flow_sccm),
        "reactive_gas_flow_pa_m3_s": float(reactive_gas_flow_sccm) * SCCM_TO_PA_M3_S,
        "branch": branch,
        "compound_to_metal_see_ratio": float(compound_to_metal_see_ratio),
        "reference_ion_energy_eV": float(reference_ion_energy_eV),
        "scale_surface_yields_by_ion_energy": bool(scale_surface_yields_by_ion_energy),
        "boundary_inputs": boundary.to_dict(),
        "surface_feedback": dict(feedback),
        "berg_state": berg_state.to_row(),
        "berg_parameters_reference": gas_params.to_dict(),
        "berg_parameters_effective": berg_eff.to_dict(),
        "berg_conservation": dict(conservation),
        "discharge_target_effective": target_eff.to_dict(),
        "surface_case": surface_case,
        "surface_case_info": case_info,
        "surface_data_credibility": surface_component,
        "iterations": rows,
        "surface_chemistry_boundary": (
            "Reduced Berg diatomic reactive-gas (N2/AlN) surface model; no N/N2 species fields in "
            "PlasmaState v0.1, so reactive partial pressure and coverages are stored here/returned in "
            "CoupledPlasmaSurfaceResult (schema unchanged, ADR-0006)."
        ),
    }
    final_state = metal_steady_to_plasma_state(
        model,
        steady,
        mode="B",
        state_id=state_id or "ar-metal-coupled-berg-steady",
        voltage_V=float(cfg["voltage_V"]),
        current_A=float(cfg["current_A"]),
        power_coupling_efficiency=float(cfg["power_coupling_efficiency"]),
        applicability={
            "surface_coupling": "berg_steady_two_way_coupling",
            "surface_case": surface_case,
            "surface_data_credibility": surface_component,
            "reactive_gas_partial_pressure_Pa": float(berg_state.p_Pa),
            "target_compound_coverage": float(berg_state.theta_target),
        },
        provenance_extra={
            "plasma_surface_coupling": coupling_provenance,
            "surface_data_credibility": surface_component,
        },
        additional_credibility_components=[surface_component],
    )
    response = SurfaceResponse(
        boundary=boundary,
        berg_parameters_effective=berg_eff,
        berg_states=tuple(final_payload["berg_states"]),
        berg_state=berg_state,
        feedback=feedback,
        reactive_gas_flow_sccm=float(reactive_gas_flow_sccm),
        branch=branch,
        conservation=conservation,
    )
    return CoupledPlasmaSurfaceResult(
        plasma_state=final_state,
        plasma_model=model,
        discharge_steady=steady,
        discharge_target_effective=target_eff,
        discharge_config=cfg,
        berg_parameters_reference=gas_params,
        surface_response=response,
        iterations=frames,
        residual=float(residual),
        tolerance=float(tol),
        converged=True,
        n_iterations=int(len(rows)),
        reactive_gas_flow_sccm=float(reactive_gas_flow_sccm),
        branch=branch,
        compound_to_metal_see_ratio=float(compound_to_metal_see_ratio),
    )
