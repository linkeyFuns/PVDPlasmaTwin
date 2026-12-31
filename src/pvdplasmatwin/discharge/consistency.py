"""Machine-checkable electrical and closure consistency audits (Phase 6 W6.2).

These diagnostics verify identities stated in the model documentation.  They
do not turn a reduced closure into a first-principles validation: for example,
the Mode B target current is imposed via Gamma_t = I / (e A_t (1+gamma_see)),
while the Bohm target current is reported separately as a diagnostic ratio.
"""

from __future__ import annotations

import math
from typing import Any, Mapping

import numpy as np

from pvdplasmatwin.constants import ELEMENTARY_CHARGE_C
from pvdplasmatwin.discharge.global_ar_metal import ArMetalGlobalModel
from pvdplasmatwin.discharge.irm import HipimsIrmModel
from pvdplasmatwin.discharge.power import ion_impact_energy_eV
from pvdplasmatwin.discharge.irm_solver import HipimsPeriodicSolution

DEFAULT_CLOSURE_TOLERANCE = 1.0e-9


def _rel(value: float, scale: float) -> float:
    return float(abs(value) / max(abs(scale), 1.0e-30))


def operating_point_consistency(
    model: ArMetalGlobalModel,
    operating_point: Mapping[str, Any] | None,
    *,
    tolerance: float = DEFAULT_CLOSURE_TOLERANCE,
) -> dict[str, Any]:
    """Check Mode B input current, target flux, SEE, impact energy and power identities."""
    if not isinstance(model, ArMetalGlobalModel):
        raise TypeError("model must be an ArMetalGlobalModel")
    tol = float(tolerance)
    if not math.isfinite(tol) or tol <= 0.0:
        raise ValueError("tolerance must be finite and > 0")
    if operating_point is None:
        return {
            "available": False,
            "passed": None,
            "reason": "no electrical operating point supplied (Mode A or direct parameters)",
        }
    op = dict(operating_point)
    target = model.target
    params = model.params
    voltage = float(op["voltage_V"])
    current = float(op["current_A"])
    area = float(op["target_area_m2"])
    efficiency = float(op["power_coupling_efficiency"])
    v_plasma = float(op["plasma_potential_V"])
    impact_expected = ion_impact_energy_eV(voltage, v_plasma)
    gamma_expected, _ = target.effective_secondary_electron_yield(
        impact_expected, float(op.get("metal_ion_fraction_for_see", 0.0))
    )
    flux_expected = current / (ELEMENTARY_CHARGE_C * area * (1.0 + gamma_expected))
    power_expected = efficiency * abs(voltage) * current
    residuals = {
        "impact_energy_relative": _rel(float(op["ion_impact_energy_eV"]) - impact_expected, max(impact_expected, 1.0)),
        "see_yield_relative": _rel(float(op["secondary_electron_yield"]) - gamma_expected, max(gamma_expected, 1.0e-6)),
        "target_ion_flux_relative": _rel(float(op["target_ion_flux_m2_s"]) - flux_expected, max(flux_expected, 1.0)),
        "target_current_from_flux_relative": _rel(
            ELEMENTARY_CHARGE_C * area * (1.0 + gamma_expected) * float(op["target_ion_flux_m2_s"]) - current,
            max(current, 1.0),
        ),
        "absorbed_power_relative": _rel(float(op["absorbed_power_W"]) - power_expected, max(power_expected, 1.0)),
        "model_power_vs_operating_point_relative": _rel(
            float(params.absorbed_power_W) - float(op["absorbed_power_W"]),
            max(float(op["absorbed_power_W"]), 1.0),
        ),
        "model_flux_vs_operating_point_relative": _rel(
            float(params.target_ion_flux_m2_s) - float(op["target_ion_flux_m2_s"]),
            max(float(op["target_ion_flux_m2_s"]), 1.0),
        ),
        "model_impact_energy_vs_operating_point_relative": _rel(
            float(params.ion_impact_energy_eV) - float(op["ion_impact_energy_eV"]),
            max(float(op["ion_impact_energy_eV"]), 1.0),
        ),
        "model_target_current_vs_input_relative": _rel(
            float(model.target_current_from_flux_A) - current, max(current, 1.0)
        ),
        "model_see_vs_target_closure_relative": _rel(
            float(model.secondary_electron_yield) - gamma_expected, max(gamma_expected, 1.0e-6)
        ),
    }
    passed = all(value <= tol for value in residuals.values())
    return {
        "available": True,
        "passed": bool(passed),
        "tolerance": tol,
        "voltage_sign_convention": "ground-referenced signed V_target<0; E_i=max(0,V_plasma-V_target), V_plasma>=0",
        "input_voltage_V": voltage,
        "input_current_A": current,
        "model_target_flux_m2_s": float(params.target_ion_flux_m2_s),
        "model_diagnostic_target_current_A": float(model.target_current_from_flux_A),
        "see_yield": float(gamma_expected),
        "bohm_current_is_diagnostic_only": True,
        "residuals": residuals,
        "max_residual": float(max(residuals.values())),
        "notes": (
            "Mode B imposes I = e A_t (1+gamma_see) Gamma_t and P_abs=eta|V|I. "
            "The Bohm target current from the 0D plasma state is an independent diagnostic; "
            "its ratio to input current is reported by ArMetalDiagnostics and is a closure limitation."
        ),
    }


def metal_solution_consistency(
    model: ArMetalGlobalModel,
    state: Any,
    *,
    tolerance: float = 1.0e-8,
) -> dict[str, Any]:
    """Check target sputter closure and diagnostics from a solved steady state."""
    if not isinstance(model, ArMetalGlobalModel):
        raise TypeError("model must be an ArMetalGlobalModel")
    vector = state["state_vector"] if isinstance(state, Mapping) else state
    diagnostics = model.diagnostics(np.asarray(vector, dtype=float))
    tol = float(tolerance)
    residuals = {
        "target_sputter_source_relative": _rel(
            float(diagnostics.target_ion_sputter_consistency_residual_m3_s),
            max(
                float(diagnostics.target_sputtered_metal_source_m3_s),
                float(diagnostics.target_ion_loss_per_volume_m3_s),
                1.0,
            ),
        ),
        "target_flux_split_relative": _rel(
            float(diagnostics.target_loss_ar_m3_s + diagnostics.target_loss_metal_m3_s)
            - float(diagnostics.target_ion_loss_per_volume_m3_s),
            max(float(diagnostics.target_ion_loss_per_volume_m3_s), 1.0),
        ),
        "electron_particle_residual_relative": _rel(
            float(diagnostics.electron_particle_balance_residual_m3_s),
            max(
                float(diagnostics.electron_source_m3_s),
                float(diagnostics.electron_loss_m3_s),
                1.0,
            ),
        ),
        "argon_nuclei_residual_relative": _rel(
            float(diagnostics.argon_nuclei_balance_residual_m3_s),
            max(
                float(diagnostics.electron_source_m3_s),
                float(diagnostics.electron_loss_m3_s),
                float(diagnostics.metal_total_loss_m3_s),
                1.0,
            ),
        ),
        "metal_nuclei_residual_relative": _rel(
            float(diagnostics.metal_nuclei_balance_residual_m3_s),
            max(float(diagnostics.metal_total_loss_m3_s), float(diagnostics.target_sputtered_metal_source_m3_s), 1.0),
        ),
        "energy_residual_relative": _rel(
            float(diagnostics.electron_energy_balance_residual_W_m3),
            max(
                float(diagnostics.absorbed_power_density_W_m3),
                float(diagnostics.total_loss_W_m3),
                1.0,
            ),
        ),
    }
    return {
        "passed": bool(all(value <= tol for value in residuals.values())),
        "tolerance": tol,
        "residuals": residuals,
        "max_residual": float(max(residuals.values())),
        "diagnostic_bohm_current_A": float(diagnostics.target_bohm_current_A),
        "input_equivalent_target_current_A": float(diagnostics.target_current_from_flux_A),
        "bohm_to_input_current_ratio": float(diagnostics.target_current_ratio_bohm_to_measured),
        "bohm_current_is_diagnostic_only": True,
    }


def hipims_electrical_consistency(
    model: HipimsIrmModel,
    times_s: np.ndarray | None = None,
    *,
    tolerance: float = DEFAULT_CLOSURE_TOLERANCE,
) -> dict[str, Any]:
    """Verify per-sample waveform electrical identities and power partition inequalities."""
    if not isinstance(model, HipimsIrmModel):
        raise TypeError("model must be a HipimsIrmModel")
    tol = float(tolerance)
    if not math.isfinite(tol) or tol <= 0.0:
        raise ValueError("tolerance must be finite and > 0")
    if times_s is None:
        times = np.linspace(0.0, model.waveform.period_s, 401)
    else:
        times = np.asarray(times_s, dtype=float).reshape(-1)
        if times.size < 2:
            raise ValueError("times_s must contain at least two samples")
    voltage, current = model.waveform.sampled(times)
    area = model.params.target_area_m2
    max_residuals = {
        "electrical_partition_relative": 0.0,
        "external_power_separation_relative": 0.0,
        "absorbed_definition_relative": 0.0,
        "zone_split_relative": 0.0,
        "target_current_closure_relative": 0.0,
    }
    max_overflow = 0.0
    min_power = 0.0
    for v, i in zip(voltage, current):
        terms = model.electrical_terms(float(v), float(i))
        p_elec = float(terms["electrical_power_W"])
        scale = max(p_elec, 1.0)
        partition = (
            float(terms["ion_target_power_W"])
            + float(terms["see_sheath_power_W"])
            - p_elec
            - float(terms["plasma_potential_power_W"])
        )
        external_sep = (
            float(terms["ion_target_external_power_W"])
            + float(terms["see_sheath_external_power_W"])
            - p_elec
        )
        absorbed_def = (
            float(terms["see_heating_power_W"])
            + float(terms["other_heating_power_W"])
            - float(terms["absorbed_heating_power_W"])
        )
        zone_split = (
            float(terms["heating_ir_power_W"])
            + float(terms["heating_bulk_power_W"])
            - float(terms["absorbed_heating_power_W"])
        )
        current_closure = 0.0
        if float(i) > 0.0:
            current_closure = (
                ELEMENTARY_CHARGE_C
                * area
                * (1.0 + float(terms["secondary_electron_yield"]))
                * float(terms["target_ion_flux_m2_s"])
                - float(i)
            ) / max(float(i), 1.0)
        values = {
            "electrical_partition_relative": _rel(partition, scale),
            "external_power_separation_relative": _rel(external_sep, scale),
            "absorbed_definition_relative": _rel(absorbed_def, scale),
            "zone_split_relative": _rel(zone_split, scale),
            "target_current_closure_relative": abs(current_closure),
        }
        for key, value in values.items():
            max_residuals[key] = max(max_residuals[key], float(value))
        max_overflow = max(max_overflow, float(terms["absorbed_heating_power_W"]) - p_elec)
        min_power = min(
            min_power,
            float(terms["ion_target_power_W"]),
            float(terms["see_sheath_power_W"]),
            float(terms["plasma_potential_power_W"]),
            float(terms["see_heating_power_W"]),
            float(terms["other_heating_power_W"]),
            float(terms["absorbed_heating_power_W"]),
            float(terms["heating_ir_power_W"]),
            float(terms["heating_bulk_power_W"]),
        )
    passed = all(value <= tol for value in max_residuals.values()) and max_overflow <= tol and min_power >= -tol
    return {
        "passed": bool(passed),
        "tolerance": tol,
        "n_samples": int(times.size),
        "max_residuals": max_residuals,
        "max_absorbed_over_elec_W": float(max_overflow),
        "min_partition_power_W": float(min_power),
        "power_identity": "P_ion_target + P_see_sheath = P_elec + P_plasma_potential; P_elec = P_ion_target_external + P_see_sheath_external; P_abs = P_see_heat + P_other_heat <= P_elec",
    }


def hipims_solution_consistency(
    model: HipimsIrmModel,
    solution: HipimsPeriodicSolution,
    *,
    tolerance: float = 1.0e-8,
) -> dict[str, Any]:
    """Check exported/solved periodic state consistency and rate-validity flags."""
    if not isinstance(model, HipimsIrmModel):
        raise TypeError("model must be a HipimsIrmModel")
    if not isinstance(solution, HipimsPeriodicSolution):
        raise TypeError("solution must be a HipimsPeriodicSolution")
    electrical = hipims_electrical_consistency(model, solution.time_s, tolerance=max(tolerance, 1.0e-9))
    diag = solution.diagnostics
    absorbed = diag["absorbed_heating_power_W"].to_numpy(dtype=float)
    zone_total = diag["heating_ir_power_W"].to_numpy(dtype=float) + diag["heating_bulk_power_W"].to_numpy(
        dtype=float
    )
    zone_rel = float(
        np.max(np.abs(zone_total - absorbed) / np.maximum(np.abs(absorbed), 1.0))
    )
    valves = model.rates_validity_electron_temperature_eV
    below_fraction = 0.0
    if valves is not None:
        te_ir = solution.electron_temperature_eV[:, 0]
        te_b = solution.electron_temperature_eV[:, 1]
        below = (te_ir < valves[0]) | (te_ir > valves[1]) | (te_b < valves[0]) | (te_b > valves[1])
        below_fraction = float(np.mean(below))
    closure = float(solution.period_metrics.get("max_closure_relative", float("nan")))
    passed = electrical["passed"] and zone_rel <= tolerance and math.isfinite(closure) and closure <= 1.0e-5
    return {
        "passed": bool(passed),
        "electrical_consistency": electrical,
        "zone_power_sum_relative": zone_rel,
        "period_max_closure_relative": closure,
        "below_rates_validity_fraction": below_fraction,
        "rates_validity_Te_eV": list(valves) if valves is not None else None,
        "within_rates_validity": bool(solution.summary.get("within_rates_validity", True)),
        "afterglow_extrapolation_flagged": bool(below_fraction > 0.0),
        "notes": (
            "Below-validity Te values are evaluated by PCHIP extrapolation from the synthetic rate table "
            "(with a cold-limit 0 below the table floor) and are explicitly flagged as extrapolation."
        ),
    }
