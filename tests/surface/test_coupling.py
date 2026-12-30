"""Tests for PlasmaState <-> Berg surface bidirectional coupling."""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from pvdplasmatwin.data import (
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
)
from pvdplasmatwin.surface import (
    CoupledSolveError,
    PlasmaBoundaryInputs,
    al_n2_synthetic_case,
    compute_steady_branch,
    effective_berg_parameters,
    extract_plasma_boundary_inputs,
    solve_coupled_plasma_surface,
    surface_response_from_plasma_state,
)
from pvdplasmatwin.state import load_plasma_state

CFG = {
    "voltage_V": -350.0,
    "current_A": 0.32,
    "target_area_m2": 0.008,
    "volume_m3": 0.01,
    "effective_wall_loss_area_m2": 0.05,
    "gas_pressure_Pa": 0.5,
    "gas_temperature_K": 300.0,
    "gas_exchange_frequency_per_s": 50.0,
    "metal_loss_frequency_per_s": 200.0,
    "power_coupling_efficiency": 0.7,
    "edge_to_center_ratio": 0.5,
    "target_edge_to_center_ratio": 0.5,
}


@pytest.fixture(scope="module")
def coupled_case():
    ar = load_bundled_synthetic_dataset()
    metal = load_bundled_synthetic_metal_dataset()
    target = get_bundled_synthetic_target("Al")
    gas = al_n2_synthetic_case()
    result = solve_coupled_plasma_surface(
        ar, metal, target, CFG, gas, 0.80, branch="low_p", compound_to_metal_see_ratio=0.7,
        reference_ion_energy_eV=300.0, max_iterations=25, tolerance=1e-5, state_id="test-coupled-berg",
    )
    return ar, metal, target, gas, result


def test_two_way_coupling_converges_with_feedback_and_provenance(coupled_case):
    _, _, target, gas, result = coupled_case
    assert result.converged and result.discharge_steady.success and result.discharge_steady.stable
    assert 2 <= result.n_iterations <= 25
    assert result.residual <= result.tolerance
    assert int(result.iterations["iteration"].iloc[-1]) == result.n_iterations
    assert bool(result.iterations["converged"].iloc[-1]) is True
    fb = result.surface_response.feedback
    assert 0.05 < fb["theta_target"] < 0.8
    assert 0.0 < fb["theta_collector"] < 1.0
    assert 0.0 < fb["metal_yield_factor"] < 0.9
    assert 0.0 < fb["see_yield_factor"] < 1.0
    assert fb["metal_yield_factor"] == pytest.approx(fb["relative_deposition_flux"], rel=1e-14)
    assert fb["reactive_partial_pressure_Pa"] > 0.0
    assert result.surface_response.berg_state.mode in {"metal", "transition", "compound"}
    # Effective target carries the feedback factors.
    eff_target = result.discharge_target_effective
    assert eff_target.sputter_yield_ref == pytest.approx(target.sputter_yield_ref * fb["metal_yield_factor"])
    assert eff_target.gamma_see_ref == pytest.approx(target.gamma_see_ref * fb["see_yield_factor"])
    # Coupled PlasmaState provenance/applicability.
    state = result.plasma_state
    state.validate()
    assert state.state_id == "test-coupled-berg"
    assert state.mode == "B"
    assert state.zone_ids == ("chamber",)
    assert state.zones[0].target_area_m2 == pytest.approx(gas.target_area_m2)
    assert state.absorbed_power_W[0, 0] == pytest.approx(0.7 * 350.0 * 0.32)
    coupling = state.provenance["plasma_surface_coupling"]
    assert coupling["coupled"] is True and coupling["converged"] is True
    assert coupling["n_iterations"] == result.n_iterations
    assert coupling["surface_feedback"]["theta_target"] == pytest.approx(fb["theta_target"])
    assert coupling["berg_state"]["theta_target"] == pytest.approx(fb["theta_target"])
    assert coupling["boundary_inputs"]["effective_ion_flux_m2_s"] > 0.0
    assert state.applicability["surface_coupling"] == "berg_steady_two_way_coupling"
    assert state.applicability["reactive_gas_partial_pressure_Pa"] == pytest.approx(
        fb["reactive_partial_pressure_Pa"]
    )
    summary = result.summary()
    assert summary["surface"]["metal_yield_factor"] == pytest.approx(fb["metal_yield_factor"])
    assert summary["discharge"]["Te_eV"] == pytest.approx(result.discharge_steady.electron_temperature_eV)


def test_coupled_conservation_and_identities(coupled_case):
    _, _, _, _, result = coupled_case
    cons = result.surface_response.conservation
    assert cons["max_balance_relative"] < 1e-12
    assert cons["reactive_gas_balance_relative"] < 1e-12
    assert cons["target_coverage_balance_relative"] < 1e-12
    assert cons["collector_coverage_balance_relative"] < 1e-12
    assert result.discharge_steady.relative_residual < 1e-8
    assert result.discharge_steady.diagnostics.within_rates_validity is True
    fb = result.surface_response.feedback
    assert fb["effective_metal_sputter_yield"] == pytest.approx(
        result.surface_response.berg_parameters_effective.yield_metal * fb["metal_yield_factor"]
    )
    assert result.residual <= result.tolerance
    # Plasma pointwise closure (relative scale) from model terms.
    model = result.plasma_model
    _, terms = model.rhs_and_balance(0.0, result.discharge_steady.state)
    assert abs((terms["f_ground_ar"] + terms["f_ar_ion"]) - terms["refill"]) / max(
        abs(terms["refill"]), terms["ionization_source_ar"], 1.0
    ) < 1e-12
    assert abs(
        (terms["f_ar_ion"] + terms["f_metal_ion"]) - (terms["electron_source"] - terms["electron_loss"])
    ) / max(terms["electron_source"], terms["electron_loss"], 1.0) < 1e-12
    assert abs(terms["f_electron_energy"] - (terms["p_abs_density"] - terms["total_loss"])) / max(
        abs(terms["p_abs_density"]), terms["total_loss"], 1.0
    ) < 1e-12


def test_boundary_extraction_from_coupled_and_phase3_states(coupled_case):
    _, _, target, gas, result = coupled_case
    boundary = extract_plasma_boundary_inputs(result.plasma_state)
    assert boundary.zone_id == "chamber"
    assert boundary.n_times == 1
    assert boundary.ion_flux_source == "target_closure_from_state_waveform_and_target_provenance"
    assert boundary.ion_energy_source == "voltage_minus_plasma_potential"
    assert boundary.rarefaction_source == "unity_single_zone_or_missing_dual_ar"
    assert boundary.effective_rarefaction_factor == pytest.approx(1.0)
    assert boundary.effective_ion_impact_energy_eV == pytest.approx(350.0)
    expected_flux = float(result.plasma_model.params.target_ion_flux_m2_s)
    assert boundary.effective_ion_flux_m2_s == pytest.approx(expected_flux, rel=1e-9)
    assert boundary.target_area_m2 == pytest.approx(gas.target_area_m2)

    # Effective Berg parameters driven by the boundary.
    eff = effective_berg_parameters(gas, boundary, target, reference_ion_energy_eV=300.0)
    assert eff.ion_flux_m2_s == pytest.approx(boundary.effective_ion_flux_m2_s, rel=1e-14)
    assert eff.surface_rarefaction_factor == pytest.approx(1.0)
    expected_energy_factor = target.sputter_yield(350.0) / target.sputter_yield(300.0)
    assert eff.yield_metal == pytest.approx(gas.yield_metal * expected_energy_factor)
    assert eff.yield_compound == pytest.approx(gas.yield_compound * expected_energy_factor)

    # Phase 3 periodic two-zone state drives ion flux, energy and rarefaction.
    phase3_path = Path(__file__).resolve().parents[2] / "results" / "phase3" / "states" / "ar_al_hipims_irm_periodic.json"
    phase3_state = load_plasma_state(phase3_path)
    p3 = extract_plasma_boundary_inputs(phase3_state)
    assert p3.zone_id == "IR"
    assert p3.n_times == 201
    assert p3.ion_flux_source == "target_closure_from_state_waveform_and_target_provenance"
    assert p3.rarefaction_source == "ir_ar_density_over_bulk_ar_density_clipped_to_1"
    assert 0.3 < p3.effective_rarefaction_factor < 0.95
    assert 350.0 < p3.effective_ion_impact_energy_eV < 700.0
    assert 0.0 < p3.effective_ion_flux_m2_s < float(np.max(p3.ion_flux_m2_s))
    assert p3.aggregation == "flux_weighted_mean"
    assert np.all(p3.rarefaction_factor > 0.0) and np.all(p3.rarefaction_factor <= 1.0)

    p3_gas = gas.with_updates(target_area_m2=float(phase3_state.zones[0].target_area_m2))
    br = compute_steady_branch(p3_gas)
    q_mid = 0.5 * (br.metrics["q_flow_lower_fold_sccm"] + br.metrics["q_flow_upper_fold_sccm"])
    response = surface_response_from_plasma_state(
        phase3_state, p3_gas, target, q_mid, branch="low_p", compound_to_metal_see_ratio=0.7
    )
    assert response.conservation["max_balance_relative"] < 1e-12
    assert 0.0 < response.feedback["metal_yield_factor"] <= 1.0
    assert 0.0 < response.feedback["see_yield_factor"] <= 1.0
    assert response.berg_parameters_effective.surface_rarefaction_factor == pytest.approx(
        p3.effective_rarefaction_factor, rel=1e-12
    )
    summary = response.summary()
    assert summary["boundary"]["zone_id"] == "IR"
    assert summary["berg_state"]["q_sccm"] > 0.0


def test_boundary_overrides_and_input_errors(coupled_case):
    _, _, target, gas, result = coupled_case
    state = result.plasma_state
    b = extract_plasma_boundary_inputs(
        state, ion_flux_m2_s=2.0e21, ion_impact_energy_eV=380.0, rarefaction_factor=0.85
    )
    assert b.effective_ion_flux_m2_s == pytest.approx(2.0e21)
    assert b.effective_ion_impact_energy_eV == pytest.approx(380.0)
    assert b.effective_rarefaction_factor == pytest.approx(0.85)
    assert b.ion_flux_source == "explicit_override" and b.rarefaction_source == "explicit_override"
    with pytest.raises(ValueError):
        extract_plasma_boundary_inputs(state, ion_flux_m2_s=-1.0)
    with pytest.raises(ValueError):
        extract_plasma_boundary_inputs(state, ion_impact_energy_eV=0.0)
    with pytest.raises(ValueError):
        extract_plasma_boundary_inputs(state, rarefaction_factor=0.0)
    with pytest.raises(ValueError):
        extract_plasma_boundary_inputs(state, aggregation="bad")
    with pytest.raises(TypeError):
        extract_plasma_boundary_inputs("state")

    # Energy below target sputter threshold cannot scale yields.
    low_energy_boundary = replace(b, effective_ion_impact_energy_eV=1.0)
    with pytest.raises(ValueError):
        effective_berg_parameters(gas, low_energy_boundary, target, scale_surface_yields_by_ion_energy=True)
    no_scale = effective_berg_parameters(gas, low_energy_boundary, target, scale_surface_yields_by_ion_energy=False)
    assert no_scale.yield_metal == pytest.approx(gas.yield_metal)

    with pytest.raises(CoupledSolveError):
        surface_response_from_plasma_state(state, gas, target, -1.0)
    with pytest.raises(TypeError):
        surface_response_from_plasma_state("state", gas, target, 0.8)


def test_coupled_solver_input_validation(coupled_case):
    ar, metal, target, gas, _ = coupled_case
    with pytest.raises(ValueError, match="target_area_m2"):
        solve_coupled_plasma_surface(ar, metal, target, {**CFG, "target_area_m2": 0.005}, gas, 0.8)
    with pytest.raises(ValueError, match="missing keys"):
        solve_coupled_plasma_surface(ar, metal, target, {"voltage_V": -350.0}, gas, 0.8)
    with pytest.raises(ValueError):
        solve_coupled_plasma_surface(ar, metal, target, CFG, gas, 0.8, max_iterations=1)
    with pytest.raises(ValueError):
        solve_coupled_plasma_surface(ar, metal, target, CFG, gas, 0.8, tolerance=0.0)
    with pytest.raises(ValueError):
        solve_coupled_plasma_surface(ar, metal, target, CFG, gas, 0.8, compound_to_metal_see_ratio=1.5)
    with pytest.raises(ValueError):
        solve_coupled_plasma_surface(ar, metal, target, CFG, gas, 0.8, relaxation=0.0)
    with pytest.raises(CoupledSolveError):
        solve_coupled_plasma_surface(ar, metal, target, CFG, gas, -1.0)
