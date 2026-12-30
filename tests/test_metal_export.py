"""Tests for Phase 2 Ar-metal PlasmaState export."""

from __future__ import annotations

import numpy as np
import pytest

from pvdplasmatwin.data import (
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
)
from pvdplasmatwin.discharge import (
    build_mode_b_model,
    simulate_metal_transient,
    solve_steady_metal,
)
from pvdplasmatwin.export import metal_steady_to_plasma_state, metal_transient_to_plasma_state
from pvdplasmatwin.state import load_plasma_state, save_plasma_state


def _setup(element="Al", voltage=-350.0, current=2.0):
    ar = load_bundled_synthetic_dataset()
    metal = load_bundled_synthetic_metal_dataset()
    target = get_bundled_synthetic_target(element)
    model, params, op = build_mode_b_model(
        ar,
        metal,
        target,
        voltage_V=voltage,
        current_A=current,
        target_area_m2=0.005,
        volume_m3=0.01,
        effective_wall_loss_area_m2=0.05,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=50.0,
        metal_loss_frequency_per_s=200.0,
        power_coupling_efficiency=0.7,
        edge_to_center_ratio=0.5,
        target_edge_to_center_ratio=0.5,
    )
    steady = solve_steady_metal(model)
    return model, steady, target, op


@pytest.mark.parametrize("element,voltage,current", [("Al", -350.0, 2.0), ("Cu", -400.0, 3.0)])
def test_metal_steady_export_mode_b_roundtrip(element, voltage, current, tmp_path):
    model, steady, target, op = _setup(element, voltage, current)
    state = metal_steady_to_plasma_state(
        model,
        steady,
        mode="B",
        state_id=f"test-{element}-mode-b",
        voltage_V=voltage,
        current_A=current,
        power_coupling_efficiency=0.7,
    )
    state.validate()
    assert state.mode == "B"
    assert set(state.species_densities_m3) == {"Ar", "Ar+", element, f"{element}+"}
    expected_e = state.species_densities_m3["Ar+"][0, 0] + state.species_densities_m3[f"{element}+"][0, 0]
    assert state.electron_density_m3[0, 0] == pytest.approx(expected_e)
    assert state.electron_density_m3[0, 0] == pytest.approx(steady.electron_density_m3)
    assert state.species_densities_m3[element][0, 0] == pytest.approx(steady.state[2])
    assert state.species_densities_m3[f"{element}+"][0, 0] == pytest.approx(steady.state[3])
    assert state.zones[0].target_area_m2 == pytest.approx(0.005)
    assert state.zones[0].wall_loss_area_m2 == pytest.approx(0.05)
    assert state.absorbed_power_W[0, 0] == pytest.approx(op["absorbed_power_W"])
    assert state.absorbed_power_W[0, 0] == pytest.approx(0.7 * abs(voltage) * current)
    assert state.voltage_V[0, 0] == voltage and state.current_A[0, 0] == current
    assert state.eedf is not None
    assert float(np.trapezoid(state.eedf.probability_per_eV, state.eedf.energy_eV)) == pytest.approx(1.0, abs=1e-6)
    assert state.applicability["status"] == "synthetic_benchmark"
    assert state.applicability["model"] == "ar_metal_0d_global_model"
    assert state.applicability["target_element"] == element
    assert state.applicability["metal_spectra_or_cr_included"] is False
    prov = state.provenance
    assert prov["power_input"] == "mode_B_dc_eta_abs_V_I"
    assert prov["target_current_closure"].startswith("I = e * A_t")
    assert prov["rates"]["ar"]["dataset_id"] == "ar_synthetic_rate_benchmark_v0.1"
    assert prov["rates"]["metal"]["dataset_id"] == "ar_metal_synthetic_rate_benchmark_v0.1"
    assert prov["electrical_operating_point"]["target_current_from_flux_A"] == pytest.approx(current)
    assert prov["target"]["origin"] == "synthetic"
    assert any("Metal CR" in note for note in prov["assumptions"])

    manifest = save_plasma_state(state, tmp_path / f"{element}_state.json")
    loaded = load_plasma_state(manifest)
    loaded.validate()
    assert loaded.state_id == f"test-{element}-mode-b"
    assert loaded.mode == "B"
    assert loaded.zones[0].target_area_m2 == pytest.approx(0.005)
    assert np.allclose(
        loaded.species_densities_m3[f"{element}+"], state.species_densities_m3[f"{element}+"]
    )


def test_metal_export_mode_b_consistency_checks():
    model, steady, target, _ = _setup("Al", -350.0, 2.0)
    with pytest.raises(ValueError, match="does not match model absorbed_power_W"):
        metal_steady_to_plasma_state(
            model, steady, mode="B", voltage_V=-350.0, current_A=2.0, power_coupling_efficiency=0.9
        )
    with pytest.raises(ValueError, match="current_A does not match target current"):
        metal_steady_to_plasma_state(
            model,
            steady,
            mode="B",
            voltage_V=-350.0,
            current_A=1.5,
            power_coupling_efficiency=490.0 / (350.0 * 1.5),
        )
    with pytest.raises(ValueError, match="requires both voltage_V and current_A"):
        metal_steady_to_plasma_state(model, steady, mode="B", voltage_V=-350.0)
    with pytest.raises(ValueError):
        metal_steady_to_plasma_state(
            model,
            steady,
            mode="A",
            voltage_V=-350.0,
            power_coupling_efficiency=0.7,
        )
    with pytest.raises(ValueError):
        metal_steady_to_plasma_state(model, steady, mode="D")


def test_metal_export_mode_a_and_type_errors():
    model, steady, target, _ = _setup("Cu", -400.0, 3.0)
    state = metal_steady_to_plasma_state(model, steady, mode="a", state_id="test-cu-mode-a")
    state.validate()
    assert state.mode == "A"
    assert state.voltage_V is None and state.current_A is None
    assert state.provenance["power_input"] == "mode_A_direct_absorbed_power"
    assert state.provenance["power_coupling_efficiency"] is None
    with pytest.raises(TypeError):
        metal_steady_to_plasma_state("model", steady)
    with pytest.raises(TypeError):
        metal_steady_to_plasma_state(model, "steady")


def test_metal_transient_export_and_provenance(tmp_path):
    model, steady, target, _ = _setup("Al", -350.0, 2.0)
    y0 = steady.state.copy()
    y0[1] *= 1.01
    transient = simulate_metal_transient(
        model, y0, np.linspace(0.0, 0.01, 6), method="BDF", rtol=1.0e-7, track_conservation=True
    )
    state = metal_transient_to_plasma_state(
        model,
        transient,
        mode="B",
        state_id="test-al-transient",
        voltage_V=-350.0,
        current_A=2.0,
        power_coupling_efficiency=0.7,
    )
    state.validate()
    assert state.n_times == 6
    assert state.eedf is None
    assert state.provenance["eedf"] == "not_stored_for_transient"
    assert "max_electron_particle_closure_relative" in state.provenance["solution"]
    assert "max_metal_nuclei_closure_relative" in state.provenance["solution"]
    assert float(state.provenance["solution"]["max_energy_closure_relative"]) < 1.0e-8
    assert set(state.species_densities_m3) == {"Ar", "Ar+", "Al", "Al+"}
    manifest = save_plasma_state(state, tmp_path / "transient.json")
    loaded = load_plasma_state(manifest)
    loaded.validate()
    assert loaded.n_times == 6 and loaded.eedf is None
    with pytest.raises(TypeError):
        metal_transient_to_plasma_state("model", transient)
    with pytest.raises(TypeError):
        metal_transient_to_plasma_state(model, "transient")
