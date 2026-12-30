"""Tests for PlasmaState v0.1 export from W2/W3 global-model results (W4)."""

from __future__ import annotations

import numpy as np
import pytest

from pvdplasmatwin.constants import ELEMENTARY_CHARGE_C
from pvdplasmatwin.data import RateDataset, RateProcess, load_bundled_synthetic_dataset
from pvdplasmatwin.discharge import (
    ArGlobalModel,
    ArGlobalParameters,
    simulate_transient,
    solve_steady,
)
from pvdplasmatwin.export import steady_to_plasma_state, transient_to_plasma_state
from pvdplasmatwin.state import load_plasma_state, save_plasma_state


def reduced_model(power_W: float = 200.0) -> ArGlobalModel:
    return ArGlobalModel(
        load_bundled_synthetic_dataset(),
        ArGlobalParameters(
            volume_m3=0.01,
            effective_wall_loss_area_m2=0.05,
            absorbed_power_W=power_W,
            gas_pressure_Pa=0.5,
            gas_temperature_K=300.0,
            gas_exchange_frequency_per_s=10.0,
        ),
    )


def _process(process_id: str, kind: str, threshold: float, loss: float, rule: str, sigma0: float) -> RateProcess:
    if threshold > 0.0:
        energy = np.concatenate([[0.0], np.linspace(threshold, 200.0, 801)])
        sigma = np.where(energy >= threshold, sigma0, 0.0)
    else:
        energy = np.linspace(0.0, 200.0, 801)
        sigma = np.full_like(energy, sigma0)
    return RateProcess(process_id, kind, "synthetic test process", threshold, loss, rule, energy, sigma, "linear")


def lumped_model() -> ArGlobalModel:
    processes = {
        "test_elastic": _process("test_elastic", "elastic_momentum_transfer", 0.0, 0.0, "elastic_mass_ratio", 1.0e-19),
        "test_ion": _process("test_ion", "ionization", 15.76, 15.76, "constant", 3.0e-20),
        "test_exc": _process("test_exc", "excitation_lumped", 11.55, 11.55, "constant", 1.2e-20),
        "test_step": _process("test_step", "stepwise_ionization", 4.21, 4.21, "constant", 2.0e-20),
    }
    rates = RateDataset(
        dataset_id="unit_test_constant_sections",
        description="Synthetic constant step cross sections for export tests",
        origin="synthetic",
        redistributable=True,
        license={"name": "synthetic-internal"},
        species_ids=("Ar", "Ar+"),
        processes=processes,
        validity={"electron_temperature_eV": [1.0, 5.0]},
    )
    return ArGlobalModel(
        rates,
        ArGlobalParameters(
            volume_m3=0.01,
            effective_wall_loss_area_m2=0.05,
            absorbed_power_W=200.0,
            gas_pressure_Pa=0.5,
            gas_temperature_K=300.0,
            gas_exchange_frequency_per_s=10.0,
            include_excited_pool=True,
            star_quench_frequency_per_s=1.0e6,
            stepwise_ionization_process_id="test_step",
            elastic_process_id="test_elastic",
            ionization_process_id="test_ion",
            excitation_process_id="test_exc",
        ),
    )


def test_steady_export_mode_a_contract_provenance_and_roundtrip(tmp_path):
    model = reduced_model()
    steady = solve_steady(model)
    state = steady_to_plasma_state(
        model,
        steady,
        mode="A",
        state_id="steady-export-test",
        uncertainty={"electron_density_m3": 1.0e14, "electron_temperature_eV": [[0.01]]},
        applicability={"note": "unit-test applicability"},
        provenance_extra={"run_label": "w4-test"},
    )
    assert state.state_id == "steady-export-test"
    assert state.mode == "A"
    assert np.allclose(state.time_s, [0.0])
    assert state.electron_density_m3.shape == (1, 1)
    assert state.electron_density_m3[0, 0] == pytest.approx(steady.state[0])
    assert set(state.species_ids) == {"Ar", "Ar+"}
    assert state.species_densities_m3["Ar+"][0, 0] == pytest.approx(steady.state[0])  # quasineutral Ar+ = n_e
    assert state.species_densities_m3["Ar"][0, 0] == pytest.approx(steady.state[1])
    assert state.electron_temperature_eV[0, 0] == pytest.approx(steady.electron_temperature_eV)
    assert state.mean_electron_energy_eV[0, 0] == pytest.approx(steady.mean_electron_energy_eV)
    assert state.gas_pressure_Pa[0, 0] == pytest.approx(0.5)
    assert state.gas_temperature_K[0, 0] == pytest.approx(300.0)
    assert state.absorbed_power_W[0, 0] == pytest.approx(200.0)
    assert state.voltage_V is None and state.current_A is None
    assert state.zones[0].id == "chamber"
    assert state.zones[0].volume_m3 == pytest.approx(0.01)
    assert state.zones[0].wall_loss_area_m2 == pytest.approx(0.05)
    assert state.eedf is not None
    assert state.eedf.source == "maxwellian"
    assert state.eedf.mean_energy_eV == pytest.approx(1.5 * steady.electron_temperature_eV, rel=2.0e-3)
    assert set(state.uncertainty) == {"electron_density_m3", "electron_temperature_eV"}
    assert state.uncertainty["electron_density_m3"].shape == (1, 1)

    assert state.applicability["status"] == "synthetic_benchmark"
    assert state.applicability["model"] == "pure_ar_0d_global_model"
    assert state.applicability["rates_dataset_id"] == "ar_synthetic_rate_benchmark_v0.1"
    assert state.applicability["within_rates_validity"] is True
    assert state.applicability["validated_domain"] is None
    assert state.applicability["note"] == "unit-test applicability"

    prov = state.provenance
    assert prov["producer"] == "pvdplasmatwin"
    assert prov["model"] == "pure_ar_0d_global_model"
    assert prov["model_kind"] == "steady"
    assert prov["chemistry"] == "Ar/Ar+/e"
    assert prov["power_input"] == "mode_A_direct_absorbed_power"
    assert prov["run_label"] == "w4-test"
    assert prov["parameters"]["absorbed_power_W"] == pytest.approx(200.0)
    assert prov["rates"]["dataset_id"] == "ar_synthetic_rate_benchmark_v0.1"
    assert prov["rates"]["files"][0]["sha256"] == model.rates.files[0]["sha256"]
    assert prov["solution"]["solver_kind"] == "steady"
    assert prov["solution"]["relative_residual"] == pytest.approx(steady.relative_residual)
    assert prov["solution"]["stable"] is True
    assert prov["assumptions"] and prov["data_sources"]

    manifest = save_plasma_state(state, tmp_path / "steady_state.json")
    loaded = load_plasma_state(manifest)
    loaded.validate()
    assert loaded.state_id == state.state_id
    assert loaded.mode == "A"
    assert np.allclose(loaded.species_densities_m3["Ar+"], state.species_densities_m3["Ar+"])
    assert np.allclose(loaded.eedf.probability_per_eV, state.eedf.probability_per_eV)
    assert loaded.provenance["rates"]["dataset_id"] == "ar_synthetic_rate_benchmark_v0.1"


def test_transient_export_power_step_shapes_and_no_eedf(tmp_path):
    low_model = reduced_model(100.0)
    high_model = reduced_model(400.0)
    initial = solve_steady(low_model)
    times = [0.0, 0.02, 0.05, 0.1, 0.5]
    transient = simulate_transient(high_model, initial.state, times)
    state = transient_to_plasma_state(high_model, transient, state_id="transient-export-test")
    assert state.mode == "A"
    assert state.state_id == "transient-export-test"
    assert state.n_times == len(times) and state.n_zones == 1
    for arr in (
        state.electron_density_m3,
        state.electron_temperature_eV,
        state.mean_electron_energy_eV,
        state.gas_pressure_Pa,
        state.gas_temperature_K,
        state.absorbed_power_W,
        state.species_densities_m3["Ar"],
        state.species_densities_m3["Ar+"],
    ):
        assert arr.shape == (len(times), 1)
    assert state.eedf is None  # one EEDF per schema; transient EEDF not stored
    assert np.allclose(state.time_s, times)
    assert np.allclose(state.electron_temperature_eV[:, 0], transient.electron_temperature_eV)
    assert np.allclose(state.electron_density_m3[:, 0], transient.states[:, 0])
    assert np.allclose(state.species_densities_m3["Ar"][:, 0], transient.states[:, 1])
    assert state.absorbed_power_W[-1, 0] == pytest.approx(400.0)
    assert state.applicability["within_rates_validity"] is True
    assert state.provenance["model_kind"] == "transient"
    assert state.provenance["eedf"] == "not_stored_for_transient"
    sol = state.provenance["solution"]
    assert sol["solver_kind"] == "transient"
    assert sol["max_particle_closure_relative"] == pytest.approx(float(np.max(transient.particle_closure_relative)))
    assert sol["max_energy_closure_relative"] == pytest.approx(float(np.max(transient.energy_closure_relative)))
    assert state.uncertainty == {}

    manifest = save_plasma_state(state, tmp_path / "transient_state.json")
    loaded = load_plasma_state(manifest)
    assert loaded.eedf is None and loaded.n_times == len(times)
    assert loaded.applicability["within_rates_validity"] is True

    # Export without conservation tracking must still work and omit closure provenance keys.
    plain = simulate_transient(high_model, initial.state, times, track_conservation=False)
    plain_state = transient_to_plasma_state(high_model, plain)
    assert "max_energy_closure_relative" not in plain_state.provenance["solution"]
    assert plain_state.provenance["model_kind"] == "transient"


def test_lumped_pool_export_includes_effective_ar_star():
    model = lumped_model()
    steady = solve_steady(model)
    state = steady_to_plasma_state(model, steady)
    assert set(state.species_ids) == {"Ar", "Ar+", "Ar*"}
    assert state.species_densities_m3["Ar*"][0, 0] == pytest.approx(steady.state[2])
    assert state.provenance["chemistry"] == "Ar/Ar+/e + effective_lumped_Ar*"
    assert state.applicability["chemistry"] == "Ar/Ar+/e + effective_lumped_Ar*"
    assert "not a spectroscopic level" in " ".join(state.provenance["assumptions"])
    assert state.eedf is not None


def test_mode_b_dc_electrical_export_and_consistency_errors():
    voltage, current, efficiency = -300.0, 1.0, 0.8
    power = 240.0
    model = reduced_model(power)
    steady = solve_steady(model)
    state = steady_to_plasma_state(
        model,
        steady,
        mode="B",
        voltage_V=voltage,
        current_A=current,
        power_coupling_efficiency=efficiency,
    )
    assert state.mode == "B"
    assert state.voltage_V[0, 0] == pytest.approx(voltage)
    assert state.current_A[0, 0] == pytest.approx(current)
    assert state.absorbed_power_W[0, 0] == pytest.approx(power)
    assert state.provenance["power_input"] == "mode_B_dc_eta_abs_V_I"
    assert state.provenance["power_coupling_efficiency"] == pytest.approx(efficiency)

    transient = simulate_transient(model, steady.state, [0.0, 0.05, 0.2])
    tstate = transient_to_plasma_state(model, transient, mode="B", voltage_V=voltage, current_A=current, power_coupling_efficiency=efficiency)
    assert tstate.voltage_V.shape == (3, 1)
    assert tstate.current_A.shape == (3, 1)
    assert np.allclose(tstate.absorbed_power_W, power)
    assert tstate.mode == "B"

    # Mode B electrical input must match the model's absorbed power.
    mismatched = reduced_model(200.0)
    mismatched_steady = solve_steady(mismatched)
    with pytest.raises(ValueError, match="does not match model absorbed_power_W"):
        steady_to_plasma_state(
            mismatched,
            mismatched_steady,
            mode="B",
            voltage_V=voltage,
            current_A=current,
            power_coupling_efficiency=efficiency,
        )
    with pytest.raises(ValueError, match="requires both voltage_V and current_A"):
        steady_to_plasma_state(model, steady, mode="B", voltage_V=voltage)
    with pytest.raises(ValueError, match="requires both voltage_V and current_A"):
        steady_to_plasma_state(model, steady, mode="B", current_A=current)
    with pytest.raises(ValueError, match="must be provided together"):
        steady_to_plasma_state(model, steady, mode="A", voltage_V=voltage)
    with pytest.raises(ValueError):
        steady_to_plasma_state(model, steady, mode="D")
    with pytest.raises(ValueError, match="non-negative"):
        steady_to_plasma_state(model, steady, mode="B", voltage_V=voltage, current_A=-1.0, power_coupling_efficiency=efficiency)


def test_export_rejects_wrong_types_and_invalid_uncertainty():
    model = reduced_model()
    steady = solve_steady(model)
    with pytest.raises(TypeError):
        steady_to_plasma_state("not model", steady)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        steady_to_plasma_state(model, "not steady")  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        transient_to_plasma_state(model, steady)  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        steady_to_plasma_state(model, steady, uncertainty={"electron_density_m3": [[-1.0]]})
    # Caller may override applicability fields while defaults remain available.
    state = steady_to_plasma_state(model, steady, applicability={"validated_domain": "unit-test-domain"})
    assert state.applicability["validated_domain"] == "unit-test-domain"
    assert state.applicability["status"] == "synthetic_benchmark"
