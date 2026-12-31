"""Phase 10 tests: current closure, power deposition, solver stability, Cu network."""

from __future__ import annotations

import json

import numpy as np
import pytest

from pvdplasmatwin.data import (
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    load_rate_dataset,
)
from pvdplasmatwin.data.cu_network import (
    build_gudmundsson2022_process_payloads,
    cu_excitation_cross_section_2d,
    cu_excitation_cross_section_2p,
    evaluate_rate_fit,
    reduced_energy_loss_per_ionization,
    solve_reduced_cu_level_balance,
    validate_cross_section_formula_rates,
)
from pvdplasmatwin.discharge import (
    HipimsIrmModel,
    HipimsPeriodicSolveError,
    IrmParameters,
    NONPHYSICAL_MIN_ELECTRON_DENSITY_M3,
    build_trapezoidal_pulse_waveform,
    failure_snapshot,
    solve_periodic_hipims,
    solve_periodic_hipims_continuation,
)

ROOT = __import__("pathlib").Path(__file__).resolve().parents[1]
LOCAL_TABLE = ROOT / "data_local" / "sources" / "gudmundsson2022_cu_irm" / "gudmundsson2022_table1.json"
LOCAL_CU_REDUCED = ROOT / "data_local" / "rates" / "ar_metal_cu_gudmundsson2022_reduced.manifest.json"


def _bundled_components():
    return (
        load_bundled_synthetic_dataset(),
        load_bundled_synthetic_metal_dataset(),
        get_bundled_synthetic_target("Al"),
    )


def _waveform(**overrides):
    base = dict(
        period_s=1.0e-3,
        on_voltage_V=-600.0,
        on_current_A=10.0,
        pulse_duration_s=1.0e-4,
        rise_s=1.0e-5,
        fall_s=1.0e-5,
        current_delay_s=1.0e-5,
        n_uniform=31,
    )
    base.update(overrides)
    return build_trapezoidal_pulse_waveform(**base)


def _params(**overrides):
    base = dict(
        volume_ir_m3=0.001,
        volume_bulk_m3=0.009,
        target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05,
    )
    base.update(overrides)
    return IrmParameters(**base)


def test_bohm_limited_current_closure_clips_supply_and_flags_starvation():
    ar, metal, target = _bundled_components()
    wf = _waveform()
    base = HipimsIrmModel(ar, metal, target, _params(), wf)
    limited = HipimsIrmModel(ar, metal, target, _params(current_closure="bohm_limited"), wf)
    y0_imposed = base.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=3.0)
    y0_limited = limited.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=3.0)
    # Pick the mid-pulse time where waveform current is at its peak.
    t_mid = 5.0e-5
    _, terms_imposed = base.rhs_and_balance(t_mid, y0_imposed)
    _, terms_limited = limited.rhs_and_balance(t_mid, y0_limited)
    assert terms_imposed["current_closure"] == "imposed"
    assert terms_imposed["current_limited"] is False
    assert terms_imposed["effective_current_A"] == pytest.approx(terms_imposed["input_current_A"])
    supply = terms_limited["bohm_supply_current_A"]
    assert 0.0 < supply < terms_limited["input_current_A"]
    assert terms_limited["current_limited"] is True
    assert terms_limited["effective_current_A"] == pytest.approx(supply)
    assert terms_limited["current_maintenance_ratio"] == pytest.approx(
        supply / terms_limited["input_current_A"]
    )
    assert terms_limited["target_ion_loss_per_volume_ir"] < terms_imposed["target_ion_loss_per_volume_ir"]
    diag = limited.diagnostics(t_mid, y0_limited)
    assert diag.input_current_A == pytest.approx(terms_limited["input_current_A"])
    assert diag.effective_current_A == pytest.approx(supply)
    assert diag.bohm_supply_current_A == pytest.approx(supply)
    assert diag.current_limited is True
    with pytest.raises(ValueError):
        _params(current_closure="not_a_mode")


def test_power_deposition_two_channel_identities_and_reduction():
    ar, metal, target = _bundled_components()
    wf = _waveform()
    simplified = HipimsIrmModel(ar, metal, target, _params(), wf)
    e_s = simplified.electrical_terms(-600.0, 10.0)
    assert e_s["power_deposition_model"] == "simplified"
    assert e_s["fast_secondary_recapture_power_W"] == 0.0
    assert e_s["fast_secondary_bulk_power_W"] == 0.0
    assert e_s["fast_secondary_ir_power_W"] == pytest.approx(e_s["see_heating_power_W"])
    assert e_s["absorbed_heating_power_W"] <= e_s["electrical_power_W"]

    two = HipimsIrmModel(
        ar,
        metal,
        target,
        _params(
            power_deposition_model="two_channel",
            other_heating_efficiency=0.4,
            fast_secondary_recapture_fraction=0.25,
            fast_secondary_bulk_fraction=0.4,
        ),
        wf,
    )
    e_t = two.electrical_terms(-600.0, 10.0)
    assert e_t["power_deposition_model"] == "two_channel"
    assert e_t["fast_secondary_recapture_power_W"] == pytest.approx(
        0.25 * e_t["see_sheath_external_power_W"]
    )
    assert e_t["fast_secondary_ir_power_W"] + e_t["fast_secondary_bulk_power_W"] == pytest.approx(
        e_t["see_heating_power_W"]
    )
    assert e_t["ir_thermal_heating_power_W"] + e_t["bulk_thermal_heating_power_W"] == pytest.approx(
        e_t["other_heating_power_W"]
    )
    assert e_t["heating_ir_power_W"] == pytest.approx(
        e_t["fast_secondary_ir_power_W"] + e_t["ir_thermal_heating_power_W"]
    )
    assert e_t["heating_bulk_power_W"] == pytest.approx(
        e_t["fast_secondary_bulk_power_W"] + e_t["bulk_thermal_heating_power_W"]
    )
    assert e_t["see_heating_power_W"] + e_t["other_heating_power_W"] == pytest.approx(
        e_t["absorbed_heating_power_W"]
    )
    assert 0.0 <= e_t["absorbed_heating_power_W"] <= e_t["electrical_power_W"]
    assert e_t["see_heating_power_W"] < e_s["see_heating_power_W"]
    with pytest.raises(ValueError):
        _params(power_deposition_model="simplified", fast_secondary_bulk_fraction=0.2)
    with pytest.raises(ValueError):
        _params(power_deposition_model="unknown")


def test_solver_event_detection_and_failure_snapshot():
    ar, metal, target = _bundled_components()
    model = HipimsIrmModel(
        ar,
        metal,
        target,
        _params(current_closure="bohm_limited"),
        _waveform(),
    )
    # Initial density at the non-physical floor triggers the pre-integration event.
    y0 = model.initial_state_guess(electron_density_m3=NONPHYSICAL_MIN_ELECTRON_DENSITY_M3 * 0.5, electron_temperature_eV=3.0)
    with pytest.raises(HipimsPeriodicSolveError) as excinfo:
        solve_periodic_hipims(model, initial_state=y0, outputs_per_period=21, max_periods=2)
    error = excinfo.value
    assert error.event == "electron_density_floor"
    assert error.period_index == 1
    assert error.last_state is not None
    snapshot = failure_snapshot(error)
    assert snapshot["event"] == "electron_density_floor"
    assert snapshot["period_index"] == 1
    assert len(snapshot["last_state"]) == 10


def test_periodic_continuation_reuses_converged_state_and_records_attempts():
    ar, metal, target = _bundled_components()
    waveform = _waveform()

    def factory(current_A: float):
        return HipimsIrmModel(
            ar,
            metal,
            target,
            _params(),
            build_trapezoidal_pulse_waveform(
                period_s=waveform.period_s,
                on_voltage_V=-600.0,
                on_current_A=float(current_A),
                pulse_duration_s=1.0e-4,
                rise_s=1.0e-5,
                fall_s=1.0e-5,
                current_delay_s=1.0e-5,
                n_uniform=31,
            ),
        )

    result = solve_periodic_hipims_continuation(
        factory,
        start=7.0,
        target=10.0,
        initial_step=1.0,
        min_step=0.01,
        solve_kwargs={"outputs_per_period": 21, "max_periods": 40},
    )
    assert result.converged is True
    assert result.reached_parameter == pytest.approx(10.0)
    assert result.last_converged_solution is not None
    assert result.last_converged_state is not None
    assert result.attempts[0].parameter_value == pytest.approx(7.0)
    assert result.attempts[0].converged is True
    assert result.attempts[-1].parameter_value == pytest.approx(10.0)
    assert all(attempt.parameter_value >= 7.0 for attempt in result.attempts)


def _synthetic_table():
    """Minimal fixtures for exercising Cu network code without local restricted data."""
    def fit(prefactor, power, exp_coeff):
        return {"form": "power_exp", "prefactor": prefactor, "power": power, "exp_coeff": exp_coeff}

    reactions = [
        {"process_id": "cu_excitation_2d5_2", "kind": "excitation_lumped", "reaction": "r10", "threshold_eV": 1.39, "energy_loss_eV": 1.39, "reference": "synthetic test", "cold_electron_fit": fit(4.0e-14, -0.67, 2.16)},
        {"process_id": "cu_excitation_2d3_2", "kind": "excitation_lumped", "reaction": "r11", "threshold_eV": 1.64, "energy_loss_eV": 1.64, "reference": "synthetic test", "cold_electron_fit": fit(2.6e-14, -0.64, 2.44)},
        {"process_id": "cu_excitation_2p", "kind": "excitation_lumped", "reaction": "r12", "threshold_eV": 3.8033, "energy_loss_eV": 3.8033, "reference": "synthetic test", "cold_electron_fit": fit(1.9e-13, -0.15, 4.53)},
        {"process_id": "cu_mixing_2d5_to_2d3", "kind": "excitation_lumped", "reaction": "r19", "threshold_eV": 0.25, "energy_loss_eV": 0.25, "reference": "synthetic test", "cold_electron_fit": fit(1.17e-13, 0.0, 0.24)},
        {"process_id": "cu_ionization", "kind": "ionization", "reaction": "r20", "threshold_eV": 7.726, "energy_loss_eV": 7.726, "reference": "synthetic test", "cold_electron_fit": fit(3.9e-14, 0.48, 7.13)},
        {"process_id": "cu_stepwise_ionization_2d5", "kind": "stepwise_ionization", "reaction": "r21", "threshold_eV": 6.34, "energy_loss_eV": 6.34, "reference": "synthetic test", "cold_electron_fit": fit(3.29e-14, 0.53, 5.75)},
        {"process_id": "cu_stepwise_ionization_2d3", "kind": "stepwise_ionization", "reaction": "r22", "threshold_eV": 6.04, "energy_loss_eV": 6.04, "reference": "synthetic test", "cold_electron_fit": fit(3.19e-14, 0.54, 5.50)},
        {"process_id": "cu_stepwise_ionization_2p", "kind": "stepwise_ionization", "reaction": "r23", "threshold_eV": 3.94, "energy_loss_eV": 3.94, "reference": "synthetic test", "cold_electron_fit": fit(2.36e-14, 0.62, 3.42)},
        {"process_id": "cu_deexcitation_2d5_ground", "kind": "deexcitation", "reaction": "r17", "threshold_eV": 0.0, "energy_loss_eV": -1.39, "reference": "synthetic test", "cold_electron_fit": fit(1.36e-14, -0.52, 0.77)},
        {"process_id": "cu_deexcitation_2d3_ground", "kind": "deexcitation", "reaction": "r18", "threshold_eV": 0.0, "energy_loss_eV": -1.64, "reference": "synthetic test", "cold_electron_fit": fit(1.31e-14, -0.65, 0.80)},
        {"process_id": "cu_deexcitation_2p_ground", "kind": "deexcitation", "reaction": "r13", "threshold_eV": 0.0, "energy_loss_eV": -3.8, "reference": "synthetic test", "cold_electron_fit": fit(1.27e-13, -0.15, 0.74)},
        {"process_id": "cu_deexcitation_2p_to_2d5", "kind": "deexcitation", "reaction": "r14", "threshold_eV": 0.0, "energy_loss_eV": -2.4, "reference": "synthetic test", "cold_electron_fit": {"form": "einstein_A", "value": 2.0e6}},
        {"process_id": "cu_deexcitation_2p_to_2d3", "kind": "deexcitation", "reaction": "r15", "threshold_eV": 0.0, "energy_loss_eV": -2.4, "reference": "synthetic test", "cold_electron_fit": {"form": "einstein_A", "value": 1.65e6}},
        {"process_id": "cu_deexcitation_2p_to_ground_rad", "kind": "deexcitation", "reaction": "r16", "threshold_eV": 0.0, "energy_loss_eV": -3.8, "reference": "synthetic test", "cold_electron_fit": {"form": "einstein_A", "value": 1.39e8}},
    ]
    return {
        "schema": "synthetic_test",
        "source": "synthetic unit-test fixture",
        "doi": "n/a",
        "fit_ranges_eV": {"cold_electrons": [1.0, 7.0], "hot_electrons": [200.0, 1000.0]},
        "reactions": reactions,
        "heavy_particle_processes": [],
        "cross_section_formulas": {},
    }


def test_cu_network_functional_paths_without_restricted_data():
    te = 3.0
    assert evaluate_rate_fit({"form": "linear", "a": 1.0, "b": 2.0}, te) == pytest.approx(7.0)
    assert evaluate_rate_fit({"form": "quadratic", "a": 1.0, "b": 2.0, "c": 3.0}, te) == pytest.approx(34.0)
    assert evaluate_rate_fit({"form": "einstein_A", "value": 2.0e6}, te) == pytest.approx(2.0e6)
    energy = np.linspace(0.1, 100.0, 2000)
    sigma_2d = cu_excitation_cross_section_2d(energy, threshold_eV=1.39, beta=1.0, gamma=0.5, b_j=0.26)
    assert sigma_2d[energy <= 1.39].max(initial=0.0) == 0.0
    assert sigma_2d.max() > 1.0e-21
    sigma_2p = cu_excitation_cross_section_2p(energy)
    assert sigma_2p.max() > 1.0e-21
    table = _synthetic_table()
    payloads, meta = build_gudmundsson2022_process_payloads(table, np.geomspace(0.5, 8.0, 21))
    ids = {payload["process_id"] for payload in payloads}
    assert {"cu_excitation_lumped", "cu_ionization", "cu_stepwise_ionization_lumped"} <= ids
    lumped = [payload for payload in payloads if payload["process_id"] == "cu_excitation_lumped"][0]
    assert all(loss > 1.39 for loss in lumped["maxwellian_energy_loss_eV"])
    assert meta["source"] == "synthetic unit-test fixture"
    result = solve_reduced_cu_level_balance(
        table, electron_temperature_eV=3.0, electron_density_m3=1.0e18
    )
    assert result["metastable_2D5_2_ground_ratio"] > 0.0
    assert result["electron_energy_loss_per_electron_impact_ionization_eV"] > 7.726
    assert result["negative_population_flag"] is False
    loss = reduced_energy_loss_per_ionization(table, 3.0)
    assert loss["epsilon_c_reduced_eV"] > 7.726


def test_local_cu_network_dataset_and_formula_validation_when_present():
    manifest_path = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_al_cu_literature_hipims_benchmarks_v0.3.json"
    assert manifest_path.is_file()
    if not LOCAL_TABLE.is_file() or not LOCAL_CU_REDUCED.is_file():
        pytest.skip("Phase 10 local Cu network data not generated in this environment")
    table = json.loads(LOCAL_TABLE.read_text(encoding="utf-8"))
    check = validate_cross_section_formula_rates(table)
    rows_2ev = [row for row in check["rows"] if row["Te_eV"] >= 2.0]
    assert max(max(row["relative_difference_2D5"], row["relative_difference_2D3"]) for row in rows_2ev) < 0.01
    dataset = load_rate_dataset(LOCAL_CU_REDUCED, allow_restricted_local=True)
    assert dataset.source_class == "literature"
    assert dataset.redistributable is False
    for process_id in (
        "cu_excitation_lumped",
        "cu_ionization",
        "cu_excitation_2d5_2",
        "cu_excitation_2d3_2",
        "cu_excitation_2p",
        "cu_stepwise_ionization_2d5",
        "cu_stepwise_ionization_2d3",
        "cu_stepwise_ionization_2p",
    ):
        assert process_id in dataset.processes
    rates = dataset.maxwellian_rate_coefficients(3.0, n_points=500)
    assert rates["cu_ionization"] == pytest.approx(6.15e-15, rel=0.02)
    assert rates["cu_excitation_lumped"] == pytest.approx(5.11e-14, rel=0.02)
    loss = reduced_energy_loss_per_ionization(table, 3.0)
    assert 30.0 < loss["epsilon_c_reduced_eV"] < 40.0
    qss = solve_reduced_cu_level_balance(
        table,
        electron_temperature_eV=3.0,
        electron_density_m3=1.0e18,
        ar_plus_density_m3=1.0e17,
        ar_star_density_m3=1.0e16,
    )
    assert qss["metastable_2D5_2_ground_ratio"] > 0.1
    assert qss["negative_population_flag"] is False
