"""Phase 12 WP0/WP1 regression tests: units, conservation, ratio protocol, collision models."""

from __future__ import annotations

import copy
import json
from pathlib import Path

import numpy as np
import pytest

from pvdplasmatwin.constants import ELEMENTARY_CHARGE_C
from pvdplasmatwin.data.collision_models import (
    theoretical_elastic_model_metadata,
    theoretical_elastic_momentum_transfer_cross_section,
)
from pvdplasmatwin.data.cu_kinetics import (
    audit_cu_energy_loss_fig1,
    simulate_resolved_cu_kinetics_periodic,
)
from pvdplasmatwin.data.cu_network import evaluate_rate_fit, solve_reduced_cu_level_balance
from pvdplasmatwin.data.literature_validation import (
    derive_cu_plus_over_ar_plus_ratio,
    score_same_time,
    validate_protocol_consistency,
)

ROOT = Path(__file__).resolve().parents[1]
V05 = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_al_cu_literature_hipims_benchmarks_v0.5.json"


def _fit(value: float):
    return {"form": "constant", "value": float(value)}


def _zero_table():
    pids = [
        "cu_excitation_2d5_2",
        "cu_excitation_2d3_2",
        "cu_excitation_2p",
        "cu_mixing_2d5_to_2d3",
        "cu_ionization",
        "cu_stepwise_ionization_2d5",
        "cu_stepwise_ionization_2d3",
        "cu_stepwise_ionization_2p",
        "cu_deexcitation_2p_ground",
        "cu_deexcitation_2d5_ground",
        "cu_deexcitation_2d3_ground",
    ]
    reactions = [{"process_id": pid, "cold_electron_fit": _fit(0.0)} for pid in pids]
    reactions += [
        {"process_id": "cu_deexcitation_2p_to_ground_rad", "cold_electron_fit": {"form": "einstein_A", "value": 0.0}},
        {"process_id": "cu_deexcitation_2p_to_2d5", "cold_electron_fit": {"form": "einstein_A", "value": 0.0}},
        {"process_id": "cu_deexcitation_2p_to_2d3", "cold_electron_fit": {"form": "einstein_A", "value": 0.0}},
    ]
    return {
        "reactions": reactions,
        "heavy_particle_processes": [],
        "cross_section_formulas": {},
    }


def test_zero_reaction_preserves_fractions_and_total_cu_with_varying_ground_density():
    table = _zero_table()
    times = np.linspace(0.0, 1.0e-4, 41)
    te = np.full_like(times, 3.0)
    ne = np.full_like(times, 1.0e19)
    total = np.linspace(1.0e18, 3.0e18, times.size)
    initial = [0.45, 0.2, 0.15, 0.1, 0.1]
    result = simulate_resolved_cu_kinetics_periodic(
        table,
        times_s=times,
        electron_temperature_eV=te,
        electron_density_m3=ne,
        total_cu_density_m3=total,
        initial_fractions=initial,
    )
    assert result["converged"] is True
    assert np.allclose(result["fraction_sum"], 1.0, atol=1e-12)
    assert result["max_population_conservation_error"] < 1e-12
    for idx, key in enumerate(
        ("fraction_2S_ground", "fraction_2D5_2", "fraction_2D3_2", "fraction_2P", "fraction_Cu_plus")
    ):
        assert np.allclose(result[key], initial[idx], atol=1e-12)
    total_abs = (
        result["n_ground_2S_m3"]
        + result["n_2D5_2_m3"]
        + result["n_2D3_2_m3"]
        + result["n_2P_m3"]
        + result["n_Cu_plus_m3"]
    )
    assert np.allclose(total_abs, total, rtol=1e-12)
    # Ground population changes with total density, not held fixed.
    assert result["n_ground_2S_m3"][0] != pytest.approx(result["n_ground_2S_m3"][-1])


def test_known_energy_loss_power_units():
    table = _zero_table()
    by_id = {r["process_id"]: r for r in table["reactions"]}
    by_id["cu_ionization"]["cold_electron_fit"] = _fit(1.0e-15)
    times = np.linspace(0.0, 2.0e-5, 21)
    te = np.full_like(times, 3.0)
    ne = np.full_like(times, 2.0e19)
    total = np.full_like(times, 1.0e18)
    result = simulate_resolved_cu_kinetics_periodic(
        table,
        times_s=times,
        electron_temperature_eV=te,
        electron_density_m3=ne,
        total_cu_density_m3=total,
        max_periods=2,
    )
    # Ground ionization threshold is 7.726 eV; one ionization per ground atom.
    assert np.allclose(result["electron_energy_loss_per_ionization_eV"], 7.726, rtol=1e-6)
    expected_W_m3 = (
        ELEMENTARY_CHARGE_C
        * ne[0]
        * total[0]
        * (result["fraction_2S_ground"][0] * 1.0e-15)
        * 7.726
    )
    assert result["electron_energy_loss_rate_W_m3"][0] == pytest.approx(expected_W_m3, rel=1e-6)
    # Legacy alias must be SI-converted (multiply by e), not bare eV/(m3 s).
    assert result["electron_energy_loss_rate_per_ground_W"][0] > 1.0e-19


def test_nonzero_ground_depletion_conserves_cu_population():
    table = _zero_table()
    by_id = {r["process_id"]: r for r in table["reactions"]}
    by_id["cu_excitation_2d5_2"]["cold_electron_fit"] = _fit(2.0e-13)
    by_id["cu_excitation_2d3_2"]["cold_electron_fit"] = _fit(1.0e-13)
    by_id["cu_ionization"]["cold_electron_fit"] = _fit(2.0e-14)
    by_id["cu_deexcitation_2d5_ground"]["cold_electron_fit"] = _fit(1.0e-13)
    times = np.linspace(0.0, 5.0e-5, 41)
    te = np.full_like(times, 3.0)
    ne = np.full_like(times, 5.0e19)
    total = np.full_like(times, 2.0e19)
    result = simulate_resolved_cu_kinetics_periodic(
        table, times_s=times, electron_temperature_eV=te, electron_density_m3=ne,
        total_cu_density_m3=total, max_periods=5, relative_tolerance=1e-6,
    )
    assert result["max_population_conservation_error"] < 1e-9
    assert np.allclose(result["fraction_sum"], 1.0, atol=1e-12)
    assert 0.0 < result["fraction_2D5_2"].max() < 1.0
    assert result["fraction_2S_ground"].min() < 1.0
    assert result["fractions_physical_bounds"] is True


def test_qss_neutral_population_normalization():
    table = _zero_table()
    by_id = {r["process_id"]: r for r in table["reactions"]}
    # Make a regime with large metastable population ratio.
    by_id["cu_excitation_2d5_2"]["cold_electron_fit"] = {"form": "power_exp", "prefactor": 4.0e-14, "power": -0.6702, "exp_coeff": 2.162}
    by_id["cu_excitation_2d3_2"]["cold_electron_fit"] = {"form": "power_exp", "prefactor": 2.6e-14, "power": -0.6436, "exp_coeff": 2.4424}
    by_id["cu_excitation_2p"]["cold_electron_fit"] = {"form": "power_exp", "prefactor": 1.9e-13, "power": -0.1462, "exp_coeff": 4.5264}
    by_id["cu_mixing_2d5_to_2d3"]["cold_electron_fit"] = {"form": "power_exp", "prefactor": 1.17e-13, "power": 0.0075, "exp_coeff": 0.2355}
    by_id["cu_ionization"]["cold_electron_fit"] = {"form": "power_exp", "prefactor": 3.9e-14, "power": 0.484, "exp_coeff": 7.1344}
    for pid, pref, power, exp in [
        ("cu_deexcitation_2d5_ground", 1.359e-14, -0.523, 0.772),
        ("cu_deexcitation_2d3_ground", 1.3077e-14, -0.6536, 0.8),
        ("cu_deexcitation_2p_ground", 1.271e-13, -0.1462, 0.7364),
    ]:
        by_id[pid]["cold_electron_fit"] = {"form": "power_exp", "prefactor": pref, "power": power, "exp_coeff": exp}
    for pid, val in [("cu_deexcitation_2p_to_2d5", 2e6), ("cu_deexcitation_2p_to_2d3", 1.65e6), ("cu_deexcitation_2p_to_ground_rad", 1.39e8)]:
        by_id[pid]["cold_electron_fit"] = {"form": "einstein_A", "value": val}
    result = solve_reduced_cu_level_balance(table, electron_temperature_eV=2.0, electron_density_m3=1.0e18)
    frac = result["excited_state_fractions_of_cu_neutrals"]
    total = result["ground_state_fraction_of_cu_neutrals"] + sum(frac.values())
    assert total == pytest.approx(1.0, rel=1e-12)
    assert 0.0 < result["ground_state_fraction_of_cu_neutrals"] < 1.0


def test_ratio_protocol_consistency_and_invalid_input_rejection():
    manifest = json.loads(V05.read_text(encoding="utf-8"))
    validate_protocol_consistency(manifest["comparison_protocol"], manifest["cases"])
    cu_case = next(c for c in manifest["cases"] if c["case_id"] == "cu_gudmundsson2022_case1")
    required = manifest["comparison_protocol"]["required_observables_by_case"]["cu_gudmundsson2022_case1"]
    assert "Cu_plus_over_Ar_plus_ratio" in required

    good = {
        "time_s": 40.0e-6,
        "electron_temperature_eV": 4.3,
        "electron_density_m3": 1.1e19,
        "metal_ion_fraction": 0.91,
        "ar_plus_density_m3": 1.1e18,
        "argon_depletion_fraction": 0.25,
    }
    result = score_same_time(cu_case, good, manifest["comparison_protocol"])
    assert result["literature_status"] == "PASS"
    assert result["completion_alone_pass"] is False
    assert result["time_match"] is True
    assert result["observables"]["Cu_plus_over_Ar_plus_ratio"]["derived"] is True
    assert result["observables"]["Cu_plus_over_Ar_plus_ratio"]["inside_window"] is True

    # Outside ratio window must fail even when all direct observables pass.
    bad_ratio = dict(good, ar_plus_density_m3=0.05e18)  # ratio ~200
    r2 = score_same_time(cu_case, bad_ratio, manifest["comparison_protocol"])
    assert r2["literature_status"] == "NOT_MATCHED"
    assert "Cu_plus_over_Ar_plus_ratio" in r2["failed_observables"]

    # Wrong comparison time must fail even with good observable values.
    wrong_time = dict(good, time_s=39.0e-6)
    r_time = score_same_time(cu_case, wrong_time, manifest["comparison_protocol"])
    assert r_time["literature_status"] == "NOT_MATCHED"
    assert r_time["time_match"] is False
    assert "comparison_time" in r_time["failure_reasons"]

    # Non-physical / conflicting inputs must not silently pass.
    invalid_zero = dict(good, ar_plus_density_m3=0.0)
    assert derive_cu_plus_over_ar_plus_ratio(invalid_zero)["valid"] is False
    r3 = score_same_time(cu_case, invalid_zero, manifest["comparison_protocol"])
    assert r3["literature_status"] == "NOT_MATCHED"
    conflict = dict(good, cu_plus_density_m3=0.2 * good["metal_ion_fraction"] * good["electron_density_m3"])
    r4 = score_same_time(cu_case, conflict, manifest["comparison_protocol"])
    assert r4["literature_status"] == "NOT_MATCHED"
    assert "Cu_plus_over_Ar_plus_ratio" in r4["failed_observables"]
    nan_sample = dict(good, electron_density_m3=float("nan"))
    r5 = score_same_time(cu_case, nan_sample, manifest["comparison_protocol"])
    assert r5["literature_status"] == "NOT_MATCHED"

    broken_protocol = copy.deepcopy(manifest["comparison_protocol"])
    broken_protocol["required_observables_by_case"]["cu_gudmundsson2022_case1"].append("missing_observable")
    with pytest.raises(ValueError):
        validate_protocol_consistency(broken_protocol, manifest["cases"])


def test_theoretical_elastic_model_is_labeled_and_bounded():
    meta = theoretical_elastic_model_metadata("Cu")
    assert meta["source_class"] == "theoretical"
    assert "not evaluated" in meta["scope_note"].lower() or "not evaluated data" in meta["scope_note"].lower()
    energy = np.array([0.0, 0.5, 1.0, 5.0, 20.0, 100.0])
    sigma_cu = theoretical_elastic_momentum_transfer_cross_section("Cu", energy)
    sigma_al = theoretical_elastic_momentum_transfer_cross_section("Al", energy)
    assert np.all(np.isfinite(sigma_cu)) and np.all(sigma_cu > 0.0)
    assert np.all(np.isfinite(sigma_al)) and np.all(sigma_al > 0.0)
    assert sigma_cu[-1] < sigma_cu[2]
    assert sigma_cu[2] > sigma_al[2]
    with pytest.raises(ValueError):
        theoretical_elastic_momentum_transfer_cross_section("Xe", energy)
    with pytest.raises(ValueError):
        theoretical_elastic_momentum_transfer_cross_section("Cu", np.array([-1.0]))


@pytest.mark.skipif(
    not (ROOT / "data_local" / "sources" / "gudmundsson2022_cu_irm" / "gudmundsson2022_table1.json").exists(),
    reason="local Gudmundsson Table 1 absent",
)
def test_fig1_energy_loss_audit_reports_residuals_without_fitting():
    table = json.loads(
        (ROOT / "data_local" / "sources" / "gudmundsson2022_cu_irm" / "gudmundsson2022_table1.json").read_text(
            encoding="utf-8"
        )
    )
    audit = audit_cu_energy_loss_fig1(table)
    assert audit["no_fitting_performed"] is True
    assert len(audit["rows"]) == 4
    assert [row["Te_eV"] for row in audit["rows"]] == [1.0, 2.0, 3.0, 5.0]
    assert [row["fig1_reference_approx_eV"] for row in audit["rows"]] == [670.0, 87.0, 48.0, 30.0]
    for row in audit["rows"]:
        assert row["k_ground_ionization_m3_s"] > 0.0
        assert row["computed_epsilon_c_eV"] > row["ionization_threshold_eV"]
        # Current available channels underestimate Fig.1 because higher Cu
        # excited-level cross sections and Shorifuddoza elastic data are absent.
        assert row["relative_residual"] < 0.0
        assert row["relative_residual"] > -0.5
    assert any("higher excited" in note for note in audit["error_sources"])
    assert any("Shorifuddoza" in note for note in audit["error_sources"])


def test_predicted_current_identity_and_flux_weighted_target_split():
    from pvdplasmatwin.data import get_bundled_synthetic_target, load_bundled_synthetic_dataset, load_bundled_synthetic_metal_dataset
    from pvdplasmatwin.discharge import HipimsIrmModel, IrmParameters, build_trapezoidal_pulse_waveform

    ar = load_bundled_synthetic_dataset()
    metal = load_bundled_synthetic_metal_dataset()
    target = get_bundled_synthetic_target("Al")
    wf = build_trapezoidal_pulse_waveform(
        period_s=1.0e-3, on_voltage_V=-600.0, on_current_A=10.0,
        pulse_duration_s=1.0e-4, rise_s=1.0e-5, fall_s=1.0e-5,
        current_delay_s=1.0e-5, n_uniform=31,
    )
    params = IrmParameters(
        volume_ir_m3=0.001, volume_bulk_m3=0.009, target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05, current_closure="predicted",
        include_theoretical_metal_elastic=True,
    )
    model = HipimsIrmModel(ar, metal, target, params, wf)
    y = model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=3.0)
    y[1] = 8.0e17
    y[3] = 2.0e17
    vals = model._unpack(y)
    terms = model._evaluate(2.5e-5, *vals)
    assert terms["effective_current_A"] == pytest.approx(terms["bohm_supply_current_A"], rel=1e-12)
    assert terms["current_limited"] is False
    assert terms["electrical"]["predicted_current_mode"] is True
    te = terms["te_ir"]
    u_ar = model._bohm_ar * np.sqrt(te)
    u_m = model._bohm_metal * np.sqrt(te)
    expected = (2.0e17 * u_m) / (8.0e17 * u_ar + 2.0e17 * u_m)
    assert terms["target_metal_ion_flux_fraction"] == pytest.approx(expected, rel=1e-9)
    assert abs(terms["target_metal_ion_flux_fraction"] - 0.2) > 1e-4
    assert terms["target_loss_ar"] + terms["target_loss_m"] == pytest.approx(
        terms["target_ion_loss_per_volume_ir"], rel=1e-12, abs=1e-6
    )
    assert terms["metal_elastic_loss_ir_W_m3"] >= 0.0


@pytest.mark.skipif(
    not (
        (ROOT / "data_local" / "rates" / "ar_nifs_ieej_20261224.manifest.json").exists()
        and (ROOT / "data_local" / "rates" / "ar_metal_cu_gudmundsson2022_reduced.manifest.json").exists()
        and (ROOT / "data_local" / "sources" / "gudmundsson2022_cu_irm" / "gudmundsson2022_case1_fig2a_waveform.json").exists()
    ),
    reason="local Phase 12 datasets absent",
)
def test_resolved_cu_irm_evaluation_and_diagnostics_include_excited_levels():
    import json
    from pvdplasmatwin.data import load_rate_dataset
    from pvdplasmatwin.data.metal_targets import load_target_manifest
    from pvdplasmatwin.discharge import HipimsIrmModel, IrmParameters, HipimsWaveform

    ar = load_rate_dataset(ROOT / "data_local" / "rates" / "ar_nifs_ieej_20261224.manifest.json", allow_restricted_local=True)
    cu = load_rate_dataset(ROOT / "data_local" / "rates" / "ar_metal_cu_gudmundsson2022_reduced.manifest.json", allow_restricted_local=True)
    target = load_target_manifest(
        ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_cu_buschhaus2022_see_target_v0.1.json"
    )["Cu"]
    d = json.loads((ROOT / "data_local" / "sources" / "gudmundsson2022_cu_irm" / "gudmundsson2022_case1_fig2a_waveform.json").read_text())
    period = 1.0 / 560.0
    t_us = 0.5e-6 + np.asarray(d["time_us"], dtype=float) * 1e-6
    mask = t_us < period - 1e-6
    times = np.concatenate([[0.0], t_us[mask], [period - 1e-6, period]])
    current = np.concatenate([[0.0], np.asarray(d["current_A"], dtype=float)[mask], [0.0, 0.0]])
    voltage = np.concatenate([[0.0], np.asarray(d["voltage_V"], dtype=float)[mask], [0.0, 0.0]])
    wf = HipimsWaveform(time_s=times, voltage_V=voltage, current_A=current)
    params = IrmParameters(
        volume_ir_m3=3.200884e-5, volume_bulk_m3=0.01, target_area_m2=0.001963495,
        effective_wall_loss_area_bulk_m2=0.01, gas_pressure_Pa=0.5,
        target_edge_to_center_ratio=1.0, other_heating_efficiency=0.1,
        current_closure="bohm_limited", metal_level_model="resolved_cu",
        include_theoretical_metal_elastic=True, rate_table_te_min_eV=0.01,
    )
    model = HipimsIrmModel(ar, cu, target, params, wf)
    assert model.state_size == 14
    y = model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
    y[10] = 1.0e17
    y[11] = 5.0e16
    diag = model.diagnostics(40.0e-6, y)
    assert diag.cu_2d5_density_ir_m3 == pytest.approx(1.0e17)
    assert diag.cu_2d3_density_ir_m3 == pytest.approx(5.0e16)
    assert diag.cu_2p_density_ir_m3 >= 0.0
    assert diag.target_metal_ion_flux_fraction >= 0.0
    terms_f = model.rhs_and_balance(40.0e-6, y)[1]
    assert terms_f["metal_energy_loss_ir_W_m3"] >= 0.0
    # Global metal inventory includes resolved metastables.
    totals = model.global_totals(y)
    assert totals.shape == (4,)
    assert totals[2] > 0.0


def test_malformed_explicit_ratio_fields_do_not_crash():
    good = {
        "electron_density_m3": 1.0e19,
        "metal_ion_fraction": 0.9,
        "ar_plus_density_m3": 1.0e18,
    }
    for bad_value in ("not-a-number", None, [1.0]):
        for key in ("cu_plus_density_m3", "metal_ion_density_m3"):
            sample = dict(good)
            sample[key] = bad_value
            derived = derive_cu_plus_over_ar_plus_ratio(sample)
            assert derived["valid"] is False
            assert "non-numeric" in derived["reason"]


@pytest.mark.skipif(
    not (
        (ROOT / "data_local" / "rates" / "ar_nifs_ieej_20261224.manifest.json").exists()
        and (ROOT / "data_local" / "rates" / "ar_metal_cu_gudmundsson2022_reduced.manifest.json").exists()
        and (ROOT / "data_local" / "sources" / "gudmundsson2022_cu_irm" / "gudmundsson2022_case1_fig2a_waveform.json").exists()
    ),
    reason="local Phase 12 datasets absent",
)
def test_resolved_irm_metal_balance_and_export_preserve_levels():
    import json
    import pandas as pd
    from dataclasses import fields
    from pvdplasmatwin.data import load_rate_dataset
    from pvdplasmatwin.data.metal_targets import load_target_manifest
    from pvdplasmatwin.discharge import (
        HipimsIrmModel, HipimsPeriodicSolution, IrmParameters, HipimsWaveform,
    )
    from pvdplasmatwin.discharge.irm_solver import HipimsPeriodicSolveError, failure_snapshot
    from pvdplasmatwin.export import hipims_periodic_to_plasma_state

    ar = load_rate_dataset(ROOT / "data_local" / "rates" / "ar_nifs_ieej_20261224.manifest.json", allow_restricted_local=True)
    cu = load_rate_dataset(ROOT / "data_local" / "rates" / "ar_metal_cu_gudmundsson2022_reduced.manifest.json", allow_restricted_local=True)
    target = load_target_manifest(
        ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_cu_buschhaus2022_see_target_v0.1.json"
    )["Cu"]
    d = json.loads((ROOT / "data_local" / "sources" / "gudmundsson2022_cu_irm" / "gudmundsson2022_case1_fig2a_waveform.json").read_text())
    period = 1.0 / 560.0
    t_us = 0.5e-6 + np.asarray(d["time_us"], dtype=float) * 1e-6
    mask = t_us < period - 1e-6
    times = np.concatenate([[0.0], t_us[mask], [period - 1e-6, period]])
    current = np.concatenate([[0.0], np.asarray(d["current_A"], dtype=float)[mask], [0.0, 0.0]])
    voltage = np.concatenate([[0.0], np.asarray(d["voltage_V"], dtype=float)[mask], [0.0, 0.0]])
    wf = HipimsWaveform(time_s=times, voltage_V=voltage, current_A=current)
    params = IrmParameters(
        volume_ir_m3=3.200884e-5, volume_bulk_m3=0.01, target_area_m2=0.001963495,
        effective_wall_loss_area_bulk_m2=0.01, gas_pressure_Pa=0.5,
        target_edge_to_center_ratio=1.0, other_heating_efficiency=0.1,
        current_closure="bohm_limited", metal_level_model="resolved_cu",
        include_theoretical_metal_elastic=True, rate_table_te_min_eV=0.01,
    )
    model = HipimsIrmModel(ar, cu, target, params, wf)
    assert model._cu_deexcitation_fits, "expected published Table 1 deexcitation fits in local metadata"
    y0 = model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
    y0[10], y0[11], y0[12], y0[13] = 1.0e17, 5.0e16, 1.0e16, 5.0e15
    y1 = y0.copy()
    y1[4] *= 1.02
    diag = model.diagnostics(40.0e-6, y0)
    metal_inventory = model.global_totals(y0)[2]
    assert abs(diag.metal_nuclei_balance_residual_global_s) < 1.0e-8 * max(metal_inventory * 1.0e3, 1.0)
    assert diag.electron_particle_balance_residual_global_s == pytest.approx(0.0, abs=1e-6)
    # failure snapshot / zone_array support 14-state layout
    err = HipimsPeriodicSolveError("resolved failure", last_state=y0)
    snap = failure_snapshot(err)
    assert len(snap["state_names"]) == 14
    states = np.vstack([y0, y1])
    rows = [
        {k: v for k, v in model.diagnostics(float(tt), yy).to_dict().items() if not isinstance(v, dict)}
        for tt, yy in zip([0.0, 40.0e-6], states)
    ]
    frame = pd.DataFrame(rows)
    kwargs = {}
    for field in fields(HipimsPeriodicSolution):
        name = field.name
        if name == "waveform":
            kwargs[name] = wf
        elif name == "period_s":
            kwargs[name] = period
        elif name == "time_s":
            kwargs[name] = np.array([0.0, 40.0e-6])
        elif name == "states":
            kwargs[name] = states
        elif name == "state_names":
            kwargs[name] = model.state_names
        elif name == "zone_ids":
            kwargs[name] = model.zone_ids
        elif name == "diagnostics":
            kwargs[name] = frame
        elif name == "cumulative_time_series":
            kwargs[name] = np.zeros((2, 7))
        elif name == "cumulative_names":
            kwargs[name] = ("c1","c2","c3","c4","c5","c6","c7")
        elif name == "period_summaries":
            kwargs[name] = pd.DataFrame()
        elif name == "period_metrics":
            kwargs[name] = {}
        elif name == "summary":
            kwargs[name] = {}
        elif name == "initial_state":
            kwargs[name] = y0
        elif name == "final_state":
            kwargs[name] = y1
        elif name == "converged":
            kwargs[name] = True
        elif name == "n_periods":
            kwargs[name] = 1
        elif name in ("periodic_tolerance", "closure_tolerance", "rtol", "final_rtol", "wall_time_s"):
            kwargs[name] = 1.0e-6
        elif name in ("method", "message"):
            kwargs[name] = "test"
        elif name in ("total_nfev", "final_nfev"):
            kwargs[name] = 1
        elif name == "dense_solution":
            kwargs[name] = None
    sol = HipimsPeriodicSolution(**kwargs)
    state = hipims_periodic_to_plasma_state(model, sol, mode="B", state_id="resolved-export-test")
    state.validate()
    cu_ground = state.species_densities_m3["Cu"]
    ground = np.column_stack([states[:, 2], states[:, 7]])
    # PlasmaState v0.1 canonical Cu means ground-state Cu; total neutral and
    # resolved levels are retained in provenance time series.
    np.testing.assert_allclose(cu_ground, ground, rtol=1e-12, atol=1e-6)
    series = state.provenance["resolved_metal_levels"]["time_series"]
    assert np.asarray(series["Cu_2D5_2_m3"]).shape == (2, 2)
    assert np.asarray(series["Cu_2P_m3"]).shape == (2, 2)
    total_neutral = np.asarray(series["Cu_total_neutral_m3"])
    assert total_neutral.shape == (2, 2)
    assert np.all(total_neutral >= ground)
    assert state.provenance["resolved_metal_levels"]["enabled"] is True
    elec = state.provenance["electrical_export_semantics"]
    assert len(elec["input_waveform_current_A_time_series"]) == 2
    assert len(elec["effective_current_A_time_series"]) == 2
    assert np.allclose(state.current_A[:, 0], elec["effective_current_A_time_series"])


@pytest.mark.skipif(
    not (
        (ROOT / "data_local" / "sources" / "gudmundsson2022_cu_irm" / "gudmundsson2022_table1.json").exists()
        and (ROOT / "data_local" / "rates" / "ar_metal_cu_real_20261231.manifest.json").exists()
    ),
    reason="local Phase 12 low-Te datasets absent",
)
def test_low_te_cross_section_extension_helpers_and_scope_metadata():
    import json
    from pvdplasmatwin.data import load_rate_dataset
    from pvdplasmatwin.data.cu_kinetics import (
        cu_excitation_formula_rates,
        low_te_mixing_rate_from_step_model,
        threshold_scaled_ionization_rate,
    )
    from pvdplasmatwin.workflows import DeviceConfig, _device_irm_parameters

    table = json.loads(
        (ROOT / "data_local" / "sources" / "gudmundsson2022_cu_irm" / "gudmundsson2022_table1.json").read_text()
    )
    cu_real = load_rate_dataset(ROOT / "data_local" / "rates" / "ar_metal_cu_real_20261231.manifest.json", allow_restricted_local=True)
    exc = cu_excitation_formula_rates(table["cross_section_formulas"], 0.3)
    assert exc["k01"] > 0.0 and exc["k02"] > 0.0 and exc["k03"] > 0.0
    assert exc["effective_loss_eV"] >= 1.39
    mix = low_te_mixing_rate_from_step_model(
        evaluate_rate_fit(next(r for r in table["reactions"] if r["process_id"] == "cu_mixing_2d5_to_2d3")["cold_electron_fit"], 1.0),
        0.3,
    )
    assert mix > 0.0
    iz = threshold_scaled_ionization_rate(cu_real.process("cu_ionization"), 0.3, 6.34)
    assert iz > 0.0

    cfg = DeviceConfig(
        current_closure="bohm_limited", metal_level_model="resolved_cu",
        include_theoretical_metal_elastic=True,
        low_te_collision_model="cross_section_extension", low_te_extension_floor_eV=0.01,
    )
    rt = DeviceConfig.from_dict(cfg.to_dict())
    mapped = _device_irm_parameters(cfg, {})
    assert rt.low_te_collision_model == "cross_section_extension"
    assert mapped.low_te_collision_model == "cross_section_extension"
    assert mapped.low_te_extension_floor_eV == pytest.approx(0.01)
    with pytest.raises(Exception):
        DeviceConfig(low_te_collision_model="cross_section_extension", metal_level_model="lumped")


@pytest.mark.skipif(
    not (
        (ROOT / "data_local" / "rates" / "ar_nifs_ieej_20261224.manifest.json").exists()
        and (ROOT / "data_local" / "rates" / "ar_metal_cu_gudmundsson2022_reduced.manifest.json").exists()
        and (ROOT / "data_local" / "rates" / "ar_metal_cu_real_20261231.manifest.json").exists()
        and (ROOT / "data_local" / "sources" / "gudmundsson2022_cu_irm" / "gudmundsson2022_case1_fig2a_waveform.json").exists()
    ),
    reason="local Phase 12 low-Te datasets absent",
)
def test_low_te_extended_irm_allows_low_te_validity_with_published_scope_retained():
    import json
    from pvdplasmatwin.data import load_rate_dataset
    from pvdplasmatwin.data.metal_targets import load_target_manifest
    from pvdplasmatwin.discharge import HipimsIrmModel, IrmParameters, HipimsWaveform

    ar = load_rate_dataset(ROOT / "data_local" / "rates" / "ar_nifs_ieej_20261224.manifest.json", allow_restricted_local=True)
    cu = load_rate_dataset(ROOT / "data_local" / "rates" / "ar_metal_cu_gudmundsson2022_reduced.manifest.json", allow_restricted_local=True)
    cu_real = load_rate_dataset(ROOT / "data_local" / "rates" / "ar_metal_cu_real_20261231.manifest.json", allow_restricted_local=True)
    target = load_target_manifest(
        ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_cu_buschhaus2022_see_target_v0.1.json"
    )["Cu"]
    d = json.loads((ROOT / "data_local" / "sources" / "gudmundsson2022_cu_irm" / "gudmundsson2022_case1_fig2a_waveform.json").read_text())
    period = 1.0 / 560.0
    t_us = 0.5e-6 + np.asarray(d["time_us"], dtype=float) * 1e-6
    mask = t_us < period - 1e-6
    times = np.concatenate([[0.0], t_us[mask], [period - 1e-6, period]])
    current = np.concatenate([[0.0], np.asarray(d["current_A"], dtype=float)[mask], [0.0, 0.0]])
    voltage = np.concatenate([[0.0], np.asarray(d["voltage_V"], dtype=float)[mask], [0.0, 0.0]])
    wf = HipimsWaveform(time_s=times, voltage_V=voltage, current_A=current)
    params = IrmParameters(
        volume_ir_m3=3.200884e-5, volume_bulk_m3=0.01, target_area_m2=0.001963495,
        effective_wall_loss_area_bulk_m2=0.01, gas_pressure_Pa=0.5,
        target_edge_to_center_ratio=1.0, other_heating_efficiency=0.1,
        current_closure="bohm_limited", metal_level_model="resolved_cu",
        include_theoretical_metal_elastic=True,
        low_te_collision_model="cross_section_extension", low_te_extension_floor_eV=0.01,
        rate_table_te_min_eV=0.01,
    )
    model = HipimsIrmModel(ar, cu, target, params, wf, low_te_metal_rates=cu_real)
    assert model.rates_validity_electron_temperature_eV == pytest.approx((0.01, 5.0))
    assert model.published_rates_validity_electron_temperature_eV == pytest.approx((1.0, 5.0))
    y = model.initial_state_guess(electron_density_m3=1.0e16, electron_temperature_eV=1.0)
    # Set both zones to Te = 0.3 eV, below the published Cu fit edge.
    w_ir = 1.5 * (y[1] + y[3]) * ELEMENTARY_CHARGE_C * 0.3
    w_b = 1.5 * (y[6] + y[8]) * ELEMENTARY_CHARGE_C * 0.3
    y[4] = w_ir
    y[9] = w_b
    diag = model.diagnostics(20.0e-6, y)
    assert diag.within_rates_validity is True
    assert diag.Te_ir_eV == pytest.approx(0.3, rel=1e-9)
    rates = model.rate_coefficients(0.3)
    assert rates["metal_ionization"] > 0.0
    assert rates["metal_cu_exc_2d5"] > 0.0
    assert rates["ar_ionization"] >= 0.0


def test_collision_audit_tri_level_status_and_legacy_stepwise_not_used():
    from types import SimpleNamespace
    from pvdplasmatwin.data.collision_network_audit import build_collision_network_audit

    ar = SimpleNamespace(dataset_id="ar", processes={"ar_el": SimpleNamespace(kind="elastic_momentum_transfer"), "ar_iz": SimpleNamespace(kind="ionization"), "ar_ex": SimpleNamespace(kind="excitation_lumped")})
    cu = SimpleNamespace(dataset_id="cu", processes={"cu_iz": SimpleNamespace(kind="ionization"), "cu_ex": SimpleNamespace(kind="excitation_lumped"), "cu_step": SimpleNamespace(kind="stepwise_ionization")})
    legacy = build_collision_network_audit(ar_dataset=ar, metal_dataset=cu, target_element="Cu", cu_network_table=None)
    step = next(e for e in legacy["included_channels"] if "stepwise" in e["process"])
    assert step["status"] == "available_not_used_in_legacy_10_state_irm"
    assert step["data_acquired"] is True and step["code_wired"] is True and step["equation_used"] is False
    resolved = build_collision_network_audit(
        ar_dataset=ar, metal_dataset=cu, target_element="Cu",
        cu_network_table={"heavy_particle_processes": [{"process_id": "cu_charge_transfer_ar_plus"}, {"process_id": "cu_penning_ar_metastable"}]},
        resolved_cu_back_coupled=True,
    )
    step_r = next(e for e in resolved["included_channels"] if "stepwise" in e["process"])
    assert step_r["equation_used"] is True
    resolved_entry = next(e for e in resolved["included_channels"] if "resolved-level IRM" in e["process"])
    assert resolved_entry["equation_used"] is True
    assert all("not back-coupled" not in str(e.get("note", "")) for e in resolved["offline_diagnostic_channels"])
    assert all({"data_acquired", "code_wired", "equation_used", "usage_level"} <= set(row) for row in resolved["channel_usage_matrix"])


def test_series_resistance_voltage_control_circuit_identity():
    from pvdplasmatwin.data import get_bundled_synthetic_target, load_bundled_synthetic_dataset, load_bundled_synthetic_metal_dataset
    from pvdplasmatwin.discharge import HipimsIrmModel, IrmParameters, build_trapezoidal_pulse_waveform

    ar = load_bundled_synthetic_dataset()
    metal = load_bundled_synthetic_metal_dataset()
    target = get_bundled_synthetic_target("Al")
    wf = build_trapezoidal_pulse_waveform(
        period_s=1.0e-3, on_voltage_V=-600.0, on_current_A=10.0,
        pulse_duration_s=1.0e-4, rise_s=1.0e-5, fall_s=1.0e-5, current_delay_s=1.0e-5, n_uniform=31,
    )
    params = IrmParameters(
        volume_ir_m3=0.001, volume_bulk_m3=0.009, target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05, current_closure="predicted",
        control_mode="voltage", circuit_model="series_resistance", series_resistance_ohm=20.0,
    )
    model = HipimsIrmModel(ar, metal, target, params, wf)
    y = model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=3.0)
    vals = model._unpack(y)
    terms = model._evaluate(2.5e-5, *vals)
    elec = terms["electrical"]
    assert elec["supply_voltage_V"] < 0.0
    assert elec["effective_current_A"] > 0.0
    assert elec["series_resistor_loss_W"] == pytest.approx(elec["effective_current_A"] ** 2 * 20.0, rel=1e-9)
    assert elec["electrical_power_from_supply_W"] == pytest.approx(
        elec["electrical_power_W"] + elec["series_resistor_loss_W"], rel=1e-6
    )
    assert terms["effective_current_A"] == pytest.approx(elec["effective_current_A"])
    # Legacy ideal waveform path keeps series resistor loss at zero.
    ideal = IrmParameters(
        volume_ir_m3=0.001, volume_bulk_m3=0.009, target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05, current_closure="imposed",
    )
    ideal_model = HipimsIrmModel(ar, metal, target, ideal, wf)
    ideal_terms = ideal_model._evaluate(2.5e-5, *ideal_model._unpack(y))
    assert ideal_terms["electrical"]["series_resistor_loss_W"] == 0.0
    assert ideal_terms["electrical"]["electrical_power_from_supply_W"] == pytest.approx(
        ideal_terms["electrical"]["electrical_power_W"]
    )


def test_independent_single_zone_irm_smoke():
    from pvdplasmatwin.data import get_bundled_synthetic_target, load_bundled_synthetic_dataset, load_bundled_synthetic_metal_dataset
    from pvdplasmatwin.discharge import (
        SingleZoneIrmModel, IrmParameters, build_trapezoidal_pulse_waveform, simulate_single_zone_pulse,
    )

    ar = load_bundled_synthetic_dataset()
    metal = load_bundled_synthetic_metal_dataset()
    target = get_bundled_synthetic_target("Al")
    wf = build_trapezoidal_pulse_waveform(
        period_s=1.0e-3, on_voltage_V=-600.0, on_current_A=10.0,
        pulse_duration_s=1.0e-4, rise_s=1.0e-5, fall_s=1.0e-5, current_delay_s=1.0e-5, n_uniform=31,
    )
    params = IrmParameters(
        volume_ir_m3=0.001, volume_bulk_m3=0.009, target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05, effective_wall_loss_area_ir_m2=0.05,
        current_closure="bohm_limited",
    )
    model = SingleZoneIrmModel(ar, metal, target, params, wf)
    assert model.state_size == 5
    y0 = model.initial_state_guess(electron_density_m3=1.0e17, electron_temperature_eV=2.0)
    with pytest.raises(ValueError, match="ideal_waveform"):
        SingleZoneIrmModel(
            ar, metal, target,
            IrmParameters(
                volume_ir_m3=0.001, volume_bulk_m3=0.009, target_area_m2=0.005,
                effective_wall_loss_area_bulk_m2=0.05, current_closure="predicted",
                control_mode="voltage", circuit_model="series_resistance", series_resistance_ohm=20.0,
            ),
            wf,
        )
    with pytest.raises(NotImplementedError):
        model.global_totals(y0)
    with pytest.raises(NotImplementedError):
        model.state_quantities(y0)
    with pytest.raises(NotImplementedError):
        model.diagnostics(5.0e-5, y0)
    result = simulate_single_zone_pulse(model, y0, window_s=1.0e-3, target_time_s=5.0e-5, n_output=41, rtol=1.0e-5)
    assert result.states.shape[1] == 5
    assert result.sample["electron_temperature_eV"] > 0.0
    assert result.sample["electron_density_m3"] > 0.0
    ev = model.evaluate(5.0e-5, result.states[int(np.argmin(np.abs(result.times_s - 5.0e-5)))])
    terms = ev["terms"]
    assert abs(ev["electron_particle_balance_residual"]) < 1e-9 * max(abs(terms["electron_source_global"]), 1.0)
    assert abs(ev["metal_nuclei_balance_residual"]) < 1e-9 * max(abs(terms["metal_source_global"]), 1.0)
    assert abs(ev["electron_energy_balance_residual"]) < 1e-9 * max(abs(terms["energy_in_global"]), 1.0)
