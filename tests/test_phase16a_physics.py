"""Phase 16A tests: integrated extension transforms, checkpoint hashes and handoff contract."""

from __future__ import annotations

from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from pvdplasmatwin.constants import ELEMENTARY_CHARGE_C
from pvdplasmatwin.data import (
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
)
from pvdplasmatwin.discharge import (
    HipimsIrmModel,
    IrmParameters,
    build_trapezoidal_pulse_waveform,
)
from pvdplasmatwin.discharge.checkpoint import (
    _dataset_fingerprint,
    checkpoint_fingerprint_payload,
    fingerprint_digest,
    verify_checkpoint_fingerprint,
)
from pvdplasmatwin.discharge.state_handoff import (
    HANDOFF_SCHEMA,
    HANDOFF_VERSION,
    build_periodic_state_handoff,
    validate_handoff_payload,
)


def _coupled_model(*, metal_rates=None, **overrides):
    base = dict(
        volume_ir_m3=0.001,
        volume_bulk_m3=0.009,
        target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05,
        current_closure="bohm_limited",
        neutral_gas_refill_frequency_per_s=1000.0,
        neutral_gas_pressure_exchange_volume_flow_m3_s=1.0e-4,
        neutral_gas_sputter_wind_thermalization_efficiency=0.05,
        neutral_gas_sputter_wind_speed_m_s=1.0e4,
        neutral_gas_wall_energy_loss_frequency_per_s=10.0,
        ar_star_initial_density_m3=1.0e15,
        ar_star_stepwise_rate_m3_s=1.0e-15,
        ar_star_penning_rate_m3_s=4.2e-15,
        two_group_hot_fraction=0.05,
    )
    base.update(overrides)
    waveform = build_trapezoidal_pulse_waveform(
        period_s=1.0e-3,
        on_voltage_V=-450.0,
        on_current_A=5.0,
        pulse_duration_s=8.0e-5,
        rise_s=1.0e-5,
        fall_s=1.0e-5,
        n_uniform=31,
    )
    return HipimsIrmModel(
        load_bundled_synthetic_dataset(),
        load_bundled_synthetic_metal_dataset() if metal_rates is None else metal_rates,
        get_bundled_synthetic_target("Al"),
        IrmParameters(**base),
        waveform,
    )


def test_two_group_hybrid_transform_preserves_boundaries_and_rejects_invalid_domain():
    model = _coupled_model(
        couple_neutral_gas_dynamic=True,
        couple_two_group_electrons=True,
        couple_ar_star_penning=True,
    )
    star_slice = model._extension_slices["ar_star"]
    hot_slice = model._extension_slices["two_group_hot"]
    y = model.initial_state_guess(electron_density_m3=1.0e17, electron_temperature_eV=2.5)
    y[star_slice] = 0.0
    # Strict boundary: hot energy fraction inside (0, 1) survives round-trip.
    y[hot_slice.start] = 1.0e-9 * y[4]
    y[hot_slice.start + 1] = (1.0 - 1.0e-9) * y[9]
    z = model.encode_solver_state(y)
    assert np.all(np.isfinite(z))
    decoded = model.decode_solver_state(z)
    np.testing.assert_allclose(decoded[:10], y[:10], rtol=1e-12)
    np.testing.assert_allclose(decoded[10:12], y[10:12], rtol=1e-12)
    np.testing.assert_allclose(decoded[star_slice], 0.0, atol=1e-15)
    assert 0.0 < decoded[hot_slice.start] < decoded[4]
    assert 0.0 < decoded[hot_slice.start + 1] < decoded[9]

    # Solve-coordinate derivative is consistent with the transform.
    f, _ = model.rhs_and_balance(4.0e-5, y)
    dz = model.solver_state_derivative(z, y, f)
    assert np.all(np.isfinite(dz))
    np.testing.assert_allclose(dz[:10], f[:10] / y[:10], rtol=1e-12)
    np.testing.assert_allclose(
        dz[star_slice], f[star_slice] / (y[star_slice] + model.AR_STAR_SOLVER_OFFSET_M3), rtol=1e-12
    )
    for offset, parent in zip(range(hot_slice.start, hot_slice.stop), (4, 9)):
        frac = y[offset] / y[parent]
        expected = (f[offset] - frac * f[parent]) / (y[parent] * frac * (1.0 - frac))
        assert dz[offset] == pytest.approx(expected, rel=1e-12)

    # Invalid physical boundaries are rejected explicitly.
    for bad_offset, bad_value in (
        (hot_slice.start, 0.0),
        (hot_slice.start, y[4]),
        (hot_slice.start + 1, y[9]),
    ):
        bad = y.copy()
        bad[bad_offset] = bad_value
        with pytest.raises(ValueError):
            model._unpack(bad)
    bad_star = y.copy()
    bad_star[star_slice.start] = -1.0
    with pytest.raises(ValueError, match="Ar\\*"):
        model._unpack(bad_star)
    bad_negative_hot = y.copy()
    bad_negative_hot[hot_slice.start] = -1.0e-9
    with pytest.raises(ValueError, match="hot electron"):
        model._unpack(bad_negative_hot)


def test_group_resolved_rates_weighted_by_group_density_and_feedback_to_main_network():
    model = _coupled_model(
        couple_neutral_gas_dynamic=True,
        couple_two_group_electrons=True,
    )
    hot_slice = model._extension_slices["two_group_hot"]
    y = model.initial_state_guess(electron_density_m3=1.0e17, electron_temperature_eV=2.5)
    y[hot_slice.start] = 0.5 * y[4]
    y[hot_slice.start + 1] = 0.5 * y[9]
    t = 4.0e-5
    f, terms = model.rhs_and_balance(t, y)
    f_hot = model.params.two_group_hot_fraction
    n_e_ir = y[1] + y[3]
    n_cold_ir = (1.0 - f_hot) * n_e_ir
    n_hot_ir = f_hot * n_e_ir
    te_cold_ir = (2.0 / (3.0 * 1.602176634e-19)) * (y[4] - y[hot_slice.start]) / n_cold_ir
    te_hot_ir = (2.0 / (3.0 * 1.602176634e-19)) * y[hot_slice.start] / n_hot_ir
    assert te_hot_ir == pytest.approx(terms["hot_electron_temperature_ir_eV"], rel=1e-12)
    assert te_cold_ir == pytest.approx(terms["cold_electron_temperature_ir_eV"], rel=1e-12)
    rates_cold = model._rate_value("ar_ionization", te_cold_ir)
    rates_hot = model._rate_value("ar_ionization", te_hot_ir)
    expected_rate = (n_cold_ir * rates_cold + n_hot_ir * rates_hot) / n_e_ir
    assert terms["rates_ir"]["ar_ionization"] == pytest.approx(expected_rate, rel=1e-12)
    assert terms["src_ar_ir"] == pytest.approx(
        expected_rate * n_e_ir * y[0], rel=1e-12
    )
    expected_ratio = expected_rate / rates_cold
    assert terms["group_averaged_rate_ratio_ir"] == pytest.approx(expected_ratio, rel=1e-12)
    assert terms["group_averaged_to_hot_rate_ratio_ir"] == pytest.approx(
        expected_rate / rates_hot, rel=1e-12
    )
    assert 0.0 < rates_cold <= expected_rate <= rates_hot
    # f_ar_ground_ir includes the group-averaged ionization source.
    assert f[0] == pytest.approx(terms["f"][0])
    assert f[0] < 0.0
    # Total electron energy RHS is not double counted and closes exactly with terms.
    assert f[4] == pytest.approx(
        terms["p_in_ir_density"] - terms["loss_ir"] - terms["p_ex_ir"], rel=1e-10
    )
    assert f[hot_slice.start] == pytest.approx(
        terms["two_group_input_hot_fraction_used"] * terms["p_in_ir_density"]
        - terms["hot_electron_loss_ir_W_m3"]
        - terms["hot_cold_exchange_ir_W_m3"]
        - terms["hot_cold_interzone_exchange_ir_W_m3"],
        rel=1e-10,
    )
    assert "two_group_group_resolved_collision_rates" in model.solver_transform_signature()
    assert model.solver_transform_signature()["two_group_group_resolved_collision_rates"] is True


def test_asymmetric_two_group_bulk_hot_exchange_balances_ir_transfer():
    model = _coupled_model(couple_two_group_electrons=True)
    hot_slice = model._extension_slices["two_group_hot"]
    y = model.initial_state_guess(electron_density_m3=1.0e17, electron_temperature_eV=2.5)
    y[hot_slice.start] = 0.5 * y[4]
    y[hot_slice.start + 1] = 0.25 * y[9]
    t = 4.0e-5
    f, terms = model.rhs_and_balance(t, y)
    p_ex_ir = terms["hot_cold_interzone_exchange_ir_W_m3"]
    p_ex_b = terms["hot_cold_interzone_exchange_bulk_W_m3"]
    volume_ratio = model.params.volume_ir_m3 / model.params.volume_bulk_m3
    assert abs(p_ex_ir) > 0.0
    assert p_ex_b == pytest.approx(volume_ratio * p_ex_ir, rel=1e-12)

    input_hot = terms["two_group_input_hot_fraction_used"]
    ir_expected = (
        input_hot * terms["p_in_ir_density"]
        - terms["hot_electron_loss_ir_W_m3"]
        - terms["hot_cold_exchange_ir_W_m3"]
        - p_ex_ir
    )
    ir_scale = max(
        abs(f[hot_slice.start]), abs(input_hot * terms["p_in_ir_density"]),
        abs(terms["hot_electron_loss_ir_W_m3"]), abs(p_ex_ir), 1.0e-30,
    )
    assert abs(f[hot_slice.start] - ir_expected) <= 1e-10 * ir_scale

    bulk_expected = (
        input_hot * terms["p_in_b_density"]
        - terms["hot_electron_loss_bulk_W_m3"]
        - terms["hot_cold_exchange_bulk_W_m3"]
        + p_ex_b
    )
    bulk_scale = max(
        abs(f[hot_slice.start + 1]), abs(input_hot * terms["p_in_b_density"]),
        abs(terms["hot_electron_loss_bulk_W_m3"]), abs(p_ex_b), 1.0e-30,
    )
    assert abs(f[hot_slice.start + 1] - bulk_expected) <= 1e-10 * bulk_scale

    v_ir = model.params.volume_ir_m3
    v_b = model.params.volume_bulk_m3
    weighted = v_ir * (-p_ex_ir) + v_b * p_ex_b
    weighted_scale = max(abs(v_ir * p_ex_ir), abs(v_b * p_ex_b), 1.0)
    assert abs(weighted) <= 1e-12 * weighted_scale


def test_two_group_rate_validity_includes_group_temperatures():
    model = _coupled_model(couple_two_group_electrons=True)
    lo, hi = model.rates_validity_electron_temperature_eV
    hot_slice = model._extension_slices["two_group_hot"]
    f_hot = model.params.two_group_hot_fraction
    t = 4.0e-5

    y_in = model.initial_state_guess(electron_density_m3=1.0e17, electron_temperature_eV=2.5)
    y_in[hot_slice.start] = f_hot * y_in[4]
    y_in[hot_slice.start + 1] = f_hot * y_in[9]
    diag_in = model.diagnostics(t, y_in)
    assert lo <= diag_in.Te_ir_eV <= hi and lo <= diag_in.Te_bulk_eV <= hi
    assert lo <= diag_in.cold_electron_temperature_ir_eV <= hi
    assert lo <= diag_in.hot_electron_temperature_ir_eV <= hi
    assert diag_in.within_rates_validity is True

    y_out = model.initial_state_guess(electron_density_m3=1.0e17, electron_temperature_eV=2.5)
    y_out[hot_slice.start] = 0.5 * y_out[4]
    y_out[hot_slice.start + 1] = 0.5 * y_out[9]
    diag_out = model.diagnostics(t, y_out)
    assert lo <= diag_out.Te_ir_eV <= hi and lo <= diag_out.Te_bulk_eV <= hi
    assert lo <= diag_out.cold_electron_temperature_ir_eV <= hi
    assert lo <= diag_out.cold_electron_temperature_bulk_eV <= hi
    assert diag_out.hot_electron_temperature_ir_eV > hi
    assert diag_out.hot_electron_temperature_bulk_eV > hi
    assert diag_out.within_rates_validity is False

    base = _coupled_model()
    y_base = base.initial_state_guess(electron_density_m3=1.0e17, electron_temperature_eV=2.5)
    assert base.diagnostics(t, y_base).within_rates_validity is True


def test_two_group_lumped_metal_energy_loss_sums_cold_and_hot_group_losses():
    metal = load_bundled_synthetic_metal_dataset()
    base_process = metal.processes["al_ionization"]
    temperature_process = replace(
        base_process,
        energy_loss_rule="temperature_table",
        rate_model="maxwellian_table",
        maxwellian_temperature_eV=np.array([0.1, 1.0, 10.0, 100.0]),
        maxwellian_rate_m3_s=np.array([1.0e-17, 1.0e-16, 1.0e-15, 1.0e-14]),
        maxwellian_energy_loss_eV=np.array([10.0, 15.0, 25.0, 50.0]),
    )
    metal_temperature = replace(
        metal,
        processes={**metal.processes, "al_ionization": temperature_process},
    )
    model = _coupled_model(
        metal_rates=metal_temperature,
        couple_two_group_electrons=True,
    )
    hot_slice = model._extension_slices["two_group_hot"]
    y = model.initial_state_guess(electron_density_m3=1.0e17, electron_temperature_eV=2.5)
    y[hot_slice.start] = 0.5 * y[4]
    y[hot_slice.start + 1] = 0.25 * y[9]
    _, terms = model.rhs_and_balance(4.0e-5, y)
    quantities = model.state_quantities(y)
    f_hot = model.params.two_group_hot_fraction
    for zone_index, (total_key, mean_rate_key) in enumerate(
        (("metal_energy_loss_ir_W_m3", "rates_ir"), ("metal_energy_loss_bulk_W_m3", "rates_bulk"))
    ):
        n_e = quantities["electron_density_m3"][zone_index]
        n_m = quantities["metal_neutral_density_m3"][zone_index]
        n_hot = f_hot * n_e
        n_cold = (1.0 - f_hot) * n_e
        te_hot = quantities["hot_electron_temperature_eV"][zone_index]
        te_cold = quantities["cold_electron_temperature_eV"][zone_index]
        k_hot = model._rate_value("metal_ionization", te_hot)
        k_cold = model._rate_value("metal_ionization", te_cold)
        loss_hot = model._metal_ionization.energy_loss_at_temperature_eV(te_hot)
        loss_cold = model._metal_ionization.energy_loss_at_temperature_eV(te_cold)
        expected = ELEMENTARY_CHARGE_C * n_m * (
            n_hot * k_hot * loss_hot + n_cold * k_cold * loss_cold
        )
        actual = terms[total_key]
        assert actual == pytest.approx(expected, rel=1e-12)
        te_mean = quantities["Te_ir_eV"] if zone_index == 0 else quantities["Te_bulk_eV"]
        mean_based = (
            ELEMENTARY_CHARGE_C
            * n_e
            * n_m
            * terms[mean_rate_key]["metal_ionization"]
            * model._metal_ionization.energy_loss_at_temperature_eV(te_mean)
        )
        assert abs(actual - mean_based) > 1e-6 * max(abs(actual), 1.0)


def test_checkpoint_dataset_fingerprint_hashes_actual_file_bytes(tmp_path):
    manifest_dir = tmp_path / "manifests"
    rate_dir = tmp_path / "rates"
    manifest_dir.mkdir()
    rate_dir.mkdir()
    manifest = manifest_dir / "manifest.json"
    manifest.write_text('{"dataset_id":"dummy"}', encoding="utf-8")
    data = rate_dir / "rates.json"
    data.write_text('{"v":1}', encoding="utf-8")
    dataset = SimpleNamespace(
        dataset_id="dummy",
        origin="synthetic",
        source_class="synthetic",
        manifest_path=manifest,
        files=({"path": "..\\rates\\rates.json", "sha256": "declared-but-not-verified"},),
        validity={"electron_temperature_eV": [0.03, 5.0]},
        metadata={"note": "a"},
    )
    first = _dataset_fingerprint(dataset)
    assert first is not None
    assert first["files"][0]["name"] == "rates.json"
    assert first["files"][0]["actual_file_sha256"]
    assert first["manifest_sha256"]
    data.write_text('{"v":2}', encoding="utf-8")
    second = _dataset_fingerprint(dataset)
    assert second is not None
    assert second["files"][0]["actual_file_sha256"] != first["files"][0]["actual_file_sha256"]
    assert fingerprint_digest(second) != fingerprint_digest(first)


def test_checkpoint_fingerprint_rejects_stale_model_waveform_config_or_extra():
    model = _coupled_model(couple_neutral_gas_dynamic=True)
    payload = checkpoint_fingerprint_payload(model, extra={"role": "test", "version": "1.0.0"})
    ok, reason = verify_checkpoint_fingerprint(model=model, payload=payload, extra={"role": "test", "version": "1.0.0"})
    assert ok is True and reason is None

    changed_params = _coupled_model(
        couple_neutral_gas_dynamic=True,
        ar_star_penning_rate_m3_s=5.0e-15,
    )
    ok, reason = verify_checkpoint_fingerprint(
        model=changed_params, payload=payload, extra={"role": "test", "version": "1.0.0"}
    )
    assert ok is False and "does not match" in reason

    changed_waveform = HipimsIrmModel(
        load_bundled_synthetic_dataset(),
        load_bundled_synthetic_metal_dataset(),
        get_bundled_synthetic_target("Al"),
        model.params,
        build_trapezoidal_pulse_waveform(
            period_s=1.0e-3,
            on_voltage_V=-450.0,
            on_current_A=5.0,
            pulse_duration_s=8.0e-5,
            rise_s=1.0e-5,
            fall_s=1.0e-5,
            n_uniform=32,
        ),
    )
    ok, reason = verify_checkpoint_fingerprint(
        model=changed_waveform, payload=payload, extra={"role": "test", "version": "1.0.0"}
    )
    assert ok is False and "does not match" in reason

    disabled = _coupled_model()
    ok, reason = verify_checkpoint_fingerprint(
        model=disabled, payload=payload, extra={"role": "test", "version": "1.0.0"}
    )
    assert ok is False and "does not match" in reason

    ok, reason = verify_checkpoint_fingerprint(model=model, payload=payload, extra={"role": "test"})
    assert ok is False and "does not match" in reason

    tampered = {
        "fingerprint": dict(payload["fingerprint"], package_version="0.0.0-stale"),
        "fingerprint_sha256": payload["fingerprint_sha256"],
    }
    ok, reason = verify_checkpoint_fingerprint(
        model=model, payload=tampered, extra={"role": "test", "version": "1.0.0"}
    )
    assert ok is False and "digest mismatch" in reason


def _fake_coupled_solution(model):
    times = np.linspace(0.0, model.waveform.period_s, 5)
    y0 = model.initial_state_guess(electron_density_m3=1.0e17, electron_temperature_eV=2.5)
    states = np.vstack([y0 * (1.0 + 1.0e-4 * i) for i in range(times.size)])
    hot_slice = model._extension_slices.get("two_group_hot")
    if hot_slice is not None:
        states[:, hot_slice.start : hot_slice.stop] = 0.1 * states[:, [4, 9]]
    diagnostics = pd.DataFrame(
        {
            "voltage_V": model.waveform.voltage_V[:times.size] if model.waveform.voltage_V.size >= times.size else -450.0,
        }
    )
    # Pad diagnostics with required waveform length columns only if present is unnecessary for lumped Al.
    summary = {"credible_for_full_period_published_fit_scope": False}
    period_metrics = {
        "converged": True,
        "final_resolved_max_log_state_change": 1.0e-6,
        "max_closure_relative": 2.0e-6,
        "pulse_energy_imbalance_relative": 2.0e-6,
        "electron_particle_closure_relative": 1.0e-6,
        "argon_nuclei_closure_relative": 1.0e-6,
        "metal_nuclei_closure_relative": 1.0e-6,
        "electron_energy_closure_relative": 1.0e-6,
    }
    return SimpleNamespace(
        converged=True,
        period_s=float(model.waveform.period_s),
        time_s=times,
        states=states,
        state_names=model.state_names,
        diagnostics=diagnostics,
        n_periods=12,
        periodic_tolerance=1.0e-4,
        closure_tolerance=1.0e-5,
        period_metrics=period_metrics,
        summary=summary,
    )


def test_phase16a_handoff_contract_aligns_with_v02_additive_fields_and_validates():
    model = _coupled_model(
        couple_neutral_gas_dynamic=True,
        couple_ar_star_penning=True,
        couple_two_group_electrons=True,
    )
    solution = _fake_coupled_solution(model)
    payload = build_periodic_state_handoff(model, solution, handoff_id="phase16a-test")
    assert payload["schema"] == HANDOFF_SCHEMA
    assert payload["schema_version"] == HANDOFF_VERSION
    assert payload["source"]["device_validation_eligible"] is False
    derived = payload["derived"]
    assert set(derived["gas_density_m3"][0])
    assert len(derived["gas_density_m3"]) == solution.time_s.size
    assert derived["ar_star_density_m3"] is not None
    assert derived["electron_groups"] is not None
    assert derived["level_populations_m3"] is None
    assert payload["semantic_guards"]["ar_star_is_effective_lumped"] is True
    assert payload["semantic_guards"]["ar_star_allowed_in_level_populations"] is False
    validation = validate_handoff_payload(payload)
    assert validation["ok"] is True, validation["failures"]
    assert validation["has_gas_extension"] is True
    assert validation["has_ar_star_extension"] is True
    assert validation["has_two_group_extension"] is True

    # Tampered digest, stale closure, invalid hot group and semantic guard must fail.
    tampered = dict(payload)
    tampered["fingerprint_sha256"] = "0" * 64
    assert validate_handoff_payload(tampered)["ok"] is False
    bad_closure = dict(payload)
    bad_closure["closure"] = dict(payload["closure"], max_closure_relative=1.0e-3)
    assert validate_handoff_payload(bad_closure)["ok"] is False
    bad_guard = dict(payload)
    bad_guard["semantic_guards"] = dict(
        payload["semantic_guards"], ar_star_allowed_in_level_populations=True
    )
    assert validate_handoff_payload(bad_guard)["ok"] is False
    bad_states = dict(payload)
    bad_states["periodicity"] = dict(
        payload["periodicity"],
        states=[[float(v) for v in row] for row in solution.states],
    )
    hot_slice = model._extension_slices["two_group_hot"]
    bad_states["periodicity"]["states"][0][hot_slice.start] = bad_states["periodicity"]["states"][0][4]
    assert validate_handoff_payload(bad_states)["ok"] is False


def test_phase16a_handoff_refuses_non_converged_solution():
    model = _coupled_model(couple_neutral_gas_dynamic=True)
    solution = _fake_coupled_solution(model)
    solution.converged = False
    with pytest.raises(ValueError, match="converged"):
        build_periodic_state_handoff(model, solution, handoff_id="not-converged")
