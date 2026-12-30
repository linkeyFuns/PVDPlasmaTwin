"""Phase 7 Task 0: sign/reference-point and waveform/closure credibility tests."""

from __future__ import annotations

import pytest

from pvdplasmatwin.data import (
    UNCLASSIFIED_EXTERNAL,
    assemble_model_credibility,
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    resolve_source_class,
    waveform_credential,
)
from pvdplasmatwin.discharge import (
    HipimsIrmModel,
    IrmParameters,
    WaveformImportSpec,
    build_mode_b_model,
    build_trapezoidal_pulse_waveform,
    dcms_electrical_operating_point,
    hipims_electrical_consistency,
    operating_point_consistency,
    solve_steady_metal,
)
from pvdplasmatwin.export import metal_steady_to_plasma_state


def test_origin_source_class_consistency_rules():
    assert resolve_source_class("synthetic", origin="synthetic") == "synthetic"
    assert resolve_source_class("calibrated", origin="published_fit") == "calibrated"
    assert resolve_source_class("evaluated", origin="external") == "evaluated"
    assert resolve_source_class(None, origin="external") == UNCLASSIFIED_EXTERNAL
    with pytest.raises(ValueError, match="inconsistent origin/source_class"):
        resolve_source_class("literature", origin="synthetic")
    with pytest.raises(ValueError, match="inconsistent origin/source_class"):
        resolve_source_class("synthetic", origin="external")
    with pytest.raises(ValueError, match="inconsistent origin/source_class"):
        resolve_source_class("literature", origin="published_fit")


def test_nonzero_plasma_potential_uses_ground_referenced_signed_target_voltage():
    target = get_bundled_synthetic_target("Al")
    neg = dcms_electrical_operating_point(target, -350.0, 2.0, 0.005, 0.7, 20.0)
    assert neg["ion_impact_energy_eV"] == pytest.approx(370.0)
    assert neg["voltage_V"] == pytest.approx(-350.0)
    # E_i = V_plasma - V_target = |V_target| + V_plasma for a biased cathode.
    no_vp = dcms_electrical_operating_point(target, -350.0, 2.0, 0.005, 0.7, 0.0)
    assert neg["ion_impact_energy_eV"] == pytest.approx(no_vp["ion_impact_energy_eV"] + 20.0)
    assert neg["secondary_electron_yield"] != pytest.approx(no_vp["secondary_electron_yield"])
    with pytest.raises(ValueError, match="plasma_potential_V"):
        dcms_electrical_operating_point(target, -350.0, 2.0, 0.005, 0.7, -5.0)
    with pytest.raises(ValueError, match="negatively biased"):
        dcms_electrical_operating_point(target, 350.0, 2.0, 0.005, 0.7, 20.0)


def test_mode_b_consistency_with_nonzero_plasma_potential():
    ar = load_bundled_synthetic_dataset()
    metal = load_bundled_synthetic_metal_dataset()
    target = get_bundled_synthetic_target("Al")
    voltage = -350.0
    model, _, op = build_mode_b_model(
        ar,
        metal,
        target,
        voltage_V=voltage,
        current_A=2.0,
        target_area_m2=0.005,
        volume_m3=0.01,
        effective_wall_loss_area_m2=0.05,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=50.0,
        metal_loss_frequency_per_s=200.0,
        power_coupling_efficiency=0.7,
        plasma_potential_V=20.0,
        edge_to_center_ratio=0.5,
        target_edge_to_center_ratio=0.92,
    )
    check = operating_point_consistency(model, op)
    assert check["passed"] is True
    assert model.params.ion_impact_energy_eV == pytest.approx(370.0)
    steady = solve_steady_metal(model)
    state = metal_steady_to_plasma_state(
        model,
        steady,
        mode="B",
        voltage_V=voltage,
        current_A=2.0,
        power_coupling_efficiency=0.7,
    )
    assert state.provenance["electrical_operating_point"]["input_voltage_V"] == [voltage]
    assert state.applicability["data_credibility"]["status"] == "synthetic_benchmark"
    with pytest.raises(ValueError, match="negatively biased"):
        build_mode_b_model(
            ar,
            metal,
            target,
            voltage_V=350.0,
            current_A=2.0,
            target_area_m2=0.005,
            volume_m3=0.01,
            effective_wall_loss_area_m2=0.05,
            gas_pressure_Pa=0.5,
            gas_temperature_K=300.0,
            gas_exchange_frequency_per_s=50.0,
            metal_loss_frequency_per_s=200.0,
            power_coupling_efficiency=0.7,
            plasma_potential_V=20.0,
        )


def test_irm_electrical_consistency_with_nonzero_plasma_potential():
    ar = load_bundled_synthetic_dataset()
    metal = load_bundled_synthetic_metal_dataset()
    target = get_bundled_synthetic_target("Al")
    waveform = build_trapezoidal_pulse_waveform(
        period_s=1.0e-3,
        on_voltage_V=-600.0,
        on_current_A=10.0,
        pulse_duration_s=1.0e-4,
        rise_s=1.0e-5,
        fall_s=1.0e-5,
        current_delay_s=1.0e-5,
        n_uniform=61,
    )
    params = IrmParameters(
        volume_ir_m3=0.001,
        volume_bulk_m3=0.009,
        target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05,
        gas_exchange_frequency_per_s=1000.0,
        edge_to_center_ratio=0.5,
        plasma_potential_V=20.0,
    )
    model = HipimsIrmModel(ar, metal, target, params, waveform)
    e = model.electrical_terms(-600.0, 10.0)
    assert e["ion_impact_energy_eV"] == pytest.approx(620.0)
    assert e["electrical_power_W"] == pytest.approx(6000.0)
    assert e["plasma_potential_power_W"] == pytest.approx(200.0)
    assert e["ion_target_power_W"] + e["see_sheath_power_W"] == pytest.approx(6200.0)
    assert e["absorbed_heating_power_W"] <= e["electrical_power_W"]
    assert hipims_electrical_consistency(model, [0.0, 2.0e-5, 6.0e-5, 2.0e-4])["passed"] is True
    with pytest.raises(ValueError, match="on_voltage_V"):
        build_trapezoidal_pulse_waveform(
            period_s=1.0e-3,
            on_voltage_V=600.0,
            on_current_A=10.0,
            pulse_duration_s=1.0e-4,
            rise_s=1.0e-5,
            fall_s=1.0e-5,
            current_delay_s=1.0e-5,
        )
    from pvdplasmatwin.discharge.irm import HipimsWaveform

    positive_waveform = HipimsWaveform(
        time_s=[0.0, 1.0e-4, 2.0e-4, 3.0e-4],
        voltage_V=[0.0, 600.0, 0.0, 0.0],
        current_A=[0.0, 10.0, 0.0, 0.0],
    )
    with pytest.raises(ValueError, match="negative target voltage"):
        HipimsIrmModel(ar, metal, target, params, positive_waveform)
    with pytest.raises(ValueError):
        HipimsIrmModel(
            ar,
            metal,
            target,
            IrmParameters(
                volume_ir_m3=0.001,
                volume_bulk_m3=0.009,
                target_area_m2=0.005,
                effective_wall_loss_area_bulk_m2=0.05,
                gas_exchange_frequency_per_s=1000.0,
                edge_to_center_ratio=0.5,
                plasma_potential_V=-1.0,
            ),
            waveform,
        )


def test_waveform_and_effective_closure_components_enter_credibility():
    ar = load_bundled_synthetic_dataset()
    metal = load_bundled_synthetic_metal_dataset()
    target = get_bundled_synthetic_target("Al")
    synthetic_cred = assemble_model_credibility(
        ar_rates=ar,
        metal_rates=metal,
        target=target,
        waveform={"kind": "trapezoidal", "source_class": "synthetic"},
        closure_parameters={"rarefaction_coupling": 10.0},
        model_id="test_model",
    )
    classes = {c["component"]: c["source_class"] for c in synthetic_cred["components"]}
    assert classes["effective_closures"] == "synthetic"
    assert classes["waveform"] == "synthetic"
    assert synthetic_cred["status"] == "synthetic_benchmark"

    measured_waveform = {
        "kind": "csv",
        "source_class": "experimental",
        "source_file": "measured.csv",
        "source_sha256": "a" * 64,
    }
    mixed = assemble_model_credibility(
        ar_rates=ar,
        metal_rates=metal,
        target=target,
        waveform=measured_waveform,
        closure_parameters={"rarefaction_coupling": 10.0},
        model_id="test_model",
    )
    assert mixed["status"] == "mixed_synthetic_external_sources"
    assert "experimental" in mixed["source_classes"]
    assert waveform_credential(measured_waveform)["source_class"] == "experimental"

    # Even with all non-synthetic rate/target components, default effective closures keep it non-validated.
    all_external = [
        {"component": "rate_dataset", "dataset_id": "r", "origin": "external", "source_class": "evaluated"},
        {"component": "metal_target", "dataset_id": "t", "origin": "external", "source_class": "literature"},
    ]
    from pvdplasmatwin.data.credibility import combine_credibility, closure_credential

    combined = combine_credibility(
        all_external
        + [
            closure_credential({"rarefaction_coupling": 10.0}, model_id="test_model"),
            waveform_credential({"kind": "csv", "source_class": "experimental"}),
        ]
    )
    assert combined["status"] == "mixed_synthetic_external_sources"
    assert combined["contains_synthetic"] is True
    assert combined["validated_domain"] is None


def test_csv_waveform_source_class_validation():
    spec = WaveformImportSpec(source_class="experimental")
    assert spec.to_dict()["source_class"] == "experimental"
    bad = WaveformImportSpec(source_class="not_a_class")
    with pytest.raises(ValueError):
        bad.validate()
