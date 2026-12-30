"""Tests for Phase 6 requirement/capability/benchmark registries and physics consistency."""

from __future__ import annotations

import pytest

from pvdplasmatwin.capabilities import (
    CapabilityError,
    get_model_capability,
    load_model_capabilities,
)
from pvdplasmatwin.data import (
    BenchmarkValidationError,
    RequirementRegistryError,
    find_requirement,
    get_literature_benchmark,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    load_data_requirement_registry,
    load_benchmark_registry,
    physical_validation_status,
    requirement_summary,
    validate_literature_benchmark_case,
)
from pvdplasmatwin.discharge import (
    build_mode_b_model,
    build_trapezoidal_pulse_waveform,
    hipims_electrical_consistency,
    hipims_solution_consistency,
    metal_solution_consistency,
    operating_point_consistency,
    solve_periodic_hipims,
    solve_steady_metal,
)
from pvdplasmatwin.discharge.irm import HipimsIrmModel
from pvdplasmatwin.data import get_bundled_synthetic_target


def test_requirement_registry_covers_model_processes_and_statuses():
    registry = load_data_requirement_registry()
    summary = requirement_summary(registry)
    assert summary["registry_version"] == "0.1.0"
    assert summary["n_requirements"] >= 20
    assert set(summary["status_counts"]) == {"available", "acquirable", "needs_theory", "missing"}
    assert all(count > 0 for count in summary["status_counts"].values())
    used_by = {item for req in registry["requirements"] for item in req["used_by"]}
    for required in (
        "ar_elastic_momentum_transfer",
        "ar_ionization",
        "ar_excitation_lumped",
        "al_ionization",
        "cu_ionization",
        "power_coupling_efficiency",
        "sputter_yield_ref",
        "gamma_see_ref",
        "rarefaction_coupling",
        "HipimsWaveform",
        "alpha_target",
    ):
        assert required in used_by
    # Synthetic current assets are explicitly marked synthetic and real-data status is not "available" for them.
    synthetic_reqs = [r for r in registry["requirements"] if r["current_source_class"] == "synthetic"]
    assert synthetic_reqs
    assert all(
        r["real_data_status"] in {"acquirable", "needs_theory", "missing"}
        for r in synthetic_reqs
        if r["category"] != "physical_constant"
    )
    assert find_requirement("DATA-AR-IONIZATION")["real_data_status"] == "acquirable"


def test_requirement_registry_validation_rejects_bad_entries():
    registry = load_data_requirement_registry()
    bad = {**registry, "requirements": [dict(registry["requirements"][0], real_data_status="validated")]}
    from pvdplasmatwin.data.requirements import validate_requirement_registry

    with pytest.raises(RequirementRegistryError):
        validate_requirement_registry(bad)
    with pytest.raises(RequirementRegistryError):
        find_requirement("DATA-NOT-THERE")


def test_capability_manifest_declares_domains_and_physical_validation_boundary():
    manifest = load_model_capabilities()
    ids = {model["model_id"] for model in manifest["models"]}
    assert {
        "pure_ar_0d_global_model",
        "ar_metal_0d_global_model",
        "ar_metal_hipims_irm_0d_two_zone",
        "berg_reactive_sputtering_surface",
        "plasma_surface_two_way_coupling",
    }.issubset(ids)
    for model in manifest["models"]:
        assert "not_validated" in model["physical_validation"]
        assert model["known_limitations"]
        assert model["excluded_features"]
    cap = get_model_capability("ar_metal_0d_global_model")
    assert cap["sign_and_unit_conventions"]["target_voltage_V"]
    assert cap["operating_envelope"]["eedf"] == "Maxwellian"
    with pytest.raises(CapabilityError):
        get_model_capability("unknown-model")
    bad = {**manifest, "models": [{**manifest["models"][0], "physical_validation": ""}]}
    from pvdplasmatwin.capabilities import validate_model_capabilities

    with pytest.raises(CapabilityError):
        validate_model_capabilities(bad)


def test_literature_benchmark_is_blocked_with_evidence_and_rejects_synthetic():
    registry = load_benchmark_registry()
    assert registry["benchmarks"]
    benchmark = get_literature_benchmark()
    assert benchmark["status"] == "blocked"
    assert benchmark["physical_validation_performed"] is False
    assert len(benchmark["blocking_reasons"]) >= 2
    status = physical_validation_status()
    assert status["physical_validation_performed"] is False
    assert status["status"] == "blocked"

    observables = {name: 1.0 for name in benchmark["required_observables"]}
    synthetic_case = {
        "benchmark_id": benchmark["benchmark_id"],
        "case_id": "bad",
        "observables": observables,
        "data_components": [{"component": "rate", "origin": "synthetic", "source_class": "synthetic"}],
        "source_citations": ["DOI test"],
        "license_status": "verified_local_only",
    }
    with pytest.raises(BenchmarkValidationError, match="synthetic"):
        validate_literature_benchmark_case(synthetic_case)
    missing = {**synthetic_case, "observables": {}, "data_components": [{"source_class": "literature"}]}
    with pytest.raises(BenchmarkValidationError, match="observables"):
        validate_literature_benchmark_case(missing)
    accepted_case = {
        "benchmark_id": benchmark["benchmark_id"],
        "case_id": "gate-test-fixture",
        "observables": observables,
        "data_components": [{"component": "rate", "source_class": "literature", "origin": "external"}],
        "source_citations": ["unit-test citation placeholder"],
        "license_status": "verified_local_only",
    }
    accepted = validate_literature_benchmark_case(accepted_case)
    assert accepted["accepted"] is True
    assert accepted["source_classes"] == ["literature"]


def test_mode_b_and_irm_consistency_identities():
    ar = load_bundled_synthetic_dataset()
    metal = load_bundled_synthetic_metal_dataset()
    target = get_bundled_synthetic_target("Al")
    model, _, op = build_mode_b_model(
        ar,
        metal,
        target,
        voltage_V=-350.0,
        current_A=2.0,
        target_area_m2=0.005,
        volume_m3=0.01,
        effective_wall_loss_area_m2=0.05,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=50.0,
        metal_loss_frequency_per_s=200.0,
        power_coupling_efficiency=0.7,
        edge_to_center_ratio=0.5,
        target_edge_to_center_ratio=0.92,
    )
    op_check = operating_point_consistency(model, op)
    assert op_check["passed"] is True
    assert op_check["max_residual"] < 1.0e-9
    assert op_check["bohm_current_is_diagnostic_only"] is True
    steady = solve_steady_metal(model)
    sol_check = metal_solution_consistency(model, steady.state)
    assert sol_check["passed"] is True
    assert sol_check["max_residual"] < 1.0e-8
    assert sol_check["bohm_to_input_current_ratio"] > 0.0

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
    from pvdplasmatwin.discharge import IrmParameters

    params = IrmParameters(
        volume_ir_m3=0.001,
        volume_bulk_m3=0.009,
        target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05,
        gas_exchange_frequency_per_s=1000.0,
        edge_to_center_ratio=0.5,
    )
    irm = HipimsIrmModel(ar, metal, target, params, waveform)
    electrical = hipims_electrical_consistency(irm)
    assert electrical["passed"] is True
    assert electrical["max_residuals"]["electrical_partition_relative"] < 1.0e-9
    assert electrical["max_absorbed_over_elec_W"] <= 1.0e-9
    solution = solve_periodic_hipims(irm, outputs_per_period=41, max_periods=40)
    sol = hipims_solution_consistency(irm, solution)
    assert sol["passed"] is True
    assert sol["period_max_closure_relative"] <= 1.0e-5
    assert 0.0 <= sol["below_rates_validity_fraction"] <= 1.0
    if sol["below_rates_validity_fraction"] > 0.0:
        assert sol["afterglow_extrapolation_flagged"] is True
