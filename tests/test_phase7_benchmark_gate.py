"""Phase 7 tests for real-data provenance, IRM diagnostics and benchmark gate summary."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from pvdplasmatwin.data import (
    assemble_model_credibility,
    get_bundled_synthetic_target,
    load_bundled_literature_targets,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    resolve_source_class,
)
from pvdplasmatwin.discharge import (
    HipimsIrmModel,
    IrmParameters,
    build_trapezoidal_pulse_waveform,
    solve_periodic_hipims,
)
from pvdplasmatwin.export import hipims_periodic_to_plasma_state

ROOT = Path(__file__).resolve().parents[1]


def test_literature_target_source_and_credibility_components():
    cred = assemble_model_credibility(
        ar_rates=load_bundled_synthetic_dataset(),
        metal_rates=load_bundled_synthetic_metal_dataset(),
        target=load_bundled_literature_targets()["Al"],
        waveform={"kind": "trapezoidal", "source_class": "synthetic"},
        closure_parameters={"power_coupling_efficiency_or_assumed_eta": 0.7},
        model_id="test",
    )
    by_component = {c["component"]: c["source_class"] for c in cred["components"]}
    assert by_component["metal_target"] == "literature"
    assert by_component["rate_dataset"] == "synthetic"
    assert by_component["effective_closures"] == "synthetic"
    assert cred["status"] == "mixed_synthetic_external_sources"
    assert cred["contains_synthetic"] is True
    assert cred["validated_domain"] is None
    with pytest.raises(ValueError, match="inconsistent origin/source_class"):
        resolve_source_class("synthetic", origin="external")


def test_irm_bohm_diagnostic_populated_and_consistent_with_input_closure():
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
        target_edge_to_center_ratio=0.5,
    )
    model = HipimsIrmModel(ar, metal, target, params, waveform)
    solution = solve_periodic_hipims(model, outputs_per_period=31, max_periods=40)
    diagnostics = solution.diagnostics
    assert "target_bohm_current_A" in diagnostics.columns
    assert "target_bohm_to_input_current_ratio" in diagnostics.columns
    active = diagnostics["current_A"] > 0.05 * diagnostics["current_A"].max()
    ratios = diagnostics.loc[active, "target_bohm_to_input_current_ratio"].to_numpy(dtype=float)
    assert ratios.size > 0
    assert all(value > 0.0 for value in ratios)
    state = hipims_periodic_to_plasma_state(model, solution, mode="B")
    assert state.applicability["status"] == "synthetic_benchmark"
    components = {c["component"] for c in state.applicability["data_credibility"]["components"]}
    assert {"rate_dataset", "metal_target", "waveform", "effective_closures"} <= components
    with pytest.raises(ValueError, match="target_edge_to_center_ratio"):
        IrmParameters(
            volume_ir_m3=0.001,
            volume_bulk_m3=0.009,
            target_area_m2=0.005,
            effective_wall_loss_area_bulk_m2=0.05,
            target_edge_to_center_ratio=0.0,
        )


def test_phase7_validation_summary_records_gate_and_benchmarks():
    summary_path = ROOT / "results" / "phase7_validation_summary.json"
    if not summary_path.is_file():
        pytest.skip("Phase 7 validation summary not generated in this environment")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    assert summary["phase"] == "Phase 7"
    if summary["local_data_mode"] == "full_local_physical_data":
        expected_ids = {
            "P7-CLOSEOUT-01",
            "P7-DATA-01",
            "P7-RATE-01",
            "P7-AR-01",
            "P7-DCMS-01",
            "P7-HIPIMS-01",
            "P7-HIPIMS-02",
            "P7-BOHM-01",
            "P7-SURFACE-01",
            "P7-INTEROP-01",
            "P7-UI-01",
        }
        assert {check["id"] for check in summary["checks"]} == expected_ids
        assert summary["gate_status"] == (
            "PASS_FOR_NUMERICAL_AND_INDEPENDENT_MODULE_BENCHMARK_SCOPE_DEVICE_VALIDATION_BLOCKED"
        )
        assert len(summary["checks"]) == 11
        assert all(check["status"] == "PASS" for check in summary["checks"])
        assert summary["validation_regimes"]["device_level_physical_validation"]["status"] == "BLOCKED"
        assert summary["validation_regimes"]["device_level_physical_validation"]["performed"] is False
        assert summary["validation_regimes"]["independent_physical_data_validation"]["status"] == "PASS"
        headline = summary["headline"]
        assert headline["real_datasets_ingested_locally"] == 5
        assert headline["all_ingested_local_only"] is True
        assert headline["phase7_status_counts"]["acquired_callable"] >= 7
        assert headline["rate_integration_max_relative_error"] < 0.05
        assert headline["pure_ar_independent_rel_diff_Te"] < 0.01
        assert headline["hipims_real_ieeej_validity_fraction"] >= 0.95
        assert headline["hipims_literature_range_within_ne"] is True
        assert headline["hipims_scan_cases_converged"] is True
        assert headline["hipims_uncertainty_sweep_converged"] is True
        assert headline["bohm_dcms_conditions"] >= 6
        assert headline["bohm_irm_conditions"] >= 5
        assert headline["berg_independent_max_rel_state_error"] < 1.0e-3
        assert headline["interop_real_semantics_ok"] is True
        assert headline["ui_local_assets_passed"] is True
        for relative in (
            "docs/phase7_data_and_benchmarks.md",
            "docs/validation_phase7.md",
            "docs/decisions/ADR-0009-phase7-physical-data-and-independent-benchmarks.md",
            "results/phase7_report.md",
            "results/phase7/tables/benchmark_rate_integration.csv",
            "results/phase7/tables/benchmark_pure_ar_global_model.csv",
            "results/phase7/tables/benchmark_dcms_real_and_synthetic.csv",
            "results/phase7/tables/benchmark_hipims_cases.csv",
            "results/phase7/tables/benchmark_bohm_current_distribution.csv",
            "results/phase7/tables/benchmark_surface_independent_solver.json",
            "results/phase7/interop/arspec_request_pure_ar_real_v0.1.json",
            "results/phase7/states/pure_ar_nifs_ieej_state.json",
            "results/phase7/states/dcms_al_real_ieej_lit_target_state.json",
            "results/phase7/states/ar_al_hipims_real_ieej_lit_target.json",
            "examples/configs/local_only/condition_pure_ar_real_nifs_ieej_v0.1.json",
            "scripts/ingest_local_physical_data.py",
            "src/pvdplasmatwin/data/manifests/local_physical_sources_v0.1.json",
            "src/pvdplasmatwin/data/manifests/ar_al_cu_literature_targets_v0.1.json",
        ):
            assert (ROOT / relative).is_file(), f"missing {relative}"
    else:
        assert {check["id"] for check in summary["checks"]} == {"P7-CLOSEOUT-01", "P7-DATA-01"}
        assert len(summary["checks"]) == 2
        assert all(check["status"] == "PASS" for check in summary["checks"])
        assert summary["gate_status"] == "PASS_FOR_INTERFACE_SCOPE_LOCAL_PHYSICAL_DATA_ABSENT"


def test_unified_workbench_partitions_chamber_volume_for_hipims_zones():
    from streamlit.testing.v1 import AppTest

    at = AppTest.from_file(str(ROOT / "app.py"), default_timeout=120)
    at.run()
    at.radio(key="workspace_page").set_value("统一科研工作台（Phase 6）").run()
    at.number_input(key="unified_volume_L").set_value(20.0).run()
    assert not at.exception and not at.error
    device = at.session_state["unified_device_config"]
    assert device["volume_m3"] == pytest.approx(0.020)
    assert device["volume_ir_m3"] == pytest.approx(0.002)
    assert device["volume_bulk_m3"] == pytest.approx(0.018)
    assert device["volume_ir_m3"] + device["volume_bulk_m3"] == pytest.approx(device["volume_m3"])
