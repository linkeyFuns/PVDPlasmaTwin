"""Repository-level governance checks for multi-agent development."""

from __future__ import annotations

import ast
from pathlib import Path
import tomllib

ROOT = Path(__file__).resolve().parents[1]


def test_phase1_does_not_depend_on_arspectwin():
    pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    dependencies = list(pyproject["project"].get("dependencies", []))
    for extra in pyproject["project"].get("optional-dependencies", {}).values():
        dependencies.extend(extra)
    assert not any("arspectwin" in item.lower() for item in dependencies)

    forbidden = {"arspectwin", "pvdstatelab"}
    for path in (ROOT / "src" / "pvdplasmatwin").rglob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Import):
                for alias in node.names:
                    assert alias.name.split(".")[0] not in forbidden, f"{path} imports {alias.name}"
            elif isinstance(node, ast.ImportFrom) and node.module:
                assert node.module.split(".")[0] not in forbidden, f"{path} imports {node.module}"


def test_required_governance_documents_and_legacy_archive_exist():
    for relative in (
        "AGENTS.md",
        "CONTRIBUTING.md",
        "README.md",
        "docs/architecture.md",
        "docs/roadmap.md",
        "docs/plasma_state_contract.md",
        "docs/rate_data.md",
        "docs/global_model.md",
        "docs/solver.md",
        "docs/export_and_ui.md",
        "docs/data_provenance.md",
        "app.py",
        "docs/validation.md",
        "docs/metal_model.md",
        "docs/inference_uq.md",
        "docs/validation_phase2.md",
        "docs/irm_model.md",
        "docs/validation_phase3.md",
        "docs/berg_surface.md",
        "docs/validation_phase4.md",
        "docs/data_assimilation.md",
        "docs/validation_phase5.md",
        "docs/decisions/ADR-0001-rename-and-independence.md",
        "docs/decisions/ADR-0002-plasma-state-v0.1.md",
        "docs/decisions/ADR-0003-phase1-scope-and-collaboration.md",
        "docs/decisions/ADR-0004-phase2-metal-and-mode-b.md",
        "docs/decisions/ADR-0005-phase3-irm-waveforms-and-time-resolved-state.md",
        "docs/decisions/ADR-0006-phase4-berg-surface-coupling-and-n2-boundaries.md",
        "docs/decisions/ADR-0007-phase5-mode-c-assimilation-surrogate-and-scope.md",
        "legacy/README.md",
        "legacy/pvdstatelab/README.md",
        ".github/workflows/ci.yml",
        ".github/pull_request_template.md",
        "scripts/run_validation.py",
        "scripts/run_phase2_validation.py",
        "scripts/run_phase3_validation.py",
        "scripts/run_phase4_validation.py",
        "scripts/run_phase5_validation.py",
        "results/phase1_report.md",
        "results/validation_summary.json",
        "results/figures/fig_rate_validation.png",
        "results/figures/fig_steady_scans.png",
        "results/figures/fig_transient_step.png",
        "results/figures/fig_solver_sensitivity.png",
        "results/phase2_report.md",
        "results/phase2_validation_summary.json",
        "results/phase2/figures/phase2_voltage_scan.png",
        "results/phase2/figures/phase2_transient_closure.png",
        "results/phase2/figures/phase2_uq_sensitivity.png",
        "results/phase2/figures/phase2_identifiability_profiles.png",
        "results/phase2/tables/phase2_finite_domain_registry.csv",
        "results/phase2/tables/steady_reference_metal.csv",
        "results/phase2/tables/metal_data_integrity.json",
        "results/phase2/tables/metal_export_summary.json",
        "results/phase2/tables/identifiability_summary.json",
        "results/phase2/states/ar_al_steady_mode_b.json",
        "results/phase2/states/ar_cu_steady_mode_b.json",
        "results/phase2/states/ar_al_transient_relaxation.json",
        "results/phase3_report.md",
        "results/phase3_validation_summary.json",
        "results/phase3/figures/phase3_waveform_timeseries.png",
        "results/phase3/figures/phase3_convergence_energy.png",
        "results/phase3/figures/phase3_trends.png",
        "results/phase3/tables/phase3_finite_domain_registry.csv",
        "results/phase3/tables/period_metrics_baseline.json",
        "results/phase3/tables/trend_cases.csv",
        "results/phase3/tables/literature_order_of_magnitude_check.csv",
        "results/phase3/tables/export_summary_phase3.json",
        "results/phase3/states/ar_al_hipims_irm_periodic.json",
        "tests/inference/test_inference.py",
        "tests/data/test_metal_data.py",
        "tests/discharge/test_global_ar_metal.py",
        "tests/discharge/test_metal_solver.py",
        "results/phase4_report.md",
        "results/phase4_validation_summary.json",
        "results/phase4/figures/phase4_n2_hysteresis.png",
        "results/phase4/figures/phase4_coupling_convergence.png",
        "results/phase4/figures/phase4_boundary_inputs.png",
        "results/phase4/tables/legacy_regression_reference.json",
        "results/phase4/tables/n2_hysteresis_metrics.json",
        "results/phase4/tables/n2_chemistry_boundary.json",
        "results/phase4/tables/coupling_summary.json",
        "results/phase4/tables/conservation_check_phase4.json",
        "results/phase4/tables/boundary_inputs_comparison.csv",
        "results/phase4/tables/inversion_summary.json",
        "results/phase4/tables/phase4_finite_domain_registry.csv",
        "results/phase4/states/ar_al_coupled_berg_n2.json",
        "results/phase5_report.md",
        "results/phase5_validation_summary.json",
        "results/phase5/figures/phase5_fusion_identifiability.png",
        "results/phase5/figures/phase5_profile_likelihood.png",
        "results/phase5/figures/phase5_surrogate_uq.png",
        "results/phase5/tables/fusion_identifiability.csv",
        "results/phase5/tables/assimilation_summary.json",
        "results/phase5/tables/surrogate_speed.json",
        "results/phase5/tables/uq_outputs.csv",
        "results/phase5/tables/heldout_validation_predictions.csv",
        "results/phase5/tables/process_optimization_summary.json",
        "results/phase5/tables/phase5_finite_domain_registry.csv",
        "results/phase5/states/ar_al_assimilated_mode_c.json",
        "tests/discharge/test_irm.py",
        "tests/discharge/test_irm_solver.py",
        "tests/inference/test_surrogate.py",
        "tests/inference/test_mode_c_assimilation.py",
        "tests/surface/test_berg_core.py",
        "tests/surface/test_berg_solver_inference.py",
        "tests/surface/test_coupling.py",
        "tests/test_metal_export.py",
    ):
        assert (ROOT / relative).is_file(), f"missing {relative}"


def test_phase1_package_scope_is_limited_to_ar_species():
    # Reserved metal species may exist in the registry, but the Phase 1 gate
    # helper must keep them disabled until Phase 2 is approved.
    from pvdplasmatwin.state import phase1_species_issues

    assert phase1_species_issues(["Ar", "Ar+", "Ar*"]) == []
    assert phase1_species_issues(["Ar", "Ar+", "Al"]) != []


def test_phase2_validation_summary_records_gate_and_synthetic_scope():
    import json

    summary = json.loads((ROOT / "results" / "phase2_validation_summary.json").read_text(encoding="utf-8"))
    assert summary["phase"] == "Phase 2"
    assert summary["gate_status"] == "PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE"
    checks = summary["checks"]
    assert len(checks) == 8
    assert all(check["status"] == "PASS" for check in checks)
    ids = {check["id"] for check in checks}
    assert {
        "P2-DATA-01",
        "P2-MODEB-01",
        "P2-CLOSURE-01",
        "P2-STABILITY-01",
        "P2-CLOSURE-02",
        "P2-SCAN-01",
        "P2-UQ-01",
        "P2-IDENT-01",
    } == ids
    headline = summary["headline"]
    assert headline["electrical_only_rank"] == 1
    assert headline["electrical_plus_te_rank"] == 2
    assert headline["registry_domains"] == 6
    assert headline["registry_exclusions"] == 7
    assert "synthetic" in summary["scope"].lower()
    assert any("real" in item.lower() for item in summary["open_items"])


def test_phase3_validation_summary_records_gate_and_scope():
    import json

    summary = json.loads((ROOT / "results" / "phase3_validation_summary.json").read_text(encoding="utf-8"))
    assert summary["phase"] == "Phase 3"
    assert summary["gate_status"] == "PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE"
    checks = summary["checks"]
    assert len(checks) == 8
    assert all(check["status"] == "PASS" for check in checks)
    assert {check["id"] for check in checks} == {
        "P3-WAVEFORM-01",
        "P3-PERIODIC-01",
        "P3-ENERGY-01",
        "P3-PHYSICS-01",
        "P3-EXPORT-01",
        "P3-TREND-01",
        "P3-LIT-01",
        "P3-FINITE-01",
    }
    headline = summary["headline"]
    baseline = headline["baseline"]
    assert baseline["n_periods"] <= 50
    assert baseline["max_closure_relative"] <= 1.0e-5
    assert baseline["pulse_energy_imbalance_relative"] <= 1.0e-5
    assert 0.0 < baseline["see_heating_fraction_of_absorbed_energy"] < 1.0
    assert baseline["peak_metal_ion_fraction_ir"] > baseline["dcms_metal_ion_fraction_reference"]
    assert 0.05 < baseline["max_ir_argon_depletion_fraction"] < 0.9
    assert len(headline["trend_cases"]) == 3
    assert headline["registry_domains"] == 6
    assert headline["registry_exclusions"] == 8
    assert summary["export_summary"]["roundtrip_ok"] is True
    assert summary["export_summary"]["eedf"] is None
    assert "synthetic" in summary["scope"].lower()
    assert any("afterglow" in item.lower() for item in summary["open_items"])
    assert any("real" in item.lower() for item in summary["open_items"])


def test_phase4_validation_summary_records_gate_and_scope():
    import json

    summary = json.loads((ROOT / "results" / "phase4_validation_summary.json").read_text(encoding="utf-8"))
    assert summary["phase"] == "Phase 4"
    assert summary["gate_status"] == "PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE"
    checks = summary["checks"]
    assert len(checks) == 8
    assert all(check["status"] == "PASS" for check in checks)
    assert {check["id"] for check in checks} == {
        "P4-LEGACY-01",
        "P4-BERG-01",
        "P4-N2-01",
        "P4-COUPLING-01",
        "P4-CONSERVATION-01",
        "P4-BOUNDARY-01",
        "P4-INVERSION-01",
        "P4-FINITE-01",
    }
    h = summary["headline"]
    assert h["legacy_fold_max_rel_error"] < 1.0e-9
    assert h["n2_hysteresis_width_sccm"] > 0.0
    assert 2 <= h["coupling_iterations"] <= 25
    assert h["coupling_residual"] <= 1.0e-5
    assert 0.0 < h["coupling_theta_target"] < 1.0
    assert 0.0 < h["coupling_metal_yield_factor"] < 1.0
    assert h["max_plasma_scaled_closure"] < 1.0e-12
    assert h["max_berg_balance_relative"] < 1.0e-12
    assert 0.3 < h["phase3_boundary"]["effective_rarefaction_factor"] < 0.95
    assert h["oes_rank"] == 1
    assert h["registry_domains"] == 6
    assert h["registry_exclusions"] == 8
    assert "synthetic" in summary["scope"].lower()
    assert any("real" in item.lower() for item in summary["open_items"])
    assert any("plasma" in item.lower() or "n2" in item.lower() for item in summary["open_items"])


def test_phase5_validation_summary_records_gate_and_scope():
    import json

    summary = json.loads((ROOT / "results" / "phase5_validation_summary.json").read_text(encoding="utf-8"))
    assert summary["phase"] == "Phase 5"
    assert summary["gate_status"] == "PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE"
    checks = summary["checks"]
    assert len(checks) == 9
    assert all(check["status"] == "PASS" for check in checks)
    assert {check["id"] for check in checks} == {
        "P5-OBS-01",
        "P5-FUSION-01",
        "P5-ASSIM-01",
        "P5-VALID-01",
        "P5-UQ-01",
        "P5-SURROGATE-01",
        "P5-EXPORT-01",
        "P5-OPT-01",
        "P5-FINITE-01",
    }
    h = summary["headline"]
    assert h["rank"] == 3
    assert h["fusion_ranks"] == {"electrical_only": 1, "electrical_plus_oes": 2, "full_fusion": 3}
    assert h["fusion_conditions"]["electrical_only"] == "inf"
    assert 0.5 <= h["heldout_rmse_over_sigma"] <= 1.5
    assert h["surrogate_max_relative_error"] < 0.01
    assert h["surrogate_forward_speedup"] > 100.0
    assert h["assisted_fit_only_speedup"] > 2.0
    assert h["profile_full_fusion_95"]["bounded_lower"] is True
    assert h["profile_electrical_only_95"]["bounded_lower"] is False
    assert 0.75 <= h["uq_mc_to_linear_ratio_range"][0] <= h["uq_mc_to_linear_ratio_range"][1] <= 1.25
    assert h["mode_c_state_manifest"].endswith("ar_al_assimilated_mode_c.json")
    assert h["process_optimization"]["improvement_fraction"] > 0.2
    assert h["registry_domains"] == 6
    assert h["registry_exclusions"] == 8
    assert "synthetic" in summary["scope"].lower()
    assert any("real" in item.lower() for item in summary["open_items"])
    assert any("black-box" in item.lower() or "surrogate" in item.lower() for item in summary["open_items"])


def test_phase6_validation_summary_records_numerical_scope_and_physical_block():
    import json

    summary = json.loads((ROOT / "results" / "phase6_validation_summary.json").read_text(encoding="utf-8"))
    assert summary["phase"] == "Phase 6"
    assert summary["gate_status"] == "PASS_FOR_NUMERICAL_AND_SOFTWARE_SCOPE_PHYSICAL_VALIDATION_BLOCKED"
    checks = summary["checks"]
    assert len(checks) == 9
    assert all(check["status"] == "PASS" for check in checks)
    assert {check["id"] for check in checks} == {
        "P6-DATA-01",
        "P6-AUDIT-01",
        "P6-NUM-01",
        "P6-WAVEFORM-01",
        "P6-CONFIG-01",
        "P6-LIT-01",
        "P6-INTEROP-01",
        "P6-UI-01",
        "P6-ENG-01",
    }
    assert summary["validation_regimes"]["physical_validation"]["status"] == "BLOCKED"
    assert summary["validation_regimes"]["physical_validation"]["physical_validation_performed"] is False
    h = summary["headline"]
    assert h["data_requirements"] >= 20
    assert h["data_assets_all_synthetic"] is True
    assert h["mixed_credibility_status"] == "mixed_synthetic_external_sources"
    assert h["physical_validation_performed"] is False
    assert h["literature_benchmark_status"] == "blocked"
    assert h["literature_synthetic_substitution_rejected"] is True
    assert h["waveform_import_deterministic"] is True
    assert h["waveform_hiPIMS_converged"] is True
    assert h["config_runs_all_valid"] is True
    assert h["external_target_selection_status"] == "mixed_synthetic_external_sources"
    assert h["interop_schema_version"] == "0.1.0"
    assert h["interop_spectral_forward_included"] is False
    assert h["interop_ar_star_excluded_from_spectroscopic"] is True
    assert h["ui_workbench_passed"] is True
    assert h["software_version"] == "0.2.0"
    assert h["ci_matrix_3_11_3_12_3_13"] is True
    assert h["license_file_added"] is True
    assert h["license_decision"] == "MIT"
    assert (ROOT / "LICENSE").is_file()
    assert "MIT License" in (ROOT / "LICENSE").read_text(encoding="utf-8")
    assert (ROOT / "THIRD_PARTY_DATA.md").is_file()
    for relative in (
        "docs/phase6_audit.md",
        "docs/data_requirements.md",
        "docs/validation_phase6.md",
        "docs/workbench.md",
        "docs/license_review.md",
        "docs/interop/arspec_cr_request_v0.1.md",
        "docs/interop/sample_arspec_cr_request_v0.1.json",
        "docs/decisions/ADR-0008-phase6-data-provenance-audit-workflow-and-interop.md",
        "results/phase6_report.md",
        "results/phase6/tables/physics_audit_checks.csv",
        "results/phase6/tables/literature_benchmark_status.json",
        "results/phase6/tables/ui_apptest_summary.json",
        "results/phase6/interop/sample_arspec_cr_request_v0.1.json",
        "results/phase6/configs/config_runs_summary.json",
        "examples/configs/condition_ar_al_dcms_mode_b_v0.1.json",
        "examples/waveforms/hipims_synthetic_waveform_v0.1.csv",
    ):
        assert (ROOT / relative).is_file(), f"missing {relative}"
