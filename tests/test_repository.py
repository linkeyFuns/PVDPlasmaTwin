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
        "docs/decisions/ADR-0001-rename-and-independence.md",
        "docs/decisions/ADR-0002-plasma-state-v0.1.md",
        "docs/decisions/ADR-0003-phase1-scope-and-collaboration.md",
        "docs/decisions/ADR-0004-phase2-metal-and-mode-b.md",
        "docs/decisions/ADR-0005-phase3-irm-waveforms-and-time-resolved-state.md",
        "legacy/README.md",
        "legacy/pvdstatelab/README.md",
        ".github/workflows/ci.yml",
        ".github/pull_request_template.md",
        "scripts/run_validation.py",
        "scripts/run_phase2_validation.py",
        "scripts/run_phase3_validation.py",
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
        "tests/discharge/test_irm.py",
        "tests/discharge/test_irm_solver.py",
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
