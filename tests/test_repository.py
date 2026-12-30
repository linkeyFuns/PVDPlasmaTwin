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
        "docs/decisions/ADR-0001-rename-and-independence.md",
        "docs/decisions/ADR-0002-plasma-state-v0.1.md",
        "docs/decisions/ADR-0003-phase1-scope-and-collaboration.md",
        "legacy/README.md",
        "legacy/pvdstatelab/README.md",
        ".github/workflows/ci.yml",
        ".github/pull_request_template.md",
        "scripts/run_validation.py",
        "results/phase1_report.md",
        "results/validation_summary.json",
        "results/figures/fig_rate_validation.png",
        "results/figures/fig_steady_scans.png",
        "results/figures/fig_transient_step.png",
        "results/figures/fig_solver_sensitivity.png",
    ):
        assert (ROOT / relative).is_file(), f"missing {relative}"


def test_phase1_package_scope_is_limited_to_ar_species():
    # Reserved metal species may exist in the registry, but the Phase 1 gate
    # helper must keep them disabled until Phase 2 is approved.
    from pvdplasmatwin.state import phase1_species_issues

    assert phase1_species_issues(["Ar", "Ar+", "Ar*"]) == []
    assert phase1_species_issues(["Ar", "Ar+", "Al"]) != []
