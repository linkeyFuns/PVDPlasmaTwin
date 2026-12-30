"""CLI smoke and contract tests."""

from __future__ import annotations

import json

from pvdplasmatwin.cli import main


def test_cli_info_reports_schema_and_independence(capsys):
    assert main(["info"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["package"] == "pvdplasmatwin"
    assert payload["plasma_state_schema"] == "0.1.0"
    assert payload["phase1_required_species"] == ["Ar", "Ar+"]
    assert payload["phase1_optional_species"] == ["Ar*"]
    assert "none" in payload["arspec_dependency"]


def test_cli_demo_state_and_validate_state(tmp_path, capsys):
    manifest = tmp_path / "demo_state.json"
    assert main(["demo-state", "--output", str(manifest)]) == 0
    out = json.loads(capsys.readouterr().out)
    assert out["summary"]["state_id"] == "demo-synthetic-ar-steady"
    assert manifest.exists() and manifest.with_suffix(".npz").exists()

    assert main(["validate-state", str(manifest)]) == 0
    summary = json.loads(capsys.readouterr().out)
    assert summary["n_times"] == 1
    assert summary["species_ids"] == ["Ar", "Ar+", "Ar*"]
    assert summary["has_eedf"] is True
    assert summary["applicability"]["status"] == "demo_only"


def test_cli_validate_state_missing_file_returns_error_code(tmp_path, capsys):
    assert main(["validate-state", str(tmp_path / "missing.json")]) == 2
    captured = capsys.readouterr()
    assert "error:" in captured.err
    assert captured.out == ""
