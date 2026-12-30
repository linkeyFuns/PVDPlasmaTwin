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


def test_cli_rates_defaults_to_bundled_synthetic_dataset(capsys):
    assert main(["rates", "--te", "2", "3", "--n-points", "300"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["dataset_id"] == "ar_synthetic_rate_benchmark_v0.1"
    assert payload["origin"] == "synthetic"
    assert payload["redistributable"] is True
    assert [p["process_id"] for p in payload["processes"]] == [
        "ar_elastic_momentum_transfer",
        "ar_excitation_lumped",
        "ar_ionization",
    ]
    rates = payload["maxwellian_rate_coefficients_m3_s"]
    assert set(rates) == {"2", "3"}
    assert set(rates["3"]) == {
        "ar_elastic_momentum_transfer",
        "ar_excitation_lumped",
        "ar_ionization",
    }
    assert rates["3"]["ar_ionization"] > rates["2"]["ar_ionization"] > 0.0
    assert rates["3"]["ar_elastic_momentum_transfer"] > 0.0


def test_cli_info_includes_rate_manifest_versions(capsys):
    assert main(["info"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["rate_manifest_version"] == "0.1.0"
    assert payload["rate_data_version"] == "0.1.0"
