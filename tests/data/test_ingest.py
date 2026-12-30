"""Tests for local ingestion of external/restricted rate tables."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from pvdplasmatwin.cli import main
from pvdplasmatwin.data import (
    RateDataError,
    RateDataLicenseError,
    ingest_rate_dataset,
    load_rate_dataset,
    sha256_file,
)


def write_csv(path: Path, rows: list[tuple[float, float]] | None = None) -> None:
    if rows is None:
        energies = np.linspace(2.0, 60.0, 59)
        rows = [(float(e), float(1.0e-21 * (1.0 - 2.0 / e))) for e in energies[1:]]
    lines = ["energy_eV,cross_section_m2"] + [f"{e:.12g},{s:.12g}" for e, s in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def make_spec(tmp_path: Path, *, redistributable: bool = True, dataset_id: str = "local_test_rates") -> Path:
    write_csv(tmp_path / "ionization.csv")
    spec = {
        "spec_version": "0.1.0",
        "dataset_id": dataset_id,
        "description": "Local ingest test dataset",
        "origin": "external" if not redistributable else "synthetic",
        "redistributable": redistributable,
        "license": {"name": "test-only", "notes": "unit test"},
        "species_ids": ["Ar", "Ar+"],
        "validity": {"electron_temperature_eV": [1.0, 5.0]},
        "sources": [{"source_id": "unit-test", "version": "0.1", "access_date": "2026-12-30"}],
        "processes": [
            {
                "process_id": "test_ionization",
                "kind": "ionization",
                "reaction": "e + Ar -> Ar+ + 2e",
                "threshold_eV": 2.0,
                "energy_loss_eV": 2.0,
                "energy_loss_rule": "constant",
                "interpolation": "log_log",
                "csv": "ionization.csv",
            }
        ],
    }
    spec_path = tmp_path / "ingest_spec.json"
    spec_path.write_text(json.dumps(spec, indent=2), encoding="utf-8")
    return spec_path


def test_ingest_redistributable_dataset_roundtrip(tmp_path):
    spec = make_spec(tmp_path, redistributable=True)
    out_dir = tmp_path / "generated_rates"
    manifest = ingest_rate_dataset(spec, out_dir)
    assert manifest.is_file() and (out_dir / "local_test_rates.data.json").is_file()
    assert b"\r\n" not in (out_dir / "local_test_rates.data.json").read_bytes()
    assert b"\r\n" not in manifest.read_bytes()
    manifest_doc = json.loads(manifest.read_text(encoding="utf-8"))
    assert manifest_doc["dataset_id"] == "local_test_rates"
    assert manifest_doc["origin"] == "synthetic"
    assert manifest_doc["redistributable"] is True
    assert manifest_doc["files"][0]["sha256"] == sha256_file(out_dir / "local_test_rates.data.json")

    dataset = load_rate_dataset(manifest)
    assert dataset.dataset_id == "local_test_rates"
    assert list(dataset.processes) == ["test_ionization"]
    process = dataset.process("test_ionization")
    assert process.threshold_eV == pytest.approx(2.0)
    assert process.energy_loss_eV == pytest.approx(2.0)
    rates = dataset.maxwellian_rate_coefficients(3.0)
    assert rates["test_ionization"] > 0.0


def test_restricted_ingest_requires_data_local_and_explicit_load_flag(tmp_path):
    spec = make_spec(tmp_path, redistributable=False, dataset_id="restricted_rates")
    with pytest.raises(RateDataLicenseError, match="data_local"):
        ingest_rate_dataset(spec, tmp_path / "public_out")
    assert not (tmp_path / "public_out").exists()

    manifest = ingest_rate_dataset(spec, tmp_path / "data_local" / "rates")
    manifest_doc = json.loads(manifest.read_text(encoding="utf-8"))
    assert manifest_doc["redistributable"] is False
    assert manifest_doc["origin"] == "external"
    with pytest.raises(RateDataLicenseError, match="non-redistributable"):
        load_rate_dataset(manifest)
    dataset = load_rate_dataset(manifest, allow_restricted_local=True)
    assert dataset.dataset_id == "restricted_rates"
    assert dataset.redistributable is False


def test_ingest_cli_respects_restricted_location_guards(tmp_path, capsys):
    spec = make_spec(tmp_path, redistributable=False, dataset_id="cli_restricted")
    public_out = tmp_path / "public_rates"
    assert main(["ingest-rates", "--spec", str(spec), "--output-dir", str(public_out)]) == 2
    assert "data_local" in capsys.readouterr().err

    local_out = tmp_path / "data_local" / "rates"
    assert main(["ingest-rates", "--spec", str(spec), "--output-dir", str(local_out)]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["dataset_id"] == "cli_restricted"
    assert payload["redistributable"] is False
    assert Path(payload["manifest"]).is_file()

    # Explicit override allows a non-data_local destination (still non-redistributable).
    other_out = tmp_path / "elsewhere"
    assert (
        main(
            [
                "ingest-rates",
                "--spec",
                str(spec),
                "--output-dir",
                str(other_out),
                "--allow-restricted-elsewhere",
            ]
        )
        == 0
    )
    assert (other_out / "cli_restricted.manifest.json").is_file()


@pytest.mark.parametrize(
    ("csv_text", "message"),
    [
        ("energy_eV,wrong_column\n1,2\n", "missing columns"),
        ("energy_eV,cross_section_m2\n1,abc\n", "non-numeric"),
        ("energy_eV,cross_section_m2\n1,nan\n", "non-finite"),
        ("energy_eV,cross_section_m2\n", "at least two"),
    ],
)
def test_ingest_rejects_bad_csv(tmp_path, csv_text, message):
    spec = make_spec(tmp_path)
    (tmp_path / "ionization.csv").write_text(csv_text, encoding="utf-8")
    with pytest.raises(RateDataError, match=message):
        ingest_rate_dataset(spec, tmp_path / "out")


def test_ingest_rejects_invalid_specs(tmp_path):
    spec = make_spec(tmp_path)
    spec_doc = json.loads(spec.read_text(encoding="utf-8"))

    bad_version = dict(spec_doc, spec_version="9.9.9")
    spec.write_text(json.dumps(bad_version), encoding="utf-8")
    with pytest.raises(RateDataError, match="spec_version"):
        ingest_rate_dataset(spec, tmp_path / "out")

    missing = dict(spec_doc)
    missing.pop("license")
    spec.write_text(json.dumps(missing), encoding="utf-8")
    with pytest.raises(RateDataError, match="missing required field"):
        ingest_rate_dataset(spec, tmp_path / "out")

    bad_id = dict(spec_doc, dataset_id="../escape")
    spec.write_text(json.dumps(bad_id), encoding="utf-8")
    with pytest.raises(RateDataError, match="dataset_id"):
        ingest_rate_dataset(spec, tmp_path / "out")

    absolute_csv = dict(spec_doc)
    absolute_csv["processes"] = [dict(spec_doc["processes"][0], csv=str(tmp_path / "ionization.csv"))]
    spec.write_text(json.dumps(absolute_csv), encoding="utf-8")
    with pytest.raises(RateDataError, match="relative"):
        ingest_rate_dataset(spec, tmp_path / "out")

    duplicate = dict(spec_doc)
    duplicate["processes"] = [spec_doc["processes"][0], spec_doc["processes"][0]]
    spec.write_text(json.dumps(duplicate), encoding="utf-8")
    with pytest.raises(RateDataError, match="duplicate process_id"):
        ingest_rate_dataset(spec, tmp_path / "out")
