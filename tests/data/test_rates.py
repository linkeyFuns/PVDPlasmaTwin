"""Tests for W1 rate data: manifests, hashes, licenses and Maxwellian integration."""

from __future__ import annotations

import json
from pathlib import Path
import shutil

import numpy as np
import pytest

from pvdplasmatwin.data import (
    RateDataError,
    RateDataHashError,
    RateDataLicenseError,
    RateIntegrationWarning,
    RateProcess,
    bundled_manifest_path,
    load_bundled_synthetic_dataset,
    load_rate_dataset,
    maxwell_rate_analytic_step,
    maxwellian_rate_coefficient,
    rate_coefficient_from_eedf,
)
from pvdplasmatwin.data.rates import RATE_MANIFEST_VERSION
from pvdplasmatwin.state import EEDF, maxwellian_eedf


def copy_bundled_dataset(tmp_path: Path) -> tuple[Path, Path]:
    """Copy bundled manifest + data preserving relative layout; return (manifest, data)."""
    source_manifest = bundled_manifest_path()
    source_root = source_manifest.parents[1]  # .../data
    shutil.copytree(source_root / "manifests", tmp_path / "manifests")
    shutil.copytree(source_root / "rates", tmp_path / "rates")
    manifest = tmp_path / "manifests" / source_manifest.name
    data = tmp_path / "rates" / "ar_synthetic_rate_benchmark_v0.1.data.json"
    return manifest, data


def test_bundled_synthetic_dataset_loads_with_verified_hash_and_metadata():
    dataset = load_bundled_synthetic_dataset()
    assert dataset.dataset_id == "ar_synthetic_rate_benchmark_v0.1"
    assert dataset.origin == "synthetic"
    assert dataset.redistributable is True
    assert dataset.manifest_version == RATE_MANIFEST_VERSION
    assert dataset.species_ids == ("Ar", "Ar+")
    assert list(dataset.processes) == [
        "ar_elastic_momentum_transfer",
        "ar_excitation_lumped",
        "ar_ionization",
    ]
    assert dataset.files and all(len(entry["sha256"]) == 64 for entry in dataset.files)
    assert dataset.validity["electron_temperature_eV"] == [1.0, 5.0]
    assert dataset.sources and dataset.sources[0]["source_id"] == "pvdplasmatwin-builtin-synthetic"
    # Hashed data files must be LF-normalised so Windows/Linux checkouts share one sha256.
    data_path = (Path(dataset.manifest_path).parent / dataset.files[0]["path"]).resolve()
    assert b"\r\n" not in data_path.read_bytes()
    from pvdplasmatwin.data import sha256_file

    assert sha256_file(data_path) == dataset.files[0]["sha256"]
    for process in dataset.processes.values():
        assert np.all(np.diff(process.energy_eV) > 0.0)
        assert np.all(process.cross_section_m2 >= 0.0)
    with pytest.raises(KeyError, match="unknown process"):
        dataset.process("does_not_exist")


def test_bundled_dataset_rates_are_positive_and_physical_trends_hold_in_synthetic_domain():
    dataset = load_bundled_synthetic_dataset()
    te_values = [1.0, 2.0, 3.0, 4.0, 5.0]
    curves = dataset.maxwellian_rate_curves(te_values)
    assert set(curves) == set(dataset.processes)
    for process_id, values in curves.items():
        assert values.shape == (5,)
        assert np.all(np.isfinite(values)) and np.all(values > 0.0)
    # Thresholded inelastic processes rise strongly with Te; elastic dominates in this synthetic set.
    assert np.all(np.diff(curves["ar_ionization"]) > 0.0)
    assert np.all(np.diff(curves["ar_excitation_lumped"]) > 0.0)
    for te in te_values:
        rates = dataset.maxwellian_rate_coefficients(te)
        assert rates["ar_elastic_momentum_transfer"] > rates["ar_excitation_lumped"] > 0.0
        assert rates["ar_ionization"] > 0.0
        if te <= 4.0:
            # In this synthetic set the lumped excitation prefactor dominates near threshold.
            assert rates["ar_excitation_lumped"] > rates["ar_ionization"]
        else:
            # At high Te the larger synthetic ionization prefactor overtakes the lower threshold.
            assert rates["ar_ionization"] > rates["ar_excitation_lumped"]


def test_maxwellian_integrator_matches_closed_form_constant_step_cross_section():
    threshold = 15.76
    sigma0 = 3.0e-20
    # Include a knot exactly at the threshold so the step is resolved by the table.
    e_tab = np.concatenate([[0.0], np.linspace(threshold, 200.0, 4001)])
    sigma = np.where(e_tab >= threshold, sigma0, 0.0)
    process = RateProcess(
        process_id="step_test",
        kind="ionization",
        reaction="e + Ar -> Ar+ + 2e (test)",
        threshold_eV=threshold,
        energy_loss_eV=threshold,
        energy_loss_rule="constant",
        energy_eV=e_tab,
        cross_section_m2=sigma,
        interpolation="linear",
    )
    for te in (1.0, 2.0, 3.0, 5.0):
        numeric = maxwellian_rate_coefficient(process, te, n_points=2000)
        analytic = maxwell_rate_analytic_step(te, threshold, sigma0)
        # abs=0 is essential for these ~1e-20..1e-15 rates; pytest.approx's default abs would mask errors.
        assert numeric == pytest.approx(analytic, rel=2.0e-3, abs=0.0)
        eedf = maxwellian_eedf(te, n_points=2000)
        assert rate_coefficient_from_eedf(process, eedf) == pytest.approx(numeric, rel=1e-12, abs=0.0)
    # Below-threshold rate is exponentially tiny but non-negative.
    low = maxwellian_rate_coefficient(process, 0.2, n_points=1200)
    assert 0.0 <= low < 1e-12 * maxwellian_rate_coefficient(process, 3.0, n_points=1200)


def test_rate_integrator_uses_eedf_probability_density_and_log_log_interpolation():
    process = RateProcess(
        process_id="power_law",
        kind="excitation_lumped",
        reaction="e + Ar -> e + Ar* (test)",
        threshold_eV=2.0,
        energy_loss_eV=2.0,
        energy_loss_rule="constant",
        energy_eV=np.array([2.0, 4.0, 8.0, 16.0]),
        cross_section_m2=np.array([1.0e-21, 2.0e-21, 4.0e-21, 8.0e-21]),
        interpolation="log_log",
    )
    # sigma ~ E^1 in log-log space between tabulated knots.
    query = np.array([2.0, 3.0, 4.0, 6.0, 8.0, 6.0])
    sigma = process.cross_section_on_grid(query)
    assert sigma[0] == pytest.approx(1.0e-21, rel=1e-12, abs=0.0)
    assert sigma[1] == pytest.approx(1.5e-21, rel=1e-12, abs=0.0)
    assert sigma[2] == pytest.approx(2.0e-21, rel=1e-12, abs=0.0)
    assert sigma[3] == pytest.approx(3.0e-21, rel=1e-12, abs=0.0)
    assert sigma[4] == pytest.approx(4.0e-21, rel=1e-12, abs=0.0)
    assert process.cross_section_on_grid([0.0, 1.99, 100.0]).tolist() == [0.0, 0.0, 0.0]

    # A custom normalised EEDF (delta-like narrow distribution near 3 eV) gives k ~ sigma(3)*v(3).
    energy = np.linspace(0.0, 5.0, 1001)
    probability = np.exp(-((energy - 3.0) / 0.05) ** 2)
    probability = probability / np.trapezoid(probability, energy)
    eedf = EEDF(energy, probability)
    rate = rate_coefficient_from_eedf(process, eedf)
    from pvdplasmatwin.data.rates import ELECTRON_MASS_KG, ELEMENTARY_CHARGE_C

    expected = (1.5e-21) * np.sqrt(2.0 * 3.0 * ELEMENTARY_CHARGE_C / ELECTRON_MASS_KG)
    assert rate == pytest.approx(float(expected), rel=2.0e-2, abs=0.0)


def test_rate_integrator_warns_when_cross_section_table_misses_eedf_tail():
    e_tab = np.linspace(5.0, 20.0, 60)
    process = RateProcess(
        process_id="short_table",
        kind="excitation_lumped",
        reaction="test",
        threshold_eV=5.0,
        energy_loss_eV=5.0,
        energy_loss_rule="constant",
        energy_eV=e_tab,
        cross_section_m2=np.full_like(e_tab, 1.0e-20),
        interpolation="linear",
    )
    with pytest.warns(RateIntegrationWarning, match="cross-section table ends"):
        maxwellian_rate_coefficient(process, 3.0, n_points=600)
    # No warning when the table safely covers the EEDF range.
    e_long = np.linspace(5.0, 200.0, 200)
    long_process = RateProcess(
        "long_table", "excitation_lumped", "test", 5.0, 5.0, "constant", e_long, np.full_like(e_long, 1e-20), "linear"
    )
    import warnings

    with warnings.catch_warnings(record=True) as record:
        warnings.simplefilter("always")
        maxwellian_rate_coefficient(long_process, 3.0)
    assert not [w for w in record if issubclass(w.category, RateIntegrationWarning)]


@pytest.mark.parametrize(
    "overrides",
    [
        {"process_id": " "},
        {"kind": "unknown_kind"},
        {"kind": "elastic_momentum_transfer", "energy_loss_rule": "constant", "energy_loss_eV": 1.0},
        {"kind": "ionization", "energy_loss_rule": "constant", "energy_loss_eV": 0.0},
        {"energy_loss_rule": "not_a_rule"},
        {"interpolation": "cubic"},
        {"threshold_eV": -1.0},
        {"threshold_eV": 300.0},
        {"energy_eV": [1.0, 1.0, 2.0], "cross_section_m2": [1e-20, 1e-20, 1e-20]},
        {"cross_section_m2": [-1.0, 1.0]},
        {"cross_section_m2": [0.0, 0.0]},
        {"energy_eV": [1.0], "cross_section_m2": [1.0]},
    ],
)
def test_invalid_process_definitions_are_rejected(overrides):
    payload = dict(
        process_id="p",
        kind="excitation_lumped",
        reaction="e + Ar -> e + Ar*",
        threshold_eV=2.0,
        energy_loss_eV=2.0,
        energy_loss_rule="constant",
        energy_eV=[2.0, 3.0, 4.0],
        cross_section_m2=[0.0, 1.0e-21, 2.0e-21],
        interpolation="linear",
    )
    payload.update(overrides)
    with pytest.raises(RateDataError):
        RateProcess(**payload)


def test_manifest_hash_tampering_is_detected(tmp_path):
    manifest_path, data_path = copy_bundled_dataset(tmp_path)
    dataset = load_rate_dataset(manifest_path)
    assert dataset.dataset_id == "ar_synthetic_rate_benchmark_v0.1"
    data_path.write_text(data_path.read_text(encoding="utf-8") + " ", encoding="utf-8")
    with pytest.raises(RateDataHashError, match="sha256 mismatch"):
        load_rate_dataset(manifest_path)
    # Hash verification can be explicitly skipped for inspection, not for production loads.
    assert load_rate_dataset(manifest_path, verify_hash=False).dataset_id == dataset.dataset_id


def test_manifest_license_gate_and_structure_validation(tmp_path):
    manifest_path, _ = copy_bundled_dataset(tmp_path)
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    restricted = dict(manifest, redistributable=False)
    restricted["files"] = [dict(manifest["files"][0], redistributable=False)]
    manifest_path.write_text(json.dumps(restricted), encoding="utf-8")
    with pytest.raises(RateDataLicenseError, match="non-redistributable"):
        load_rate_dataset(manifest_path)
    assert load_rate_dataset(manifest_path, allow_restricted_local=True).origin == "synthetic"

    absolute = dict(manifest)
    absolute["files"] = [dict(manifest["files"][0], path=str(tmp_path / "rates" / "ar_synthetic_rate_benchmark_v0.1.data.json"))]
    manifest_path.write_text(json.dumps(absolute), encoding="utf-8")
    with pytest.raises(RateDataError, match="relative"):
        load_rate_dataset(manifest_path)

    bad_version = dict(manifest, manifest_version="9.9.9")
    manifest_path.write_text(json.dumps(bad_version), encoding="utf-8")
    with pytest.raises(RateDataError, match="manifest_version"):
        load_rate_dataset(manifest_path)

    bad_hash = dict(manifest)
    bad_hash["files"] = [dict(manifest["files"][0], sha256="xyz")]
    manifest_path.write_text(json.dumps(bad_hash), encoding="utf-8")
    with pytest.raises(RateDataError, match="hex digest"):
        load_rate_dataset(manifest_path)

    missing = dict(manifest)
    missing["files"] = [dict(manifest["files"][0], path="../rates/missing.json")]
    manifest_path.write_text(json.dumps(missing), encoding="utf-8")
    with pytest.raises(RateDataError, match="not found"):
        load_rate_dataset(manifest_path)

    with pytest.raises(RateDataError, match="manifest not found"):
        load_rate_dataset(tmp_path / "nope.json")
