"""Tests for PlasmaState JSON manifest + NPZ serialization."""

from __future__ import annotations

import json

import numpy as np
import pytest

from pvdplasmatwin.cli import make_demo_state
from pvdplasmatwin.state import (
    SCHEMA_VERSION,
    PlasmaState,
    Zone,
    load_plasma_state,
    maxwellian_eedf,
    save_plasma_state,
)


def test_roundtrip_transient_state_with_eedf_and_uncertainty(tmp_path):
    te = np.array([[2.5, 2.7], [3.0, 3.2]])
    state = PlasmaState(
        state_id="transient-test",
        mode="B",
        time_s=[0.0, 1.5],
        zones=[Zone("ir", 1.0e-4, target_area_m2=0.005, wall_loss_area_m2=0.01, description="IR"), Zone("bulk", 0.02)],
        species_densities_m3={
            "Ar I": np.array([[1.0e20, 1.0e20], [9.8e19, 9.9e19]]),
            "Ar II": np.array([[1.0e16, 2.0e16], [3.0e16, 4.0e16]]),
            "Ar*": np.array([[1.0e14, 2.0e14], [1.5e14, 2.5e14]]),
        },
        electron_density_m3=np.array([[1.0e16, 2.0e16], [3.0e16, 4.1e16]]),
        electron_temperature_eV=te,
        mean_electron_energy_eV=1.5 * te,
        eedf=maxwellian_eedf(3.0),
        gas_pressure_Pa=np.array([[0.5, 0.5], [0.48, 0.5]]),
        gas_temperature_K=[[300.0, 300.0], [301.0, 300.0]],
        voltage_V=np.array([[-300.0, -300.0], [-320.0, -320.0]]),
        current_A=np.array([[1.0, 1.0], [1.2, 1.2]]),
        absorbed_power_W=np.array([[250.0, 250.0], [300.0, 300.0]]),
        uncertainty={"electron_density_m3": np.full((2, 2), 1.0e14), "species/Ar+": np.full((2, 2), 1.0e13)},
        applicability={"status": "synthetic_test", "validated_domain": None},
        provenance={"producer": "pytest", "created_utc": "2026-12-30T00:00:00Z", "assumptions": ["test only"]},
    )
    manifest_path = save_plasma_state(state, tmp_path / "ps")
    assert manifest_path == tmp_path / "ps.json"
    assert (tmp_path / "ps.npz").exists()

    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    assert manifest["kind"] == "PlasmaState"
    assert manifest["schema_version"] == SCHEMA_VERSION
    assert manifest["arrays_file"] == "ps.npz"
    assert manifest["eedf"]["normalization"].startswith("integral")
    assert [entry["id"] for entry in manifest["species"]] == ["Ar", "Ar+", "Ar*"]

    # Arrays are readable with allow_pickle=False (no pickle execution on load).
    with np.load(tmp_path / "ps.npz", allow_pickle=False) as data:
        assert set(["time_s", "electron_density_m3", "species/Ar+", "eedf/energy_eV"]).issubset(data.files)
        assert data["species/Ar+"].shape == (2, 2)

    loaded = load_plasma_state(manifest_path)
    assert loaded.state_id == state.state_id
    assert loaded.mode == "B"
    assert loaded.schema_version == SCHEMA_VERSION
    assert loaded.zone_ids == ("ir", "bulk")
    assert loaded.zones[0].target_area_m2 == pytest.approx(0.005)
    assert set(loaded.species_ids) == {"Ar", "Ar+", "Ar*"}
    for name in (
        "time_s",
        "electron_density_m3",
        "electron_temperature_eV",
        "mean_electron_energy_eV",
        "gas_pressure_Pa",
        "gas_temperature_K",
        "voltage_V",
        "current_A",
        "absorbed_power_W",
    ):
        assert np.allclose(getattr(loaded, name), getattr(state, name))
    for sid in state.species_ids:
        assert np.allclose(loaded.species_densities_m3[sid], state.species_densities_m3[sid])
    assert np.allclose(loaded.eedf.energy_eV, state.eedf.energy_eV)
    assert np.allclose(loaded.eedf.probability_per_eV, state.eedf.probability_per_eV)
    assert loaded.eedf.source == "maxwellian"
    assert set(loaded.uncertainty) == set(state.uncertainty)
    assert loaded.provenance["producer"] == "pytest"
    loaded.validate()


def test_steady_state_roundtrip_and_directory_path(tmp_path):
    state = make_demo_state()
    out_dir = tmp_path / "state_dir"
    saved = save_plasma_state(state, out_dir / "plasma_state.json")
    loaded_from_file = load_plasma_state(saved)
    loaded_from_dir = load_plasma_state(out_dir)
    assert loaded_from_file.summary()["has_eedf"] is True
    assert loaded_from_dir.summary()["state_id"] == state.state_id
    assert np.allclose(loaded_from_file.electron_density_m3, 1.0e16)


def test_load_rejects_bad_manifest_or_missing_arrays(tmp_path):
    state = make_demo_state()
    manifest_path = save_plasma_state(state, tmp_path / "bad.json")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))

    wrong_kind = dict(manifest, kind="OtherState")
    path_kind = tmp_path / "wrong_kind.json"
    path_kind.write_text(json.dumps(wrong_kind), encoding="utf-8")
    with pytest.raises(ValueError, match="not a PlasmaState manifest"):
        load_plasma_state(path_kind)

    wrong_version = dict(manifest, schema_version="9.9.9")
    path_version = tmp_path / "wrong_version.json"
    path_version.write_text(json.dumps(wrong_version), encoding="utf-8")
    with pytest.raises(ValueError, match="unsupported PlasmaState schema_version"):
        load_plasma_state(path_version)

    (tmp_path / "bad.npz").unlink()
    with pytest.raises(FileNotFoundError, match="arrays file not found"):
        load_plasma_state(manifest_path)
    with pytest.raises(FileNotFoundError):
        load_plasma_state(tmp_path / "missing.json")


def test_save_rejects_non_json_extension(tmp_path):
    with pytest.raises(ValueError, match="must end with .json"):
        save_plasma_state(make_demo_state(), tmp_path / "state.txt")
