"""Tests for the synthetic Phase 2 metal rate/target data assets."""

from __future__ import annotations

import math

import pytest

from pvdplasmatwin.data import (
    BUNDLED_SYNTHETIC_METAL_MANIFEST,
    BUNDLED_SYNTHETIC_TARGETS_MANIFEST,
    MetalTarget,
    bundled_metal_manifest_path,
    bundled_targets_manifest_path,
    get_bundled_synthetic_target,
    load_bundled_synthetic_metal_dataset,
    load_bundled_synthetic_targets,
)
from pvdplasmatwin.data.rates import sha256_file


def test_bundled_metal_dataset_loads_and_is_marked_synthetic():
    dataset = load_bundled_synthetic_metal_dataset()
    assert dataset.dataset_id == "ar_metal_synthetic_rate_benchmark_v0.1"
    assert dataset.origin == "synthetic"
    assert dataset.redistributable is True
    assert set(dataset.processes) == {"al_ionization", "cu_ionization"}
    assert set(dataset.species_ids) == {"Al", "Al+", "Cu", "Cu+"}
    assert dataset.validity["electron_temperature_eV"] == [1.0, 5.0]
    manifest_path = bundled_metal_manifest_path()
    assert manifest_path.name == BUNDLED_SYNTHETIC_METAL_MANIFEST
    assert dataset.files[0]["sha256"] == sha256_file(manifest_path.parent.parent / "rates" / "ar_metal_synthetic_rate_benchmark_v0.1.data.json")
    for process in dataset.processes.values():
        assert process.kind == "ionization"
        assert process.energy_loss_eV == pytest.approx(process.threshold_eV)
        assert process.energy_loss_eV > 0.0
        assert process.cross_section_m2[0] == pytest.approx(0.0, abs=1.0e-30)
        assert process.cross_section_m2[-1] > 0.0
    assert dataset.processes["al_ionization"].threshold_eV == pytest.approx(5.99)
    assert dataset.processes["cu_ionization"].threshold_eV == pytest.approx(7.73)


def test_bundled_metal_rate_coefficients_positive_and_increasing():
    dataset = load_bundled_synthetic_metal_dataset()
    low = dataset.maxwellian_rate_coefficients(2.0, n_points=400)
    high = dataset.maxwellian_rate_coefficients(4.0, n_points=400)
    for pid in ("al_ionization", "cu_ionization"):
        assert low[pid] > 0.0
        assert high[pid] > low[pid]


def test_bundled_targets_load_synthetic_and_map_species():
    targets = load_bundled_synthetic_targets()
    assert set(targets) == {"Al", "Cu"}
    assert bundled_targets_manifest_path().name == BUNDLED_SYNTHETIC_TARGETS_MANIFEST
    assert targets["Al"].neutral_species_id == "Al"
    assert targets["Al"].ion_species_id == "Al+"
    assert targets["Al"].ionization_process_id == "al_ionization"
    assert targets["Cu"].neutral_species_id == "Cu"
    assert targets["Cu"].ion_species_id == "Cu+"
    assert targets["Cu"].ionization_process_id == "cu_ionization"
    for target in targets.values():
        assert target.origin == "synthetic"
        assert target.molar_mass_kg_mol > 0.0
        assert target.to_dict()["origin"] == "synthetic"
    assert get_bundled_synthetic_target("Al") == targets["Al"]
    with pytest.raises(KeyError):
        get_bundled_synthetic_target("Ti")


def test_target_yield_and_see_closures():
    target = get_bundled_synthetic_target("Al")
    assert target.sputter_yield(0.0) == 0.0
    assert target.sputter_yield(target.sputter_threshold_eV) == 0.0
    assert target.sputter_yield(target.sputter_reference_energy_eV) == pytest.approx(target.sputter_yield_ref)
    assert target.sputter_yield(600.0) > target.sputter_yield(300.0)
    assert target.secondary_electron_yield(0.0) == 0.0
    assert target.secondary_electron_yield(target.gamma_see_reference_energy_eV) == pytest.approx(target.gamma_see_ref)
    assert target.secondary_electron_yield(1.0e6) == pytest.approx(target.gamma_see_max)
    with pytest.raises(ValueError):
        target.sputter_yield(-1.0)
    with pytest.raises(ValueError):
        target.secondary_electron_yield(-1.0)
    with pytest.raises(ValueError):
        target.sputter_yield(math.inf)


def test_metal_target_validation():
    base = get_bundled_synthetic_target("Al").to_dict()
    with pytest.raises(ValueError):
        MetalTarget(**{**base, "element": "Cu"})
    with pytest.raises(ValueError):
        MetalTarget(**{**base, "molar_mass_kg_mol": 0.0})
    with pytest.raises(ValueError):
        MetalTarget(**{**base, "sputter_threshold_eV": 300.0})
    with pytest.raises(ValueError):
        MetalTarget(**{**base, "gamma_see_ref": 0.9, "gamma_see_max": 0.5})
    with pytest.raises(ValueError):
        MetalTarget(**{**base, "ionization_process_id": "  "})
