"""Tests for Phase 6 data credibility classification and external asset loading."""

from __future__ import annotations

import hashlib
import json

import pytest

from pvdplasmatwin.data import (
    SOURCE_CLASSES,
    UNCLASSIFIED_EXTERNAL,
    combine_credibility,
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    load_target_manifest,
    portable_manifest_path,
    rate_dataset_credential,
    source_class_from_origin,
    target_credential,
    validate_source_class,
)
from pvdplasmatwin.discharge import build_mode_b_model, solve_steady_metal
from pvdplasmatwin.export import metal_steady_to_plasma_state


def test_source_class_vocabulary_and_legacy_fallback():
    assert SOURCE_CLASSES == ("synthetic", "evaluated", "literature", "theoretical", "experimental", "calibrated")
    assert source_class_from_origin("synthetic") == "synthetic"
    assert source_class_from_origin("published_fit") == "calibrated"
    assert source_class_from_origin("external") == UNCLASSIFIED_EXTERNAL
    assert validate_source_class("literature") == "literature"
    with pytest.raises(ValueError):
        validate_source_class("validated")


def test_bundled_assets_are_synthetic_and_portable():
    ar = load_bundled_synthetic_dataset()
    metal = load_bundled_synthetic_metal_dataset()
    target = get_bundled_synthetic_target("Al")
    assert ar.source_class == "synthetic" and metal.source_class == "synthetic"
    assert target.source_class == "synthetic"
    cred = combine_credibility(
        [rate_dataset_credential(ar), rate_dataset_credential(metal), target_credential(target)]
    )
    assert cred["status"] == "synthetic_benchmark"
    assert cred["all_synthetic"] is True and cred["contains_synthetic"] is True
    assert cred["support_level"] == "synthetic_only"
    assert cred["validated_domain"] is None
    manifest_ref = cred["components"][0]["manifest_path"]
    assert manifest_ref.startswith("package://pvdplasmatwin/data/")
    assert portable_manifest_path(ar.manifest_path) == manifest_ref


def test_mixed_synthetic_and_external_never_labeled_model_output():
    synthetic = {"component": "rate_dataset", "dataset_id": "s", "origin": "synthetic", "source_class": "synthetic"}
    external = {"component": "rate_dataset", "dataset_id": "e", "origin": "external", "source_class": "literature"}
    mixed = combine_credibility([synthetic, external])
    assert mixed["status"] == "mixed_synthetic_external_sources"
    assert mixed["contains_synthetic"] is True
    assert mixed["mixed_sources"] is True
    assert mixed["validated_domain"] is None
    assert "not_real_physics_validated" in mixed["support_level"]
    assert "model_output" not in mixed["status"]
    all_ext = combine_credibility([external])
    assert all_ext["status"] == "external_data_model_output"
    assert all_ext["contains_synthetic"] is False
    unclassified = combine_credibility(
        [{"component": "x", "dataset_id": "u", "origin": "external", "source_class": UNCLASSIFIED_EXTERNAL}]
    )
    assert unclassified["status"] == "external_unclassified_sources"


def test_mixed_export_includes_target_and_records_credibility(tmp_path):
    bundled_ar = load_bundled_synthetic_dataset()
    data_path = tmp_path / "test_ar.data.json"
    source_data = (bundled_ar.manifest_path.parent / bundled_ar.files[0]["path"]).resolve()
    data_doc = json.loads(source_data.read_text(encoding="utf-8"))
    data_doc["dataset_id"] = "test_external_placeholder_rates"
    data_path.write_text(json.dumps(data_doc, ensure_ascii=False, indent=2), encoding="utf-8")
    data_hash = hashlib.sha256(data_path.read_bytes()).hexdigest()
    manifest = {
        "manifest_version": "0.1.0",
        "dataset_id": "test_external_placeholder_rates",
        "description": "TEST-ONLY placeholder copied from synthetic benchmark to test mixed credibility; not physical data.",
        "origin": "external",
        "source_class": "theoretical",
        "redistributable": True,
        "license": {"name": "test-only"},
        "species_ids": ["Ar", "Ar+"],
        "validity": {"electron_temperature_eV": [1.0, 5.0]},
        "sources": [{"source_id": "test-only", "notes": "unit-test placeholder, not a real dataset"}],
        "files": [{"path": data_path.name, "sha256": data_hash, "redistributable": True}],
    }
    manifest_path = tmp_path / "test_external.manifest.json"
    manifest_path.write_text(json.dumps(manifest), encoding="utf-8")
    from pvdplasmatwin.data import load_rate_dataset

    external_placeholder = load_rate_dataset(manifest_path)
    assert external_placeholder.source_class == "theoretical"
    metal = load_bundled_synthetic_metal_dataset()
    target = get_bundled_synthetic_target("Al")
    model, _, _ = build_mode_b_model(
        external_placeholder,
        metal,
        target,
        voltage_V=-350.0,
        current_A=2.0,
        target_area_m2=0.005,
        volume_m3=0.01,
        effective_wall_loss_area_m2=0.05,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=50.0,
        metal_loss_frequency_per_s=200.0,
        power_coupling_efficiency=0.7,
        edge_to_center_ratio=0.5,
        target_edge_to_center_ratio=0.92,
    )
    steady = solve_steady_metal(model)
    state = metal_steady_to_plasma_state(
        model, steady, mode="B", voltage_V=-350.0, current_A=2.0, power_coupling_efficiency=0.7
    )
    assert state.applicability["status"] == "mixed_synthetic_external_sources"
    credibility = state.applicability["data_credibility"]
    classes = {item["source_class"] for item in credibility["components"]}
    assert classes == {"theoretical", "synthetic"}
    assert credibility["contains_synthetic"] is True
    # Target provenance is included in the combined components.
    assert any(item["component"] == "metal_target" for item in credibility["components"])
    assert state.applicability["physical_validation"]["status"] == "not_validated"


def test_external_target_manifest_loading_and_license_gate(tmp_path):
    base = get_bundled_synthetic_target("Al").to_dict()
    for key in ("source_class", "origin", "dataset_id", "license", "sources", "notes"):
        base.pop(key, None)
    payload = {
        "manifest_version": "0.1.0",
        "dataset_id": "test_external_targets",
        "description": "Test-only target manifest placeholder; synthetic numerical values, not real material data.",
        "origin": "external",
        "source_class": "literature",
        "redistributable": True,
        "license": {"name": "test-only"},
        "sources": [{"source_id": "test-only", "notes": "unit-test fixture only"}],
        "targets": {"Al": base},
    }
    path = tmp_path / "targets.json"
    path.write_text(json.dumps(payload), encoding="utf-8")
    loaded = load_target_manifest(path)
    target = loaded["Al"]
    assert target.source_class == "literature"
    assert target.dataset_id == "test_external_targets"
    assert target.license == {"name": "test-only"}
    assert target.sources[0]["source_id"] == "test-only"

    restricted = dict(payload, redistributable=False)
    path.write_text(json.dumps(restricted), encoding="utf-8")
    with pytest.raises(ValueError, match="non-redistributable"):
        load_target_manifest(path)
    loaded_restricted = load_target_manifest(path, allow_restricted_local=True)
    assert loaded_restricted["Al"].source_class == "literature"

    bad = dict(payload, source_class="validated")
    path.write_text(json.dumps(bad), encoding="utf-8")
    with pytest.raises(ValueError):
        load_target_manifest(path)
