"""Tests for standardized configuration files and reproducible case workflow."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from pvdplasmatwin.cli import main
from pvdplasmatwin.state import load_plasma_state
from pvdplasmatwin.workflows import (
    ConfigError,
    ConditionConfig,
    DeviceConfig,
    load_condition_config,
    load_device_config,
    run_condition_config,
    save_condition_config,
    save_device_config,
)

ROOT = Path(__file__).resolve().parents[1]
CONFIG_DIR = ROOT / "examples" / "configs"


def test_device_and_condition_config_roundtrip_and_validation(tmp_path):
    device = DeviceConfig(config_id="unit_device", volume_m3=0.02)
    path = save_device_config(device, tmp_path / "device.json")
    loaded = load_device_config(path)
    assert loaded == device
    assert loaded.to_dict()["device_config_version"] == "0.1.0"
    condition = ConditionConfig(
        condition_id="unit_condition",
        model="pure_ar_global",
        device_config="device.json",
        task="steady",
        parameters={"mode": "A", "power_W": 100.0},
    )
    cpath = save_condition_config(condition, tmp_path / "condition.json")
    assert load_condition_config(cpath) == condition
    with pytest.raises(ConfigError, match="device_config_version"):
        DeviceConfig.from_dict({"device_config_version": "9.9.9"})
    with pytest.raises(ConfigError, match="unknown device config"):
        DeviceConfig.from_dict({"device_config_version": "0.1.0", "unknown": 1})
    with pytest.raises(ConfigError, match="not supported"):
        ConditionConfig(condition_id="bad", model="pure_ar_global", device_config="d.json", task="periodic")
    with pytest.raises(ConfigError, match="device_config path"):
        ConditionConfig(condition_id="bad", model="pure_ar_global", device_config="")


def test_example_configs_validate():
    seen_models = set()
    for path in sorted(CONFIG_DIR.glob("condition_*.json")):
        condition = load_condition_config(path)
        device_path = (path.parent / condition.device_config).resolve()
        device = load_device_config(device_path)
        assert device.volume_m3 > 0.0
        seen_models.add(condition.model)
        assert "synthetic" in condition.description.lower() or "synthetic" in condition.notes.lower()
    assert {"pure_ar_global", "ar_metal_dcms", "hipims_irm_periodic", "berg_branch", "berg_coupled"} <= seen_models


def test_dcms_config_run_reproducible_record_and_export(tmp_path):
    result = run_condition_config(
        CONFIG_DIR / "condition_ar_al_dcms_mode_b_v0.1.json",
        output_dir=tmp_path / "dcms",
    )
    state_path = tmp_path / "dcms" / "plasma_state.json"
    record_path = tmp_path / "dcms" / "run_record.json"
    assert state_path.is_file() and record_path.is_file()
    state = load_plasma_state(state_path)
    assert state.mode == "B"
    assert state.applicability["status"] == "synthetic_benchmark"
    assert state.applicability["data_credibility"]["contains_synthetic"] is True
    assert state.applicability["model_capability"]["model_id"] == "ar_metal_0d_global_model"
    assert state.applicability["physical_validation"]["status"] == "not_validated"
    record = json.loads(record_path.read_text(encoding="utf-8"))
    assert record["run_record_version"] == "0.1.0"
    assert record["condition_config_sha256"] == result["run_record"]["condition_config_sha256"]
    assert record["device_config_sha256"] == result["run_record"]["device_config_sha256"]
    assert record["model"] == "ar_metal_dcms" and record["task"] == "steady"
    assert record["data_credibility"]["status"] == "synthetic_benchmark"
    assert record["outputs"]["state_manifest_sha256"]
    assert record["outputs"]["state_arrays_sha256"]
    assert record["solver_summary"]["success"] is True
    assert record["solver_summary"]["operating_point"]["target_ion_flux_m2_s"] > 0.0
    assert "physical_validation" in record["boundary"]


def test_hipims_csv_config_runs_and_records_import_metadata(tmp_path):
    condition_path = CONFIG_DIR / "condition_ar_al_hipims_csv_v0.1.json"
    result = run_condition_config(condition_path, output_dir=tmp_path / "hipims")
    state = load_plasma_state(tmp_path / "hipims" / "plasma_state.json")
    assert state.mode == "B" and state.n_zones == 2 and state.n_times == 61
    assert state.eedf is None
    assert state.zone_ids == ("IR", "bulk")
    assert state.applicability["status"] == "synthetic_benchmark"
    assert state.applicability["model_capability"]["model_id"] == "ar_metal_hipims_irm_0d_two_zone"
    waveform_meta = state.provenance["waveform"]["import_metadata"]
    assert waveform_meta["time_unit"] == "us"
    assert waveform_meta["period_s"] == pytest.approx(1.0e-3)
    assert waveform_meta["source_file"] == "hipims_synthetic_waveform_v0.1.csv"
    assert len(waveform_meta["source_sha256"]) == 64
    assert state.provenance["waveform_import"]["kind"] == "csv"
    assert state.provenance["waveform_import"]["source_class"] == "synthetic"
    assert result["solver_summary"]["converged"] is True
    assert result["solver_summary"]["period_metrics"]["max_closure_relative"] <= 1.0e-5


def test_berg_config_and_cli_run_case(tmp_path, capsys):
    out_dir = tmp_path / "coupled"
    assert (
        main(
            [
                "run-case",
                "--config",
                str(CONFIG_DIR / "condition_ar_al_berg_coupled_v0.1.json"),
                "--output-dir",
                str(out_dir),
            ]
        )
        == 0
    )
    payload = json.loads(capsys.readouterr().out)
    assert payload["model"] == "berg_coupled"
    assert payload["run_record"]["solver_summary"]["converged"] is True
    assert payload["outputs"]["state_manifest"].endswith("plasma_state.json")
    state = load_plasma_state(out_dir / "plasma_state.json")
    classes = {c["source_class"] for c in state.applicability["data_credibility"]["components"]}
    assert classes == {"synthetic"}
    assert any(c["component"] == "surface_parameters" for c in state.applicability["data_credibility"]["components"])
    branch = run_condition_config(CONFIG_DIR / "condition_berg_branch_v0.1.json", output_dir=tmp_path / "branch")
    assert branch["solver_summary"]["folds"]
    assert (tmp_path / "branch" / "extra_table.csv").is_file()


def test_explicit_external_target_manifest_selection_and_mixed_credibility(tmp_path):
    base = (ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_metal_synthetic_targets_v0.1.json")
    doc = json.loads(base.read_text(encoding="utf-8"))
    doc["dataset_id"] = "test_external_targets_placeholder"
    doc["origin"] = "external"
    doc["source_class"] = "theoretical"
    doc["description"] = "TEST-ONLY placeholder copied from synthetic manifest; not real physical data."
    doc["license"] = {"name": "test-only"}
    doc["sources"] = [{"source_id": "unit-test-only", "notes": "placeholder for loader/credibility test"}]
    for item in doc["targets"].values():
        item["source_class"] = "theoretical"
    target_path = tmp_path / "external_targets.json"
    target_path.write_text(json.dumps(doc, ensure_ascii=False), encoding="utf-8")
    condition = ConditionConfig(
        condition_id="test_external_target_selection",
        model="ar_metal_dcms",
        device_config=str((CONFIG_DIR / "device_standard_dcms_v0.1.json").resolve()),
        task="steady",
        data={"target_element": "Al", "target_manifest": str(target_path)},
        parameters={"mode": "B", "voltage_V": -350.0, "current_A": 2.0, "efficiency": 0.7},
    )
    cpath = tmp_path / "condition.json"
    save_condition_config(condition, cpath)
    result = run_condition_config(cpath, output_dir=tmp_path / "out")
    state = load_plasma_state(tmp_path / "out" / "plasma_state.json")
    assert result["data_selection"]["target_manifest"] == "external_targets.json"
    assert state.applicability["status"] == "mixed_synthetic_external_sources"
    classes = {c["source_class"] for c in state.applicability["data_credibility"]["components"]}
    assert classes == {"synthetic", "theoretical"}
    assert state.applicability["physical_validation"]["status"] == "not_validated"


def test_validate_config_and_info_cli(capsys):
    assert (
        main(
            [
                "validate-config",
                "--device-config",
                str(CONFIG_DIR / "device_standard_dcms_v0.1.json"),
                "--condition-config",
                str(CONFIG_DIR / "condition_ar_al_dcms_mode_b_v0.1.json"),
            ]
        )
        == 0
    )
    payload = json.loads(capsys.readouterr().out)
    assert payload["condition_config"]["model"] == "ar_metal_dcms"
    assert main(["info"]) == 0
    info = json.loads(capsys.readouterr().out)
    assert info["version"] == "0.2.0"
    assert "Phase 0-6" in info["phase"]
    assert "file adapter" in info["arspec_dependency"]


def test_csv_waveform_source_class_single_authority_and_conflict(tmp_path):
    from pvdplasmatwin.workflows import _build_waveform

    waveform_csv = CONFIG_DIR.parent / "waveforms" / "hipims_synthetic_waveform_v0.1.csv"
    base_params = {
        "waveform": {
            "kind": "csv",
            "path": str(waveform_csv),
            "import": {
                "time_unit": "us",
                "time_column": "time_us",
                "voltage_column": "voltage_V",
                "current_column": "current_A",
                "period_s": 0.001,
                "source_class": "experimental",
            },
        }
    }
    waveform, metadata = _build_waveform(base_params, tmp_path)
    assert metadata["source_class"] == "experimental"
    assert waveform.metadata["source_class"] == "experimental"
    conflict = {
        "waveform": {
            **base_params["waveform"],
            "source_class": "synthetic",
        }
    }
    with pytest.raises(Exception, match="conflicting waveform source_class"):
        _build_waveform(conflict, tmp_path)
