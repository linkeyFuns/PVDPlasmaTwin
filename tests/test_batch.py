"""Tests for Phase 16B configurable batch orchestration."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

import pvdplasmatwin.batch as batch_mod
from pvdplasmatwin.batch import (
    BATCH_SPEC_SCHEMA,
    BATCH_SPEC_VERSION,
    BatchError,
    check_batch_compatibility,
    check_task_compatibility,
    load_batch_status,
    run_batch,
    validate_batch_spec,
)
from pvdplasmatwin.state import PlasmaState, Zone, save_plasma_state


def _spec(tasks: list[dict], *, batch_id: str = "test-batch") -> dict:
    return {
        "schema": BATCH_SPEC_SCHEMA,
        "schema_version": BATCH_SPEC_VERSION,
        "batch_id": batch_id,
        "description": "test batch",
        "defaults": {"max_retries": 0},
        "tasks": tasks,
    }


def _write_spec(path: Path, payload: dict) -> Path:
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return path


def _synthetic_state(state_id: str = "batch-mixed-state", scale: float = 1.0) -> PlasmaState:
    ar = [[1.0e20 * scale, 5.0e19 * scale]]
    ar_plus = [[1.0e16, 1.0e15]]
    al_plus = [[2.0e15, 5.0e14]]
    ne = [[ar_plus[0][0] + al_plus[0][0], ar_plus[0][1] + al_plus[0][1]]]
    return PlasmaState(
        state_id=state_id,
        mode="B",
        time_s=[0.0],
        zones=[Zone(id="IR", volume_m3=0.001), Zone(id="bulk", volume_m3=0.009)],
        species_densities_m3={
            "Ar": ar,
            "Ar+": ar_plus,
            "Ar*": [[1.0e14 * scale, 5.0e13 * scale]],
            "Al": [[1.0e18, 1.0e18]],
            "Al+": al_plus,
        },
        electron_density_m3=ne,
        electron_temperature_eV=[[2.5, 2.0]],
        gas_pressure_Pa=[[0.5, 0.6]],
        gas_temperature_K=[[300.0, 320.0]],
        applicability={"status": "synthetic_benchmark", "model_capability": {"device_validation_eligible": False}},
        provenance={"test": "phase16b_batch"},
    )


def _repo_config(name: str) -> str:
    return str((Path(__file__).resolve().parents[1] / "examples" / "configs" / name).resolve())


def test_batch_spec_validation_dependencies_and_rejections(tmp_path: Path):
    state_path = tmp_path / "state.json"
    save_plasma_state(_synthetic_state(), state_path)
    spec = _spec(
        [
            {
                "task_id": "spectra",
                "kind": "spectral",
                "depends_on": ["cond"],
                "state_from_task": "cond",
                "backend": "contract_test",
                "time_indices": [0],
                "zone_ids": ["IR"],
                "output_subdir": "spectra",
            },
            {
                "task_id": "cond",
                "kind": "condition",
                "config_path": _repo_config("condition_pure_ar_steady_v0.1.json"),
            },
        ]
    )
    validation = validate_batch_spec(spec, spec_path=tmp_path / "spec.json")
    assert validation["ok"] is True
    assert validation["task_order"] == ["cond", "spectra"]
    spec_file = _write_spec(tmp_path / "spec.json", spec)
    compat = check_batch_compatibility(spec, spec_path=spec_file)
    assert compat["ok"] is True
    assert compat["tasks"]["cond"]["ok"] is True
    assert compat["tasks"]["cond"]["checks"]["model"] == "pure_ar_global"
    assert compat["tasks"]["cond"]["checks"]["device_validation_eligible"] is False
    assert compat["tasks"]["spectra"]["ok"] is True
    assert compat["tasks"]["spectra"]["checks"]["state_pending_from_dependency"] is True
    assert any("contract_test" in w for w in compat["tasks"]["spectra"]["warnings"])

    explicit = _spec(
        [
            {
                "task_id": "explicit",
                "kind": "spectral",
                "state_path": str(state_path),
                "backend": "contract_test",
                "output_subdir": "explicit",
            }
        ],
        batch_id="explicit-batch",
    )
    explicit_compat = check_task_compatibility(explicit["tasks"][0], spec_dir=tmp_path, state_path=state_path)
    assert explicit_compat["ok"] is True
    assert explicit_compat["checks"]["state_schema_version"] == "0.2.0"
    assert explicit_compat["checks"]["state_to_arspec_request_compatible"] is True
    assert explicit_compat["checks"]["required_species_present"] is True
    assert explicit_compat["checks"]["effective_ar_star_present"] is True

    bad_schema = _spec([])
    bad_schema["schema"] = "wrong"
    with pytest.raises(BatchError, match="schema"):
        validate_batch_spec(bad_schema)
    dup = _spec(
        [
            {"task_id": "a", "kind": "condition", "config_path": "x.json"},
            {"task_id": "a", "kind": "condition", "config_path": "y.json"},
        ]
    )
    with pytest.raises(BatchError, match="duplicate task_id"):
        validate_batch_spec(dup)
    unknown_dep = _spec([{"task_id": "a", "kind": "condition", "config_path": "x.json", "depends_on": ["missing"]}])
    with pytest.raises(BatchError, match="unknown task"):
        validate_batch_spec(unknown_dep)
    cycle = _spec(
        [
            {"task_id": "a", "kind": "condition", "config_path": "x.json", "depends_on": ["b"]},
            {"task_id": "b", "kind": "condition", "config_path": "y.json", "depends_on": ["a"]},
        ]
    )
    with pytest.raises(BatchError, match="cycle"):
        validate_batch_spec(cycle)
    unlisted_dep = _spec(
        [
            {"task_id": "a", "kind": "condition", "config_path": "x.json"},
            {"task_id": "b", "kind": "spectral", "state_from_task": "a", "backend": "contract_test"},
        ]
    )
    with pytest.raises(BatchError, match="depends_on"):
        validate_batch_spec(unlisted_dep)
    traversal = _spec(
        [
            {
                "task_id": "a",
                "kind": "condition",
                "config_path": "x.json",
                "output_subdir": "../escape",
            }
        ]
    )
    with pytest.raises(BatchError, match="output_subdir"):
        validate_batch_spec(traversal)
    tasks_root = _spec(
        [
            {
                "task_id": "a",
                "kind": "condition",
                "config_path": "x.json",
                "output_subdir": ".",
            }
        ]
    )
    with pytest.raises(BatchError, match="output_subdir"):
        validate_batch_spec(tasks_root)
    overlapping = _spec(
        [
            {"task_id": "a", "kind": "condition", "config_path": "x.json", "output_subdir": "nested/a"},
            {"task_id": "b", "kind": "condition", "config_path": "y.json", "output_subdir": "nested"},
        ]
    )
    with pytest.raises(BatchError, match="overlapping output_subdir"):
        validate_batch_spec(overlapping)
    unknown_field = _spec([{"task_id": "a", "kind": "condition", "config_path": "x.json", "bogus": 1}])
    with pytest.raises(BatchError, match="unknown field"):
        validate_batch_spec(unknown_field)
    bad_indices = _spec(
        [
            {
                "task_id": "a",
                "kind": "spectral",
                "state_path": "state.json",
                "time_indices": [True],
            }
        ]
    )
    with pytest.raises(BatchError, match="time_indices"):
        validate_batch_spec(bad_indices)


def test_batch_run_cache_resume_and_invalidation(tmp_path: Path):
    state_path = tmp_path / "state.json"
    save_plasma_state(_synthetic_state(), state_path)
    spec = _spec(
        [
            {
                "task_id": "cond",
                "kind": "condition",
                "config_path": _repo_config("condition_pure_ar_steady_v0.1.json"),
                "output_subdir": "cond",
            },
            {
                "task_id": "spectra_from_cond",
                "kind": "spectral",
                "depends_on": ["cond"],
                "state_from_task": "cond",
                "backend": "contract_test",
                "request_id": "req-batch-from-cond",
                "created_utc": "2027-01-02T00:00:00Z",
                "output_subdir": "spectra_from_cond",
                "include_transitions": False,
            },
            {
                "task_id": "spectra_explicit",
                "kind": "spectral",
                "state_path": str(state_path),
                "backend": "contract_test",
                "request_id": "req-batch-explicit",
                "created_utc": "2027-01-02T00:00:00Z",
                "zone_weights": {"IR": 0.25, "bulk": 0.75},
                "output_subdir": "spectra_explicit",
                "include_transitions": False,
            },
        ]
    )
    spec_file = _write_spec(tmp_path / "batch.json", spec)
    output_dir = tmp_path / "batch_out"
    first = run_batch(spec_file, output_dir=output_dir, resume=True)
    assert first["counts"]["success"] == 3
    assert first["counts"]["failed"] == 0
    assert first["tasks"]["cond"]["summary"]["outputs"]["state_manifest"]
    assert first["tasks"]["spectra_from_cond"]["summary"]["validation"]["all_records_ok"] is True
    assert first["tasks"]["spectra_from_cond"]["summary"]["source_state"]["n_times"] >= 1
    assert first["tasks"]["spectra_explicit"]["summary"]["validation"]["all_records_ok"] is True
    assert first["tasks"]["spectra_explicit"]["summary"]["aggregation"]["zone_weights_normalized"] == {
        "IR": 0.25,
        "bulk": 0.75,
    }
    assert first["tasks"]["spectra_explicit"]["summary"]["backend"]["physical_spectrum"] is False
    assert (output_dir / "batch_status.json").is_file()
    status = load_batch_status(output_dir)
    assert status["schema"] == "pvdplasmatwin_batch_status"
    assert status["counts"]["success"] == 3
    assert (output_dir / "tasks" / "spectra_explicit" / "pipeline_result.json").is_file()
    assert (output_dir / "tasks" / "spectra_from_cond" / "plasma_state.json").is_file() or (
        output_dir / "tasks" / "spectra_from_cond" / "arspec_request.json"
    ).is_file()
    cache_entries = list((output_dir / "cache" / "entries").glob("*.json"))
    assert len(cache_entries) == 3

    # Second identical run is fully served from the integrity-checked cache.
    second = run_batch(spec_file, output_dir=output_dir, resume=True)
    assert second["counts"]["cached"] == 3
    assert second["counts"]["success"] == 0
    for task_id in ("cond", "spectra_from_cond", "spectra_explicit"):
        assert second["tasks"][task_id]["cache_hit"] is True
        assert second["tasks"][task_id]["attempts_total"] == first["tasks"][task_id]["attempts_total"]

    # Modify the explicit state: only that task's cache key changes and it reruns.
    save_plasma_state(_synthetic_state(scale=1.2), state_path)
    third = run_batch(spec_file, output_dir=output_dir, resume=True)
    assert third["counts"]["cached"] == 2
    assert third["counts"]["success"] == 1
    assert third["tasks"]["spectra_explicit"]["cache_hit"] is False
    assert third["tasks"]["cond"]["status"] == "cached"

    # Corrupt an artifact of the cached condition task: cache integrity check reruns it.
    (output_dir / "tasks" / "cond" / "extra_table.csv").write_text("corrupted\n", encoding="utf-8")
    fourth = run_batch(spec_file, output_dir=output_dir, resume=True)
    assert fourth["tasks"]["cond"]["cache_hit"] is False
    assert fourth["tasks"]["cond"]["status"] == "success"
    assert fourth["tasks"]["spectra_from_cond"]["status"] == "cached"

    # Selective execution leaves unselected tasks untouched.
    save_plasma_state(_synthetic_state(scale=1.3), state_path)
    fifth = run_batch(spec_file, output_dir=output_dir, resume=True, only_tasks=["spectra_explicit"])
    assert fifth["tasks"]["spectra_explicit"]["status"] == "success"
    assert fifth["tasks"]["cond"]["status"] == "cached"
    assert fifth["tasks"]["spectra_from_cond"]["status"] == "cached"


def test_batch_dependent_spectrum_cache_invalidates_after_condition_change(tmp_path: Path):
    base_config = json.loads(Path(_repo_config("condition_pure_ar_steady_v0.1.json")).read_text(encoding="utf-8"))
    device_path = (Path(_repo_config("condition_pure_ar_steady_v0.1.json")).parent / base_config["device_config"]).resolve()
    config_a = tmp_path / "condition_a.json"
    config_b = tmp_path / "condition_b.json"
    base_config["device_config"] = str(device_path)
    base_config["parameters"]["power_W"] = 180.0
    config_a.write_text(json.dumps(base_config, indent=2) + "\n", encoding="utf-8")
    changed = json.loads(json.dumps(base_config))
    changed["parameters"]["power_W"] = 240.0
    config_b.write_text(json.dumps(changed, indent=2) + "\n", encoding="utf-8")

    spec = _spec(
        [
            {
                "task_id": "cond",
                "kind": "condition",
                "config_path": str(config_a),
                "output_subdir": "cond",
            },
            {
                "task_id": "spectra",
                "kind": "spectral",
                "depends_on": ["cond"],
                "state_from_task": "cond",
                "backend": "contract_test",
                "request_id": "req-dependent-cache",
                "created_utc": "2027-01-02T00:00:00Z",
                "output_subdir": "spectra",
                "include_transitions": False,
            },
        ],
        batch_id="dependent-cache-batch",
    )
    spec_file = _write_spec(tmp_path / "dependent.json", spec)
    output_dir = tmp_path / "dependent_out"
    first = run_batch(spec_file, output_dir=output_dir, resume=True)
    assert first["tasks"]["cond"]["status"] == "success"
    assert first["tasks"]["spectra"]["status"] == "success"
    first_spectra_key = first["tasks"]["spectra"]["cache_key"]
    assert first_spectra_key is not None

    second = run_batch(spec_file, output_dir=output_dir, resume=True)
    assert second["tasks"]["cond"]["status"] == "cached"
    assert second["tasks"]["spectra"]["status"] == "cached"
    assert second["tasks"]["spectra"]["cache_key"] == first_spectra_key

    changed_spec = json.loads(spec_file.read_text(encoding="utf-8"))
    changed_spec["tasks"][0]["config_path"] = str(config_b)
    spec_file.write_text(json.dumps(changed_spec, indent=2) + "\n", encoding="utf-8")
    third = run_batch(spec_file, output_dir=output_dir, resume=True)
    assert third["tasks"]["cond"]["status"] == "success"
    assert third["tasks"]["cond"]["cache_hit"] is False
    assert third["tasks"]["spectra"]["status"] == "success"
    assert third["tasks"]["spectra"]["cache_hit"] is False
    assert third["tasks"]["spectra"]["cache_key"] != first_spectra_key


def test_batch_state_cache_tracks_manifest_arrays_file(tmp_path: Path):
    state_path = tmp_path / "custom_state.json"
    save_plasma_state(_synthetic_state(scale=1.0), state_path)
    default_arrays = tmp_path / "custom_state.npz"
    custom_arrays = tmp_path / "payload_arrays.npz"
    default_arrays.rename(custom_arrays)
    manifest = json.loads(state_path.read_text(encoding="utf-8"))
    manifest["arrays_file"] = custom_arrays.name
    state_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")

    spec = _spec(
        [
            {
                "task_id": "spectra_custom_arrays",
                "kind": "spectral",
                "state_path": str(state_path),
                "backend": "contract_test",
                "request_id": "req-custom-arrays",
                "created_utc": "2027-01-02T00:00:00Z",
                "output_subdir": "spectra_custom_arrays",
                "include_transitions": False,
            }
        ],
        batch_id="arrays-file-batch",
    )
    spec_file = _write_spec(tmp_path / "arrays_file.json", spec)
    output_dir = tmp_path / "arrays_out"
    first = run_batch(spec_file, output_dir=output_dir, resume=True)
    assert first["tasks"]["spectra_custom_arrays"]["status"] == "success"
    first_key = first["tasks"]["spectra_custom_arrays"]["cache_key"]

    pair = run_batch(spec_file, output_dir=output_dir, resume=True)
    assert pair["tasks"]["spectra_custom_arrays"]["status"] == "cached"
    assert pair["tasks"]["spectra_custom_arrays"]["cache_key"] == first_key

    manifest["written_utc"] = "2027-01-01T00:00:00Z"
    manifest["provenance"]["created_utc"] = "2027-01-01T00:00:00Z"
    state_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    timestamp_only = run_batch(spec_file, output_dir=output_dir, resume=True)
    assert timestamp_only["tasks"]["spectra_custom_arrays"]["status"] == "cached"
    assert timestamp_only["tasks"]["spectra_custom_arrays"]["cache_key"] == first_key

    alternate_path = tmp_path / "alternate.json"
    save_plasma_state(_synthetic_state(scale=1.4), alternate_path)
    custom_arrays.write_bytes((tmp_path / "alternate.npz").read_bytes())
    third = run_batch(spec_file, output_dir=output_dir, resume=True)
    assert third["tasks"]["spectra_custom_arrays"]["status"] == "success"
    assert third["tasks"]["spectra_custom_arrays"]["cache_hit"] is False
    assert third["tasks"]["spectra_custom_arrays"]["cache_key"] != first_key


def test_batch_failure_dependency_skip_and_resume_recovery(tmp_path: Path):
    spec = _spec(
        [
            {
                "task_id": "bad_condition",
                "kind": "condition",
                "config_path": "missing_config.json",
                "output_subdir": "bad_condition",
            },
            {
                "task_id": "after_bad",
                "kind": "spectral",
                "depends_on": ["bad_condition"],
                "state_from_task": "bad_condition",
                "backend": "contract_test",
                "output_subdir": "after_bad",
            },
            {
                "task_id": "good_condition",
                "kind": "condition",
                "config_path": _repo_config("condition_pure_ar_steady_v0.1.json"),
                "output_subdir": "good_condition",
            },
        ],
        batch_id="recovery-batch",
    )
    spec_file = _write_spec(tmp_path / "recovery.json", spec)
    output_dir = tmp_path / "recovery_out"
    first = run_batch(spec_file, output_dir=output_dir, resume=True)
    assert first["tasks"]["bad_condition"]["status"] == "failed"
    assert first["tasks"]["bad_condition"]["error"]["type"] == "PrerequisiteError"
    assert first["tasks"]["after_bad"]["status"] == "skipped"
    assert first["tasks"]["after_bad"]["error"]["type"] == "DependencyFailed"
    assert first["tasks"]["good_condition"]["status"] == "success"
    assert first["counts"] == {"pending": 0, "running": 0, "success": 1, "cached": 0, "failed": 1, "skipped": 1}

    # Repair the spec (same batch/output) and resume: failed and skipped tasks recover,
    # while the successful independent task is served from cache.
    repaired = json.loads(spec_file.read_text(encoding="utf-8"))
    repaired["tasks"][0]["config_path"] = _repo_config("condition_pure_ar_steady_v0.1.json")
    spec_file.write_text(json.dumps(repaired, indent=2) + "\n", encoding="utf-8")
    second = run_batch(spec_file, output_dir=output_dir, resume=True)
    assert second["tasks"]["bad_condition"]["status"] == "success"
    assert second["tasks"]["after_bad"]["status"] == "success"
    assert second["tasks"]["good_condition"]["status"] == "cached"
    assert second["counts"]["failed"] == 0
    assert second["counts"]["skipped"] == 0
    assert len(second["tasks"]["bad_condition"]["history"]) >= 1


def test_batch_retry_and_external_prerequisite_checks(tmp_path: Path, monkeypatch):
    state_path = tmp_path / "state.json"
    save_plasma_state(_synthetic_state(), state_path)
    spec = _spec(
        [
            {
                "task_id": "retry_condition",
                "kind": "condition",
                "config_path": _repo_config("condition_pure_ar_steady_v0.1.json"),
                "max_retries": 1,
                "output_subdir": "retry_condition",
            },
            {
                "task_id": "external_missing_env",
                "kind": "spectral",
                "state_path": str(state_path),
                "backend": "external_consumer",
                "backend_config": {
                    "model_id": "any_declared_model_id",
                    "python_executable": str(tmp_path / "missing_python"),
                    "asset_root": str(tmp_path / "missing_assets"),
                },
                "output_subdir": "external_missing_env",
            },
        ],
        batch_id="retry-batch",
    )
    spec_file = _write_spec(tmp_path / "retry.json", spec)
    external_compat = check_task_compatibility(spec["tasks"][1], spec_dir=tmp_path, state_path=state_path)
    assert external_compat["ok"] is True
    assert external_compat["prerequisites_ok"] is False
    assert any("python_executable" in item for item in external_compat["missing_prerequisites"])
    assert any("asset_root" in item for item in external_compat["missing_prerequisites"])

    original = batch_mod.run_condition_config
    calls = {"count": 0}

    def flaky(config_path, *, output_dir=None, **kwargs):
        calls["count"] += 1
        if calls["count"] == 1:
            raise RuntimeError("simulated transient condition failure")
        return original(config_path, output_dir=output_dir, **kwargs)

    monkeypatch.setattr(batch_mod, "run_condition_config", flaky)
    result = run_batch(spec_file, output_dir=tmp_path / "retry_out", resume=True)
    assert result["tasks"]["retry_condition"]["status"] == "success"
    assert result["tasks"]["retry_condition"]["attempts_total"] == 2
    history_statuses = [entry["status"] for entry in result["tasks"]["retry_condition"]["history"]]
    assert history_statuses == ["failed_attempt", "success"]
    assert result["tasks"]["external_missing_env"]["status"] == "failed"
    assert result["tasks"]["external_missing_env"]["error"]["type"] == "PrerequisiteError"


def test_batch_external_consumer_default_script_prerequisite(tmp_path: Path, monkeypatch):
    state_path = tmp_path / "state.json"
    save_plasma_state(_synthetic_state(), state_path)
    task = {
        "task_id": "external_default_script",
        "kind": "spectral",
        "state_path": str(state_path),
        "backend": "external_consumer",
        "backend_config": {
            "model_id": "any_declared_model_id",
            "python_executable": str(Path(__import__("sys").executable)),
            "asset_root": str(tmp_path),
        },
        "output_subdir": "external_default_script",
    }
    spec = _spec([task], batch_id="default-script-batch")
    validate_batch_spec(spec)
    original_default = batch_mod.DEFAULT_CONSUMER_SCRIPT
    compatible = check_task_compatibility(spec["tasks"][0], spec_dir=tmp_path, state_path=state_path)
    assert compatible["ok"] is True
    assert compatible["prerequisites_ok"] is True
    assert compatible["checks"]["prerequisites"]["consumer_script"] == str(original_default)
    assert compatible["checks"]["prerequisites"]["consumer_script_source"] == "default"

    missing_default = tmp_path / "missing_default_consumer.py"
    monkeypatch.setattr(batch_mod, "DEFAULT_CONSUMER_SCRIPT", missing_default)
    missing = check_task_compatibility(spec["tasks"][0], spec_dir=tmp_path, state_path=state_path)
    assert missing["ok"] is True
    assert missing["prerequisites_ok"] is False
    assert any("default consumer_script not found" in item for item in missing["missing_prerequisites"])
