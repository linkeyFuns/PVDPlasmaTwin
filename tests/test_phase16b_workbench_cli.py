"""Phase 16B CLI and six-module Workbench consistency tests."""

from __future__ import annotations

import json
from pathlib import Path

from streamlit.testing.v1 import AppTest

from pvdplasmatwin.cli import main
from pvdplasmatwin.spectral_pipeline import run_spectral_pipeline
from pvdplasmatwin.state import load_plasma_state, save_plasma_state

ROOT = Path(__file__).resolve().parents[1]
APP_FILE = str(ROOT / "app.py")
BATCH_SPEC = ROOT / "examples" / "spectral" / "batch_example_v0.1.json"


def _clean(at: AppTest, stage: str) -> None:
    assert not at.exception, f"{stage}: {[e.value for e in at.exception]}"
    assert not at.error, f"{stage}: {[e.value for e in at.error]}"


def test_cli_spectral_and_batch_commands_are_reproducible(tmp_path: Path, capsys):
    assert main(["info"]) == 0
    info = json.loads(capsys.readouterr().out)
    assert "spectral_pipeline_multi_time_dual_zone_aggregation" in info["phase16b_models"]
    assert "batch_orchestration_cache_resume" in info["phase16b_models"]

    assert main(["batch-validate", "--spec", str(BATCH_SPEC)]) == 0
    validation = json.loads(capsys.readouterr().out)
    assert validation["ok"] is True
    assert validation["prerequisites_ok"] is True
    assert validation["validation"]["task_order"] == ["pure_ar_steady", "spectra_from_pure_ar"]
    assert validation["compatibility"]["tasks"]["spectra_from_pure_ar"]["ok"] is True
    assert any(
        "contract_test" in warning
        for warning in validation["compatibility"]["tasks"]["spectra_from_pure_ar"]["warnings"]
    )

    batch_out = tmp_path / "cli_batch"
    assert main(["batch-run", "--spec", str(BATCH_SPEC), "--output-dir", str(batch_out)]) == 0
    run_payload = json.loads(capsys.readouterr().out)
    assert run_payload["counts"]["success"] == 2
    assert run_payload["counts"]["failed"] == 0
    assert (batch_out / "batch_status.json").is_file()
    assert (batch_out / "tasks" / "pure_ar_steady" / "plasma_state.json").is_file()

    # Second identical run is fully cached and status command reports it.
    assert main(["batch-run", "--spec", str(BATCH_SPEC), "--output-dir", str(batch_out)]) == 0
    cached_payload = json.loads(capsys.readouterr().out)
    assert cached_payload["counts"]["cached"] == 2
    assert cached_payload["counts"]["success"] == 0
    assert main(["batch-status", "--output-dir", str(batch_out)]) == 0
    status_payload = json.loads(capsys.readouterr().out)
    assert status_payload["schema"] == "pvdplasmatwin_batch_status"
    assert status_payload["counts"]["cached"] == 2

    state_path = batch_out / "tasks" / "pure_ar_steady" / "plasma_state.json"
    cli_out = tmp_path / "cli_spectrum"
    assert (
        main(
            [
                "spectral-run",
                "--state",
                str(state_path),
                "--output-dir",
                str(cli_out),
                "--backend",
                "contract_test",
                "--request-id",
                "phase16b-cli-consistency",
                "--created-utc",
                "2027-01-02T00:00:00Z",
                "--no-transitions",
            ]
        )
        == 0
    )
    cli_spectrum = json.loads(capsys.readouterr().out)
    assert cli_spectrum["ok"] is True
    assert cli_spectrum["backend"]["physical_spectrum"] is False
    assert cli_spectrum["source_state"]["n_zones"] == 1
    for name in (
        "arspec_request.json",
        "time_resolved_spectra.csv",
        "spatial_weighted_time_resolved_spectra.csv",
        "pulse_integrated_spectra.csv",
        "spatial_weighted_pulse_integrated_spectra.csv",
        "pipeline_result.json",
    ):
        assert (cli_out / name).is_file()

    direct = run_spectral_pipeline(
        state_path,
        backend="contract_test",
        request_id="phase16b-cli-consistency",
        created_utc="2027-01-02T00:00:00Z",
        include_transitions=False,
    )
    assert cli_spectrum["request_content_sha256"] == direct["request_content_sha256"]
    assert cli_spectrum["validation"] == direct["validation"]

    bad_spec = tmp_path / "bad_spec.json"
    bad_spec.write_text(json.dumps({"schema": "wrong"}), encoding="utf-8")
    assert main(["batch-validate", "--spec", str(bad_spec)]) == 2
    assert "error:" in capsys.readouterr().err


def test_workbench_six_modules_batch_spectral_and_cli_consistency(tmp_path: Path, capsys):
    at = AppTest.from_file(APP_FILE, default_timeout=240)
    at.run()
    _clean(at, "initial load")
    at.radio(key="workspace_page").set_value("统一科研工作台（Phase 6）").run()
    _clean(at, "switch to workbench")
    tab_labels = [tab.label for tab in at.tabs]
    expected_modules = ["设备与工况", "物理求解", "等离子体状态", "工况空间", "虚拟光谱", "验证与数据"]
    module_positions = [tab_labels.index(label) for label in expected_modules]
    assert module_positions == sorted(module_positions)
    assert at.radio(key="unified_spectral_state_source").value == "session"

    # Module 1: run a standardized condition config through the real backend.
    at.button(key="btn_unified_condition_run").click().run()
    _clean(at, "condition config run")
    condition_state = at.session_state["unified_condition_state"]
    assert condition_state.schema_version == "0.2.0"
    assert at.session_state["unified_condition_result"]["model"] == "pure_ar_global"

    # Module 4: validate/run the batch spec, then re-run from cache.
    batch_out = tmp_path / "ui_batch"
    at.text_input(key="unified_batch_output_dir").set_value(str(batch_out)).run()
    at.button(key="btn_unified_batch_validate").click().run()
    _clean(at, "batch validate")
    validation = at.session_state["unified_batch_validation"]
    assert validation["compatibility"]["ok"] is True
    at.button(key="btn_unified_batch_run").click().run()
    _clean(at, "batch run")
    first = at.session_state["unified_batch_result"]
    assert first["counts"]["success"] == 2
    assert (batch_out / "batch_status.json").is_file()
    at.button(key="btn_unified_batch_run").click().run()
    _clean(at, "batch cached run")
    second = at.session_state["unified_batch_result"]
    assert second["counts"]["cached"] == 2
    assert second["counts"]["success"] == 0
    at.button(key="btn_unified_batch_status").click().run()
    _clean(at, "batch status")
    assert at.session_state["unified_batch_status"]["counts"]["cached"] == 2

    # Module 5: run the contract-test spectral pipeline from the session state.
    at.text_input(key="unified_spectral_request_id").set_value("phase16b-cli-consistency").run()
    at.button(key="btn_unified_spectral_run").click().run()
    _clean(at, "spectral run")
    ui_result = at.session_state["unified_spectral_result"]["result"]
    assert ui_result["validation"]["all_records_ok"] is True
    assert ui_result["backend"]["name"] == "contract_test"
    assert ui_result["backend"]["physical_spectrum"] is False
    assert ui_result["state_modified"] is False
    assert ui_result["arspec_repository_modified"] is False
    assert list(at.session_state["unified_spectral_result"]["artifacts"])
    assert any(btn.key and btn.key.startswith("dl_unified_spectral_") for btn in at.get("download_button"))

    # The same session state + parameters through the CLI produce the identical request identity.
    state_path = tmp_path / "condition_state.json"
    save_plasma_state(condition_state, state_path)
    cli_out = tmp_path / "cli_spectrum"
    assert (
        main(
            [
                "spectral-run",
                "--state",
                str(state_path),
                "--output-dir",
                str(cli_out),
                "--backend",
                "contract_test",
                "--request-id",
                "phase16b-cli-consistency",
                "--created-utc",
                "2027-01-02T00:00:00Z",
                "--no-transitions",
            ]
        )
        == 0
    )
    cli_payload = json.loads(capsys.readouterr().out)
    assert cli_payload["request_content_sha256"] == ui_result["request_content_sha256"]
    assert cli_payload["validation"] == ui_result["validation"]
    assert cli_payload["source_state"]["state_id"] == ui_result["source_state"]["state_id"]

    loaded = load_plasma_state(state_path)
    assert loaded.state_id == condition_state.state_id
    assert loaded.schema_version == "0.2.0"
