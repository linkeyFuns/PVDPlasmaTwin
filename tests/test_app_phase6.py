"""End-to-end AppTest for the Phase 6 unified research workbench."""

from __future__ import annotations

from pathlib import Path

from streamlit.testing.v1 import AppTest

APP_FILE = str(Path(__file__).resolve().parents[1] / "app.py")


def _clean(at: AppTest, stage: str) -> None:
    assert not at.exception, f"{stage}: {[e.value for e in at.exception]}"
    assert not at.error, f"{stage}: {[e.value for e in at.error]}"


def test_unified_workbench_runs_dcms_hipims_and_berg_tasks():
    at = AppTest.from_file(APP_FILE, default_timeout=240)
    at.run()
    _clean(at, "initial load")
    at.radio(key="workspace_page").set_value("统一科研工作台（Phase 6）").run()
    _clean(at, "switch to unified workbench")
    assert "unified_asset_source" in at.session_state

    at.button(key="btn_unified_dcms_steady").click().run()
    _clean(at, "unified DCMS steady")
    dcms_state = at.session_state["unified_dcms_state"]
    assert dcms_state.mode == "B"
    assert dcms_state.applicability["status"] == "synthetic_benchmark"
    assert dcms_state.applicability["model_capability"]["model_id"] == "ar_metal_0d_global_model"
    dcms_result = at.session_state["unified_dcms_result"]
    assert dcms_result["success"] is True
    assert dcms_result["target_current_ratio_bohm_to_measured"] > 0.0

    assert at.selectbox(key="unified_hipims_control_mode").value == "auto"
    assert at.selectbox(key="unified_hipims_circuit_model").value == "ideal_waveform"
    assert at.number_input(key="unified_hipims_series_resistance_ohm").value == 20.0
    at.button(key="btn_unified_hipims_run").click().run()
    _clean(at, "unified HiPIMS")
    hipims_state = at.session_state["unified_hipims_state"]
    assert hipims_state.n_zones == 2 and hipims_state.n_times == 41
    assert hipims_state.eedf is None
    assert hipims_state.applicability["status"] == "synthetic_benchmark"
    hipims_result = at.session_state["unified_hipims_result"]
    assert hipims_result["converged"] is True
    assert hipims_result["period_metrics"]["max_closure_relative"] <= 1.0e-5

    at.button(key="btn_unified_berg_branch").click().run()
    _clean(at, "unified Berg branch")
    branch = at.session_state["unified_berg_branch_result"]
    assert branch["case"] == "al_n2_synthetic"
    assert branch["folds"]
    assert len(branch["roots"]) >= 1

    at.button(key="btn_unified_berg_coupled").click().run()
    _clean(at, "unified Berg coupled")
    coupled = at.session_state["unified_berg_result"]
    assert coupled["converged"] is True
    assert coupled["n_iterations"] >= 2
    berg_state = at.session_state["unified_berg_state"]
    classes = {c["source_class"] for c in berg_state.applicability["data_credibility"]["components"]}
    assert classes == {"synthetic"}

    at.button(key="btn_unified_validate_export").click().run()
    _clean(at, "unified export validation")
    assert len(at.get("download_button")) >= 3
    assert any("回读校验通过" in item.value for item in at.success)
