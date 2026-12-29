"""End-to-end Streamlit UI tests using streamlit.testing.v1.AppTest."""

from __future__ import annotations

from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from pvdstatelab.app.streamlit_app import WORKSPACES

APP_FILE = str(Path(__file__).resolve().parents[1] / "app.py")


def _assert_clean(at: AppTest, stage: str) -> None:
    assert not at.exception, f"{stage}: uncaught exception(s): {[e.value for e in at.exception]}"
    assert not at.error, f"{stage}: UI error banner(s): {[e.value for e in at.error]}"


def test_process_and_hysteresis_workspaces_click_through():
    at = AppTest.from_file(APP_FILE, default_timeout=180)
    at.run()
    _assert_clean(at, "initial load")
    assert at.header[0].value.startswith("①")

    at.button(key="btn_steady").click().run()
    _assert_clean(at, "steady computation")
    assert len(at.session_state["steady_states"]) >= 1
    assert any(m.label == "运行模式" for m in at.metric)

    at.button(key="btn_dynamic").click().run()
    _assert_clean(at, "dynamic simulation")
    sim = at.session_state["dynamic_sim"]
    assert sim.success
    assert sim.theta_target.min() >= -1e-8 and sim.theta_target.max() <= 1.0 + 1e-8
    assert any(m.label == "求解器" for m in at.metric)

    at.radio(key="workspace").set_value(WORKSPACES[1]).run()
    _assert_clean(at, "hysteresis workspace load")
    at.button(key="btn_scan").click().run()
    _assert_clean(at, "bidirectional scan")
    analysis = at.session_state["scan_analysis"]
    assert analysis["forward"]["jump_flow_sccm"] > analysis["reverse"]["jump_flow_sccm"]
    assert analysis["static_q_upper_fold_sccm"] > analysis["static_q_lower_fold_sccm"]
    assert any(m.label.startswith("静态 Q_upper") for m in at.metric)
    assert any(m.label.startswith("正向动态跃迁") for m in at.metric)

    at.button(key="btn_sweeps").click().run()
    _assert_clean(at, "parameter sweeps")
    sweeps = at.session_state["sweeps"]
    assert set(sweeps) == {
        "pumping_speed_m3_s",
        "target_area_m2",
        "ion_current_density_A_m2",
        "alpha_target",
    }
    assert all(len(df) == 15 for df in sweeps.values())

    at.radio(key="workspace").set_value(WORKSPACES[3]).run()
    _assert_clean(at, "results workspace")
    artifacts = at.session_state["artifacts"]
    for name in (
        "parameters.json",
        "steady_states.csv",
        "dynamic_trace.csv",
        "hysteresis_scan.csv",
        "hysteresis_metrics.json",
        "parameter_sweeps.csv",
    ):
        assert name in artifacts
        assert len(artifacts[name]["data"]) > 0
    assert len(at.get("download_button")) >= len(artifacts)


def test_inference_workspace_end_to_end_and_exports():
    at = AppTest.from_file(APP_FILE, default_timeout=420)
    at.run()
    _assert_clean(at, "initial load")
    at.radio(key="workspace").set_value(WORKSPACES[2]).run()
    _assert_clean(at, "inference workspace load")
    fit_button = at.button(key="btn_fit")
    assert fit_button.disabled is True

    at.button(key="btn_generate").click().run()
    _assert_clean(at, "synthetic data generation")
    assert "ident_observations" in at.session_state
    assert at.session_state["ident_observations"]["dataset"].isin(["train", "validation"]).all()
    assert at.button(key="btn_fit").disabled is False

    at.button(key="btn_fit").click().run()
    _assert_clean(at, "parameter inversion")
    fit = at.session_state["ident_fit"]
    assert fit.success
    assert fit.relative_rank == 3
    val_eval = at.session_state["ident_val_eval"]
    assert 0.5 < val_eval["overall"]["rmse_over_sigma"] < 1.5
    ident = at.session_state["ident_identifiability"]
    assert ident["identifiable"] is True
    frame = fit.to_frame(at.session_state["ident_truth"]).set_index("parameter")
    assert frame["rel_error"].abs().max() < 0.05

    at.button(key="btn_channel_compare").click().run()
    _assert_clean(at, "single vs multi channel comparison")
    comp = at.session_state["ident_channel_comparison"]
    summary = comp["summary"].set_index("key")
    assert "multi_p_flux" in summary.index
    assert summary.loc["multi_p_flux", "alpha_target_std_error"] < summary.loc["single_p", "alpha_target_std_error"]

    at.button(key="btn_profiles").click().run()
    _assert_clean(at, "profile likelihood")
    profiles = at.session_state["ident_profiles"]
    assert set(profiles) == {"alpha_target", "alpha_collector", "yield_compound"}
    for name, profile in profiles.items():
        assert profile.ci_bounded_low and profile.ci_bounded_high
        assert profile.ci_low < fit.param_dict()[name] < profile.ci_high
    assert at.session_state["ident_identifiability"]["identifiable"] is True

    at.button(key="btn_unidentifiable").click().run()
    _assert_clean(at, "non-identifiability counterexample")
    bench = at.session_state["unident_bench"]
    assert bench["fit_a"].chi2 < 1e-12 and bench["fit_b"].chi2 < 1e-12
    assert bench["identifiability"]["identifiable"] is False
    assert any("不可辨识" in w.value for w in at.warning)

    at.radio(key="workspace").set_value(WORKSPACES[3]).run()
    _assert_clean(at, "results workspace after inference")
    artifacts = at.session_state["artifacts"]
    for name in (
        "parameters.json",
        "synthetic_observations.csv",
        "fit_parameters.csv",
        "fit_summary.json",
        "validation_metrics.csv",
        "validation_predictions.csv",
        "channel_comparison.csv",
        "profile_likelihood.json",
        "unidentifiable_summary.json",
        "figure_validation.html",
        "figure_profiles.html",
        "figure_unidentifiable.html",
    ):
        assert name in artifacts, f"missing artifact {name}"
        assert len(artifacts[name]["data"]) > 0
    assert len(at.get("download_button")) >= len(artifacts) + 1
