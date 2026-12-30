"""End-to-end Streamlit AppTest for the W4 minimal pure-Ar global-model workspace."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from streamlit.testing.v1 import AppTest

APP_FILE = str(Path(__file__).resolve().parents[1] / "app.py")


def _clean(at: AppTest, stage: str) -> None:
    assert not at.exception, f"{stage}: {[e.value for e in at.exception]}"
    assert not at.error, f"{stage}: {[e.value for e in at.error]}"


def test_phase1_workspace_steady_transient_scan_export_and_modes():
    at = AppTest.from_file(APP_FILE, default_timeout=240)
    at.run()
    _clean(at, "initial load")
    assert [b.key for b in at.button] == ["btn_run_steady", "btn_run_transient", "btn_run_scan"]
    assert at.session_state["rate_source"] == "bundled"

    # Steady mode A
    at.button(key="btn_run_steady").click().run()
    _clean(at, "steady mode A")
    steady = at.session_state["steady_result"]
    assert steady.success and steady.stable
    artifact = at.session_state["export_artifact"]
    assert artifact["summary"]["mode"] == "A"
    assert artifact["summary"]["n_times"] == 1
    assert artifact["summary"]["species_ids"] == ["Ar", "Ar+"]
    assert artifact["npz_bytes"][:2] == b"PK"
    assert artifact["manifest_bytes"].lstrip().startswith(b"{")

    # Transient power step (default 200 -> 400 W)
    at.button(key="btn_run_transient").click().run()
    _clean(at, "transient power step")
    stored = at.session_state["transient_result"]
    transient = stored["transient"]
    assert stored["step_to_power_W"] == 400.0
    assert transient.success
    assert np.max(transient.particle_closure_relative) < 1.0e-8
    assert np.max(transient.energy_closure_relative) < 1.0e-8
    artifact = at.session_state["export_artifact"]
    assert artifact["summary"]["mode"] == "A"
    assert artifact["summary"]["n_times"] == 21
    assert artifact["summary"]["has_eedf"] is False
    assert len(at.get("plotly_chart")) >= 1

    # Steady scan
    at.button(key="btn_run_scan").click().run()
    _clean(at, "steady scan")
    scan = at.session_state["scan_result"]["scan"]
    assert len(scan) == 4
    assert scan["success"].all()
    assert scan["absorbed_power_W"].iloc[-1] == 400.0
    assert len(at.get("plotly_chart")) >= 2
    assert len(at.get("download_button")) >= 3

    # Enable the effective Ar* pool and rerun steady
    at.checkbox(key="include_pool").set_value(True).run()
    _clean(at, "enable Ar* pool")
    at.button(key="btn_run_steady").click().run()
    _clean(at, "steady with Ar* pool")
    pool_steady = at.session_state["steady_result"]
    assert pool_steady.state.size == 4
    assert pool_steady.state[2] > 0.0
    assert at.session_state["export_artifact"]["summary"]["species_ids"] == ["Ar", "Ar+", "Ar*"]

    # Switch to mode B (DC electrical input), run steady and transient hold
    at.radio(key="model_mode").set_value("B").run()
    _clean(at, "switch to mode B")
    at.button(key="btn_run_steady").click().run()
    _clean(at, "steady mode B")
    mode_b_steady = at.session_state["steady_result"]
    assert mode_b_steady.absorbed_power_W == pytest.approx(240.0)
    assert mode_b_steady.diagnostics.absorbed_power_density_W_m3 == pytest.approx(24000.0)
    mode_b_artifact = at.session_state["export_artifact"]
    assert mode_b_artifact["summary"]["mode"] == "B"
    assert b'"power_input": "mode_B_dc_eta_abs_V_I"' in mode_b_artifact["manifest_bytes"]

    at.button(key="btn_run_transient").click().run()
    _clean(at, "transient mode B hold")
    mode_b_transient = at.session_state["transient_result"]
    assert mode_b_transient["step_to_power_W"] is None
    assert mode_b_transient["power_W"] == pytest.approx(240.0)
    assert np.max(mode_b_transient["transient"].energy_closure_relative) < 1.0e-8
