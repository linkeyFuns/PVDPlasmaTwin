"""PVDStateLab four-workspace Streamlit interface.

Run with:
    streamlit run app.py
or:
    streamlit run src/pvdstatelab/app/streamlit_app.py
"""

from __future__ import annotations

import io
import json
from pathlib import Path
import zipfile

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import streamlit as st

from pvdstatelab.data.cases import (
    CASE_INFO,
    CHANNEL_INFO,
    DEFAULT_NOISE,
    default_fit_setup,
    get_case,
)
from pvdstatelab.data.io import (
    export_observations_csv,
    load_observations_csv,
    observation_frame,
    protocols_from_observations,
    to_jsonable,
)
from pvdstatelab.data.protocols import (
    Protocol,
    build_default_protocols,
    constant_protocol,
    ramp_protocol,
)
from pvdstatelab.data.synthetic import ALL_CHANNELS, generate_synthetic_observations
from pvdstatelab.inference.experiments import (
    COMPARISON_PRESETS,
    evaluate_predictions,
    fit_steady_target_oes_benchmark,
    single_vs_multi_comparison,
)
from pvdstatelab.inference.identifiability import (
    identifiability_summary,
    run_profiles,
)
from pvdstatelab.inference.least_squares import fit_parameters
from pvdstatelab.physics.berg import MODE_LABELS_ZH, derived_outputs
from pvdstatelab.physics.parameters import PARAMETER_METADATA, BergParameters
from pvdstatelab.solver.analysis import (
    analyze_scan,
    parameter_from_ui,
    parameter_to_ui,
    run_bidirectional_scan,
    run_scan_rate_study,
    steady_consistency_for_simulation,
    sweep_hysteresis_parameter,
)
from pvdstatelab.solver.dynamic import simulate_protocol
from pvdstatelab.solver.steady import (
    compute_steady_branch,
    find_steady_states,
    select_steady_state,
)
from pvdstatelab.visualization.plotly_figs import (
    channel_comparison_figure,
    correlation_heatmap_figure,
    dynamic_figure,
    hysteresis_overview_figure,
    parameter_effect_figure,
    profiles_figure,
    scan_rate_figure,
    unidentifiable_figure,
    validation_predictions_figure,
)

WORKSPACES = ["① 工艺模拟", "② 迟滞分析", "③ 参数辨识", "④ 结果管理"]
ALL_FIT_OPTIONS = ["alpha_target", "alpha_collector", "yield_compound", "yield_metal"]
FIT_OPTION_LABELS = {
    "alpha_target": "靶粘附系数 α_t",
    "alpha_collector": "收集面粘附系数 α_s",
    "yield_compound": "化合物溅射产额 Y_c",
    "yield_metal": "金属溅射产额 Y_m",
}
PARAM_FIT_BOUNDS = {
    "alpha_target": (0.02, 0.50),
    "alpha_collector": (0.01, 0.40),
    "yield_compound": (0.02, 0.30),
    "yield_metal": (0.20, 2.00),
}
CHANNEL_LABELS = {
    "p_Pa": "反应气体分压 p (Pa)",
    "rel_flux": "相对沉积通量 Φ_rel (1)",
    "oes": "归一化金属 OES 代理 (1)",
}
PARAM_UI_LIMITS: dict[str, tuple[float, float, float, str]] = {
    "pumping_speed_m3_s": (0.1, 1000.0, 1.0, "%.3f"),
    "chamber_volume_m3": (0.1, 10000.0, 1.0, "%.2f"),
    "target_area_m2": (0.1, 10000.0, 1.0, "%.2f"),
    "collector_area_m2": (1.0, 1.0e6, 50.0, "%.1f"),
    "ion_current_density_A_m2": (0.001, 1000.0, 0.1, "%.3f"),
    "gas_temperature_K": (100.0, 2000.0, 1.0, "%.1f"),
    "reactive_gas_molar_mass_kg_mol": (1.0, 500.0, 0.001, "%.3f"),
    "stoichiometry_z": (1.0, 4.0, 0.5, "%.2f"),
    "alpha_target": (0.001, 1.0, 0.01, "%.3f"),
    "alpha_collector": (0.001, 1.0, 0.01, "%.3f"),
    "yield_metal": (0.001, 50.0, 0.05, "%.3f"),
    "yield_compound": (0.0, 50.0, 0.01, "%.3f"),
    "site_density_target_m2": (0.05, 100.0, 0.1, "%.2f"),
    "site_density_collector_m2": (0.05, 100.0, 0.1, "%.2f"),
    "secondary_electron_yield": (0.0, 5.0, 0.01, "%.3f"),
}

_COMPUTATION_KEYS = [
    "steady_branch",
    "steady_states",
    "steady_q_used",
    "dynamic_sim",
    "dynamic_protocol_info",
    "scan",
    "scan_analysis",
    "scan_rate_table",
    "sweeps",
    "ident_observations",
    "ident_protocols",
    "ident_info",
    "ident_truth",
    "ident_noise",
    "ident_run_seed",
    "ident_train_dataset",
    "ident_val_dataset",
    "ident_from_csv",
    "ident_fit",
    "ident_profiles",
    "ident_identifiability",
    "ident_train_eval",
    "ident_val_eval",
    "ident_truth_val_eval",
    "ident_channel_comparison",
    "unident_bench",
]


# ---------------------------------------------------------------------------
# State and artifact helpers
# ---------------------------------------------------------------------------


def _init_state() -> None:
    st.session_state.setdefault("workspace", WORKSPACES[0])
    st.session_state.setdefault("case_name", "synthetic_lab")
    st.session_state.setdefault("artifacts", {})


def _clear_computation() -> None:
    for key in _COMPUTATION_KEYS:
        st.session_state.pop(key, None)
    st.session_state["artifacts"] = {}


def _fit_bounds_for_case(case_name: str, params: BergParameters) -> dict[str, tuple[float, float, float]]:
    setup = default_fit_setup(case_name)
    out: dict[str, tuple[float, float, float]] = {}
    for name in ALL_FIT_OPTIONS:
        lo, hi = PARAM_FIT_BOUNDS[name]
        lo = float(setup["lower"].get(name, lo))
        hi = float(setup["upper"].get(name, hi))
        current = float(getattr(params, name))
        default_init = float(np.clip(current, lo + 0.05 * (hi - lo), hi - 0.05 * (hi - lo)))
        init = float(setup["initial"].get(name, default_init))
        out[name] = (init, lo, hi)
    return out


def _reset_case(case_name: str) -> None:
    base = get_case(case_name)
    st.session_state["params_si"] = base.to_dict()
    for field in PARAMETER_METADATA:
        st.session_state[f"param_{field}"] = float(parameter_to_ui(field, getattr(base, field)))

    for key in list(st.session_state.keys()):
        if (
            key.startswith("ident_")
            or key.startswith("hyst_")
            or key.startswith("noise_rel_")
            or key.startswith("dynamic_")
            or key in {"steady_q"}
        ):
            st.session_state.pop(key, None)
    _clear_computation()

    branch = compute_steady_branch(base)
    m = branch.metrics
    if m["has_hysteresis"]:
        q_lower = float(m["q_flow_lower_fold_sccm"])
        q_upper = float(m["q_flow_upper_fold_sccm"])
    else:
        q_lower, q_upper = 0.5, 2.0
    st.session_state["steady_q"] = 0.5 * (q_lower + q_upper)
    st.session_state["hyst_q_low"] = 0.35 * q_lower
    st.session_state["hyst_q_high"] = 1.70 * q_upper
    st.session_state["hyst_duration"] = 200.0
    st.session_state["hyst_points"] = 401

    fit_bounds = _fit_bounds_for_case(case_name, base)
    for name, (init, lo, hi) in fit_bounds.items():
        st.session_state[f"ident_init_{name}"] = init
        st.session_state[f"ident_lo_{name}"] = lo
        st.session_state[f"ident_hi_{name}"] = hi
    st.session_state["ident_channels"] = ["p_Pa", "rel_flux"]
    st.session_state["ident_params"] = list(default_fit_setup(case_name)["param_names"])
    st.session_state["ident_source"] = "synthetic"
    st.session_state["ident_seed"] = 20261229
    for channel in ALL_CHANNELS:
        st.session_state[f"noise_rel_{channel}"] = float(DEFAULT_NOISE[channel]["relative"])


def _read_params() -> BergParameters:
    """Read canonical SI parameters, syncing edits from parameter widgets when present.

    Parameters are persisted in non-widget state so switching workspaces does not
    lose values when Streamlit cleans up widgets that are no longer rendered.
    """
    case_name = st.session_state.get("case_name", "synthetic_lab")
    if "params_si" not in st.session_state:
        st.session_state["params_si"] = get_case(case_name).to_dict()
    canonical = dict(st.session_state["params_si"])
    changed = False
    for field in PARAMETER_METADATA:
        key = f"param_{field}"
        if key in st.session_state:
            si_value = float(parameter_from_ui(field, float(st.session_state[key])))
            if abs(si_value - canonical[field]) > 1.0e-12 * max(1.0, abs(canonical[field])):
                canonical[field] = si_value
                changed = True
    if changed:
        st.session_state["params_si"] = canonical
    return BergParameters.from_dict(canonical)


def _put_artifact(name: str, data: str | bytes, mime: str, description: str) -> None:
    raw = data.encode("utf-8") if isinstance(data, str) else bytes(data)
    st.session_state.setdefault("artifacts", {})[name] = {
        "data": raw,
        "mime": mime,
        "description": description,
    }


def _put_json(name: str, obj, description: str) -> None:
    text = json.dumps(to_jsonable(obj), ensure_ascii=False, indent=2)
    _put_artifact(name, text, "application/json", description)


def _put_csv(name: str, df: pd.DataFrame, description: str) -> None:
    text = "\ufeff" + df.to_csv(index=False)
    _put_artifact(name, text, "text/csv; charset=utf-8", description)


def _put_figure(name: str, fig: go.Figure, description: str) -> None:
    html = fig.to_html(full_html=True, include_plotlyjs="cdn")
    _put_artifact(name, html, "text/html", description)


def _noise_from_widgets() -> dict[str, dict[str, float]]:
    noise: dict[str, dict[str, float]] = {}
    for channel in ALL_CHANNELS:
        rel = float(st.session_state.get(f"noise_rel_{channel}", DEFAULT_NOISE[channel]["relative"]))
        noise[channel] = {"relative": rel, "absolute": float(DEFAULT_NOISE[channel]["absolute"])}
    return noise


def _fmt(value, digits: int = 5) -> str:
    if value is None:
        return "—"
    try:
        f = float(value)
    except (TypeError, ValueError):
        return str(value)
    if not np.isfinite(f):
        return "—"
    if f != 0.0 and (abs(f) < 1.0e-3 or abs(f) >= 1.0e5):
        return f"{f:.{digits}e}"
    return f"{f:.{digits}f}"


def _clean_branch(branch) -> dict:
    return {
        "stable": branch.stable,
        "unstable": ~branch.stable,
    }


# ---------------------------------------------------------------------------
# Workspace 1: process simulation
# ---------------------------------------------------------------------------


def workspace_process(params: BergParameters, branch) -> None:
    st.header("① 工艺模拟")
    st.caption(
        "零维、单靶、单反应气体动态 Berg 模型。所有计算统一调用 physics/solver 层；"
        "界面仅做单位换算与展示。"
    )
    reset_col, hint_col = st.columns([1, 3])
    with reset_col:
        st.button(
            "恢复案例默认参数",
            key="btn_reset_case",
            on_click=_reset_case,
            args=(st.session_state["case_name"],),
            width="stretch",
        )
    with hint_col:
        st.caption("修改参数会清空旧结果，避免不同参数的结果混用。")

    with st.expander("参数输入（界面单位，内部统一 SI）", expanded=True):
        groups: dict[str, list[str]] = {}
        for field, meta in PARAMETER_METADATA.items():
            groups.setdefault(meta["group"], []).append(field)
        for group, fields_list in groups.items():
            st.markdown(f"**{group}**")
            cols = st.columns(3)
            for idx, field in enumerate(fields_list):
                meta = PARAMETER_METADATA[field]
                lo, hi, step, fmt = PARAM_UI_LIMITS[field]
                with cols[idx % 3]:
                    widget_kwargs = dict(
                        min_value=float(lo),
                        max_value=float(hi),
                        step=float(step),
                        format=fmt,
                        key=f"param_{field}",
                        help=meta["meaning"],
                    )
                    if f"param_{field}" not in st.session_state:
                        widget_kwargs["value"] = float(parameter_to_ui(field, getattr(params, field)))
                    st.number_input(f"{meta['label']} [{meta['ui_unit']}]", **widget_kwargs)

    st.divider()
    st.subheader("稳态计算")
    q_col, btn_col = st.columns([2, 1])
    with q_col:
        q_steady = st.number_input(
            "稳态反应气体流量 Q (sccm)",
            min_value=0.0,
            step=0.1,
            format="%.4f",
            key="steady_q",
        )
    with btn_col:
        st.write("")
        run_steady = st.button("运行稳态计算", key="btn_steady", type="primary", width="stretch")

    if run_steady:
        try:
            states = find_steady_states(params, float(q_steady))
            st.session_state["steady_branch"] = branch
            st.session_state["steady_states"] = states
            st.session_state["steady_q_used"] = float(q_steady)
            frame = pd.DataFrame([s.to_row() for s in states])
            _put_csv("steady_states.csv", frame, "当前流量的全部稳态根与稳定性")
            _put_json(
                "steady_result.json",
                {
                    "case": st.session_state["case_name"],
                    "q_sccm": float(q_steady),
                    "parameters_si": params.to_dict(),
                    "states": frame.to_dict(orient="records"),
                    "branch_metrics": branch.metrics,
                },
                "稳态计算结果与全部分支根",
            )
            _put_csv(
                "steady_branch.csv",
                pd.DataFrame(
                    {
                        "q_sccm": branch.q_sccm,
                        "p_Pa": branch.p_Pa,
                        "theta_target": branch.theta_target,
                        "theta_collector": branch.theta_collector,
                        "relative_deposition_flux": branch.relative_deposition_flux,
                        "max_real_eigenvalue": branch.max_real_eigenvalue,
                        "stable": branch.stable,
                    }
                ),
                "完整参数化稳态分支 Q(p)",
            )
        except Exception as exc:  # noqa: BLE001
            st.error(f"稳态计算失败：{exc}")

    states = st.session_state.get("steady_states")
    if states:
        used_q = st.session_state.get("steady_q_used", q_steady)
        st.markdown(f"**Q = {used_q:.4f} sccm** 的稳态根（共 {len(states)} 个）")
        if len(states) > 1:
            st.info(
                "该流量位于双稳/多根区域。下表同时列出稳定与不稳定数学分支；"
                "实际动态扫描到达哪一支取决于初始状态与路径，不能仅由流量唯一决定。"
            )
        root_options = list(range(len(states)))
        if "steady_root_selector" in st.session_state and int(st.session_state["steady_root_selector"]) not in root_options:
            st.session_state.pop("steady_root_selector", None)
        if len(states) > 1:
            idx = st.selectbox(
                "选择要查看的稳态根",
                options=root_options,
                format_func=lambda i: (
                    f"根 {i + 1}: p={states[i].p_Pa:.5g} Pa, θ_t={states[i].theta_target:.3f}, "
                    f"{MODE_LABELS_ZH[states[i].mode]}, {'稳定' if states[i].stable else '不稳定'}"
                ),
                key="steady_root_selector",
            )
        else:
            idx = 0
        state = states[int(idx)]
        out = derived_outputs(params, state.p_Pa, state.theta_target, state.theta_collector)
        m = st.columns(4)
        m[0].metric("反应气体分压 p (Pa)", _fmt(state.p_Pa))
        m[1].metric("靶面覆盖率 θ_t", _fmt(state.theta_target, 4))
        m[2].metric("收集面覆盖率 θ_s", _fmt(state.theta_collector, 4))
        m[3].metric("相对沉积通量 Φ_rel", _fmt(state.relative_deposition_flux, 4))
        m2 = st.columns(4)
        m2[0].metric("运行模式", MODE_LABELS_ZH[state.mode])
        m2[1].metric("线性稳定性", "稳定" if state.stable else "不稳定")
        m2[2].metric("最大 Re(λ) (s^-1)", _fmt(state.max_real_eigenvalue, 4))
        m2[3].metric("靶总金属溅射通量 (m^-2 s^-1)", _fmt(float(out["target_total_metal_sputter_flux_m2_s"]), 3))
        m3 = st.columns(4)
        m3[0].metric("靶金属态溅射通量 (atoms m^-2 s^-1)", _fmt(float(out["target_metal_sputter_flux_m2_s"]), 3))
        m3[1].metric("靶化合物溅射通量 (units m^-2 s^-1)", _fmt(float(out["target_compound_sputter_flux_m2_s"]), 3))
        m3[2].metric("收集面金属沉积通量 (atoms m^-2 s^-1)", _fmt(float(out["collector_metal_deposition_flux_m2_s"]), 3))
        m3[3].metric("膜层化合物通量占比（代理）", _fmt(float(out["film_compound_fraction_proxy"]), 4))

        tree = pd.DataFrame([s.to_row() for s in states])
        show = tree.copy()
        for col in ["p_Pa", "q_sccm", "relative_deposition_flux", "max_real_eigenvalue"]:
            show[col] = show[col].map(lambda v: _fmt(v, 5))
        for col in ["theta_target", "theta_collector"]:
            show[col] = show[col].map(lambda v: _fmt(v, 4))
        show = show.rename(
            columns={
                "p_Pa": "p (Pa)",
                "theta_target": "θ_t",
                "theta_collector": "θ_s",
                "q_sccm": "Q (sccm)",
                "relative_deposition_flux": "Φ_rel",
                "stable": "稳定",
                "max_real_eigenvalue": "max Re(λ) (1/s)",
                "mode": "mode",
                "mode_zh": "运行模式",
            }
        )
        st.dataframe(show, width="stretch", hide_index=True)

        fig = hysteresis_overview_figure(branch, states=states)
        st.plotly_chart(fig, width="stretch", key="fig_steady_branch")
        _put_figure("figure_steady_branch.html", fig, "稳态分支与当前稳态点（交互图）")

    st.divider()
    st.subheader("动态计算")
    preset_protocols: list[Protocol] = []
    try:
        preset_protocols, preset_info = build_default_protocols(params)
    except Exception:
        preset_info = {}
    protocol_codes = [p.name for p in preset_protocols] + ["custom_step", "custom_ramp"]
    protocol_labels = {p.name: f"{p.name} — {p.description}" for p in preset_protocols}
    protocol_labels["custom_step"] = "自定义：流量阶跃（由初始平衡流量跳变到目标流量）"
    protocol_labels["custom_ramp"] = "自定义：线性流量斜坡"
    if st.session_state.get("dynamic_protocol_choice") not in protocol_codes:
        st.session_state.pop("dynamic_protocol_choice", None)
    choice = st.selectbox(
        "动态协议",
        options=protocol_codes,
        format_func=lambda c: protocol_labels.get(c, c),
        key="dynamic_protocol_choice",
    )

    protocol: Protocol | None = None
    if choice in protocol_labels and choice not in {"custom_step", "custom_ramp"}:
        protocol = next(p for p in preset_protocols if p.name == choice)
        st.caption(
            f"初始平衡流量 {protocol.initial_q_sccm:.3f} sccm（{protocol.initial_branch}），"
            f"时长 {protocol.time_s[-1]:.1f} s，{len(protocol.time_s)} 个输出点。{protocol.description}"
        )
    elif choice == "custom_step":
        c = st.columns(4)
        default_low = float(preset_info.get("q_low_sccm", 0.5))
        default_high = float(preset_info.get("q_high_sccm", 3.5))
        q_before = c[0].number_input("初始平衡流量 Q_before (sccm)", min_value=0.0, value=default_low, step=0.1, format="%.4f", key="dyn_step_q0")
        q_after = c[1].number_input("阶跃后流量 Q_after (sccm)", min_value=0.0, value=default_high, step=0.1, format="%.4f", key="dyn_step_q1")
        duration = c[2].number_input("模拟时长 (s)", min_value=0.1, value=float(preset_info.get("step_duration_s", 30.0)), step=1.0, key="dyn_step_duration")
        n_points = c[3].number_input("输出点数", min_value=2, max_value=2000, value=61, step=1, key="dyn_step_points")
        branch_choice = st.selectbox("初始平衡分支", ["low_p", "high_p", "auto"], key="dyn_step_branch")
        protocol = constant_protocol(
            "custom_step",
            q_after,
            initial_q_sccm=q_before,
            duration_s=duration,
            n_points=int(n_points),
            initial_branch=branch_choice,
            dataset="custom",
            description="自定义流量阶跃",
        )
    else:
        c = st.columns(4)
        default_low = float(preset_info.get("q_low_sccm", 0.5))
        default_high = float(preset_info.get("q_high_sccm", 3.5))
        q_start = c[0].number_input("起始流量 Q_start (sccm)", min_value=0.0, value=default_low, step=0.1, format="%.4f", key="dyn_ramp_start")
        q_end = c[1].number_input("终止流量 Q_end (sccm)", min_value=0.0, value=default_high, step=0.1, format="%.4f", key="dyn_ramp_end")
        duration = c[2].number_input("扫描时长 (s)", min_value=0.1, value=float(preset_info.get("ramp_duration_s", 200.0)), step=10.0, key="dyn_ramp_duration")
        n_points = c[3].number_input("输出点数", min_value=2, max_value=4000, value=121, step=1, key="dyn_ramp_points")
        branch_choice = st.selectbox("初始平衡分支", ["low_p", "high_p", "auto"], index=1 if q_start >= q_end else 0, key="dyn_ramp_branch")
        protocol = ramp_protocol(
            "custom_ramp",
            q_start,
            q_end,
            initial_q_sccm=q_start,
            duration_s=duration,
            n_points=int(n_points),
            initial_branch=branch_choice,
            dataset="custom",
            description="自定义线性流量斜坡",
        )

    with st.expander("求解器设置", expanded=False):
        sc = st.columns(4)
        method = sc[0].selectbox("ODE 方法", ["LSODA", "Radau", "BDF"], key="dyn_method_solver")
        rtol = sc[1].selectbox("相对容差 rtol", [1.0e-6, 1.0e-8, 1.0e-10], index=1, format_func=lambda v: f"{v:.0e}", key="dyn_rtol")
        max_step_input = sc[2].number_input("最大步长 max_step (s，0=不限)", min_value=0.0, value=0.0, step=0.1, key="dyn_max_step")
        compute_budget = sc[3].checkbox("计算粒子守恒预算", value=True, key="dyn_budget")
    run_dynamic = st.button("运行动态模拟", key="btn_dynamic", type="primary")
    if run_dynamic and protocol is not None:
        try:
            sim = simulate_protocol(
                params,
                protocol,
                method=method,
                rtol=float(rtol),
                max_step=np.inf if max_step_input <= 0 else float(max_step_input),
                compute_budget=bool(compute_budget),
            )
            st.session_state["dynamic_sim"] = sim
            st.session_state["dynamic_protocol_info"] = {
                "name": protocol.name,
                "description": protocol.description,
                "initial_q_sccm": protocol.initial_q_sccm,
                "initial_branch": protocol.initial_branch,
            }
            _put_csv("dynamic_trace.csv", sim.to_frame(), "动态模拟完整时间序列与派生通量")
            summary = sim.summary()
            summary["protocol_description"] = protocol.description
            summary["initial_q_sccm"] = protocol.initial_q_sccm
            if sim.budget is not None:
                summary["max_relative_conservation_closure_error"] = float(
                    np.max(sim.budget["relative_closure_error"])
                )
            _put_json("dynamic_summary.json", summary, "动态模拟摘要与守恒误差")
        except Exception as exc:  # noqa: BLE001
            st.error(f"动态模拟失败：{exc}")

    sim = st.session_state.get("dynamic_sim")
    if sim is not None:
        info = st.session_state.get("dynamic_protocol_info", {})
        st.markdown(f"**动态结果：{sim.protocol_name}** — {info.get('description', '')}")
        mm = st.columns(4)
        mm[0].metric("终态 p (Pa)", _fmt(float(sim.p_Pa[-1])))
        mm[1].metric("终态 θ_t", _fmt(float(sim.theta_target[-1]), 4))
        mm[2].metric("终态 θ_s", _fmt(float(sim.theta_collector[-1]), 4))
        mm[3].metric("终态 Φ_rel", _fmt(float(sim.derived["relative_deposition_flux"][-1]), 4))
        mm2 = st.columns(4)
        mm2[0].metric("终态模式", MODE_LABELS_ZH[str(sim.mode[-1])])
        mm2[1].metric("求解器", f"{sim.method}, nfev={sim.nfev}")
        if sim.budget is not None:
            mm2[2].metric("最大相对守恒闭合误差", _fmt(float(np.max(sim.budget["relative_closure_error"])), 3))
        consistency = steady_consistency_for_simulation(params, sim)
        mm2[3].metric("与终态流量最近稳态偏差 θ_t", _fmt(consistency["steady_theta_target_error"], 3))

        fig = dynamic_figure(sim)
        st.plotly_chart(fig, width="stretch", key="fig_dynamic")
        _put_figure("figure_dynamics.html", fig, "动态响应时间序列（交互图）")
        with st.expander("动态结果数据表", expanded=False):
            st.dataframe(sim.to_frame(), width="stretch", hide_index=True)
    else:
        st.info("选择协议与求解器设置后，点击“运行动态模拟”。")


# ---------------------------------------------------------------------------
# Workspace 2: hysteresis analysis
# ---------------------------------------------------------------------------


def workspace_hysteresis(params: BergParameters, branch) -> None:
    st.header("② 迟滞分析")
    st.caption(
        "区分数学稳态分支（Q(p) S 形曲线、鞍结折叠点、线性稳定性）与有限速率动态扫描路径。"
    )
    m = branch.metrics
    if m["has_hysteresis"]:
        st.success(
            f"当前参数存在迟滞：静态折叠 Q_lower={m['q_flow_lower_fold_sccm']:.4f} sccm，"
            f"Q_upper={m['q_flow_upper_fold_sccm']:.4f} sccm，宽度 {m['hysteresis_width_sccm']:.4f} sccm。"
        )
    else:
        st.warning("当前参数下稳态分支无迟滞折叠；动态扫描仍可用于观察瞬态路径。")

    c = st.columns(4)
    q_low = c[0].number_input("低流量 Q_low (sccm)", min_value=0.0, step=0.1, format="%.4f", key="hyst_q_low")
    q_high = c[1].number_input("高流量 Q_high (sccm)", min_value=0.0, step=0.1, format="%.4f", key="hyst_q_high")
    duration = c[2].number_input("单程扫描时长 (s)", min_value=1.0, step=10.0, key="hyst_duration")
    n_points = c[3].number_input("输出点数", min_value=11, max_value=4000, step=20, key="hyst_points")
    sc = st.columns(4)
    method = sc[0].selectbox("ODE 方法", ["LSODA", "Radau", "BDF"], key="hyst_method")
    rtol = sc[1].selectbox("相对容差 rtol", [1.0e-6, 1.0e-8, 1.0e-10], index=1, format_func=lambda v: f"{v:.0e}", key="hyst_rtol")
    rate_check = sc[2].checkbox("同时做扫描速率收敛检查（4 个时长）", value=False, key="hyst_rate_check")
    run_scan = sc[3].button("运行双向扫描", key="btn_scan", type="primary", width="stretch")
    if run_scan:
        try:
            if not 0.0 <= q_low < q_high:
                raise ValueError("需要 0 <= Q_low < Q_high")
            scan = run_bidirectional_scan(
                params,
                float(q_low),
                float(q_high),
                duration_s=float(duration),
                n_points=int(n_points),
                method=method,
                rtol=float(rtol),
            )
            analysis = analyze_scan(scan, branch)
            st.session_state["scan"] = scan
            st.session_state["scan_analysis"] = analysis
            st.session_state["steady_branch"] = branch
            scan_df = pd.concat([scan["forward"].to_frame(), scan["reverse"].to_frame()], ignore_index=True)
            scan_df["scan_direction"] = ["forward"] * len(scan["forward"].time_s) + ["reverse"] * len(scan["reverse"].time_s)
            _put_csv("hysteresis_scan.csv", scan_df, "正反向动态扫描时间序列")
            _put_json("hysteresis_metrics.json", analysis, "静态折叠与动态跃迁对照指标")
            if rate_check:
                rate_df = run_scan_rate_study(
                    params,
                    branch,
                    float(q_low),
                    float(q_high),
                    base_duration_s=float(duration),
                    n_points=401,
                    method=method,
                    rtol=float(rtol),
                )
                st.session_state["scan_rate_table"] = rate_df
                _put_csv("scan_rate_convergence.csv", rate_df, "不同扫描时长下的动态跃迁流量")
        except Exception as exc:  # noqa: BLE001
            st.error(f"双向扫描失败：{exc}")

    if "scan" in st.session_state and "scan_analysis" in st.session_state:
        scan = st.session_state["scan"]
        analysis = st.session_state["scan_analysis"]
        st.subheader("扫描结果与分支对照")
        row1 = st.columns(4)
        row1[0].metric("静态 Q_upper（金属→化合物折叠）", _fmt(analysis["static_q_upper_fold_sccm"], 4))
        row1[1].metric("静态 Q_lower（化合物→金属折叠）", _fmt(analysis["static_q_lower_fold_sccm"], 4))
        row1[2].metric("静态迟滞宽度 (sccm)", _fmt(analysis["static_hysteresis_width_sccm"], 4))
        row1[3].metric("动态迟滞宽度 (sccm)", _fmt(analysis["dynamic_hysteresis_width_sccm"], 4))
        row2 = st.columns(4)
        row2[0].metric("正向动态跃迁 Q (sccm)", _fmt(analysis["forward"]["jump_flow_sccm"], 4))
        row2[1].metric("反向动态跃迁 Q (sccm)", _fmt(analysis["reverse"]["jump_flow_sccm"], 4))
        row2[2].metric("正向有限速率滞后 (sccm)", _fmt(analysis["forward_finite_rate_lag_sccm"], 4))
        row2[3].metric("反向有限速率滞后 (sccm)", _fmt(analysis["reverse_finite_rate_lag_sccm"], 4))
        st.caption(
            f"扫描时长 {analysis['ramp_duration_s']:.1f} s，速率 {analysis['ramp_rate_sccm_per_s']:.4g} sccm/s。"
            "正向跃迁在静态上折叠点之后发生（滞后为正），反向跃迁在静态下折叠点之前发生（滞后为负）；"
            "延长扫描时长，动态跃迁流量向数学折叠点收敛。数学稳态分支的三根区间不代表可直接停留的工作点："
            "中间分支线性不稳定，而稳定分支之间的实际切换由动态路径决定。"
        )
        fig = hysteresis_overview_figure(branch, scan, analysis)
        st.plotly_chart(fig, width="stretch", key="fig_hysteresis")
        _put_figure("figure_hysteresis.html", fig, "稳态分支与正反向动态扫描（交互图）")

        with st.expander("稳态折叠点与扫描跃迁明细", expanded=False):
            fold_rows = []
            for key, label in (("upper_flow_fold", "上折叠（局部极大 Q）"), ("lower_flow_fold", "下折叠（局部极小 Q）")):
                if key in branch.folds:
                    f = branch.folds[key]
                    fold_rows.append(
                        {
                            "fold": label,
                            "Q (sccm)": _fmt(f["q_sccm"], 4),
                            "p (Pa)": _fmt(f["p_Pa"], 5),
                            "θ_t": _fmt(f["theta_target"], 4),
                            "θ_s": _fmt(f["theta_collector"], 4),
                            "mode": f["mode"],
                        }
                    )
            if fold_rows:
                st.dataframe(pd.DataFrame(fold_rows), width="stretch", hide_index=True)
            jump_rows = []
            for direction in ("forward", "reverse"):
                info = analysis[direction]
                jump_rows.append(
                    {
                        "direction": direction,
                        "jump_time_s": _fmt(info["jump_time_s"], 3),
                        "jump_flow_sccm": _fmt(info["jump_flow_sccm"], 4),
                        "jump_p_Pa": _fmt(info["jump_p_Pa"], 5),
                        "theta_before": _fmt(info["theta_before"], 4),
                        "theta_after": _fmt(info["theta_after"], 4),
                        "rel_flux_before": _fmt(info["rel_flux_before"], 4),
                        "rel_flux_after": _fmt(info["rel_flux_after"], 4),
                    }
                )
            st.dataframe(pd.DataFrame(jump_rows), width="stretch", hide_index=True)
            st.caption(
                "稳定性判据：三维平衡点 Jacobian 的全部特征值实部为负则线性稳定；"
                "稳定分支对应 dQ/dp > 0，不稳定中间分支对应 dQ/dp < 0。"
            )

        if "scan_rate_table" in st.session_state:
            rate_df = st.session_state["scan_rate_table"]
            st.markdown("**扫描速率收敛检查**")
            fig_rate = scan_rate_figure(rate_df)
            st.plotly_chart(fig_rate, width="stretch", key="fig_scan_rate")
            _put_figure("figure_scan_rate.html", fig_rate, "扫描速率收敛检查（交互图）")
            show = rate_df.copy()
            for col in show.columns:
                if col != "duration_s":
                    show[col] = show[col].map(lambda v: _fmt(v, 4))
            st.dataframe(show, width="stretch", hide_index=True)

    st.divider()
    st.subheader("参数影响分析")
    st.caption("同时计算抽速 S_p、靶面积 A_t、离子电流密度 J_i 与靶粘附系数 α_t 的稳态折叠流量与迟滞宽度。")
    sweep_points = st.number_input("每个参数的扫描点数", min_value=5, max_value=41, value=15, step=1, key="sweep_points")
    run_sweeps = st.button("运行参数影响扫描", key="btn_sweeps", type="primary")
    if run_sweeps:
        try:
            fields = [
                "pumping_speed_m3_s",
                "target_area_m2",
                "ion_current_density_A_m2",
                "alpha_target",
            ]
            sweeps = {
                field: sweep_hysteresis_parameter(params, field, n_points=int(sweep_points))
                for field in fields
            }
            st.session_state["sweeps"] = sweeps
            all_df = pd.concat(sweeps.values(), ignore_index=True)
            _put_csv("parameter_sweeps.csv", all_df, "四类工艺参数对折叠流量与迟滞宽度的影响")
        except Exception as exc:  # noqa: BLE001
            st.error(f"参数影响扫描失败：{exc}")

    if "sweeps" in st.session_state:
        sweeps = st.session_state["sweeps"]
        fig_s = parameter_effect_figure(sweeps)
        st.plotly_chart(fig_s, width="stretch", key="fig_sweeps")
        _put_figure("figure_parameter_effects.html", fig_s, "参数影响分析（交互图）")
        summary_rows = []
        for field, df in sweeps.items():
            summary_rows.append(
                {
                    "参数": PARAMETER_METADATA[field]["label"],
                    "界面单位": PARAMETER_METADATA[field]["ui_unit"],
                    "范围": f"{df['ui_value'].min():.4g} – {df['ui_value'].max():.4g}",
                    "迟滞宽度范围 (sccm)": f"{df['hysteresis_width_sccm'].min():.4g} – {df['hysteresis_width_sccm'].max():.4g}",
                    "任一点无迟滞": "否" if df["has_hysteresis"].all() else "是",
                }
            )
        st.dataframe(pd.DataFrame(summary_rows), width="stretch", hide_index=True)


# ---------------------------------------------------------------------------
# Workspace 3: parameter identification
# ---------------------------------------------------------------------------


def _clear_fit_outputs() -> None:
    for key in [
        "ident_fit",
        "ident_profiles",
        "ident_identifiability",
        "ident_train_eval",
        "ident_val_eval",
        "ident_truth_val_eval",
        "ident_channel_comparison",
    ]:
        st.session_state.pop(key, None)
    stale_artifacts = {
        "fit_parameters.csv",
        "fit_summary.json",
        "train_predictions.csv",
        "validation_metrics.csv",
        "validation_predictions.csv",
        "profile_likelihood.json",
        "channel_comparison.csv",
        "channel_comparison.json",
        "figure_correlation.html",
        "figure_validation.html",
        "figure_profiles.html",
        "figure_channel_comparison.html",
    }
    artifacts = st.session_state.get("artifacts", {})
    for name in stale_artifacts:
        artifacts.pop(name, None)


def _render_fit_setup(case_name: str, params: BergParameters) -> None:
    selected = st.session_state.get("ident_params", [])
    if not selected:
        return
    st.markdown("**待反演参数、初始猜测与边界**")
    header = st.columns([2.2, 1, 1, 1])
    header[0].markdown("参数")
    header[1].markdown("初始猜测")
    header[2].markdown("下界")
    header[3].markdown("上界")
    defaults = _fit_bounds_for_case(case_name, params)
    for name in selected:
        init_def, lo_def, hi_def = defaults[name]
        st.session_state.setdefault(f"ident_init_{name}", init_def)
        st.session_state.setdefault(f"ident_lo_{name}", lo_def)
        st.session_state.setdefault(f"ident_hi_{name}", hi_def)
    for name in selected:
        cols = st.columns([2.2, 1, 1, 1])
        cols[0].markdown(f"{FIT_OPTION_LABELS[name]} (`{name}`)")
        cols[1].number_input(
            f"初始 {name}",
            min_value=0.0,
            step=0.01,
            format="%.4f",
            key=f"ident_init_{name}",
            label_visibility="collapsed",
        )
        cols[2].number_input(
            f"下界 {name}",
            min_value=0.0,
            step=0.01,
            format="%.4f",
            key=f"ident_lo_{name}",
            label_visibility="collapsed",
        )
        cols[3].number_input(
            f"上界 {name}",
            min_value=0.0,
            step=0.01,
            format="%.4f",
            key=f"ident_hi_{name}",
            label_visibility="collapsed",
        )


def workspace_inference(params: BergParameters, branch) -> None:
    st.header("③ 参数辨识")
    st.caption(
        "物理约束有界非线性最小二乘反演。默认数据为带噪声合成观测，仅用于数值与方法验证，"
        "不是真实磁控溅射实验验证。"
    )

    source = st.radio(
        "观测数据来源",
        ["synthetic", "csv"],
        format_func=lambda s: "生成合成观测数据" if s == "synthetic" else "导入 CSV 观测（标准宽表格式）",
        horizontal=True,
        key="ident_source",
    )

    st.markdown("**观测通道与待反演参数**")
    c = st.columns(2)
    channels = c[0].multiselect(
        "观测通道",
        options=list(ALL_CHANNELS),
        format_func=lambda ch: CHANNEL_LABELS.get(ch, ch),
        key="ident_channels",
    )
    param_names = c[1].multiselect(
        "待反演参数",
        options=ALL_FIT_OPTIONS,
        format_func=lambda n: FIT_OPTION_LABELS.get(n, n),
        key="ident_params",
    )
    _render_fit_setup(st.session_state["case_name"], params)

    with st.expander("合成噪声与随机种子设置", expanded=True):
        nc = st.columns(4)
        for i, (ch, label) in enumerate(
            [("p_Pa", "分压相对噪声"), ("rel_flux", "通量相对噪声"), ("oes", "OES 相对噪声")]
        ):
            if f"noise_rel_{ch}" not in st.session_state:
                st.session_state[f"noise_rel_{ch}"] = float(DEFAULT_NOISE[ch]["relative"])
            nc[i].number_input(
                f"{label}（标准差/信号）",
                min_value=0.001,
                max_value=0.20,
                step=0.005,
                format="%.4f",
                key=f"noise_rel_{ch}",
            )
        nc[3].number_input("随机种子", min_value=0, max_value=10**9, step=1, key="ident_seed")

    if source == "synthetic":
        st.caption(
            "合成数据使用当前侧栏案例参数作为真值，覆盖训练工况（阶跃上升、阶跃下降、正向慢扫描）"
            "与独立验证工况（窗口内阶跃保持、反向慢扫描）。噪声与种子在生成时固定。"
        )
        if st.button("① 生成合成观测数据", key="btn_generate", type="primary"):
            if not 0 <= int(st.session_state["ident_seed"]) <= 10**9:
                st.error("随机种子非法")
            else:
                try:
                    protocols, info = build_default_protocols(params)
                    noise = _noise_from_widgets()
                    seed = int(st.session_state["ident_seed"])
                    obs = generate_synthetic_observations(
                        params,
                        protocols,
                        channels=ALL_CHANNELS,
                        noise=noise,
                        seed=seed,
                    )
                    _clear_fit_outputs()
                    st.session_state.update(
                        {
                            "ident_observations": obs,
                            "ident_protocols": protocols,
                            "ident_info": info,
                            "ident_truth": params.to_dict(),
                            "ident_noise": noise,
                            "ident_run_seed": seed,
                            "ident_train_dataset": "train",
                            "ident_val_dataset": "validation",
                            "ident_from_csv": False,
                        }
                    )
                    _put_csv("synthetic_observations.csv", obs, "带噪声合成观测数据（含训练/验证协议）")
                    _put_json(
                        "synthetic_truth.json",
                        {
                            "case": st.session_state["case_name"],
                            "parameters_si": params.to_dict(),
                            "noise": noise,
                            "seed": seed,
                            "protocols": info,
                            "channels": list(ALL_CHANNELS),
                        },
                        "合成数据真值、噪声配置与协议参数",
                    )
                except Exception as exc:  # noqa: BLE001
                    st.error(f"合成数据生成失败（可能当前参数无迟滞，无法构建默认协议）：{exc}")
    else:
        st.caption(
            "CSV 必需列：protocol_id, time_s, q_sccm，以及至少一个观测通道列（p_Pa / rel_flux / oes）。"
            "可选列：dataset（train/validation）、q_init_sccm（初始平衡流量）、initial_branch（low_p/high_p/auto）。"
            "同一协议内时间必须严格递增；阶跃请用 q_init_sccm 表示。"
        )
        uploaded = st.file_uploader("上传观测 CSV", type=["csv"], key="ident_csv_uploader")
        if st.button("载入 CSV 数据", key="btn_load_csv"):
            if uploaded is None:
                st.error("请先选择 CSV 文件")
            else:
                try:
                    raw = uploaded.getvalue()
                    frame = load_observations_csv(io.BytesIO(raw))
                    protocols = protocols_from_observations(frame)
                    datasets = list(dict.fromkeys(frame["dataset"].astype(str).tolist()))
                    train_ds = "train" if "train" in datasets else datasets[0]
                    val_ds = "validation" if "validation" in datasets and "validation" != train_ds else None
                    _clear_fit_outputs()
                    st.session_state.update(
                        {
                            "ident_observations": frame,
                            "ident_protocols": protocols,
                            "ident_info": {},
                            "ident_truth": None,
                            "ident_noise": _noise_from_widgets(),
                            "ident_run_seed": None,
                            "ident_train_dataset": train_ds,
                            "ident_val_dataset": val_ds,
                            "ident_from_csv": True,
                        }
                    )
                    _put_csv("loaded_observations.csv", frame, "导入的观测数据（规范化副本）")
                    st.success(f"已载入 {len(frame)} 行、{len(protocols)} 个协议；数据集标签 {datasets}")
                except Exception as exc:  # noqa: BLE001
                    st.error(f"CSV 载入失败：{exc}")

    obs_df: pd.DataFrame | None = st.session_state.get("ident_observations")
    protocols: list[Protocol] | None = st.session_state.get("ident_protocols")
    if obs_df is not None and protocols is not None:
        ds_counts = obs_df.groupby(["dataset", "protocol_id"]).size().reset_index(name="rows")
        st.markdown("**当前观测数据**")
        st.dataframe(ds_counts, width="stretch", hide_index=True)
        st.caption(
            f"训练数据集：`{st.session_state.get('ident_train_dataset')}`；"
            f"独立验证数据集：`{st.session_state.get('ident_val_dataset')}`；"
            f"来源：{'CSV 导入' if st.session_state.get('ident_from_csv') else '合成生成'}。"
        )
        with st.expander("观测数据预览", expanded=False):
            st.dataframe(obs_df.head(30), width="stretch", hide_index=True)

    fit_ready = obs_df is not None and protocols is not None and bool(param_names) and bool(channels)
    run_fit = st.button("② 执行参数反演", key="btn_fit", type="primary", disabled=not fit_ready)
    if run_fit:
        frame = observation_frame(obs_df)
        train_ds = st.session_state.get("ident_train_dataset", "train")
        subset = frame[frame["dataset"].astype(str) == str(train_ds)]
        missing_channels = [
            ch for ch in channels if ch not in frame.columns or not subset[ch].notna().any()
        ]
        if missing_channels:
            st.error(f"训练数据集中缺少选定通道的有效观测：{missing_channels}")
        elif len(subset) == 0:
            st.error(f"数据集中没有 dataset={train_ds!r} 的观测")
        else:
            lower = {name: float(st.session_state[f"ident_lo_{name}"]) for name in param_names}
            upper = {name: float(st.session_state[f"ident_hi_{name}"]) for name in param_names}
            initial = {name: float(st.session_state[f"ident_init_{name}"]) for name in param_names}
            bad = [name for name in param_names if lower[name] >= upper[name]]
            bad_init = [name for name in param_names if not (lower[name] <= initial[name] <= upper[name])]
            if bad:
                st.error(f"参数下界必须严格小于上界：{bad}")
            elif bad_init:
                st.error(f"初始猜测必须位于边界内：{bad_init}")
            else:
                noise_cfg = (
                    st.session_state.get("ident_noise")
                    if not st.session_state.get("ident_from_csv")
                    else _noise_from_widgets()
                )
                try:
                    with st.spinner("正在积分正演模型并执行有界非线性最小二乘反演..."):
                        fit = fit_parameters(
                            params,
                            frame,
                            protocols,
                            param_names,
                            lower,
                            upper,
                            channels=channels,
                            initial=initial,
                            noise=noise_cfg,
                            dataset=train_ds,
                            max_nfev=120,
                        )
                        ident = identifiability_summary(fit, profiles=None)
                        fitted_params = params.with_updates(**fit.param_dict())
                        train_eval = evaluate_predictions(
                            fitted_params,
                            frame,
                            protocols,
                            channels,
                            noise=noise_cfg,
                            dataset=train_ds,
                        )
                        val_ds = st.session_state.get("ident_val_dataset")
                        val_eval = None
                        truth_val_eval = None
                        if val_ds is not None and (frame["dataset"].astype(str) == str(val_ds)).any():
                            val_eval = evaluate_predictions(
                                fitted_params,
                                frame,
                                protocols,
                                channels,
                                noise=noise_cfg,
                                dataset=val_ds,
                            )
                            if st.session_state.get("ident_truth") is not None:
                                truth_val_eval = evaluate_predictions(
                                    params,
                                    frame,
                                    protocols,
                                    channels,
                                    noise=noise_cfg,
                                    dataset=val_ds,
                                )
                    _clear_fit_outputs()
                    st.session_state.update(
                        {
                            "ident_fit": fit,
                            "ident_identifiability": ident,
                            "ident_train_eval": train_eval,
                            "ident_val_eval": val_eval,
                            "ident_truth_val_eval": truth_val_eval,
                        }
                    )
                    truth = st.session_state.get("ident_truth")
                    fit_frame = fit.to_frame(truth)
                    _put_csv("fit_parameters.csv", fit_frame, "反演参数估计、标准误、边界与真值对照")
                    fit_summary = fit.summary_dict()
                    fit_summary["identifiability"] = ident
                    fit_summary["train_overall"] = train_eval["overall"]
                    fit_summary["validation_overall"] = val_eval["overall"] if val_eval else None
                    _put_json("fit_summary.json", fit_summary, "反演摘要、灵敏度与可辨识性诊断")
                    if len(train_eval["predictions"]):
                        _put_csv("train_predictions.csv", train_eval["predictions"], "训练工况拟合预测")
                    if val_eval is not None and len(val_eval["predictions"]):
                        _put_csv("validation_predictions.csv", val_eval["predictions"], "独立验证工况预测")
                        _put_csv("validation_metrics.csv", val_eval["metrics"], "独立验证误差指标")
                except Exception as exc:  # noqa: BLE001
                    st.error(f"参数反演失败：{exc}")

    fit = st.session_state.get("ident_fit")
    if fit is not None:
        st.divider()
        st.subheader("反演结果与可辨识性")
        ident = st.session_state.get("ident_identifiability")
        truth = st.session_state.get("ident_truth")
        row = st.columns(4)
        row[0].metric("χ² / dof", f"{_fmt(fit.chi2, 2)} / {fit.dof}")
        row[1].metric("约化 χ²", _fmt(fit.reduced_chi2, 3))
        row[2].metric("相对灵敏度条件数", _fmt(fit.condition_number, 2))
        row[3].metric("相对秩", f"{fit.relative_rank} / {len(fit.param_names)}")
        if fit.success:
            st.caption(f"优化收敛：{fit.message}（nfev={fit.nfev}，njev={fit.njev}，通道={fit.channels}）")
        else:
            st.warning(f"优化未完全收敛：{fit.message}")
        if ident is not None:
            if ident["identifiable"]:
                st.success("可辨识性结论：" + ident["verdict"])
            else:
                st.warning("可辨识性结论：" + ident["verdict"])
            st.caption(
                f"max|r|={_fmt(ident['max_abs_correlation'], 3)}（{ident['max_correlation_pair']}），"
                f"最小相对奇异值={_fmt(ident['min_relative_singular_value'], 3)}，"
                f"实际秩（阈值 1e-6）={ident['practical_rank']}/{ident['n_parameters']}。"
            )
        fit_frame = fit.to_frame(truth)
        rename = {
            "parameter": "参数",
            "x0": "初始猜测",
            "estimate": "估计值",
            "std_error": "标准误（已知噪声）",
            "std_error_scaled": "标准误（约化χ²缩放）",
            "relative_std_error": "相对标准误",
            "lower_bound": "下界",
            "upper_bound": "上界",
            "true_value": "真值",
            "abs_error": "绝对误差",
            "rel_error": "相对误差",
            "z_score": "z 分数",
        }
        st.dataframe(fit_frame.rename(columns=rename), width="stretch", hide_index=True)
        if truth is None:
            st.caption("当前为 CSV 导入数据，无合成真值列；标准误按已知噪声标准差计算。")
        else:
            st.caption("合成案例：真值来自生成数据时的当前参数；z 分数 = (估计值 - 真值)/标准误。")
        corr = fit.correlation
        if np.all(np.isfinite(corr)):
            fig_corr = correlation_heatmap_figure(corr, fit.param_names)
            st.plotly_chart(fig_corr, width="stretch", key="fig_corr")
            _put_figure("figure_correlation.html", fig_corr, "参数相关系数矩阵（交互图）")
        else:
            st.warning("相关系数矩阵不可用：灵敏度矩阵数值秩亏。")

        train_eval = st.session_state.get("ident_train_eval")
        if train_eval:
            st.caption(
                f"训练工况标准化残差 RMS = {_fmt(train_eval['overall']['rmse_over_sigma'], 3)}"
                f"（n={train_eval['overall']['n']}，越大表示拟合越差；接近 1 表示与噪声水平一致）。"
            )

        val_eval = st.session_state.get("ident_val_eval")
        truth_val_eval = st.session_state.get("ident_truth_val_eval")
        st.markdown("**独立验证工况预测**")
        if val_eval is None:
            st.info("当前观测数据没有 validation 标签的留出工况，无法做独立工况验证；仅展示训练拟合。")
        else:
            vrow = st.columns(3)
            vrow[0].metric("验证标准化残差 RMS", _fmt(val_eval["overall"]["rmse_over_sigma"], 3))
            if truth_val_eval is not None:
                vrow[1].metric("真值参数验证 RMS", _fmt(truth_val_eval["overall"]["rmse_over_sigma"], 3))
            vrow[2].metric("验证观测点数", str(val_eval["overall"]["n"]))
            vmetrics = val_eval["metrics"].copy()
            for col in ["rmse", "mae", "bias", "max_abs_error", "nrmse_mean", "rmse_over_sigma", "r2"]:
                if col in vmetrics.columns:
                    vmetrics[col] = vmetrics[col].map(lambda v: _fmt(v, 5))
            st.dataframe(vmetrics, width="stretch", hide_index=True)
            pred_df = val_eval["predictions"]
            if len(pred_df):
                ch = st.selectbox(
                    "验证图显示通道",
                    options=[c for c in channels if c in set(pred_df["channel"])],
                    format_func=lambda c: CHANNEL_LABELS.get(c, c),
                    key="ident_val_channel",
                )
                fig_val = validation_predictions_figure(pred_df, ch)
                st.plotly_chart(fig_val, width="stretch", key="fig_validation")
                _put_figure("figure_validation.html", fig_val, "独立验证工况预测图（交互图）")

        st.divider()
        st.markdown("**进一步诊断**")
        bc = st.columns(3)
        run_prof = bc[0].button("③ 计算轮廓似然（较慢）", key="btn_profiles")
        run_comp = bc[1].button("④ 单/多观测量对照", key="btn_channel_compare")
        run_unid = bc[2].button("⑤ 不可辨识反例", key="btn_unidentifiable")

        if run_prof:
            try:
                noise_cfg = st.session_state.get("ident_noise") or _noise_from_widgets()
                with st.spinner("正在逐点固定参数并重优化其余参数，计算轮廓似然..."):
                    profiles = run_profiles(
                        fit,
                        params,
                        observation_frame(obs_df),
                        protocols,
                        noise=noise_cfg,
                        n_points=11,
                        span_sigma=4.0,
                        max_nfev=50,
                    )
                    ident_prof = identifiability_summary(fit, profiles)
                st.session_state["ident_profiles"] = profiles
                st.session_state["ident_identifiability"] = ident_prof
                prof_rows = []
                for name, prof in profiles.items():
                    prof_rows.append(
                        {
                            "parameter": name,
                            "fixed_grid": prof.fixed_values,
                            "chi2": prof.chi2,
                            "delta_chi2": prof.delta_chi2,
                            "ci_low": prof.ci_low,
                            "ci_high": prof.ci_high,
                            "ci_bounded_low": prof.ci_bounded_low,
                            "ci_bounded_high": prof.ci_bounded_high,
                            "threshold": prof.threshold,
                            "fit_x": list(fit.x),
                            "parameters_si": params.to_dict(),
                            "channels": fit.channels,
                        }
                    )
                _put_json("profile_likelihood.json", prof_rows, "轮廓似然曲线与 95% 置信区间")
            except Exception as exc:  # noqa: BLE001
                st.error(f"轮廓似然计算失败：{exc}")
        if run_comp:
            if not channels:
                st.error("请先选择至少一个观测通道")
            elif len(set(param_names)) == 0:
                st.error("请先选择待反演参数")
            else:
                lower = {name: float(st.session_state[f"ident_lo_{name}"]) for name in param_names}
                upper = {name: float(st.session_state[f"ident_hi_{name}"]) for name in param_names}
                initial = {name: float(st.session_state[f"ident_init_{name}"]) for name in param_names}
                noise_cfg = (
                    st.session_state.get("ident_noise")
                    if not st.session_state.get("ident_from_csv")
                    else _noise_from_widgets()
                )
                try:
                    with st.spinner("正在用相同参数与训练工况运行单通道/多通道反演对照..."):
                        comp = single_vs_multi_comparison(
                            params,
                            observation_frame(obs_df),
                            protocols,
                            param_names,
                            lower,
                            upper,
                            initial,
                            noise=noise_cfg,
                            true_values=truth,
                            dataset=st.session_state.get("ident_train_dataset", "train"),
                            validation_dataset=st.session_state.get("ident_val_dataset"),
                            max_nfev=100,
                        )
                    if len(comp["summary"]) == 0:
                        st.error("当前数据缺少用于对照的观测通道。")
                    else:
                        st.session_state["ident_channel_comparison"] = comp
                        _put_csv("channel_comparison.csv", comp["summary"], "单观测量与多观测量反演对照")
                        comp_json = [
                            {
                                "key": row["key"],
                                "label": row["label"],
                                "channels": row["channels"],
                                "summary": row,
                                "identifiability": {
                                    k: v for k, v in comp["identifiability"][row["key"]].items() if k != "correlation"
                                },
                            }
                            for _, row in comp["summary"].iterrows()
                        ]
                        _put_json("channel_comparison.json", comp_json, "单/多观测量对照诊断摘要")
                except Exception as exc:  # noqa: BLE001
                    st.error(f"单/多观测量对照失败：{exc}")
        if run_unid:
            try:
                with st.spinner("正在计算压力受控稳态靶面 OES 简并反例..."):
                    bench = fit_steady_target_oes_benchmark(get_case("synthetic_lab"))
                st.session_state["unident_bench"] = bench
                _put_csv(
                    "unidentifiable_fits.csv",
                    pd.concat([bench["fit_a"].to_frame(bench["true_values"]), bench["fit_b"].to_frame(bench["true_values"])], ignore_index=True),
                    "不可辨识反例：两个不同起点的稳态 OES 拟合",
                )
                _put_csv("unidentifiable_profile.csv", bench["profile"].to_frame(), "不可辨识反例：平坦轮廓似然")
                _put_json(
                    "unidentifiable_summary.json",
                    {
                        "fit_a": bench["fit_a"].summary_dict(),
                        "fit_b": bench["fit_b"].summary_dict(),
                        "identifiability": bench["identifiability"],
                        "true_values": bench["true_values"],
                        "p_star_true_Pa": bench["p_star_true_Pa"],
                        "p_star_a_Pa": bench["p_star_a_Pa"],
                        "p_star_b_Pa": bench["p_star_b_Pa"],
                        "profile": bench["profile"].summary_dict(),
                    },
                    "不可辨识反例摘要",
                )
            except Exception as exc:  # noqa: BLE001
                st.error(f"不可辨识反例计算失败：{exc}")
    else:
        # 反演尚未运行时也允许直接运行与拟合独立的不可辨识反例。
        st.divider()
        st.markdown("**独立诊断：不可辨识反例**")
        run_unid_only = st.button("⑤ 运行不可辨识反例（压力受控稳态靶面 OES）", key="btn_unidentifiable_only")
        if run_unid_only:
            try:
                with st.spinner("正在计算压力受控稳态靶面 OES 简并反例..."):
                    bench = fit_steady_target_oes_benchmark(get_case("synthetic_lab"))
                st.session_state["unident_bench"] = bench
                _put_csv("unidentifiable_fits.csv", pd.concat([bench["fit_a"].to_frame(bench["true_values"]), bench["fit_b"].to_frame(bench["true_values"])], ignore_index=True), "不可辨识反例：两个不同起点的稳态 OES 拟合")
                _put_csv("unidentifiable_profile.csv", bench["profile"].to_frame(), "不可辨识反例：平坦轮廓似然")
            except Exception as exc:  # noqa: BLE001
                st.error(f"不可辨识反例计算失败：{exc}")

    profiles = st.session_state.get("ident_profiles")
    if profiles:
        st.markdown("**轮廓似然（95% 置信区间判据 Δχ² ≤ 3.84）**")
        fig_prof = profiles_figure(profiles, fit)
        st.plotly_chart(fig_prof, width="stretch", key="fig_profiles")
        _put_figure("figure_profiles.html", fig_prof, "轮廓似然曲线（交互图）")
        ci_rows = []
        for name, prof in profiles.items():
            ci_rows.append(
                {
                    "参数": name,
                    "95% CI 下限": _fmt(prof.ci_low, 6),
                    "95% CI 上限": _fmt(prof.ci_high, 6),
                    "下限触界": "是" if not prof.ci_bounded_low else "否",
                    "上限触界": "是" if not prof.ci_bounded_high else "否",
                    "重优化次数": prof.n_optimizations,
                    "失败次数": prof.n_failed,
                }
            )
        st.dataframe(pd.DataFrame(ci_rows), width="stretch", hide_index=True)
        ident_prof = st.session_state.get("ident_identifiability")
        if ident_prof:
            if ident_prof["identifiable"]:
                st.success("含轮廓似然的结论：" + ident_prof["verdict"])
            else:
                st.warning("含轮廓似然的结论：" + ident_prof["verdict"])

    comp = st.session_state.get("ident_channel_comparison")
    if comp is not None:
        st.markdown("**单观测量与多观测量对照**")
        summary = comp["summary"]
        show_cols = [
            "label",
            "kind",
            "channels",
            "condition_number",
            "max_abs_correlation",
            "identifiable_no_profile",
            "val_rmse_over_sigma",
            "val_nRMSE_mean",
        ]
        available_cols = [c for c in show_cols if c in summary.columns]
        extra = [c for c in summary.columns if c.endswith("_estimate") or c.endswith("_std_error")]
        show = summary[available_cols + extra].copy()
        rename = {
            "label": "方案",
            "kind": "类型",
            "channels": "通道",
            "condition_number": "条件数",
            "max_abs_correlation": "max|r|",
            "identifiable_no_profile": "可辨识（无轮廓）",
            "val_rmse_over_sigma": "验证残差/噪声",
            "val_nRMSE_mean": "验证平均 NRMSE",
        }
        show = show.rename(columns=rename)
        st.dataframe(show, width="stretch", hide_index=True)
        fig_comp = channel_comparison_figure(summary)
        st.plotly_chart(fig_comp, width="stretch", key="fig_channel_comp")
        _put_figure("figure_channel_comparison.html", fig_comp, "单/多观测量对照（交互图）")
        st.caption(
            "多观测量同时约束靶面与气相/沉积侧信息，通常降低参数相关性与标准误；"
            "仅用相对沉积通量时 α_t 与 α_s 可呈强相关（|r| 接近 1），应标记为弱可辨识。"
        )

    bench = st.session_state.get("unident_bench")
    if bench is not None:
        st.markdown("**不可辨识反例：压力受控稳态靶面 OES（α_t 与 Y_c 严格简并）**")
        fa, fb = bench["fit_a"], bench["fit_b"]
        rows = []
        for label, f in (("解 A（起点 A）", fa), ("解 B（起点 B）", fb)):
            rows.append(
                {
                    "解": label,
                    "α_t": _fmt(f.x[0], 5),
                    "Y_c": _fmt(f.x[1], 5),
                    "χ²": _fmt(f.chi2, 4),
                    "p* (Pa)": _fmt(bench["p_star_a_Pa"] if f is fa else bench["p_star_b_Pa"], 5),
                    "条件数": _fmt(f.condition_number, 2),
                }
            )
        rows.append(
            {
                "解": "真值",
                "α_t": _fmt(bench["true_values"]["alpha_target"], 5),
                "Y_c": _fmt(bench["true_values"]["yield_compound"], 5),
                "χ²": "—",
                "p* (Pa)": _fmt(bench["p_star_true_Pa"], 5),
                "条件数": "—",
            }
        )
        st.dataframe(pd.DataFrame(rows), width="stretch", hide_index=True)
        prof = bench["profile"]
        st.warning(
            "可辨识性结论：" + bench["identifiability"]["verdict"]
            + f"；轮廓似然 95% 区间 = [{_fmt(prof.ci_low, 4)}, {_fmt(prof.ci_high, 4)}]，"
            f"下限闭合={prof.ci_bounded_low}，上限闭合={prof.ci_bounded_high}。"
        )
        fig_u = unidentifiable_figure(bench)
        st.plotly_chart(fig_u, width="stretch", key="fig_unidentifiable")
        _put_figure("figure_unidentifiable.html", fig_u, "不可辨识反例（交互图）")
        st.caption(
            "在压力受控且仅测靶面稳态覆盖度时，θ_t(p)=p/(p+p*)，p*=(z/2)Φ_i Y_c/(α_t κ)，"
            "只有比值 Y_c/α_t 可辨识；解 A 与解 B 数值相差数倍却给出完全相同的观测预测。"
            "只有引入流量控制下的气相平衡、动态弛豫或多观测量，才可能分别确定 α_t 与 Y_c。"
        )


# ---------------------------------------------------------------------------
# Workspace 4: result management
# ---------------------------------------------------------------------------


def workspace_results(params: BergParameters, branch) -> None:
    st.header("④ 结果管理")
    st.caption("汇总当前会话的参数、图表与数据，支持 JSON/CSV/HTML 下载与 ZIP 打包。")

    if "parameters.json" not in st.session_state.get("artifacts", {}):
        _put_json(
            "parameters.json",
            {
                "case": st.session_state["case_name"],
                "case_info": CASE_INFO[st.session_state["case_name"]],
                "parameters_si": params.to_dict(),
                "parameters_ui": {
                    field: {
                        "value": float(parameter_to_ui(field, getattr(params, field))),
                        "unit": PARAMETER_METADATA[field]["ui_unit"],
                    }
                    for field in PARAMETER_METADATA
                },
                "steady_branch_metrics": branch.metrics,
            },
            "当前案例与全部参数的 SI/界面单位记录",
        )

    artifacts = st.session_state.get("artifacts", {})
    st.subheader("当前会话导出")
    if not artifacts:
        st.info("尚无结果。请先在①–③工作区运行计算，结果会自动出现在这里。")
    else:
        names = sorted(artifacts.keys())
        st.markdown(f"共 {len(names)} 个结果文件。")
        for name in names:
            item = artifacts[name]
            data = item["data"]
            with st.expander(f"{name} — {item['description']} ({len(data) / 1024.0:.1f} KB)", expanded=False):
                st.download_button(
                    f"下载 {name}",
                    data=data,
                    file_name=name,
                    mime=item["mime"],
                    key=f"dl_{name}",
                )
                mime = item["mime"]
                if "json" in mime or "csv" in mime:
                    preview = data.decode("utf-8-sig", errors="replace")
                    st.code(preview[:1800] + ("\n...（已截断）" if len(preview) > 1800 else ""), language="json" if "json" in mime else None)
                elif "html" in mime:
                    st.caption("交互式 Plotly HTML 图表，可用浏览器直接打开（需联网加载 Plotly CDN）。")
        zip_buffer = io.BytesIO()
        with zipfile.ZipFile(zip_buffer, "w", zipfile.ZIP_DEFLATED) as zf:
            for name, item in artifacts.items():
                zf.writestr(name, item["data"])
        st.download_button(
            "打包下载全部结果 ZIP",
            data=zip_buffer.getvalue(),
            file_name=f"pvdstatelab_{st.session_state['case_name']}_artifacts.zip",
            mime="application/zip",
            key="dl_zip",
        )

    st.subheader("当前参数（SI）")
    param_frame = pd.DataFrame(
        [
            {
                "参数": field,
                "数值 (SI)": getattr(params, field),
                "SI 单位": PARAMETER_METADATA[field]["si_unit"],
                "界面单位值": parameter_to_ui(field, getattr(params, field)),
                "界面单位": PARAMETER_METADATA[field]["ui_unit"],
                "含义": PARAMETER_METADATA[field]["meaning"],
            }
            for field in PARAMETER_METADATA
        ]
    )
    st.dataframe(param_frame, width="stretch", hide_index=True)

    st.subheader("预计算科学验证结果")
    root = Path(__file__).resolve().parents[3]
    results_dir = root / "results"
    summary_path = results_dir / "validation_summary.json"
    if summary_path.exists():
        try:
            summary = json.loads(summary_path.read_text(encoding="utf-8"))
            st.caption(f"来自 `{summary_path}`。重新生成：`python scripts/run_validation.py`。")
            checks = summary.get("checks", {})
            if checks:
                check_rows = [
                    {
                        "检查": k,
                        "通过": "是" if v.get("passed") else "否",
                        "数值": _fmt(v.get("value"), 4) if not isinstance(v.get("value"), (dict, list)) else str(v.get("value")),
                        "判据": v.get("criterion", ""),
                    }
                    for k, v in checks.items()
                ]
                st.dataframe(pd.DataFrame(check_rows), width="stretch", hide_index=True)
            key_metrics = summary.get("headline", {})
            if key_metrics:
                kc = st.columns(4)
                items = list(key_metrics.items())
                for i, (k, v) in enumerate(items[:8]):
                    kc[i % 4].metric(k, _fmt(v, 4) if isinstance(v, (int, float)) else str(v))
        except Exception as exc:  # noqa: BLE001
            st.warning(f"读取验证摘要失败：{exc}")
    else:
        st.info("尚未发现 results/validation_summary.json；运行 `python scripts/run_validation.py` 生成。")

    figures_dir = results_dir / "figures"
    if figures_dir.exists():
        figure_files = sorted(figures_dir.glob("*.png"))
        if figure_files:
            captions = {
                "fig_hysteresis.png": "稳态分支与正反向动态扫描",
                "fig_dynamics.png": "流量阶跃动态响应",
                "fig_parameter_effects.png": "抽速、靶面积、离子电流密度与粘附系数影响",
                "fig_solver_validation.png": "求解器敏感性与扫描速率收敛",
                "fig_validation_predictions.png": "独立验证工况预测",
                "fig_identifiability.png": "可辨识性诊断",
                "fig_unidentifiable.png": "不可辨识反例",
            }
            for path in figure_files:
                with st.expander(captions.get(path.name, path.name), expanded=False):
                    st.image(str(path), caption=path.name, width="stretch")
                    st.download_button(
                        f"下载 {path.name}",
                        data=path.read_bytes(),
                        file_name=path.name,
                        mime="image/png",
                        key=f"dl_static_{path.name}",
                    )


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------


def main() -> None:
    st.set_page_config(page_title="PVDStateLab", layout="wide")
    _init_state()

    with st.sidebar:
        st.title("PVDStateLab")
        st.caption("反应磁控溅射物理约束模拟、状态辨识与参数反演")
        st.radio("工作区", WORKSPACES, key="workspace")
        case_name = st.selectbox(
            "参数案例",
            options=list(CASE_INFO.keys()),
            format_func=lambda name: CASE_INFO[name]["short_label"],
            key="case_name",
        )
        if st.session_state.get("_params_case") != case_name:
            _reset_case(case_name)
            st.session_state["_params_case"] = case_name
        st.info(CASE_INFO[case_name]["label"])
        with st.expander("案例来源与边界", expanded=False):
            st.caption(CASE_INFO[case_name]["provenance"])
            st.caption(
                "本工具为 0D 经典 Berg 模型实现，不包含 RSD 模型中的离子注入、敲出注入、"
                "亚表面层与再沉积，也不连接真实设备。"
            )
        st.divider()
        st.caption("模型结构：p、θ_t、θ_s 三状态；统一 SI；零维充分混合。")

    params = _read_params()
    signature = json.dumps(params.to_dict(), sort_keys=True)
    if st.session_state.get("_active_params_sig") != signature:
        _clear_computation()
        st.session_state["_active_params_sig"] = signature
    current_branch = compute_steady_branch(params)
    with st.sidebar:
        if current_branch.metrics["has_hysteresis"]:
            st.caption(
                f"当前静态折叠：Q_lower={current_branch.metrics['q_flow_lower_fold_sccm']:.4g} sccm，"
                f"Q_upper={current_branch.metrics['q_flow_upper_fold_sccm']:.4g} sccm，"
                f"宽度={current_branch.metrics['hysteresis_width_sccm']:.4g} sccm"
            )
        else:
            st.caption("当前参数：稳态分支无迟滞折叠。")

    workspace = st.session_state["workspace"]
    if workspace == WORKSPACES[0]:
        workspace_process(params, current_branch)
    elif workspace == WORKSPACES[1]:
        workspace_hysteresis(params, current_branch)
    elif workspace == WORKSPACES[2]:
        workspace_inference(params, current_branch)
    else:
        workspace_results(params, current_branch)


if __name__ == "__main__":
    main()
