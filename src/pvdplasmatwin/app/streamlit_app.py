"""Minimal Streamlit workspace for the Phase 1 pure-Ar 0D global model (W4)."""

from __future__ import annotations

from dataclasses import asdict, replace
import json
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
import streamlit as st

from pvdplasmatwin import __version__
from pvdplasmatwin.app.unified_workbench import render_unified_workbench
from pvdplasmatwin.data import load_bundled_synthetic_dataset, load_rate_dataset
from pvdplasmatwin.discharge import (
    STEADY_SCAN_PARAMETERS,
    ArGlobalModel,
    ArGlobalParameters,
    SteadySolveError,
    TransientSolveError,
    absorbed_power_from_electrical,
    run_steady_scan,
    simulate_transient,
    solve_steady,
)
from pvdplasmatwin.export import steady_to_plasma_state, transient_to_plasma_state
from pvdplasmatwin.state import save_plasma_state
from pvdplasmatwin.visualization import scan_figure, transient_figure

RESULT_KEYS = ("steady_result", "transient_result", "scan_result", "export_artifact")


def _clear_results() -> None:
    for key in RESULT_KEYS:
        st.session_state.pop(key, None)


def _state_artifact(state) -> dict:
    with tempfile.TemporaryDirectory() as directory:
        manifest = save_plasma_state(state, Path(directory) / "plasma_state.json")
        npz = manifest.with_suffix(".npz")
        return {
            "state_id": state.state_id,
            "summary": state.summary(),
            "manifest_name": manifest.name,
            "manifest_bytes": manifest.read_bytes(),
            "npz_name": npz.name,
            "npz_bytes": npz.read_bytes(),
        }


def _load_rates(source: str, local_path: str, allow_restricted: bool):
    if source == "bundled":
        return load_bundled_synthetic_dataset()
    if not local_path.strip():
        raise ValueError("本地 manifest 路径不能为空")
    return load_rate_dataset(local_path.strip(), allow_restricted_local=bool(allow_restricted))


def _parse_values(text: str) -> list[float]:
    pieces = [piece.strip() for piece in text.replace(";", ",").split(",") if piece.strip()]
    if not pieces:
        raise ValueError("扫描值不能为空")
    values = [float(piece) for piece in pieces]
    if any(not np.isfinite(v) for v in values):
        raise ValueError("扫描值必须为有限数")
    return values


def _render_pure_ar_workspace() -> None:
    st.title("PVDPlasmaTwin — 纯 Ar 0D 全局模型（Phase 1 兼容工作区）")
    st.caption(
        "Phase 1 纯 Ar 放电解基准：工艺/电学输入 → 0D 全局模型 → 稳态/瞬态状态 → PlasmaState v0.1 导出。"
        "内置默认速率数据是明确标记的合成基准，不是真实 Ar 原子数据，也不是真实装置定量验证。"
    )

    with st.sidebar:
        st.header("速率数据")
        source = st.radio(
            "数据集来源",
            ["bundled", "local"],
            format_func=lambda s: "内置合成基准（非真实原子数据）" if s == "bundled" else "本地 manifest（data_local）",
            key="rate_source",
        )
        local_path = ""
        allow_restricted = False
        if source == "local":
            local_path = st.text_input("本地 manifest 路径", key="local_manifest_path")
            allow_restricted = st.checkbox("允许受限本地数据（allow_restricted_local）", key="allow_restricted_local")
        try:
            dataset = _load_rates(source, local_path, allow_restricted)
        except Exception as exc:  # noqa: BLE001
            st.error(f"速率数据加载失败：{exc}")
            return
        st.caption(
            f"dataset: `{dataset.dataset_id}` · origin: `{dataset.origin}` · "
            f"redistributable: `{dataset.redistributable}`"
        )
        validity = dataset.validity.get("electron_temperature_eV")
        if validity:
            st.caption(f"速率数据适用域标记：Te ∈ [{validity[0]}, {validity[1]}] eV（仅标记，不外推保证）")
        st.divider()
        st.caption(f"PVDPlasmaTwin {__version__} · Phase 1 W4")
        st.caption("本工具不连接真实设备，不做自动控制。")

    with st.expander("模型与工况参数", expanded=True):
        c1 = st.columns(4)
        mode = c1[0].radio("功率输入模式", ["A", "B"], key="model_mode")
        if mode == "A":
            power_W = c1[1].number_input("吸收功率 P_abs (W)", min_value=1.0, value=200.0, step=10.0, key="power_W")
            voltage_V = None
            current_A = None
            efficiency = None
        else:
            voltage_V = c1[1].number_input("DC 电压 V (V，可负)", value=-300.0, step=10.0, key="voltage_V")
            current_A = c1[2].number_input("DC 电流 I (A，幅值)", min_value=0.0, value=1.0, step=0.1, key="current_A")
            efficiency = c1[3].number_input("有效功率耦合 η_abs", min_value=0.0, max_value=1.0, value=0.8, step=0.05, key="efficiency")
            power_W = absorbed_power_from_electrical(voltage_V, current_A, efficiency)
        c2 = st.columns(5)
        pressure_Pa = c2[0].number_input("气压 p (Pa)", min_value=0.001, value=0.5, step=0.1, format="%.4f", key="pressure_Pa")
        volume_L = c2[1].number_input("体积 V (L)", min_value=0.01, value=10.0, step=1.0, key="volume_L")
        wall_area_cm2 = c2[2].number_input("有效壁面损失面积 (cm²)", min_value=1.0, value=500.0, step=50.0, key="wall_area_cm2")
        gas_temp_K = c2[3].number_input("气体温度 (K)", min_value=10.0, value=300.0, step=10.0, key="gas_temp_K")
        gas_exchange = c2[4].number_input("储气交换频率 ν_g (1/s)", min_value=0.0, value=10.0, step=1.0, key="gas_exchange")
        c3 = st.columns(5)
        edge_ratio = c3[0].number_input("边心密度比 h_l", min_value=0.01, max_value=1.0, value=1.0, step=0.05, key="edge_ratio")
        wall_factor = c3[1].number_input("壁面动能因子 f_wall", min_value=0.0, value=2.0, step=0.1, key="wall_factor")
        sheath_eV = c3[2].number_input("附加鞘层能量 (eV)", min_value=0.0, value=0.0, step=1.0, key="sheath_eV")
        include_pool = c3[3].checkbox("启用有效 Ar* 池", value=False, key="include_pool")
        star_quench = c3[4].number_input("Ar* 有效淬灭频率 (1/s)", min_value=1.0, value=1.0e6, step=1.0e5, format="%.3e", key="star_quench")
        with st.expander("过程 ID（默认对应内置合成数据与标准摄取命名）", expanded=False):
            c4 = st.columns(4)
            elastic_id = c4[0].text_input("elastic", value="ar_elastic_momentum_transfer", key="elastic_id")
            ionization_id = c4[1].text_input("ionization", value="ar_ionization", key="ionization_id")
            excitation_id = c4[2].text_input("excitation", value="ar_excitation_lumped", key="excitation_id")
            stepwise_id = c4[3].text_input("stepwise（可空）", value="", key="stepwise_id") or None
        if mode == "B":
            st.caption(f"模式 B 当前有效吸收功率 P_abs = η|V|I = {power_W:.6g} W")

    try:
        params = ArGlobalParameters(
            volume_m3=volume_L * 1.0e-3,
            effective_wall_loss_area_m2=wall_area_cm2 * 1.0e-4,
            absorbed_power_W=power_W,
            gas_pressure_Pa=pressure_Pa,
            gas_temperature_K=gas_temp_K,
            gas_exchange_frequency_per_s=gas_exchange,
            edge_to_center_ratio=edge_ratio,
            wall_kinetic_energy_factor=wall_factor,
            wall_sheath_energy_eV=sheath_eV,
            include_excited_pool=include_pool,
            star_quench_frequency_per_s=star_quench if include_pool else 0.0,
            stepwise_ionization_process_id=stepwise_id if include_pool else None,
            elastic_process_id=elastic_id,
            ionization_process_id=ionization_id,
            excitation_process_id=excitation_id,
        )
        model = ArGlobalModel(dataset, params)
    except Exception as exc:  # noqa: BLE001
        st.error(f"模型构建失败：{exc}")
        return

    export_kwargs: dict = {"mode": mode}
    if mode == "B":
        export_kwargs.update(
            {"voltage_V": voltage_V, "current_A": current_A, "power_coupling_efficiency": efficiency}
        )
    signature = json.dumps(
        {
            "dataset": [dataset.dataset_id, dataset.origin, [f["sha256"] for f in dataset.files]],
            "params": asdict(params),
            "export": export_kwargs,
        },
        sort_keys=True,
    )
    if st.session_state.get("_model_signature") != signature:
        _clear_results()
        st.session_state["_model_signature"] = signature

    tabs = st.tabs(["稳态", "瞬态", "参数扫描", "导出 PlasmaState"])

    # ------------------------------------------------------------------ steady
    with tabs[0]:
        st.subheader("稳态求解")
        if st.button("运行稳态", key="btn_run_steady", type="primary"):
            try:
                steady = solve_steady(model)
                state = steady_to_plasma_state(model, steady, **export_kwargs)
                st.session_state["steady_result"] = steady
                st.session_state["export_artifact"] = _state_artifact(state)
            except (SteadySolveError, ValueError) as exc:
                st.error(f"稳态求解失败：{exc}")
        steady = st.session_state.get("steady_result")
        if steady is not None:
            d = steady.diagnostics
            m = st.columns(4)
            m[0].metric("n_e (m^-3)", f"{steady.state[0]:.4e}")
            m[1].metric("T_e (eV)", f"{steady.electron_temperature_eV:.4f}")
            m[2].metric("线性稳定性", "稳定" if steady.stable else "不稳定")
            m[3].metric("相对平衡残差", f"{steady.relative_residual:.2e}")
            m2 = st.columns(4)
            m2[0].metric("吸收功率密度 (W/m³)", f"{d.absorbed_power_density_W_m3:.4g}")
            m2[1].metric("总损失功率密度 (W/m³)", f"{d.total_loss_power_W_m3:.4g}")
            m2[2].metric("非弹性 / 壁面损失 (W/m³)", f"{d.inelastic_ground_power_W_m3 + d.stepwise_inelastic_power_W_m3:.3g} / {d.wall_power_W_m3:.3g}")
            m2[3].metric("速率适用域", "域内" if d.within_rates_validity else ("未标记" if d.within_rates_validity is None else "域外"))
            st.caption(f"成功：{steady.success} · nfev={steady.nfev} · max Re λ={steady.max_real_eigenvalue:.4g} 1/s · 条件：{steady.message}")
            row = steady.to_row()
            summary = pd.DataFrame([{"量": k, "值": str(v)} for k, v in row.items()])
            with st.expander("稳态明细", expanded=False):
                st.dataframe(summary, width="stretch", hide_index=True)
        else:
            st.info("点击“运行稳态”求解当前工况。")

    # --------------------------------------------------------------- transient
    with tabs[1]:
        st.subheader("瞬态响应")
        tcols = st.columns(5)
        duration_s = tcols[0].number_input("时长 (s)", min_value=0.001, value=0.5, step=0.1, key="duration_s")
        n_times = tcols[1].number_input("采样点数", min_value=2, max_value=2000, value=21, step=1, key="n_times")
        method = tcols[2].selectbox("积分方法", ["Radau", "BDF", "LSODA"], key="transient_method")
        rtol = tcols[3].selectbox("rtol", [1.0e-6, 1.0e-7, 1.0e-8], index=1, format_func=lambda v: f"{v:.0e}", key="transient_rtol")
        use_step_widget = tcols[4].checkbox("功率阶跃（仅模式 A）", value=(mode == "A"), key="use_power_step")
        use_step = bool(use_step_widget) and mode == "A"
        if use_step:
            step_power = st.number_input("阶跃后吸收功率 (W)", min_value=1.0, value=max(400.0, float(power_W)), step=10.0, key="step_power_W")
        else:
            step_power = None
        if st.button("运行瞬态", key="btn_run_transient", type="primary"):
            try:
                initial = solve_steady(model)
                if use_step and step_power is not None:
                    if mode == "B":
                        raise ValueError("功率阶跃仅支持模式 A（模式 B 固定 DC V/I）")
                    run_params = replace(params, absorbed_power_W=float(step_power))
                    run_model = ArGlobalModel(dataset, run_params)
                    run_mode_kwargs = {"mode": "A"}
                else:
                    run_model = model
                    run_mode_kwargs = dict(export_kwargs)
                times = np.linspace(0.0, float(duration_s), int(n_times))
                transient = simulate_transient(run_model, initial.state, times, method=method, rtol=float(rtol))
                state = transient_to_plasma_state(run_model, transient, **run_mode_kwargs)
                st.session_state["transient_result"] = {
                    "transient": transient,
                    "initial_steady": initial,
                    "step_to_power_W": float(step_power) if (use_step and step_power is not None) else None,
                    "power_W": float(run_model.params.absorbed_power_W),
                }
                st.session_state["export_artifact"] = _state_artifact(state)
            except (SteadySolveError, TransientSolveError, ValueError) as exc:
                st.error(f"瞬态求解失败：{exc}")
        stored = st.session_state.get("transient_result")
        if stored is not None:
            transient = stored["transient"]
            m = st.columns(4)
            m[0].metric("终态 n_e (m^-3)", f"{transient.final_state[0]:.4e}")
            m[1].metric("终态 T_e (eV)", f"{transient.final_electron_temperature_eV:.4f}")
            m[2].metric("nfev", str(transient.nfev))
            m[3].metric("方法 / 对数坐标", f"{transient.method} / {transient.used_log_state}")
            if transient.particle_closure_relative is not None:
                m2 = st.columns(3)
                m2[0].metric("最大粒子闭合误差", f"{np.max(transient.particle_closure_relative):.2e}")
                m2[1].metric("最大能量闭合误差", f"{np.max(transient.energy_closure_relative):.2e}")
                m2[2].metric("是否功率阶跃", "是" if stored.get("step_to_power_W") else "否")
            fig = transient_figure(transient)
            st.plotly_chart(fig, width="stretch", key="plot_transient")
            with st.expander("瞬态数据表", expanded=False):
                st.dataframe(transient.to_frame(), width="stretch", hide_index=True)
        else:
            st.info("点击“运行瞬态”计算当前工况的保持或功率阶跃响应。")

    # -------------------------------------------------------------------- scan
    with tabs[2]:
        st.subheader("稳态参数扫描")
        sc = st.columns(3)
        default_parameter = "absorbed_power_W" if mode == "A" else "gas_pressure_Pa"
        parameter = sc[0].selectbox(
            "扫描参数",
            options=sorted(STEADY_SCAN_PARAMETERS),
            index=sorted(STEADY_SCAN_PARAMETERS).index(default_parameter),
            key="scan_parameter",
        )
        default_values = "50,100,200,400" if parameter == "absorbed_power_W" else "0.2,0.5,1.0,2.0"
        values_text = sc[1].text_input("扫描值（逗号分隔）", value=default_values, key="scan_values")
        if st.button("运行扫描", key="btn_run_scan", type="primary"):
            try:
                if mode == "B" and parameter == "absorbed_power_W":
                    raise ValueError("模式 B 下吸收功率由 DC V/I 固定；请扫描其他参数或改用模式 A")
                scan = run_steady_scan(dataset, params, parameter, _parse_values(values_text))
                st.session_state["scan_result"] = {"scan": scan, "parameter": parameter}
            except (ValueError, SteadySolveError) as exc:
                st.error(f"扫描失败：{exc}")
        stored = st.session_state.get("scan_result")
        if stored is not None:
            scan = stored["scan"]
            fig = scan_figure(scan, stored["parameter"])
            st.plotly_chart(fig, width="stretch", key="plot_scan")
            show = scan.copy()
            for col in ("electron_density_m3", "electron_temperature_eV", "relative_residual", "total_loss_power_density_W_m3"):
                if col in show.columns:
                    show[col] = pd.to_numeric(show[col], errors="coerce")
            with st.expander("扫描明细", expanded=True):
                st.dataframe(show, width="stretch", hide_index=True)
            csv_bytes = ("\ufeff" + scan.to_csv(index=False)).encode("utf-8")
            st.download_button(
                "下载扫描结果 CSV",
                data=csv_bytes,
                file_name=f"global_scan_{stored['parameter']}.csv",
                mime="text/csv",
                key="dl_scan_csv",
            )
        else:
            st.info("点击“运行扫描”沿选定参数做稳态续算扫描。")

    # ------------------------------------------------------------------ export
    with tabs[3]:
        st.subheader("PlasmaState v0.1 导出")
        artifact = st.session_state.get("export_artifact")
        if artifact is None:
            st.info("先运行稳态或瞬态；结果会自动转换为 PlasmaState 并在此提供 JSON/NPZ 下载。")
        else:
            summary = artifact["summary"]
            st.caption(
                f"state_id: `{artifact['state_id']}` · schema `{summary['schema_version']}` · "
                f"mode `{summary['mode']}` · n_times={summary['n_times']} · species={summary['species_ids']}"
            )
            m = st.columns(3)
            m[0].metric("Te 范围 (eV)", f"{summary['electron_temperature_eV_range'][0]:.4g} – {summary['electron_temperature_eV_range'][1]:.4g}")
            m[1].metric("n_e 范围 (m^-3)", f"{summary['electron_density_m3_range'][0]:.3e} – {summary['electron_density_m3_range'][1]:.3e}")
            m[2].metric("适用域状态", str(summary["applicability"].get("status")))
            c = st.columns(2)
            c[0].download_button(
                "下载 PlasmaState manifest JSON",
                data=artifact["manifest_bytes"],
                file_name=artifact["manifest_name"],
                mime="application/json",
                key="dl_state_json",
            )
            c[1].download_button(
                "下载 PlasmaState 数组 NPZ",
                data=artifact["npz_bytes"],
                file_name=artifact["npz_name"],
                mime="application/octet-stream",
                key="dl_state_npz",
            )
            with st.expander("状态摘要与说明", expanded=False):
                st.json(summary)
            st.caption(
                "稳态导出包含 Maxwellian EEDF；瞬态导出的 EEDF 为空（PlasmaState v0.1 仅存一个 EEDF），"
                "Te(t) 完整保留。Ar* 若存在为有效集总池（effective_lumped），不是光谱能级。"
                "适用域与来源记录在 manifest 的 applicability/provenance 中。"
            )


def main() -> None:
    st.set_page_config(page_title="PVDPlasmaTwin — 科研工作台", layout="wide")
    page = st.sidebar.radio(
        "工作空间",
        ["纯 Ar 全局模型（Phase 1 兼容）", "统一科研工作台（Phase 6）"],
        key="workspace_page",
    )
    if page == "纯 Ar 全局模型（Phase 1 兼容）":
        _render_pure_ar_workspace()
    else:
        render_unified_workbench()


if __name__ == "__main__":
    main()
