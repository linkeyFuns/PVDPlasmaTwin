"""Unified Phase 6 Streamlit research workbench (thin orchestration over backend APIs)."""

from __future__ import annotations

import json
from pathlib import Path
import tempfile
from typing import Any

import numpy as np
import pandas as pd
import streamlit as st

from pvdplasmatwin import __version__
from pvdplasmatwin.analysis import analyze_state_species_evolution
from pvdplasmatwin.capabilities import get_model_capability, load_model_capabilities
from pvdplasmatwin.data import (
    assemble_model_credibility,
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    load_data_requirement_registry,
    load_rate_dataset,
    load_target_manifest,
    physical_validation_status,
    rate_dataset_credential,
    requirement_summary,
    target_credential,
)
from pvdplasmatwin.discharge import (
    ArGlobalModel,
    ArGlobalParameters,
    HipimsIrmModel,
    IrmParameters,
    absorbed_power_from_electrical,
    build_mode_b_model,
    build_trapezoidal_pulse_waveform,
    import_waveform_csv,
    run_metal_voltage_scan,
    run_steady_scan,
    simulate_transient,
    solve_periodic_hipims,
    solve_steady,
    solve_steady_metal,
)
from pvdplasmatwin.discharge.waveform_io import WaveformImportSpec
from pvdplasmatwin.export import (
    hipims_periodic_to_plasma_state,
    metal_steady_to_plasma_state,
    metal_transient_to_plasma_state,
    steady_to_plasma_state,
    transient_to_plasma_state,
)
from pvdplasmatwin.interop import build_arspec_cr_request
from pvdplasmatwin.state import load_plasma_state, save_plasma_state
from pvdplasmatwin.surface import (
    CASE_INFO,
    DEFAULT_NOISE,
    build_default_protocols,
    compute_steady_branch,
    find_steady_states,
    fit_berg_parameters,
    generate_synthetic_observations,
    get_case,
    legacy_synthetic_o2_case,
    solve_coupled_plasma_surface,
)
from pvdplasmatwin.workflows import DeviceConfig


def _artifact(state) -> dict[str, Any]:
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


def _set_result(state_key: str, artifact_key: str, state, extra: dict[str, Any] | None = None) -> None:
    st.session_state[state_key] = state
    st.session_state[artifact_key] = _artifact(state)
    if extra:
        for key, value in extra.items():
            st.session_state[key] = value


def _parse_float_list(text: str) -> list[float]:
    pieces = [piece.strip() for piece in text.replace(";", ",").split(",") if piece.strip()]
    if not pieces:
        raise ValueError("列表不能为空")
    values = [float(piece) for piece in pieces]
    if any(not np.isfinite(v) for v in values):
        raise ValueError("列表包含非有限数")
    return values


def _load_sidebar_assets() -> dict[str, Any] | None:
    with st.sidebar:
        st.header("数据资产 / 设备配置")
        source = st.radio(
            "数据资产来源",
            ["bundled", "local"],
            format_func=lambda s: "内置合成基准（非真实材料数据）" if s == "bundled" else "本地 manifest（data_local/自定义）",
            key="unified_asset_source",
        )
        ar_path = metal_path = target_path = ""
        allow_restricted = False
        if source == "local":
            ar_path = st.text_input("Ar 速率 manifest 路径（留空=内置）", key="unified_ar_manifest")
            metal_path = st.text_input("金属速率 manifest 路径（留空=内置）", key="unified_metal_manifest")
            target_path = st.text_input("靶参数 manifest 路径（留空=内置）", key="unified_target_manifest")
            allow_restricted = st.checkbox("允许受限本地数据（allow_restricted_local）", key="unified_allow_restricted")
        target_element = st.selectbox("靶材元素", ["Al", "Cu"], key="unified_target_element")
        st.divider()
        st.caption("设备/工况参数（SI 显式输入；HiPIMS 分区体积按 chamber 体积 10% IR / 90% bulk 显式分配）")
        volume_L = st.number_input("腔体体积 (L)", min_value=0.01, value=10.0, step=1.0, key="unified_volume_L")
        wall_cm2 = st.number_input("有效壁面损失面积 (cm²)", min_value=1.0, value=500.0, step=50.0, key="unified_wall_cm2")
        target_cm2 = st.number_input("靶面积 (cm²)", min_value=1.0, value=50.0, step=5.0, key="unified_target_cm2")
        pressure = st.number_input("气压 (Pa)", min_value=0.001, value=0.5, step=0.1, format="%.4f", key="unified_pressure_Pa")
        gas_temp = st.number_input("气体温度 (K)", min_value=10.0, value=300.0, step=10.0, key="unified_gas_temp_K")
        gas_exchange = st.number_input("储气交换频率 (1/s)", min_value=0.0, value=50.0, step=10.0, key="unified_gas_exchange")
        metal_loss = st.number_input("金属损失频率 (1/s)", min_value=1.0, value=200.0, step=10.0, key="unified_metal_loss")
        edge = st.number_input("边心比 h_l", min_value=0.01, max_value=1.0, value=0.5, step=0.05, key="unified_edge")
        t_edge = st.number_input("靶边心比 h_t", min_value=0.01, max_value=1.0, value=0.92, step=0.02, key="unified_target_edge")
        st.caption(f"PVDPlasmaTwin {__version__} · 不连接真实设备、不做自动控制")

    try:
        if source == "bundled" or not ar_path.strip():
            ar_rates = load_bundled_synthetic_dataset()
        else:
            ar_rates = load_rate_dataset(ar_path.strip(), allow_restricted_local=allow_restricted)
        if source == "bundled" or not metal_path.strip():
            metal_rates = load_bundled_synthetic_metal_dataset()
        else:
            metal_rates = load_rate_dataset(metal_path.strip(), allow_restricted_local=allow_restricted)
        if source == "bundled" or not target_path.strip():
            target = get_bundled_synthetic_target(target_element)
        else:
            targets = load_target_manifest(target_path.strip(), allow_restricted_local=allow_restricted)
            if target_element not in targets:
                raise ValueError(f"target manifest lacks {target_element!r}; available: {sorted(targets)}")
            target = targets[target_element]
        total_volume_m3 = float(volume_L) * 1.0e-3
        ir_volume_fraction = 0.10
        device = DeviceConfig(
            config_id="workbench_device",
            volume_m3=total_volume_m3,
            volume_ir_m3=total_volume_m3 * ir_volume_fraction,
            volume_bulk_m3=total_volume_m3 * (1.0 - ir_volume_fraction),
            effective_wall_loss_area_m2=float(wall_cm2) * 1.0e-4,
            target_area_m2=float(target_cm2) * 1.0e-4,
            pressure_Pa=float(pressure),
            gas_temperature_K=float(gas_temp),
            gas_exchange_frequency_per_s=float(gas_exchange),
            metal_loss_frequency_per_s=float(metal_loss),
            edge_to_center_ratio=float(edge),
            target_edge_to_center_ratio=float(t_edge),
        )
    except Exception as exc:  # noqa: BLE001
        st.error(f"数据资产或设备配置加载失败：{exc}")
        return None
    components = [rate_dataset_credential(ar_rates), rate_dataset_credential(metal_rates), target_credential(target)]
    credibility = assemble_model_credibility(
        ar_rates=ar_rates,
        metal_rates=metal_rates,
        target=target,
        closure_parameters={
            "gas_exchange_frequency_per_s": float(gas_exchange),
            "metal_loss_frequency_per_s": float(metal_loss),
            "edge_to_center_ratio": float(edge),
            "target_edge_to_center_ratio": float(t_edge),
            "pressure_Pa": float(pressure),
            "gas_temperature_K": float(gas_temp),
        },
        model_id="workbench_preview",
    )
    st.session_state["unified_asset_credibility"] = credibility["status"]
    st.session_state["unified_device_config"] = device.to_dict()
    st.sidebar.caption(
        f"Ar: `{ar_rates.dataset_id}` ({ar_rates.source_class}) · "
        f"metal: `{metal_rates.dataset_id}` ({metal_rates.source_class}) · "
        f"target: {target.element} ({target.source_class}) · 综合可信度: `{credibility['status']}`"
    )
    return {
        "ar_rates": ar_rates,
        "metal_rates": metal_rates,
        "target": target,
        "device": device,
        "credibility": credibility,
        "components": components,
        "source": source,
        "target_element": target_element,
    }


def _render_pure_ar_tab(assets: dict[str, Any]) -> None:
    device: DeviceConfig = assets["device"]
    ar_rates = assets["ar_rates"]
    st.subheader("纯 Ar 0D 全局模型")
    c = st.columns(4)
    mode = c[0].radio("输入模式", ["A", "B"], key="unified_ar_mode")
    include_pool = c[3].checkbox("启用有效 Ar* 池", value=False, key="unified_ar_pool")
    if mode == "A":
        power_W = c[1].number_input("吸收功率 P_abs (W)", min_value=1.0, value=200.0, step=10.0, key="unified_ar_power")
        voltage = current = efficiency = None
    else:
        voltage = c[1].number_input("DC 电压 V (V)", value=-300.0, step=10.0, key="unified_ar_voltage")
        current = c[2].number_input("DC 电流 I (A)", min_value=0.01, value=1.0, step=0.1, key="unified_ar_current")
        efficiency = c[2].number_input("功率耦合 η", min_value=0.0, max_value=1.0, value=0.8, step=0.05, key="unified_ar_eff")
        power_W = absorbed_power_from_electrical(voltage, current, efficiency)
    scan_values = st.text_input("扫描值（逗号分隔）", value="50,100,200,400" if mode == "A" else "0.2,0.5,1.0,2.0", key="unified_ar_scan_values")
    buttons = st.columns(3)
    if buttons[0].button("运行纯 Ar 稳态", key="btn_unified_ar_steady", type="primary"):
        try:
            params = ArGlobalParameters(
                volume_m3=device.volume_m3,
                effective_wall_loss_area_m2=device.effective_wall_loss_area_m2,
                absorbed_power_W=float(power_W),
                gas_pressure_Pa=device.pressure_Pa,
                gas_temperature_K=device.gas_temperature_K,
                gas_exchange_frequency_per_s=device.gas_exchange_frequency_per_s,
                edge_to_center_ratio=device.edge_to_center_ratio,
                wall_kinetic_energy_factor=device.wall_kinetic_energy_factor,
                wall_sheath_energy_eV=device.wall_sheath_energy_eV,
                include_excited_pool=bool(include_pool),
                star_quench_frequency_per_s=1.0e6 if include_pool else 0.0,
            )
            model = ArGlobalModel(ar_rates, params)
            steady = solve_steady(model)
            export_kwargs: dict[str, Any] = {"mode": mode}
            if mode == "B":
                export_kwargs.update({"voltage_V": voltage, "current_A": current, "power_coupling_efficiency": efficiency})
            state = steady_to_plasma_state(model, steady, **export_kwargs)
            _set_result("unified_ar_state", "unified_export_artifact", state, {"unified_ar_result": steady.to_row()})
        except Exception as exc:  # noqa: BLE001
            st.error(f"纯 Ar 稳态失败：{exc}")
    if buttons[1].button("运行纯 Ar 瞬态（保持）", key="btn_unified_ar_transient"):
        try:
            params = ArGlobalParameters(
                volume_m3=device.volume_m3,
                effective_wall_loss_area_m2=device.effective_wall_loss_area_m2,
                absorbed_power_W=float(power_W),
                gas_pressure_Pa=device.pressure_Pa,
                gas_temperature_K=device.gas_temperature_K,
                gas_exchange_frequency_per_s=device.gas_exchange_frequency_per_s,
                edge_to_center_ratio=device.edge_to_center_ratio,
                wall_kinetic_energy_factor=device.wall_kinetic_energy_factor,
                wall_sheath_energy_eV=device.wall_sheath_energy_eV,
                include_excited_pool=bool(include_pool),
                star_quench_frequency_per_s=1.0e6 if include_pool else 0.0,
            )
            model = ArGlobalModel(ar_rates, params)
            steady = solve_steady(model)
            times = np.linspace(0.0, 0.2, 11)
            transient = simulate_transient(model, steady.state, times)
            export_kwargs = {"mode": mode}
            if mode == "B":
                export_kwargs.update({"voltage_V": voltage, "current_A": current, "power_coupling_efficiency": efficiency})
            state = transient_to_plasma_state(model, transient, **export_kwargs)
            _set_result(
                "unified_ar_state",
                "unified_export_artifact",
                state,
                {
                    "unified_ar_transient": {
                        "success": bool(transient.success),
                        "max_particle_closure_relative": None
                        if transient.particle_closure_relative is None
                        else float(np.max(transient.particle_closure_relative)),
                        "max_energy_closure_relative": None
                        if transient.energy_closure_relative is None
                        else float(np.max(transient.energy_closure_relative)),
                    }
                },
            )
        except Exception as exc:  # noqa: BLE001
            st.error(f"纯 Ar 瞬态失败：{exc}")
    if buttons[2].button("运行纯 Ar 扫描", key="btn_unified_ar_scan"):
        try:
            values = _parse_float_list(scan_values)
            parameter = "absorbed_power_W" if mode == "A" else "gas_pressure_Pa"
            if mode == "B" and parameter == "absorbed_power_W":
                raise ValueError("模式 B 固定吸收功率")
            params = ArGlobalParameters(
                volume_m3=device.volume_m3,
                effective_wall_loss_area_m2=device.effective_wall_loss_area_m2,
                absorbed_power_W=float(power_W),
                gas_pressure_Pa=device.pressure_Pa,
                gas_temperature_K=device.gas_temperature_K,
                gas_exchange_frequency_per_s=device.gas_exchange_frequency_per_s,
                edge_to_center_ratio=device.edge_to_center_ratio,
                wall_kinetic_energy_factor=device.wall_kinetic_energy_factor,
                wall_sheath_energy_eV=device.wall_sheath_energy_eV,
                include_excited_pool=bool(include_pool),
                star_quench_frequency_per_s=1.0e6 if include_pool else 0.0,
            )
            st.session_state["unified_ar_scan"] = run_steady_scan(ar_rates, params, parameter, values)
        except Exception as exc:  # noqa: BLE001
            st.error(f"纯 Ar 扫描失败：{exc}")
    result = st.session_state.get("unified_ar_result")
    if result:
        m = st.columns(4)
        m[0].metric("n_e (m^-3)", f"{result['electron_density_m3']:.4e}")
        m[1].metric("T_e (eV)", f"{result['electron_temperature_eV']:.4f}")
        m[2].metric("相对残差", f"{result['relative_residual']:.2e}")
        m[3].metric("稳定", "是" if result["stable"] else "否")
    scan = st.session_state.get("unified_ar_scan")
    if isinstance(scan, pd.DataFrame) and not scan.empty:
        st.dataframe(scan, width="stretch", hide_index=True)


def _render_dcms_tab(assets: dict[str, Any]) -> None:
    device: DeviceConfig = assets["device"]
    st.subheader("Ar–Al/Cu DCMS 模式下稳态、瞬态与扫描")
    c = st.columns(5)
    mode = c[0].radio("输入模式", ["B", "A"], key="unified_dcms_mode")
    if mode == "B":
        voltage = c[1].number_input("DC 靶电压 V (V)", value=-350.0, step=10.0, key="unified_dcms_voltage")
        current = c[2].number_input("DC 电流 I (A)", min_value=0.01, value=2.0, step=0.1, key="unified_dcms_current")
        efficiency = c[3].number_input("功率耦合 η_abs", min_value=0.0, max_value=1.0, value=0.7, step=0.05, key="unified_dcms_eff")
        plasma_potential = c[4].number_input("等离子体势 V_p (V)", min_value=0.0, value=0.0, step=1.0, key="unified_dcms_vp")
        power = flux = energy = None
    else:
        power = c[1].number_input("吸收功率 (W)", min_value=1.0, value=350.0, step=10.0, key="unified_dcms_power")
        flux = c[2].number_input("靶离子通量 (m^-2 s^-1)", min_value=1.0e15, value=1.0e21, format="%.3e", key="unified_dcms_flux")
        energy = c[3].number_input("离子轰击能量 (eV)", min_value=1.0, value=350.0, step=10.0, key="unified_dcms_energy")
        voltage = current = efficiency = plasma_potential = None
    scan_voltages = st.text_input("DCMS 扫描电压 (V，逗号分隔，模式 B)", value="-300,-350,-400", key="unified_dcms_scan_v")
    b = st.columns(3)
    if b[0].button("运行 DCMS 稳态", key="btn_unified_dcms_steady", type="primary"):
        try:
            common = dict(
                volume_m3=device.volume_m3,
                effective_wall_loss_area_m2=device.effective_wall_loss_area_m2,
                target_area_m2=device.target_area_m2,
                gas_pressure_Pa=device.pressure_Pa,
                gas_temperature_K=device.gas_temperature_K,
                gas_exchange_frequency_per_s=device.gas_exchange_frequency_per_s,
                metal_loss_frequency_per_s=device.metal_loss_frequency_per_s,
                edge_to_center_ratio=device.edge_to_center_ratio,
                target_edge_to_center_ratio=device.target_edge_to_center_ratio,
                wall_kinetic_energy_factor=device.wall_kinetic_energy_factor,
                wall_sheath_energy_eV=device.wall_sheath_energy_eV,
            )
            if mode == "B":
                model, _, op = build_mode_b_model(
                    assets["ar_rates"],
                    assets["metal_rates"],
                    assets["target"],
                    voltage_V=float(voltage),
                    current_A=float(current),
                    power_coupling_efficiency=float(efficiency),
                    plasma_potential_V=float(plasma_potential),
                    **common,
                )
                export_kwargs = {
                    "mode": "B",
                    "voltage_V": float(voltage),
                    "current_A": float(current),
                    "power_coupling_efficiency": float(efficiency),
                }
            else:
                from pvdplasmatwin.discharge import ArMetalGlobalModel, ArMetalParameters

                model = ArMetalGlobalModel(
                    assets["ar_rates"],
                    assets["metal_rates"],
                    assets["target"],
                    ArMetalParameters(
                        absorbed_power_W=float(power),
                        target_ion_flux_m2_s=float(flux),
                        ion_impact_energy_eV=float(energy),
                        **common,
                    ),
                )
                op = None
                export_kwargs = {"mode": "A"}
            steady = solve_steady_metal(model)
            state = metal_steady_to_plasma_state(model, steady, **export_kwargs)
            _set_result(
                "unified_dcms_state",
                "unified_export_artifact",
                state,
                {
                    "unified_dcms_result": steady.to_row(),
                    "unified_dcms_operating_point": op,
                },
            )
        except Exception as exc:  # noqa: BLE001
            st.error(f"DCMS 稳态失败：{exc}")
    if b[1].button("运行 DCMS 电压扫描", key="btn_unified_dcms_scan"):
        try:
            if mode != "B":
                raise ValueError("电压扫描仅支持模式 B")
            voltages = _parse_float_list(scan_voltages)
            scan = run_metal_voltage_scan(
                assets["ar_rates"],
                assets["metal_rates"],
                assets["target"],
                voltages,
                current_A=float(current),
                target_area_m2=device.target_area_m2,
                volume_m3=device.volume_m3,
                effective_wall_loss_area_m2=device.effective_wall_loss_area_m2,
                gas_pressure_Pa=device.pressure_Pa,
                gas_temperature_K=device.gas_temperature_K,
                gas_exchange_frequency_per_s=device.gas_exchange_frequency_per_s,
                metal_loss_frequency_per_s=device.metal_loss_frequency_per_s,
                power_coupling_efficiency=float(efficiency),
                plasma_potential_V=float(plasma_potential),
                edge_to_center_ratio=device.edge_to_center_ratio,
                target_edge_to_center_ratio=device.target_edge_to_center_ratio,
                wall_kinetic_energy_factor=device.wall_kinetic_energy_factor,
                wall_sheath_energy_eV=device.wall_sheath_energy_eV,
            )
            st.session_state["unified_dcms_scan"] = scan
        except Exception as exc:  # noqa: BLE001
            st.error(f"DCMS 扫描失败：{exc}")
    if b[2].button("运行 DCMS 瞬态（保持）", key="btn_unified_dcms_transient"):
        try:
            # Reuse the current DCMS steady setup by building the same model and integrating a short hold.
            from pvdplasmatwin.discharge import simulate_metal_transient

            common = dict(
                volume_m3=device.volume_m3,
                effective_wall_loss_area_m2=device.effective_wall_loss_area_m2,
                target_area_m2=device.target_area_m2,
                gas_pressure_Pa=device.pressure_Pa,
                gas_temperature_K=device.gas_temperature_K,
                gas_exchange_frequency_per_s=device.gas_exchange_frequency_per_s,
                metal_loss_frequency_per_s=device.metal_loss_frequency_per_s,
                edge_to_center_ratio=device.edge_to_center_ratio,
                target_edge_to_center_ratio=device.target_edge_to_center_ratio,
                wall_kinetic_energy_factor=device.wall_kinetic_energy_factor,
                wall_sheath_energy_eV=device.wall_sheath_energy_eV,
            )
            if mode != "B":
                raise ValueError("UI 瞬态演示仅支持模式 B")
            model, _, op = build_mode_b_model(
                assets["ar_rates"],
                assets["metal_rates"],
                assets["target"],
                voltage_V=float(voltage),
                current_A=float(current),
                power_coupling_efficiency=float(efficiency),
                plasma_potential_V=float(plasma_potential),
                **common,
            )
            initial = solve_steady_metal(model)
            times = np.linspace(0.0, 5.0e-3, 11)
            transient = simulate_metal_transient(model, initial.state, times)
            state = metal_transient_to_plasma_state(
                model,
                transient,
                mode="B",
                voltage_V=float(voltage),
                current_A=float(current),
                power_coupling_efficiency=float(efficiency),
            )
            _set_result(
                "unified_dcms_state",
                "unified_export_artifact",
                state,
                {
                    "unified_dcms_result": {
                        "kind": "transient",
                        "success": bool(transient.success),
                        "nfev": int(transient.nfev),
                    },
                    "unified_dcms_operating_point": op,
                },
            )
        except Exception as exc:  # noqa: BLE001
            st.error(f"DCMS 瞬态失败：{exc}")
    result = st.session_state.get("unified_dcms_result")
    if result:
        if "electron_density_m3" in result:
            m = st.columns(4)
            m[0].metric("n_e (m^-3)", f"{result['electron_density_m3']:.4e}")
            m[1].metric("T_e (eV)", f"{result['electron_temperature_eV']:.4f}")
            m[2].metric("target Bohm/I 比", f"{result.get('target_current_ratio_bohm_to_measured', float('nan')):.3g}")
            m[3].metric("靶电流闭合", "I = e A_t (1+γ) Γ_t")
        else:
            st.caption(f"瞬态结果：success={result.get('success')}, nfev={result.get('nfev')}")
    scan = st.session_state.get("unified_dcms_scan")
    if isinstance(scan, pd.DataFrame) and not scan.empty:
        with st.expander("DCMS 扫描明细", expanded=True):
            st.dataframe(scan, width="stretch", hide_index=True)


def _render_hipims_tab(assets: dict[str, Any]) -> None:
    device: DeviceConfig = assets["device"]
    st.subheader("双区 HiPIMS IRM 周期求解（支持 CSV 波形导入）")
    c = st.columns(4)
    kind = c[0].selectbox("波形来源", ["trapezoidal", "csv"], format_func=lambda v: "参数化梯形脉冲（合成）" if v == "trapezoidal" else "CSV 波形导入", key="unified_waveform_kind")
    period_us = c[1].number_input("周期 (µs)", min_value=1.0, value=1000.0, step=100.0, key="unified_hipims_period_us")
    outputs = c[2].number_input("每周期输出点数", min_value=11, max_value=401, value=41, step=10, key="unified_hipims_outputs")
    irm_gas_exchange = c[3].number_input("IRM 储气交换频率 (1/s)", min_value=0.0, value=1000.0, step=100.0, key="unified_hipims_gas_exchange")
    waveform_kwargs: dict[str, Any] = {}
    if kind == "trapezoidal":
        t = st.columns(6)
        pulse_us = t[0].number_input("脉冲宽度 (µs)", min_value=1.0, value=100.0, step=10.0, key="unified_hipims_pulse_us")
        rise_us = t[1].number_input("上升 (µs)", min_value=0.0, value=10.0, step=1.0, key="unified_hipims_rise_us")
        fall_us = t[2].number_input("下降 (µs)", min_value=0.0, value=10.0, step=1.0, key="unified_hipims_fall_us")
        delay_us = t[3].number_input("电流延迟 (µs)", min_value=0.0, value=10.0, step=1.0, key="unified_hipims_delay_us")
        on_v = t[4].number_input("脉冲电压 (V)", value=-600.0, step=20.0, key="unified_hipims_on_v")
        on_i = t[5].number_input("脉冲电流 (A)", min_value=0.1, value=10.0, step=1.0, key="unified_hipims_on_i")
    else:
        csv_path = st.text_input("CSV 路径（一周期的 time/voltage/current 列）", value="", key="unified_waveform_csv_path")
        t = st.columns(4)
        time_unit = t[0].selectbox("时间单位", ["s", "ms", "us", "ns"], index=2, key="unified_waveform_time_unit")
        v_pol = t[1].selectbox("电压极性", ["as_recorded", "invert"], key="unified_waveform_v_pol")
        i_pol = t[2].selectbox("电流极性", ["as_recorded", "invert"], key="unified_waveform_i_pol")
        endpoint = t[3].selectbox("端点策略", ["require", "average"], key="unified_waveform_endpoint")
        t2 = st.columns(5)
        csv_source_class = t2[4].selectbox(
            "CSV 来源类",
            ["unclassified_external", "synthetic", "evaluated", "literature", "experimental", "theoretical", "calibrated"],
            key="unified_waveform_source_class",
        )
        resample_n = t2[0].number_input("重采样点数（0=不重采样）", min_value=0, value=0, step=10, key="unified_waveform_resample")
        outlier_policy = t2[1].selectbox("异常值策略", ["error", "clip"], key="unified_waveform_outlier")
        max_v = t2[2].number_input("电压上限 (V, 0=不限制)", min_value=0.0, value=0.0, step=100.0, key="unified_waveform_max_v")
        max_i = t2[3].number_input("电流上限 (A, 0=不限制)", min_value=0.0, value=0.0, step=10.0, key="unified_waveform_max_i")
        waveform_kwargs = {
            "csv_path": csv_path,
            "source_class": csv_source_class,
            "time_unit": time_unit,
            "voltage_polarity": v_pol,
            "current_polarity": i_pol,
            "endpoint_policy": endpoint,
            "resample_n": None if int(resample_n) == 0 else int(resample_n),
            "outlier_policy": outlier_policy,
            "max_abs_voltage_V": None if float(max_v) == 0.0 else float(max_v),
            "max_abs_current_A": None if float(max_i) == 0.0 else float(max_i),
        }
    p = st.columns(2)
    closure_options = ["imposed", "bohm_limited"] + ["predicted"]
    current_closure = p[0].selectbox(
        "电流闭合模式",
        closure_options,
        format_func=lambda v: "给定电流 I(t)" if v == "imposed" else (
            "Bohm 供给限制 I_eff=min(I_input, I_supply)" if v == "bohm_limited" else "预测电流 I_eff=I_Bohm_supply"
        ),
        key="unified_hipims_current_closure",
    )
    power_deposition_model = p[1].selectbox(
        "功率沉积模型",
        ["simplified", "two_channel"],
        format_func=lambda v: "简化单通道" if v == "simplified" else "两通道（快二次电子/热电子）",
        key="unified_hipims_power_model",
    )
    metal_level_model = st.selectbox(
        "金属能级模型",
        ["lumped", "resolved_cu"],
        format_func=lambda v: "集总激发" if v == "lumped" else "Cu 分辨能级(2S/2D/2P/Cu+)",
        key="unified_hipims_metal_level_model",
    )
    hc = st.columns(3)
    control_mode = hc[0].selectbox(
        "外电路控制模式",
        ["auto", "voltage", "current"],
        format_func=lambda v: "自动（由闭合模式决定）" if v == "auto" else ("电压控制" if v == "voltage" else "电流控制"),
        key="unified_hipims_control_mode",
    )
    circuit_model = hc[1].selectbox(
        "外电路模型",
        ["ideal_waveform", "series_resistance"],
        format_func=lambda v: "理想波形" if v == "ideal_waveform" else "串联电阻外电路",
        key="unified_hipims_circuit_model",
    )
    series_resistance_ohm = hc[2].number_input(
        "串联电阻 (Ω)",
        min_value=0.0,
        value=20.0,
        step=1.0,
        disabled=circuit_model != "series_resistance",
        key="unified_hipims_series_resistance_ohm",
    )
    if power_deposition_model == "two_channel":
        q = st.columns(2)
        fast_recapture = q[0].number_input(
            "快二次电子靶鞘回收比例", min_value=0.0, max_value=1.0, value=0.2, step=0.05,
            key="unified_hipims_fast_recapture",
        )
        fast_bulk = q[1].number_input(
            "快二次电子进入 bulk 比例", min_value=0.0, max_value=1.0, value=0.4, step=0.05,
            key="unified_hipims_fast_bulk",
        )
    else:
        fast_recapture = 0.0
        fast_bulk = 0.0
    with st.expander("Phase 15 综合耦合（可选；默认关闭保持回归兼容）", expanded=False):
        pc = st.columns(3)
        couple_neutral_gas_dynamic = pc[0].checkbox(
            "中性气体动态密度/内能（两区）", key="unified_couple_neutral_gas_dynamic"
        )
        couple_ar_star_penning = pc[1].checkbox(
            "动态 Ar* 池 + 在线 Penning 电离", key="unified_couple_ar_star_penning"
        )
        couple_two_group_electrons = pc[2].checkbox(
            "冷/热双群电子能量（不重复计入损失）", key="unified_couple_two_group_electrons"
        )
        pg = st.columns(3)
        neutral_gas_refill = pg[0].number_input(
            "中性气体回填频率 (1/s)", min_value=0.0, value=1000.0, step=100.0,
            disabled=not couple_neutral_gas_dynamic, key="unified_neutral_gas_refill",
        )
        neutral_gas_flow = pg[1].number_input(
            "中性气体压力交换流量 (m³/s)", min_value=0.0, value=1.0e-4, format="%.2e",
            disabled=not couple_neutral_gas_dynamic, key="unified_neutral_gas_flow",
        )
        neutral_gas_wall_loss = pg[2].number_input(
            "中性气体壁面能量损失频率 (1/s)", min_value=0.0, value=0.0, step=10.0,
            disabled=not couple_neutral_gas_dynamic, key="unified_neutral_gas_wall_loss",
        )
        pa = st.columns(4)
        ar_star_initial = pa[0].number_input(
            "Ar* 初始密度 (m⁻³)", min_value=0.0, value=1.0e12, format="%.2e",
            disabled=not couple_ar_star_penning, key="unified_ar_star_initial_density",
        )
        ar_star_quench = pa[1].number_input(
            "Ar* 猝灭频率 (1/s)", min_value=0.0, value=1.0e5, format="%.2e",
            disabled=not couple_ar_star_penning, key="unified_ar_star_quench",
        )
        ar_star_wall = pa[2].number_input(
            "Ar* 壁面损失频率 (1/s)", min_value=0.0, value=2.0e4, format="%.2e",
            disabled=not couple_ar_star_penning, key="unified_ar_star_wall",
        )
        ar_star_penning = pa[3].number_input(
            "Ar* Penning 速率 (m³/s)", min_value=0.0, value=4.2e-15, format="%.2e",
            disabled=not couple_ar_star_penning, key="unified_ar_star_penning",
        )
        pt = st.columns(3)
        two_group_hot_fraction = pt[0].number_input(
            "热电子损失分配比例", min_value=0.0, max_value=1.0, value=0.05, step=0.01,
            disabled=not couple_two_group_electrons, key="unified_two_group_hot_fraction",
        )
        two_group_input_hot = pt[1].number_input(
            "输入热电子分配比例", min_value=0.0, max_value=1.0, value=0.5, step=0.05,
            disabled=not couple_two_group_electrons, key="unified_two_group_input_hot",
        )
        two_group_exchange = pt[2].number_input(
            "群间交换频率 (1/s)", min_value=0.0, value=1.0e3, format="%.2e",
            disabled=not couple_two_group_electrons, key="unified_two_group_exchange",
        )
    if st.button("运行 HiPIMS 周期求解", key="btn_unified_hipims_run", type="primary"):
        try:
            if kind == "trapezoidal":
                waveform = build_trapezoidal_pulse_waveform(
                    period_s=float(period_us) * 1.0e-6,
                    on_voltage_V=float(on_v),
                    on_current_A=float(on_i),
                    pulse_duration_s=float(pulse_us) * 1.0e-6,
                    rise_s=float(rise_us) * 1.0e-6,
                    fall_s=float(fall_us) * 1.0e-6,
                    current_delay_s=float(delay_us) * 1.0e-6,
                    n_uniform=61,
                )
                waveform_info = {"kind": "trapezoidal", "source_class": "synthetic"}
            else:
                if not waveform_kwargs["csv_path"].strip():
                    raise ValueError("请填写波形 CSV 路径")
                spec = WaveformImportSpec(
                    source_class=waveform_kwargs["source_class"],
                    time_unit=waveform_kwargs["time_unit"],
                    voltage_polarity=waveform_kwargs["voltage_polarity"],
                    current_polarity=waveform_kwargs["current_polarity"],
                    endpoint_policy=waveform_kwargs["endpoint_policy"],
                    resample_n=waveform_kwargs["resample_n"],
                    outlier_policy=waveform_kwargs["outlier_policy"],
                    max_abs_voltage_V=waveform_kwargs["max_abs_voltage_V"],
                    max_abs_current_A=waveform_kwargs["max_abs_current_A"],
                )
                imported = import_waveform_csv(waveform_kwargs["csv_path"].strip(), spec)
                waveform = imported.waveform
                waveform_info = {
                    "kind": "csv",
                    "source_class": "user_supplied",
                    "source_file": Path(waveform_kwargs["csv_path"]).name,
                    "source_sha256": imported.source_sha256,
                    "import_metadata": imported.metadata,
                }
            params = IrmParameters(
                volume_ir_m3=device.volume_ir_m3,
                volume_bulk_m3=device.volume_bulk_m3,
                target_area_m2=device.target_area_m2,
                effective_wall_loss_area_bulk_m2=device.bulk_wall_area_m2,
                effective_wall_loss_area_ir_m2=device.effective_wall_loss_area_ir_m2,
                gas_pressure_Pa=device.pressure_Pa,
                gas_temperature_K=device.gas_temperature_K,
                gas_exchange_frequency_per_s=float(irm_gas_exchange),
                metal_loss_frequency_per_s=device.metal_loss_frequency_per_s,
                ir_bulk_exchange_frequency_per_s=device.ir_bulk_exchange_frequency_per_s,
                electron_energy_exchange_frequency_per_s=device.electron_energy_exchange_frequency_per_s,
                rarefaction_coupling=device.rarefaction_coupling,
                see_heating_efficiency=device.see_heating_efficiency,
                other_heating_efficiency=device.other_heating_efficiency,
                other_heating_ir_fraction=device.other_heating_ir_fraction,
                power_deposition_model=power_deposition_model,
                fast_secondary_recapture_fraction=float(fast_recapture),
                fast_secondary_bulk_fraction=float(fast_bulk),
                current_closure=current_closure,
                control_mode=control_mode,
                circuit_model=circuit_model,
                series_resistance_ohm=(
                    float(series_resistance_ohm) if circuit_model == "series_resistance" else 0.0
                ),
                metal_level_model=metal_level_model,
                self_sputter_yield_ratio=device.self_sputter_yield_ratio,
                plasma_potential_V=device.plasma_potential_V,
                edge_to_center_ratio=device.edge_to_center_ratio,
                target_edge_to_center_ratio=device.target_edge_to_center_ratio,
                wall_kinetic_energy_factor=device.wall_kinetic_energy_factor,
                wall_sheath_energy_eV=device.wall_sheath_energy_eV,
                couple_neutral_gas_dynamic=bool(couple_neutral_gas_dynamic),
                neutral_gas_refill_frequency_per_s=float(neutral_gas_refill),
                neutral_gas_pressure_exchange_volume_flow_m3_s=float(neutral_gas_flow),
                neutral_gas_wall_energy_loss_frequency_per_s=float(neutral_gas_wall_loss),
                couple_ar_star_penning=bool(couple_ar_star_penning),
                ar_star_initial_density_m3=float(ar_star_initial),
                ar_star_quenching_frequency_per_s=float(ar_star_quench),
                ar_star_wall_loss_frequency_per_s=float(ar_star_wall),
                ar_star_penning_rate_m3_s=float(ar_star_penning),
                couple_two_group_electrons=bool(couple_two_group_electrons),
                two_group_hot_fraction=float(two_group_hot_fraction),
                two_group_input_hot_fraction=float(two_group_input_hot),
                two_group_intergroup_exchange_frequency_per_s=float(two_group_exchange),
            )
            model = HipimsIrmModel(assets["ar_rates"], assets["metal_rates"], assets["target"], params, waveform)
            solution = solve_periodic_hipims(
                model,
                outputs_per_period=int(outputs),
                max_periods=40,
            )
            state = hipims_periodic_to_plasma_state(model, solution, mode="B")
            frame = solution.to_frame()
            _set_result(
                "unified_hipims_state",
                "unified_export_artifact",
                state,
                {
                    "unified_hipims_result": {
                        "converged": bool(solution.converged),
                        "n_periods": int(solution.n_periods),
                        "period_s": float(solution.period_s),
                        "summary": dict(solution.summary),
                        "period_metrics": dict(solution.period_metrics),
                        "waveform_info": waveform_info,
                        "phase15_coupling": {
                            "neutral_gas_dynamic": bool(couple_neutral_gas_dynamic),
                            "ar_star_penning": bool(couple_ar_star_penning),
                            "two_group_electrons": bool(couple_two_group_electrons),
                            "state_size": int(model.state_size),
                            "state_names": list(model.state_names),
                        },
                    },
                    "unified_hipims_frame": frame,
                },
            )
        except Exception as exc:  # noqa: BLE001
            st.error(f"HiPIMS 求解失败：{exc}")
    result = st.session_state.get("unified_hipims_result")
    if result:
        summary = result["summary"]
        m = st.columns(4)
        m[0].metric("周期收敛", "是" if result["converged"] else "否")
        m[1].metric("迭代周期数", str(result["n_periods"]))
        m[2].metric("峰值 Te_IR (eV)", f"{summary.get('peak_Te_ir_eV', float('nan')):.3f}")
        m[3].metric("峰值 ne_IR (m^-3)", f"{summary.get('peak_ne_ir_m3', float('nan')):.3e}")
        cred = summary.get("credibility", {})
        cm = st.columns(4)
        cm[0].metric("电流维持（全波形）", "是" if summary.get("current_maintained_full_waveform") else "否")
        cm[1].metric("主电流阶段可维持", "是" if cred.get("current_maintained_during_main_current_phase") else "否")
        cm[2].metric("主电流阶段 Te 有效", "是" if summary.get("within_rates_validity_main_current_phase") else "否")
        cm[3].metric("物理有效性状态", str(cred.get("physical_validity_status", "unknown")))
        st.caption(
            f"最大闭合误差 {summary.get('max_closure_relative', float('nan')):.2e} · "
            f"波形来源 {result['waveform_info']['kind']} · 速率域内比例 "
            f"{summary.get('within_rates_validity_fraction_all_zones', float('nan')):.3f} · "
            f"主电流阶段速率域内比例 "
            f"{summary.get('within_rates_validity_fraction_main_current_phase', float('nan')):.3f} · "
            f"电路KCL残差 {summary.get('max_circuit_kcl_relative_residual', 0.0):.2e}"
        )
        flags = cred.get("status_flags") or []
        if flags:
            st.warning("可信度标记：" + ", ".join(str(flag) for flag in flags))
        st.caption(
            f"电流闭合 {summary.get('current_closure')} · 功率模型 {summary.get('power_deposition_model')} · "
            f"活跃阶段电流供给赤字 {summary.get('current_supply_deficit_fraction_during_active_current', float('nan')):.3f} · "
            f"Phase15 耦合状态数 {result.get('phase15_coupling', {}).get('state_size', 10)} · "
            "器件级验证：未完成（仅模型范围分析）"
        )
        frame = st.session_state.get("unified_hipims_frame")
        if isinstance(frame, pd.DataFrame) and not frame.empty:
            cols = [c for c in ("electron_temperature_ir_eV", "electron_temperature_bulk_eV", "electron_density_ir_m3", "electron_density_bulk_m3") if c in frame.columns]
            if cols:
                st.line_chart(frame.set_index("time_s")[cols])


def _render_berg_tab(assets: dict[str, Any]) -> None:
    st.subheader("Berg 反应溅射与迟滞分析")
    c = st.columns(4)
    case = c[0].selectbox("表面案例", sorted(CASE_INFO), key="unified_berg_case")
    flow = c[1].number_input("反应气体流量 Q (sccm)", min_value=0.05, value=0.8, step=0.05, key="unified_berg_flow")
    branch = c[2].selectbox("分支", ["low_p", "high_p", "auto"], key="unified_berg_branch")
    see_ratio = c[3].number_input("化合物/金属 SEE 比", min_value=0.0, max_value=1.0, value=0.7, step=0.05, key="unified_berg_see_ratio")
    c2 = st.columns(3)
    voltage = c2[0].number_input("耦合放电电压 (V)", value=-350.0, step=10.0, key="unified_berg_v")
    current = c2[1].number_input("耦合放电电流 (A)", min_value=0.01, value=0.32, step=0.02, key="unified_berg_i")
    efficiency = c2[2].number_input("耦合功率效率 η", min_value=0.0, max_value=1.0, value=0.7, step=0.05, key="unified_berg_eff")
    b = st.columns(2)
    if b[0].button("计算 Berg 分支/迟滞根", key="btn_unified_berg_branch", type="primary"):
        try:
            params = get_case(case)
            branch_data = compute_steady_branch(params)
            roots = find_steady_states(params, float(flow))
            st.session_state["unified_berg_branch_result"] = {
                "case": case,
                "case_info": CASE_INFO.get(case, {}),
                "metrics": branch_data.metrics,
                "folds": branch_data.folds,
                "roots": [root.to_row() for root in roots],
                "frame": pd.DataFrame(
                    {
                        "q_sccm": branch_data.q_sccm,
                        "p_Pa": branch_data.p_Pa,
                        "theta_target": branch_data.theta_target,
                        "theta_collector": branch_data.theta_collector,
                        "relative_deposition_flux": branch_data.relative_deposition_flux,
                        "stable": branch_data.stable,
                    }
                ),
            }
        except Exception as exc:  # noqa: BLE001
            st.error(f"Berg 分支计算失败：{exc}")
    if b[1].button("运行 PlasmaState↔Berg 双向耦合", key="btn_unified_berg_coupled"):
        try:
            device: DeviceConfig = assets["device"]
            gas_params = get_case(case)
            if not np.isclose(device.target_area_m2, gas_params.target_area_m2):
                gas_params = gas_params.with_updates(target_area_m2=device.target_area_m2)
            discharge_config = {
                "voltage_V": float(voltage),
                "current_A": float(current),
                "target_area_m2": device.target_area_m2,
                "volume_m3": device.volume_m3,
                "effective_wall_loss_area_m2": device.effective_wall_loss_area_m2,
                "gas_pressure_Pa": device.pressure_Pa,
                "gas_temperature_K": device.gas_temperature_K,
                "gas_exchange_frequency_per_s": max(device.gas_exchange_frequency_per_s, 1.0),
                "metal_loss_frequency_per_s": device.metal_loss_frequency_per_s,
                "power_coupling_efficiency": float(efficiency),
                "plasma_potential_V": device.plasma_potential_V,
                "edge_to_center_ratio": device.edge_to_center_ratio,
                "target_edge_to_center_ratio": device.target_edge_to_center_ratio,
                "wall_kinetic_energy_factor": device.wall_kinetic_energy_factor,
                "wall_sheath_energy_eV": device.wall_sheath_energy_eV,
            }
            coupled = solve_coupled_plasma_surface(
                assets["ar_rates"],
                assets["metal_rates"],
                assets["target"],
                discharge_config,
                gas_params,
                float(flow),
                branch=branch,
                compound_to_metal_see_ratio=float(see_ratio),
                surface_case=case,
            )
            _set_result(
                "unified_berg_state",
                "unified_export_artifact",
                coupled.plasma_state,
                {"unified_berg_result": coupled.summary()},
            )
        except Exception as exc:  # noqa: BLE001
            st.error(f"Berg 耦合失败：{exc}")
    branch_result = st.session_state.get("unified_berg_branch_result")
    if branch_result:
        st.caption(
            f"案例 {branch_result['case']} · 折叠点数 {len(branch_result['folds'])} · "
            f"Q={flow:g} sccm 根数 {len(branch_result['roots'])}"
        )
        frame = branch_result["frame"]
        if {"q_sccm", "theta_target", "theta_collector"}.issubset(frame.columns):
            st.line_chart(frame.set_index("q_sccm")[["theta_target", "theta_collector"]])
        if branch_result["roots"]:
            st.dataframe(pd.DataFrame(branch_result["roots"]), width="stretch", hide_index=True)
    coupled = st.session_state.get("unified_berg_result")
    if coupled:
        st.caption(
            f"耦合：iterations={coupled['n_iterations']} · residual={coupled['residual']:.2e} · "
            f"branch={coupled['branch']}"
        )


def _render_evolution_tab() -> None:
    st.subheader("时间分辨状态与物种演化分析")
    candidates = {
        "纯 Ar": st.session_state.get("unified_ar_state"),
        "DCMS": st.session_state.get("unified_dcms_state"),
        "HiPIMS": st.session_state.get("unified_hipims_state"),
        "Berg 耦合": st.session_state.get("unified_berg_state"),
    }
    available = {name: state for name, state in candidates.items() if state is not None}
    if not available:
        st.info("先运行任一模型任务；这里会调用后端分析已导出的 PlasmaState。")
        return
    choice = st.selectbox("选择状态", sorted(available), key="unified_evolution_choice")
    analysis = analyze_state_species_evolution(available[choice])
    summary = analysis["summary"]
    st.caption(
        f"state_id={summary['state_id']} · n_times={summary['n_times']} · zones={summary['zone_ids']} · "
        f"峰值 Te={summary['peak_electron_temperature_eV']:.3f} eV · 峰值 ne={summary['peak_electron_density_m3']:.3e} m^-3"
    )
    st.dataframe(analysis["frame"], width="stretch", hide_index=True, height=280)


def _render_inversion_tab() -> None:
    st.subheader("参数反演与 UQ（合成基准演示）")
    st.caption("调用 Phase 4 反演后端（legacy O2 合成协议 + 合成噪声观测）；仅方法演示，不是真实测量数据。")
    if st.button("运行 Berg 合成协议反演 + 留出验证", key="btn_unified_inversion", type="primary"):
        try:
            params = legacy_synthetic_o2_case()
            protocols, _ = build_default_protocols(params)
            subset = protocols[:2]
            observations = generate_synthetic_observations(params, protocols, seed=20261229, noise=DEFAULT_NOISE)
            fit = fit_berg_parameters(
                params,
                observations,
                subset,
                ["alpha_target", "alpha_collector", "yield_compound"],
                {"alpha_target": 0.02, "alpha_collector": 0.10, "yield_compound": 0.02},
                {"alpha_target": 0.50, "alpha_collector": 0.40, "yield_compound": 0.30},
                channels=["p_Pa", "rel_flux"],
                initial={"alpha_target": 0.145, "alpha_collector": 0.082, "yield_compound": 0.102},
                noise=DEFAULT_NOISE,
                dataset="train",
                max_nfev=30,
            )
            truth = {"alpha_target": 0.15, "alpha_collector": 0.08, "yield_compound": 0.10}
            frame = fit.to_frame(truth)
            st.session_state["unified_inversion_result"] = {
                "frame": frame,
                "rank": int(fit.rank),
                "identifiable": bool(fit.identifiable),
                "condition_number": float(fit.condition_number),
                "reduced_chi2": float(fit.reduced_chi2),
                "success": bool(fit.success),
            }
        except Exception as exc:  # noqa: BLE001
            st.error(f"反演失败：{exc}")
    result = st.session_state.get("unified_inversion_result")
    if result:
        m = st.columns(4)
        m[0].metric("成功", "是" if result["success"] else "否")
        m[1].metric("秩", str(result["rank"]))
        m[2].metric("条件数", f"{result['condition_number']:.2f}")
        m[3].metric("reduced χ²", f"{result['reduced_chi2']:.3f}")
        st.dataframe(result["frame"], width="stretch", hide_index=True)


def _render_data_tab(assets: dict[str, Any]) -> None:
    st.subheader("数据来源、模型适用域与物理验证状态")
    st.caption(
        f"当前综合可信度：`{assets['credibility']['status']}` · "
        f"source_classes={assets['credibility']['source_classes']} · "
        f"support={assets['credibility']['support_level']}"
    )
    registry = load_data_requirement_registry()
    st.write("**数据/闭合需求登记（统一当前状态 + 历史）**")
    summary = requirement_summary(registry)
    st.json(summary)
    frame = pd.DataFrame(registry["requirements"])
    columns = [
        "id",
        "model_scope",
        "category",
        "quantity",
        "real_data_status",
        "current_status",
        "current_asset",
        "current_source_class",
    ]
    st.dataframe(frame[columns], width="stretch", hide_index=True, height=240)
    st.write("**模型能力与适用域声明（W6.2）**")
    capabilities = load_model_capabilities()
    model_ids = [model["model_id"] for model in capabilities["models"]]
    chosen = st.selectbox("查看模型声明", model_ids, key="unified_capability_model")
    st.json(get_model_capability(chosen))
    st.write("**独立文献/物理验证状态（W6.3）**")
    status = physical_validation_status()
    st.caption(
        f"physical_validation_performed={status['physical_validation_performed']} · status=`{status['status']}` "
        "（无真实许可基准数据时保持阻塞，不把合成结果当真实物理验证）"
    )
    st.json(status)
    phase15_summary_path = Path(__file__).resolve().parents[3] / "results" / "phase15" / "phase15_validation_summary.json"
    with st.expander("Phase 15 综合物理与固定电荷态光谱验证摘要", expanded=False):
        if phase15_summary_path.is_file():
            try:
                phase15_summary = json.loads(phase15_summary_path.read_text(encoding="utf-8"))
                st.caption(
                    f"gate=`{phase15_summary.get('gate_status')}` · "
                    f"core_checks_passed={phase15_summary.get('core_checks_passed')} · "
                    f"blocked={phase15_summary.get('blocked_check_ids')}"
                )
                st.json(phase15_summary.get("headline", {}))
            except Exception as exc:  # noqa: BLE001
                st.warning(f"无法读取 Phase 15 验证摘要：{exc}")
        else:
            st.info("尚无 Phase 15 公共验证摘要；运行 scripts/run_phase15_validation.py 后显示。")


def _render_export_tab(assets: dict[str, Any]) -> None:
    st.subheader("PlasmaState 导出、验证与 ArSpecTwin 文件适配")
    artifact = st.session_state.get("unified_export_artifact")
    if artifact is None:
        st.info("先运行任一模型任务生成 PlasmaState；此处提供 JSON/NPZ 下载、回读校验和 ArSpec 请求 JSON。")
        return
    summary = artifact["summary"]
    state_cred = summary.get("applicability", {}).get("data_credibility", {}) if isinstance(summary.get("applicability"), dict) else {}
    st.caption(
        f"state_id=`{artifact['state_id']}` · schema={summary['schema_version']} · mode={summary['mode']} · "
        f"n_times={summary['n_times']} · zones={summary['zone_ids']} · species={summary['species_ids']} · "
        f"来源可信度=`{state_cred.get('status')}`"
    )
    m = st.columns(2)
    m[0].download_button(
        "下载 PlasmaState JSON",
        data=artifact["manifest_bytes"],
        file_name=artifact["manifest_name"],
        mime="application/json",
        key="dl_unified_state_json",
    )
    m[1].download_button(
        "下载 PlasmaState NPZ",
        data=artifact["npz_bytes"],
        file_name=artifact["npz_name"],
        mime="application/octet-stream",
        key="dl_unified_state_npz",
    )
    state_obj = None
    for key in ("unified_ar_state", "unified_dcms_state", "unified_hipims_state", "unified_berg_state"):
        if st.session_state.get(key) is not None:
            state_obj = st.session_state.get(key)
    if state_obj is not None:
        try:
            request_payload = build_arspec_cr_request(state_obj)
            request_bytes = (json.dumps(request_payload, ensure_ascii=False, indent=2) + "\n").encode("utf-8")
            st.caption(
                f"ArSpec CR 请求（v{request_payload['schema_version']}）：records={len(request_payload['records'])}，"
                f"spectral_forward.included={request_payload['spectral_forward']['included']}；"
                "Ar* 有效池明确排除于光谱能级之外。"
            )
            st.download_button(
                "下载 ArSpec CR 请求 JSON（文件适配，无运行期依赖）",
                data=request_bytes,
                file_name="arspec_cr_request.json",
                mime="application/json",
                key="dl_unified_arspec_request",
            )
        except Exception as exc:  # noqa: BLE001
            st.warning(f"当前状态无法生成 ArSpec 请求：{exc}")
    if st.button("执行回读校验（load_plasma_state）", key="btn_unified_validate_export"):
        try:
            with tempfile.TemporaryDirectory() as directory:
                sources = []
                for key in ("unified_ar_state", "unified_dcms_state", "unified_hipims_state", "unified_berg_state"):
                    if st.session_state.get(key) is not None:
                        sources.append(st.session_state.get(key))
                if not sources:
                    raise ValueError("没有可校验状态")
                manifest_path = save_plasma_state(sources[-1], Path(directory) / "plasma_state.json")
                loaded = load_plasma_state(manifest_path)
                loaded.validate()
                st.success(f"回读校验通过：state_id={loaded.state_id}，schema={loaded.schema_version}")
        except Exception as exc:  # noqa: BLE001
            st.error(f"回读校验失败：{exc}")
    with st.expander("状态摘要", expanded=False):
        st.json(summary)


def render_unified_workbench() -> None:
    st.title("PVDPlasmaTwin — 统一科研工作台（Phase 6）")
    st.caption(
        "设备/工况配置 → 纯 Ar / Ar–Al/Cu DCMS / 双区 HiPIMS / Berg → 状态演化 / 反演 UQ → 数据来源与适用域 → PlasmaState 与 ArSpec 请求导出。"
        "所有计算调用后端接口；内置数据与示例为合成基准，非真实实验验证。"
    )
    assets = _load_sidebar_assets()
    if assets is None:
        return
    tabs = st.tabs(
        ["纯 Ar", "DCMS", "HiPIMS", "Berg", "时间/物种演化", "反演/UQ", "数据来源与适用域", "导出与验证"]
    )
    with tabs[0]:
        _render_pure_ar_tab(assets)
    with tabs[1]:
        _render_dcms_tab(assets)
    with tabs[2]:
        _render_hipims_tab(assets)
    with tabs[3]:
        _render_berg_tab(assets)
    with tabs[4]:
        _render_evolution_tab()
    with tabs[5]:
        _render_inversion_tab()
    with tabs[6]:
        _render_data_tab(assets)
    with tabs[7]:
        _render_export_tab(assets)
