"""Phase 11 validation: HiPIMS discharge maintenance, afterglow/re-ignition,
Cu metastable dynamic coupling, collision-network audit, strict same-time
literature comparison, and CLI/config/export/ArSpec interop propagation.

Run locally with local-only datasets present:
    python scripts/run_phase11_validation.py --require-local-data

Run interface/public checks only:
    python scripts/run_phase11_validation.py --interface-only
"""

from __future__ import annotations

import argparse
from dataclasses import replace
import importlib.util
import json
import math
from pathlib import Path
import sys
import time
import warnings

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
SCRIPTS = ROOT / "scripts"
for path in (SRC, SCRIPTS):
    if str(path) not in sys.path:
        sys.path.insert(0, str(path))

from pvdplasmatwin.cli import _hipims_model_from_args, build_parser  # noqa: E402
from pvdplasmatwin.data import (  # noqa: E402
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    load_rate_dataset,
)
from pvdplasmatwin.data.collision_network_audit import build_collision_network_audit  # noqa: E402
from pvdplasmatwin.data.cu_network import (  # noqa: E402
    simulate_reduced_cu_metastables_periodic,
)
from pvdplasmatwin.data.metal_targets import load_target_manifest  # noqa: E402
from pvdplasmatwin.discharge import (  # noqa: E402
    HipimsIrmModel,
    HipimsPeriodicSolveError,
    HipimsWaveform,
    IrmParameters,
    build_trapezoidal_pulse_waveform,
    failure_snapshot,
    solve_periodic_hipims,
)
from pvdplasmatwin.discharge.irm_solver import _integrate_one_period  # noqa: E402
from pvdplasmatwin.export import hipims_periodic_to_plasma_state  # noqa: E402
from pvdplasmatwin.interop import build_arspec_cr_request  # noqa: E402
from pvdplasmatwin.workflows import DeviceConfig, _device_irm_parameters  # noqa: E402

LOCAL_RATES = ROOT / "data_local" / "rates"
LOCAL_SOURCES = ROOT / "data_local" / "sources"
BENCH_V04 = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_al_cu_literature_hipims_benchmarks_v0.4.json"
CU_SEE_MANIFEST = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_cu_buschhaus2022_see_target_v0.1.json"
AL_SEE_LOCAL = LOCAL_RATES / "ar_al_marcak2015_see_target_v0.1.manifest.json"
CU_REDUCED_MANIFEST = LOCAL_RATES / "ar_metal_cu_gudmundsson2022_reduced.manifest.json"
AL_REAL_MANIFEST = LOCAL_RATES / "ar_metal_al_real_20261231.manifest.json"
AR_MANIFEST = LOCAL_RATES / "ar_nifs_ieej_20261224.manifest.json"
GUD_TABLE = LOCAL_SOURCES / "gudmundsson2022_cu_irm" / "gudmundsson2022_table1.json"
RAADU_WAVEFORM = LOCAL_SOURCES / "raadu2011_al_irm" / "raadu2011_fig4a_waveform.json"
GUDE_WAVEFORM = LOCAL_SOURCES / "gudmundsson2022_cu_irm" / "gudmundsson2022_case1_fig2a_waveform.json"
OUT = ROOT / "results" / "phase11"
TABLES = OUT / "tables"
E_CHARGE = 1.602176634e-19


def _jsonable(value):
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, np.ndarray):
        return [_jsonable(v) for v in value.tolist()]
    if isinstance(value, (np.bool_, bool)):
        return bool(value)
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating, float)):
        v = float(value)
        return v if math.isfinite(v) else None
    return value


def _write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(_jsonable(payload), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _write_csv(path: Path, frame: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8-sig")


def _waveform_from_digitized(path: Path, *, period_s: float, current_scale: float = 1.0) -> HipimsWaveform:
    payload = json.loads(path.read_text(encoding="utf-8"))
    time_us = np.asarray(payload["time_us"], dtype=float)
    current = np.asarray(payload["current_A"], dtype=float) * float(current_scale)
    voltage = np.asarray(payload["voltage_V"], dtype=float)
    times = 0.5e-6 + time_us * 1.0e-6
    mask = times < period_s - 1.0e-6
    times = times[mask]
    current = current[mask]
    voltage = voltage[mask]
    tail = min(period_s - 1.0e-6, max(float(times[-1]) + 1.0e-6, float(times[-1]) + 5.0e-6))
    times = np.concatenate([[0.0], times, [tail, period_s]])
    current = np.concatenate([[0.0], current, [0.0, 0.0]])
    voltage = np.concatenate([[0.0], voltage, [0.0, 0.0]])
    return HipimsWaveform(
        time_s=times,
        voltage_V=voltage,
        current_A=current,
        metadata={
            "kind": "literature_digitized",
            "source_file": path.name,
            "current_scale_applied": float(current_scale),
        },
    )


def _state_observables(model: HipimsIrmModel, state: np.ndarray) -> dict[str, float]:
    s = np.asarray(state, dtype=float).reshape(-1)
    ne = float(s[1] + s[3])
    te = float((2.0 / (3.0 * E_CHARGE)) * s[4] / ne) if ne > 0.0 else float("nan")
    return {
        "electron_temperature_eV": te,
        "electron_density_m3": ne,
        "metal_ion_fraction": float(s[3] / ne) if ne > 0.0 else float("nan"),
        "argon_depletion_fraction": float(1.0 - s[0] / model.params.reservoir_density_m3),
        "ar_plus_density_m3": float(s[1]),
        "metal_neutral_density_m3": float(s[2]),
    }


def _same_time_periodic(solution, model: HipimsIrmModel, time_s: float) -> dict[str, float]:
    state = solution.states_at_times([float(time_s)])[0]
    return {"time_s": float(time_s), **_state_observables(model, state)}


def _single_pulse_at_time(
    model: HipimsIrmModel,
    y0: np.ndarray,
    *,
    window_s: float,
    target_time_s: float,
    rtol: float = 1.0e-6,
    method: str = "BDF",
) -> dict:
    times = np.linspace(0.0, window_s, 201)
    times = np.unique(np.concatenate([times, [float(target_time_s)]]))
    started = time.perf_counter()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        states, _cum, nfev, message, _dense = _integrate_one_period(
            model, y0, rtol=rtol, t_eval=times, method=method
        )
    idx = int(np.argmin(np.abs(times - float(target_time_s))))
    ne_ir = states[:, 1] + states[:, 3]
    te_ir = (2.0 / (3.0 * E_CHARGE)) * states[:, 4] / ne_ir
    metal_fraction = states[:, 3] / ne_ir
    sample = _state_observables(model, states[idx])
    return {
        "status": "completed",
        "nfev": int(nfev),
        "elapsed_s": time.perf_counter() - started,
        "target_time_s": float(target_time_s),
        "actual_time_s": float(times[idx]),
        "sample": {"time_s": float(times[idx]), **sample},
        "peak_Te_ir_eV": float(np.max(te_ir)),
        "peak_Te_time_us": float(times[int(np.argmax(te_ir))] * 1.0e6),
        "peak_ne_ir_m3": float(np.max(ne_ir)),
        "peak_metal_ion_fraction_ir": float(np.max(metal_fraction)),
        "max_argon_depletion_fraction": float(
            np.max(1.0 - states[:, 0] / model.params.reservoir_density_m3)
        ),
    }


def _score_same_time(case: dict, sample: dict, protocol: dict) -> dict:
    case_id = case["case_id"]
    targets = case["same_time_targets"]
    required = list(protocol["required_observables_by_case"][case_id])
    observations = {}
    failed = []
    for observable in required:
        spec = targets.get(observable, {})
        window = None
        for key in (
            "reported_range",
            "reported_range_m3",
            "acceptance_window_eV",
            "acceptance_window_m3",
            "acceptance_window",
        ):
            if key in spec:
                window = [float(spec[key][0]), float(spec[key][1])]
                break
        value = float(sample[observable])
        inside = bool(window is not None and window[0] <= value <= window[1])
        observations[observable] = {
            "model_value": value,
            "acceptance_window": window,
            "target": spec.get("target"),
            "inside_window": inside,
        }
        if not inside:
            failed.append(observable)
    matched = len(failed) == 0 and len(observations) == len(required)
    result = {
        "case_id": case_id,
        "comparison_time_us": targets.get("comparison_time_us"),
        "actual_time_s": sample.get("time_s"),
        "observables": observations,
        "required_observables": required,
        "failed_observables": failed,
        "matched_within_literature_range": matched,
        "literature_status": "PASS" if matched else "NOT_MATCHED",
        "completion_alone_pass": False,
    }
    if "Cu_plus_over_Ar_plus_ratio" in targets and "ar_plus_density_m3" in sample:
        ar_plus = float(sample["ar_plus_density_m3"])
        cu_ratio = (
            float(sample["metal_ion_fraction"]) * float(sample["electron_density_m3"]) / ar_plus
            if ar_plus > 0.0
            else float("nan")
        )
        ratio_window = targets["Cu_plus_over_Ar_plus_ratio"].get("target_range")
        result["informational_derived"] = {
            "Cu_plus_over_Ar_plus_ratio": cu_ratio,
            "reported_target_range": ratio_window,
            "inside_reported_target_range": bool(
                ratio_window is not None and ratio_window[0] <= cu_ratio <= ratio_window[1]
            ),
            "scored": False,
            "note": "Derived ratio recorded for context; primary acceptance uses required observables listed in v0.4 protocol.",
        }
    return result


def _run_periodic(model: HipimsIrmModel, y0: np.ndarray, *, max_periods: int = 40) -> dict:
    started = time.perf_counter()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            solution = solve_periodic_hipims(
                model,
                initial_state=y0,
                outputs_per_period=21,
                max_periods=max_periods,
                method="BDF",
            )
        return {
            "status": "converged",
            "converged": True,
            "solution": solution,
            "elapsed_s": time.perf_counter() - started,
        }
    except HipimsPeriodicSolveError as exc:
        return {
            "status": "failed",
            "converged": False,
            "solution": None,
            "elapsed_s": time.perf_counter() - started,
            "error_type": type(exc).__name__,
            "error_message": str(exc),
            "event": exc.event,
            "period_index": exc.period_index,
            "failure_snapshot": failure_snapshot(exc),
        }


def _credibility_row(label: str, result: dict) -> dict:
    if not result["converged"]:
        return {
            "label": label,
            "status": "failed",
            "converged": False,
            "error_type": result.get("error_type"),
            "error_message": result.get("error_message"),
            "event": result.get("event"),
            "period_index": result.get("period_index"),
            "elapsed_s": result.get("elapsed_s"),
        }
    solution = result["solution"]
    summary = solution.summary
    cred = dict(summary["credibility"])
    row = {
        "label": label,
        "status": "converged",
        "converged": True,
        "n_periods": solution.n_periods,
        "elapsed_s": result["elapsed_s"],
        "current_closure": summary["current_closure"],
        "power_deposition_model": summary["power_deposition_model"],
        "peak_input_current_A": summary["peak_input_current_A"],
        "peak_effective_current_A": summary["peak_effective_current_A"],
        "peak_bohm_supply_current_A": summary["peak_bohm_supply_current_A"],
        "current_limited_any": summary["current_limited_any"],
        "current_limited_fraction_during_active_current": summary["current_limited_fraction_during_active_current"],
        "peak_Te_ir_eV": summary["peak_Te_ir_eV"],
        "min_Te_ir_eV": summary["min_Te_ir_eV"],
        "peak_ne_ir_m3": summary["peak_ne_ir_m3"],
        "peak_metal_ion_fraction_ir": summary["peak_metal_ion_fraction_ir"],
        "peak_absorbed_heating_power_W": summary["peak_absorbed_heating_power_W"],
        "time_averaged_absorbed_power_W": summary["time_averaged_absorbed_power_W"],
        "time_averaged_electrical_power_W": summary["time_averaged_electrical_power_W"],
        "min_current_maintenance_ratio_during_active_current": summary.get("min_current_maintenance_ratio_during_active_current"),
        "mean_current_maintenance_ratio_during_active_current": summary.get("mean_current_maintenance_ratio_during_active_current"),
        "min_current_maintenance_ratio_during_main_current_phase": summary.get("min_current_maintenance_ratio_during_main_current_phase"),
        "mean_current_maintenance_ratio_during_main_current_phase": summary.get("mean_current_maintenance_ratio_during_main_current_phase"),
        "current_supply_deficit_fraction_during_active_current": summary.get("current_supply_deficit_fraction_during_active_current"),
        "within_rates_validity_fraction_active_phase": summary.get("within_rates_validity_fraction_active_phase"),
        "within_rates_validity_fraction_high_current_phase": summary.get("within_rates_validity_fraction_high_current_phase"),
        "within_rates_validity_fraction_main_current_phase": summary.get("within_rates_validity_fraction_main_current_phase"),
        "within_rates_validity_fraction_afterglow": summary.get("within_rates_validity_fraction_afterglow"),
        "within_rates_validity_active_phase": summary.get("within_rates_validity_active_phase"),
        "within_rates_validity_high_current_phase": summary.get("within_rates_validity_high_current_phase"),
        "within_rates_validity_main_current_phase": summary.get("within_rates_validity_main_current_phase"),
        "within_rates_validity_afterglow": summary.get("within_rates_validity_afterglow"),
        "current_maintained_full_waveform": summary.get("current_maintained_full_waveform"),
        "current_maintained_during_main_current_phase": summary.get("current_maintained_during_main_current_phase"),
        "credible_for_full_period_analysis": summary.get("credible_for_full_period_analysis"),
        "credible_for_active_phase_analysis": summary.get("credible_for_active_phase_analysis"),
        "credible_for_main_current_phase_analysis": summary.get("credible_for_main_current_phase_analysis"),
        "physical_validity_status": cred.get("physical_validity_status"),
        "status_flags": cred.get("status_flags"),
        "device_validation_eligible": cred.get("device_validation_eligible"),
        "rates_validity_electron_temperature_eV": cred.get("rates_validity_electron_temperature_eV"),
        "afterglow": dict(summary.get("afterglow", {})),
    }
    return row


def _afterglow_row(label: str, result: dict) -> dict:
    row = _credibility_row(label, result)
    af = row.get("afterglow", {})
    for key in (
        "afterglow_time_s",
        "afterglow_time_fraction",
        "active_current_time_s",
        "active_current_time_fraction",
        "pulse_end_Te_ir_eV",
        "pulse_end_ne_ir_m3",
        "afterglow_min_Te_ir_eV",
        "afterglow_min_ne_ir_m3",
        "residual_Te_ir_eV",
        "residual_ne_ir_m3",
        "afterglow_ne_retention_fraction",
        "afterglow_electron_loss_fraction",
        "reignition_time_to_Te_1eV_s",
        "reignition_ne_recovery_factor",
        "afterglow_integrated_ionization_source_m3",
        "afterglow_integrated_electron_loss_m3",
        "afterglow_wall_loss_fraction_of_electron_loss",
        "afterglow_target_loss_fraction_of_electron_loss",
        "afterglow_net_electron_loss_fraction_of_pulse_end_count",
    ):
        row[f"afterglow_{key}" if not key.startswith("afterglow_") else key] = af.get(key)
    return row


def _metastable_trajectory_summary(
    table: dict,
    solution,
    model: HipimsIrmModel,
    *,
    label: str,
    target_time_s: float,
    n_grid: int = 2001,
) -> dict:
    period_s = float(solution.period_s)
    dense_t = np.linspace(0.0, period_s, n_grid)
    states = solution.states_at_times(dense_t)
    ne = states[:, 1] + states[:, 3]
    te = (2.0 / (3.0 * E_CHARGE)) * states[:, 4] / np.where(ne > 0.0, ne, 1.0)
    ground = states[:, 2]
    ar_plus = states[:, 1]
    started = time.perf_counter()
    dynamic = simulate_reduced_cu_metastables_periodic(
        table,
        times_s=dense_t,
        electron_temperature_eV=te,
        electron_density_m3=ne,
        ground_density_m3=ground,
        ar_plus_density_m3=ar_plus,
        ar_star_density_m3=np.zeros_like(ar_plus),
        max_periods=30,
        relative_tolerance=1.0e-6,
    )
    elapsed = time.perf_counter() - started
    validity_lo, validity_hi = 1.0, 7.0
    within_cu = (te >= validity_lo) & (te <= validity_hi)
    idx_target = int(np.argmin(np.abs(dense_t - target_time_s)))
    summary = {
        "label": label,
        "elapsed_s": elapsed,
        "converged": bool(dynamic.get("converged")),
        "periods_run": dynamic.get("periods_run"),
        "max_period_change": dynamic.get("max_period_change"),
        "method": dynamic.get("method"),
        "scope_note": dynamic.get("scope_note"),
        "two_way_coupling_to_irm": dynamic.get("two_way_coupling_to_irm"),
        "elastic_channel_included": dynamic.get("elastic_channel_included"),
        "Te_range_eV": dynamic.get("Te_range_eV"),
        "fraction_time_Te_within_Cu_validity_1_7_eV": float(np.mean(within_cu)),
        "target_time_s": float(dense_t[idx_target]),
        "target_peak_metastable_total_over_ground": float(dynamic["metastable_total_over_ground"][idx_target]),
        "peak_metastable_total_over_ground": dynamic.get("peak_metastable_total_over_ground"),
        "final_metastable_total_over_ground": dynamic.get("final_metastable_total_over_ground"),
        "peak_x_2D5_2_over_ground": float(np.max(dynamic["x_2D5_2_over_ground"])),
        "peak_x_2D3_2_over_ground": float(np.max(dynamic["x_2D3_2_over_ground"])),
        "peak_x_2P_over_ground": float(np.max(dynamic["x_2P_over_ground"])),
        "target_energy_loss_per_ionization_eV": float(
            dynamic["electron_energy_loss_per_ionization_eV"][idx_target]
        ),
        "target_electron_ionization_rate_per_ground_s": float(
            dynamic["electron_ionization_rate_per_ground_s"][idx_target]
        ),
        "validity_warning": (
            "Trajectory leaves Cu reduced-network Te validity [1, 7] eV; dynamic rates are extrapolated "
            "in those samples and must not be claimed as physically validated there."
            if not bool(np.all(within_cu))
            else "Trajectory stays inside Cu reduced-network Te validity [1, 7] eV."
        ),
    }
    frame = pd.DataFrame(
        {
            "time_s": dense_t,
            "Te_ir_eV": te,
            "ne_ir_m3": ne,
            "ground_Cu_m3": ground,
            "x_2D5_2_over_ground": dynamic["x_2D5_2_over_ground"],
            "x_2D3_2_over_ground": dynamic["x_2D3_2_over_ground"],
            "x_2P_over_ground": dynamic["x_2P_over_ground"],
            "metastable_total_over_ground": dynamic["metastable_total_over_ground"],
            "electron_energy_loss_per_ionization_eV": dynamic["electron_energy_loss_per_ionization_eV"],
        }
    )
    return {"summary": summary, "frame": frame}


def _cu_case_model(ar, cu_reduced, target_cu, params: IrmParameters, *, closure: str, power_model: str = "simplified"):
    period = 1.0 / 560.0
    wf = _waveform_from_digitized(GUDE_WAVEFORM, period_s=period)
    p = replace(params, current_closure=closure, power_deposition_model=power_model)
    model = HipimsIrmModel(ar, cu_reduced, target_cu, p, wf)
    y0 = model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
    return model, y0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-local-data", action="store_true")
    parser.add_argument("--interface-only", action="store_true")
    args = parser.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    checks: list[dict] = []
    headline: dict = {}

    def add(check_id, name, passed, value, threshold, evidence="", validation_type="phase11", status_override=None):
        checks.append(
            {
                "id": check_id,
                "name": name,
                "validation_type": validation_type,
                "status": status_override or ("PASS" if passed else "FAIL"),
                "passed": bool(passed),
                "value": _jsonable(value),
                "threshold": threshold,
                "evidence": evidence,
            }
        )

    local_ready = bool(
        AR_MANIFEST.exists()
        and CU_REDUCED_MANIFEST.exists()
        and AL_REAL_MANIFEST.exists()
        and RAADU_WAVEFORM.exists()
        and GUDE_WAVEFORM.exists()
        and GUD_TABLE.exists()
        and AL_SEE_LOCAL.exists()
        and CU_SEE_MANIFEST.exists()
        and BENCH_V04.exists()
    )
    if args.interface_only:
        local_ready = False
    if not local_ready and args.require_local_data:
        raise FileNotFoundError(
            "Phase 11 local sources/datasets absent; run scripts/ingest_local_physical_data.py and ensure local waveforms/tables exist"
        )
    local_mode = "full_local_physical_data" if local_ready else "interface_only"

    # ---------------------------------------------------------- interface checks
    parser_obj = build_parser()
    parsed = parser_obj.parse_args(
        [
            "hipims-periodic",
            "--power-deposition-model",
            "two_channel",
            "--fast-secondary-recapture-fraction",
            "0.3",
            "--fast-secondary-bulk-fraction",
            "0.7",
            "--current-closure",
            "bohm_limited",
            "--other-efficiency",
            "0.4",
            "--max-periods",
            "1",
        ]
    )
    _ar_s, _cu_s, _t_s, cli_model = _hipims_model_from_args(parsed)
    cli_params = cli_model.params
    cli_ok = bool(
        cli_params.power_deposition_model == "two_channel"
        and cli_params.fast_secondary_recapture_fraction == 0.3
        and cli_params.fast_secondary_bulk_fraction == 0.7
        and cli_params.current_closure == "bohm_limited"
    )
    cfg_default = DeviceConfig()
    cfg_two = DeviceConfig(
        power_deposition_model="two_channel",
        fast_secondary_recapture_fraction=0.3,
        fast_secondary_bulk_fraction=0.7,
        current_closure="bohm_limited",
    )
    cfg_roundtrip = DeviceConfig.from_dict(cfg_two.to_dict())
    mapped = _device_irm_parameters(cfg_two, {})
    invalid_rejected = False
    try:
        DeviceConfig(power_deposition_model="simplified", fast_secondary_recapture_fraction=0.5)
    except Exception:
        invalid_rejected = True
    config_ok = bool(
        cfg_default.power_deposition_model == "simplified"
        and cfg_default.current_closure == "imposed"
        and cfg_roundtrip.power_deposition_model == "two_channel"
        and cfg_roundtrip.current_closure == "bohm_limited"
        and mapped.power_deposition_model == "two_channel"
        and mapped.fast_secondary_recapture_fraction == 0.3
        and mapped.fast_secondary_bulk_fraction == 0.7
        and mapped.current_closure == "bohm_limited"
        and invalid_rejected
    )
    wb_source = (ROOT / "src" / "pvdplasmatwin" / "app" / "unified_workbench.py").read_text(encoding="utf-8")
    wb_wiring = {
        "current_closure_selector": "current_closure" in wb_source and '["imposed", "bohm_limited"]' in wb_source,
        "power_deposition_selector": "power_deposition_model" in wb_source and '["simplified", "two_channel"]' in wb_source,
        "fast_secondary_fractions": "fast_secondary_recapture_fraction" in wb_source and "fast_secondary_bulk_fraction" in wb_source,
        "maintenance_diagnostics": "current_maintained_during_main_current_phase" in wb_source and "current_maintained_full_waveform" in wb_source,
        "credibility_status": "physical_validity_status" in wb_source,
    }
    interface_points = {
        "cli_params_ok": cli_ok,
        "device_config_ok": config_ok,
        "invalid_config_rejected": invalid_rejected,
        "workbench_static_wiring": wb_wiring,
        "workbench_note": "Static source wiring check only; Streamlit UI was not interactively rendered in this validation script.",
    }

    ar_syn = load_bundled_synthetic_dataset()
    metal_syn = load_bundled_synthetic_metal_dataset()
    target_syn = get_bundled_synthetic_target("Al")
    wf_proxy = build_trapezoidal_pulse_waveform(
        period_s=1.0e-3,
        on_voltage_V=-600.0,
        on_current_A=10.0,
        pulse_duration_s=1.0e-4,
        rise_s=1.0e-5,
        fall_s=1.0e-5,
        current_delay_s=1.0e-5,
        n_uniform=31,
    )
    proxy_params = IrmParameters(
        volume_ir_m3=1.0e-3,
        volume_bulk_m3=9.0e-3,
        target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=1000.0,
        metal_loss_frequency_per_s=200.0,
        edge_to_center_ratio=0.5,
        target_edge_to_center_ratio=0.5,
        current_closure="bohm_limited",
    )
    proxy_model = HipimsIrmModel(ar_syn, metal_syn, target_syn, proxy_params, wf_proxy)
    proxy_y0 = proxy_model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=3.0)
    proxy_result = _run_periodic(proxy_model, proxy_y0, max_periods=40)
    proxy_state_export_ok = False
    proxy_export_note = "not run"
    if proxy_result["converged"]:
        try:
            proxy_state = hipims_periodic_to_plasma_state(proxy_model, proxy_result["solution"])
            proxy_req = build_arspec_cr_request(proxy_state)
            app = proxy_state.applicability
            proxy_state_export_ok = bool(
                app.get("device_validation_eligible") is False
                and "discharge_credibility" in app
                and "discharge_credibility" in proxy_req.get("source_provenance", {})
                and proxy_req.get("source_provenance", {}).get("device_validation_eligible") is False
                and "status_flags" in proxy_req.get("applicability", {})
                and proxy_req.get("applicability", {}).get("status_flags") == app.get("status_flags")
                and bool(proxy_req.get("warnings"))
            )
            proxy_export_note = "synthetic periodic export->ArSpec request credibility propagated"
        except Exception as exc:  # explicit failure record
            proxy_export_note = f"export/request failed: {type(exc).__name__}: {exc}"
    interface_points["synthetic_proxy_export_interop_ok"] = proxy_state_export_ok
    interface_points["synthetic_proxy_export_note"] = proxy_export_note
    interface_ok = bool(cli_ok and config_ok and all(wb_wiring.values()) and proxy_state_export_ok)
    add(
        "P11-UI-CLI-01",
        "CLI flags, DeviceConfig validation/mapping, Workbench wiring and PlasmaState->ArSpec credibility propagation",
        interface_ok,
        interface_points,
        "CLI/DeviceConfig carry current_closure and power_deposition_model/fraction fields; invalid simplified+fast fractions rejected; Workbench source wires selectors/inputs/diagnostics; exported state and ArSpec request retain discharge_credibility, status_flags and device_validation_eligible=False",
        "results/phase11/tables/interface_checks.json",
        validation_type="interface_and_propagation",
    )
    headline["interface_ok"] = interface_ok

    # ---------------------------------------------------------- local-only checks
    if local_ready:
        ar = load_rate_dataset(AR_MANIFEST, allow_restricted_local=True)
        cu_reduced = load_rate_dataset(CU_REDUCED_MANIFEST, allow_restricted_local=True)
        al_metal = load_rate_dataset(AL_REAL_MANIFEST, allow_restricted_local=True)
        cu_target = load_target_manifest(CU_SEE_MANIFEST)["Cu"]
        al_target = load_target_manifest(AL_SEE_LOCAL, allow_restricted_local=True)["Al"]
        gud_table = json.loads(GUD_TABLE.read_text(encoding="utf-8"))
        bench_v4 = json.loads(BENCH_V04.read_text(encoding="utf-8"))
        cu_case = next(c for c in bench_v4["cases"] if c["case_id"] == "cu_gudmundsson2022_case1")
        al_case = next(c for c in bench_v4["cases"] if c["case_id"] == "al_raadu2011_reference_discharge")
        cu_geom = cu_case["geometry_from_paper_table4"]
        cu_params = IrmParameters(
            volume_ir_m3=float(cu_geom["volume_ir_m3"]),
            volume_bulk_m3=float(cu_geom["bulk_volume_m3_assumption"]),
            target_area_m2=float(cu_geom["target_area_m2"]),
            effective_wall_loss_area_bulk_m2=float(cu_geom["effective_wall_loss_area_bulk_m2_assumption"]),
            gas_pressure_Pa=0.5,
            gas_temperature_K=300.0,
            gas_exchange_frequency_per_s=1000.0,
            metal_loss_frequency_per_s=200.0,
            edge_to_center_ratio=0.5,
            target_edge_to_center_ratio=1.0,
            other_heating_efficiency=0.1,
            power_deposition_model="simplified",
            current_closure="bohm_limited",
            rate_table_te_min_eV=0.01,
        )

        # ------------------------------------------------------ P11-CU-VALIDITY-01
        cu_validity = {
            "cu_reduced_validity": dict(cu_reduced.validity),
            "ar_validity": dict(ar.validity),
            "cu_effective_Te_range_eV": list(cu_reduced.validity.get("electron_temperature_eV", [])),
            "cu_grid_Te_range_eV": list(
                cu_reduced.validity.get("table_grid_eV")
                or cu_reduced.validity.get("extrapolation_grid_eV")
                or []
            ),
            "published_fit_range_eV": list(cu_reduced.validity.get("published_fit_range_eV", [])),
        }
        cu_single_model, _ = _cu_case_model(ar, cu_reduced, cu_target, cu_params, closure="bohm_limited")
        cu_validity["combined_model_rates_validity_eV"] = list(
            cu_single_model.rates_validity_electron_temperature_eV or []
        )
        cu_validity_ok = bool(
            cu_validity["cu_effective_Te_range_eV"] == [1.0, 7.0]
            and cu_validity["published_fit_range_eV"] == [1.0, 7.0]
            and cu_validity["cu_grid_Te_range_eV"] == [0.05, 15.0]
            and cu_validity["combined_model_rates_validity_eV"] == [1.0, 5.0]
        )
        _write_json(TABLES / "cu_validity.json", cu_validity)
        add(
            "P11-CU-VALIDITY-01",
            "Cu reduced-network applicability corrected to published Te=1-7 eV (grid/extrapolation 0.05-15 eV kept numerical only)",
            cu_validity_ok,
            cu_validity,
            "Cu reduced manifest effective validity exactly [1.0,7.0] eV; table grid [0.05,15] eV not claimed as valid; combined Cu+Ar IRM validity is intersection [1.0,5.0] eV because Ar dataset caps at 5 eV",
            "results/phase11/tables/cu_validity.json; data_local/rates/ar_metal_cu_gudmundsson2022_reduced.manifest.json",
            validation_type="physical_data_validity",
        )
        headline["cu_validity_ok"] = cu_validity_ok

        # ------------------------------------------------------ periodic runs used by maintenance/afterglow
        model_bohm, y0_bohm = _cu_case_model(ar, cu_reduced, cu_target, cu_params, closure="bohm_limited")
        result_bohm = _run_periodic(model_bohm, y0_bohm, max_periods=40)
        model_imposed, y0_imposed = _cu_case_model(ar, cu_reduced, cu_target, cu_params, closure="imposed")
        result_imposed = _run_periodic(model_imposed, y0_imposed, max_periods=40)

        # Model-scope reduced-current case: explicit 0.15x digitized current, no floor/heating tweak.
        wf_scaled = _waveform_from_digitized(GUDE_WAVEFORM, period_s=1.0 / 560.0, current_scale=0.15)
        model_scaled = HipimsIrmModel(ar, cu_reduced, cu_target, cu_params, wf_scaled)
        y0_scaled = model_scaled.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
        result_scaled = _run_periodic(model_scaled, y0_scaled, max_periods=40)

        rows_cred = [
            _credibility_row("case1_bohm_limited_560Hz", result_bohm),
            _credibility_row("case1_imposed_560Hz", result_imposed),
            _credibility_row("case1_bohm_limited_current_scaled_0.15", result_scaled),
        ]
        _write_json(TABLES / "maintenance_credibility.json", {"rows": rows_cred})

        # ------------------------------------------------------ P11-CURRENT-MAINT-01
        cr = {row["label"]: row for row in rows_cred}
        b = cr["case1_bohm_limited_560Hz"]
        imp = cr["case1_imposed_560Hz"]
        sc = cr["case1_bohm_limited_current_scaled_0.15"]
        maint_ok = bool(
            b["status"] == "converged"
            and imp["status"] == "converged"
            and sc["status"] == "converged"
            and b["current_limited_any"] is True
            and b["peak_effective_current_A"] <= b["peak_bohm_supply_current_A"] * (1.0 + 1.0e-6)
            and b["peak_effective_current_A"] < b["peak_input_current_A"]
            and b["current_maintained_full_waveform"] is False
            and "current_supply_limited" in b["status_flags"]
            and "imposed_current_exceeds_bohm_supply_not_clipped" not in b["status_flags"]
            and imp["current_limited_any"] is False
            and abs(imp["peak_effective_current_A"] - imp["peak_input_current_A"]) <= 1.0e-9 * imp["peak_input_current_A"]
            and imp["current_maintained_full_waveform"] is False
            and "current_supply_limited" in imp["status_flags"]
            and "imposed_current_exceeds_bohm_supply_not_clipped" in imp["status_flags"]
            and imp["min_current_maintenance_ratio_during_active_current"] < 1.0
            and "current_supply_limited_main_current_phase" in imp["status_flags"]
            and sc["current_maintained_full_waveform"] is True
            and sc["current_maintained_during_main_current_phase"] is True
            and sc["credible_for_main_current_phase_analysis"] is True
            and sc["credible_for_full_period_analysis"] is False
        )
        _write_csv(
            TABLES / "maintenance_imposed_vs_bohm.csv",
            pd.DataFrame([{k: v for k, v in row.items() if k not in ("status_flags", "afterglow", "rates_validity_electron_temperature_eV")} for row in rows_cred]),
        )
        add(
            "P11-CURRENT-MAINT-01",
            "Discharge maintenance judgment: supply ratio criterion across imposed vs bohm_limited and main-current phase",
            maint_ok,
            {
                "case1_bohm_limited": {k: b.get(k) for k in ("peak_input_current_A", "peak_bohm_supply_current_A", "peak_effective_current_A", "current_limited_any", "min_current_maintenance_ratio_during_active_current", "current_maintained_full_waveform", "current_maintained_during_main_current_phase", "status_flags")},
                "case1_imposed": {k: imp.get(k) for k in ("peak_input_current_A", "peak_bohm_supply_current_A", "peak_effective_current_A", "current_limited_any", "min_current_maintenance_ratio_during_active_current", "current_maintained_full_waveform", "current_maintained_during_main_current_phase", "status_flags")},
                "scaled_0p15": {k: sc.get(k) for k in ("peak_input_current_A", "peak_bohm_supply_current_A", "peak_effective_current_A", "min_current_maintenance_ratio_during_main_current_phase", "mean_current_maintenance_ratio_during_main_current_phase", "within_rates_validity_fraction_main_current_phase", "current_maintained_during_main_current_phase", "credible_for_main_current_phase_analysis", "credible_for_full_period_analysis", "physical_validity_status", "status_flags")},
                "all_rows": rows_cred,
            },
            "Maintenance is judged from min(I_Bohm_supply/I_input) regardless of clipping: imposed starved Case I is flagged current_supply_limited + imposed_current_exceeds_bohm_supply_not_clipped; bohm_limited clips effective current to supply and still flags supply-limited; scaled 0.15 case is main-phase maintained/credible while full-period remains not credible due afterglow extrapolation",
            "results/phase11/tables/maintenance_imposed_vs_bohm.csv; maintenance_credibility.json",
            validation_type="numerical_and_physics_consistency",
        )
        headline["current_maintenance_judgment_ok"] = maint_ok

        # ------------------------------------------------------ P11-SEE-SAMPLING-01
        spec = importlib.util.spec_from_file_location("phase10_validation_local", SCRIPTS / "run_phase10_validation.py")
        p10 = importlib.util.module_from_spec(spec)
        assert spec.loader is not None
        spec.loader.exec_module(p10)
        see_model, _ = _cu_case_model(ar, cu_reduced, cu_target, cu_params, closure="bohm_limited")
        see_y0 = see_model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
        p10_payload = _waveform_from_digitized(GUDE_WAVEFORM, period_s=200.0e-6)
        see_wf = HipimsWaveform(
            time_s=p10_payload.time_s,
            voltage_V=p10_payload.voltage_V,
            current_A=p10_payload.current_A,
            metadata={"kind": "see_sampling_check"},
        )
        see_model = HipimsIrmModel(ar, cu_reduced, cu_target, replace(cu_params, current_closure="bohm_limited"), see_wf)
        see_y0 = see_model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
        metrics_see = p10._single_pulse_metrics(
            see_model, see_y0, window_s=200.0e-6, sample_times_s=(40.0e-6,)
        )
        times_see = np.linspace(0.0, 200.0e-6, 201)
        times_see = np.unique(np.concatenate([times_see, [40.0e-6]]))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            states_see, _cum, _nfev, _msg, _dense = p10._integrate_one_period(
                see_model, see_y0, rtol=1.0e-6, t_eval=times_see, method="BDF"
            )
        ne_see = states_see[:, 1] + states_see[:, 3]
        mf_see = states_see[:, 3] / ne_see
        aligned_peak = max(
            see_model.electrical_terms(
                *see_model.waveform.sample(float(times_see[i])),
                metal_ion_fraction=float(mf_see[i]),
            )["secondary_electron_yield"]
            for i in range(0, times_see.size, 10)
        )
        target_idx = int(np.argmin(np.abs(times_see - 40.0e-6)))
        sample_see = metrics_see["same_time_samples"][0]
        see_ok = bool(
            abs(sample_see["actual_time_s"] - 40.0e-6) <= 1.0e-15
            and abs(sample_see["actual_time_s"] - float(times_see[target_idx])) <= 1.0e-15
            and abs(sample_see["metal_ion_fraction"] - float(mf_see[target_idx])) <= 1.0e-12
            and abs(metrics_see["peak_effective_secondary_electron_yield"] - aligned_peak) <= 1.0e-12
        )
        see_payload = {
            "same_time_sample_returned": sample_see,
            "independent_aligned_metal_fraction_at_40us": float(mf_see[target_idx]),
            "phase10_peak_effective_secondary_electron_yield": metrics_see["peak_effective_secondary_electron_yield"],
            "independent_aligned_peak_effective_secondary_electron_yield": float(aligned_peak),
            "bug_was": "old loop enumerated times[::10] and indexed metal_fraction[i] with i=0..20 instead of the sampled grid index",
            "fix": "range(0, times.size, 10) indexes the same time/metal-fraction sample; verified by independent integration",
            "ok": see_ok,
        }
        _write_json(TABLES / "see_sampling_check.json", see_payload)
        add(
            "P11-SEE-SAMPLING-01",
            "SEE diagnostic sampling time/metal-ion-fraction alignment fix",
            see_ok,
            see_payload,
            "Phase10 _single_pulse_metrics returns same-time 40 us metal fraction equal to independent aligned trajectory and peak SEE equals independently aligned range(0,n,10) evaluation",
            "results/phase11/tables/see_sampling_check.json",
            validation_type="numerical_diagnostic_alignment",
        )
        headline["see_sampling_ok"] = see_ok

        # ------------------------------------------------------ P11-AFTERGLOW-01
        afterglow_rows = [
            _afterglow_row("case1_bohm_limited_560Hz", result_bohm),
            _afterglow_row("case1_imposed_560Hz", result_imposed),
            _afterglow_row("case1_bohm_limited_current_scaled_0.15", result_scaled),
        ]
        af = afterglow_rows[0]
        af_sc = afterglow_rows[2]
        afterglow_ok = bool(
            b["status"] == "converged"
            and sc["status"] == "converged"
            and b["peak_bohm_supply_current_A"] < b["peak_input_current_A"]
            and b["current_supply_deficit_fraction_during_active_current"] > 0.0
            and b["within_rates_validity_afterglow"] is False
            and b["credible_for_full_period_analysis"] is False
            and b["credible_for_main_current_phase_analysis"] is False
            and b["physical_validity_status"] == "current_supply_limited"
            and b["device_validation_eligible"] is False
            and math.isfinite(af["afterglow_time_s"]) and af["afterglow_time_fraction"] > 0.95
            and af["afterglow_electron_loss_fraction"] > 0.0
            and af["afterglow_wall_loss_fraction_of_electron_loss"] > 0.99
            and af["afterglow_net_electron_loss_fraction_of_pulse_end_count"] > 0.0
            and sc["within_rates_validity_main_current_phase"] is True
            and sc["within_rates_validity_fraction_main_current_phase"] == 1.0
            and sc["current_maintained_during_main_current_phase"] is True
            and sc["credible_for_main_current_phase_analysis"] is True
            and sc["credible_for_full_period_analysis"] is False
            and sc["within_rates_validity_afterglow"] is False
        )
        _write_csv(
            TABLES / "afterglow_cases.csv",
            pd.DataFrame(afterglow_rows),
        )
        # compact quantitative explanation
        explanation = {
            "case1_actual_literature_current": {
                "peak_input_current_A": b.get("peak_input_current_A"),
                "peak_bohm_supply_current_A": b.get("peak_bohm_supply_current_A"),
                "min_maintenance_ratio_active": b.get("min_current_maintenance_ratio_during_active_current"),
                "deficit_fraction_active": b.get("current_supply_deficit_fraction_during_active_current"),
                "status_flags": b.get("status_flags"),
                "afterglow_time_fraction": af.get("afterglow_time_fraction"),
                "pulse_end_Te_eV": af.get("afterglow_pulse_end_Te_ir_eV"),
                "afterglow_min_Te_eV": af.get("afterglow_min_Te_ir_eV"),
                "afterglow_rate_valid_fraction": af.get("within_rates_validity_fraction_afterglow"),
                "residual_Te_eV": af.get("afterglow_residual_Te_ir_eV"),
                "ne_retention_fraction": af.get("afterglow_ne_retention_fraction"),
                "electron_loss_fraction": af.get("afterglow_electron_loss_fraction"),
                "wall_loss_fraction_of_electron_loss": af.get("afterglow_wall_loss_fraction_of_electron_loss"),
                "target_loss_fraction_of_electron_loss": af.get("afterglow_target_loss_fraction_of_electron_loss"),
                "integrated_ionization_source_m3": af.get("afterglow_integrated_ionization_source_m3"),
                "integrated_electron_loss_m3": af.get("afterglow_integrated_electron_loss_m3"),
                "ionization_source_to_electron_loss_ratio": (
                    float(af.get("afterglow_integrated_ionization_source_m3", 0.0))
                    / float(af.get("afterglow_integrated_electron_loss_m3", 1.0))
                ),
                "net_loss_fraction_of_pulse_end_count": af.get("afterglow_net_electron_loss_fraction_of_pulse_end_count"),
                "reignition_time_to_Te_1eV_s": af.get("afterglow_reignition_time_to_Te_1eV_s"),
                "interpretation": (
                    "At the digitized Case I current the Bohm supply is far below imposed demand, so the periodic "
                    "solution is current-starved and not a maintained discharge. The 1.75 ms off-time is 97.8% of "
                    "the 560 Hz period; electron temperature falls below the Cu reduced-network lower validity bound "
                    "(1 eV) and residual density decays mainly by wall loss while ionization source is far smaller "
                    "than loss. Re-ignition each period must rebuild density/Te from this low-Te residual state."
                ),
            },
            "scaled_0p15_model_scope": {
                "peak_input_current_A": sc.get("peak_input_current_A"),
                "peak_bohm_supply_current_A": sc.get("peak_bohm_supply_current_A"),
                "min_maintenance_ratio_main": sc.get("min_current_maintenance_ratio_during_main_current_phase"),
                "mean_maintenance_ratio_main": sc.get("mean_current_maintenance_ratio_during_main_current_phase"),
                "main_valid_fraction": sc.get("within_rates_validity_fraction_main_current_phase"),
                "status_flags": sc.get("status_flags"),
                "credible_for_main_current_phase_analysis": sc.get("credible_for_main_current_phase_analysis"),
                "credible_for_full_period_analysis": sc.get("credible_for_full_period_analysis"),
                "afterglow_min_Te_eV": af_sc.get("afterglow_min_Te_ir_eV"),
                "afterglow_rate_valid_fraction": af_sc.get("within_rates_validity_fraction_afterglow"),
                "residual_Te_eV": af_sc.get("afterglow_residual_Te_ir_eV"),
                "interpretation": (
                    "Explicitly scaling only the digitized waveform current by 0.15 gives a numerically converged "
                    "periodic solution whose main-current phase (input current >=25% peak) is 100% inside both "
                    "dataset validity windows and has Bohm supply >= input current. It is a model-scope credibility "
                    "case, not a literature condition; the long afterglow still falls below Cu Te=1 eV, so full-period "
                    "rate validity remains false and no floor/heating parameter was adjusted."
                ),
            },
        }
        _write_json(
            TABLES / "afterglow_credibility.json",
            {"rows": afterglow_rows, "quantitative_explanation": explanation},
        )
        add(
            "P11-AFTERGLOW-01",
            "Afterglow electron loss, residual plasma, re-ignition and quantitative non-maintenance explanation (560 Hz Case I + 0.15x model-scope)",
            afterglow_ok,
            {
                "rows": [{k: v for k, v in row.items() if k not in ("afterglow",)} for row in afterglow_rows],
                "quantitative_explanation": explanation,
            },
            "Both periodic cases converge without altering density floor or heating coefficient; Case I starved state flagged current-limited and outside Cu validity in afterglow; scaled 0.15 main phase 100% rate-valid/maintained/credible while full period remains false; afterglow metrics finite and wall/electron-loss balance recorded",
            "results/phase11/tables/afterglow_cases.csv; afterglow_credibility.json",
            validation_type="afterglow_and_discharge_maintenance_physics",
        )
        headline["afterglow_ok"] = afterglow_ok
        headline["scaled_0p15_main_credible"] = sc.get("credible_for_main_current_phase_analysis")
        headline["case1_periodic_converged"] = result_bohm["converged"]
        headline["case1_current_maintained"] = b.get("current_maintained_full_waveform")

        # ------------------------------------------------------ P11-CU-META-01 (dynamic reduced Cu metastables)
        meta_case_result = _metastable_trajectory_summary(
            gud_table,
            result_bohm["solution"],
            model_bohm,
            label="case1_bohm_limited_560Hz",
            target_time_s=40.0e-6,
        )
        meta_scaled_result = _metastable_trajectory_summary(
            gud_table,
            result_scaled["solution"],
            model_scaled,
            label="case1_bohm_limited_current_scaled_0.15",
            target_time_s=40.0e-6,
        )
        _write_csv(TABLES / "cu_metastable_case1_timeseries.csv", meta_case_result["frame"])
        _write_csv(TABLES / "cu_metastable_scaled015_timeseries.csv", meta_scaled_result["frame"])
        meta_payload = {
            "summary_case1": meta_case_result["summary"],
            "summary_scaled_0p15": meta_scaled_result["summary"],
            "scope": (
                "Offline one-way dynamic Cu(2D5,2D3,2P) periodic ODE using local Gudmundsson 2022 Table 1 fits "
                "driven by IRM dense Te/ne/ground-Cu trajectory; ground Cu fixed and Cu+ sink; not a back-coupled "
                "10-state IRM state; elastic loss absent; afterglow samples outside Cu Te validity [1,7] eV flagged."
            ),
        }
        _write_json(TABLES / "cu_metastable_dynamic_summary.json", meta_payload)
        meta_ok = bool(
            meta_case_result["summary"]["converged"]
            and meta_scaled_result["summary"]["converged"]
            and meta_case_result["summary"]["two_way_coupling_to_irm"] is False
            and meta_scaled_result["summary"]["elastic_channel_included"] is False
            and meta_case_result["summary"]["peak_metastable_total_over_ground"] is not None
            and meta_scaled_result["summary"]["peak_metastable_total_over_ground"] is not None
            and math.isfinite(meta_case_result["summary"]["target_energy_loss_per_ionization_eV"])
            and math.isfinite(meta_scaled_result["summary"]["target_energy_loss_per_ionization_eV"])
            and meta_case_result["summary"]["fraction_time_Te_within_Cu_validity_1_7_eV"] < 1.0
        )
        add(
            "P11-CU-META-01",
            "Dynamic periodic reduced Cu(2D5,2D3,2P) metastable coupling along converged IRM trajectory",
            meta_ok,
            meta_payload,
            "Periodic reduced-level ODE converges from Table 1 fits on both converged trajectories; returns finite dynamic metastable ratios and energy-loss-per-ionization; explicitly one-way/offline, no elastic channel, with Te-validity fraction warning (afterglow below 1 eV)",
            "results/phase11/tables/cu_metastable_dynamic_summary.json; cu_metastable_case1_timeseries.csv; cu_metastable_scaled015_timeseries.csv",
            validation_type="collision_network_dynamic_coupling",
        )
        headline["cu_metastable_dynamic_ok"] = meta_ok

        # ------------------------------------------------------ P11-COLLISION-AUDIT-01
        audit_cu = build_collision_network_audit(
            ar_dataset=ar,
            metal_dataset=cu_reduced,
            target_element="Cu",
            cu_network_table=gud_table,
        )
        audit_al = build_collision_network_audit(
            ar_dataset=ar,
            metal_dataset=al_metal,
            target_element="Al",
            cu_network_table=None,
        )
        _write_json(TABLES / "collision_network_audit_cu.json", audit_cu)
        _write_json(TABLES / "collision_network_audit_al.json", audit_al)
        audit_rows = []
        for element, audit in (("Cu", audit_cu), ("Al", audit_al)):
            for entry in audit["included_channels"] + audit["offline_diagnostic_channels"] + audit["missing_or_blocked_channels"]:
                audit_rows.append({"target": element, **entry})
        _write_csv(TABLES / "collision_network_audit.csv", pd.DataFrame(audit_rows))
        cu_missing_text = " ".join(entry["process"] for entry in audit_cu["missing_or_blocked_channels"])
        al_missing_text = " ".join(entry["process"] for entry in audit_al["missing_or_blocked_channels"])
        audit_ok = bool(
            any("Ar electron elastic" in entry["process"] and entry["status"] == "included_in_10_state_irm" for entry in audit_cu["included_channels"])
            and any("Cu resolved metastable" in entry["process"] for entry in audit_cu["offline_diagnostic_channels"])
            and "Cu electron elastic" in cu_missing_text
            and "Cu heavy-particle" in cu_missing_text
            and "Ar* quenching" in cu_missing_text
            and any("Al electron elastic" in entry["process"] for entry in audit_al["missing_or_blocked_channels"])
            and "Al Ar+ charge transfer" in al_missing_text
            and any("Ar* quenching" in entry["process"] for entry in audit_al["missing_or_blocked_channels"])
            and audit_cu["all_missing_explicit"] is True
            and audit_al["no_fabricated_rates"] is True
        )
        add(
            "P11-COLLISION-AUDIT-01",
            "Collision-network coverage audit: Ar elastic in IRM, Cu metastables offline, explicit Cu/Al elastic/charge-exchange and Ar* quenching gaps",
            audit_ok,
            {"cu": audit_cu, "al": audit_al},
            "Audit confirms Ar electron elastic is in 10-state IRM; Cu metastable/stepwise and heavy-particle channels are offline reduced-network diagnostics only; Cu elastic, Cu IRM heavy coupling, Al elastic/charge-exchange/metastables and Ar* quenching remain explicitly blocked/missing with no fabricated rates",
            "results/phase11/tables/collision_network_audit_cu.json; collision_network_audit_al.json; collision_network_audit.csv",
            validation_type="collision_network_data_audit",
        )
        headline["collision_audit_ok"] = audit_ok

        # ------------------------------------------------------ P11-LIT-STRICT-* (v0.4 same-time strict protocol)
        al_geom = al_case["geometry_from_paper"]
        al_params = IrmParameters(
            volume_ir_m3=float(al_geom["volume_ir_m3"]),
            volume_bulk_m3=float(al_geom["bulk_volume_m3_assumption"]),
            target_area_m2=float(al_geom["target_area_m2"]),
            effective_wall_loss_area_bulk_m2=float(al_geom["effective_wall_loss_area_bulk_m2_assumption"]),
            gas_pressure_Pa=0.5,
            gas_temperature_K=300.0,
            gas_exchange_frequency_per_s=1000.0,
            metal_loss_frequency_per_s=200.0,
            edge_to_center_ratio=0.5,
            target_edge_to_center_ratio=1.0,
            other_heating_efficiency=0.1,
            power_deposition_model="simplified",
            current_closure="bohm_limited",
            rate_table_te_min_eV=0.05,
        )
        al_wave = _waveform_from_digitized(RAADU_WAVEFORM, period_s=250.0e-6)
        al_model = HipimsIrmModel(ar, al_metal, al_target, al_params, al_wave)
        al_y0 = al_model.initial_state_guess(electron_density_m3=1.0e16, electron_temperature_eV=1.0)
        al_pulse = _single_pulse_at_time(
            al_model,
            al_y0,
            window_s=250.0e-6,
            target_time_s=float(al_case["same_time_targets"]["comparison_time_us"]) * 1.0e-6,
        )
        al_score = _score_same_time(al_case, al_pulse["sample"], bench_v4["comparison_protocol"])
        _write_csv(
            TABLES / "literature_same_time_al.csv",
            pd.DataFrame(
                [
                    {
                        "case_id": al_case["case_id"],
                        "time_s": al_score["actual_time_s"],
                        "Te_eV": al_score["observables"]["electron_temperature_eV"]["model_value"],
                        "Te_window": al_score["observables"]["electron_temperature_eV"]["acceptance_window"],
                        "ne_m3": al_score["observables"]["electron_density_m3"]["model_value"],
                        "ne_window": al_score["observables"]["electron_density_m3"]["acceptance_window"],
                        "metal_fraction": al_score["observables"]["metal_ion_fraction"]["model_value"],
                        "metal_window": al_score["observables"]["metal_ion_fraction"]["acceptance_window"],
                        "depletion": al_score["observables"]["argon_depletion_fraction"]["model_value"],
                        "depletion_window": al_score["observables"]["argon_depletion_fraction"]["acceptance_window"],
                        "failed_observables": ";".join(al_score["failed_observables"]),
                        "literature_status": al_score["literature_status"],
                        "completion_alone_pass": al_score["completion_alone_pass"],
                    }
                ]
            ),
        )

        cu_single_model = HipimsIrmModel(
            ar,
            cu_reduced,
            cu_target,
            replace(cu_params, current_closure="bohm_limited"),
            _waveform_from_digitized(GUDE_WAVEFORM, period_s=200.0e-6),
        )
        cu_single_y0 = cu_single_model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
        cu_pulse = _single_pulse_at_time(
            cu_single_model,
            cu_single_y0,
            window_s=200.0e-6,
            target_time_s=float(cu_case["same_time_targets"]["comparison_time_us"]) * 1.0e-6,
        )
        cu_pulse_score = _score_same_time(cu_case, cu_pulse["sample"], bench_v4["comparison_protocol"])
        cu_periodic_score = None
        if result_bohm["converged"]:
            cu_periodic_sample = _same_time_periodic(
                result_bohm["solution"],
                model_bohm,
                float(cu_case["same_time_targets"]["comparison_time_us"]) * 1.0e-6,
            )
            cu_periodic_score = _score_same_time(cu_case, cu_periodic_sample, bench_v4["comparison_protocol"])
        _write_csv(
            TABLES / "literature_same_time_cu.csv",
            pd.DataFrame(
                [
                    {
                        "variant": "single_pulse_bohm_limited",
                        "time_s": cu_pulse_score["actual_time_s"],
                        "Te_eV": cu_pulse_score["observables"]["electron_temperature_eV"]["model_value"],
                        "ne_m3": cu_pulse_score["observables"]["electron_density_m3"]["model_value"],
                        "metal_fraction": cu_pulse_score["observables"]["metal_ion_fraction"]["model_value"],
                        "depletion": cu_pulse_score["observables"]["argon_depletion_fraction"]["model_value"],
                        "failed_observables": ";".join(cu_pulse_score["failed_observables"]),
                        "literature_status": cu_pulse_score["literature_status"],
                        "completion_alone_pass": cu_pulse_score["completion_alone_pass"],
                    },
                    {
                        "variant": "periodic_560Hz_bohm_limited",
                        "time_s": None if cu_periodic_score is None else cu_periodic_score["actual_time_s"],
                        "Te_eV": None if cu_periodic_score is None else cu_periodic_score["observables"]["electron_temperature_eV"]["model_value"],
                        "ne_m3": None if cu_periodic_score is None else cu_periodic_score["observables"]["electron_density_m3"]["model_value"],
                        "metal_fraction": None if cu_periodic_score is None else cu_periodic_score["observables"]["metal_ion_fraction"]["model_value"],
                        "depletion": None if cu_periodic_score is None else cu_periodic_score["observables"]["argon_depletion_fraction"]["model_value"],
                        "failed_observables": "" if cu_periodic_score is None else ";".join(cu_periodic_score["failed_observables"]),
                        "literature_status": "NOT_RUN" if cu_periodic_score is None else cu_periodic_score["literature_status"],
                        "completion_alone_pass": False,
                    },
                ]
            ),
        )
        strict_payload = {
            "manifest": "ar_al_cu_literature_hipims_benchmarks_v0.4.json",
            "protocol": bench_v4["comparison_protocol"],
            "al_raadu2011": al_score,
            "cu_gudmundsson2022_single_pulse": cu_pulse_score,
            "cu_gudmundsson2022_periodic": cu_periodic_score,
            "completion_alone_pass": False,
        }
        _write_json(TABLES / "literature_same_time_comparison.json", strict_payload)
        # Synthetic protocol-integrity cases prove completion alone cannot pass.
        fake_full_match = _score_same_time(
            al_case,
            {
                "time_s": 50.0e-6,
                "electron_temperature_eV": 5.5,
                "electron_density_m3": 2.1e19,
                "metal_ion_fraction": 0.19,
                "argon_depletion_fraction": 0.965,
            },
            bench_v4["comparison_protocol"],
        )
        fake_mismatch = _score_same_time(
            al_case,
            {
                "time_s": 50.0e-6,
                "electron_temperature_eV": 5.5,
                "electron_density_m3": 1.0e19,
                "metal_ion_fraction": 0.19,
                "argon_depletion_fraction": 0.965,
            },
            bench_v4["comparison_protocol"],
        )
        protocol_ok = bool(
            fake_full_match["literature_status"] == "PASS"
            and fake_mismatch["literature_status"] == "NOT_MATCHED"
            and fake_mismatch["failed_observables"] == ["electron_density_m3"]
            and fake_mismatch["completion_alone_pass"] is False
            and all(score["completion_alone_pass"] is False for score in (al_score, cu_pulse_score, cu_periodic_score) if score is not None)
        )
        add(
            "P11-STRICT-PROTOCOL-01",
            "v0.4 strict same-time literature scoring protocol integrity (no completion-only PASS)",
            protocol_ok,
            {
                "synthetic_full_match_status": fake_full_match["literature_status"],
                "synthetic_mismatch_status": fake_mismatch["literature_status"],
                "synthetic_mismatch_failed": fake_mismatch["failed_observables"],
                "actual_statuses": {
                    "al": al_score["literature_status"],
                    "cu_single_pulse": cu_pulse_score["literature_status"],
                    "cu_periodic": None if cu_periodic_score is None else cu_periodic_score["literature_status"],
                },
                "completion_alone_pass": False,
            },
            "Scorer returns PASS only if every required observable lies in explicit window; any failed observable returns NOT_MATCHED with failed list and completion_alone_pass=False",
            "results/phase11/tables/literature_same_time_comparison.json",
            validation_type="literature_comparison_protocol",
        )
        headline["strict_protocol_ok"] = protocol_ok

        al_passed = bool(al_score["literature_status"] == "PASS")
        add(
            "P11-LIT-AL-01",
            "Al Raadu 2011 strict same-time literature comparison at 50 us (v0.4 protocol)",
            al_passed,
            {"comparison": al_score, "single_pulse": al_pulse},
            "PASS only when Te, ne, metal ion fraction and Ar depletion all lie inside explicit literature/tolerance windows at the 50 us current maximum; otherwise NOT_MATCHED",
            "results/phase11/tables/literature_same_time_al.csv; literature_same_time_comparison.json",
            validation_type="literature_condition_comparison",
            status_override=al_score["literature_status"],
        )
        headline["literature_al_status"] = al_score["literature_status"]

        cu_passed = bool(cu_pulse_score["literature_status"] == "PASS")
        add(
            "P11-LIT-CU-01",
            "Cu Gudmundsson 2022 Case I strict same-time literature comparison at 40 us (single-pulse and 560 Hz periodic, v0.4 protocol)",
            cu_passed,
            {
                "single_pulse_comparison": cu_pulse_score,
                "periodic_comparison": cu_periodic_score,
                "single_pulse": cu_pulse,
            },
            "PASS only when required same-time observables satisfy explicit windows at 40 us; both single-pulse and periodic status recorded; completion alone is never PASS",
            "results/phase11/tables/literature_same_time_cu.csv; literature_same_time_comparison.json",
            validation_type="literature_condition_comparison",
            status_override=cu_pulse_score["literature_status"],
        )
        headline["literature_cu_status"] = cu_pulse_score["literature_status"]
        headline["literature_cu_periodic_status"] = None if cu_periodic_score is None else cu_periodic_score["literature_status"]
        strict_cu_ok = bool(cu_pulse_score["literature_status"] == "PASS")
        if cu_periodic_score is not None and cu_periodic_score["literature_status"] != "PASS":
            strict_cu_ok = False
        headline["literature_cu_periodic_attempt_ok"] = strict_cu_ok

        # ------------------------------------------------------ additional export/interop with real solutions
        real_interop = {}
        for key, model_obj, result_obj in (
            ("case1_bohm_limited", model_bohm, result_bohm),
            ("scaled_0p15", model_scaled, result_scaled),
        ):
            if not result_obj["converged"]:
                real_interop[key] = {"status": "solution_failed"}
                continue
            try:
                state = hipims_periodic_to_plasma_state(model_obj, result_obj["solution"])
                req = build_arspec_cr_request(state)
                cred = state.applicability.get("discharge_credibility", {})
                real_interop[key] = {
                    "status": "ok",
                    "state_discharge_credibility": cred,
                    "state_device_validation_eligible": state.applicability.get("device_validation_eligible"),
                    "request_source_credibility_status_flags": req.get("source_provenance", {}).get("discharge_credibility", {}).get("status_flags"),
                    "request_applicability_device_validation_eligible": req.get("applicability", {}).get("device_validation_eligible"),
                    "warnings_count": len(req.get("warnings", [])),
                    "warnings": req.get("warnings", []),
                    "propagated": bool(
                        state.applicability.get("device_validation_eligible") is False
                        and req.get("source_provenance", {}).get("device_validation_eligible") is False
                        and req.get("applicability", {}).get("device_validation_eligible") is False
                        and isinstance(cred, dict)
                        and "status_flags" in cred
                        and (req.get("source_provenance", {}).get("discharge_credibility", {}).get("status_flags") == cred.get("status_flags"))
                        and any("credible" in str(w).lower() or "Discharge credibility flag" in str(w) for w in req.get("warnings", []))
                    ),
                }
            except Exception as exc:
                real_interop[key] = {"status": "error", "error": f"{type(exc).__name__}: {exc}"}
        interface_points["real_solution_interop"] = real_interop
        interop_ok = all(v.get("propagated") is True for v in real_interop.values())
        if interop_ok and not cli_ok:
            interop_ok = False
        add(
            "P11-CRED-PROP-01",
            "Credibility flags propagated through PlasmaState export and versioned ArSpec CR request for real periodic solutions",
            interop_ok,
            real_interop,
            "Real periodic solution export and ArSpec request retain discharge_credibility/status_flags and device_validation_eligible=False; warnings include discharge credibility flags; scaled 0.15 state retains main-phase credible flag while full-period remains false",
            "results/phase11/tables/interface_checks.json",
            validation_type="interoperability_credibility_propagation",
        )
        headline["credibility_propagation_ok"] = interop_ok
        interface_points["real_solution_interop_ok"] = interop_ok
        _write_json(TABLES / "interface_checks.json", interface_points)

    # ---------------------------------------------------------- summaries/report
    if not (TABLES / "interface_checks.json").exists():
        _write_json(TABLES / "interface_checks.json", interface_points)
    core_ids = {
        "P11-UI-CLI-01",
        "P11-CU-VALIDITY-01",
        "P11-CURRENT-MAINT-01",
        "P11-SEE-SAMPLING-01",
        "P11-AFTERGLOW-01",
        "P11-CU-META-01",
        "P11-COLLISION-AUDIT-01",
        "P11-STRICT-PROTOCOL-01",
        "P11-CRED-PROP-01",
    }
    core_passed = all(c["passed"] for c in checks if c["id"] in core_ids)
    literature_checks = [c for c in checks if c["id"] in {"P11-LIT-AL-01", "P11-LIT-CU-01"}]
    literature_all_pass = bool(literature_checks) and all(c["passed"] for c in literature_checks)
    all_passed = bool(checks) and all(c["passed"] for c in checks)
    if local_mode == "interface_only":
        gate = "INTERFACE_ONLY_PASS" if all_passed else "FAIL"
    else:
        gate = "PASS" if all_passed else ("PARTIAL_PASS_LITERATURE_NOT_MATCHED" if core_passed and not literature_all_pass else "FAIL")

    limitations = [
        "Full-period rate validity cannot be claimed for the Cu Case I 560 Hz periodic cycle: afterglow Te falls below the Cu reduced-network lower bound 1 eV for essentially the entire afterglow (rate-valid afterglow fraction = 0 for Case I; 0.051% for the 0.15x case) and below the combined Ar/Cu 1-5 eV window, while literature-current Bohm supply is below imposed current. Flags are propagated rather than hidden.",
        "The 0.15x current-scaled Case I periodic solution is a model-scope main-current-phase credibility case, not a literature reproduction and not a device-validated discharge; its afterglow is still outside Cu validity.",
        "Dynamic reduced Cu metastable coupling is an offline one-way ODE driven by the 10-state IRM trajectory; it is not a back-coupled metastable state in the 10-state IRM, and Cu elastic momentum transfer is still missing.",
        "Al elastic/charge-exchange/metastable-resolved processes and Ar* quenching remain missing/blocked; no rates were fabricated. Al uses lumped excitation + ground ionization only.",
        "Strict v0.4 same-time literature comparisons are NOT_MATCHED for Al and Cu; completion of a solve is never counted as PASS. The reported mismatches are retained as evidence, not tuned away by adjusting heating coefficients or density floors.",
        "Workbench validation is static source-wiring plus interface behavior; the Streamlit UI was not interactively rendered in this script.",
        "Device-level physical validation remains BLOCKED; all model-scope and literature comparisons are not experimental validation.",
    ]
    summary_payload = {
        "phase": "Phase 11",
        "date": "2027-01-01",
        "local_data_mode": local_mode,
        "gate_status": gate,
        "core_gate_passed": core_passed,
        "literature_all_pass": literature_all_pass,
        "checks": checks,
        "headline": headline,
        "validation_regimes": {
            "credibility_fixes_11_1": {
                "status": (
                    "NOT_RUN_LOCAL_DATA_ABSENT"
                    if not local_ready
                    else "PASS" if all(c["passed"] for c in checks if c["id"] in {"P11-CU-VALIDITY-01", "P11-CURRENT-MAINT-01", "P11-SEE-SAMPLING-01", "P11-STRICT-PROTOCOL-01"}) else "FAIL"
                )
            },
            "afterglow_reignition_11_2": {"status": "PASS" if any(c["id"] == "P11-AFTERGLOW-01" and c["passed"] for c in checks) else ("NOT_RUN_LOCAL_DATA_ABSENT" if not local_ready else "FAIL")},
            "collision_network_11_3": {"status": "PASS" if all(c["passed"] for c in checks if c["id"] in {"P11-CU-META-01", "P11-COLLISION-AUDIT-01"}) and any(c["id"] == "P11-CU-META-01" for c in checks) else ("NOT_RUN_LOCAL_DATA_ABSENT" if not local_ready else "FAIL")},
            "literature_benchmarks_11_4": {
                "status": "PASS" if literature_all_pass else ("NOT_RUN_LOCAL_DATA_ABSENT" if not local_ready else "NOT_MATCHED"),
                "details": {c["id"]: c["status"] for c in literature_checks},
            },
            "software_closure_11_5": {"status": "PASS" if all(c["passed"] for c in checks if c["id"] in {"P11-UI-CLI-01", "P11-CRED-PROP-01"}) and any(c["id"] == "P11-CRED-PROP-01" for c in checks) else ("INTERFACE_ONLY" if not local_ready else "FAIL")},
            "device_level_physical_validation": {"status": "BLOCKED", "performed": False},
        },
        "limitations": limitations,
        "reproduce": [
            "python scripts/ingest_local_physical_data.py",
            "python scripts/run_phase11_validation.py --require-local-data",
            "python scripts/run_phase11_validation.py --interface-only",
        ],
    }
    _write_json(OUT / "phase11_validation_summary.json", summary_payload)
    _write_csv(
        TABLES / "phase11_validation_checks.csv",
        pd.DataFrame(
            [
                {
                    "id": c["id"],
                    "status": c["status"],
                    "passed": c["passed"],
                    "validation_type": c["validation_type"],
                    "name": c["name"],
                    "threshold": c["threshold"],
                    "evidence": c["evidence"],
                }
                for c in checks
            ]
        ),
    )
    lines = [
        "# Phase 11 验证报告（HiPIMS 放电维持机制与完整周期物理闭合）",
        "",
        "日期：2027-01-01。Gate：`" + gate + "`（local mode: `" + local_mode + "`）。",
        "",
        "> 范围：Phase 11.1 可信度整改、11.2 余辉/重燃、11.3 碰撞网络补齐与审计、11.4 严格同时间文献比较、11.5 CLI/配置/Workbench/PlasmaState/ArSpec 接口闭合；器件级物理验证仍 BLOCKED。",
        "",
        "## 检查结果",
        "",
        "| ID | 状态 | 类型 | 内容 | 判据/证据 |",
        "|---|---|---|---|---|",
    ]
    for check in checks:
        lines.append(
            f"| {check['id']} | {check['status']} | {check['validation_type']} | {check['name']} | {check['threshold']} |"
        )
    lines += ["", "## 关键结论", ""]
    if headline:
        lines.append(f"- 接口检查：`interface_ok={headline.get('interface_ok')}`；可信度接口传播：`credibility_propagation_ok={headline.get('credibility_propagation_ok')}`。")
        lines.append(f"- Cu 速率有效范围修正：`{headline.get('cu_validity_ok')}`；电流维持判断：`{headline.get('current_maintenance_judgment_ok')}`；SEE 采样对齐：`{headline.get('see_sampling_ok')}`。")
        lines.append(f"- Case I 560 Hz 周期收敛：`{headline.get('case1_periodic_converged')}`；全周期电流维持：`{headline.get('case1_current_maintained')}`；0.15× 模型范围主阶段可信：`{headline.get('scaled_0p15_main_credible')}`。")
        lines.append(f"- 严格文献同时间比较：Al=`{headline.get('literature_al_status')}`，Cu single-pulse=`{headline.get('literature_cu_status')}`，Cu periodic=`{headline.get('literature_cu_periodic_status')}`。")
        lines.append(f"- 余辉/重燃：`{headline.get('afterglow_ok')}`；Cu 亚稳态离线动态耦合：`{headline.get('cu_metastable_dynamic_ok')}`；碰撞网络审计：`{headline.get('collision_audit_ok')}`。")
    if (TABLES / "afterglow_credibility.json").exists():
        af_payload = json.loads((TABLES / "afterglow_credibility.json").read_text(encoding="utf-8"))
        exp = af_payload.get("quantitative_explanation", {})
        c1 = exp.get("case1_actual_literature_current", {})
        sc = exp.get("scaled_0p15_model_scope", {})
        lines += [
            "",
            "## 为什么周期放电不能维持（定量）",
            "",
            f"- 实际文献电流 Case I（560 Hz，数字化波形峰值 {c1.get('peak_input_current_A')} A）：Bohm 供流峰值约 {c1.get('peak_bohm_supply_current_A')} A，"
            f"活性阶段最小供流/输入比 {c1.get('min_maintenance_ratio_active')}，平均供流亏缺分数 {c1.get('deficit_fraction_active')}；"
            f"状态标记 `{c1.get('status_flags')}`。",
            f"- 余辉占周期 {c1.get('afterglow_time_fraction')}；脉冲末端 Te≈{c1.get('pulse_end_Te_eV')} eV，余辉最低 Te≈{c1.get('afterglow_min_Te_eV')} eV，"
            f"末端残留 Te≈{c1.get('residual_Te_eV')} eV；密度保留分数 {c1.get('ne_retention_fraction')}，电子损失分数 {c1.get('electron_loss_fraction')}；"
            f"壁损失占电子损失 {c1.get('wall_loss_fraction_of_electron_loss')}；余辉积分电离源/电子损失比 {c1.get('ionization_source_to_electron_loss_ratio')}（源远小于损失），"
            f"净电子损失为脉冲末端总数的 {c1.get('net_loss_fraction_of_pulse_end_count')}；余辉内模型速率有效时间比例 {c1.get('afterglow_rate_valid_fraction')}。",
            f"- 0.15× 缩放模型范围算例（显式只缩放电流，不改加热系数/密度下限）：峰值输入 {sc.get('peak_input_current_A')} A，主电流阶段最小维持比 {sc.get('min_maintenance_ratio_main')}、"
            f"平均 {sc.get('mean_maintenance_ratio_main')}，主阶段速率有效比例 {sc.get('main_valid_fraction')}，`credible_for_main_current_phase_analysis={sc.get('credible_for_main_current_phase_analysis')}`；"
            f"但全周期仍为 `{sc.get('credible_for_full_period_analysis')}`（余辉内速率有效时间比例仅 {sc.get('afterglow_rate_valid_fraction')}，几乎全部低于 Cu 1 eV 下限），不声称全周期速率有效或器件验证。",
        ]
    lines += ["", "## 局限", ""] + [f"- {item}" for item in limitations]
    (ROOT / "results" / "phase11_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"gate={gate}")
    print(f"summary: {OUT / 'phase11_validation_summary.json'}")
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
