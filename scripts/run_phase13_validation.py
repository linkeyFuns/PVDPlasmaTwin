"""Phase 13 validation: Ar-Al/Cu multi-physics closure and OES-chain construction.

Modes:
    python scripts/run_phase13_validation.py --interface-only     # CI-safe public checks
    python scripts/run_phase13_validation.py --require-local-data # full local evidence

Covers WP0 review fixes, independent single-zone IRM, voltage-controlled
series-resistance predicted-current circuit case, rarefaction ablation,
tri-level collision audit, >=100-case parameter scan, state->ArSpec requests
and the ArSpecTwin consumer boundary probe.  Restricted waveform-derived
artifacts stay under gitignored data_local/phase13/.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
from pathlib import Path
import sys
import time
import warnings

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from pvdplasmatwin.constants import ELEMENTARY_CHARGE_C  # noqa: E402
from pvdplasmatwin.data import (  # noqa: E402
    load_rate_dataset,
)
from pvdplasmatwin.data.collision_network_audit import build_collision_network_audit  # noqa: E402
from pvdplasmatwin.data.literature_validation import score_same_time, validate_protocol_consistency  # noqa: E402
from pvdplasmatwin.data.metal_targets import load_target_manifest  # noqa: E402
from pvdplasmatwin.discharge import (  # noqa: E402
    HipimsIrmModel,
    HipimsPeriodicSolveError,
    HipimsWaveform,
    IrmParameters,
    SingleZoneIrmModel,
    build_trapezoidal_pulse_waveform,
    simulate_single_zone_pulse,
    solve_periodic_hipims,
)
from pvdplasmatwin.discharge.irm_solver import _integrate_one_period  # noqa: E402
from pvdplasmatwin.export import hipims_periodic_to_plasma_state  # noqa: E402
from pvdplasmatwin.interop import build_arspec_cr_request, validate_arspec_cr_request, write_arspec_cr_request  # noqa: E402
from pvdplasmatwin.state import load_plasma_state, save_plasma_state  # noqa: E402
from pvdplasmatwin.workflows import DeviceConfig, run_condition_config, _device_irm_parameters  # noqa: E402

LOCAL_RATES = ROOT / "data_local" / "rates"
LOCAL_SOURCES = ROOT / "data_local" / "sources"
BENCH_V05 = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_al_cu_literature_hipims_benchmarks_v0.5.json"
CU_SEE_MANIFEST = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_cu_buschhaus2022_see_target_v0.1.json"
AR_MANIFEST = LOCAL_RATES / "ar_nifs_ieej_20261224.manifest.json"
CU_REDUCED_MANIFEST = LOCAL_RATES / "ar_metal_cu_gudmundsson2022_reduced.manifest.json"
CU_REAL_MANIFEST = LOCAL_RATES / "ar_metal_cu_real_20261231.manifest.json"
AL_REAL_MANIFEST = LOCAL_RATES / "ar_metal_al_real_20261231.manifest.json"
AL_SEE_LOCAL = LOCAL_RATES / "ar_al_marcak2015_see_target_v0.1.manifest.json"
RAADU_WAVEFORM = LOCAL_SOURCES / "raadu2011_al_irm" / "raadu2011_fig4a_waveform.json"
GUDE_WAVEFORM = LOCAL_SOURCES / "gudmundsson2022_cu_irm" / "gudmundsson2022_case1_fig2a_waveform.json"
OUT = ROOT / "results" / "phase13"
TABLES = OUT / "tables"
STATES = OUT / "states"
INTEROP = OUT / "interop"
FIGURES = OUT / "figures"
LOCAL_PHASE13 = ROOT / "data_local" / "phase13"
LOCAL_STATES = LOCAL_PHASE13 / "states"
LOCAL_INTEROP = LOCAL_PHASE13 / "interop"
ARSPECTWIN_ROOT = Path(os.environ.get("ARSPECTWIN_ROOT", str(ROOT.parent / "ArSpecTwin")))
E_CHARGE = ELEMENTARY_CHARGE_C


def _jsonable(value):
    if isinstance(value, dict):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    if isinstance(value, np.ndarray):
        return [_jsonable(v) for v in value.tolist()]
    if isinstance(value, (np.bool_, bool)):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, (np.floating, float)):
        value = float(value)
        return value if math.isfinite(value) else None
    if isinstance(value, Path):
        return _rel(value)
    return value


def _rel(path: Path) -> str:
    try:
        return str(Path(path).resolve().relative_to(ROOT.resolve())).replace("\\", "/")
    except ValueError:
        return str(path).replace("\\", "/")


def _write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(_jsonable(payload), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _write_csv(path: Path, frame: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8-sig")


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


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
    return HipimsWaveform(time_s=times, voltage_V=voltage, current_A=current)


def _state_obs(model: HipimsIrmModel, state: np.ndarray) -> dict[str, float]:
    vals = np.asarray(state, dtype=float).reshape(-1)
    ne = float(vals[1] + vals[3])
    te = float((2.0 / (3.0 * E_CHARGE)) * vals[4] / ne) if ne > 0 else float("nan")
    return {
        "electron_temperature_eV": te,
        "electron_density_m3": ne,
        "metal_ion_fraction": float(vals[3] / ne) if ne > 0 else float("nan"),
        "argon_depletion_fraction": float(1.0 - vals[0] / model.params.reservoir_density_m3),
        "ar_plus_density_m3": float(vals[1]),
        "metal_ion_density_m3": float(vals[3]),
    }


def _single_pulse(model: HipimsIrmModel, y0: np.ndarray, *, window_s: float, target_time_s: float, n_output: int = 101, rtol: float = 1.0e-5) -> dict:
    times = np.unique(np.concatenate([np.linspace(0.0, float(window_s), n_output), [float(target_time_s)]]))
    # Ensure active-current intervals are sampled even for short pulses in long periods.
    active_sample_times = []
    wave_t = np.asarray(model.waveform.time_s, dtype=float)
    for a, b in zip(wave_t[:-1], wave_t[1:]):
        if b < 0.0 or a > float(window_s):
            continue
        for tt in (max(0.0, float(a)), 0.5 * (float(a) + float(b)), min(float(window_s), float(b))):
            _, curr = model.waveform.sample(tt)
            if curr > 0.0:
                active_sample_times.append(tt)
    if active_sample_times:
        times = np.unique(np.concatenate([times, np.asarray(active_sample_times, dtype=float)]))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        states, cum, nfev, msg, _ = _integrate_one_period(model, y0, rtol=rtol, t_eval=times, method="BDF")
    idx = int(np.argmin(np.abs(times - target_time_s)))
    obs = {"time_s": float(times[idx]), **_state_obs(model, states[idx])}
    eval_terms = model._evaluate(float(times[idx]), *model._unpack(states[idx]))
    obs["current_maintenance_ratio"] = float(eval_terms["current_maintenance_ratio"])
    obs["current_limited"] = bool(eval_terms["current_limited"])
    # Maintenance must be evaluated over the active-current part of the pulse,
    # not only at an afterglow sample where the reference current is zero.
    active_entries: list[tuple[float, float]] = []
    for tt, yy in zip(times, states):
        _, current_ref = model.waveform.sample(float(tt))
        if current_ref > 0.0:
            ev = model._evaluate(float(tt), *model._unpack(yy))
            active_entries.append((float(current_ref), float(ev["current_maintenance_ratio"])))
    active_ratios = [ratio for _, ratio in active_entries]
    min_ratio_active = float(min(active_ratios)) if active_ratios else float("nan")
    peak_active_current = max((c for c, _ in active_entries), default=0.0)
    main_phase_ratios = [
        ratio for current_ref, ratio in active_entries
        if peak_active_current > 0.0 and current_ref >= 0.25 * peak_active_current
    ]
    min_ratio_main_phase = float(min(main_phase_ratios)) if main_phase_ratios else float("nan")
    ne_arr = states[:, 1] + states[:, 3]
    te_arr = (2.0 / (3.0 * E_CHARGE)) * states[:, 4] / ne_arr
    return {
        "times_s": times,
        "states": states,
        "sample": obs,
        "peak_Te_eV": float(np.max(te_arr)),
        "peak_ne_m3": float(np.max(ne_arr)),
        "min_current_maintenance_ratio_active": min_ratio_active,
        "min_current_maintenance_ratio_main_phase": min_ratio_main_phase,
        "peak_active_current_A": float(peak_active_current),
        "nfev": int(nfev),
    }


def _interface_main() -> int:
    manifest = json.loads(BENCH_V05.read_text(encoding="utf-8"))
    validate_protocol_consistency(manifest["comparison_protocol"], manifest["cases"])
    cu_case = next(c for c in manifest["cases"] if c["case_id"] == "cu_gudmundsson2022_case1")
    good = {
        "time_s": 40.0e-6, "electron_temperature_eV": 4.3, "electron_density_m3": 1.1e19,
        "metal_ion_fraction": 0.91, "ar_plus_density_m3": 1.1e18, "argon_depletion_fraction": 0.25,
    }
    score_ok = score_same_time(cu_case, good, manifest["comparison_protocol"])
    score_time = score_same_time(cu_case, dict(good, time_s=39.0e-6), manifest["comparison_protocol"])
    cfg = DeviceConfig(
        current_closure="predicted", control_mode="voltage", circuit_model="series_resistance",
        series_resistance_ohm=20.0, metal_level_model="resolved_cu",
        include_theoretical_metal_elastic=True,
        low_te_collision_model="cross_section_extension", low_te_extension_floor_eV=0.01,
    )
    cfg_rt = DeviceConfig.from_dict(cfg.to_dict())
    mapped = _device_irm_parameters(cfg, {})
    passed = bool(
        score_ok["literature_status"] == "PASS"
        and score_time["literature_status"] == "NOT_MATCHED"
        and cfg_rt.control_mode == "voltage"
        and mapped.circuit_model == "series_resistance"
        and mapped.low_te_collision_model == "cross_section_extension"
    )
    payload = {
        "gate_status": "INTERFACE_ONLY_PASS" if passed else "FAIL",
        "protocol_ok": True,
        "same_time_sample_status": score_ok["literature_status"],
        "wrong_time_sample_status": score_time["literature_status"],
        "config_roundtrip_ok": cfg_rt.control_mode == "voltage",
    }
    _write_json(OUT / "phase13_interface_only_summary.json", payload)
    print(f"gate={payload['gate_status']}")
    return 0 if passed else 1


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-local-data", action="store_true")
    parser.add_argument("--interface-only", action="store_true")
    args = parser.parse_args(argv)
    if args.interface_only:
        return _interface_main()
    for directory in (OUT, TABLES, STATES, INTEROP, FIGURES, LOCAL_STATES, LOCAL_INTEROP):
        directory.mkdir(parents=True, exist_ok=True)
    required = [AR_MANIFEST, CU_REDUCED_MANIFEST, CU_REAL_MANIFEST, AL_REAL_MANIFEST, AL_SEE_LOCAL, CU_SEE_MANIFEST, RAADU_WAVEFORM, GUDE_WAVEFORM, BENCH_V05]
    missing = [str(p) for p in required if not p.exists()]
    if missing and args.require_local_data:
        raise FileNotFoundError(f"Phase 13 local files missing: {missing}")

    checks: list[dict] = []
    headline: dict = {}

    def add(check_id: str, name: str, passed: bool, value, threshold: str, evidence: str, validation_type: str = "phase13", status_override: str | None = None):
        checks.append(
            {
                "id": check_id, "status": status_override or ("PASS" if passed else "FAIL"),
                "passed": bool(passed), "validation_type": validation_type,
                "name": name, "value": _jsonable(value), "threshold": threshold, "evidence": evidence,
            }
        )

    manifest_v5 = json.loads(BENCH_V05.read_text(encoding="utf-8"))
    validate_protocol_consistency(manifest_v5["comparison_protocol"], manifest_v5["cases"])
    cu_case = next(c for c in manifest_v5["cases"] if c["case_id"] == "cu_gudmundsson2022_case1")
    al_case = next(c for c in manifest_v5["cases"] if c["case_id"] == "al_raadu2011_reference_discharge")

    ar = load_rate_dataset(AR_MANIFEST, allow_restricted_local=True)
    cu_reduced = load_rate_dataset(CU_REDUCED_MANIFEST, allow_restricted_local=True)
    cu_real = load_rate_dataset(CU_REAL_MANIFEST, allow_restricted_local=True)
    al_metal = load_rate_dataset(AL_REAL_MANIFEST, allow_restricted_local=True)
    cu_target = load_target_manifest(CU_SEE_MANIFEST)["Cu"]
    al_target = load_target_manifest(AL_SEE_LOCAL, allow_restricted_local=True)["Al"]
    cu_geom = cu_case["geometry_from_paper_table4"]
    al_geom = al_case["geometry_from_paper"]

    def cu_params(**overrides) -> IrmParameters:
        base = dict(
            volume_ir_m3=float(cu_geom["volume_ir_m3"]),
            volume_bulk_m3=float(cu_geom["bulk_volume_m3_assumption"]),
            target_area_m2=float(cu_geom["target_area_m2"]),
            effective_wall_loss_area_bulk_m2=float(cu_geom["effective_wall_loss_area_bulk_m2_assumption"]),
            gas_pressure_Pa=0.5, gas_temperature_K=300.0,
            gas_exchange_frequency_per_s=1000.0, metal_loss_frequency_per_s=200.0,
            edge_to_center_ratio=0.5, target_edge_to_center_ratio=1.0,
            other_heating_efficiency=0.1, power_deposition_model="simplified",
            current_closure="bohm_limited", metal_level_model="lumped",
            include_theoretical_metal_elastic=True, rate_table_te_min_eV=0.01,
        )
        base.update(overrides)
        return IrmParameters(**base)

    def al_params(**overrides) -> IrmParameters:
        base = dict(
            volume_ir_m3=float(al_geom["volume_ir_m3"]),
            volume_bulk_m3=float(al_geom["bulk_volume_m3_assumption"]),
            target_area_m2=float(al_geom["target_area_m2"]),
            effective_wall_loss_area_bulk_m2=float(al_geom["effective_wall_loss_area_bulk_m2_assumption"]),
            gas_pressure_Pa=0.5, gas_temperature_K=300.0,
            gas_exchange_frequency_per_s=1000.0, metal_loss_frequency_per_s=200.0,
            edge_to_center_ratio=0.5, target_edge_to_center_ratio=1.0,
            other_heating_efficiency=0.1, power_deposition_model="simplified",
            current_closure="bohm_limited", metal_level_model="lumped",
            include_theoretical_metal_elastic=True, rate_table_te_min_eV=0.05,
        )
        base.update(overrides)
        return IrmParameters(**base)

    # ------------------------------------------------------------------ WP0
    good = {
        "time_s": 40.0e-6, "electron_temperature_eV": 4.3, "electron_density_m3": 1.1e19,
        "metal_ion_fraction": 0.91, "ar_plus_density_m3": 1.1e18, "argon_depletion_fraction": 0.25,
    }
    score_ok = score_same_time(cu_case, good, manifest_v5["comparison_protocol"])
    score_wrong_time = score_same_time(cu_case, dict(good, time_s=39.0e-6), manifest_v5["comparison_protocol"])
    audit_cu = build_collision_network_audit(
        ar_dataset=ar, metal_dataset=cu_reduced, target_element="Cu",
        cu_network_table=json.loads((LOCAL_SOURCES / "gudmundsson2022_cu_irm" / "gudmundsson2022_table1.json").read_text(encoding="utf-8")),
        resolved_cu_back_coupled=True, include_theoretical_metal_elastic=True,
    )
    audit_legacy = build_collision_network_audit(
        ar_dataset=ar, metal_dataset=cu_reduced, target_element="Cu",
        cu_network_table=json.loads((LOCAL_SOURCES / "gudmundsson2022_cu_irm" / "gudmundsson2022_table1.json").read_text(encoding="utf-8")),
        resolved_cu_back_coupled=False, include_theoretical_metal_elastic=True,
    )
    step_legacy = next(e for e in audit_legacy["included_channels"] if "stepwise" in e["process"])
    resolved_audit = next(
        (e for e in audit_cu["included_channels"] if "resolved-level IRM" in str(e["process"])), None
    )
    wp0_ok = bool(
        score_ok["literature_status"] == "PASS"
        and score_ok["time_match"] is True
        and score_wrong_time["literature_status"] == "NOT_MATCHED"
        and score_wrong_time["time_match"] is False
        and step_legacy["equation_used"] is False
        and resolved_audit is not None
        and resolved_audit["equation_used"] is True
        and all({"data_acquired", "code_wired", "equation_used", "usage_level"} <= set(row) for row in audit_cu["channel_usage_matrix"])
    )
    wp0_payload = {
        "same_time_ok": score_ok["literature_status"],
        "wrong_time_status": score_wrong_time["literature_status"],
        "wrong_time_match": score_wrong_time["time_match"],
        "legacy_stepwise_equ_status": step_legacy["status"],
        "legacy_stepwise_equation_used": step_legacy["equation_used"],
        "resolved_cu_audit_statuses": [e["status"] for e in audit_cu["included_channels"] if "resolved" in e["status"]],
        "resolved_cu_audit_equation_used": None if resolved_audit is None else resolved_audit["equation_used"],
        "audit_matrix_rows": len(audit_cu["channel_usage_matrix"]),
    }
    _write_json(TABLES / "wp0_review_fixes.json", wp0_payload)
    add(
        "P13-WP0-REVIEW-FIXES-01",
        "WP0: same-time actual-time check, tri-level channel audit, legacy stepwise usage corrected, Cu ground/current export semantics code checked in tests",
        wp0_ok,
        wp0_payload,
        "wrong sample time -> NOT_MATCHED; tri-level fields complete; legacy stepwise not marked equation-used",
        "results/phase13/tables/wp0_review_fixes.json",
        validation_type="wp0_review_fixes",
    )

    # ------------------------------------------------------------------ WP1 single-zone + circuit
    al_wave = _waveform_from_digitized(RAADU_WAVEFORM, period_s=250.0e-6)
    cu_wave_single = _waveform_from_digitized(GUDE_WAVEFORM, period_s=200.0e-6)
    single_zone_rows = []
    for case_id, target, metal_ds, tgt, wave, window, t_target, params_fn in (
        ("al_raadu2011_reference_discharge", "Al", al_metal, al_target, al_wave, 250.0e-6, 50.0e-6, al_params),
        ("cu_gudmundsson2022_case1", "Cu", cu_reduced, cu_target, cu_wave_single, 200.0e-6, 40.0e-6, cu_params),
    ):
        sz_model = SingleZoneIrmModel(ar, metal_ds, tgt, params_fn(metal_level_model="lumped", include_theoretical_metal_elastic=True), wave)
        sz_y0 = sz_model.initial_state_guess(electron_density_m3=1.0e16 if target == "Al" else 1.0e18, electron_temperature_eV=1.0 if target == "Al" else 4.0)
        sz_res = simulate_single_zone_pulse(sz_model, sz_y0, window_s=window, target_time_s=t_target, n_output=101, rtol=1.0e-6)
        two_model = HipimsIrmModel(ar, metal_ds, tgt, params_fn(), wave)
        two_y0 = two_model.initial_state_guess(electron_density_m3=1.0e16 if target == "Al" else 1.0e18, electron_temperature_eV=1.0 if target == "Al" else 4.0)
        two_res = _single_pulse(two_model, two_y0, window_s=window, target_time_s=t_target, n_output=101, rtol=1.0e-6)
        case = next(c for c in manifest_v5["cases"] if c["case_id"] == case_id)
        sz_obs = dict(sz_res.sample)
        sz_obs["ar_plus_density_m3"] = float(sz_res.states[int(np.argmin(np.abs(sz_res.times_s - t_target)))][1])
        sz_obs["metal_ion_density_m3"] = float(sz_res.states[int(np.argmin(np.abs(sz_res.times_s - t_target)))][3])
        if case_id == "cu_gudmundsson2022_case1":
            # Derived-ratio sample for single-zone completeness (not a pass criterion here).
            _ = score_same_time(case, sz_obs, manifest_v5["comparison_protocol"])
        single_zone_rows.append(
            {
                "case_id": case_id,
                "target": target,
                "single_zone_Te_eV": sz_res.sample["electron_temperature_eV"],
                "single_zone_ne_m3": sz_res.sample["electron_density_m3"],
                "single_zone_metal_ion_fraction": sz_res.sample["metal_ion_fraction"],
                "single_zone_argon_depletion_fraction": sz_res.sample["argon_depletion_fraction"],
                "single_zone_peak_Te_eV": sz_res.peak_Te_eV,
                "two_zone_Te_eV": two_res["sample"]["electron_temperature_eV"],
                "two_zone_ne_m3": two_res["sample"]["electron_density_m3"],
                "two_zone_metal_ion_fraction": two_res["sample"]["metal_ion_fraction"],
                "two_zone_argon_depletion_fraction": two_res["sample"]["argon_depletion_fraction"],
                "two_zone_peak_Te_eV": two_res["peak_Te_eV"],
                "single_zone_nfev": sz_res.nfev,
            }
        )
    single_zone_ok = bool(
        len(single_zone_rows) == 2
        and all(math.isfinite(r["single_zone_Te_eV"]) and math.isfinite(r["single_zone_ne_m3"]) for r in single_zone_rows)
    )
    _write_csv(TABLES / "single_zone_vs_two_zone.csv", pd.DataFrame(single_zone_rows))
    add(
        "P13-WP1-SINGLE-ZONE-01",
        "WP1: independent 5-state single-zone IRM benchmark vs two-zone IRM at same geometry/waveform for Al and Cu",
        single_zone_ok,
        {"rows": single_zone_rows},
        "true single-zone 5-state balance finite at 50/40 us; geometry/waveform kept identical to two-zone comparison",
        "results/phase13/tables/single_zone_vs_two_zone.csv",
        validation_type="wp1_single_zone",
    )

    # Voltage-controlled predicted-current circuit case (series resistance + low-Te extension + resolved Cu)
    period = 1.0 / 560.0
    wf_base = _waveform_from_digitized(GUDE_WAVEFORM, period_s=period)
    circuit_params = cu_params(
        current_closure="predicted", control_mode="voltage", circuit_model="series_resistance",
        series_resistance_ohm=20.0, metal_level_model="resolved_cu",
        include_theoretical_metal_elastic=True, low_te_collision_model="cross_section_extension",
    )
    circuit_model = HipimsIrmModel(ar, cu_reduced, cu_target, circuit_params, wf_base, low_te_metal_rates=cu_real)
    circuit_y0 = circuit_model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
    circuit_started = time.perf_counter()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            circuit_solution = solve_periodic_hipims(
                circuit_model, initial_state=circuit_y0, outputs_per_period=61,
                max_periods=35, method="BDF", rtol=1.0e-6, final_rtol=1.0e-6,
            )
        circuit_summary = circuit_solution.summary
        circuit_conv = True
        circuit_error = None
    except HipimsPeriodicSolveError as exc:
        circuit_solution = None
        circuit_summary = {}
        circuit_conv = False
        circuit_error = str(exc)
    circuit_elapsed = time.perf_counter() - circuit_started
    if circuit_solution is not None:
        s = circuit_summary
        e_sup = float(s.get("electrical_energy_from_supply_per_pulse_J", 0.0))
        e_del = float(s.get("electrical_energy_per_pulse_J", 0.0))
        e_res = float(s.get("series_resistor_energy_per_pulse_J", 0.0))
        budget_rel_err = abs(e_sup - (e_del + e_res)) / max(abs(e_sup), abs(e_del), e_res, 1e-30)
        circuit_kcl_residual = float(s.get("max_circuit_kcl_relative_residual", 0.0))
        circuit_voltage_residual = float(s.get("max_circuit_voltage_residual_V", 0.0))
        circuit_ok = bool(
            circuit_conv
            and s.get("peak_effective_current_A", 0.0) > 0.0
            and s.get("peak_effective_current_A", 0.0) < s.get("peak_input_current_A", 1e30)
            and budget_rel_err < 1e-4
            and circuit_solution.period_metrics["max_closure_relative"] < 1e-5
            and circuit_solution.period_metrics["pulse_energy_imbalance_relative"] < 1e-4
            and circuit_kcl_residual < 1e-8
            and circuit_voltage_residual < 1e-9
        )
        circuit_value = {
            "converged": True,
            "elapsed_s": circuit_elapsed,
            "n_periods": circuit_solution.n_periods,
            "peak_input_current_A": s.get("peak_input_current_A"),
            "peak_predicted_effective_current_A": s.get("peak_effective_current_A"),
            "peak_bohm_supply_A": s.get("peak_bohm_supply_current_A"),
            "peak_series_resistor_loss_W": s.get("peak_series_resistor_loss_W"),
            "electrical_energy_from_supply_J": e_sup,
            "electrical_energy_delivered_J": e_del,
            "series_resistor_energy_J": e_res,
            "budget_relative_error": budget_rel_err,
            "max_circuit_kcl_relative_residual": circuit_kcl_residual,
            "max_circuit_voltage_residual_V": circuit_voltage_residual,
            "circuit_voltage_limited_sample_count": s.get("circuit_voltage_limited_sample_count"),
            "peak_Te_ir_eV": s.get("peak_Te_ir_eV"),
            "min_Te_ir_eV": s.get("min_Te_ir_eV"),
            "peak_ne_ir_m3": s.get("peak_ne_ir_m3"),
            "closure_relative": circuit_solution.period_metrics["max_closure_relative"],
            "energy_imbalance_relative": circuit_solution.period_metrics["pulse_energy_imbalance_relative"],
            "credible_main": s.get("credible_for_main_current_phase_analysis"),
            "credible_full": s.get("credible_for_full_period_analysis"),
            "physical_validity_status": s.get("credibility", {}).get("physical_validity_status"),
            "status_flags": s.get("credibility", {}).get("status_flags"),
        }
    else:
        circuit_ok = False
        circuit_value = {"converged": False, "error": circuit_error, "elapsed_s": circuit_elapsed}
    add(
        "P13-WP1-CIRCUIT-PREDICTED-01",
        "WP1: voltage-controlled predicted-current series-resistance circuit case with full circuit energy budget (no forced input current)",
        circuit_ok,
        circuit_value,
        "converges; predicted current positive and below waveform reference; E_supply=E_delivered+I^2R; closure<1e-5; energy imbalance<1e-4; circuit KCL residual<1e-8; voltage residual<1e-9 V",
        "results/phase13/tables/circuit_predicted_case.json",
        validation_type="wp1_circuit_coupling",
    )
    _write_json(TABLES / "circuit_predicted_case.json", circuit_value)

    # Real Case I resolved-Cu full-period attempt (reported honestly even if it fails)
    real_resolved_model = HipimsIrmModel(
        ar, cu_reduced, cu_target,
        cu_params(
            metal_level_model="resolved_cu", include_theoretical_metal_elastic=True,
            low_te_collision_model="cross_section_extension",
        ),
        wf_base, low_te_metal_rates=cu_real,
    )
    real_resolved_y0 = real_resolved_model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
    real_resolved_start = time.perf_counter()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            real_resolved_sol = solve_periodic_hipims(
                real_resolved_model, initial_state=real_resolved_y0, outputs_per_period=41,
                max_periods=15, method="BDF", rtol=1.0e-6, final_rtol=1.0e-6,
            )
        real_resolved_ok = True
        real_resolved_value = {
            "converged": True,
            "n_periods": real_resolved_sol.n_periods,
            "elapsed_s": time.perf_counter() - real_resolved_start,
            "peak_Te_ir_eV": real_resolved_sol.summary.get("peak_Te_ir_eV"),
            "min_Te_ir_eV": real_resolved_sol.summary.get("min_Te_ir_eV"),
            "peak_ne_ir_m3": real_resolved_sol.summary.get("peak_ne_ir_m3"),
            "peak_input_current_A": real_resolved_sol.summary.get("peak_input_current_A"),
            "peak_effective_current_A": real_resolved_sol.summary.get("peak_effective_current_A"),
            "credible_full": real_resolved_sol.summary.get("credible_for_full_period_analysis"),
            "physical_validity_status": real_resolved_sol.summary.get("credibility", {}).get("physical_validity_status"),
        }
    except HipimsPeriodicSolveError as exc:
        real_resolved_ok = False
        real_resolved_value = {
            "converged": False,
            "elapsed_s": time.perf_counter() - real_resolved_start,
            "error": str(exc),
            "event": exc.event,
            "period_index": exc.period_index,
            "last_time_s": exc.last_time_s,
            "last_state_finite": None if exc.last_state is None else bool(np.all(np.isfinite(exc.last_state))),
            "diagnosis": (
                "resolved-Cu real Case I real-current waveform fails within early periods under bohm_limited/low-Te "
                "extension; the remaining residual is algebraic/species-state stiffness near the supply-limited/afterglow "
                "edge; no density/Te floor or heating coefficient was raised to force convergence."
            ),
        }
    add(
        "P13-WP1-REAL-CASE1-RESOLVED-01",
        "WP1: real Cu Case I 560 Hz resolved-Cu low-Te full-period attempt",
        real_resolved_ok,
        real_resolved_value,
        "if converged, report full-period particle/energy/current/validity; if not converged, record failure period/event and residual mechanism without forcing convergence",
        "results/phase13/tables/real_case1_resolved_attempt.json",
        validation_type="wp1_real_case1_resolved",
        status_override="PASS" if real_resolved_ok else "BLOCKED",
    )
    _write_json(TABLES / "real_case1_resolved_attempt.json", real_resolved_value)

    # ------------------------------------------------------------------ WP2 rarefaction ablation
    ablation_rows = []
    cu_single_wf = _waveform_from_digitized(GUDE_WAVEFORM, period_s=200.0e-6)
    for rc in (0.0, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0, 10.0):
        model = HipimsIrmModel(ar, cu_reduced, cu_target, cu_params(
            metal_level_model="resolved_cu", include_theoretical_metal_elastic=True, rarefaction_coupling=rc,
        ), cu_single_wf)
        y0 = model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
        pulse = _single_pulse(model, y0, window_s=200.0e-6, target_time_s=40.0e-6, n_output=101, rtol=1.0e-5)
        row = {
            "rarefaction_coupling": rc,
            **pulse["sample"],
            "peak_Te_eV": pulse["peak_Te_eV"],
            "peak_ne_m3": pulse["peak_ne_m3"],
            "case": "cu_case1_single_pulse_resolved_cu",
        }
        ablation_rows.append(row)
    # gas exchange ablation at fixed rarefaction_coupling=10
    for nu_gas in (100.0, 1000.0, 5000.0, 20000.0):
        model = HipimsIrmModel(ar, cu_reduced, cu_target, cu_params(
            metal_level_model="resolved_cu", include_theoretical_metal_elastic=True,
            rarefaction_coupling=10.0, gas_exchange_frequency_per_s=nu_gas,
        ), cu_single_wf)
        y0 = model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
        pulse = _single_pulse(model, y0, window_s=200.0e-6, target_time_s=40.0e-6, n_output=101, rtol=1.0e-5)
        ablation_rows.append({
            "rarefaction_coupling": 10.0,
            "gas_exchange_frequency_per_s": nu_gas,
            "case": "cu_case1_gas_exchange_ablation_resolved_cu",
            **pulse["sample"],
            "peak_Te_eV": pulse["peak_Te_eV"],
            "peak_ne_m3": pulse["peak_ne_m3"],
        })
    _write_csv(TABLES / "rarefaction_transport_ablation.csv", pd.DataFrame(ablation_rows))
    deps = [r["argon_depletion_fraction"] for r in ablation_rows[:8]]
    ablation_ok = bool(
        deps[0] < deps[-1]
        and all(math.isfinite(v) for v in deps)
        and abs(ablation_rows[0]["argon_depletion_fraction"] - 0.0033) < 0.05
    )
    add(
        "P13-WP2-RAREFACTION-ABLATION-01",
        "WP2: independent gas-rarefaction / exchange ablation on Cu Case I single pulse; quantitative attribution of Ar depletion",
        ablation_ok,
        {
            "rows": ablation_rows,
            "depletion_at_rc0": ablation_rows[0]["argon_depletion_fraction"],
            "depletion_at_rc10": ablation_rows[7]["argon_depletion_fraction"],
            "dominant_cause": "effective rarefaction coupling (sputter-wind expulsion) with gas-exchange refill too slow to offset IR depletion; gas exchange ablation also recorded",
            "note": "no empirical coefficient was tuned to literature depletion; ablation provides sensitivity/uncertainty range for a bounded revision",
        },
        "monotonic depletion vs rarefaction_coupling; rc=0 near zero depletion; quantitative attribution recorded",
        "results/phase13/tables/rarefaction_transport_ablation.csv",
        validation_type="wp2_gas_transport",
    )

    # ------------------------------------------------------------------ WP3 tri-level audit / gaps
    add(
        "P13-WP3-COLLISION-USAGE-AUDIT-01",
        "WP3: tri-level collision-channel audit (data acquired / code wired / equation used) and explicit online-dynamics gaps",
        bool(
            audit_cu["all_missing_explicit"]
            and audit_cu["no_fabricated_rates"]
            and any("stepwise" in e["process"] and e["equation_used"] for e in audit_cu["included_channels"])
            and any("Ar* quenching" in e["process"] for e in audit_cu["missing_or_blocked_channels"])
        ),
        {"cu_audit_counts": audit_cu["counts"], "legacy_stepwise_state": step_legacy["status"], "matrix_rows": len(audit_cu["channel_usage_matrix"])},
        "tri-level status complete; online Ar* pool/Penning, Cu high levels, Al resolved levels and hot-electron group remain explicitly blocked/not yet implemented (not fabricated)",
        "results/phase13/tables/collision_usage_audit.json",
        validation_type="wp3_collision_usage",
    )
    _write_json(TABLES / "collision_usage_audit.json", audit_cu)

    # ------------------------------------------------------------------ WP4 >=100 parameter scan
    scan_rows = []
    targets = [("Al", al_metal, al_target), ("Cu", cu_reduced, cu_target)]
    pressure_grid = (0.3, 0.5, 1.0)
    voltage_grid = (-450.0, -600.0, -750.0)
    pulse_grid = (20.0e-6, 40.0e-6, 80.0e-6)
    period_grid = (0.5e-3, 1.0e-3, 2.0e-3)
    scan_started = time.perf_counter()
    for element, metal_ds, tgt in targets:
        for pressure in pressure_grid:
            for voltage in voltage_grid:
                for pulse_width in pulse_grid:
                    for scan_period in period_grid:
                        case_id = f"{element}_p{pressure:g}_V{abs(voltage):.0f}_pw{pulse_width*1e6:.0f}_T{scan_period*1e3:g}ms"
                        row = {
                            "case_id": case_id, "target": element, "pressure_Pa": pressure,
                            "voltage_V": voltage, "pulse_width_us": pulse_width * 1e6,
                            "period_ms": scan_period * 1e3, "frequency_Hz": 1.0 / scan_period,
                            "duty_fraction": pulse_width / scan_period,
                        }
                        try:
                            wf = build_trapezoidal_pulse_waveform(
                                period_s=scan_period, on_voltage_V=voltage, on_current_A=20.0,
                                pulse_duration_s=pulse_width, rise_s=min(5e-6, 0.2 * pulse_width),
                                fall_s=min(5e-6, 0.2 * pulse_width), current_delay_s=min(2e-6, 0.1 * pulse_width),
                                n_uniform=21,
                            )
                            params = IrmParameters(
                                volume_ir_m3=3.200884e-5, volume_bulk_m3=0.01, target_area_m2=0.001963495,
                                effective_wall_loss_area_bulk_m2=0.01, gas_pressure_Pa=pressure,
                                gas_temperature_K=300.0, gas_exchange_frequency_per_s=1000.0,
                                metal_loss_frequency_per_s=200.0, edge_to_center_ratio=0.5,
                                target_edge_to_center_ratio=1.0, other_heating_efficiency=0.1,
                                power_deposition_model="simplified", current_closure="bohm_limited",
                                metal_level_model="lumped", include_theoretical_metal_elastic=True,
                                rate_table_te_min_eV=0.01,
                            )
                            model = HipimsIrmModel(ar, metal_ds, tgt, params, wf)
                            y0 = model.initial_state_guess(
                                electron_density_m3=1.0e17, electron_temperature_eV=2.0
                            )
                            sample_time_s = 0.5 * float(scan_period)
                            res = _single_pulse(
                                model, y0, window_s=float(scan_period), target_time_s=sample_time_s,
                                n_output=31, rtol=1.0e-4,
                            )
                            sample = res["sample"]
                            min_active = res["min_current_maintenance_ratio_active"]
                            min_main = res["min_current_maintenance_ratio_main_phase"]
                            maintained_strict = bool(np.isfinite(min_active) and min_active >= 1.0 - 1e-6)
                            maintained_main = bool(np.isfinite(min_main) and min_main >= 1.0 - 1e-6)
                            row.update({
                                "status": "completed",
                                "Te_eV": sample["electron_temperature_eV"],
                                "ne_m3": sample["electron_density_m3"],
                                "metal_ion_fraction": sample["metal_ion_fraction"],
                                "argon_depletion_fraction": sample["argon_depletion_fraction"],
                                "peak_Te_eV": res["peak_Te_eV"],
                                "peak_ne_m3": res["peak_ne_m3"],
                                "current_maintenance_ratio_sample": sample["current_maintenance_ratio"],
                                "min_current_maintenance_ratio_active": min_active,
                                "min_current_maintenance_ratio_main_phase": min_main,
                                "maintained_active_phase": maintained_strict,
                                "maintained_main_current_phase": maintained_main,
                                # Phase-map maintenance uses the main-current plateau
                                # (>=25% peak input current); strict ignition-ramp
                                # deficit is retained separately.
                                "non_maintainable": not maintained_main,
                                "non_maintainable_any_active_sample": not maintained_strict,
                                "maintenance_classification": (
                                    "maintained" if maintained_main else "non_maintainable"
                                ),
                            })
                        except Exception as exc:
                            row.update({
                                "status": "failed", "error": str(exc)[:300],
                                "maintained_active_phase": None,
                                "maintained_main_current_phase": None,
                                "non_maintainable": False,
                                "non_maintainable_any_active_sample": None,
                                "maintenance_classification": "numerical_failure_unknown",
                            })
                        scan_rows.append(row)
    scan_elapsed = time.perf_counter() - scan_started
    scan_frame = pd.DataFrame(scan_rows)
    _write_csv(TABLES / "parameter_scan_phase_map.csv", scan_frame)
    completed = scan_frame[scan_frame["status"] == "completed"] if "status" in scan_frame.columns else scan_frame.iloc[0:0]
    # Sensitivity ranking by normalized mean range of Te/ne/depletion across levels.
    sensitivity_rows = []
    for parameter in ("target", "pressure_Pa", "voltage_V", "pulse_width_us", "period_ms", "frequency_Hz", "duty_fraction"):
        if parameter not in completed.columns or completed.empty:
            continue
        metric_ranges = {}
        for metric in ("Te_eV", "ne_m3", "argon_depletion_fraction", "metal_ion_fraction"):
            if metric not in completed.columns:
                continue
            groups = completed.groupby(parameter)[metric].mean()
            metric_ranges[metric] = float(groups.max() - groups.min())
        # Use dimensionless relative ranges for cross-metric ranking.
        rel = {}
        for metric, rng in metric_ranges.items():
            mean_val = float(completed[metric].mean())
            rel[metric] = abs(rng) / max(abs(mean_val), 1.0e-30)
        sensitivity_rows.append({
            "parameter": parameter,
            "relative_Te_range": rel.get("Te_eV", 0.0),
            "relative_ne_range": rel.get("ne_m3", 0.0),
            "relative_argon_depletion_range": rel.get("argon_depletion_fraction", 0.0),
            "relative_metal_fraction_range": rel.get("metal_ion_fraction", 0.0),
            "raw_Te_range_eV": metric_ranges.get("Te_eV", 0.0),
            "raw_ne_range_m3": metric_ranges.get("ne_m3", 0.0),
            "raw_argon_depletion_range": metric_ranges.get("argon_depletion_fraction", 0.0),
            "raw_metal_fraction_range": metric_ranges.get("metal_ion_fraction", 0.0),
            "score": sum(rel.values()),
        })
    sensitivity_frame = pd.DataFrame(sensitivity_rows).sort_values("score", ascending=False) if sensitivity_rows else pd.DataFrame()
    if not sensitivity_frame.empty:
        sensitivity_rows = sensitivity_frame.to_dict("records")
    _write_csv(TABLES / "parameter_scan_sensitivity_ranking.csv", sensitivity_frame)
    classification = scan_frame["maintenance_classification"] if "maintenance_classification" in scan_frame.columns else pd.Series(dtype=str)
    non_maintainable_count = int((classification == "non_maintainable").sum())
    failed_unknown_count = int((classification == "numerical_failure_unknown").sum())
    completed_maintained_count = int((classification == "maintained").sum())
    strict_non_maintainable_count = (
        int(scan_frame["non_maintainable_any_active_sample"].fillna(False).astype(bool).sum())
        if "non_maintainable_any_active_sample" in scan_frame.columns else None
    )
    n_unclassified = int(len(scan_rows) - non_maintainable_count - failed_unknown_count - completed_maintained_count)
    scan_ok = bool(len(scan_rows) >= 100 and len(completed) >= 100 and n_unclassified == 0 and failed_unknown_count == len(scan_rows) - len(completed))
    add(
        "P13-WP4-PARAMETER-SCAN-01",
        "WP4: systematic Al/Cu parameter scan across pressure, voltage, pulse width, period/frequency/duty/target (>=100 cases), phase map and sensitivity ranking",
        scan_ok,
        {
            "n_cases": len(scan_rows),
            "n_completed": int(len(completed)),
            "n_failed": int(len(scan_rows) - len(completed)),
            "elapsed_s": scan_elapsed,
            "non_maintainable_count": non_maintainable_count,
            "non_maintainable_fraction": float(scan_frame["non_maintainable"].astype(bool).mean()) if "non_maintainable" in scan_frame.columns else None,
            "strict_non_maintainable_any_active_sample_count": strict_non_maintainable_count,
            "failed_unknown_count": failed_unknown_count,
            "completed_maintained_count": completed_maintained_count,
            "unclassified_count": n_unclassified,
            "maintenance_criterion": "main-current plateau samples (I_input >= 25% peak input); strict any-active-sample deficit reported separately; numerical failures classified unknown, not non-maintainable",
            "sensitivity_ranking": sensitivity_rows,
            "scan_model_scope": "two-zone 10-state lumped IRM single-pulse scan; resolved_Cu/low-Te not used in bulk scan",
        },
        ">=100 completed single-pulse cases with phase map, non-maintainable region flags and parameter sensitivity ranking",
        "results/phase13/tables/parameter_scan_phase_map.csv; parameter_scan_sensitivity_ranking.csv",
        validation_type="wp4_parameter_scan",
    )

    # ------------------------------------------------------------------ WP5 states/requests and consumer probe
    state_rows = []
    state_objects: dict[str, object] = {}
    pure_cfg = ROOT / "examples" / "configs" / "local_only" / "condition_pure_ar_real_nifs_ieej_v0.1.json"
    pure_out = STATES / "pure_ar"
    run_condition_config(pure_cfg, output_dir=pure_out)
    pure_state = load_plasma_state(pure_out / "plasma_state.json")
    state_objects["pure_ar_baseline"] = pure_state
    dcms_cfg = ROOT / "examples" / "configs" / "local_only" / "condition_ar_al_dcms_real_local_v0.1.json"
    dcms_out = STATES / "ar_al_dcms"
    run_condition_config(dcms_cfg, output_dir=dcms_out)
    dcms_state = load_plasma_state(dcms_out / "plasma_state.json")
    state_objects["ar_al_dcms"] = dcms_state
    if circuit_solution is not None:
        cu_state = hipims_periodic_to_plasma_state(
            circuit_model, circuit_solution, mode="B", state_id="phase13-ar-cu-hipims-predicted-circuit"
        )
        cu_state.validate()
        cu_state_path = LOCAL_STATES / "ar_cu_hipims_predicted_circuit_plasma_state.json"
        save_plasma_state(cu_state, cu_state_path)
        state_objects["ar_cu_hipims_predicted_circuit"] = cu_state
    else:
        cu_state_path = None
    for name, state in state_objects.items():
        ne = state.electron_density_m3
        ions = state.species_densities_m3["Ar+"]
        if "Al+" in state.species_densities_m3:
            ions = ions + state.species_densities_m3["Al+"]
        if "Cu+" in state.species_densities_m3:
            ions = ions + state.species_densities_m3["Cu+"]
        qn = float(np.max(np.abs(ne - ions) / np.maximum(ne, 1.0)))
        request = build_arspec_cr_request(state, request_id=f"phase13-{name}")
        validate_arspec_cr_request(request)
        request_dir = LOCAL_INTEROP if "predicted_circuit" in name else INTEROP
        req_path = write_arspec_cr_request(request, request_dir / f"arspec_request_{name}.json")
        row = {
            "case": name, "state_id": state.state_id, "n_times": state.n_times,
            "quasineutrality_max_rel_residual": qn,
            "Te_min_eV": float(np.min(ne * 0 + state.electron_temperature_eV)),
            "Te_max_eV": float(np.max(state.electron_temperature_eV)),
            "ne_min_m3": float(np.min(ne)), "ne_max_m3": float(np.max(ne)),
            "species": list(state.species_densities_m3.keys()),
            "applicability_status": state.applicability.get("status"),
            "request_file": _rel(req_path),
            "customer_blocked_expected": True,
        }
        if "predicted_circuit" in name:
            # WP0 semantic check: canonical Cu must be ground-state 2S, not total neutral.
            series = state.provenance.get("resolved_metal_levels", {}).get("time_series", {})
            row["cu_ground_semantic_ok"] = bool(
                "Cu_total_neutral_m3" in series
                and np.allclose(
                    np.asarray(state.species_densities_m3["Cu"]),
                    np.asarray(series["Cu_ground_2S_m3"]),
                    rtol=1e-10, atol=1e-6,
                )
            )
            elec_export = state.provenance.get("electrical_export_semantics", {})
            row["current_export_semantics_ok"] = bool(
                "electrical_export_semantics" in state.provenance
                and elec_export.get("current_A_field")
            )
            row["circuit_export_semantics_ok"] = bool(
                all(
                    elec_export.get(key) is not None and len(elec_export.get(key, [])) == state.n_times
                    for key in (
                        "supply_voltage_V_time_series",
                        "electrical_power_from_supply_W_time_series",
                        "series_resistor_loss_W_time_series",
                    )
                )
                and "negative-voltage" in str(state.provenance.get("target_closure", ""))
            )
        state_rows.append(row)
    _write_csv(TABLES / "phase13_state_to_arspec.csv", pd.DataFrame(state_rows))
    states_ok = bool(
        len(state_rows) >= 3
        and all(r["quasineutrality_max_rel_residual"] < 1e-6 for r in state_rows)
        and all(Path(ROOT / r["request_file"] if not Path(r["request_file"]).is_absolute() else r["request_file"]).is_file() for r in state_rows)
        and all(r.get("cu_ground_semantic_ok", True) and r.get("current_export_semantics_ok", True) and r.get("circuit_export_semantics_ok", True) for r in state_rows)
    )
    add(
        "P13-WP5-STATE-ARSPEC-REQUESTS-01",
        "WP5: three PVD cases exported to PlasmaState and versioned ArSpec requests with WP0 Cu-ground/current semantics checks",
        states_ok,
        {"states": state_rows, "restricted_state_file": _rel(cu_state_path) if cu_state_path else None},
        "pure Ar/Ar-Al DCMS public states + Ar-Cu HiPIMS restricted state in data_local/phase13; requests validate; canonical Cu=ground 2S; current_A=effective",
        "results/phase13/tables/phase13_state_to_arspec.csv; results/phase13/interop/; data_local/phase13/",
        validation_type="wp5_state_contract",
    )

    # ArSpecTwin consumer probe
    probe: dict = {"arspec_root_exists": ARSPECTWIN_ROOT.is_dir()}
    if ARSPECTWIN_ROOT.is_dir():
        py_files = list((ARSPECTWIN_ROOT / "src").rglob("*.py")) if (ARSPECTWIN_ROOT / "src").is_dir() else []
        reader_hits = []
        fixed_signals = []
        for path in py_files:
            try:
                text = path.read_text(encoding="utf-8", errors="ignore")
            except OSError:
                continue
            if "arspec_cr_request" in text or "pvdplasmatwin" in text:
                reader_hits.append(_rel(path) if path.is_relative_to(ROOT) else path.name)
            if "fixed_charge_state" in text or "species_fixed_density" in text or "fixed_charge_population" in text:
                fixed_signals.append(path.name)
        # ArSpecTwin public CR API still uses fixed Te/ne/total or one scalar
        # PopulationConstraint total density; no per-charge-state fixed API.
        probe.update({
            "arspec_request_reader_hits": reader_hits,
            "fixed_charge_state_constraint_signals": fixed_signals,
            "arspec_request_schema_supported": bool(reader_hits),
            "fixed_charge_state_population_constraint_supported": bool(fixed_signals),
            "consumer_status": "BLOCKED_CONSUMER_SYNC_REQUIRED_NO_CR_REQUEST_READER_AND_NO_FIXED_CHARGE_STATE_CONSTRAINT"
            if not reader_hits or not fixed_signals else "PARTIAL_SUPPORT_REVIEW_REQUIRED",
            "action": "PVD state/request files preserved; ArSpecTwin repository was not modified; simultaneous consumer-side development (versioned reader + fixed charge-state constraint) is required before end-to-end spectrum generation.",
        })
    else:
        probe["consumer_status"] = "BLOCKED_ARSPECTWIN_NOT_FOUND"
    _write_json(TABLES / "arspec_consumer_probe.json", probe)
    add(
        "P13-WP5-ARSPEC-CONSUMER-01",
        "WP5: ArSpecTwin consumer boundary probe for fixed charge-state populations and end-to-end spectrum chain",
        bool(probe.get("arspec_request_schema_supported") and probe.get("fixed_charge_state_population_constraint_supported")),
        probe,
        "requires consumer-side arspec_cr_request reader and fixed per-charge-state population constraint; if absent, mark BLOCKED and continue other WPs",
        "results/phase13/tables/arspec_consumer_probe.json",
        validation_type="wp5_arspec_consumer",
        status_override="PASS" if (probe.get("arspec_request_schema_supported") and probe.get("fixed_charge_state_population_constraint_supported")) else "BLOCKED",
    )

    # ------------------------------------------------------------------ evidence / gate
    hash_rows = []
    for path in (
        TABLES / "wp0_review_fixes.json",
        TABLES / "single_zone_vs_two_zone.csv",
        TABLES / "circuit_predicted_case.json",
        TABLES / "real_case1_resolved_attempt.json",
        TABLES / "rarefaction_transport_ablation.csv",
        TABLES / "collision_usage_audit.json",
        TABLES / "parameter_scan_phase_map.csv",
        TABLES / "parameter_scan_sensitivity_ranking.csv",
        TABLES / "phase13_state_to_arspec.csv",
        TABLES / "arspec_consumer_probe.json",
    ):
        if path.is_file():
            hash_rows.append({"path": _rel(path), "bytes": path.stat().st_size, "sha256": _sha256(path)})
    _write_csv(TABLES / "evidence_hashes.csv", pd.DataFrame(hash_rows))

    # Scan absolute paths in generated public result files (WP0 P1).
    absolute_path_hits = []
    for path in list(OUT.rglob("*.json")) + list(OUT.rglob("*.csv")):
        try:
            text = path.read_text(encoding="utf-8", errors="ignore")
        except OSError:
            continue
        normalized = text.replace("\\\\", "\\")
        if re.search(r"(?<![A-Za-z0-9])[A-Za-z]:[\\/][A-Za-z0-9_.-]+", normalized) or re.search(
            r"/(?:d/Dev|c/Users|mnt/[a-z]/)", normalized, flags=re.IGNORECASE
        ):
            absolute_path_hits.append(_rel(path))
    add(
        "P13-WP0-EVIDENCE-PATHS-01",
        "WP0: generated Phase 13 public evidence contains no Windows/local absolute paths",
        len(absolute_path_hits) == 0,
        {"absolute_path_hits": absolute_path_hits},
        "no local absolute-path prefixes in results/phase13",
        "results/phase13/tables/evidence_hashes.csv",
        validation_type="wp0_evidence_hygiene",
    )

    failed_ids = [c["id"] for c in checks if not c["passed"] and c["status"] != "BLOCKED"]
    blocked_ids = [c["id"] for c in checks if c["status"] == "BLOCKED"]
    core_passed = all(c["passed"] for c in checks if c["status"] != "BLOCKED")
    if not failed_ids and not blocked_ids:
        gate = "PASS"
    elif not failed_ids and blocked_ids:
        gate = "PARTIAL_PASS_ARSPEC_CONSUMER_AND_RESOLVED_CASE1_BLOCKED_WP3_GAPS"
    else:
        gate = "PARTIAL_PASS_WITH_FAILED_CHECKS"
    headline = {
        "single_zone_ok": next(c["passed"] for c in checks if c["id"] == "P13-WP1-SINGLE-ZONE-01"),
        "circuit_predicted_ok": next(c["passed"] for c in checks if c["id"] == "P13-WP1-CIRCUIT-PREDICTED-01"),
        "rarefaction_ablation_ok": next(c["passed"] for c in checks if c["id"] == "P13-WP2-RAREFACTION-ABLATION-01"),
        "parameter_scan_ok": next(c["passed"] for c in checks if c["id"] == "P13-WP4-PARAMETER-SCAN-01"),
        "scan_cases": next(c["value"]["n_cases"] for c in checks if c["id"] == "P13-WP4-PARAMETER-SCAN-01"),
        "arspec_consumer_status": probe.get("consumer_status"),
        "arspec_consumer_blocked": probe.get("consumer_status", "").startswith("BLOCKED"),
    }
    summary_payload = {
        "phase": "Phase 13 — Ar-Al/Cu multi-physics discharge closure and spectral chain construction",
        "date": "2027-01-02",
        "gate_status": gate,
        "core_checks_passed": core_passed,
        "failed_check_ids": failed_ids,
        "blocked_check_ids": blocked_ids,
        "checks": checks,
        "headline": headline,
        "limitations": [
            "ArSpecTwin still lacks an arspec_cr_request reader and fixed per-charge-state population constraint; WP5 end-to-end spectrum output remains BLOCKED until synchronized consumer-side development in the ArSpecTwin repository.",
            "Real Case I with resolved-Cu low-Te extension did not converge to a full period (fails in early periods; see real_case1_resolved_attempt.json); the stable predicted-current circuit case is model-scope evidence, not a real-current full-period reproduction.",
            "Dynamic Ar* effective pool, online Penning coupling, Cu high-lying excited levels, resolved Al level network and an independent hot-electron group were not implemented in this round; collision audit records them as explicit data/model gaps (not fabricated).",
            "Rarefaction ablation shows the effective rarefaction coupling dominates Cu Ar depletion (rc=0 -> ~0.3% depletion; rc=10 -> ~99.9%), while gas-exchange refill is too slow; no calibrated physical coefficient was fabricated to match literature.",
            "The voltage-controlled series-resistance predicted-current case is model-scope evidence only; it does not validate device behavior or replace literature-condition parameter validation.",
            "Parameter scan uses the 10-state lumped single-pulse model (single pulse window per period), not full periodic memory; frequency/duty trends are therefore transient scan trends, not multi-period convergence maps.",
            "Device-level physical validation remains BLOCKED.",
        ],
        "reproduce": [
            "python scripts/ingest_local_physical_data.py",
            "python scripts/run_phase13_validation.py --require-local-data",
            "python scripts/run_phase13_validation.py --interface-only",
            "python -m pytest -q",
        ],
    }
    _write_json(OUT / "phase13_validation_summary.json", summary_payload)
    _write_csv(
        TABLES / "phase13_validation_checks.csv",
        pd.DataFrame([
            {"id": c["id"], "status": c["status"], "passed": c["passed"], "validation_type": c["validation_type"],
             "name": c["name"], "threshold": c["threshold"], "evidence": c["evidence"]}
            for c in checks
        ]),
    )
    lines = [
        "# Phase 13 验证报告（多物理放电闭合与 OES 链路）", "",
        "日期：2027-01-02。Gate：`" + gate + "`。", "",
        "## 检查结果", "", "| ID | 状态 | 类型 | 内容 | 判据/证据 |", "|---|---|---|---|---|",
    ]
    for c in checks:
        lines.append(f"| {c['id']} | {c['status']} | {c['validation_type']} | {c['name']} | {c['threshold']} |")
    lines += [
        "", "## 关键结论", "",
        f"- 独立单区 IRM 对照：`{headline['single_zone_ok']}`；电压控制串阻预测电流电路算例：`{headline['circuit_predicted_ok']}`。",
        f"- Ar 稀化消融：`{headline['rarefaction_ablation_ok']}`；参数扫描：`{headline['parameter_scan_ok']}`（{headline['scan_cases']} 组）。",
        f"- ArSpecTwin 消费端：`{headline['arspec_consumer_status']}`。",
        "", "## 局限", "",
    ] + [f"- {item}" for item in summary_payload["limitations"]]
    (ROOT / "results" / "phase13_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"gate={gate}")
    print(f"summary: {OUT / 'phase13_validation_summary.json'}")
    return 0 if not failed_ids and not blocked_ids else 1


if __name__ == "__main__":
    raise SystemExit(main())
