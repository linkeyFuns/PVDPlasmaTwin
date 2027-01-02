"""Phase 12 validation: usable DCMS/HiPIMS physical-model convergence.

Run with local-only datasets prepared:
    python scripts/ingest_local_physical_data.py
    python scripts/run_phase12_validation.py --require-local-data

Activities:
- WP0 units/population-conservation/derived-ratio regression checks
- WP1 theoretical metal elastic + Fig.1 energy-loss audit + conservative Cu levels
- WP2 flux-weighted target losses, predicted-current mode, closure/energy budgets
- WP3 single-zone vs two-zone vs flux-weighted vs resolved-Cu comparison and strict
  v0.5 same-time literature scoring (honest NOT_MATCHED retained)
- WP4 three PlasmaState cases and ArSpec CR boundary probe (no ArSpecTwin modification)
- WP5 conservation, two-tolerance periodic convergence and evidence hashes
"""

from __future__ import annotations

import argparse
import copy
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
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
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    load_rate_dataset,
)
from pvdplasmatwin.data.collision_models import (  # noqa: E402
    theoretical_elastic_model_metadata,
    theoretical_elastic_momentum_transfer_cross_section,
)
from pvdplasmatwin.data.cu_kinetics import (  # noqa: E402
    audit_cu_energy_loss_fig1,
    cu_excitation_formula_rates,
    low_te_mixing_rate_from_step_model,
    simulate_resolved_cu_kinetics_periodic,
    threshold_scaled_ionization_rate,
)
from pvdplasmatwin.data.collision_network_audit import build_collision_network_audit  # noqa: E402
from pvdplasmatwin.data.cu_network import (  # noqa: E402
    evaluate_rate_fit,
    solve_reduced_cu_level_balance,
)
from pvdplasmatwin.data.literature_validation import (  # noqa: E402
    score_same_time,
    validate_protocol_consistency,
)
from pvdplasmatwin.data.metal_targets import load_target_manifest  # noqa: E402
from pvdplasmatwin.discharge import (  # noqa: E402
    HipimsIrmModel,
    HipimsPeriodicSolveError,
    HipimsWaveform,
    IrmParameters,
    build_trapezoidal_pulse_waveform,
    solve_periodic_hipims,
)
from pvdplasmatwin.discharge.irm_solver import _integrate_one_period  # noqa: E402
from pvdplasmatwin.export import hipims_periodic_to_plasma_state  # noqa: E402
from pvdplasmatwin.interop import (  # noqa: E402
    build_arspec_cr_request,
    validate_arspec_cr_request,
    write_arspec_cr_request,
)
from pvdplasmatwin.state import load_plasma_state, save_plasma_state  # noqa: E402
from pvdplasmatwin.workflows import (  # noqa: E402
    DeviceConfig,
    run_condition_config,
    _device_irm_parameters,
)

LOCAL_RATES = ROOT / "data_local" / "rates"
LOCAL_SOURCES = ROOT / "data_local" / "sources"
BENCH_V05 = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_al_cu_literature_hipims_benchmarks_v0.5.json"
CU_SEE_MANIFEST = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_cu_buschhaus2022_see_target_v0.1.json"
AL_SEE_LOCAL = LOCAL_RATES / "ar_al_marcak2015_see_target_v0.1.manifest.json"
CU_REDUCED_MANIFEST = LOCAL_RATES / "ar_metal_cu_gudmundsson2022_reduced.manifest.json"
CU_REAL_MANIFEST = LOCAL_RATES / "ar_metal_cu_real_20261231.manifest.json"
AL_REAL_MANIFEST = LOCAL_RATES / "ar_metal_al_real_20261231.manifest.json"
AR_MANIFEST = LOCAL_RATES / "ar_nifs_ieej_20261224.manifest.json"
GUD_TABLE = LOCAL_SOURCES / "gudmundsson2022_cu_irm" / "gudmundsson2022_table1.json"
RAADU_WAVEFORM = LOCAL_SOURCES / "raadu2011_al_irm" / "raadu2011_fig4a_waveform.json"
GUDE_WAVEFORM = LOCAL_SOURCES / "gudmundsson2022_cu_irm" / "gudmundsson2022_case1_fig2a_waveform.json"
OUT = ROOT / "results" / "phase12"
TABLES = OUT / "tables"
STATES = OUT / "states"
INTEROP = OUT / "interop"
FIGURES = OUT / "figures"
LOCAL_PHASE12 = ROOT / "data_local" / "phase12"
LOCAL_STATES = LOCAL_PHASE12 / "states"
LOCAL_INTEROP = LOCAL_PHASE12 / "interop"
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
        return str(value)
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
        metadata={"kind": "literature_digitized", "source_file": path.name, "current_scale_applied": float(current_scale)},
    )


def _base_state_obs(model: HipimsIrmModel, y: np.ndarray) -> dict[str, float]:
    values = np.asarray(y, dtype=float).reshape(-1)
    ne = float(values[1] + values[3])
    te = float((2.0 / (3.0 * E_CHARGE)) * values[4] / ne) if ne > 0.0 else float("nan")
    if model.state_size >= 14:
        metal_neutral = float(values[2] + values[10] + values[11])
        cu_2d5 = float(values[10])
        cu_2d3 = float(values[11])
        total_cu = float(values[2] + values[10] + values[11] + values[3])
    else:
        metal_neutral = float(values[2])
        cu_2d5 = 0.0
        cu_2d3 = 0.0
        total_cu = float(values[2] + values[3])
    return {
        "electron_temperature_eV": te,
        "electron_density_m3": ne,
        "metal_ion_fraction": float(values[3] / ne) if ne > 0.0 else float("nan"),
        "argon_depletion_fraction": float(1.0 - values[0] / model.params.reservoir_density_m3),
        "ar_plus_density_m3": float(values[1]),
        "metal_neutral_density_m3": metal_neutral,
        "metal_ion_density_m3": float(values[3]),
        "cu_2d5_density_m3": cu_2d5,
        "cu_2d3_density_m3": cu_2d3,
        "total_cu_nuclei_m3": total_cu,
        "metal_ion_flux_fraction": float(
            model.target_flux_metal_fraction(values)
        ) if hasattr(model, "target_flux_metal_fraction") else float("nan"),
    }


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
        states, cumulative, nfev, message, _dense = _integrate_one_period(
            model, y0, rtol=rtol, t_eval=times, method=method
        )
    idx = int(np.argmin(np.abs(times - float(target_time_s))))
    ne = states[:, 1] + states[:, 3]
    te = (2.0 / (3.0 * E_CHARGE)) * states[:, 4] / ne
    mf = states[:, 3] / ne
    depletion = 1.0 - states[:, 0] / model.params.reservoir_density_m3
    sample = {"time_s": float(times[idx]), **_base_state_obs(model, states[idx])}
    return {
        "status": "completed",
        "nfev": int(nfev),
        "elapsed_s": time.perf_counter() - started,
        "window_s": float(window_s),
        "sample": sample,
        "peak_Te_ir_eV": float(np.max(te)),
        "peak_Te_time_us": float(times[int(np.argmax(te))] * 1.0e6),
        "peak_ne_ir_m3": float(np.max(ne)),
        "peak_metal_ion_fraction_ir": float(np.max(mf)),
        "max_argon_depletion_fraction": float(np.max(depletion)),
        "peak_2D5_ir_m3": float(np.max(states[:, 10])) if states.shape[1] >= 14 else 0.0,
        "peak_2D3_ir_m3": float(np.max(states[:, 11])) if states.shape[1] >= 14 else 0.0,
        "last_state": [float(v) for v in states[-1]],
    }


def _run_periodic(model: HipimsIrmModel, y0: np.ndarray, *, max_periods: int = 30, final_rtol: float = 1e-6) -> dict:
    started = time.perf_counter()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            solution = solve_periodic_hipims(
                model,
                initial_state=y0,
                outputs_per_period=401,
                max_periods=max_periods,
                method="BDF",
                rtol=1.0e-6,
                final_rtol=final_rtol,
            )
        return {"converged": True, "solution": solution, "elapsed_s": time.perf_counter() - started}
    except HipimsPeriodicSolveError as exc:
        return {
            "converged": False,
            "solution": None,
            "elapsed_s": time.perf_counter() - started,
            "event": exc.event,
            "error": str(exc),
        }


def _periodic_row(label: str, result: dict) -> dict:
    if not result["converged"]:
        return {"label": label, "converged": False, "elapsed_s": result["elapsed_s"], "error": result["error"]}
    sol = result["solution"]
    s = sol.summary
    diag = sol.diagnostics
    t = sol.time_s
    active = diag["input_current_A"].to_numpy(dtype=float) > 0.0
    off = ~active
    afterglow = s["afterglow"]
    # Energy-loss budget integrated over the afterglow (off-current mask)
    def masked_integral(column: str) -> float:
        vals = diag[column].to_numpy(dtype=float)
        if not np.any(off):
            return 0.0
        total = 0.0
        idx = np.flatnonzero(off)
        for segment in np.split(idx, np.where(np.diff(idx) > 1)[0] + 1):
            if segment.size >= 2:
                total += float(np.trapezoid(vals[segment], t[segment]))
        return total

    row = {
        "label": label,
        "converged": True,
        "n_periods": sol.n_periods,
        "elapsed_s": result["elapsed_s"],
        "current_closure": s["current_closure"],
        "metal_level_model": "resolved_cu" if "resolved" in label else "lumped",
        "peak_input_current_A": s["peak_input_current_A"],
        "peak_effective_current_A": s["peak_effective_current_A"],
        "peak_bohm_supply_current_A": s["peak_bohm_supply_current_A"],
        "peak_Te_ir_eV": s["peak_Te_ir_eV"],
        "min_Te_ir_eV": s["min_Te_ir_eV"],
        "peak_ne_ir_m3": s["peak_ne_ir_m3"],
        "peak_metal_ion_fraction_ir": s["peak_metal_ion_fraction_ir"],
        "min_ir_argon_depletion_fraction": s["min_ir_argon_depletion_fraction"],
        "max_ir_argon_depletion_fraction": s["max_ir_argon_depletion_fraction"],
        "max_closure_relative": sol.period_metrics["max_closure_relative"],
        "pulse_energy_imbalance_relative": sol.period_metrics["pulse_energy_imbalance_relative"],
        "credible_for_main_current_phase_analysis": s["credible_for_main_current_phase_analysis"],
        "credible_for_full_period_analysis": s["credible_for_full_period_analysis"],
        "physical_validity_status": s["credibility"]["physical_validity_status"],
        "status_flags": s["credibility"]["status_flags"],
        "within_rates_validity_fraction_afterglow": s["credibility"]["within_rates_validity_fraction_afterglow"],
        "low_temperature_rate_model": s.get("low_temperature_rate_model"),
        "low_temperature_extension_floor_eV": s.get("low_temperature_extension_floor_eV"),
        "published_rates_validity_electron_temperature_eV": s.get("published_rates_validity_electron_temperature_eV"),
        "within_published_rates_validity_full_period": s.get("within_published_rates_validity_full_period"),
        "credible_for_full_period_published_fit_scope": s.get("credible_for_full_period_published_fit_scope"),
        "afterglow_time_fraction": afterglow["afterglow_time_fraction"],
        "pulse_end_Te_ir_eV": afterglow["pulse_end_Te_ir_eV"],
        "afterglow_min_Te_ir_eV": afterglow["afterglow_min_Te_ir_eV"],
        "residual_Te_ir_eV": afterglow["residual_Te_ir_eV"],
        "afterglow_ne_retention_fraction": afterglow["afterglow_ne_retention_fraction"],
        "afterglow_electron_loss_fraction": afterglow["afterglow_electron_loss_fraction"],
        "afterglow_wall_loss_fraction_of_electron_loss": afterglow["afterglow_wall_loss_fraction_of_electron_loss"],
        "afterglow_target_loss_fraction_of_electron_loss": afterglow["afterglow_target_loss_fraction_of_electron_loss"],
        "reignition_time_to_Te_1eV_s": afterglow["reignition_time_to_Te_1eV_s"],
        "afterglow_integrated_ionization_source_m3": afterglow["afterglow_integrated_ionization_source_m3"],
        "afterglow_integrated_electron_loss_m3": afterglow["afterglow_integrated_electron_loss_m3"],
        "peak_2D5_ir_m3": float(np.max(sol.states[:, 10])) if sol.states.shape[1] >= 14 else 0.0,
        "peak_2D3_ir_m3": float(np.max(sol.states[:, 11])) if sol.states.shape[1] >= 14 else 0.0,
    }
    return row


def _afterglow_energy_budget(model: HipimsIrmModel, solution) -> dict:
    diag = solution.diagnostics
    t = solution.time_s
    off = diag["input_current_A"].to_numpy(dtype=float) <= 0.0
    if not np.any(off):
        return {}
    idx = np.flatnonzero(off)
    segments = [s for s in np.split(idx, np.where(np.diff(idx) > 1)[0] + 1) if s.size >= 2]

    def integral(values: np.ndarray) -> float:
        total = 0.0
        for seg in segments:
            total += float(np.trapezoid(values[seg], t[seg]))
        return total

    p_wall = integrate_vol(diag["p_wall_ir"].to_numpy(float), diag["p_wall_b"].to_numpy(float))
    p_inel = integrate_vol(diag["p_inelastic_ir"].to_numpy(float), diag["p_inelastic_b"].to_numpy(float))
    p_elas = integrate_vol(diag["p_elastic_ir"].to_numpy(float), diag["p_elastic_b"].to_numpy(float))
    total = p_wall + p_inel + p_elas
    return {
        "afterglow_energy_wall_J": p_wall,
        "afterglow_energy_inelastic_J": p_inel,
        "afterglow_energy_elastic_J": p_elas,
        "afterglow_energy_loss_total_J": total,
        "afterglow_wall_fraction_of_energy_loss": p_wall / total if total > 0 else None,
        "afterglow_inelastic_fraction_of_energy_loss": p_inel / total if total > 0 else None,
        "afterglow_elastic_fraction_of_energy_loss": p_elas / total if total > 0 else None,
    }


def integrate_vol(ir_values: np.ndarray, b_values: np.ndarray) -> float:
    # helper patched by closure in _afterglow_energy_budget via wrapper below
    return float(np.trapezoid(ir_values, np.arange(ir_values.size)) + np.trapezoid(b_values, np.arange(b_values.size)))


def _rel(path: Path) -> str:
    try:
        return str(Path(path).resolve().relative_to(ROOT.resolve())).replace("\\", "/")
    except ValueError:
        return str(path).replace("\\", "/")


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-local-data", action="store_true")
    parser.add_argument("--interface-only", action="store_true")
    args = parser.parse_args(argv)
    if args.interface_only:
        manifest_v5 = json.loads(BENCH_V05.read_text(encoding="utf-8"))
        validate_protocol_consistency(manifest_v5["comparison_protocol"], manifest_v5["cases"])
        cu_case_i = next(c for c in manifest_v5["cases"] if c["case_id"] == "cu_gudmundsson2022_case1")
        sample_ok = {
            "time_s": 40.0e-6, "electron_temperature_eV": 4.3, "electron_density_m3": 1.1e19,
            "metal_ion_fraction": 0.91, "ar_plus_density_m3": 1.1e18, "argon_depletion_fraction": 0.25,
        }
        score_ok = score_same_time(cu_case_i, sample_ok, manifest_v5["comparison_protocol"])
        score_bad_time = score_same_time(cu_case_i, dict(sample_ok, time_s=39.0e-6), manifest_v5["comparison_protocol"])
        cfg = DeviceConfig(
            current_closure="predicted", metal_level_model="resolved_cu",
            include_theoretical_metal_elastic=True,
            low_te_collision_model="cross_section_extension", low_te_extension_floor_eV=0.01,
        )
        cfg_rt = DeviceConfig.from_dict(cfg.to_dict())
        passed = bool(
            score_ok["literature_status"] == "PASS"
            and score_bad_time["literature_status"] == "NOT_MATCHED"
            and cfg_rt.low_te_collision_model == "cross_section_extension"
        )
        payload = {
            "gate_status": "INTERFACE_ONLY_PASS" if passed else "FAIL",
            "protocol_ok": True,
            "same_time_sample_status": score_ok["literature_status"],
            "wrong_time_sample_status": score_bad_time["literature_status"],
            "config_roundtrip_ok": cfg_rt.low_te_collision_model == "cross_section_extension",
        }
        _write_json(OUT / "phase12_interface_only_summary.json", payload)
        print(f"gate={payload['gate_status']}")
        return 0 if passed else 1
    for directory in (OUT, TABLES, STATES, INTEROP, FIGURES, LOCAL_STATES, LOCAL_INTEROP):
        directory.mkdir(parents=True, exist_ok=True)

    required = [
        AR_MANIFEST, CU_REDUCED_MANIFEST, CU_REAL_MANIFEST, AL_REAL_MANIFEST,
        AL_SEE_LOCAL, CU_SEE_MANIFEST, GUD_TABLE, RAADU_WAVEFORM, GUDE_WAVEFORM, BENCH_V05,
    ]
    missing = [str(p) for p in required if not p.exists()]
    if missing and args.require_local_data:
        raise FileNotFoundError(f"Phase 12 local files missing: {missing}")

    checks: list[dict] = []
    headline: dict = {}

    def add(check_id: str, name: str, passed: bool, value, threshold: str, evidence: str, validation_type: str = "phase12", status_override: str | None = None):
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

    # ------------------------------------------------------------------ WP0
    table_payload = json.loads(GUD_TABLE.read_text(encoding="utf-8"))
    # (a) zero-reaction + varying total Cu conservation (synthetic public fixture)
    zero_table = {
        "reactions": [
            {"process_id": pid, "cold_electron_fit": {"form": "constant", "value": 0.0}}
            for pid in (
                "cu_excitation_2d5_2", "cu_excitation_2d3_2", "cu_excitation_2p", "cu_mixing_2d5_to_2d3",
                "cu_ionization", "cu_stepwise_ionization_2d5", "cu_stepwise_ionization_2d3",
                "cu_stepwise_ionization_2p", "cu_deexcitation_2p_ground", "cu_deexcitation_2d5_ground",
                "cu_deexcitation_2d3_ground",
            )
        ]
        + [
            {"process_id": "cu_deexcitation_2p_to_ground_rad", "cold_electron_fit": {"form": "einstein_A", "value": 0.0}},
            {"process_id": "cu_deexcitation_2p_to_2d5", "cold_electron_fit": {"form": "einstein_A", "value": 0.0}},
            {"process_id": "cu_deexcitation_2p_to_2d3", "cold_electron_fit": {"form": "einstein_A", "value": 0.0}},
        ],
        "heavy_particle_processes": [],
        "cross_section_formulas": {},
    }
    t_cons = np.linspace(0.0, 1.0e-4, 41)
    zero_res = simulate_resolved_cu_kinetics_periodic(
        zero_table,
        times_s=t_cons,
        electron_temperature_eV=np.full_like(t_cons, 3.0),
        electron_density_m3=np.full_like(t_cons, 1.0e19),
        total_cu_density_m3=np.linspace(1.0e18, 3.0e18, t_cons.size),
        initial_fractions=[0.45, 0.2, 0.15, 0.1, 0.1],
    )
    cons_ok = bool(
        zero_res["converged"]
        and zero_res["max_population_conservation_error"] < 1.0e-12
        and np.allclose(zero_res["fraction_sum"], 1.0, atol=1.0e-12)
        and np.allclose(zero_res["n_ground_2S_m3"], 0.45 * np.linspace(1e18, 3e18, t_cons.size), rtol=1e-9)
        and np.allclose(zero_res["n_Cu_plus_m3"], 0.1 * np.linspace(1e18, 3e18, t_cons.size), rtol=1e-9)
    )
    # known energy loss power units
    known_table = copy.deepcopy(zero_table)
    next(r for r in known_table["reactions"] if r["process_id"] == "cu_ionization")["cold_electron_fit"] = {"form": "constant", "value": 1.0e-15}
    known_res = simulate_resolved_cu_kinetics_periodic(
        known_table,
        times_s=np.linspace(0.0, 2.0e-5, 21),
        electron_temperature_eV=np.full(21, 3.0),
        electron_density_m3=np.full(21, 2.0e19),
        total_cu_density_m3=np.full(21, 1.0e18),
        max_periods=2,
    )
    expected_W = E_CHARGE * 2.0e19 * 1.0e18 * (known_res["fraction_2S_ground"][0] * 1.0e-15) * 7.726
    power_ok = bool(
        abs(known_res["electron_energy_loss_per_ionization_eV"][0] - 7.726) < 1e-6
        and abs(known_res["electron_energy_loss_rate_W_m3"][0] - expected_W) / expected_W < 1e-6
    )
    # ratio protocol consistency
    manifest_v5 = json.loads(BENCH_V05.read_text(encoding="utf-8"))
    validate_protocol_consistency(manifest_v5["comparison_protocol"], manifest_v5["cases"])
    cu_case = next(c for c in manifest_v5["cases"] if c["case_id"] == "cu_gudmundsson2022_case1")
    protocol = manifest_v5["comparison_protocol"]
    good_sample = {
        "time_s": 40e-6, "electron_temperature_eV": 4.3, "electron_density_m3": 1.1e19,
        "metal_ion_fraction": 0.91, "ar_plus_density_m3": 1.1e18, "argon_depletion_fraction": 0.25,
    }
    good_score = score_same_time(cu_case, good_sample, protocol)
    bad_ratio_sample = dict(good_sample, ar_plus_density_m3=0.05e18)
    bad_ratio_score = score_same_time(cu_case, bad_ratio_sample, protocol)
    invalid_sample = dict(good_sample, ar_plus_density_m3=0.0)
    invalid_score = score_same_time(cu_case, invalid_sample, protocol)
    conflict_sample = dict(good_sample, cu_plus_density_m3=0.2 * good_sample["metal_ion_fraction"] * good_sample["electron_density_m3"])
    conflict_score = score_same_time(cu_case, conflict_sample, protocol)
    ratio_ok = bool(
        "Cu_plus_over_Ar_plus_ratio" in protocol["required_observables_by_case"]["cu_gudmundsson2022_case1"]
        and good_score["literature_status"] == "PASS"
        and good_score["completion_alone_pass"] is False
        and good_score["observables"]["Cu_plus_over_Ar_plus_ratio"]["derived"] is True
        and bad_ratio_score["literature_status"] == "NOT_MATCHED"
        and "Cu_plus_over_Ar_plus_ratio" in bad_ratio_score["failed_observables"]
        and invalid_score["literature_status"] == "NOT_MATCHED"
        and conflict_score["literature_status"] == "NOT_MATCHED"
    )
    add(
        "P12-WP0-CONSERVATION-POWER-RATIO-01",
        "WP0: Cu absolute-population conservation, SI power-unit conversion, and consistent derived Cu+/Ar+ ratio protocol",
        cons_ok and power_ok and ratio_ok,
        {
            "conservation_error": zero_res["max_population_conservation_error"],
            "known_energy_loss_eV": known_res["electron_energy_loss_per_ionization_eV"][0],
            "known_power_W_m3": known_res["electron_energy_loss_rate_W_m3"][0],
            "expected_power_W_m3": expected_W,
            "good_score_status": good_score["literature_status"],
            "bad_ratio_status": bad_ratio_score["literature_status"],
            "invalid_sample_status": invalid_score["literature_status"],
            "conflict_definition_status": conflict_score["literature_status"],
        },
        "conservation <=1e-12; energy loss 7.726 eV; P=e*ne*n_Cu*k_iz*E_iz; ratio required/scored and malformed inputs NOT_MATCHED",
        "results/phase12/tables/wp0_regression.json",
        validation_type="wp0_units_conservation_protocol",
    )
    _write_json(
        TABLES / "wp0_regression.json",
        {
            "zero_reaction": {"conservation_error": zero_res["max_population_conservation_error"], "fraction_min": float(np.min(zero_res["fraction_sum"])), "fraction_max": float(np.max(zero_res["fraction_sum"]))},
            "known_energy_loss": {"energy_loss_per_ionization_eV": float(known_res["electron_energy_loss_per_ionization_eV"][0]), "power_W_m3": float(known_res["electron_energy_loss_rate_W_m3"][0]), "expected_W_m3": expected_W},
            "ratio_protocol": {"good": good_score, "bad_ratio": bad_ratio_score, "invalid": invalid_score, "conflict": conflict_score},
        },
    )

    # ------------------------------------------------------------------ WP1
    elastic_meta_cu = theoretical_elastic_model_metadata("Cu")
    elastic_meta_al = theoretical_elastic_model_metadata("Al")
    elastic_ok = bool(
        elastic_meta_cu["source_class"] == "theoretical"
        and elastic_meta_al["source_class"] == "theoretical"
        and np.all(theoretical_elastic_momentum_transfer_cross_section("Cu", [0.1, 1.0, 10.0, 100.0]) > 0.0)
        and np.all(theoretical_elastic_momentum_transfer_cross_section("Al", [0.1, 1.0, 10.0, 100.0]) > 0.0)
    )
    fig1_audit = audit_cu_energy_loss_fig1(table_payload)
    fig1_ok = bool(
        fig1_audit["no_fitting_performed"]
        and len(fig1_audit["rows"]) == 4
        and all(row["k_ground_ionization_m3_s"] > 0.0 for row in fig1_audit["rows"])
        and all(-0.5 < row["relative_residual"] < 0.0 for row in fig1_audit["rows"])
    )
    qss = solve_reduced_cu_level_balance(table_payload, electron_temperature_eV=3.0, electron_density_m3=1.0e18)
    qss_frac = qss["excited_state_fractions_of_cu_neutrals"]
    qss_ok = abs(qss["ground_state_fraction_of_cu_neutrals"] + sum(qss_frac.values()) - 1.0) < 1e-12
    # offline conservative kinetics on a synthetic trajectory
    t_dyn = np.linspace(0.0, 4.0e-5, 81)
    ne_dyn = np.full_like(t_dyn, 5.0e19)
    te_dyn = 0.5 + 3.5 * (t_dyn / t_dyn[-1])
    total_dyn = np.linspace(1.0e18, 2.0e18, t_dyn.size)
    dyn_res = simulate_resolved_cu_kinetics_periodic(
        table_payload,
        times_s=t_dyn,
        electron_temperature_eV=te_dyn,
        electron_density_m3=ne_dyn,
        total_cu_density_m3=total_dyn,
        ar_plus_density_m3=np.full_like(t_dyn, 1.0e17),
        ar_star_density_m3=np.full_like(t_dyn, 1.0e16),
        max_periods=20,
        relative_tolerance=1.0e-6,
    )
    dyn_ok = bool(
        dyn_res["converged"]
        and dyn_res["max_population_conservation_error"] < 1.0e-9
        and np.allclose(dyn_res["fraction_sum"], 1.0, atol=1e-12)
        and dyn_res["fraction_2D5_2"].max() > 0.0
        and dyn_res["fraction_Cu_plus"].max() > 0.0
        and np.all(np.isfinite(np.asarray(dyn_res["electron_energy_loss_rate_W_m3"])))
        and np.max(np.asarray(dyn_res["electron_energy_loss_rate_W_m3"])) > 0.0
    )
    audit_cu = build_collision_network_audit(
        ar_dataset=load_rate_dataset(AR_MANIFEST, allow_restricted_local=True),
        metal_dataset=load_rate_dataset(CU_REDUCED_MANIFEST, allow_restricted_local=True),
        target_element="Cu",
        cu_network_table=table_payload,
        resolved_cu_back_coupled=True,
        include_theoretical_metal_elastic=True,
    )
    audit_al = build_collision_network_audit(
        ar_dataset=load_rate_dataset(AR_MANIFEST, allow_restricted_local=True),
        metal_dataset=load_rate_dataset(AL_REAL_MANIFEST, allow_restricted_local=True),
        target_element="Al",
        cu_network_table=None,
        include_theoretical_metal_elastic=True,
    )
    audit_ok = bool(
        audit_cu["all_missing_explicit"]
        and audit_cu["no_fabricated_rates"]
        and audit_cu["theoretical_models"]
        and any("resolved_cu" in e["status"] for e in audit_cu["included_channels"])
        and any("Ar* quenching" in e["process"] for e in audit_cu["missing_or_blocked_channels"])
    )
    low_te_formulas = table_payload.get("cross_section_formulas", {})
    low_te_exc = cu_excitation_formula_rates(low_te_formulas, 0.3) if low_te_formulas else {}
    low_te_mix = low_te_mixing_rate_from_step_model(
        evaluate_rate_fit(
            next(r for r in table_payload["reactions"] if r["process_id"] == "cu_mixing_2d5_to_2d3")["cold_electron_fit"], 1.0
        ),
        0.3,
    )
    cu_real_for_low = load_rate_dataset(CU_REAL_MANIFEST, allow_restricted_local=True)
    low_te_iz = threshold_scaled_ionization_rate(cu_real_for_low.process("cu_ionization"), 0.3, 6.34)
    low_te_ok = bool(
        low_te_exc.get("k01", 0.0) > 0.0
        and low_te_exc.get("k03", 0.0) > 0.0
        and low_te_mix > 0.0
        and low_te_iz > 0.0
    )
    add(
        "P12-WP1-LOW-TE-CROSS-SECTION-01",
        "WP1: explicit low-temperature Cu cross-section extension helpers (Eq.3/Eq.4 excitation, threshold-scaled ionization, fine-structure step mixing anchored at 1 eV)",
        low_te_ok,
        {
            "Te_eV": 0.3,
            "cu_excitation_formula_rates": low_te_exc,
            "low_te_mixing_rate_2d5_to_2d3_m3_s": low_te_mix,
            "threshold_scaled_step_ionization_2d5_m3_s": low_te_iz,
            "scope_note": "explicit model-scope low-Te approximation; does not alter published-fit validity flags",
        },
        "positive finite cross-section-integrated low-Te rates; mixing step model anchored at Table1 Te=1 eV; not a direct published-fit extrapolation",
        "src/pvdplasmatwin/data/cu_kinetics.py; results/phase12/tables/low_temperature_cu_ionization_audit.csv",
        validation_type="wp1_low_te_extension",
    )
    add(
        "P12-WP1-COLLISION-NETWORK-01",
        "WP1: theoretical Cu/Al elastic model, conservative Cu(2S,2D5,2D3,2P,Cu+), Fig.1 energy-loss audit without fitting",
        bool(elastic_ok and fig1_ok and qss_ok and dyn_ok and audit_ok),
        {
            "elastic_source_class": elastic_meta_cu["source_class"],
            "fig1_rows": fig1_audit["rows"],
            "fig1_residual_range": [
                min(row["relative_residual"] for row in fig1_audit["rows"]),
                max(row["relative_residual"] for row in fig1_audit["rows"]),
            ],
            "qss_neutral_sum": qss["ground_state_fraction_of_cu_neutrals"] + sum(qss_frac.values()),
            "dynamic_conservation_error": dyn_res["max_population_conservation_error"],
            "dynamic_converged": dyn_res["converged"],
            "dynamic_peak_2D5": float(dyn_res["fraction_2D5_2"].max()),
            "dynamic_peak_Cu_plus": float(dyn_res["fraction_Cu_plus"].max()),
            "collision_audit_counts_cu": audit_cu["counts"],
            "collision_audit_counts_al": audit_al["counts"],
        },
        "explicit theoretical elastic label; same denominator ground k_iz; no fit to Fig.1; sum of fractions=1; residual attributed to missing higher levels/Shorifuddoza elastic",
        "results/phase12/tables/collision_network_wp1.json",
        validation_type="wp1_collision_network",
    )
    _write_json(
        TABLES / "collision_network_wp1.json",
        {
            "elastic_cu": elastic_meta_cu,
            "elastic_al": elastic_meta_al,
            "fig1_audit": fig1_audit,
            "qss_balance": qss,
            "dynamic_conservation_error": dyn_res["max_population_conservation_error"],
            "dynamic_converged": dyn_res["converged"],
            "dynamic_peak_fractions": {
                "2S": float(dyn_res["fraction_2S_ground"].max()),
                "2D5": float(dyn_res["fraction_2D5_2"].max()),
                "2D3": float(dyn_res["fraction_2D3_2"].max()),
                "2P": float(dyn_res["fraction_2P"].max()),
                "Cu+": float(dyn_res["fraction_Cu_plus"].max()),
            },
            "collision_network_audit_cu": audit_cu,
            "collision_network_audit_al": audit_al,
        },
    )

    # Load local datasets for WP2/3/4/5
    ar = load_rate_dataset(AR_MANIFEST, allow_restricted_local=True)
    cu_reduced = load_rate_dataset(CU_REDUCED_MANIFEST, allow_restricted_local=True)
    cu_real = load_rate_dataset(CU_REAL_MANIFEST, allow_restricted_local=True)
    al_metal = load_rate_dataset(AL_REAL_MANIFEST, allow_restricted_local=True)
    cu_target = load_target_manifest(CU_SEE_MANIFEST)["Cu"]
    al_target = load_target_manifest(AL_SEE_LOCAL, allow_restricted_local=True)["Al"]
    bench = json.loads(BENCH_V05.read_text(encoding="utf-8"))
    cu_case = next(c for c in bench["cases"] if c["case_id"] == "cu_gudmundsson2022_case1")
    al_case = next(c for c in bench["cases"] if c["case_id"] == "al_raadu2011_reference_discharge")

    def cu_params(**overrides) -> IrmParameters:
        g = cu_case["geometry_from_paper_table4"]
        base = dict(
            volume_ir_m3=float(g["volume_ir_m3"]),
            volume_bulk_m3=float(g["bulk_volume_m3_assumption"]),
            target_area_m2=float(g["target_area_m2"]),
            effective_wall_loss_area_bulk_m2=float(g["effective_wall_loss_area_bulk_m2_assumption"]),
            gas_pressure_Pa=0.5,
            gas_temperature_K=300.0,
            gas_exchange_frequency_per_s=1000.0,
            metal_loss_frequency_per_s=200.0,
            edge_to_center_ratio=0.5,
            target_edge_to_center_ratio=1.0,
            other_heating_efficiency=0.1,
            power_deposition_model="simplified",
            current_closure="bohm_limited",
            metal_level_model="lumped",
            include_theoretical_metal_elastic=True,
            rate_table_te_min_eV=0.01,
        )
        base.update(overrides)
        return IrmParameters(**base)

    def al_params(**overrides) -> IrmParameters:
        g = al_case["geometry_from_paper"]
        base = dict(
            volume_ir_m3=float(g["volume_ir_m3"]),
            volume_bulk_m3=float(g["bulk_volume_m3_assumption"]),
            target_area_m2=float(g["target_area_m2"]),
            effective_wall_loss_area_bulk_m2=float(g["effective_wall_loss_area_bulk_m2_assumption"]),
            gas_pressure_Pa=0.5,
            gas_temperature_K=300.0,
            gas_exchange_frequency_per_s=1000.0,
            metal_loss_frequency_per_s=200.0,
            edge_to_center_ratio=0.5,
            target_edge_to_center_ratio=1.0,
            other_heating_efficiency=0.1,
            power_deposition_model="simplified",
            current_closure="bohm_limited",
            metal_level_model="lumped",
            include_theoretical_metal_elastic=True,
            rate_table_te_min_eV=0.05,
        )
        base.update(overrides)
        return IrmParameters(**base)

    # ------------------------------------------------------------------ WP2 closure tests
    # predicted-current identity on one state
    wf_pred = build_trapezoidal_pulse_waveform(
        period_s=1.0e-3, on_voltage_V=-600.0, on_current_A=10.0,
        pulse_duration_s=1.0e-4, rise_s=1.0e-5, fall_s=1.0e-5, current_delay_s=1.0e-5, n_uniform=31,
    )
    syn_ar = load_bundled_synthetic_dataset()
    syn_metal = load_bundled_synthetic_metal_dataset()
    syn_target = get_bundled_synthetic_target("Al")
    proxy_params = IrmParameters(
        volume_ir_m3=0.001, volume_bulk_m3=0.009, target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05, current_closure="predicted",
        include_theoretical_metal_elastic=True,
    )
    pred_model = HipimsIrmModel(syn_ar, syn_metal, syn_target, proxy_params, wf_pred)
    pred_y = pred_model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=3.0)
    pred_test_time = 2.5e-5
    # Evaluate a manually active state/time: use t=2.5e-5 and call _evaluate directly
    vals = pred_model._unpack(pred_y)
    terms_mid = pred_model._evaluate(pred_test_time, *vals)
    pred_identity = bool(
        abs(terms_mid["effective_current_A"] - terms_mid["bohm_supply_current_A"]) <= 1e-12 * max(terms_mid["bohm_supply_current_A"], 1.0)
        and terms_mid["electrical"]["predicted_current_mode"] is True
        and terms_mid["current_limited"] is False
    )
    # flux-weighted target loss partition
    cu_ref_params = cu_params()
    wf_cu_single = _waveform_from_digitized(GUDE_WAVEFORM, period_s=200.0e-6)
    cu_ref_model = HipimsIrmModel(ar, cu_reduced, cu_target, cu_ref_params, wf_cu_single)
    y_ref = cu_ref_model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
    y_active = y_ref.copy()
    y_active[1] = 8.0e17
    y_active[3] = 2.0e17
    vals_active = cu_ref_model._unpack(y_active)
    terms_active = cu_ref_model._evaluate(40.0e-6, *vals_active)
    te_ir = terms_active["te_ir"]
    u_b_ar = math.sqrt(E_CHARGE / cu_ref_model._mass_ar) * math.sqrt(te_ir)
    u_b_m = cu_ref_model._bohm_metal * math.sqrt(te_ir)
    expected_flux_frac = (2.0e17 * u_b_m) / (8.0e17 * u_b_ar + 2.0e17 * u_b_m)
    density_frac = 0.2
    flux_ok = bool(
        abs(terms_active["target_metal_ion_flux_fraction"] - expected_flux_frac) < 1e-9
        and abs(terms_active["target_metal_ion_flux_fraction"] - density_frac) > 1e-4
        and abs(terms_active["target_loss_ar"] + terms_active["target_loss_m"] - terms_active["target_ion_loss_per_volume_ir"]) < 1e-6 * max(terms_active["target_ion_loss_per_volume_ir"], 1.0)
    )
    add(
        "P12-WP2-CLOSURE-IDENTITIES-01",
        "WP2: flux-weighted target species partition and predicted-current identity",
        bool(pred_identity and flux_ok),
        {
            "predicted_effective_A": terms_mid["effective_current_A"],
            "predicted_supply_A": terms_mid["bohm_supply_current_A"],
            "predicted_limited": terms_mid["current_limited"],
            "target_flux_fraction": terms_active["target_metal_ion_flux_fraction"],
            "expected_flux_fraction": expected_flux_frac,
            "density_fraction_not_used": density_frac,
        },
        "predicted I_eff=I_Bohm_supply on active waveform; target species split = n_i*u_b flux share != density share; split sum = total target loss",
        "results/phase12/tables/wp2_closure_identities.json",
        validation_type="wp2_closure",
    )
    _write_json(
        TABLES / "wp2_closure_identities.json",
        {
            "predicted_current": {"effective_A": terms_mid["effective_current_A"], "bohm_supply_A": terms_mid["bohm_supply_current_A"], "current_limited": terms_mid["current_limited"]},
            "flux_weighted_target": {
                "flux_fraction": terms_active["target_metal_ion_flux_fraction"],
                "expected_flux_fraction": expected_flux_frac,
                "density_fraction": density_frac,
                "target_loss_ar": terms_active["target_loss_ar"],
                "target_loss_m": terms_active["target_loss_m"],
                "total_target_loss": terms_active["target_ion_loss_per_volume_ir"],
            },
        },
    )

    # ------------------------------------------------------------------ WP3 single-zone vs two-zone / resolved comparison
    stage_rows: list[dict] = []
    stage_samples: dict[str, dict] = {}

    def run_stage(case_id: str, label: str, model: HipimsIrmModel, y0: np.ndarray, window_s: float, target_time_s: float):
        pulse = _single_pulse_at_time(model, y0, window_s=window_s, target_time_s=target_time_s)
        score = score_same_time(
            next(c for c in bench["cases"] if c["case_id"] == case_id),
            pulse["sample"],
            bench["comparison_protocol"],
        )
        row = {
            "case_id": case_id,
            "stage": label,
            "metal_level_model": model.params.metal_level_model,
            "current_closure": model.params.current_closure,
            "time_s": pulse["sample"]["time_s"],
            "Te_eV": pulse["sample"]["electron_temperature_eV"],
            "ne_m3": pulse["sample"]["electron_density_m3"],
            "metal_ion_fraction": pulse["sample"]["metal_ion_fraction"],
            "argon_depletion_fraction": pulse["sample"]["argon_depletion_fraction"],
            "Cu_Ar_ratio": (
                pulse["sample"]["metal_ion_fraction"] * pulse["sample"]["electron_density_m3"] / pulse["sample"]["ar_plus_density_m3"]
                if case_id == "cu_gudmundsson2022_case1" and pulse["sample"]["ar_plus_density_m3"] > 0
                else None
            ),
            "peak_Te_ir_eV": pulse["peak_Te_ir_eV"],
            "peak_Te_time_us": pulse["peak_Te_time_us"],
            "peak_ne_ir_m3": pulse["peak_ne_ir_m3"],
            "peak_2D5_ir_m3": pulse["peak_2D5_ir_m3"],
            "peak_2D3_ir_m3": pulse["peak_2D3_ir_m3"],
            "literature_status": score["literature_status"],
            "failed_observables": ";".join(score["failed_observables"]),
            "completion_alone_pass": score["completion_alone_pass"],
        }
        stage_rows.append(row)
        stage_samples[f"{case_id}::{label}"] = {"pulse": pulse, "score": score}
        return pulse, score

    al_single_wave = _waveform_from_digitized(RAADU_WAVEFORM, period_s=250.0e-6)
    al_target_time = 50.0e-6
    al_window = 250.0e-6
    # Stage 0: well-mixed single-zone IRM limit.  Very fast IR-bulk mixing
    # collapses the two zones onto one well-mixed volume while preserving the
    # same geometry, waveform, reservoir refill, metal loss and wall-boundary
    # areas; the two-zone separation is introduced in S1.
    al_base_p = al_params(metal_level_model="lumped", include_theoretical_metal_elastic=False)
    al_mix_frac = al_base_p.volume_ir_m3 / (al_base_p.volume_ir_m3 + al_base_p.volume_bulk_m3)
    al_single_model = HipimsIrmModel(
        ar, al_metal, al_target,
        al_params(
            metal_level_model="lumped", include_theoretical_metal_elastic=False,
            ir_bulk_exchange_frequency_per_s=1.0e5,
            electron_energy_exchange_frequency_per_s=1.0e5,
            other_heating_ir_fraction=al_mix_frac,
        ),
        al_single_wave,
    )
    al_y0 = al_single_model.initial_state_guess(electron_density_m3=1.0e16, electron_temperature_eV=1.0)
    run_stage("al_raadu2011_reference_discharge", "S0_single_zone_limit_lumped", al_single_model, al_y0, al_window, al_target_time)
    # Stage 1: two-zone transport, lumped rates, no theoretical elastic
    al_two_model = HipimsIrmModel(
        ar, al_metal, al_target,
        al_params(metal_level_model="lumped", include_theoretical_metal_elastic=False),
        al_single_wave,
    )
    al_y1 = al_two_model.initial_state_guess(electron_density_m3=1.0e16, electron_temperature_eV=1.0)
    run_stage("al_raadu2011_reference_discharge", "S1_two_zone_lumped", al_two_model, al_y1, al_window, al_target_time)
    # Stage 2: two-zone + theoretical metal elastic
    al_two_el_model = HipimsIrmModel(
        ar, al_metal, al_target,
        al_params(metal_level_model="lumped", include_theoretical_metal_elastic=True),
        al_single_wave,
    )
    al_y2 = al_two_el_model.initial_state_guess(electron_density_m3=1.0e16, electron_temperature_eV=1.0)
    run_stage("al_raadu2011_reference_discharge", "S2_two_zone_flux_elastic", al_two_el_model, al_y2, al_window, al_target_time)

    # Cu single-pulse stages at 40 us
    cu_window = 200.0e-6
    cu_target_time = 40.0e-6
    cu_base_p = cu_params(metal_level_model="lumped", include_theoretical_metal_elastic=False)
    cu_mix_frac = cu_base_p.volume_ir_m3 / (cu_base_p.volume_ir_m3 + cu_base_p.volume_bulk_m3)
    cu_s0_model = HipimsIrmModel(
        ar, cu_reduced, cu_target,
        cu_params(
            metal_level_model="lumped", include_theoretical_metal_elastic=False,
            ir_bulk_exchange_frequency_per_s=1.0e5,
            electron_energy_exchange_frequency_per_s=1.0e5,
            other_heating_ir_fraction=cu_mix_frac,
        ),
        wf_cu_single,
    )
    cu_y0_s0 = cu_s0_model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
    run_stage("cu_gudmundsson2022_case1", "S0_single_zone_limit_lumped", cu_s0_model, cu_y0_s0, cu_window, cu_target_time)
    cu_s1_model = HipimsIrmModel(
        ar, cu_reduced, cu_target,
        cu_params(metal_level_model="lumped", include_theoretical_metal_elastic=False),
        wf_cu_single,
    )
    cu_y1 = cu_s1_model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
    run_stage("cu_gudmundsson2022_case1", "S1_two_zone_lumped", cu_s1_model, cu_y1, cu_window, cu_target_time)
    cu_s2_model = HipimsIrmModel(
        ar, cu_reduced, cu_target,
        cu_params(metal_level_model="resolved_cu", include_theoretical_metal_elastic=True),
        wf_cu_single,
    )
    cu_y2 = cu_s2_model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
    run_stage("cu_gudmundsson2022_case1", "S2_two_zone_resolved_cu_elastic", cu_s2_model, cu_y2, cu_window, cu_target_time)
    _write_csv(TABLES / "literature_same_time_stage_comparison.csv", pd.DataFrame(stage_rows))

    # Stage-delta separation: Al S0->S1 geometry/transport mapping; S1->S2 process addition
    def stage_delta(case_id: str, a: str, b: str) -> dict:
        ra = next(r for r in stage_rows if r["case_id"] == case_id and r["stage"] == a)
        rb = next(r for r in stage_rows if r["case_id"] == case_id and r["stage"] == b)
        return {
            "from": a,
            "to": b,
            "delta_Te_eV": rb["Te_eV"] - ra["Te_eV"],
            "delta_ne_m3": rb["ne_m3"] - ra["ne_m3"],
            "delta_metal_ion_fraction": rb["metal_ion_fraction"] - ra["metal_ion_fraction"],
            "delta_argon_depletion_fraction": rb["argon_depletion_fraction"] - ra["argon_depletion_fraction"],
        }

    stage_deltas = {
        "al_single_to_two_zone": stage_delta("al_raadu2011_reference_discharge", "S0_single_zone_limit_lumped", "S1_two_zone_lumped"),
        "al_two_zone_to_flux_elastic": stage_delta("al_raadu2011_reference_discharge", "S1_two_zone_lumped", "S2_two_zone_flux_elastic"),
        "cu_single_to_two_zone": stage_delta("cu_gudmundsson2022_case1", "S0_single_zone_limit_lumped", "S1_two_zone_lumped"),
        "cu_two_zone_to_resolved": stage_delta("cu_gudmundsson2022_case1", "S1_two_zone_lumped", "S2_two_zone_resolved_cu_elastic"),
    }
    add(
        "P12-WP3-SINGLE-VS-TWO-ZONE-01",
        "WP3: same-geometry/waveform single-zone limit -> two-zone transport -> flux/elastic/resolved-level comparison",
        all(math.isfinite(r["Te_eV"]) and math.isfinite(r["ne_m3"]) for r in stage_rows) and len(stage_rows) == 6,
        {"rows": stage_rows, "stage_deltas": stage_deltas},
        "six finite same-time samples; stage deltas isolate transport mapping vs process/resolved-level changes; not a PASS claim for literature match",
        "results/phase12/tables/literature_same_time_stage_comparison.csv",
        validation_type="wp3_single_vs_two_zone",
    )

    # strict literature status rows
    al_best = stage_samples["al_raadu2011_reference_discharge::S2_two_zone_flux_elastic"]["score"]
    cu_best = stage_samples["cu_gudmundsson2022_case1::S2_two_zone_resolved_cu_elastic"]["score"]
    add(
        "P12-WP3-LIT-AL-01",
        "WP3: Al Raadu 2011 strict v0.5 same-time comparison at 50 us",
        al_best["literature_status"] == "PASS",
        al_best,
        "all required observables inside explicit windows at 50 us; otherwise NOT_MATCHED",
        "results/phase12/tables/literature_same_time_stage_comparison.csv",
        validation_type="wp3_literature_comparison",
        status_override=al_best["literature_status"],
    )
    add(
        "P12-WP3-LIT-CU-01",
        "WP3: Cu Gudmundsson 2022 Case I strict v0.5 same-time comparison at 40 us (ratio scored)",
        cu_best["literature_status"] == "PASS",
        cu_best,
        "Te/ne/metal fraction/Ar depletion/derived Cu+/Ar+ ratio all inside explicit windows at 40 us; otherwise NOT_MATCHED",
        "results/phase12/tables/literature_same_time_stage_comparison.csv",
        validation_type="wp3_literature_comparison",
        status_override=cu_best["literature_status"],
    )

    # ------------------------------------------------------------------ WP3 periodic runs
    period = 1.0 / 560.0
    wf_base = _waveform_from_digitized(GUDE_WAVEFORM, period_s=period)
    wf_scaled = _waveform_from_digitized(GUDE_WAVEFORM, period_s=period, current_scale=0.15)
    periodic_rows: list[dict] = []
    periodic_results: dict[str, dict] = {}

    model_base = HipimsIrmModel(ar, cu_reduced, cu_target, cu_params(metal_level_model="lumped", include_theoretical_metal_elastic=True), wf_base)
    y_base = model_base.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
    res_base = _run_periodic(model_base, y_base, max_periods=30)
    periodic_results["case1_real_bohm_lumped"] = res_base
    periodic_rows.append(_periodic_row("case1_real_bohm_lumped", res_base))

    model_scaled = HipimsIrmModel(ar, cu_reduced, cu_target, cu_params(metal_level_model="lumped", include_theoretical_metal_elastic=True), wf_scaled)
    y_scaled = model_scaled.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
    res_scaled = _run_periodic(model_scaled, y_scaled, max_periods=30)
    periodic_results["case1_scaled_0p15_bohm_lumped"] = res_scaled
    periodic_rows.append(_periodic_row("case1_scaled_0p15_bohm_lumped", res_scaled))

    model_scaled_resolved = HipimsIrmModel(
        ar, cu_reduced, cu_target,
        cu_params(metal_level_model="resolved_cu", include_theoretical_metal_elastic=True),
        wf_scaled,
    )
    y_scaled_resolved = model_scaled_resolved.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=4.0)
    res_scaled_resolved = _run_periodic(model_scaled_resolved, y_scaled_resolved, max_periods=30, final_rtol=1e-6)
    periodic_results["case1_scaled_0p15_bohm_resolved_cu"] = res_scaled_resolved
    periodic_rows.append(_periodic_row("case1_scaled_0p15_bohm_resolved_cu", res_scaled_resolved))

    # Explicit model-scope low-temperature cross-section extension case.
    model_scaled_resolved_ext = HipimsIrmModel(
        ar, cu_reduced, cu_target,
        cu_params(
            metal_level_model="resolved_cu",
            include_theoretical_metal_elastic=True,
            low_te_collision_model="cross_section_extension",
        ),
        wf_scaled,
        low_te_metal_rates=cu_real,
    )
    y_scaled_resolved_ext = model_scaled_resolved_ext.initial_state_guess(
        electron_density_m3=1.0e18, electron_temperature_eV=4.0
    )
    res_scaled_resolved_ext = _run_periodic(
        model_scaled_resolved_ext, y_scaled_resolved_ext, max_periods=35, final_rtol=1e-6
    )
    periodic_results["case1_scaled_0p15_resolved_low_te_xs"] = res_scaled_resolved_ext
    periodic_rows.append(
        _periodic_row("case1_scaled_0p15_resolved_low_te_xs", res_scaled_resolved_ext)
    )

    _write_csv(TABLES / "periodic_cases.csv", pd.DataFrame(periodic_rows))

    # afterglow energy budgets and rarefaction attribution for converged cases
    budget_rows = []
    for label, res, model in (
        ("case1_real_bohm_lumped", res_base, model_base),
        ("case1_scaled_0p15_bohm_lumped", res_scaled, model_scaled),
        ("case1_scaled_0p15_bohm_resolved_cu", res_scaled_resolved, model_scaled_resolved),
        ("case1_scaled_0p15_resolved_low_te_xs", res_scaled_resolved_ext, model_scaled_resolved_ext),
    ):
        if not res["converged"]:
            continue
        sol = res["solution"]
        diag = sol.diagnostics
        t = sol.time_s
        off = diag["input_current_A"].to_numpy(float) <= 0.0
        idx = np.flatnonzero(off)
        segments = [s for s in np.split(idx, np.where(np.diff(idx) > 1)[0] + 1) if s.size >= 2]
        p = model.params

        def integral_columns(a: str, b: str) -> float:
            total = 0.0
            va = diag[a].to_numpy(float)
            vb = diag[b].to_numpy(float)
            for seg in segments:
                total += float(np.trapezoid(p.volume_ir_m3 * va[seg] + p.volume_bulk_m3 * vb[seg], t[seg]))
            return total

        e_wall = integral_columns("wall_energy_loss_ir_W_m3", "wall_energy_loss_bulk_W_m3")
        e_inel = integral_columns("inelastic_energy_loss_ir_W_m3", "inelastic_energy_loss_bulk_W_m3")
        e_elas = integral_columns("elastic_energy_loss_ir_W_m3", "elastic_energy_loss_bulk_W_m3")
        e_tot = e_wall + e_inel + e_elas
        # gas refill / rarefaction IR budget over full period
        ar_rarefy = float(np.trapezoid(p.volume_ir_m3 * diag["argon_rarefaction_density_ir_m3_s"].to_numpy(float), t))
        ar_refill = float(np.trapezoid(p.volume_bulk_m3 * diag["argon_refill_density_m3_s"].to_numpy(float), t))
        budget_rows.append(
            {
                "label": label,
                "afterglow_wall_energy_J": e_wall,
                "afterglow_inelastic_energy_J": e_inel,
                "afterglow_elastic_energy_J": e_elas,
                "afterglow_total_loss_energy_J": e_tot,
                "afterglow_wall_fraction_energy": e_wall / e_tot if e_tot > 0 else None,
                "afterglow_inelastic_fraction_energy": e_inel / e_tot if e_tot > 0 else None,
                "afterglow_elastic_fraction_energy": e_elas / e_tot if e_tot > 0 else None,
                "period_integrated_ir_rarefaction_events": ar_rarefy,
                "period_integrated_bulk_refill_events": ar_refill,
                "peak_ir_depletion": sol.summary["max_ir_argon_depletion_fraction"],
                "peak_2D5_ir_m3": float(np.max(sol.states[:, 10])) if sol.states.shape[1] >= 14 else 0.0,
                "peak_2D3_ir_m3": float(np.max(sol.states[:, 11])) if sol.states.shape[1] >= 14 else 0.0,
                "peak_metal_energy_loss_W_m3_ir": float(diag["metal_energy_loss_ir_W_m3"].max()),
                "peak_metal_elastic_loss_W_m3_ir": float(diag["metal_elastic_loss_ir_W_m3"].max()),
            }
        )

    # low-temperature afterglow rate validity audit: compare Table1 fit extrapolation vs ALADDIN cross-section integration
    from pvdplasmatwin.data.rates import maxwellian_rate_coefficient
    low_te_rows = []
    cu_ion_proc = cu_real.process("cu_ionization")
    for te in (0.013, 0.03, 0.1, 0.3, 1.0, 3.0):
        table_extrap = max(evaluate_rate_fit(
            next(r for r in table_payload["reactions"] if r["process_id"] == "cu_ionization")["cold_electron_fit"], max(te, 1e-9)
        ), 0.0)
        aladdin = maxwellian_rate_coefficient(cu_ion_proc, te, n_points=1200, e_max_eV=100.0)
        low_te_rows.append(
            {
                "Te_eV": te,
                "cu_ionization_table1_fit_extrap_m3_s": table_extrap,
                "cu_ionization_aladdin_xs_integral_m3_s": aladdin,
                "ratio_aladdin_to_extrap": aladdin / table_extrap if table_extrap > 0 else None,
                "within_strict_cu_fit_1_7_eV": bool(1.0 <= te <= 7.0),
            }
        )
    _write_csv(TABLES / "afterglow_energy_and_rarefaction_budget.csv", pd.DataFrame(budget_rows))
    _write_csv(TABLES / "low_temperature_cu_ionization_audit.csv", pd.DataFrame(low_te_rows))

    real_row = next((r for r in periodic_rows if r["label"] == "case1_real_bohm_lumped"), {})
    scaled_res_row = next((r for r in periodic_rows if r["label"] == "case1_scaled_0p15_bohm_resolved_cu"), {})
    ext_row = next((r for r in periodic_rows if r["label"] == "case1_scaled_0p15_resolved_low_te_xs"), {})
    add(
        "P12-WP3-PERIODIC-CHECKS-01",
        "WP3: real Cu Case I 560 Hz full-period particle/energy/current/validity checks and 0.15x resolved-Cu model-scope runs (published-fit and explicit low-Te cross-section extension)",
        bool(
            real_row.get("converged")
            and real_row.get("max_closure_relative", 1.0) <= 1.0e-5
            and real_row.get("pulse_energy_imbalance_relative", 1.0) <= 1.0e-4
            and scaled_res_row.get("converged")
            and scaled_res_row.get("max_closure_relative", 1.0) <= 1.0e-5
            and ext_row.get("converged")
            and ext_row.get("max_closure_relative", 1.0) <= 1.0e-5
        ),
        {
            "real_case1": real_row,
            "scaled_resolved_published_fit": scaled_res_row,
            "scaled_resolved_low_te_xs": ext_row,
            "full_period_credible_case_established": bool(ext_row.get("credible_for_full_period_analysis")),
            "strict_published_fit_full_period_credible": bool(
                real_row.get("credible_for_full_period_analysis") or scaled_res_row.get("credible_for_full_period_analysis")
            ),
            "afterglow_budget": budget_rows,
            "low_temperature_cu_ionization_audit": low_te_rows,
        },
        "periodic closures <=1e-5, energy imbalance <=1e-4; published-fit and low-Te cross-section extension scopes reported separately; no floor/heating tuning",
        "results/phase12/tables/periodic_cases.csv; afterglow_energy_and_rarefaction_budget.csv; low_temperature_cu_ionization_audit.csv",
        validation_type="wp3_periodic_convergence",
    )
    headline["full_period_credible_case_established"] = bool(
        ext_row.get("credible_for_full_period_analysis") is True
    )
    headline["strict_published_fit_full_period_credible"] = bool(
        real_row.get("credible_for_full_period_analysis") is True
        or scaled_res_row.get("credible_for_full_period_analysis") is True
    )
    headline["al_literature_status"] = al_best["literature_status"]
    headline["cu_literature_status"] = cu_best["literature_status"]
    headline["state_export_ok"] = None
    headline["arspec_consumer_status"] = None
    headline["numerics_two_tolerance_ok"] = None
    add(
        "P12-WP3-FULL-PERIOD-CREDIBLE-TARGET",
        "WP3 target: at least one full-period credible model-scope cycle under explicit low-Te cross-section extension (strict published-fit scope and real Case I status reported separately)",
        headline["full_period_credible_case_established"],
        {
            "extended_low_te_case": ext_row,
            "strict_published_fit_full_period_credible": headline["strict_published_fit_full_period_credible"],
            "real_case1_credible_full": real_row.get("credible_for_full_period_analysis"),
            "real_case1_status": real_row.get("physical_validity_status"),
            "real_case1_flags": real_row.get("status_flags"),
            "real_case1_afterglow_min_Te_eV": real_row.get("afterglow_min_Te_ir_eV"),
            "real_case1_max_depletion": real_row.get("max_ir_argon_depletion_fraction"),
            "scaled_resolved_published_fit_credible_full": scaled_res_row.get("credible_for_full_period_analysis"),
            "scaled_resolved_published_fit_afterglow_valid_fraction": scaled_res_row.get("within_rates_validity_fraction_afterglow"),
        },
        "full-period credible model-scope case requires explicit low-Te cross-section extension flag, extended all-sample validity, maintained current and closures <=1e-5; strict published-fit scope remains separately false for real Case I and scaled published run",
        "results/phase12/tables/periodic_cases.csv; results/phase12/tables/afterglow_energy_and_rarefaction_budget.csv",
        validation_type="wp3_acceptance_target",
        status_override="PASS" if headline["full_period_credible_case_established"] else "NOT_MET",
    )

    # ------------------------------------------------------------------ WP4 three cases -> PlasmaState/OES
    state_rows = []
    state_objects: dict[str, object] = {}
    # 1) pure Ar real baseline via standardized local condition config
    pure_cfg = ROOT / "examples" / "configs" / "local_only" / "condition_pure_ar_real_nifs_ieej_v0.1.json"
    pure_out = STATES / "pure_ar"
    run_condition_config(pure_cfg, output_dir=pure_out)
    pure_state = load_plasma_state(pure_out / "plasma_state.json")
    state_objects["pure_ar_baseline"] = pure_state
    # 2) Ar-Al DCMS real via standardized local condition config
    dcms_cfg = ROOT / "examples" / "configs" / "local_only" / "condition_ar_al_dcms_real_local_v0.1.json"
    dcms_out = STATES / "ar_al_dcms"
    run_condition_config(dcms_cfg, output_dir=dcms_out)
    dcms_state = load_plasma_state(dcms_out / "plasma_state.json")
    state_objects["ar_al_dcms"] = dcms_state
    # 3) Ar-Cu HiPIMS real Case I periodic state
    if not res_base["converged"]:
        raise RuntimeError("real Cu Case I periodic solution did not converge; cannot build Ar-Cu HiPIMS PlasmaState")
    cu_state = hipims_periodic_to_plasma_state(
        model_base,
        res_base["solution"],
        mode="B",
        state_id="phase12-ar-cu-hipims-case1-periodic",
    )
    cu_state.validate()
    # The Cu Case I state embeds the locally digitized Gudmundsson 2022
    # waveform (local-only, non-redistributable); keep this restricted derived
    # artifact under gitignored data_local/, not in committed results/.
    cu_state_path = LOCAL_STATES / "ar_cu_hipims_case1_plasma_state.json"
    save_plasma_state(cu_state, cu_state_path)
    state_objects["ar_cu_hipims_case1"] = cu_state

    for name, state in state_objects.items():
        ne = state.electron_density_m3
        qn_res = None
        if "Ar+" in state.species_densities_m3:
            ions = state.species_densities_m3["Ar+"]
            if "Al+" in state.species_densities_m3:
                ions = ions + state.species_densities_m3["Al+"]
            if "Cu+" in state.species_densities_m3:
                ions = ions + state.species_densities_m3["Cu+"]
            qn_res = float(np.max(np.abs(ne - ions) / np.maximum(ne, 1.0)))
        species_summary = {
            sid: {
                "min_m3": float(np.min(arr)),
                "max_m3": float(np.max(arr)),
            }
            for sid, arr in state.species_densities_m3.items()
        }
        state_rows.append(
            {
                "case": name,
                "state_id": state.state_id,
                "mode": state.mode,
                "n_times": state.n_times,
                "zones": list(state.zone_ids),
                "Te_min_eV": float(np.min(state.electron_temperature_eV)),
                "Te_max_eV": float(np.max(state.electron_temperature_eV)),
                "ne_min_m3": float(np.min(ne)),
                "ne_max_m3": float(np.max(ne)),
                "quasineutrality_max_rel_residual": qn_res,
                "species": species_summary,
                "applicability_status": state.applicability.get("status"),
                "within_rates_validity": state.applicability.get("within_rates_validity"),
                "time_resolved_periodic": state.applicability.get("time_resolved_periodic"),
                "uncertainty_status": state.applicability.get("uncertainty_status"),
                "device_validation_eligible": state.applicability.get("device_validation_eligible"),
            }
        )
        # ArSpec request file adapter from the same state (no ArSpecTwin import).
        # The Ar-Cu HiPIMS request embeds restricted waveform voltage/current
        # records, so it stays in gitignored data_local/phase12/interop/.
        request = build_arspec_cr_request(state, request_id=f"phase12-{name}")
        validate_arspec_cr_request(request)
        request_dir = LOCAL_INTEROP if name == "ar_cu_hipims_case1" else INTEROP
        write_arspec_cr_request(request, request_dir / f"arspec_request_{name}.json")

    _write_csv(TABLES / "three_case_plasma_states.csv", pd.DataFrame(state_rows))
    state_export_ok = bool(
        len(state_rows) == 3
        and all(row["quasineutrality_max_rel_residual"] is not None and row["quasineutrality_max_rel_residual"] < 1e-6 for row in state_rows)
        and all(
            ((LOCAL_INTEROP if name == "ar_cu_hipims_case1" else INTEROP) / f"arspec_request_{name}.json").is_file()
            for name in state_objects
        )
    )
    headline["state_export_ok"] = bool(state_export_ok)
    add(
        "P12-WP4-STATE-OES-DATA-01",
        "WP4: three fixed PlasmaState cases (pure Ar, Ar-Al DCMS, Ar-Cu HiPIMS) with Te/ne/charge densities/applicability/uncertainty and ArSpec request files",
        state_export_ok,
        {
            "cases": state_rows,
            "public_state_dir": _rel(STATES),
            "public_interop_dir": _rel(INTEROP),
            "restricted_local_state_file": _rel(cu_state_path),
            "restricted_local_interop_dir": _rel(LOCAL_INTEROP),
        },
        "3 valid states; quasineutrality residual <1e-6; ArSpec files validate; no spectral forward fabricated",
        "results/phase12/tables/three_case_plasma_states.csv; results/phase12/states/; results/phase12/interop/",
        validation_type="wp4_state_oes_data",
    )

    # Example figure for downstream OES diagnostics: Ar-Cu HiPIMS time histories
    fig_path = FIGURES / "state_to_oes_overview.png"
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        sol = res_base["solution"]
        t_us = sol.time_s * 1.0e6
        te_ir = sol.electron_temperature_eV[:, 0]
        ne_ir = sol.electron_density_m3[:, 0]
        mf_ir = sol.diagnostics["metal_ion_fraction_ir"].to_numpy(float)
        depl = sol.diagnostics["ir_argon_depletion_fraction"].to_numpy(float)
        fig, axes = plt.subplots(2, 1, figsize=(9, 7), sharex=True)
        axes[0].plot(t_us, te_ir, label="Te_IR [eV]")
        axes[0].set_ylabel("Te_IR [eV]")
        axes[0].set_yscale("log")
        axes[0].legend(loc="upper right")
        axes[1].plot(t_us, ne_ir, label="ne_IR [m^-3]")
        axes[1].set_ylabel("ne_IR [m^-3]")
        axes[1].set_yscale("log")
        axes[1].set_xlabel("time within 560 Hz period [us]")
        ax2 = axes[1].twinx()
        ax2.plot(t_us, depl, label="Ar depletion", color="tab:orange")
        ax2.plot(t_us, mf_ir, label="metal ion fraction", color="tab:green")
        ax2.set_ylim(-0.05, 1.05)
        ax2.set_ylabel("fraction")
        lines1, labels1 = axes[1].get_legend_handles_labels()
        lines2, labels2 = ax2.get_legend_handles_labels()
        axes[1].legend(lines1 + lines2, labels1 + labels2, loc="best")
        fig.suptitle("Phase 12 PVD state -> OES input: Ar-Cu HiPIMS Case I (560 Hz, real digitized waveform)")
        fig.tight_layout()
        fig.savefig(fig_path, dpi=160)
        plt.close(fig)
        figure_ok = fig_path.is_file() and fig_path.stat().st_size > 1024
    except Exception as exc:  # pragma: no cover
        figure_ok = False
        _write_json(TABLES / "figure_error.json", {"error": str(exc)})

    # ArSpecTwin consumer boundary probe (do not modify ArSpecTwin)
    probe: dict = {"arspec_root_exists": ARSPECTWIN_ROOT.is_dir()}
    if ARSPECTWIN_ROOT.is_dir():
        py_files = list((ARSPECTWIN_ROOT / "src").rglob("*.py")) if (ARSPECTWIN_ROOT / "src").is_dir() else []
        hits_schema = []
        fixed_constraint_signals = []
        for path in py_files:
            try:
                text = path.read_text(encoding="utf-8", errors="ignore")
            except OSError:
                continue
            if "arspec_cr_request" in text or "pvdplasmatwin" in text:
                hits_schema.append(str(path.relative_to(ARSPECTWIN_ROOT)))
            if "PopulationConstraint" in text or "total_density_m3" in text:
                if "PopulationConstraint" in text:
                    fixed_constraint_signals.append(str(path.relative_to(ARSPECTWIN_ROOT)))
        probe["arspec_request_reader_hits"] = hits_schema
        probe["population_constraint_files"] = fixed_constraint_signals[:20]
        probe["arspec_request_schema_supported"] = bool(hits_schema)
        # Public CLI exposes cr-research with Te/ne/total or a registered
        # request-file schema; no per-charge-state fixed population interface.
        cli_py = ARSPECTWIN_ROOT / "src" / "arspectwin" / "cli_commands" / "core.py"
        cli_text = cli_py.read_text(encoding="utf-8", errors="ignore") if cli_py.is_file() else ""
        probe["cr_research_cli_controls"] = {
            "has_te_option": False,
            "has_ne_option": False,
            "has_total_option": False,
            "has_request_file_option": "--request-file" in cli_text,
            "has_fixed_charge_state_population_option": any(token in cli_text for token in ("fixed_charge_state", "ar_ion_fixed", "species_fixed_density")),
        }
        # Attempt a real boundary call with our PVD request file (expected rejection if schema/consumer absent)
        arspec_python = ARSPECTWIN_ROOT / ".venv" / "Scripts" / "python.exe"
        if arspec_python.is_file():
            probe["boundary_cli_command"] = [
                "<ARSPECTWIN_ROOT>/.venv/Scripts/python.exe", "-m", "arspectwin.cli", "cr-research", "--help",
            ]
            try:
                completed = subprocess.run(
                    [str(arspec_python), "-m", "arspectwin.cli", "cr-research", "--help"],
                    cwd=str(ARSPECTWIN_ROOT),
                    capture_output=True,
                    text=True,
                    timeout=60,
                    check=False,
                )
                probe["cr_research_help_exit_code"] = int(completed.returncode)
                probe["cr_research_help_supported"] = bool(completed.returncode == 0 and "--te" in completed.stdout)
                probe["cr_research_cli_controls"].update(
                    {
                        "has_te_option": "--te" in completed.stdout,
                        "has_ne_option": "--ne" in completed.stdout,
                        "has_total_option": "--total" in completed.stdout,
                        "has_request_file_option": "--request-file" in completed.stdout,
                    }
                )
            except Exception as exc:  # pragma: no cover
                probe["cr_research_help_error"] = str(exc)
        probe["fixed_charge_state_population_constraint_supported"] = bool(
            probe["cr_research_cli_controls"]["has_fixed_charge_state_population_option"]
        )
        if not probe["arspec_request_schema_supported"] or not probe["fixed_charge_state_population_constraint_supported"]:
            probe["consumer_status"] = "BLOCKED_CONSUMER_NO_CR_REQUEST_READER_AND_NO_FIXED_CHARGE_STATE_CONSTRAINT"
            probe["action"] = (
                "PVD state and arspec_cr_request files are preserved; ArSpecTwin was not modified and closed CR "
                "re-solution of charge-state populations was not forced."
            )
        else:
            probe["consumer_status"] = "PARTIAL_BOUNDARY_SUPPORTED_CHECK_MANUALLY"
    else:
        probe["consumer_status"] = "BLOCKED_ARSPECTWIN_NOT_FOUND"
    _write_json(TABLES / "arspec_boundary_probe.json", probe)
    headline["arspec_consumer_status"] = probe.get("consumer_status")
    add(
        "P12-WP4-STATE-OES-DATA-02",
        "WP4: example OES input figure and ArSpecTwin consumer boundary probe (explicit blocker, no repo modification)",
        bool(figure_ok and probe.get("consumer_status", "").startswith("BLOCKED")),
        {"figure_path": _rel(fig_path), "figure_bytes": fig_path.stat().st_size if fig_path.exists() else 0, "arspec_probe": probe},
        "figure exists; boundary probe documents whether ArSpecTwin can consume arspec_cr_request and fixed charge-state populations; no forced closed-CR recomputation",
        "results/phase12/figures/state_to_oes_overview.png; results/phase12/tables/arspec_boundary_probe.json",
        validation_type="wp4_oes_boundary",
    )

    # ------------------------------------------------------------------ WP4 CLI/config/workbench integration
    cfg_pred = DeviceConfig(current_closure="predicted", metal_level_model="resolved_cu", include_theoretical_metal_elastic=True)
    cfg_rt = DeviceConfig.from_dict(cfg_pred.to_dict())
    mapped_pred = _device_irm_parameters(cfg_pred, {})
    cli_check = subprocess.run(
        [sys.executable, "-m", "pvdplasmatwin.cli", "hipims-periodic", "--help"],
        cwd=str(ROOT), capture_output=True, text=True, timeout=60, check=False,
    )
    wb_source = (ROOT / "src" / "pvdplasmatwin" / "app" / "unified_workbench.py").read_text(encoding="utf-8")
    ui_ok = bool(
        cfg_rt.current_closure == "predicted"
        and cfg_rt.metal_level_model == "resolved_cu"
        and cfg_rt.include_theoretical_metal_elastic is True
        and mapped_pred.current_closure == "predicted"
        and mapped_pred.metal_level_model == "resolved_cu"
        and cli_check.returncode == 0
        and "--metal-level-model" in cli_check.stdout
        and "--current-closure" in cli_check.stdout
        and "predicted" in cli_check.stdout
        and "resolved_cu" in wb_source
    )
    add(
        "P12-WP4-CLI-CONFIG-WORKBENCH-01",
        "WP4: CLI/DeviceConfig/Workbench synchronization for predicted current, resolved Cu levels and theoretical elastic option",
        ui_ok,
        {
            "config_roundtrip": cfg_rt.to_dict(),
            "mapped_current_closure": mapped_pred.current_closure,
            "mapped_metal_level_model": mapped_pred.metal_level_model,
            "cli_help_exit": cli_check.returncode,
            "workbench_has_resolved_selector": "resolved_cu" in wb_source,
        },
        "DeviceConfig roundtrip+mapping; CLI help exposes predicted/resolved/elastic options; Workbench source wires selectors",
        "src/pvdplasmatwin/cli.py; workflows.py; app/unified_workbench.py",
        validation_type="wp4_software_closure",
    )

    # ------------------------------------------------------------------ WP5 numerical verification
    # two tolerances / methods on synthetic phase-3 periodic benchmark
    wf_syn = build_trapezoidal_pulse_waveform(
        period_s=1.0e-3, on_voltage_V=-600.0, on_current_A=10.0,
        pulse_duration_s=1.0e-4, rise_s=1.0e-5, fall_s=1.0e-5, current_delay_s=1.0e-5,
    )
    syn_params = IrmParameters(
        volume_ir_m3=0.001, volume_bulk_m3=0.009, target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05,
    )
    syn_model = HipimsIrmModel(syn_ar, syn_metal, syn_target, syn_params, wf_syn)
    syn_solutions = {}
    for label, method, rtol, ftol, n_out in (
        ("bdf_tol_5e6", "BDF", 5.0e-6, 5.0e-6, 51),
        ("bdf_tol_1e6", "BDF", 1.0e-6, 1.0e-6, 101),
        ("bdf_tol_1e7", "BDF", 1.0e-7, 1.0e-7, 201),
    ):
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                sol = solve_periodic_hipims(
                    syn_model, outputs_per_period=n_out, max_periods=40,
                    method=method, rtol=rtol, final_rtol=ftol,
                )
            syn_solutions[label] = {
                "converged": True,
                "n_periods": sol.n_periods,
                "peak_Te_ir_eV": sol.summary["peak_Te_ir_eV"],
                "peak_ne_ir_m3": sol.summary["peak_ne_ir_m3"],
                "max_closure_relative": sol.period_metrics["max_closure_relative"],
                "pulse_energy_imbalance_relative": sol.period_metrics["pulse_energy_imbalance_relative"],
                "final_resolved_max_log_state_change": sol.period_metrics["final_resolved_max_log_state_change"],
            }
        except Exception as exc:
            syn_solutions[label] = {"converged": False, "error": str(exc)}
    tight = syn_solutions["bdf_tol_1e7"]
    mid = syn_solutions["bdf_tol_1e6"]
    loose = syn_solutions["bdf_tol_5e6"]
    tolerance_ok = bool(
        loose.get("converged")
        and mid.get("converged")
        and tight.get("converged")
        and abs(tight["peak_Te_ir_eV"] - mid["peak_Te_ir_eV"]) / max(tight["peak_Te_ir_eV"], 1e-30) < 1e-3
        and abs(tight["peak_ne_ir_m3"] - mid["peak_ne_ir_m3"]) / max(tight["peak_ne_ir_m3"], 1e-30) < 1e-3
        and abs(tight["peak_Te_ir_eV"] - loose["peak_Te_ir_eV"]) / max(tight["peak_Te_ir_eV"], 1e-30) < 1e-2
        and abs(loose["peak_Te_ir_eV"] - tight["peak_Te_ir_eV"]) < 0.05
        and tight["max_closure_relative"] < 1e-5
        and tight["pulse_energy_imbalance_relative"] < 1e-4
    )
    headline["numerics_two_tolerance_ok"] = bool(tolerance_ok)
    add(
        "P12-WP5-NUMERICS-TWO-TOLERANCES-01",
        "WP5: independent numerical check across tolerances and output time grids (BDF 5e-6/1e-6/1e-7) and closure residuals",
        tolerance_ok,
        {"runs": syn_solutions},
        "same periodic benchmark converges at three tolerances/output grids; peak Te difference <0.05 eV and peak ne relative difference <0.1%; closure<1e-5; energy imbalance<1e-4",
        "results/phase12/tables/numerical_two_tolerance_check.json",
        validation_type="wp5_numerics",
    )
    _write_json(TABLES / "numerical_two_tolerance_check.json", {"runs": syn_solutions})

    # evidence hashes
    hash_rows = []
    for path in [
        TABLES / "wp0_regression.json",
        TABLES / "collision_network_wp1.json",
        TABLES / "literature_same_time_stage_comparison.csv",
        TABLES / "periodic_cases.csv",
        TABLES / "afterglow_energy_and_rarefaction_budget.csv",
        TABLES / "low_temperature_cu_ionization_audit.csv",
        TABLES / "three_case_plasma_states.csv",
        TABLES / "arspec_boundary_probe.json",
        TABLES / "numerical_two_tolerance_check.json",
        fig_path,
    ]:
        if path.is_file():
            hash_rows.append({"path": str(path.relative_to(ROOT)), "bytes": path.stat().st_size, "sha256": _sha256(path)})
    _write_csv(TABLES / "evidence_hashes.csv", pd.DataFrame(hash_rows))

    # ------------------------------------------------------------------ gate/report
    literature_ids = {"P12-WP3-LIT-AL-01", "P12-WP3-LIT-CU-01"}
    core_checks = [c for c in checks if c["id"] not in literature_ids and c["id"] != "P12-WP3-FULL-PERIOD-CREDIBLE-TARGET"]
    core_passed = all(c["passed"] for c in core_checks)
    lit_passed = all(c["passed"] for c in checks if c["id"] in literature_ids)
    target_passed = headline["full_period_credible_case_established"]
    all_passed = all(c["passed"] for c in checks)
    if all_passed:
        gate = "PASS"
    elif core_passed and not lit_passed and not target_passed:
        gate = "PARTIAL_PASS_LITERATURE_NOT_MATCHED_FULL_PERIOD_CREDIBLE_NOT_ESTABLISHED"
    elif core_passed and not lit_passed:
        gate = "PARTIAL_PASS_LITERATURE_NOT_MATCHED"
    elif core_passed and not target_passed:
        gate = "PARTIAL_PASS_FULL_PERIOD_CREDIBLE_NOT_ESTABLISHED"
    else:
        gate = "FAIL"
    summary_payload = {
        "phase": "Phase 12 — usable DCMS/HiPIMS physical-model convergence",
        "date": "2027-01-02",
        "gate_status": gate,
        "core_checks_passed": core_passed,
        "literature_all_pass": lit_passed,
        "full_period_credible_case_established": bool(target_passed),
        "strict_published_fit_full_period_credible": bool(headline.get("strict_published_fit_full_period_credible")),
        "checks": checks,
        "headline": headline,
        "validation_regimes": {
            "wp0_units_conservation_ratio": "PASS" if checks[0]["passed"] else "FAIL",
            "wp1_collision_network": "PASS_LOCAL_THEORETICAL_SUPPLEMENT" if checks[1]["passed"] else "FAIL",
            "wp2_closures": "PASS" if any(c["id"] == "P12-WP2-CLOSURE-IDENTITIES-01" and c["passed"] for c in checks) else "FAIL",
            "wp3_single_vs_two_zone": "PASS" if any(c["id"] == "P12-WP3-SINGLE-VS-TWO-ZONE-01" and c["passed"] for c in checks) else "FAIL",
            "wp3_literature_same_time": "NOT_MATCHED" if not lit_passed else "PASS",
            "wp3_full_period_credible_target": (
                "ESTABLISHED_MODEL_SCOPE_WITH_LOW_TE_CROSS_SECTION_EXTENSION" if target_passed else "NOT_ESTABLISHED_WITH_RESIDUAL_EVIDENCE"
            ),
            "wp4_state_to_oes": "PASS_WITH_ARSPECTWIN_CONSUMER_BLOCKED" if any(c["id"] == "P12-WP4-STATE-OES-DATA-01" and c["passed"] for c in checks) else "FAIL",
            "device_level_physical_validation": {"status": "BLOCKED", "performed": False},
        },
        "limitations": [
            "Strict published-fit full-period credibility remains false: real Case I is supply-limited and afterglow Te falls below the Cu 1-7 eV published fit range; the scaled published-fit resolved run also stays false. A full-period credible MODEL-SCOPE case is established only under the explicit low-temperature cross-section extension (0.15x resolved, min Te ~0.016 eV, flag low_temperature_cross_section_extension_active, floor 0.01 eV, published-fit scope flag still false).",
            "No density floor, Te floor or heating coefficient was tuned to force maintenance; below published ranges rates use explicit cross-section integration (Ar IEEJ, Cu ALADDIN ionization, Cu Eq.3/Eq.4 excitation, threshold-scaled Cu* ionization, step-threshold fine-structure mixing anchored at Te=1 eV, detailed-balance de-excitation) and are reported with a separate published-fit validity flag.",
            "The Cu resolved-level IRM couples 2S/2D5/2/2D3/2 dynamically and 2P in QSS (ns radiative lifetime); Ar* Penning is exercised in offline Cu kinetics but cannot be applied inside the IRM without an Ar* population; Ar* quenching remains data-blocked.",
            "Cu higher excited levels (4P/4D/4F, 5s, 5p/4d) from Gudmundsson Fig.1/Bogaerts Fig.2 and Shorifuddoza Cu elastic evaluated data are not available locally; Fig.1 energy-loss audit shows explicit negative residuals (-12% to -33%) rather than fitting the reference curve.",
            "The screened-Coulomb Born Cu/Al elastic model is explicitly theoretical, not evaluated data; low-energy (<~1 eV) polarization/exchange/resonance physics is missing.",
            "Predicted-current mode is implemented and identity-tested, but an ideal voltage+Bohm free-running periodic solve without external circuit impedance/current limiting is numerically unstable/runaway for Case I; this is reported as a model/circuit closure limitation, not hidden.",
            "ArSpecTwin public boundary currently has no arspec_cr_request reader and no fixed per-charge-state population constraint; state and request files are preserved and no forced closed-CR re-solution or modification of ArSpecTwin was performed.",
            "Literature v0.5 comparisons remain NOT_MATCHED; completion is never counted as PASS. Device-level validation remains BLOCKED.",
        ],
        "reproduce": [
            "python scripts/ingest_local_physical_data.py",
            "python scripts/run_phase12_validation.py --require-local-data",
            "python -m pytest -q",
        ],
    }
    _write_json(OUT / "phase12_validation_summary.json", summary_payload)
    _write_csv(
        TABLES / "phase12_validation_checks.csv",
        pd.DataFrame(
            [
                {
                    "id": c["id"], "status": c["status"], "passed": c["passed"],
                    "validation_type": c["validation_type"], "name": c["name"],
                    "threshold": c["threshold"], "evidence": c["evidence"],
                }
                for c in checks
            ]
        ),
    )
    lines = [
        "# Phase 12 验证报告（可用磁控溅射物理模型收敛）",
        "",
        "日期：2027-01-02。Gate：`" + gate + "`。",
        "",
        "> 范围：WP0 审查整改、WP1 碰撞网络、WP2 关键物理闭合、WP3 文献/周期收敛、WP4 状态到 OES、WP5 科研验收；器件级验证仍 BLOCKED。",
        "",
        "## 检查结果",
        "",
        "| ID | 状态 | 类型 | 内容 | 判据/证据 |",
        "|---|---|---|---|---|",
    ]
    for check in checks:
        lines.append(f"| {check['id']} | {check['status']} | {check['validation_type']} | {check['name']} | {check['threshold']} |")
    lines += [
        "",
        "## 关键结果",
        "",
        f"- 全周期可信算例（显式低温截面扩展模型范围）：`{headline.get('full_period_credible_case_established')}`；严格 published-fit 全周期可信：`{headline.get('strict_published_fit_full_period_credible')}`。",
        f"- Al 严格同时间：`{al_best['literature_status']}`（失败观测量：`{al_best['failed_observables']}`）。",
        f"- Cu 严格同时间（含派生 Cu+/Ar+ 计分）：`{cu_best['literature_status']}`（失败观测量：`{cu_best['failed_observables']}`）。",
        f"- 真实 Case I 周期：收敛=`{real_row.get('converged')}`，峰值输入/供给=`{real_row.get('peak_input_current_A')}`/`{real_row.get('peak_bohm_supply_current_A')}` A，"
        f"活性维持/全周期可信=`{real_row.get('credible_for_main_current_phase_analysis')}`/`{real_row.get('credible_for_full_period_analysis')}`，"
        f"余辉最低 Te=`{real_row.get('afterglow_min_Te_ir_eV')}` eV，最大 Ar 耗尽=`{real_row.get('max_ir_argon_depletion_fraction')}`，状态=`{real_row.get('physical_validity_status')}`。",
        f"- 0.15× 分辨 Cu 能级（published-fit）算例：收敛=`{scaled_res_row.get('converged')}`，主相位可信=`{scaled_res_row.get('credible_for_main_current_phase_analysis')}`，"
        f"全周期可信=`{scaled_res_row.get('credible_for_full_period_analysis')}`，余辉最低 Te=`{scaled_res_row.get('min_Te_ir_eV')}` eV，峰值 2D5/2D3=`{scaled_res_row.get('peak_2D5_ir_m3')}`/`{scaled_res_row.get('peak_2D3_ir_m3')}` m^-3。",
        f"- 0.15× 分辨 Cu 能级（显式低温截面扩展）算例：收敛=`{ext_row.get('converged')}`，周期数=`{ext_row.get('n_periods')}`，主相位可信=`{ext_row.get('credible_for_main_current_phase_analysis')}`，"
        f"全周期可信=`{ext_row.get('credible_for_full_period_analysis')}`（published-fit scope=`{ext_row.get('credible_for_full_period_published_fit_scope')}`），余辉最低 Te=`{ext_row.get('min_Te_ir_eV')}` eV，模型速率有效域=`[{ext_row.get('low_temperature_extension_floor_eV')}, 5]` eV。",
        f"- Fig.1 基态 Maxwellian 每次电离能损审计（未拟合参考曲线）：`{[(r['Te_eV'], round(r['computed_epsilon_c_eV'], 2), r['fig1_reference_approx_eV'], round(r['relative_residual'], 3)) for r in fig1_audit['rows']]}`。",
        f"- 三案例 PlasmaState 导出与 ArSpec 请求：`{state_export_ok}`；ArSpecTwin 消费端状态：`{probe.get('consumer_status')}`。",
        f"- 数值双容差/双方法周期对照：`{tolerance_ok}`。",
        "",
        "## 证据文件",
        "",
        "- `results/phase12/tables/periodic_cases.csv`",
        "- `results/phase12/tables/literature_same_time_stage_comparison.csv`",
        "- `results/phase12/tables/afterglow_energy_and_rarefaction_budget.csv`",
        "- `results/phase12/tables/low_temperature_cu_ionization_audit.csv`",
        "- `results/phase12/tables/three_case_plasma_states.csv`",
        "- `results/phase12/tables/arspec_boundary_probe.json`",
        "- `results/phase12/tables/evidence_hashes.csv`",
        "",
        "## 局限",
        "",
    ] + [f"- {item}" for item in summary_payload["limitations"]]
    (ROOT / "results" / "phase12_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"gate={gate}")
    print(f"summary: {OUT / 'phase12_validation_summary.json'}")
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
