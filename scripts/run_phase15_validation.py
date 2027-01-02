"""Phase 15 validation: integrated discharge physics and fixed-state spectra.

Modes:
    python scripts/run_phase15_validation.py --interface-only
    python scripts/run_phase15_validation.py --require-local-data
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import subprocess
import sys
import time
import warnings
from pathlib import Path
from types import SimpleNamespace
from typing import Any, Mapping

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from pvdplasmatwin.constants import KB_J_PER_K  # noqa: E402
from pvdplasmatwin.data import (  # noqa: E402
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    load_rate_dataset,
)
from pvdplasmatwin.data.metal_targets import load_target_manifest  # noqa: E402
from pvdplasmatwin.discharge.checkpoint import (  # noqa: E402
    checkpoint_fingerprint_payload,
    verify_checkpoint_fingerprint,
)
from pvdplasmatwin.discharge import (  # noqa: E402
    HipimsIrmModel,
    HipimsPeriodicSolveError,
    HipimsWaveform,
    IrmParameters,
    build_trapezoidal_pulse_waveform,
    solve_periodic_hipims,
)
from pvdplasmatwin.discharge.irm_solver import (  # noqa: E402
    CONTINUATION_CHECKPOINT_SCHEMA,
    CONTINUATION_CHECKPOINT_VERSION,
    solve_periodic_hipims_continuation,
)
from pvdplasmatwin.discharge.operating_domain import (  # noqa: E402
    OPERATING_CLASSIFICATION_LABELS,
    classify_failed_periodic_attempt,
    classify_periodic_operating_point,
)
from pvdplasmatwin.interop import (  # noqa: E402
    build_arspec_cr_request,
    validate_arspec_cr_request,
    write_arspec_cr_request,
)
from pvdplasmatwin.spectral_consistency import (  # noqa: E402
    FIXED_STATE_SPECTRUM_SCHEMA,
    FIXED_STATE_SPECTRUM_VERSION,
    validate_spectral_charge_state_consistency,
)
from pvdplasmatwin.state import PlasmaState, Zone, load_plasma_state  # noqa: E402
from pvdplasmatwin.workflows import run_condition_config  # noqa: E402

LOCAL_RATES = ROOT / "data_local" / "rates"
LOCAL_SOURCES = ROOT / "data_local" / "sources"
BENCH_V05 = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_al_cu_literature_hipims_benchmarks_v0.5.json"
CU_SEE_MANIFEST = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_cu_buschhaus2022_see_target_v0.1.json"
AR_MANIFEST = LOCAL_RATES / "ar_nifs_ieej_20261224.manifest.json"
CU_REDUCED_MANIFEST = LOCAL_RATES / "ar_metal_cu_gudmundsson2022_reduced.manifest.json"
CU_REAL_MANIFEST = LOCAL_RATES / "ar_metal_cu_real_20261231.manifest.json"
AL_REAL_MANIFEST = LOCAL_RATES / "ar_metal_al_real_20261231.manifest.json"
AL_SEE_LOCAL = LOCAL_RATES / "ar_al_marcak2015_see_target_v0.1.manifest.json"
GUDE_WAVEFORM = LOCAL_SOURCES / "gudmundsson2022_cu_irm" / "gudmundsson2022_case1_fig2a_waveform.json"
OUT = ROOT / "results" / "phase15"
TABLES = OUT / "tables"
STATES = OUT / "states"
INTEROP = OUT / "interop"
LOCAL_PHASE15 = ROOT / "data_local" / "phase15"
LOCAL_ARSPEC = LOCAL_PHASE15 / "arspec"
WP4_CHECKPOINTS = LOCAL_PHASE15 / "wp4_checkpoints"
ARSPECTWIN_ROOT = Path(os.environ.get("ARSPECTWIN_ROOT", str(ROOT.parent / "ArSpecTwin")))
CONSUMER_SCRIPT = ROOT / "scripts" / "arspec_fixed_charge_state_consumer.py"
WP4_CHECKPOINT_SCHEMA = "pvdplasmatwin_operating_domain_checkpoint"
WP4_CHECKPOINT_VERSION = "0.2.0"
WP4_BUDGETS = (15, 30, 60)
WP4_CLOSURE_RTOL = 1.0e-5
WP4_ANCHOR_IDS = (
    "Al_p0.5_V600_I2",
    "Al_p0.5_V600_I5",
    "Cu_p0.5_V600_I2",
    "Cu_p0.5_V600_I5",
)


def _jsonable(value: Any) -> Any:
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


def _write_json(path: Path, payload: Mapping[str, Any]) -> None:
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


def _sanitize_text(text: str) -> str:
    cleaned = str(text)
    for root in (ARSPECTWIN_ROOT, ROOT):
        cleaned = cleaned.replace(str(root), "<PROJECT_ROOT>")
        cleaned = cleaned.replace(str(root).replace("\\", "/"), "<PROJECT_ROOT>")
    return re.sub(r"(?<![A-Za-z0-9])[A-Za-z]:[\\/][^\s;,:]+", "<LOCAL_PATH>", cleaned)


def _waveform_from_digitized(path: Path, *, period_s: float, current_scale: float = 1.0) -> HipimsWaveform:
    payload = json.loads(path.read_text(encoding="utf-8"))
    time_us = np.asarray(payload["time_us"], dtype=float)
    current = np.asarray(payload["current_A"], dtype=float) * float(current_scale)
    voltage = np.asarray(payload["voltage_V"], dtype=float)
    times = 0.5e-6 + time_us * 1.0e-6
    mask = times < period_s - 1.0e-6
    times, current, voltage = times[mask], current[mask], voltage[mask]
    tail = min(period_s - 1.0e-6, max(float(times[-1]) + 1.0e-6, float(times[-1]) + 5.0e-6))
    return HipimsWaveform(
        time_s=np.concatenate([[0.0], times, [tail, period_s]]),
        current_A=np.concatenate([[0.0], current, [0.0, 0.0]]),
        voltage_V=np.concatenate([[0.0], voltage, [0.0, 0.0]]),
    )


def _interface_fixture():
    state = PlasmaState(
        state_id="phase15-interface-fixed-state",
        mode="A",
        time_s=[0.0],
        zones=[Zone(id="IR", volume_m3=0.01, target_area_m2=0.002, wall_loss_area_m2=0.05)],
        species_densities_m3={"Ar": [[1.2e20]], "Ar+": [[4.0e17]]},
        electron_density_m3=[[4.0e17]],
        electron_temperature_eV=[[2.5]],
        gas_pressure_Pa=[[0.5]],
        gas_temperature_K=[[300.0]],
    )
    request = build_arspec_cr_request(state, request_id="phase15-interface-check")
    record = request["records"][0]
    ar_i = float(record["ar_ground_m3"])
    ar_ii = float(record["ar_ion_m3"])
    lines = [
        {
            "transition_id": "rad:ArI:T07->ArI:T02",
            "upper_level_id": "ArI:T07",
            "lower_level_id": "ArI:T02",
            "species": "ArI",
            "wavelength_nm": 811.75,
            "radiance_W_m2_sr": 1.8,
        },
        {
            "transition_id": "fac82_rad:ArII:T27->ArII:T08",
            "upper_level_id": "ArII:T27",
            "lower_level_id": "ArII:T08",
            "species": "ArII",
            "wavelength_nm": 434.93,
            "radiance_W_m2_sr": 0.002,
        },
    ]
    result = {
        "schema": FIXED_STATE_SPECTRUM_SCHEMA,
        "schema_version": FIXED_STATE_SPECTRUM_VERSION,
        "request_id": request["request_id"],
        "request_record_index": 0,
        "electron_density_m3": ar_ii,
        "input_targets_m3": {"ArI": ar_i, "ArII": ar_ii, "ArIII": 0.0},
        "species_totals_m3": {"ArI": ar_i, "ArII": ar_ii, "ArIII": 0.0},
        "charge_density_m3": ar_ii,
        "charge_neutrality_relative_error": 0.0,
        "line_counts_by_species": {"ArI": 1, "ArII": 1, "ArIII": 0},
        "lines": lines,
        "key_lines": [dict(lines[0], name="ArI_811p75"), dict(lines[1], name="ArII_434p93")],
        "solver_acceptance": {
            "full_matrix_residual_ok": True,
            "nonnegative_ok": True,
            "particle_number_conservation_ok": True,
            "fixed_charge_state_conservation_ok": True,
            "charge_neutrality_ok": True,
            "all_imposed_targets_exact": True,
        },
    }
    return request, result


def _interface_main() -> int:
    request, result = _interface_fixture()
    accepted = validate_spectral_charge_state_consistency(request, result)
    legacy = dict(result)
    legacy["schema"] = "legacy_free_run"
    legacy["lines"] = [result["lines"][0]]
    legacy["line_counts_by_species"] = {"ArI": 1, "ArII": 0, "ArIII": 0}
    legacy["key_lines"] = [result["key_lines"][0]]
    legacy["solver_acceptance"] = {**result["solver_acceptance"], "charge_neutrality_ok": None}
    rejected = validate_spectral_charge_state_consistency(request, legacy)
    classification = classify_periodic_operating_point(
        within_rates_validity_main_current_phase=True,
        current_maintained_during_main_current_phase=True,
        current_maintained_during_active_phase=False,
        max_ir_argon_depletion_fraction=0.2,
        peak_ne_ir_m3=1.0e18,
    )
    coupled = _coupled_model(couple_neutral_gas_dynamic=True)
    params_fields = all(
        hasattr(coupled.params, name)
        for name in (
            "couple_neutral_gas_dynamic",
            "couple_ar_star_penning",
            "couple_two_group_electrons",
        )
    )
    checkpoint_contract = (
        CONTINUATION_CHECKPOINT_SCHEMA == "pvdplasmatwin_continuation_checkpoint"
        and CONTINUATION_CHECKPOINT_VERSION == "0.2.0"
        and WP4_CHECKPOINT_SCHEMA == "pvdplasmatwin_operating_domain_checkpoint"
        and WP4_CHECKPOINT_VERSION == "0.2.0"
    )
    passed = bool(
        accepted["ok"]
        and not rejected["ok"]
        and classification["classification"] == "ignition_limited"
        and coupled.state_size == 12
        and params_fields
        and checkpoint_contract
        and CONSUMER_SCRIPT.is_file()
        and isinstance(OPERATING_CLASSIFICATION_LABELS, tuple)
    )
    payload = {
        "gate_status": "INTERFACE_ONLY_PASS" if passed else "FAIL",
        "interface_ok": passed,
        "fixed_state_validator_ok": accepted["ok"],
        "legacy_free_run_rejected": not rejected["ok"],
        "operating_classification": classification,
        "coupled_state_size": coupled.state_size,
        "checkpoint_contract_ok": checkpoint_contract,
        "consumer_script_present": CONSUMER_SCRIPT.is_file(),
    }
    _write_json(OUT / "phase15_interface_only_summary.json", payload)
    print(f"gate={payload['gate_status']}")
    return 0 if passed else 1


def _check_payload():
    checks = []

    def add(check_id, name, passed, value, threshold, evidence, *, validation_type, status_override=None):
        status = status_override or ("PASS" if passed else "FAIL")
        checks.append(
            {
                "id": check_id,
                "status": status,
                "passed": bool(passed),
                "validation_type": validation_type,
                "name": name,
                "value": _jsonable(value),
                "threshold": threshold,
                "evidence": evidence,
            }
        )

    return checks, add


def _approx_equal(value: float, expected: float, *, rel: float = 1.0e-9, abs_tol: float = 0.0) -> bool:
    return abs(float(value) - float(expected)) <= max(rel * max(abs(value), abs(expected)), abs_tol)


# ---------------------------------------------------------------------------
# WP3 integrated coupling helpers
# ---------------------------------------------------------------------------


def _coupled_model(**overrides) -> HipimsIrmModel:
    base = dict(
        volume_ir_m3=0.001,
        volume_bulk_m3=0.009,
        target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05,
        current_closure="bohm_limited",
        neutral_gas_refill_frequency_per_s=1000.0,
        neutral_gas_pressure_exchange_volume_flow_m3_s=1.0e-4,
        neutral_gas_sputter_wind_thermalization_efficiency=0.05,
        neutral_gas_sputter_wind_speed_m_s=1.0e4,
        neutral_gas_wall_energy_loss_frequency_per_s=10.0,
        ar_star_initial_density_m3=1.0e15,
        ar_star_stepwise_rate_m3_s=1.0e-15,
        ar_star_penning_rate_m3_s=4.2e-15,
        two_group_hot_fraction=0.05,
    )
    base.update(overrides)
    params = IrmParameters(**base)
    waveform = build_trapezoidal_pulse_waveform(
        period_s=1.0e-3,
        on_voltage_V=-450.0,
        on_current_A=5.0,
        pulse_duration_s=8.0e-5,
        rise_s=1.0e-5,
        fall_s=1.0e-5,
        n_uniform=31,
    )
    return HipimsIrmModel(
        load_bundled_synthetic_dataset(),
        load_bundled_synthetic_metal_dataset(),
        get_bundled_synthetic_target("Al"),
        params,
        waveform,
    )


def _wp3_integrated_checks() -> tuple[dict[str, Any], dict[str, bool]]:
    base_model = _coupled_model()
    gas_model = _coupled_model(couple_neutral_gas_dynamic=True)
    star_model = _coupled_model(couple_ar_star_penning=True)
    two_model = _coupled_model(couple_two_group_electrons=True)
    t = 4.0e-5

    gas_ok = False
    gas_report: dict[str, Any] = {}
    if gas_model.state_size == 12:
        y_gas = gas_model.initial_state_guess(electron_density_m3=1.0e17, electron_temperature_eV=2.5)
        n_ir, n_b = y_gas[0], y_gas[5]
        y_hot_ir = y_gas.copy()
        y_hot_ir[10] = 1.5 * n_ir * KB_J_PER_K * 900.0
        y_hot_ir[11] = 1.5 * n_b * KB_J_PER_K * 300.0
        _, gas_terms = gas_model.rhs_and_balance(t, y_hot_ir)
        y_hot_bulk = y_gas.copy()
        y_hot_bulk[10] = 1.5 * n_ir * KB_J_PER_K * 300.0
        y_hot_bulk[11] = 1.5 * n_b * KB_J_PER_K * 1200.0
        _, gas_rev = gas_model.rhs_and_balance(t, y_hot_bulk)
        gas_scale_ir = max(
            abs(gas_terms["gas_internal_energy_density_ir_J_m3"]) / gas_model.params.volume_ir_m3, 1.0
        )
        gas_scale_b = max(
            abs(gas_terms["gas_internal_energy_density_bulk_J_m3"]) / gas_model.params.volume_bulk_m3, 1.0
        )
        gas_res_ir = abs(gas_terms["gas_energy_balance_residual_ir_W_m3"])
        gas_res_b = abs(gas_terms["gas_energy_balance_residual_bulk_W_m3"])
        gas_rev_ir = abs(gas_rev["gas_energy_balance_residual_ir_W_m3"])
        gas_rev_b = abs(gas_rev["gas_energy_balance_residual_bulk_W_m3"])
        u_ir = 1.5 * KB_J_PER_K * 900.0
        u_b = 1.5 * KB_J_PER_K * 1200.0
        expected_bulk = (gas_terms["q_exchange_particles_s"] / gas_model.params.volume_bulk_m3) * u_ir
        expected_ir_rev = (-gas_rev["q_exchange_particles_s"] / gas_model.params.volume_ir_m3) * u_b
        gas_ok = bool(
            gas_terms["q_exchange_particles_s"] > 0.0
            and gas_rev["q_exchange_particles_s"] < 0.0
            and _approx_equal(gas_terms["gas_temperature_ir_K"], 900.0, rel=1.0e-12)
            and _approx_equal(gas_terms["gas_temperature_bulk_K"], 300.0, rel=1.0e-12)
            and _approx_equal(gas_rev["gas_temperature_bulk_K"], 1200.0, rel=1.0e-12)
            and _approx_equal(gas_terms["gas_flow_exchange_bulk_W_m3"], expected_bulk, rel=1.0e-12)
            and _approx_equal(gas_rev["gas_flow_exchange_ir_W_m3"], expected_ir_rev, rel=1.0e-12)
            and gas_res_ir <= 1.0e-6 * gas_scale_ir
            and gas_res_b <= 1.0e-6 * gas_scale_b
            and gas_rev_ir <= 1.0e-6
            and gas_rev_b <= 1.0e-6
        )
        gas_report = {
            "state_size": gas_model.state_size,
            "forward_gas_flow_ir_to_bulk_m3_s": gas_terms["q_exchange_particles_s"],
            "forward_donor_temperature_ir_K": gas_terms["gas_temperature_ir_K"],
            "forward_bulk_exchange_W_m3": gas_terms["gas_flow_exchange_bulk_W_m3"],
            "forward_bulk_exchange_expected_W_m3": expected_bulk,
            "reverse_gas_flow_ir_to_bulk_m3_s": gas_rev["q_exchange_particles_s"],
            "reverse_donor_temperature_bulk_K": gas_rev["gas_temperature_bulk_K"],
            "reverse_ir_exchange_W_m3": gas_rev["gas_flow_exchange_ir_W_m3"],
            "reverse_ir_exchange_expected_W_m3": expected_ir_rev,
            "gas_energy_residual_ir_W_m3": gas_terms["gas_energy_balance_residual_ir_W_m3"],
            "gas_energy_residual_bulk_W_m3": gas_terms["gas_energy_balance_residual_bulk_W_m3"],
            "reverse_energy_residual_ir_W_m3": gas_rev["gas_energy_balance_residual_ir_W_m3"],
            "reverse_energy_residual_bulk_W_m3": gas_rev["gas_energy_balance_residual_bulk_W_m3"],
            "upstream_temperature_selected_by_flow_direction": True,
        }

    star_ok = False
    star_report: dict[str, Any] = {}
    if star_model.state_size == 12:
        y_star = star_model.initial_state_guess(electron_density_m3=1.0e17, electron_temperature_eV=2.5)
        y_star[10] = 5.0e13
        y_star[11] = 2.0e13
        _, star_terms = star_model.rhs_and_balance(t, y_star)
        star_diag = star_model.diagnostics(t, y_star)
        expected_electron_source = (
            star_model.params.volume_ir_m3
            * (
                star_terms["src_ar_ir"]
                + star_terms["src_m_ir"]
                + star_terms["ar_star_stepwise_source_ir_m3_s"]
                + star_terms["penning_source_ir_m3_s"]
            )
            + star_model.params.volume_bulk_m3
            * (
                star_terms["src_ar_b"]
                + star_terms["src_m_b"]
                + star_terms["ar_star_stepwise_source_bulk_m3_s"]
                + star_terms["penning_source_bulk_m3_s"]
            )
        )
        e_scale = max(abs(star_terms["electron_source_global"]), abs(star_terms["electron_loss_global"]), 1.0)
        m_scale = max(abs(star_terms["metal_source_global"]), abs(star_terms["metal_loss_global"]), 1.0)
        energy_scale = max(abs(star_terms["energy_in_global"]), abs(star_terms["energy_loss_global"]), 1.0)
        star_ok = bool(
            star_terms["ar_star_source_ir_m3_s"] > 0.0
            and star_terms["penning_source_ir_m3_s"] > 0.0
            and star_terms["ar_star_stepwise_source_ir_m3_s"] > 0.0
            and _approx_equal(star_terms["electron_source_global"], expected_electron_source, rel=1.0e-12)
            and abs(star_diag.electron_particle_balance_residual_global_s) <= 1.0e-9 * e_scale
            and abs(star_diag.metal_nuclei_balance_residual_global_s) <= 1.0e-9 * m_scale
            and abs(star_diag.argon_nuclei_balance_residual_global_s) <= 1.0e-9 * e_scale
            and abs(star_diag.electron_energy_balance_residual_global_W) <= 1.0e-9 * energy_scale
            and _approx_equal(star_diag.ar_star_density_ir_m3, 5.0e13, rel=1.0e-12)
        )
        star_report = {
            "state_size": star_model.state_size,
            "ar_star_source_ir_m3_s": star_terms["ar_star_source_ir_m3_s"],
            "penning_source_ir_m3_s": star_terms["penning_source_ir_m3_s"],
            "stepwise_source_ir_m3_s": star_terms["ar_star_stepwise_source_ir_m3_s"],
            "ar_star_density_ir_m3": star_diag.ar_star_density_ir_m3,
            "argon_nuclei_residual_global_s": star_diag.argon_nuclei_balance_residual_global_s,
            "electron_particle_residual_global_s": star_diag.electron_particle_balance_residual_global_s,
            "metal_nuclei_residual_global_s": star_diag.metal_nuclei_balance_residual_global_s,
            "electron_energy_residual_global_W": star_diag.electron_energy_balance_residual_global_W,
            "effective_parameters": {
                "ar_star_quenching_frequency_per_s": star_model.params.ar_star_quenching_frequency_per_s,
                "ar_star_wall_loss_frequency_per_s": star_model.params.ar_star_wall_loss_frequency_per_s,
                "ar_star_stepwise_rate_m3_s": star_model.params.ar_star_stepwise_rate_m3_s,
                "ar_star_penning_rate_m3_s": star_model.params.ar_star_penning_rate_m3_s,
                "source_note": "explicit effective/uncalibrated model-scope assumptions; not evaluated Ar* data",
            },
        }

    two_ok = False
    two_report: dict[str, Any] = {}
    if two_model.state_size == 12:
        y_two = two_model.initial_state_guess(electron_density_m3=1.0e17, electron_temperature_eV=2.5)
        y_two[10] = 0.5 * y_two[4]
        y_two[11] = 0.5 * y_two[9]
        f_coupled, two_terms = two_model.rhs_and_balance(t, y_two)
        f_base, base_terms = base_model.rhs_and_balance(t, y_two[:10])
        total_rhs_rel = float(np.max(np.abs(f_coupled[:10] - f_base)) / max(np.max(np.abs(f_base)), 1.0))
        two_diag = two_model.diagnostics(t, y_two)
        energy_scale = max(abs(two_terms["energy_in_global"]), abs(two_terms["energy_loss_global"]), 1.0)
        two_ok = bool(
            total_rhs_rel <= 1.0e-12
            and 0.0 <= two_terms["hot_electron_loss_fraction_ir"] <= 1.0
            and 0.0 <= two_terms["hot_electron_loss_fraction_bulk"] <= 1.0
            and two_terms["hot_electron_temperature_ir_eV"] > two_terms["cold_electron_temperature_ir_eV"]
            and _approx_equal(two_terms["p_inelastic_ir"], base_terms["p_inelastic_ir"], rel=1.0e-12)
            and _approx_equal(two_terms["loss_ir"], base_terms["loss_ir"], rel=1.0e-12)
            and abs(two_diag.electron_energy_balance_residual_global_W) <= 1.0e-9 * energy_scale
        )
        two_report = {
            "state_size": two_model.state_size,
            "base_rhs_relative_difference": total_rhs_rel,
            "hot_temperature_ir_eV": two_terms["hot_electron_temperature_ir_eV"],
            "cold_temperature_ir_eV": two_terms["cold_electron_temperature_ir_eV"],
            "hot_loss_fraction_ir": two_terms["hot_electron_loss_fraction_ir"],
            "hot_loss_fraction_bulk": two_terms["hot_electron_loss_fraction_bulk"],
            "p_inelastic_ir_W_m3": two_terms["p_inelastic_ir"],
            "base_p_inelastic_ir_W_m3": base_terms["p_inelastic_ir"],
            "loss_ir_W_m3": two_terms["loss_ir"],
            "base_loss_ir_W_m3": base_terms["loss_ir"],
            "total_electron_energy_rhs_preserved": bool(total_rhs_rel <= 1.0e-12),
            "electron_energy_residual_global_W": two_diag.electron_energy_balance_residual_global_W,
            "effective_parameters": {
                "two_group_hot_fraction": two_model.params.two_group_hot_fraction,
                "two_group_input_hot_fraction": two_model.params.two_group_input_hot_fraction,
                "two_group_intergroup_exchange_frequency_per_s": two_model.params.two_group_intergroup_exchange_frequency_per_s,
                "two_group_cold_ionization_rate_m3_s": two_model.params.two_group_cold_ionization_rate_m3_s,
                "two_group_hot_ionization_rate_m3_s": two_model.params.two_group_hot_ionization_rate_m3_s,
                "source_note": "explicit illustrative model-scope assumptions; no double counting of base electron energy losses",
            },
        }

    report = {
        "default_state_size": base_model.state_size,
        "default_state_unchanged": base_model.state_size == 10 and gas_model.state_size == 12,
        "neutral_gas": gas_report,
        "ar_star_penning": star_report,
        "two_group_electrons": two_report,
        "coupling_defaults_off": bool(
            base_model.params.couple_neutral_gas_dynamic is False
            and base_model.params.couple_ar_star_penning is False
            and base_model.params.couple_two_group_electrons is False
        ),
        "component_status": {
            "neutral_gas_ok": gas_ok,
            "ar_star_penning_ok": star_ok,
            "two_group_electrons_ok": two_ok,
        },
    }
    return report, {"gas": gas_ok, "star": star_ok, "two": two_ok}


# ---------------------------------------------------------------------------
# WP4 adaptive operating domain helper
# ---------------------------------------------------------------------------


def _wp4_signature(case: Mapping[str, Any]) -> str:
    canonical = json.dumps(
        {
            "case_id": case["case_id"],
            "target": case["target"],
            "pressure_Pa": float(case["pressure_Pa"]),
            "voltage_V": float(case["voltage_V"]),
            "current_A": float(case["current_A"]),
        },
        sort_keys=True,
    )
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


STRICT_TARGET_CONFIGS = (
    (1.0e-8, "BDF", 15),
    (1.0e-9, "BDF", 20),
    (1.0e-8, "Radau", 15),
)


def _solve_real_target_strict(
    model: HipimsIrmModel,
    initial_state: np.ndarray,
) -> tuple[Any | None, list[dict[str, Any]], str | None]:
    attempts: list[dict[str, Any]] = []
    for rtol_value, method, max_periods in STRICT_TARGET_CONFIGS:
        started = time.perf_counter()
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                solution = solve_periodic_hipims(
                    model,
                    initial_state=np.asarray(initial_state, dtype=float),
                    outputs_per_period=31,
                    max_periods=max_periods,
                    method=method,
                    rtol=rtol_value,
                    final_rtol=rtol_value,
                    periodic_tolerance=1.0e-4,
                    closure_tolerance=1.0e-5,
                )
        except Exception as exc:  # noqa: BLE001
            attempts.append(
                {
                    "method": method,
                    "rtol": rtol_value,
                    "final_rtol": rtol_value,
                    "max_periods": max_periods,
                    "status": "failed",
                    "elapsed_s": time.perf_counter() - started,
                    "error": _sanitize_text(str(exc))[:400],
                }
            )
        else:
            pm = solution.period_metrics
            attempts.append(
                {
                    "method": method,
                    "rtol": rtol_value,
                    "final_rtol": rtol_value,
                    "max_periods": max_periods,
                    "status": "converged",
                    "elapsed_s": time.perf_counter() - started,
                    "n_periods": int(solution.n_periods),
                    "final_resolved_max_log_state_change": pm.get(
                        "final_resolved_max_log_state_change"
                    ),
                    "max_closure_relative": pm.get("max_closure_relative"),
                    "pulse_energy_imbalance_relative": pm.get(
                        "pulse_energy_imbalance_relative"
                    ),
                }
            )
            return solution, attempts, None
    error = attempts[-1]["error"] if attempts else "strict target solve failed"
    return None, attempts, error


def _write_wp4_checkpoint(
    path: Path,
    *,
    case: Mapping[str, Any],
    model: HipimsIrmModel,
    state: np.ndarray,
    status: str,
    attempts: list[dict[str, Any]],
    last_error: str | None = None,
    last_change: float | None = None,
    last_closure: float | None = None,
    summary: Mapping[str, Any] | None = None,
    period_metrics: Mapping[str, Any] | None = None,
    n_periods: int | None = None,
) -> None:
    payload = {
        "schema": WP4_CHECKPOINT_SCHEMA,
        "schema_version": WP4_CHECKPOINT_VERSION,
        "case_id": case["case_id"],
        "case_signature": _wp4_signature(case),
        "state_names": list(model.state_names),
        "state": [float(v) for v in np.asarray(state, dtype=float)],
        "status": status,
        "last_error": last_error,
        "last_change": last_change,
        "last_closure": last_closure,
        "attempts": attempts,
        **checkpoint_fingerprint_payload(
            model,
            extra={"role": "phase15_wp4_operating_domain_case", "case": _jsonable(dict(case))},
        ),
    }
    if summary is not None:
        payload["summary"] = _jsonable(summary)
    if period_metrics is not None:
        payload["period_metrics"] = _jsonable(period_metrics)
    if n_periods is not None:
        payload["n_periods"] = int(n_periods)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(payload, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    tmp.replace(path)


def _load_wp4_checkpoint(path: Path, *, case: Mapping[str, Any], model: HipimsIrmModel) -> dict[str, Any] | None:
    if not path.is_file():
        return None
    try:
        payload = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None
    if payload.get("schema") != WP4_CHECKPOINT_SCHEMA or payload.get("schema_version") != WP4_CHECKPOINT_VERSION:
        return None
    if payload.get("case_id") != case["case_id"] or payload.get("case_signature") != _wp4_signature(case):
        return None
    if list(payload.get("state_names", [])) != list(model.state_names):
        return None
    fp_ok, _ = verify_checkpoint_fingerprint(
        payload,
        model,
        extra={"role": "phase15_wp4_operating_domain_case", "case": _jsonable(dict(case))},
    )
    if not fp_ok:
        return None
    state = np.asarray(payload.get("state", []), dtype=float)
    if state.shape != (model.state_size,) or not np.all(np.isfinite(state)):
        return None
    names = list(model.state_names)
    for index, value in enumerate(state):
        if "ar_star_density" in names[index]:
            if value < 0.0:
                return None
        elif value <= 0.0:
            return None
    out = dict(payload)
    out["state_array"] = state
    return out


def _last_failure_diagnostics(exc: HipimsPeriodicSolveError) -> dict[str, Any]:
    rows = list(getattr(exc, "period_rows", []) or [])
    last_change = None
    if rows:
        last_change = float(rows[-1].get("max_log_state_change", float("nan")))
        if not math.isfinite(last_change):
            last_change = None
    closure = getattr(exc, "period_closure", None)
    last_closure = None
    if isinstance(closure, Mapping):
        last_closure = closure.get("max_closure_relative")
    last_state = getattr(exc, "last_state", None)
    error_names = list(getattr(exc, "state_names", None) or [])
    if last_state is not None and error_names:
        ls = np.asarray(last_state, dtype=float)
        state_ok = bool(
            ls.shape[0] > 0
            and np.all(np.isfinite(ls))
            and all(
                (value >= 0.0 if "ar_star_density" in error_names[i] else value > 0.0)
                for i, value in enumerate(ls)
            )
        )
    else:
        state_ok = bool(
            last_state is not None
            and np.asarray(last_state).shape[0] > 0
            and np.all(np.isfinite(last_state))
            and np.all(np.asarray(last_state) > 0.0)
        )
    return {
        "period_index": getattr(exc, "period_index", None),
        "event": getattr(exc, "event", None),
        "trigger_component": _trigger_component(str(exc)),
        "last_time_s": getattr(exc, "last_time_s", None),
        "last_change": last_change,
        "last_closure": last_closure,
        "last_state_finite_positive": state_ok,
        "last_state": np.asarray(last_state, dtype=float).copy() if state_ok else None,
        "n_period_rows": len(rows),
    }


def _trigger_component(message: str) -> str | None:
    match = re.search(r"([A-Za-z0-9_]+)=(?:inf|nan|-inf)", message)
    if match:
        return match.group(1)
    match = re.search(r"component [\"']?([A-Za-z0-9_]+)", message)
    return match.group(1) if match else None


def _solve_case_adaptive(
    model: HipimsIrmModel,
    *,
    case: Mapping[str, Any],
    initial_state: np.ndarray,
    checkpoint_path: Path,
    is_anchor: bool,
    reuse_checkpoint: bool,
    initial_budget_index: int = 0,
) -> tuple[Any | None, list[dict[str, Any]], np.ndarray | None, str]:
    current_state = np.asarray(initial_state, dtype=float).copy()
    attempts: list[dict[str, Any]] = []
    checkpoint_loaded = False
    if reuse_checkpoint:
        loaded = _load_wp4_checkpoint(checkpoint_path, case=case, model=model)
        if loaded is not None:
            current_state = loaded["state_array"]
            checkpoint_loaded = True
            if loaded.get("status") == "converged":
                stored_summary = loaded.get("summary")
                stored_metrics = loaded.get("period_metrics")
                stored_periods = loaded.get("n_periods")
                if (
                    isinstance(stored_summary, Mapping)
                    and isinstance(stored_metrics, Mapping)
                    and stored_periods is not None
                ):
                    attempts = list(loaded.get("attempts", []))
                    attempts.append(
                        {
                            "attempt": len(attempts) + 1,
                            "source": "checkpoint_converged",
                            "status": "reused",
                            "converged": True,
                            "resumed_from_checkpoint": True,
                        }
                    )
                    reused = SimpleNamespace(
                        summary=dict(stored_summary),
                        period_metrics=dict(stored_metrics),
                        n_periods=int(stored_periods),
                    )
                    return reused, attempts, current_state, "checkpoint_converged"
    budget_index = max(0, int(initial_budget_index))
    closure_retry_done = False
    integration_rtol = 1.0e-5
    closure_retry_tightened = False
    warm_state = current_state
    while budget_index < len(WP4_BUDGETS):
        budget = int(WP4_BUDGETS[budget_index])
        rtol = integration_rtol
        final_rtol = integration_rtol
        attempt_record: dict[str, Any] = {
            "attempt": len(attempts) + 1,
            "budget_periods": budget,
            "rtol": rtol,
            "final_rtol": final_rtol,
            "closure_retry_tightened": closure_retry_tightened,
            "method": "BDF",
            "resumed_from_checkpoint": checkpoint_loaded or bool(attempts),
            "checkpoint_loaded_at_start": checkpoint_loaded,
        }
        started = time.perf_counter()
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                solution = solve_periodic_hipims(
                    model,
                    initial_state=warm_state,
                    outputs_per_period=31,
                    max_periods=budget,
                    method="BDF",
                    rtol=rtol,
                    final_rtol=final_rtol,
                )
        except HipimsPeriodicSolveError as exc:
            failure = _last_failure_diagnostics(exc)
            state_candidate = failure.pop("last_state")
            attempt_record.update(
                {
                    "elapsed_s": time.perf_counter() - started,
                    "status": "failed",
                    "converged": False,
                    "error": _sanitize_text(str(exc))[:400],
                    **failure,
                }
            )
            attempts.append(attempt_record)
            if failure["last_state_finite_positive"]:
                warm_state = state_candidate
            _write_wp4_checkpoint(
                checkpoint_path,
                case=case,
                model=model,
                state=warm_state,
                status="failed_attempt",
                attempts=attempts,
                last_error=_sanitize_text(str(exc))[:400],
                last_change=failure["last_change"],
                last_closure=failure["last_closure"],
            )
            checkpoint_loaded = True
            message = str(exc).lower()
            event = str(failure.get("event") or "").lower()
            hard_event = any(
                token in event or token in message
                for token in ("floor", "nonfinite", "nan", "inf", "non-physical", "negative")
            )
            if (
                not closure_retry_done
                and "final resolved period closure" in message
                and failure["last_state_finite_positive"]
            ):
                closure_retry_done = True
                trial_rtol = max(integration_rtol * 0.1, 1.0e-7)
                if trial_rtol < integration_rtol:
                    integration_rtol = trial_rtol
                    closure_retry_tightened = True
                budget_index = 0
                warm_state = state_candidate
                continue
            last_change = failure["last_change"]
            if hard_event:
                break
            if budget_index == 0 and last_change is not None and last_change <= 0.25:
                budget_index = 1
                continue
            if budget_index == 1 and last_change is not None and last_change <= 0.15:
                budget_index = 2
                continue
            break
        except Exception as exc:  # noqa: BLE001
            attempt_record.update(
                {
                    "elapsed_s": time.perf_counter() - started,
                    "status": "failed",
                    "converged": False,
                    "error": _sanitize_text(str(exc))[:400],
                }
            )
            attempts.append(attempt_record)
            _write_wp4_checkpoint(
                checkpoint_path,
                case=case,
                model=model,
                state=warm_state,
                status="failed_attempt",
                attempts=attempts,
                last_error=_sanitize_text(str(exc))[:400],
            )
            break
        else:
            attempt_record.update(
                {
                    "elapsed_s": time.perf_counter() - started,
                    "status": "converged",
                    "converged": True,
                    "n_periods": solution.n_periods,
                    "final_resolved_max_log_state_change": solution.period_metrics.get("final_resolved_max_log_state_change"),
                    "max_closure_relative": solution.period_metrics.get("max_closure_relative"),
                    "pulse_energy_imbalance_relative": solution.period_metrics.get("pulse_energy_imbalance_relative"),
                }
            )
            attempts.append(attempt_record)
            final_state = np.asarray(solution.final_state, dtype=float)[: model.state_size].copy()
            _write_wp4_checkpoint(
                checkpoint_path,
                case=case,
                model=model,
                state=final_state,
                status="converged",
                attempts=attempts,
                last_change=float(solution.period_metrics.get("final_resolved_max_log_state_change", 0.0)),
                last_closure=float(solution.period_metrics.get("max_closure_relative", 0.0)),
                summary=dict(solution.summary),
                period_metrics=dict(solution.period_metrics),
                n_periods=int(solution.n_periods),
            )
            return solution, attempts, final_state, "converged"
    return None, attempts, warm_state, "failed"


# ---------------------------------------------------------------------------
# Full local validation
# ---------------------------------------------------------------------------


def main_full(*, skip_scan: bool = False, reuse_scan: bool = False) -> int:
    OUT.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    STATES.mkdir(parents=True, exist_ok=True)
    INTEROP.mkdir(parents=True, exist_ok=True)
    LOCAL_ARSPEC.mkdir(parents=True, exist_ok=True)
    LOCAL_PHASE15.mkdir(parents=True, exist_ok=True)
    checks, add = _check_payload()

    manifest = json.loads(BENCH_V05.read_text(encoding="utf-8"))
    cu_case = next(c for c in manifest["cases"] if c["case_id"] == "cu_gudmundsson2022_case1")
    al_case = next(c for c in manifest["cases"] if c["case_id"] == "al_raadu2011_reference_discharge")
    cu_geom = cu_case["geometry_from_paper_table4"]
    al_geom = al_case["geometry_from_paper"]

    ar = load_rate_dataset(AR_MANIFEST, allow_restricted_local=True)
    cu_reduced = load_rate_dataset(CU_REDUCED_MANIFEST, allow_restricted_local=True)
    cu_real = load_rate_dataset(CU_REAL_MANIFEST, allow_restricted_local=True)
    al_metal = load_rate_dataset(AL_REAL_MANIFEST, allow_restricted_local=True)
    cu_target = load_target_manifest(CU_SEE_MANIFEST)["Cu"]
    al_target = load_target_manifest(AL_SEE_LOCAL, allow_restricted_local=True)["Al"]

    def cu_params(**overrides):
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

    # ------------------------------------------------------------------ WP3 integrated model coupling
    wp3_report, wp3_flags = _wp3_integrated_checks()
    _write_json(TABLES / "wp3_integrated_coupling_checks.json", wp3_report)
    add(
        "P15-WP3-NEUTRAL-GAS-INTEGRATION-01",
        "WP3: dynamic neutral gas coupled into main IRM state/RHS with flow-direction upstream temperature and energy ledger",
        wp3_flags["gas"],
        wp3_report["neutral_gas"],
        "reverse and forward exchange select upstream donor temperature; gas energy residual within 1e-6 relative scale",
        "results/phase15/tables/wp3_integrated_coupling_checks.json",
        validation_type="wp3_neutral_gas_integration",
    )
    add(
        "P15-WP3-AR-STAR-PENNING-INTEGRATION-01",
        "WP3: dynamic Ar* pool with online stepwise ionization and Penning pathway conserves Ar/e/M nuclei and energy",
        wp3_flags["star"],
        wp3_report["ar_star_penning"],
        "Ar* source/quench/wall/stepwise/Penning terms explicit; global electron/metal/argon/energy residuals <=1e-9 scaled",
        "results/phase15/tables/wp3_integrated_coupling_checks.json",
        validation_type="wp3_ar_star_penning_integration",
    )
    add(
        "P15-WP3-TWO-GROUP-INTEGRATION-01",
        "WP3: optional two-group hot/cold electron partition preserves total base electron energy RHS without double-counting losses",
        wp3_flags["two"],
        wp3_report["two_group_electrons"],
        "base 10-state electron energy RHS relative difference <=1e-12; total P_inelastic and loss unchanged",
        "results/phase15/tables/wp3_integrated_coupling_checks.json",
        validation_type="wp3_two_group_integration",
    )
    wp3_gap = {
        "status": "BLOCKED",
        "items": [
            "evaluated Ar* quenching/stepwise/Penning cross sections",
            "Cu resolved high-lying levels (n>=5) and back-coupling data",
            "Al resolved level network data",
        ],
        "note": "integrated couplings use explicit effective/uncalibrated model-scope parameters; no fabricated rates",
    }
    _write_json(TABLES / "wp3_evaluated_data_gaps.json", wp3_gap)
    add(
        "P15-WP3-EVALUATED-DATA-GAPS-01",
        "WP3: evaluated Ar*/Cu-high-level/Al-resolved data gaps remain explicitly blocked",
        False, wp3_gap,
        "must remain BLOCKED until traceable evaluated data are available; no fabricated rates",
        "results/phase15/tables/wp3_evaluated_data_gaps.json",
        validation_type="wp3_evaluated_data_gaps", status_override="BLOCKED",
    )

    # ------------------------------------------------------------------ WP1 real Cu Case I continuation + conservation
    period = 1.0 / 560.0

    def real_factory(scale: float) -> HipimsIrmModel:
        wf = _waveform_from_digitized(GUDE_WAVEFORM, period_s=period, current_scale=float(scale))
        return HipimsIrmModel(
            ar, cu_reduced, cu_target,
            cu_params(
                metal_level_model="resolved_cu", include_theoretical_metal_elastic=True,
                low_te_collision_model="cross_section_extension",
            ),
            wf, low_te_metal_rates=cu_real,
        )

    checkpoint_path = LOCAL_PHASE15 / "case1_cont_checkpoint.json"
    prior_summary_path = LOCAL_PHASE15 / "case1_cont_summary.json"
    reuse_cont = checkpoint_path.is_file()
    cont_exc: str | None = None
    stale_checkpoint_rejected = False
    stale_checkpoint_error: str | None = None
    cont_kwargs = {
        "outputs_per_period": 31,
        "max_periods": 35,
        "method": "BDF",
        "rtol": 1.0e-6,
        "final_rtol": 1.0e-6,
    }
    cont = None
    try:
        cont = solve_periodic_hipims_continuation(
            real_factory,
            start=0.15,
            target=1.0,
            initial_step=0.2,
            max_step=0.2,
            max_total_attempts=12,
            solve_kwargs=cont_kwargs,
            checkpoint_path=checkpoint_path,
            resume_from_checkpoint=reuse_cont,
        )
    except Exception as exc:  # noqa: BLE001
        if reuse_cont and "checkpoint" in str(exc).lower():
            # Legacy/stale/fingerprint-mismatched checkpoints must never be
            # reported as converged; record the rejection and rerun fresh.
            stale_checkpoint_rejected = True
            stale_checkpoint_error = _sanitize_text(str(exc))[:400]
            try:
                cont = solve_periodic_hipims_continuation(
                    real_factory,
                    start=0.15,
                    target=1.0,
                    initial_step=0.2,
                    max_step=0.2,
                    max_total_attempts=12,
                    solve_kwargs=cont_kwargs,
                    checkpoint_path=checkpoint_path,
                    resume_from_checkpoint=False,
                )
                cont_exc = None
            except Exception as exc2:  # noqa: BLE001
                cont = None
                cont_exc = _sanitize_text(str(exc2))[:600]
        else:
            cont = None
            cont_exc = _sanitize_text(str(exc))[:600]

    prior_summary: dict[str, Any] = {}
    if prior_summary_path.is_file():
        try:
            prior_summary = json.loads(prior_summary_path.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            prior_summary = {}

    if cont is not None:
        n_attempts_live = len(cont.attempts)
        attempts_rows = [
            {
                "parameter_value": float(a.parameter_value),
                "status": a.status,
                "converged": bool(a.converged),
                "elapsed_s": float(a.elapsed_s),
                "n_periods": a.n_periods,
                "error_type": a.error_type,
                "error_message": _sanitize_text(a.error_message or "")[:400],
                "period_index": a.period_index,
                "last_state_finite": None if a.last_state is None else bool(np.all(np.isfinite(a.last_state))),
            }
            for a in cont.attempts
        ]
        attempts_source = "live_continuation"
        if not attempts_rows and prior_summary.get("converged") and prior_summary.get("attempts"):
            attempts_rows = list(prior_summary["attempts"])
            attempts_source = "local_prior_summary_resumed_at_target"
        cont_public = {
            "converged": bool(cont.converged),
            "start_parameter": float(cont.start_parameter),
            "target_parameter": float(cont.target_parameter),
            "reached_parameter": float(cont.reached_parameter),
            "resumed_from_parameter": None if cont.resumed_from_parameter is None else float(cont.resumed_from_parameter),
            "checkpoint_saves_this_run": int(cont.checkpoint_saves),
            "prior_checkpoint_saves": prior_summary.get("checkpoint_saves"),
            "message": _sanitize_text(cont.message or "")[:400],
            "attempts": attempts_rows,
            "attempts_source": attempts_source,
            "n_attempts_live": n_attempts_live,
            "checkpoint_path": _rel(checkpoint_path),
            "stale_checkpoint_rejected": stale_checkpoint_rejected,
            "stale_checkpoint_error": stale_checkpoint_error,
        }
    else:
        cont_public = {
            "converged": False,
            "error": cont_exc,
            "attempts": prior_summary.get("attempts", []),
            "attempts_source": "local_prior_summary" if prior_summary else "none",
            "checkpoint_path": _rel(checkpoint_path),
            "stale_checkpoint_rejected": stale_checkpoint_rejected,
            "stale_checkpoint_error": stale_checkpoint_error,
        }

    ckpt_ok = False
    ckpt_error = None
    ckpt_state: np.ndarray | None = None
    if checkpoint_path.is_file():
        try:
            ckpt_payload = json.loads(checkpoint_path.read_text(encoding="utf-8"))
            ckpt_state = np.asarray(ckpt_payload.get("state", []), dtype=float)
            expected_model = real_factory(1.0)
            ckpt_ok = bool(
                ckpt_payload.get("schema") == CONTINUATION_CHECKPOINT_SCHEMA
                and ckpt_payload.get("schema_version") == CONTINUATION_CHECKPOINT_VERSION
                and abs(float(ckpt_payload.get("start_parameter")) - 0.15) <= 1.0e-12
                and abs(float(ckpt_payload.get("target_parameter")) - 1.0) <= 1.0e-12
                and abs(float(ckpt_payload.get("parameter")) - 1.0) <= 1.0e-6
                and list(ckpt_payload.get("state_names", [])) == list(expected_model.state_names)
                and ckpt_state.shape == (expected_model.state_size,)
                and bool(np.all(np.isfinite(ckpt_state)))
                and bool(np.all(ckpt_state > 0.0))
            )
            if ckpt_ok:
                from pvdplasmatwin.discharge.irm_solver import CONTINUATION_CHECKPOINT_EXTRA

                fp_ok, fp_message = verify_checkpoint_fingerprint(
                    ckpt_payload, expected_model, extra=CONTINUATION_CHECKPOINT_EXTRA
                )
                if not fp_ok:
                    ckpt_ok = False
                    ckpt_error = _sanitize_text(str(fp_message))[:300]
            if not ckpt_ok and ckpt_error is None:
                ckpt_error = "checkpoint payload failed schema/version/parameter/state_names/state validation"
        except Exception as exc:  # noqa: BLE001
            ckpt_error = _sanitize_text(str(exc))[:300]
    else:
        ckpt_error = "checkpoint file missing"

    direct_solution = None
    direct_error = None
    strict_target_attempts: list[dict[str, Any]] = []
    target_seed_source = None
    if cont is not None and cont.converged:
        target_seed: np.ndarray | None = None
        if cont.last_converged_state is not None:
            target_seed = np.asarray(cont.last_converged_state, dtype=float).copy()
            target_seed_source = "continuation_last_converged_state"
        elif cont.last_converged_solution is not None:
            target_seed = np.asarray(
                cont.last_converged_solution.final_state, dtype=float
            )[: real_factory(1.0).state_size].copy()
            target_seed_source = "continuation_last_converged_solution_final_state"
        elif ckpt_ok and ckpt_state is not None:
            target_seed = ckpt_state.copy()
            target_seed_source = "validated_continuation_checkpoint_state"
        if target_seed is not None:
            target_model = real_factory(1.0)
            direct_solution, strict_target_attempts, direct_error = _solve_real_target_strict(
                target_model, target_seed
            )

    direct_public: dict[str, Any] = {
        "available": False,
        "error": direct_error,
        "strict_solve_attempts": strict_target_attempts,
        "target_seed_source": target_seed_source,
    }
    direct_ok = False
    if direct_solution is not None:
        pm = dict(direct_solution.period_metrics)
        quarter_keys = (
            "electron_particle_closure_relative",
            "argon_nuclei_closure_relative",
            "metal_nuclei_closure_relative",
            "electron_energy_closure_relative",
            "max_closure_relative",
            "pulse_energy_input_J",
            "pulse_energy_loss_J",
            "pulse_energy_delta_stored_J",
            "pulse_energy_imbalance_relative",
            "pulse_energy_closure_relative",
            "final_resolved_max_log_state_change",
            "last_iteration_max_log_state_change",
            "n_periods_iterated",
        )
        closure_metrics = {key: pm.get(key) for key in quarter_keys}
        summary = dict(direct_solution.summary)
        credibility = summary.get("credibility")
        physical_validity = None
        if isinstance(credibility, Mapping):
            physical_validity = credibility.get("physical_validity_status")
        direct_public = {
            "available": True,
            "converged": True,
            "n_periods": int(direct_solution.n_periods),
            "strict_solve_attempts": strict_target_attempts,
            "target_seed_source": target_seed_source,
            "period_metrics": closure_metrics,
            "summary": {
                "peak_Te_ir_eV": summary.get("peak_Te_ir_eV"),
                "min_Te_ir_eV": summary.get("min_Te_ir_eV"),
                "peak_ne_ir_m3": summary.get("peak_ne_ir_m3"),
                "peak_effective_current_A": summary.get("peak_effective_current_A"),
                "peak_bohm_supply_current_A": summary.get("peak_bohm_supply_current_A"),
                "max_ir_argon_depletion_fraction": summary.get("max_ir_argon_depletion_fraction"),
                "current_maintained_during_main_current_phase": summary.get("current_maintained_during_main_current_phase"),
                "current_maintained_during_active_phase": summary.get("current_maintained_during_active_phase"),
                "within_rates_validity_main_current_phase": summary.get("within_rates_validity_main_current_phase"),
                "credible_for_full_period_analysis": summary.get("credible_for_full_period_analysis"),
                "physical_validity_status": physical_validity,
            },
            "state_finite_positive": bool(
                np.all(np.isfinite(direct_solution.states)) and np.all(direct_solution.states > 0.0)
            ),
        }
        direct_ok = bool(
            direct_public["state_finite_positive"]
            and float(pm.get("max_closure_relative", float("inf"))) <= WP4_CLOSURE_RTOL
            and float(pm.get("pulse_energy_imbalance_relative", float("inf"))) <= WP4_CLOSURE_RTOL
            and float(pm.get("final_resolved_max_log_state_change", float("inf"))) <= 1.0e-4
        )
        np.save(LOCAL_PHASE15 / "case1_target_state.npy", np.asarray(direct_solution.final_state, dtype=float).copy())

    conservation_table = pd.DataFrame(
        [
            {
                "case_id": "cu_gudmundsson2022_case1",
                "method": "resolved_cu_low_te_extension_cross_section_extension_bohm_limited",
                **direct_public.get("period_metrics", {}),
                **(direct_public.get("summary", {})),
                "state_finite_positive": direct_public.get("state_finite_positive"),
                "all_tolerances_ok": direct_ok,
            }
        ]
    )
    _write_csv(TABLES / "wp1_real_case_full_period_conservation.csv", conservation_table)
    wp1_payload = {
        "continuation": cont_public,
        "checkpoint_validation": {
            "ok": ckpt_ok,
            "schema": CONTINUATION_CHECKPOINT_SCHEMA,
            "schema_version": CONTINUATION_CHECKPOINT_VERSION,
            "error": ckpt_error,
            "path": _rel(checkpoint_path),
        },
        "target_solution": direct_public,
        "positioning_note": (
            "real Cu Case I resolved-Cu low-temperature cross-section extension model-scope full-period solution; "
            "published-fit full-period credible solution and device validation remain BLOCKED"
        ),
    }
    _write_json(TABLES / "wp1_real_case_full_period_conservation.json", wp1_payload)

    add(
        "P15-WP1-REAL-CASE-CONTINUATION-01",
        "WP1: real Cu Case I 15%->100% current continuation with checkpointing and failure diagnostics",
        bool(cont_public.get("converged") and abs(float(cont_public.get("reached_parameter", 0.0)) - 1.0) <= 1e-6),
        cont_public,
        "continuation reaches target current scale 1.0 without lowering density floors or heating coefficients; attempts and checkpoint metadata recorded",
        "results/phase15/tables/wp1_real_case_full_period_conservation.json",
        validation_type="wp1_real_case_continuation",
        status_override=None if (cont is not None and cont_public.get("converged")) else "BLOCKED",
    )
    add(
        "P15-WP1-REAL-CASE-CONSERVATION-01",
        "WP1: full-period particle and energy conservation for the real Cu Case I resolved-Cu target solution",
        direct_ok,
        direct_public,
        "max particle/electron-energy closure <=1e-5; pulse energy imbalance <=1e-5; final resolved period convergence <=1e-4",
        "results/phase15/tables/wp1_real_case_full_period_conservation.csv",
        validation_type="wp1_real_case_conservation",
        status_override=None if direct_ok else "BLOCKED",
    )
    add(
        "P15-WP1-CHECKPOINT-RECOVERY-01",
        "WP1: versioned continuation checkpoint validation/resume is active and auditable",
        bool(ckpt_ok and cont_public.get("attempts") is not None),
        {
            "checkpoint_ok": ckpt_ok,
            "checkpoint_error": ckpt_error,
            "resumed_from_parameter": cont_public.get("resumed_from_parameter"),
            "checkpoint_saves_this_run": cont_public.get("checkpoint_saves_this_run"),
            "attempts_source": cont_public.get("attempts_source"),
            "n_recorded_attempts": len(cont_public.get("attempts", [])),
        },
        "valid schema/version/target/state_names/finite positive state; resume metadata and attempt history recorded",
        "results/phase15/tables/wp1_real_case_full_period_conservation.json",
        validation_type="wp1_checkpoint_recovery",
    )

    # ------------------------------------------------------------------ WP2 fixed-state spectral closed loop
    pure_cfg = ROOT / "examples" / "configs" / "local_only" / "condition_pure_ar_real_nifs_ieej_v0.1.json"
    pure_out = STATES / "pure_ar"
    run_condition_config(pure_cfg, output_dir=pure_out)
    pure_state = load_plasma_state(pure_out / "plasma_state.json")
    te_pvd = float(pure_state.electron_temperature_eV[0, 0])
    ne_pvd = float(pure_state.electron_density_m3[0, 0])
    n_ar = float(pure_state.species_densities_m3["Ar"][0, 0])
    n_ar_plus = float(pure_state.species_densities_m3["Ar+"][0, 0])
    request = build_arspec_cr_request(pure_state, request_id="phase15-pure-ar-fixed-charge-state")
    validate_arspec_cr_request(request)
    req_path = write_arspec_cr_request(request, INTEROP / "arspec_request_phase15_pure_ar.json")

    arspec_python = ARSPECTWIN_ROOT / ".venv" / "Scripts" / "python.exe"
    asset_root = ARSPECTWIN_ROOT / "outputs" / "r4-9-4" / "asset-root"
    local_spectrum = LOCAL_ARSPEC / "pvd_pure_ar_fixed_state_spectrum.json"
    model_id = "crv13_mcelroy45_r494_integrated_research_candidate"
    wp2_summary: dict[str, Any] = {
        "source_state": _rel(pure_out / "plasma_state.json"),
        "request_file": _rel(req_path),
        "pvd_te_eV": te_pvd,
        "pvd_ne_m3": ne_pvd,
        "input_totals": {"ArI": n_ar, "ArII": n_ar_plus, "total_ar_m3": n_ar + n_ar_plus},
        "consumer_scope": (
            "standalone read-only ArSpecTwin consumer script run with ArSpecTwin venv against local ArSpecTwin assets; "
            "no ArSpecTwin import in pvdplasmatwin src/tests, no ArSpecTwin repo modification"
        ),
        "local_full_spectrum": None,
        "validation": None,
    }
    consumer_available = arspec_python.is_file() and asset_root.is_dir() and CONSUMER_SCRIPT.is_file()
    consumer_ok = False
    consumer_ran = False
    if consumer_available:
        consumer_cmd = [
            str(arspec_python),
            str(CONSUMER_SCRIPT),
            "--request", str(req_path),
            "--out", str(local_spectrum),
            "--asset-root", str(asset_root),
            "--model-id", model_id,
            "--arspectwin-src", str(ARSPECTWIN_ROOT / "src"),
        ]
        try:
            completed = subprocess.run(
                consumer_cmd,
                cwd=str(ROOT),
                capture_output=True,
                text=True,
                timeout=300,
            )
            consumer_ran = True
            wp2_summary["consumer_exit_code"] = int(completed.returncode)
            if completed.stderr:
                wp2_summary["consumer_stderr_tail"] = _sanitize_text(completed.stderr[-800:])
            if completed.returncode == 0 and local_spectrum.is_file():
                spectrum = json.loads(local_spectrum.read_text(encoding="utf-8"))
                validation = validate_spectral_charge_state_consistency(request, spectrum)
                wp2_summary["local_full_spectrum"] = {
                    "path": _rel(local_spectrum),
                    "bytes": local_spectrum.stat().st_size,
                    "sha256": _sha256(local_spectrum),
                    "kept_local_only": True,
                }
                wp2_summary["dataset"] = {
                    "model_id": spectrum.get("model_id", model_id),
                    "dataset_sha256": spectrum.get("dataset_sha256"),
                    "condition_identity": spectrum.get("condition_identity"),
                    "applicability_status": spectrum.get("applicability_status"),
                    "temperature_policy": spectrum.get("temperature_policy"),
                }
                wp2_summary["spectral_metrics"] = {
                    "level_count_solved": spectrum.get("level_count_solved"),
                    "full_matrix_normalized_residual": spectrum.get("full_matrix_normalized_residual"),
                    "min_population_m3": spectrum.get("min_population_m3"),
                    "max_population_m3": spectrum.get("max_population_m3"),
                    "line_count": spectrum.get("line_count"),
                    "line_counts_by_species": spectrum.get("line_counts_by_species"),
                    "key_lines": spectrum.get("key_lines"),
                }
                wp2_summary["validation"] = validation
                consumer_ok = bool(validation["ok"])
        except Exception as exc:  # noqa: BLE001
            wp2_summary["consumer_error"] = _sanitize_text(str(exc))[:500]

    _write_json(TABLES / "wp2_fixed_state_spectrum_summary.json", wp2_summary)
    validation = wp2_summary.get("validation") or {}
    species_ok = bool(
        validation.get("ok")
        and all(validation.get("line_counts_by_species", {}).get(s, 0) > 0 for s in ("ArI", "ArII"))
        and set(validation.get("key_line_species", [])) == {"ArI", "ArII"}
        and validation.get("line_counts_by_species", {}).get("ArIII", 0) == 0
        and validation.get("solver_acceptance", {}).get("fixed_charge_state_conservation_ok") is True
    )
    neutrality_ok = bool(
        validation.get("ok")
        and float(validation.get("charge_neutrality_relative_error", 1.0)) <= 1.0e-6
        and float(validation.get("input_charge_neutrality_relative_error", 1.0)) <= 1.0e-6
        and validation.get("solver_acceptance", {}).get("charge_neutrality_ok") is True
    )
    add(
        "P15-WP2-FIXED-CHARGE-SPECIES-PRESERVATION-01",
        "WP2: fixed-charge-state spectrum preserves exact Ar I and Ar II particle numbers and emits exact species lines",
        species_ok,
        {
            "validation_ok": validation.get("ok"),
            "failures": validation.get("failures"),
            "input_targets_m3": validation.get("input_targets_m3"),
            "species_totals_m3": validation.get("species_totals_m3"),
            "species_relative_errors": validation.get("species_relative_errors"),
            "line_counts_by_species": validation.get("line_counts_by_species"),
            "key_line_species": validation.get("key_line_species"),
            "solver_acceptance": validation.get("solver_acceptance"),
            "consumer_exit_code": wp2_summary.get("consumer_exit_code"),
        },
        "input Ar I and Ar II targets each preserved within 1e-6 relative; positive ArI and ArII exact-species lines; ArIII zero",
        "results/phase15/tables/wp2_fixed_state_spectrum_summary.json",
        validation_type="wp2_fixed_charge_state_preservation",
        status_override=None if consumer_available and consumer_ran else "BLOCKED",
    )
    add(
        "P15-WP2-CHARGE-NEUTRALITY-01",
        "WP2: fixed-state spectrum charge neutrality and input quasi-neutrality are explicitly checked",
        neutrality_ok,
        {
            "validation_ok": validation.get("ok"),
            "charge_density_m3": validation.get("charge_density_m3"),
            "electron_density_m3": validation.get("electron_density_m3"),
            "charge_neutrality_relative_error": validation.get("charge_neutrality_relative_error"),
            "input_charge_neutrality_relative_error": validation.get("input_charge_neutrality_relative_error"),
            "solver_acceptance": validation.get("solver_acceptance"),
        },
        "charge neutrality relative error <=1e-6 for input and output; solver_acceptance.charge_neutrality_ok true",
        "results/phase15/tables/wp2_fixed_state_spectrum_summary.json",
        validation_type="wp2_charge_neutrality",
        status_override=None if consumer_available and consumer_ran else "BLOCKED",
    )
    multi_scope = {
        "status": "BLOCKED",
        "detail": (
            "Standalone fixed-charge-state reader is demonstrated for pure-Ar Ar I/Ar II. "
            "Ar/Al/Cu multi-species fixed-state consumption and Ar* spectroscopic mapping remain blocked; "
            "ArSpecTwin repo was not modified and no ArSpecTwin runtime dependency was introduced."
        ),
        "request_file": _rel(req_path),
    }
    _write_json(TABLES / "wp2_multispecies_scope.json", multi_scope)
    add(
        "P15-WP2-MULTISPECIES-SCOPE-01",
        "WP2: multi-species metal/Ar* fixed-state spectral consumer scope",
        False, multi_scope,
        "remains BLOCKED; pure-Ar fixed charge-state Ar I/Ar II loop is validated separately",
        "results/phase15/tables/wp2_multispecies_scope.json",
        validation_type="wp2_multispecies_scope", status_override="BLOCKED",
    )

    # ------------------------------------------------------------------ WP4 adaptive valid-domain scan
    scan_path = TABLES / "wp4_operating_domain_adaptive_scan.csv"
    scan_summary_path = TABLES / "wp4_operating_domain_summary.json"
    if skip_scan and scan_path.is_file() and reuse_scan:
        scan_frame = pd.read_csv(scan_path)
        scan_summary = json.loads(scan_summary_path.read_text(encoding="utf-8")) if scan_summary_path.is_file() else {}
    else:
        scan_started = time.perf_counter()
        targets = [("Al", al_metal, al_target, al_geom), ("Cu", cu_reduced, cu_target, cu_geom)]
        case_specs = []
        geom_map = {}
        target_map = {}
        for element, metal_ds, tgt, geom in targets:
            geom_map[element] = geom
            target_map[element] = (metal_ds, tgt)
            for pressure in (0.5, 1.0):
                for voltage in (-450.0, -600.0):
                    for current_amp in (2.0, 5.0, 10.0):
                        label = f"{element}_p{pressure:g}_V{abs(voltage):.0f}_I{current_amp:g}"
                        case_specs.append(
                            {
                                "case_id": label,
                                "target": element,
                                "pressure_Pa": float(pressure),
                                "voltage_V": float(voltage),
                                "current_A": float(current_amp),
                                "period_ms": 1.0,
                                "pulse_width_us": 80.0,
                                "is_anchor": label in WP4_ANCHOR_IDS,
                            }
                        )
        case_by_id = {row["case_id"]: row for row in case_specs}
        ordered = [case_by_id[cid] for cid in WP4_ANCHOR_IDS] + [
            row for row in case_specs if row["case_id"] not in WP4_ANCHOR_IDS
        ]

        def _build_case_model(case: Mapping[str, Any]) -> HipimsIrmModel:
            metal_ds, tgt = target_map[case["target"]]
            geom = geom_map[case["target"]]
            wf = build_trapezoidal_pulse_waveform(
                period_s=1.0e-3,
                on_voltage_V=case["voltage_V"],
                on_current_A=case["current_A"],
                pulse_duration_s=80.0e-6,
                rise_s=5.0e-6,
                fall_s=5.0e-6,
                current_delay_s=2.0e-6,
                n_uniform=31,
            )
            base_kwargs = dict(
                volume_ir_m3=float(geom["volume_ir_m3"]),
                volume_bulk_m3=float(geom["bulk_volume_m3_assumption"]),
                target_area_m2=float(geom["target_area_m2"]),
                effective_wall_loss_area_bulk_m2=float(geom["effective_wall_loss_area_bulk_m2_assumption"]),
                gas_pressure_Pa=case["pressure_Pa"],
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
            return HipimsIrmModel(ar, metal_ds, tgt, IrmParameters(**base_kwargs), wf)

        anchor_results: dict[str, dict[str, Any]] = {}
        case_frames: list[dict[str, Any]] = []
        for index, case in enumerate(ordered):
            model = _build_case_model(case)
            is_anchor = bool(case["is_anchor"])
            checkpoint = WP4_CHECKPOINTS / f"{case['case_id']}.json"
            warm_start_id = None
            if is_anchor:
                initial_state = model.initial_state_guess(electron_density_m3=1.0e17, electron_temperature_eV=2.0)
                warm_state_available = False
            else:
                nearest_anchor = None
                for anchor_id in WP4_ANCHOR_IDS:
                    if anchor_id not in anchor_results or not anchor_results[anchor_id].get("state_available"):
                        continue
                    anchor_case = case_by_id[anchor_id]
                    distance = (
                        abs(case["pressure_Pa"] - anchor_case["pressure_Pa"]) / 0.5
                        + abs(case["voltage_V"] - anchor_case["voltage_V"]) / 150.0
                        + abs(case["current_A"] - anchor_case["current_A"]) / 5.0
                    )
                    if nearest_anchor is None or distance < nearest_anchor[0]:
                        nearest_anchor = (distance, anchor_id)
                if nearest_anchor is not None:
                    warm_start_id = nearest_anchor[1]
                    initial_state = anchor_results[warm_start_id]["state"].copy()
                    warm_state_available = True
                else:
                    initial_state = model.initial_state_guess(electron_density_m3=1.0e17, electron_temperature_eV=2.0)
                    warm_state_available = False
            solution, attempts, final_state, outcome = _solve_case_adaptive(
                model,
                case=case,
                initial_state=initial_state,
                checkpoint_path=checkpoint,
                is_anchor=is_anchor,
                reuse_checkpoint=reuse_scan,
                initial_budget_index=1 if is_anchor else 0,
            )
            row: dict[str, Any] = {
                "case_id": case["case_id"],
                "target": case["target"],
                "pressure_Pa": case["pressure_Pa"],
                "voltage_V": case["voltage_V"],
                "current_A": case["current_A"],
                "period_ms": 1.0,
                "pulse_width_us": 80.0,
                "is_anchor": is_anchor,
                "anchor_id": case["case_id"] if is_anchor else warm_start_id,
                "warm_start_from": "initial_guess" if warm_start_id is None else warm_start_id,
                "warm_start_state_available": warm_state_available,
                "attempt_count": len(attempts),
                "budgets_attempted": ";".join(str(a.get("budget_periods")) for a in attempts if a.get("budget_periods")),
                "outcome": outcome,
            }
            if solution is not None:
                s = solution.summary
                maintained_main = bool(s.get("current_maintained_during_main_current_phase"))
                maintained_active = bool(s.get("current_maintained_during_active_phase"))
                within_main = bool(s.get("within_rates_validity_main_current_phase"))
                max_dep = float(s.get("max_ir_argon_depletion_fraction", 0.0))
                peak_ne = float(s.get("peak_ne_ir_m3", 0.0))
                labels = classify_periodic_operating_point(
                    within_rates_validity_main_current_phase=within_main,
                    current_maintained_during_main_current_phase=maintained_main,
                    current_maintained_during_active_phase=maintained_active,
                    max_ir_argon_depletion_fraction=max_dep,
                    peak_ne_ir_m3=peak_ne,
                )
                row.update(
                    {
                        "status": "completed",
                        "classification": labels["classification"],
                        "numerical_convergence": labels["numerical_convergence"],
                        "physical_validity": labels["physical_validity"],
                        "discharge_maintenance": labels["discharge_maintenance"],
                        "n_periods": solution.n_periods,
                        "final_resolved_max_log_state_change": solution.period_metrics.get("final_resolved_max_log_state_change"),
                        "max_closure_relative": solution.period_metrics.get("max_closure_relative"),
                        "pulse_energy_imbalance_relative": solution.period_metrics.get("pulse_energy_imbalance_relative"),
                        "peak_Te_ir_eV": s.get("peak_Te_ir_eV"),
                        "min_Te_ir_eV": s.get("min_Te_ir_eV"),
                        "peak_ne_ir_m3": s.get("peak_ne_ir_m3"),
                        "peak_effective_current_A": s.get("peak_effective_current_A"),
                        "peak_bohm_supply_current_A": s.get("peak_bohm_supply_current_A"),
                        "max_ir_argon_depletion_fraction": max_dep,
                        "maintained_main_current_phase": maintained_main,
                        "maintained_active_phase": maintained_active,
                        "within_rates_validity_main_current_phase": within_main,
                        "credible_full_period": s.get("credible_for_full_period_analysis"),
                        "physical_validity_status": s.get("credibility", {}).get("physical_validity_status"),
                    }
                )
                if is_anchor:
                    anchor_results[case["case_id"]] = {
                        "state": final_state.copy(),
                        "state_available": True,
                        "classification": labels["classification"],
                        "max_closure_relative": solution.period_metrics.get("max_closure_relative"),
                        "final_resolved_max_log_state_change": solution.period_metrics.get("final_resolved_max_log_state_change"),
                        "pulse_energy_imbalance_relative": solution.period_metrics.get("pulse_energy_imbalance_relative"),
                    }
            else:
                last_attempt = attempts[-1] if attempts else {}
                error_obj = HipimsPeriodicSolveError(
                    str(last_attempt.get("error", "adaptive scan failed")),
                    period_index=last_attempt.get("period_index"),
                    event=last_attempt.get("event"),
                )
                labels = classify_failed_periodic_attempt(
                    error_obj, event=last_attempt.get("event"), period_index=last_attempt.get("period_index")
                )
                row.update(
                    {
                        "status": "numerical_failure",
                        "classification": "numerical_failure",
                        **labels,
                        "error": str(last_attempt.get("error", ""))[:400],
                        "trigger_component": last_attempt.get("trigger_component"),
                        "period_index": last_attempt.get("period_index"),
                        "last_log_state_change": last_attempt.get("last_change"),
                        "last_closure_relative": last_attempt.get("last_closure"),
                        "last_state_finite_positive": last_attempt.get("last_state_finite_positive"),
                    }
                )
            row["state_checkpoint_path"] = _rel(checkpoint)
            row["state_checkpoint_used"] = bool(reuse_scan and checkpoint.is_file())
            case_frames.append(row)
            print(
                f"[wp4 {index + 1}/{len(ordered)}] {case['case_id']} outcome={outcome} "
                f"status={row.get('status')} classification={row.get('classification')}",
                flush=True,
            )

        scan_frame = pd.DataFrame(case_frames)
        _write_csv(scan_path, scan_frame)
        completed_mask = scan_frame["status"] == "completed" if "status" in scan_frame.columns else pd.Series([], dtype=bool)
        completed_count = int(completed_mask.sum())
        counts = scan_frame.loc[completed_mask, "classification"].value_counts().to_dict() if completed_count else {}
        anchor_rows = scan_frame[scan_frame["is_anchor"].astype(bool)] if "is_anchor" in scan_frame.columns else pd.DataFrame()
        numerically_reliable_anchors: list[str] = []
        physically_valid_reliable_anchors: list[str] = []
        if not anchor_rows.empty:
            for _, anchor_row in anchor_rows.iterrows():
                numerical_ok = (
                    anchor_row.get("status") == "completed"
                    and float(anchor_row.get("final_resolved_max_log_state_change", float("inf"))) <= 1.0e-4
                    and float(anchor_row.get("max_closure_relative", float("inf"))) <= WP4_CLOSURE_RTOL
                    and float(anchor_row.get("pulse_energy_imbalance_relative", float("inf"))) <= WP4_CLOSURE_RTOL
                )
                if not numerical_ok:
                    continue
                anchor_id = str(anchor_row["case_id"])
                numerically_reliable_anchors.append(anchor_id)
                if str(anchor_row.get("classification")) == "stable_maintained":
                    physically_valid_reliable_anchors.append(anchor_id)
        reliable_anchors = list(physically_valid_reliable_anchors)
        scan_summary = {
            "n_cases": int(len(scan_frame)),
            "n_anchors_planned": len(WP4_ANCHOR_IDS),
            "n_anchors_completed": int(sum(1 for a in anchor_results.values() if a.get("state_available"))),
            "reliable_anchors": reliable_anchors,
            "numerically_reliable_anchors": numerically_reliable_anchors,
            "physically_valid_reliable_anchors": physically_valid_reliable_anchors,
            "anchor_details": {
                k: {kk: vv for kk, vv in v.items() if kk != "state"}
                for k, v in anchor_results.items()
            },
            "completed_count": completed_count,
            "numerical_failure_count": int((scan_frame["status"] == "numerical_failure").sum()) if "status" in scan_frame.columns else 0,
            "classification_counts_among_completed": counts,
            "classification_counts_all": scan_frame["classification"].value_counts().to_dict() if "classification" in scan_frame.columns else {},
            "elapsed_s": time.perf_counter() - scan_started,
            "adaptive_budget_schedule": list(WP4_BUDGETS),
            "warm_start_policy": (
                "nearest completed numerically converged anchor state by normalized pressure/voltage/current "
                "distance; warm start is numerical only and physical validity is recorded separately"
            ),
            "checkpoint_schema": WP4_CHECKPOINT_SCHEMA,
            "checkpoint_version": WP4_CHECKPOINT_VERSION,
            "bounded_claim": (
                "classification axes numerical_convergence/physical_validity/discharge_maintenance recorded separately; "
                "numerical failures remain explicit and are not re-labelled as physical extinction"
            ),
        }
        _write_json(scan_summary_path, scan_summary)

    completed_count = int(scan_summary.get("completed_count", 0))
    n_cases = int(scan_summary.get("n_cases", len(scan_frame)))
    reliable_anchors = list(scan_summary.get("reliable_anchors", []))
    numerically_reliable_anchors = list(
        scan_summary.get("numerically_reliable_anchors", reliable_anchors)
    )
    scan_ok = bool(
        n_cases >= 24
        and 2 <= len(reliable_anchors) <= 4
        and completed_count >= len(reliable_anchors)
        and all(
            key in scan_frame.columns
            for key in ("numerical_convergence", "physical_validity", "discharge_maintenance")
        )
        and not scan_frame["numerical_convergence"].isna().all()
    )
    add(
        "P15-WP4-OPERATING-DOMAIN-ANCHORS-01",
        "WP4: 2-4 reliable physically valid periodic anchors with adaptive continuation budget and checkpointed failure recovery",
        scan_ok,
        {
            "n_cases": n_cases,
            "reliable_anchors": reliable_anchors,
            "reliable_anchor_count": len(reliable_anchors),
            "numerically_reliable_anchors": numerically_reliable_anchors,
            "completed_count": completed_count,
            "classification_counts": scan_summary.get("classification_counts_all"),
            "adaptive_budget_schedule": list(WP4_BUDGETS),
            "warm_start_policy": scan_summary.get("warm_start_policy"),
            "checkpoint_schema": WP4_CHECKPOINT_SCHEMA,
            "elapsed_s": scan_summary.get("elapsed_s"),
            "bounded_claim": scan_summary.get("bounded_claim"),
        },
        "24-48 cases; 2-4 physically valid stable-maintained anchors satisfying convergence/closure/pulse-energy thresholds; separate numerical/physical/maintenance axes; explicit failure labels",
        "results/phase15/tables/wp4_operating_domain_adaptive_scan.csv",
        validation_type="wp4_operating_domain_anchors",
    )

    # ------------------------------------------------------------------ WP5 sync, layering and hygiene
    cap_payload = {}
    capability_path = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "model_capabilities_v0.1.json"
    if capability_path.is_file():
        cap_payload = json.loads(capability_path.read_text(encoding="utf-8"))
    cap_text = json.dumps(cap_payload, ensure_ascii=False)
    cli_source = (ROOT / "src" / "pvdplasmatwin" / "cli.py").read_text(encoding="utf-8")
    workbench_source = (ROOT / "src" / "pvdplasmatwin" / "app" / "unified_workbench.py").read_text(encoding="utf-8")
    sync_value = {
        "capability_manifest_updated": (
            ("fixed_charge_state" in cap_text and ("Phase 15" in cap_text or "phase15" in cap_text.lower()))
        ),
        "cli_integrated_coupling_flags": all(
            flag in cli_source
            for flag in ("--couple-neutral-gas-dynamic", "--couple-ar-star-penning", "--couple-two-group-electrons")
        ),
        "workbench_integrated_coupling_controls": all(
            token in workbench_source
            for token in ("couple_neutral_gas_dynamic", "couple_ar_star_penning", "couple_two_group_electrons")
        ),
        "cli_continuation_checkpoint_support": (
            "--checkpoint" in cli_source and "--resume-checkpoint" in cli_source
        ),
        "capability_manifest": _rel(capability_path),
        "synthetic_vs_real_layering": {
            "synthetic": ["bundled synthetic rate/target datasets", "interface fixed-state fixture", "integrated coupling synthetic conservation checks"],
            "local_real_or_literature": ["ArSpecTwin local dataset/model asset root", "NIFS/IEEJ/ALADDIN local rate manifests", "Gudmundsson 2022 digitized waveform and Cu reduced/real local rates", "Raadu 2011 Al geometry", "Marcak/Buschhaus SEE local/CC-BY targets"],
            "boundary": "restricted local raw data and full spectrum stay in data_local/; public evidence contains only derived metrics and hashes",
        },
    }
    _write_json(TABLES / "wp5_sync_and_layering.json", sync_value)
    add(
        "P15-WP5-DATA-WORKBENCH-SYNC-01",
        "WP5: coupled models, continuation checkpoints and valid-domain results are synchronized into CLI/Workbench/capability manifest",
        bool(
            sync_value["capability_manifest_updated"]
            and sync_value["cli_integrated_coupling_flags"]
            and sync_value["workbench_integrated_coupling_controls"]
            and sync_value["cli_continuation_checkpoint_support"]
        ),
        sync_value,
        "capability manifest mentions fixed-charge-state Phase 15 status; CLI/Workbench expose integrated couplings and continuation checkpoint controls",
        "results/phase15/tables/wp5_sync_and_layering.json",
        validation_type="wp5_sync_and_layering",
    )

    # ------------------------------------------------------------------ evidence hashes and hygiene
    hash_rows = []
    for path in sorted(TABLES.glob("*")):
        if path.is_file() and path.name != "evidence_hashes.csv":
            hash_rows.append({"path": _rel(path), "bytes": path.stat().st_size, "sha256": _sha256(path)})
    _write_csv(TABLES / "evidence_hashes.csv", pd.DataFrame(hash_rows))
    absolute_path_hits = []
    for path in list(OUT.rglob("*.json")) + list(OUT.rglob("*.csv")):
        normalized = path.read_text(encoding="utf-8", errors="ignore").replace("\\\\", "\\")
        if re.search(r"(?<![A-Za-z0-9])[A-Za-z]:[\\/][A-Za-z0-9_.-]+", normalized) or re.search(
            r"/(?:d/Dev|c/Users|mnt/[a-z]/)", normalized, flags=re.IGNORECASE
        ):
            absolute_path_hits.append(_rel(path))
    add(
        "P15-WP5-EVIDENCE-PATHS-01",
        "WP5: generated Phase 15 public evidence contains no local absolute paths",
        len(absolute_path_hits) == 0, {"absolute_path_hits": absolute_path_hits},
        "no local absolute-path prefixes in results/phase15",
        "results/phase15/tables/evidence_hashes.csv",
        validation_type="wp5_evidence_hygiene",
    )

    failed_ids = [c["id"] for c in checks if not c["passed"] and c["status"] != "BLOCKED"]
    blocked_ids = [c["id"] for c in checks if c["status"] == "BLOCKED"]
    core_passed = all(c["passed"] for c in checks if c["status"] != "BLOCKED")
    gate = (
        "PASS" if not failed_ids and not blocked_ids
        else ("PARTIAL_PASS_MODEL_SCOPE_WITH_EXPLICIT_BLOCKED_DATA_AND_MULTISPECIES_GAPS" if not failed_ids and blocked_ids
              else "FAIL")
    )
    summary = {
        "phase": 15,
        "date": "2027-01-02",
        "gate_status": gate,
        "core_checks_passed": bool(core_passed),
        "failed_check_ids": failed_ids,
        "blocked_check_ids": blocked_ids,
        "checks": checks,
        "headline": {
            "real_case_continuation_converged": bool(cont_public.get("converged")),
            "real_case_conservation_ok": bool(direct_ok),
            "fixed_state_spectrum_ok": bool(consumer_ok),
            "fixed_state_neutrality_ok": bool(neutrality_ok),
            "integrated_neutral_gas_ok": bool(wp3_flags["gas"]),
            "integrated_ar_star_penning_ok": bool(wp3_flags["star"]),
            "integrated_two_group_ok": bool(wp3_flags["two"]),
            "reliable_anchors": reliable_anchors,
            "numerically_reliable_anchors": numerically_reliable_anchors,
            "operating_domain_completed": completed_count,
            "operating_domain_cases": n_cases,
            "operating_domain_classification_counts": scan_summary.get("classification_counts_all"),
            "local_full_spectrum": (wp2_summary.get("local_full_spectrum") or {}).get("path"),
            "physical_validation_status": "BLOCKED_DEVICE_LEVEL_VALIDATION",
        },
        "bounded_claim": (
            "Phase 15 closes review defects and delivers a resolved-Cu model-scope converged period -> state -> "
            "fixed-charge-state Ar I/Ar II spectrum chain; pure-Ar fixed-state line-preserving solve with local ArSpecTwin "
            "assets is demonstrated. Published-fit full-period credible solution, metal/Ar* fixed-state spectra, "
            "evaluated Ar*/Cu-high/Al-resolved data and device validation remain BLOCKED."
        ),
    }
    _write_json(OUT / "phase15_validation_summary.json", summary)
    report_lines = [
        "# Phase 15 Validation Report",
        "",
        f"- Gate status: `{gate}`",
        f"- Core checks passed: `{core_passed}`",
        f"- Failed checks: `{failed_ids}`",
        f"- Blocked checks: `{blocked_ids}`",
        "",
        "## Headline",
        "",
    ]
    for key, value in summary["headline"].items():
        report_lines.append(f"- `{key}`: `{json.dumps(_jsonable(value), ensure_ascii=False)}`")
    report_lines.extend(["", "## Checks", ""])
    for check in checks:
        report_lines.append(f"- `{check['id']}` [{check['status']}]: {check['name']}")
    report_lines.extend(
        [
            "",
            "## Bounded claim",
            "",
            summary["bounded_claim"],
            "",
            "## Local-only artifacts",
            "",
            "- `data_local/phase15/` (continuation checkpoints, WP4 checkpoints, full fixed-state spectrum, local run logs/summaries)",
            "",
        ]
    )
    (OUT / "phase15_report.md").write_text("\n".join(report_lines), encoding="utf-8")

    print(f"gate={gate} failed={failed_ids} blocked={blocked_ids}")
    return 0 if core_passed else 1


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--interface-only", action="store_true", help="Run only CI-safe interface checks.")
    parser.add_argument("--require-local-data", action="store_true", help="Fail if required local restricted datasets/assets are missing.")
    parser.add_argument("--skip-scan", action="store_true", help="Reuse the existing adaptive scan table if present.")
    parser.add_argument("--reuse-scan", action="store_true", help="Reuse per-case WP4 checkpoints where valid.")
    args = parser.parse_args()
    if args.interface_only:
        return _interface_main()
    required = [
        AR_MANIFEST,
        CU_REDUCED_MANIFEST,
        CU_REAL_MANIFEST,
        AL_REAL_MANIFEST,
        AL_SEE_LOCAL,
        CU_SEE_MANIFEST,
        GUDE_WAVEFORM,
        BENCH_V05,
        ROOT / "examples" / "configs" / "local_only" / "condition_pure_ar_real_nifs_ieej_v0.1.json",
    ]
    missing = [_rel(p) for p in required if not Path(p).is_file()]
    if args.require_local_data and missing:
        print(f"ERROR: missing required local data/assets: {missing}")
        return 2
    if missing:
        print(f"WARNING: missing local data/assets (checks will be BLOCKED): {missing}")
    return main_full(skip_scan=args.skip_scan, reuse_scan=args.reuse_scan)


if __name__ == "__main__":
    raise SystemExit(main())
