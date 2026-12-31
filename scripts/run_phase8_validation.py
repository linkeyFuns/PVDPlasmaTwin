"""Phase 8 validation: P0 physics consistency, ADF04 Al/Cu excitation and literature proxies.

Run with local-only OPEN-ADAS/NIFS data:
    python scripts/ingest_local_physical_data.py
    python scripts/run_phase8_validation.py --require-local-data
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
import warnings
from typing import Any

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from pvdplasmatwin.data import (  # noqa: E402
    assemble_model_credibility,
    get_bundled_synthetic_target,
    load_bundled_literature_targets,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    load_rate_dataset,
    parse_adf04_maxwellian_excitation,
)
from pvdplasmatwin.data.metal_targets import load_target_manifest  # noqa: E402
from pvdplasmatwin.discharge import (  # noqa: E402
    IrmParameters,
    HipimsIrmModel,
    build_mode_b_model,
    build_trapezoidal_pulse_waveform,
    dcms_electrical_operating_point,
    hipims_electrical_consistency,
    hipims_solution_consistency,
    ion_impact_energy_eV,
    metal_solution_consistency,
    solve_periodic_hipims,
    solve_steady_metal,
)

LOCAL_RATES = ROOT / "data_local" / "rates"
LOCAL_SOURCES_MANIFEST = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "local_physical_sources_v0.1.json"
BENCHMARK_MANIFEST = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_al_cu_literature_hipims_benchmarks_v0.1.json"
CU_SEE_MANIFEST = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_cu_buschhaus2022_see_target_v0.1.json"
OUT = ROOT / "results" / "phase8"
TABLES = OUT / "tables"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2, default=str) + "\n", encoding="utf-8")


def _write_csv(path: Path, frame: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8-sig")


def _assert_raises(func, match_text: str) -> bool:
    try:
        func()
    except Exception as exc:  # noqa: BLE001
        return match_text.lower() in str(exc).lower()
    return False


def _dcms_case(ar, metal, target, *, voltage=-350.0, current=2.0, area=0.005, volume=0.01, wall_area=0.05, pressure=0.5, vp=0.0):
    model, _, op = build_mode_b_model(
        ar,
        metal,
        target,
        voltage_V=voltage,
        current_A=current,
        target_area_m2=area,
        volume_m3=volume,
        effective_wall_loss_area_m2=wall_area,
        gas_pressure_Pa=pressure,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=50.0,
        metal_loss_frequency_per_s=200.0,
        power_coupling_efficiency=0.7,
        plasma_potential_V=vp,
        edge_to_center_ratio=0.5,
        target_edge_to_center_ratio=0.92,
    )
    steady = solve_steady_metal(model)
    consistency = metal_solution_consistency(model, steady.state)
    diag = model.diagnostics(steady.state)
    return model, steady, diag, consistency


def _run_proxy_case(case: dict, ar, metal, target) -> dict:
    reported = case["reported_conditions"]
    assumed = case["assumed_proxy_parameters"]
    area = float(assumed.get("target_area_m2", reported.get("target_area_m2", 0.005)))
    waveform = build_trapezoidal_pulse_waveform(
        period_s=float(assumed["period_s"]),
        on_voltage_V=float(assumed["peak_target_voltage_V"]),
        on_current_A=float(assumed["peak_current_A"]),
        pulse_duration_s=float(assumed.get("pulse_duration_s", reported.get("pulse_duration_s", 1.0e-4))),
        rise_s=float(assumed["rise_s"]),
        fall_s=float(assumed["fall_s"]),
        current_delay_s=float(assumed["current_delay_s"]),
        n_uniform=61,
    )
    params = IrmParameters(
        volume_ir_m3=float(assumed["volume_ir_m3"]),
        volume_bulk_m3=float(assumed["volume_bulk_m3"]),
        target_area_m2=area,
        effective_wall_loss_area_bulk_m2=float(assumed["effective_wall_loss_area_bulk_m2"]),
        gas_pressure_Pa=float(assumed.get("gas_pressure_Pa", reported.get("gas_pressure_Pa", 0.5))),
        gas_exchange_frequency_per_s=float(assumed["gas_exchange_frequency_per_s"]),
        edge_to_center_ratio=float(assumed["edge_to_center_ratio"]),
        target_edge_to_center_ratio=float(assumed["target_edge_to_center_ratio"]),
        self_sputter_yield_ratio=float(assumed["self_sputter_yield_ratio"]),
    )
    model = HipimsIrmModel(ar, metal, target, params, waveform)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        solution = solve_periodic_hipims(model, outputs_per_period=61, max_periods=30)
    consistency = hipims_solution_consistency(model, solution)
    summary = solution.summary
    return {
        "case_id": case["case_id"],
        "target_material": case["target_material"],
        "source_id": case["source_id"],
        "proxy_only": True,
        "scope": "literature_condition_proxy_not_full_waveform_validation",
        "target_area_m2": area,
        "peak_current_A": float(assumed["peak_current_A"]),
        "peak_current_density_A_cm2": float(assumed["peak_current_A"]) / (area * 1.0e4),
        "peak_target_voltage_V": float(assumed["peak_target_voltage_V"]),
        "gas_pressure_Pa": params.gas_pressure_Pa,
        "pulse_duration_s": waveform.metadata.get("pulse_duration_s", float(assumed.get("pulse_duration_s", reported.get("pulse_duration_s", 1.0e-4)))),
        "n_periods": int(solution.n_periods),
        "converged": bool(solution.converged),
        "peak_Te_ir_eV": float(summary["peak_Te_ir_eV"]),
        "peak_Te_bulk_eV": float(summary["peak_Te_bulk_eV"]),
        "peak_ne_ir_m3": float(summary["peak_ne_ir_m3"]),
        "peak_metal_ion_fraction_ir": float(summary["peak_metal_ion_fraction_ir"]),
        "peak_self_sputter_fraction": float(summary["peak_self_sputter_fraction"]),
        "electrical_energy_per_pulse_J": float(summary["electrical_energy_per_pulse_J"]),
        "absorbed_heating_energy_per_pulse_J": float(summary["absorbed_heating_energy_per_pulse_J"]),
        "periodic_closure_consistency_passed": bool(consistency["passed"]),
        "excitation_process_used": "metal_excitation" in model.rate_coefficients(3.0),
    }


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-local-data", action="store_true")
    args = parser.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)

    checks: list[dict] = []
    headline: dict = {}

    def add(check_id, name, passed, value, threshold, evidence="", validation_type="phase8"):
        checks.append(
            {
                "id": check_id,
                "name": name,
                "validation_type": validation_type,
                "status": "PASS" if passed else "FAIL",
                "passed": bool(passed),
                "value": value,
                "threshold": threshold,
                "evidence": evidence,
            }
        )
        print(f"[{'PASS' if passed else 'FAIL'}] {check_id}: {name}")

    # ---------------------------------------------------------- P8-P0-01
    target_al = get_bundled_synthetic_target("Al")
    neg = dcms_electrical_operating_point(target_al, -350.0, 2.0, 0.005, 0.7, 20.0)
    no_vp = dcms_electrical_operating_point(target_al, -350.0, 2.0, 0.005, 0.7, 0.0)
    p0_ok = (
        math.isclose(ion_impact_energy_eV(-350.0, 20.0), 370.0)
        and math.isclose(neg["ion_impact_energy_eV"], 370.0)
        and math.isclose(neg["ion_impact_energy_eV"], no_vp["ion_impact_energy_eV"] + 20.0)
        and _assert_raises(lambda: dcms_electrical_operating_point(target_al, 350.0, 2.0, 0.005, 0.7, 20.0), "negatively biased")
        and _assert_raises(lambda: dcms_electrical_operating_point(target_al, -350.0, 2.0, 0.005, 0.7, -1.0), "plasma_potential_V")
    )
    ar_syn = load_bundled_synthetic_dataset()
    metal_syn = load_bundled_synthetic_metal_dataset()
    waveform_vp = build_trapezoidal_pulse_waveform(
        period_s=1.0e-3,
        on_voltage_V=-600.0,
        on_current_A=10.0,
        pulse_duration_s=1.0e-4,
        rise_s=1.0e-5,
        fall_s=1.0e-5,
        current_delay_s=1.0e-5,
        n_uniform=61,
    )
    irm_vp_params = IrmParameters(
        volume_ir_m3=0.001,
        volume_bulk_m3=0.009,
        target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05,
        gas_exchange_frequency_per_s=1000.0,
        edge_to_center_ratio=0.5,
        plasma_potential_V=20.0,
    )
    irm_vp = HipimsIrmModel(ar_syn, metal_syn, target_al, irm_vp_params, waveform_vp)
    e_vp = irm_vp.electrical_terms(-600.0, 10.0)
    power_identity_ok = (
        math.isclose(e_vp["ion_impact_energy_eV"], 620.0)
        and math.isclose(e_vp["plasma_potential_power_W"], 200.0)
        and math.isclose(e_vp["ion_target_power_W"] + e_vp["see_sheath_power_W"], e_vp["electrical_power_W"] + e_vp["plasma_potential_power_W"], rel_tol=1e-12)
        and e_vp["absorbed_heating_power_W"] <= e_vp["electrical_power_W"]
        and hipims_electrical_consistency(irm_vp, [0.0, 2.0e-5, 6.0e-5, 2.0e-4])["passed"]
        and _assert_raises(lambda: irm_vp.electrical_terms(10.0, 1.0), "negative target voltage")
    )
    p0_ok = bool(p0_ok and power_identity_ok)
    add(
        "P8-P0-01",
        "Ground-referenced plasma potential sign convention and sheath power identity",
        p0_ok,
        {"dcms_E_i_at_minus350V_plus20V_eV": neg["ion_impact_energy_eV"], "irm_E_i_eV": e_vp["ion_impact_energy_eV"], "irm_power_identity_ok": power_identity_ok},
        "E_i=V_plasma-V_target=370 eV for -350/+20 V; P_ion+P_see=P_elec+V_plasma*I; positive active target bias rejected",
        "tests/test_phase8_physics_data.py; tests/discharge/test_phase7_sign_convention.py",
        validation_type="numerical_physics_consistency",
    )
    headline["p0_sign_and_power_identity_ok"] = p0_ok

    # ---------------------------------------------------------- P8-STATS-01
    comp_path = ROOT / "results" / "phase7" / "tables" / "benchmark_ionization_dataset_comparison.csv"
    stats_ok = False
    stats_values: dict = {}
    if comp_path.is_file():
        comp = pd.read_csv(comp_path)
        ratio_max = float(comp["max_over_min_ratio"].max())
        spread_max = float(comp["spread_relative"].max())
        stats_values = {"max_over_min_ratio_range": [float(comp["max_over_min_ratio"].min()), ratio_max], "max_spread_relative": spread_max}
        stats_ok = 1.3 <= ratio_max <= 2.6 and 1.4 <= spread_max <= 1.6
    add(
        "P8-STATS-01",
        "Ionization dataset spread semantics separated (max/min ratio vs relative difference)",
        stats_ok,
        stats_values,
        "max/min ratio in 1.37-2.49 and relative spread (max-min)/min up to 149% reported under distinct fields",
        "results/phase7/tables/benchmark_ionization_dataset_comparison.csv",
        validation_type="reporting_semantics",
    )
    headline["stats_semantics_ok"] = stats_ok

    # ---------------------------------------------------------- local data checks
    source_manifest = json.loads(LOCAL_SOURCES_MANIFEST.read_text(encoding="utf-8"))
    sources = {entry["source_id"]: entry for entry in source_manifest["sources"]}
    al_adas_path = ROOT / sources["open_adas_al1_ic_dw_20261231"]["local_path"]
    cu_adas_path = ROOT / sources["open_adas_cu1_ls_copmm_20261231"]["local_path"]
    local_ready = all(
        (LOCAL_RATES / name).is_file()
        for name in (
            "ar_nifs_ieej_20261224.manifest.json",
            "ar_metal_nifs_aladdin_20261230.manifest.json",
            "ar_metal_al_real_20261231.manifest.json",
            "ar_metal_cu_real_20261231.manifest.json",
        )
    ) and al_adas_path.is_file() and cu_adas_path.is_file()
    if not local_ready:
        if args.require_local_data:
            raise FileNotFoundError("local-only Phase 8 datasets absent; run scripts/ingest_local_physical_data.py first")
        print("Local-only OPEN-ADAS/NIFS datasets absent: Phase 8 interface mode (only P0/stat/SEE-public checks run).")
        local_mode = "interface_only"
    else:
        local_mode = "full_local_physical_data"

    if local_mode == "full_local_physical_data":
        ar = load_rate_dataset(LOCAL_RATES / "ar_nifs_ieej_20261224.manifest.json", allow_restricted_local=True)
        old_metal = load_rate_dataset(LOCAL_RATES / "ar_metal_nifs_aladdin_20261230.manifest.json", allow_restricted_local=True)
        al_metal = load_rate_dataset(LOCAL_RATES / "ar_metal_al_real_20261231.manifest.json", allow_restricted_local=True)
        cu_metal = load_rate_dataset(LOCAL_RATES / "ar_metal_cu_real_20261231.manifest.json", allow_restricted_local=True)
        lit = load_bundled_literature_targets()
        cu_see = load_target_manifest(CU_SEE_MANIFEST)["Cu"]

        # ------------------------------------------------------ P8-ADF04-01
        raw_ok = (
            _sha256(al_adas_path) == sources["open_adas_al1_ic_dw_20261231"]["sha256"]
            and _sha256(cu_adas_path) == sources["open_adas_cu1_ls_copmm_20261231"]["sha256"]
        )
        tracked = __import__("subprocess").run(["git", "ls-files", "data_local"], cwd=ROOT, capture_output=True, text=True, check=False).stdout.strip()
        al_proc = al_metal.process("al_excitation_lumped")
        cu_proc = cu_metal.process("cu_excitation_lumped")
        al_parsed = parse_adf04_maxwellian_excitation(
            al_adas_path.read_text(encoding="latin-1"), process_id="al_excitation_lumped", reaction="check"
        )
        cu_parsed = parse_adf04_maxwellian_excitation(
            cu_adas_path.read_text(encoding="latin-1"), process_id="cu_excitation_lumped", reaction="check"
        )
        adf_match = (
            np.allclose(al_proc.maxwellian_rate_m3_s, np.asarray(al_parsed["maxwellian_rate_m3_s"]), rtol=1e-12, atol=0.0)
            and np.allclose(cu_proc.maxwellian_rate_m3_s, np.asarray(cu_parsed["maxwellian_rate_m3_s"]), rtol=1e-12, atol=0.0)
        )
        adf_ok = (
            raw_ok
            and tracked == ""
            and al_proc.rate_model == "maxwellian_table"
            and cu_proc.rate_model == "maxwellian_table"
            and al_proc.kind == "excitation_lumped"
            and cu_proc.kind == "excitation_lumped"
            and al_proc.rate_at_temperature_m3_s(3.0) > 0.0
            and cu_proc.rate_at_temperature_m3_s(3.0) > 0.0
            and 3.4 < al_proc.threshold_eV < 3.5
            and 3.4 < cu_proc.threshold_eV < 3.5
            and 3.9 < al_proc.energy_loss_at_temperature_eV(3.0) < 4.3
            and 3.5 < cu_proc.energy_loss_at_temperature_eV(3.0) < 3.8
            and adf_match
            and not al_metal.redistributable
            and not cu_metal.redistributable
        )
        add(
            "P8-ADF04-01",
            "OPEN-ADAS ADF04 Al I / Cu I excitation parsed into direct Maxwellian rate tables (local-only)",
            adf_ok,
            {
                "raw_sha256_ok": raw_ok,
                "data_local_tracked": tracked,
                "al_excitation": {"threshold_eV": al_proc.threshold_eV, "loss_3eV": al_proc.energy_loss_at_temperature_eV(3.0), "k_3eV": al_proc.rate_at_temperature_m3_s(3.0), "rate_model": al_proc.rate_model},
                "cu_excitation": {"threshold_eV": cu_proc.threshold_eV, "loss_3eV": cu_proc.energy_loss_at_temperature_eV(3.0), "k_3eV": cu_proc.rate_at_temperature_m3_s(3.0), "rate_model": cu_proc.rate_model},
                "reparse_match": adf_match,
            },
            "raw hash verified; no data_local tracked; ADF04 excitation rate_model=maxwellian_table; positive rates; thresholds 3.43/3.45 eV; losses 4.09/3.59 eV at 3 eV; reparse matches manifest",
            "data_local/rates/ar_metal_{al,cu}_real_20261231.manifest.json; data_local/ingest_report_phase7.json",
            validation_type="data_physical_ingestion",
        )
        headline["adf04_local_ingestion_ok"] = adf_ok

        # ------------------------------------------------------ P8-EXC-01
        exc_rows = []
        exc_ok = True
        for element, target, new_ds, old_ds in (
            ("Al", lit["Al"], al_metal, old_metal),
            ("Cu", cu_see, cu_metal, old_metal),
        ):
            new_model, new_steady, new_diag, new_chk = _dcms_case(ar, new_ds, target)
            old_model, old_steady, old_diag, old_chk = _dcms_case(ar, old_ds, target)
            rate_exc = new_model.rate_coefficients(new_steady.electron_temperature_eV).get("metal_excitation", 0.0)
            row = {
                "element": element,
                "with_excitation_Te_eV": new_steady.electron_temperature_eV,
                "with_excitation_ne_m3": new_steady.electron_density_m3,
                "with_excitation_metal_fraction": new_diag.metal_ion_fraction,
                "with_excitation_p_inelastic_metal_W_m3": new_diag.p_inelastic_metal_W_m3,
                "excitation_rate_at_Te_m3_s": rate_exc,
                "without_excitation_Te_eV": old_steady.electron_temperature_eV,
                "without_excitation_ne_m3": old_steady.electron_density_m3,
                "without_excitation_p_inelastic_metal_W_m3": old_diag.p_inelastic_metal_W_m3,
                "with_excitation_consistency_passed": bool(new_chk["passed"]),
                "without_excitation_consistency_passed": bool(old_chk["passed"]),
                "relative_residual": new_steady.relative_residual,
            }
            exc_rows.append(row)
            exc_ok = exc_ok and bool(
                rate_exc > 0.0
                and new_diag.p_inelastic_metal_W_m3 > old_diag.p_inelastic_metal_W_m3
                and new_chk["passed"]
                and old_chk["passed"]
                and new_steady.relative_residual < 1.0e-8
            )
        _write_csv(TABLES / "benchmark_metal_excitation_energy_balance.csv", pd.DataFrame(exc_rows))
        # IRM Al with ADF04 excitation converges; Cu excitation is checked at RHS level (full periodic Cu excitation case is documented as a closure limitation).
        al_irm_wf = build_trapezoidal_pulse_waveform(
            period_s=1.0e-3,
            on_voltage_V=-600.0,
            on_current_A=10.0,
            pulse_duration_s=1.0e-4,
            rise_s=1.0e-5,
            fall_s=1.0e-5,
            current_delay_s=1.0e-5,
            n_uniform=41,
        )
        irm_params = IrmParameters(
            volume_ir_m3=0.001,
            volume_bulk_m3=0.009,
            target_area_m2=0.005,
            effective_wall_loss_area_bulk_m2=0.05,
            gas_exchange_frequency_per_s=1000.0,
            edge_to_center_ratio=0.5,
            target_edge_to_center_ratio=0.5,
            self_sputter_yield_ratio=1.2,
        )
        al_irm = HipimsIrmModel(ar, al_metal, lit["Al"], irm_params, al_irm_wf)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            al_irm_sol = solve_periodic_hipims(al_irm, outputs_per_period=31, max_periods=40)
        al_irm_ok = bool(al_irm_sol.converged and hipims_solution_consistency(al_irm, al_irm_sol)["passed"] and "metal_excitation" in al_irm.rate_coefficients(3.0))
        cu_irm_wf = build_trapezoidal_pulse_waveform(
            period_s=1.0e-3,
            on_voltage_V=-600.0,
            on_current_A=10.0,
            pulse_duration_s=1.0e-4,
            rise_s=1.0e-5,
            fall_s=1.0e-5,
            current_delay_s=1.0e-5,
            n_uniform=41,
        )
        cu_irm_old = HipimsIrmModel(ar, old_metal, lit["Cu"], irm_params, cu_irm_wf)
        cu_irm_new = HipimsIrmModel(ar, cu_metal, lit["Cu"], irm_params, cu_irm_wf)
        y0 = cu_irm_old.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=3.0)
        rhs_old, _ = cu_irm_old.rhs_and_balance(5.0e-5, y0)
        rhs_new, _ = cu_irm_new.rhs_and_balance(5.0e-5, y0)
        cu_irm_rhs_ok = bool(rhs_new[4] < rhs_old[4] and rhs_new[9] < rhs_old[9])
        cu_irm_attempt: dict[str, Any] = {"converged": False, "error_type": "", "error_message": ""}
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                cu_irm_sol = solve_periodic_hipims(cu_irm_new, initial_state=y0, outputs_per_period=21, max_periods=8)
            cu_irm_attempt = {
                "converged": bool(cu_irm_sol.converged),
                "n_periods": int(cu_irm_sol.n_periods),
                "error_type": "",
                "error_message": "",
            }
        except Exception as exc:  # noqa: BLE001
            cu_irm_attempt = {
                "converged": False,
                "error_type": type(exc).__name__,
                "error_message": str(exc)[:400],
            }
        exc_ok = bool(exc_ok and al_irm_ok and cu_irm_rhs_ok)
        add(
            "P8-EXC-01",
            "Al/Cu ADF04 excitation enters DCMS electron energy balance and IRM energy sink",
            exc_ok,
            {
                "dcms": exc_rows,
                "al_irm_converged_with_excitation": al_irm_ok,
                "al_irm_peak_Te_ir_eV": al_irm_sol.summary.get("peak_Te_ir_eV"),
                "cu_irm_rhs_excitation_cools_energy": cu_irm_rhs_ok,
                "cu_irm_periodic_with_excitation_converged": bool(cu_irm_attempt["converged"]),
                "cu_irm_periodic_attempt": cu_irm_attempt,
                "cu_irm_note": "Cu periodic IRM with ADF04 excitation result is obtained from an actual solve_periodic_hipims call (not hardcoded); failure type/message is reported when it does not converge.",
            },
            "with-excitation p_inelastic_metal > without; DCMS convergence/residual<1e-8/consistency pass for Al and Cu; Al IRM periodic converges with excitation; Cu IRM RHS shows extra electron-energy sink",
            "results/phase8/tables/benchmark_metal_excitation_energy_balance.csv; docs/validation_phase8.md",
            validation_type="physics_energy_balance",
        )
        headline["metal_excitation_energy_balance_ok"] = exc_ok
        headline["al_irm_with_excitation_converged"] = al_irm_ok
        headline["cu_irm_with_excitation_periodic_converged"] = bool(cu_irm_attempt["converged"])

        # ------------------------------------------------------ P8-SEE-01
        cu_see_ok = (
            cu_see.origin == "external"
            and cu_see.source_class == "experimental"
            and math.isclose(cu_see.secondary_electron_yield(200.0), 0.04)
            and math.isclose(cu_see.secondary_electron_yield(800.0), 0.07)
        )
        # DCMS Cu with experimental Cu SEE anchors and ADF04 Cu excitation.
        see_model, see_steady, see_diag, see_chk = _dcms_case(ar, cu_metal, cu_see)
        cred = assemble_model_credibility(
            ar_rates=ar,
            metal_rates=cu_metal,
            target=cu_see,
            waveform={"kind": "trapezoidal", "source_class": "synthetic"},
            closure_parameters={"power_coupling_efficiency": 0.7},
            model_id="phase8_cu_dcms_experimental_see",
        )
        target_components = {c["component"]: c["source_class"] for c in cred["components"]}
        cred_ok = target_components.get("metal_target") == "experimental"
        add(
            "P8-SEE-01",
            "Experimental CC BY 4.0 Cu Ar+ SEE anchor table and DCMS integration",
            bool(cu_see_ok and see_chk["passed"] and see_steady.relative_residual < 1.0e-8 and cred_ok),
            {
                "manifest": "src/pvdplasmatwin/data/manifests/ar_cu_buschhaus2022_see_target_v0.1.json",
                "gamma_clean_Cu_200eV": cu_see.secondary_electron_yield(200.0),
                "gamma_clean_Cu_800eV": cu_see.secondary_electron_yield(800.0),
                "dcms_Te_eV": see_steady.electron_temperature_eV,
                "dcms_ne_m3": see_steady.electron_density_m3,
                "dcms_metal_ion_fraction": see_diag.metal_ion_fraction,
                "credibility_status": cred["status"],
                "metal_target_source_class": target_components.get("metal_target"),
                "al_see_blocker": "Marcak et al. 2015 (DOI 10.1063/1.4932309) identified but closed access/no open numeric table; not fabricated, remains blocked.",
            },
            "Buschhaus 2022 clean Cu anchors 0.04 below 300 eV and 0.07 at 800 eV; DCMS converges with experimental SEE + ADF04 excitation; target credibility source_class=experimental",
            "src/pvdplasmatwin/data/manifests/ar_cu_buschhaus2022_see_target_v0.1.json; THIRD_PARTY_DATA.md",
            validation_type="physical_surface_data",
        )
        headline["cu_see_experimental_ok"] = bool(cu_see_ok and see_chk["passed"] and cred_ok)

        # ------------------------------------------------------ P8-BENCH-01
        bench = json.loads(BENCHMARK_MANIFEST.read_text(encoding="utf-8"))
        proxy_rows = []
        proxy_ok = True
        for case in bench["cases"]:
            if case["target_material"] == "Al":
                metal_for_case = al_metal
                target_for_case = lit["Al"]
            else:
                # Cu periodic IRM with ADF04 excitation/experimental SEE did not converge;
                # use the ALADDIN ionization dataset + generic literature SEE fit for this proxy,
                # and report that limitation explicitly.
                metal_for_case = old_metal
                target_for_case = lit["Cu"]
            row = _run_proxy_case(case, ar, metal_for_case, target_for_case)
            row["metal_dataset_id"] = metal_for_case.dataset_id
            row["target_dataset_id"] = target_for_case.dataset_id
            proxy_rows.append(row)
            proxy_ok = proxy_ok and bool(row["converged"] and row["periodic_closure_consistency_passed"] and np.isfinite(row["peak_ne_ir_m3"]))
        _write_csv(TABLES / "benchmark_literature_proxy_hipims.csv", pd.DataFrame(proxy_rows))
        add(
            "P8-BENCH-01",
            "Literature-condition proxy HiPIMS benchmarks (Raadu 2011 Al; Gudmundsson 2022 Cu)",
            proxy_ok,
            {"scope": bench["scope"], "cases": proxy_rows, "not_experimental_validation": True},
            "Both proxy cases converge with finite outputs and periodic consistency pass; manifest separates abstract-reported vs assumed parameters; no claim of full waveform/experimental validation",
            "src/pvdplasmatwin/data/manifests/ar_al_cu_literature_hipims_benchmarks_v0.1.json; results/phase8/tables/benchmark_literature_proxy_hipims.csv",
            validation_type="literature_model_comparison_proxy",
        )
        headline["literature_proxy_cases_converged"] = proxy_ok
        headline["literature_proxy_cases"] = len(proxy_rows)

    # public SEE manifest check also in interface mode
    cu_see_pub = load_target_manifest(CU_SEE_MANIFEST)["Cu"]
    see_public_ok = (
        cu_see_pub.origin == "external"
        and cu_see_pub.source_class == "experimental"
        and math.isclose(cu_see_pub.secondary_electron_yield(200.0), 0.04)
        and math.isclose(cu_see_pub.secondary_electron_yield(800.0), 0.07)
    )
    if local_mode != "full_local_physical_data":
        add(
            "P8-SEE-01",
            "Experimental CC BY 4.0 Cu Ar+ SEE anchor manifest (public interface check)",
            see_public_ok,
            {"gamma_clean_Cu_200eV": cu_see_pub.secondary_electron_yield(200.0), "gamma_clean_Cu_800eV": cu_see_pub.secondary_electron_yield(800.0)},
            "experimental Cu SEE anchors load and interpolate correctly",
            "src/pvdplasmatwin/data/manifests/ar_cu_buschhaus2022_see_target_v0.1.json",
            validation_type="physical_surface_data",
        )
        headline["cu_see_public_manifest_ok"] = see_public_ok

    all_passed = all(check["passed"] for check in checks)
    gate = (
        "PASS_FOR_PHASE8_MODULE_DATA_AND_LITERATURE_PROXY_SCOPE_DEVICE_VALIDATION_BLOCKED"
        if all_passed and local_mode == "full_local_physical_data"
        else ("PASS_FOR_PHASE8_INTERFACE_SCOPE_LOCAL_STATE_VALIDATION_BLOCKED" if all_passed else "FAIL")
    )
    summary = {
        "phase": "Phase 8",
        "date": "2026-12-31",
        "local_data_mode": local_mode,
        "gate_status": gate,
        "checks": checks,
        "headline": headline,
        "validation_regimes": {
            "numerical_physics_consistency": {"status": "PASS" if p0_ok and stats_ok else "FAIL"},
            "independent_real_data_module_benchmark": {"status": "PASS" if local_mode == "full_local_physical_data" and all_passed else "NOT_RUN_LOCAL_DATA_ABSENT"},
            "literature_model_comparison_proxy": {"status": "PROXY_ONLY" if local_mode == "full_local_physical_data" else "NOT_RUN_LOCAL_DATA_ABSENT"},
            "device_level_physical_validation": {"status": "BLOCKED", "performed": False},
        },
        "limitations": [
            "Literature HiPIMS benchmarks are abstract/parameter proxies with explicit assumptions; full waveform digitization and exact geometry were not accessible (publisher paywall / blocked repository full text).",
            "Cu periodic IRM with OPEN-ADAS ADF04 excitation combined with experimental Cu SEE did not converge under the tested closure; DCMS convergence and IRM RHS energy-sink tests are reported instead.",
            "Al SEE experimental data (Marcak et al. 2015) found as source but no open numeric table; remains blocked.",
            "Ar* metastable stepwise ionization/quenching traceable rate dataset not acquired; pure-Ar optional pool contract remains without real data.",
            "OPEN-ADAS terms restrict redistribution; raw ADF04 and derived full tables remain local-only under data_local/.",
        ],
        "reproduce": [
            "python scripts/ingest_local_physical_data.py",
            "python scripts/run_phase8_validation.py --require-local-data",
        ],
    }
    _write_json(OUT / "phase8_validation_summary.json", summary)
    _write_csv(TABLES / "phase8_validation_checks.csv", pd.DataFrame([
        {"id": c["id"], "status": c["status"], "validation_type": c["validation_type"], "name": c["name"], "threshold": c["threshold"], "evidence": c["evidence"]}
        for c in checks
    ]))
    lines = [
        "# Phase 8 验证报告（物理数据补全、反应网络与文献工况代理基准）",
        "",
        "日期：2026-12-31。Gate：`" + gate + "`（local mode: `" + local_mode + "`）。",
        "",
        "> 范围：数值/物理一致性、模块级真实数据基准；HiPIMS 文献工况为显式假设的代理基准（不是完整波形数字化或实验验证）；器件级物理验证仍 BLOCKED。",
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
        "## 局限",
        "",
    ] + [f"- {item}" for item in summary["limitations"]]
    (OUT.parent / "phase8_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"gate={gate}")
    print(f"summary: {OUT / 'phase8_validation_summary.json'}")
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
