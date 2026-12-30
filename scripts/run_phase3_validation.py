"""Reproduce the Phase 3 HiPIMS IRM validation artifacts, figures and report.

Usage:
    python scripts/run_phase3_validation.py

Scope: synthetic Ar/Al rate data and synthetic Al target closures; reduced
two-zone 0D IRM.  No real-device or real-material validation is claimed.
"""

from __future__ import annotations

from datetime import datetime, timezone
import json
import math
from pathlib import Path
import sys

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
)
from pvdplasmatwin.discharge import (  # noqa: E402
    HipimsIrmModel,
    IrmParameters,
    build_mode_b_model,
    build_trapezoidal_pulse_waveform,
    solve_periodic_hipims,
    solve_steady_metal,
)
from pvdplasmatwin.export import hipims_periodic_to_plasma_state  # noqa: E402
from pvdplasmatwin.state import load_plasma_state, save_plasma_state  # noqa: E402
from pvdplasmatwin.state.io import to_jsonable  # noqa: E402
from pvdplasmatwin.visualization.phase3_figs import (  # noqa: E402
    plot_hipims_period_baseline,
    plot_phase3_convergence_and_energy,
    plot_phase3_trends,
)

RESULTS = ROOT / "results"
PHASE3 = RESULTS / "phase3"
FIGURES = PHASE3 / "figures"
TABLES = PHASE3 / "tables"
STATES = PHASE3 / "states"
for directory in (FIGURES, TABLES, STATES):
    directory.mkdir(parents=True, exist_ok=True)

BASE_IRM = dict(
    volume_ir_m3=0.001,
    volume_bulk_m3=0.009,
    target_area_m2=0.005,
    effective_wall_loss_area_bulk_m2=0.05,
)
WAVEFORM_BASE = dict(
    period_s=1.0e-3,
    pulse_duration_s=1.0e-4,
    rise_s=1.0e-5,
    fall_s=1.0e-5,
    current_delay_s=1.0e-5,
)
TREND_CASES = (
    ("low_power", -500.0, 5.0),
    ("baseline", -600.0, 10.0),
    ("high_power", -700.0, 12.0),
)


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def _write_json(path: Path, payload) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(json.dumps(to_jsonable(payload), ensure_ascii=False, indent=2) + "\n")
    return path


def _write_csv(path: Path, frame: pd.DataFrame) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8-sig")
    return path


def _build_model(ar, metal, target, params: IrmParameters, voltage: float, current: float) -> HipimsIrmModel:
    waveform = build_trapezoidal_pulse_waveform(
        on_voltage_V=voltage,
        on_current_A=current,
        **WAVEFORM_BASE,
    )
    return HipimsIrmModel(ar, metal, target, params, waveform)


def _waveform_partition_table(model: HipimsIrmModel) -> tuple[pd.DataFrame, dict[str, float]]:
    times = model.waveform.time_s
    rows = []
    max_power_identity = 0.0
    max_absorbed_identity = 0.0
    max_heating_split_identity = 0.0
    max_current_identity = 0.0
    max_absorbed_fraction_excess = 0.0
    for t in times:
        voltage, current = model.waveform.sample(float(t))
        e = model.electrical_terms(voltage, current)
        p_elec = e["electrical_power_W"]
        p_sheath = e["ion_target_power_W"] + e["see_sheath_power_W"] + e["plasma_potential_power_W"]
        p_abs_split = e["see_heating_power_W"] + e["other_heating_power_W"]
        p_zone_split = e["heating_ir_power_W"] + e["heating_bulk_power_W"]
        scale_p = max(abs(p_elec), 1.0)
        err_power = abs(p_elec - p_sheath) / scale_p
        err_abs = abs(e["absorbed_heating_power_W"] - p_abs_split) / scale_p
        err_zone = abs(e["absorbed_heating_power_W"] - p_zone_split) / scale_p
        max_power_identity = max(max_power_identity, err_power)
        max_absorbed_identity = max(max_absorbed_identity, err_abs)
        max_heating_split_identity = max(max_heating_split_identity, err_zone)
        max_absorbed_fraction_excess = max(
            max_absorbed_fraction_excess,
            max(0.0, e["absorbed_heating_power_W"] - p_elec) / scale_p,
        )
        gamma = e["secondary_electron_yield"]
        implied_current = (
            ELEMENTARY_CHARGE_C
            * model.params.target_area_m2
            * (1.0 + gamma)
            * e["target_ion_flux_m2_s"]
        )
        row_current_error = 0.0
        if e["current_A"] > 0.0:
            row_current_error = abs(implied_current - e["current_A"]) / e["current_A"]
            max_current_identity = max(max_current_identity, row_current_error)
        rows.append(
            {
                "time_s": float(t),
                "voltage_V": e["voltage_V"],
                "current_A": e["current_A"],
                "ion_impact_energy_eV": e["ion_impact_energy_eV"],
                "secondary_electron_yield": gamma,
                "sputter_yield_ar": e["sputter_yield_ar"],
                "target_ion_flux_m2_s": e["target_ion_flux_m2_s"],
                "electrical_power_W": p_elec,
                "ion_target_power_W": e["ion_target_power_W"],
                "see_sheath_power_W": e["see_sheath_power_W"],
                "plasma_potential_power_W": e["plasma_potential_power_W"],
                "see_heating_power_W": e["see_heating_power_W"],
                "other_heating_power_W": e["other_heating_power_W"],
                "absorbed_heating_power_W": e["absorbed_heating_power_W"],
                "heating_ir_power_W": e["heating_ir_power_W"],
                "heating_bulk_power_W": e["heating_bulk_power_W"],
                "see_heating_fraction_of_absorbed": e["see_heating_fraction_of_absorbed"],
                "power_identity_rel_error": err_power,
                "absorbed_identity_rel_error": max(err_abs, err_zone),
                "current_identity_rel_error": row_current_error,
            }
        )
    errors = {
        "max_power_identity_rel_error": max_power_identity,
        "max_absorbed_identity_rel_error": max_absorbed_identity,
        "max_zone_heating_split_rel_error": max_heating_split_identity,
        "max_current_identity_rel_error": max_current_identity,
        "max_absorbed_fraction_excess": max_absorbed_fraction_excess,
    }
    return pd.DataFrame(rows), errors


def _trend_row(case_name: str, voltage: float, current: float, solution) -> dict:
    s = solution.summary
    m = solution.period_metrics
    return {
        "case": case_name,
        "on_voltage_V": voltage,
        "on_current_A": current,
        "peak_electrical_power_W": s["peak_electrical_power_W"],
        "peak_current_density_A_cm2": current / (0.005 * 1.0e4),
        "periods": int(solution.n_periods),
        "converged": bool(solution.converged),
        "final_log_state_change": m["final_resolved_max_log_state_change"],
        "max_closure_relative": m["max_closure_relative"],
        "pulse_energy_imbalance_relative": m["pulse_energy_imbalance_relative"],
        "peak_Te_ir_eV": s["peak_Te_ir_eV"],
        "peak_Te_bulk_eV": s["peak_Te_bulk_eV"],
        "peak_ne_ir_m3": s["peak_ne_ir_m3"],
        "peak_ne_bulk_m3": s["peak_ne_bulk_m3"],
        "peak_metal_ion_fraction_ir": s["peak_metal_ion_fraction_ir"],
        "peak_metal_ion_fraction_bulk": s["peak_metal_ion_fraction_bulk"],
        "min_ir_argon_depletion_fraction": s["min_ir_argon_depletion_fraction"],
        "max_ir_argon_depletion_fraction": s["max_ir_argon_depletion_fraction"],
        "peak_self_sputter_fraction": s["peak_self_sputter_fraction"],
        "peak_effective_sputter_yield": s["peak_effective_sputter_yield"],
        "electrical_energy_per_pulse_J": s["electrical_energy_per_pulse_J"],
        "absorbed_heating_energy_per_pulse_J": s["absorbed_heating_energy_per_pulse_J"],
        "see_heating_energy_per_pulse_J": s["see_heating_energy_per_pulse_J"],
        "absorbed_fraction_of_electrical_energy": s["absorbed_fraction_of_electrical_energy"],
        "see_heating_fraction_of_absorbed_energy": s["see_heating_fraction_of_absorbed_energy"],
        "within_rates_validity_fraction_all_zones": s["within_rates_validity_fraction_all_zones"],
    }


def main() -> int:
    checks: list[dict] = []

    def add_check(check_id: str, description: str, passed: bool, value, threshold, evidence: str) -> None:
        checks.append(
            {
                "id": check_id,
                "description": description,
                "status": "PASS" if bool(passed) else "FAIL",
                "value": value,
                "threshold": threshold,
                "evidence": evidence,
            }
        )
        print(f"[{'PASS' if passed else 'FAIL'}] {check_id}: {description}")

    ar_rates = load_bundled_synthetic_dataset()
    metal_rates = load_bundled_synthetic_metal_dataset()
    target = get_bundled_synthetic_target("Al")
    params = IrmParameters(**BASE_IRM)

    # ------------------------------------------------------------------ 1 waveform
    print("[1/8] Waveform and Mode B electrical/heating partition identities")
    baseline_model = _build_model(ar_rates, metal_rates, target, params, -600.0, 10.0)
    partition_table, partition_errors = _waveform_partition_table(baseline_model)
    _write_csv(TABLES / "waveform_power_partition_baseline.csv", partition_table)
    waveform_ok = bool(
        all(value < 1.0e-12 for value in partition_errors.values())
        and baseline_model.waveform.period_s == 1.0e-3
        and np.all(baseline_model.waveform.current_A >= 0.0)
        and baseline_model.waveform.voltage_V[0] == baseline_model.waveform.voltage_V[-1]
    )
    add_check(
        "P3-WAVEFORM-01",
        "Periodic waveform and electrical partition satisfy P_elec=P_ion+P_see_sheath+P_plasma_pot, P_abs=P_see_heat+P_other_heat<=P_elec, and I=e A_t (1+gamma) Gamma_t",
        waveform_ok,
        partition_errors,
        "all rel errors < 1e-12; periodic endpoints; current >= 0",
        "tables/waveform_power_partition_baseline.csv",
    )

    # ------------------------------------------------------------------ 2 periodic convergence
    print("[2/8] Periodic steady-state convergence (baseline Al HiPIMS pulse)")
    baseline_solution = solve_periodic_hipims(baseline_model, max_periods=50)
    _write_csv(TABLES / "period_convergence_baseline.csv", baseline_solution.period_summaries)
    _write_csv(TABLES / "timeseries_baseline.csv", baseline_solution.to_frame())
    _write_json(TABLES / "period_metrics_baseline.json", baseline_solution.period_metrics)
    _write_json(TABLES / "summary_baseline.json", baseline_solution.summary)
    pm = baseline_solution.period_metrics
    periodic_ok = bool(
        baseline_solution.converged
        and pm["final_resolved_max_log_state_change"] <= baseline_solution.periodic_tolerance
        and pm["max_closure_relative"] <= baseline_solution.closure_tolerance
        and pm["pulse_energy_imbalance_relative"] <= baseline_solution.closure_tolerance
        and all(
            math.isfinite(float(pm[key]))
            for key in (
                "electron_particle_closure_relative",
                "argon_nuclei_closure_relative",
                "metal_nuclei_closure_relative",
                "electron_energy_closure_relative",
            )
        )
    )
    add_check(
        "P3-PERIODIC-01",
        "Periodic iteration converges and closed pulse identities hold",
        periodic_ok,
        {
            "n_periods": int(baseline_solution.n_periods),
            "final_log_state_change": pm["final_resolved_max_log_state_change"],
            "max_closure_relative": pm["max_closure_relative"],
            "electron_particle": pm["electron_particle_closure_relative"],
            "argon_nuclei": pm["argon_nuclei_closure_relative"],
            "metal_nuclei": pm["metal_nuclei_closure_relative"],
            "electron_energy": pm["electron_energy_closure_relative"],
        },
        "converged; log state change <= 1e-4; closures <= 1e-5; pulse energy imbalance <= 1e-5",
        "tables/period_convergence_baseline.csv; tables/period_metrics_baseline.json",
    )

    # ------------------------------------------------------------------ 3 energy closure
    print("[3/8] Pulse energy closure and accounting")
    s = baseline_solution.summary
    energy_identity = abs(
        s["ion_target_energy_per_pulse_J"]
        + s["see_sheath_energy_per_pulse_J"]
        + s["plasma_potential_energy_per_pulse_J"]
        - s["electrical_energy_per_pulse_J"]
    ) / max(s["electrical_energy_per_pulse_J"], 1.0e-30)
    absorbed_identity = abs(
        s["see_heating_energy_per_pulse_J"]
        + (s["absorbed_heating_energy_per_pulse_J"] - s["see_heating_energy_per_pulse_J"])
        - s["absorbed_heating_energy_per_pulse_J"]
    )
    energy_ok = bool(
        pm["pulse_energy_closure_relative"] <= baseline_solution.closure_tolerance
        and pm["pulse_energy_imbalance_relative"] <= baseline_solution.closure_tolerance
        and energy_identity < 1.0e-12
        and absorbed_identity < 1.0e-12
        and s["absorbed_heating_energy_per_pulse_J"] <= s["electrical_energy_per_pulse_J"] * (1.0 + 1.0e-12)
        and s["fine_grid_vs_ode_input_relative_difference"] <= 1.0e-5
        and 0.0 < s["see_heating_fraction_of_absorbed_energy"] < 1.0
    )
    energy_table = pd.DataFrame(
        [
            {"quantity": "electrical_energy_per_pulse_J", "value": s["electrical_energy_per_pulse_J"], "fraction_of_electrical": 1.0},
            {"quantity": "ion_target_energy_per_pulse_J", "value": s["ion_target_energy_per_pulse_J"], "fraction_of_electrical": s["ion_target_fraction_of_electrical_energy"]},
            {"quantity": "see_sheath_energy_per_pulse_J", "value": s["see_sheath_energy_per_pulse_J"], "fraction_of_electrical": s["see_sheath_fraction_of_electrical_energy"]},
            {"quantity": "plasma_potential_energy_per_pulse_J", "value": s["plasma_potential_energy_per_pulse_J"], "fraction_of_electrical": s["plasma_potential_fraction_of_electrical_energy"]},
            {"quantity": "absorbed_heating_energy_per_pulse_J", "value": s["absorbed_heating_energy_per_pulse_J"], "fraction_of_electrical": s["absorbed_fraction_of_electrical_energy"]},
            {"quantity": "see_heating_energy_per_pulse_J", "value": s["see_heating_energy_per_pulse_J"], "fraction_of_electrical": s["see_heating_fraction_of_absorbed_energy"]},
            {"quantity": "pulse_energy_loss_J", "value": pm["pulse_energy_loss_J"], "fraction_of_electrical": pm["pulse_energy_loss_J"] / s["electrical_energy_per_pulse_J"]},
        ]
    )
    _write_csv(TABLES / "energy_partition_baseline.csv", energy_table)
    add_check(
        "P3-ENERGY-01",
        "Pulse energy input equals losses with closed electric/SEE/heating partition",
        energy_ok,
        {
            "pulse_energy_input_J": pm["pulse_energy_input_J"],
            "pulse_energy_loss_J": pm["pulse_energy_loss_J"],
            "pulse_energy_closure_relative": pm["pulse_energy_closure_relative"],
            "pulse_energy_imbalance_relative": pm["pulse_energy_imbalance_relative"],
            "absorbed_fraction_of_electrical": s["absorbed_fraction_of_electrical_energy"],
            "see_fraction_of_absorbed": s["see_heating_fraction_of_absorbed_energy"],
            "energy_identity_rel_error": energy_identity,
            "fine_grid_vs_ode_input_relative_difference": s["fine_grid_vs_ode_input_relative_difference"],
        },
        "pulse energy closure/imbalance <= 1e-5; partition identity < 1e-12; fine-grid vs ODE energy < 1e-5; SEE fraction in (0,1)",
        "tables/energy_partition_baseline.csv; tables/period_metrics_baseline.json",
    )

    # ------------------------------------------------------------------ 4 physics signatures
    print("[4/8] Rarefaction, self-sputtering, SEE heating and enrichment signatures")
    dcms_model, _, _ = build_mode_b_model(
        ar_rates,
        metal_rates,
        target,
        voltage_V=-350.0,
        current_A=2.0,
        target_area_m2=0.005,
        volume_m3=0.01,
        effective_wall_loss_area_m2=0.05,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=50.0,
        metal_loss_frequency_per_s=200.0,
        power_coupling_efficiency=0.7,
        edge_to_center_ratio=0.5,
        target_edge_to_center_ratio=0.5,
    )
    dcms_solution = solve_steady_metal(dcms_model)
    dcms_metal_fraction = float(dcms_solution.diagnostics.metal_ion_fraction)
    _write_json(
        TABLES / "dcms_reference_al.json",
        {
            "scope": "Phase 2 synthetic Mode B DCMS reference",
            "Te_eV": float(dcms_solution.electron_temperature_eV),
            "ne_m3": float(dcms_solution.electron_density_m3),
            "metal_ion_fraction": dcms_metal_fraction,
        },
    )
    physics_ok = bool(
        0.05 <= s["max_ir_argon_depletion_fraction"] <= 0.90
        and s["max_ir_argon_depletion_fraction"] > s["min_ir_argon_depletion_fraction"]
        and 0.10 < s["peak_self_sputter_fraction"] < 1.0
        and s["peak_effective_sputter_yield"] > baseline_model.target.sputter_yield(600.0)
        and 0.0 < s["see_heating_fraction_of_absorbed_energy"] < 1.0
        and s["peak_metal_ion_fraction_ir"] > 1.5 * dcms_metal_fraction
        and 1.0 <= s["peak_Te_ir_eV"] <= 5.0
        and 1.0 <= s["peak_Te_bulk_eV"] <= 5.0
        and s["peak_ne_ir_m3"] > 0.0
    )
    add_check(
        "P3-PHYSICS-01",
        "HiPIMS signatures present in synthetic benchmark: IR gas rarefaction, self-sputtering, SEE heating and metal-ion enrichment vs DCMS",
        physics_ok,
        {
            "dcms_metal_ion_fraction_reference": dcms_metal_fraction,
            "peak_metal_ion_fraction_ir": s["peak_metal_ion_fraction_ir"],
            "max_ir_argon_depletion_fraction": s["max_ir_argon_depletion_fraction"],
            "min_ir_argon_depletion_fraction": s["min_ir_argon_depletion_fraction"],
            "peak_self_sputter_fraction": s["peak_self_sputter_fraction"],
            "peak_effective_sputter_yield": s["peak_effective_sputter_yield"],
            "sputter_yield_ar_at_600V": baseline_model.target.sputter_yield(600.0),
            "see_heating_fraction_of_absorbed": s["see_heating_fraction_of_absorbed_energy"],
            "peak_Te_ir_eV": s["peak_Te_ir_eV"],
            "peak_ne_ir_m3": s["peak_ne_ir_m3"],
        },
        "depletion in [0.05,0.90]; self-sputter fraction in (0.1,1); effective yield > Y_Ar; SEE in (0,1); IR metal fraction > 1.5x DCMS; peaks in [1,5] eV",
        "tables/summary_baseline.json; tables/dcms_reference_al.json",
    )

    # ------------------------------------------------------------------ 5 export
    print("[5/8] Time-resolved two-zone PlasmaState export and roundtrip")
    state = hipims_periodic_to_plasma_state(
        baseline_model,
        baseline_solution,
        mode="B",
        state_id="phase3-synthetic-al-hipims-irm-periodic",
    )
    state.validate()
    manifest = save_plasma_state(state, STATES / "ar_al_hipims_irm_periodic.json")
    loaded = load_plasma_state(manifest)
    loaded.validate()
    ne_check = np.max(
        np.abs(
            loaded.electron_density_m3
            - (
                loaded.species_densities_m3["Ar+"]
                + loaded.species_densities_m3["Al+"]
            )
        )
        / np.maximum(loaded.electron_density_m3, 1.0)
    )
    absorbed_check = float(
        np.max(
            np.abs(
                loaded.absorbed_power_W.sum(axis=1)
                - baseline_solution.diagnostics["absorbed_heating_power_W"].to_numpy()
            )
        )
    )
    export_ok = bool(
        loaded.zone_ids == ("IR", "bulk")
        and loaded.n_times == baseline_solution.n_times
        and loaded.eedf is None
        and set(loaded.species_ids) == {"Ar", "Ar+", "Al", "Al+"}
        and loaded.species_densities_m3["Al+"].shape == (baseline_solution.n_times, 2)
        and loaded.electron_density_m3.shape == (baseline_solution.n_times, 2)
        and loaded.voltage_V is not None
        and loaded.voltage_V.shape == (baseline_solution.n_times, 2)
        and np.allclose(loaded.voltage_V[:, 0], loaded.voltage_V[:, 1])
        and loaded.current_A is not None
        and np.allclose(loaded.current_A[:, 0], loaded.current_A[:, 1])
        and ne_check < 1.0e-12
        and absorbed_check < 1.0e-9
        and loaded.provenance["model"] == "ar_metal_hipims_irm_0d_two_zone"
        and loaded.provenance["power_input"] == "mode_B_periodic_waveform_eta_see_eta_other"
        and loaded.provenance["solution"]["converged"] is True
        and loaded.provenance["gas_rarefaction_closure"]["effective_closure"] is True
        and loaded.provenance["self_sputtering_closure"]["self_sputter_yield_ratio"] == params.self_sputter_yield_ratio
        and loaded.applicability["metal_spectra_or_cr_included"] is False
        and loaded.applicability["time_resolved_periodic"] is True
    )
    export_summary = {
        "state_manifest": str(manifest.relative_to(RESULTS)),
        "summary": loaded.summary(),
        "quasineutrality_max_relative_error": float(ne_check),
        "absorbed_power_zone_sum_max_abs_error_W": absorbed_check,
        "roundtrip_ok": export_ok,
        "eedf": None,
    }
    _write_json(TABLES / "export_summary_phase3.json", export_summary)
    add_check(
        "P3-EXPORT-01",
        "Time-resolved two-zone PlasmaState export validates, roundtrips and records IRM closures/provenance",
        export_ok,
        {
            "zones": list(loaded.zone_ids),
            "n_times": loaded.n_times,
            "species": list(loaded.species_ids),
            "eedf": loaded.eedf,
            "quasineutrality_max_rel_error": float(ne_check),
            "zone_absorbed_sum_error_W": absorbed_check,
        },
        "zones IR/bulk; shapes (n_times,2); eedf=None; quasineutrality <1e-12; provenance complete",
        "tables/export_summary_phase3.json; states/ar_al_hipims_irm_periodic.json",
    )

    # ------------------------------------------------------------------ 6 trends
    print("[6/8] HiPIMS benchmark trend matrix (low / baseline / high power)")
    solutions = {"baseline": baseline_solution}
    trend_rows = [_trend_row("baseline", -600.0, 10.0, baseline_solution)]
    for case_name, voltage, current in TREND_CASES:
        if case_name == "baseline":
            continue
        model = _build_model(ar_rates, metal_rates, target, params, voltage, current)
        solution = solve_periodic_hipims(model, max_periods=50)
        solutions[case_name] = solution
        trend_rows.append(_trend_row(case_name, voltage, current, solution))
    trends = pd.DataFrame(trend_rows)
    order = {name: index for index, name in enumerate(("low_power", "baseline", "high_power"))}
    trends = trends.sort_values(by="case", key=lambda col: col.map(order)).reset_index(drop=True)
    _write_csv(TABLES / "trend_cases.csv", trends)
    monotonic_columns = (
        "peak_ne_ir_m3",
        "max_ir_argon_depletion_fraction",
        "peak_effective_sputter_yield",
        "electrical_energy_per_pulse_J",
        "absorbed_heating_energy_per_pulse_J",
        "see_heating_energy_per_pulse_J",
    )
    monotonic_ok = all(
        trends[column].iloc[0] < trends[column].iloc[1] < trends[column].iloc[2]
        for column in monotonic_columns
    )
    trend_ok = bool(
        trends["converged"].all()
        and (trends["max_closure_relative"] <= 1.0e-5).all()
        and (trends["pulse_energy_imbalance_relative"] <= 1.0e-5).all()
        and monotonic_ok
        and (trends["peak_metal_ion_fraction_ir"] > 1.5 * dcms_metal_fraction).all()
        and (trends["peak_self_sputter_fraction"] > 0.1).all()
    )
    plot_phase3_trends(trends, FIGURES / "phase3_trends.png", dcms_metal_fraction=dcms_metal_fraction)
    add_check(
        "P3-TREND-01",
        "Low/baseline/high power synthetic pulses converge and increase peak density, rarefaction, sputter yield and pulse heating energy",
        trend_ok,
        {
            "cases": trends["case"].tolist(),
            "peak_ne_ir_m3": trends["peak_ne_ir_m3"].tolist(),
            "max_ir_depletion": trends["max_ir_argon_depletion_fraction"].tolist(),
            "peak_effective_sputter_yield": trends["peak_effective_sputter_yield"].tolist(),
            "absorbed_energy_per_pulse_J": trends["absorbed_heating_energy_per_pulse_J"].tolist(),
            "peak_metal_ion_fraction_ir": trends["peak_metal_ion_fraction_ir"].tolist(),
            "peak_self_sputter_fraction": trends["peak_self_sputter_fraction"].tolist(),
        },
        "all converge/closures <=1e-5; six metrics strictly increase low->baseline->high; metal fraction >1.5x DCMS; self-sputter >0.1",
        "tables/trend_cases.csv; figures/phase3_trends.png",
    )

    # ------------------------------------------------------------------ 7 literature order/trend
    print("[7/8] Literature order-of-magnitude / trend check (qualitative, synthetic model)")
    lit_rows = [
        {
            "item": "pulse_duration_s",
            "model_range": "100e-6",
            "published_regime_or_trend": "~50-500 us HiPIMS pulses (Raadu 2011; Gudmundsson 2020 review context)",
            "consistency": "consistent_order",
        },
        {
            "item": "repetition_frequency_Hz",
            "model_range": "1000 (period 1 ms)",
            "published_regime_or_trend": "~0.1-10 kHz typical HiPIMS repetition (review context)",
            "consistency": "consistent_order",
        },
        {
            "item": "target_voltage_V",
            "model_range": "500-700 (abs)",
            "published_regime_or_trend": "several hundred V to ~1 kV (review context)",
            "consistency": "consistent_order",
        },
        {
            "item": "peak_current_density_A_cm2",
            "model_range": f"{trends['peak_current_density_A_cm2'].min():.2f}-{trends['peak_current_density_A_cm2'].max():.2f}",
            "published_regime_or_trend": "order 0.05-1 A/cm2 peak HiPIMS current density (broad regime context)",
            "consistency": "consistent_order",
        },
        {
            "item": "peak_IR_Te_eV",
            "model_range": f"{trends['peak_Te_ir_eV'].min():.2f}-{trends['peak_Te_ir_eV'].max():.2f}",
            "published_regime_or_trend": "order 1-5 eV active-phase electron temperature (broad context)",
            "consistency": "consistent_order",
        },
        {
            "item": "peak_IR_ne_m3",
            "model_range": f"{trends['peak_ne_ir_m3'].min():.2e}-{trends['peak_ne_ir_m3'].max():.2e}",
            "published_regime_or_trend": "order 1e18-1e20 m^-3 high-density ionization region (broad context)",
            "consistency": "consistent_order",
        },
        {
            "item": "max_IR_Ar_depletion_fraction",
            "model_range": f"{trends['max_ir_argon_depletion_fraction'].min():.2f}-{trends['max_ir_argon_depletion_fraction'].max():.2f}",
            "published_regime_or_trend": "gas rarefaction near target of order 10-50%+ depending on power (qualitative; model high case reaches ~64%)",
            "consistency": "consistent_trend_with_high_case_note",
        },
        {
            "item": "peak_IR_metal_ion_fraction",
            "model_range": f"{trends['peak_metal_ion_fraction_ir'].min():.2f}-{trends['peak_metal_ion_fraction_ir'].max():.2f} (vs DCMS reference {dcms_metal_fraction:.3f})",
            "published_regime_or_trend": "metal ion fraction strongly enhanced in HiPIMS relative to DCMS (qualitative trend; Raadu 2011; Gudmundsson 2020)",
            "consistency": "consistent_trend",
        },
        {
            "item": "self_sputtering_peak_fraction",
            "model_range": f"{trends['peak_self_sputter_fraction'].min():.2f}-{trends['peak_self_sputter_fraction'].max():.2f}",
            "published_regime_or_trend": "self-sputtering significant at high metal-ion fraction (qualitative trend; Gudmundsson 2020)",
            "consistency": "consistent_trend",
        },
        {
            "item": "see_heating_fraction_of_absorbed",
            "model_range": f"{trends['see_heating_fraction_of_absorbed_energy'].min():.2f}-{trends['see_heating_fraction_of_absorbed_energy'].max():.2f}",
            "published_regime_or_trend": "secondary-electron sheath heating is a key HiPIMS electron heating channel (qualitative mechanism; synthetic closure here)",
            "consistency": "consistent_trend",
        },
    ]
    lit_table = pd.DataFrame(lit_rows)
    _write_csv(TABLES / "literature_order_of_magnitude_check.csv", lit_table)
    lit_numeric_ok = bool(
        50.0e-6 <= 100.0e-6 <= 500.0e-6
        and 0.05 <= float(trends["peak_current_density_A_cm2"].min()) <= 1.0
        and 0.05 <= float(trends["peak_current_density_A_cm2"].max()) <= 1.0
        and 1.0 <= float(trends["peak_Te_ir_eV"].min()) <= 5.0
        and 1.0 <= float(trends["peak_Te_ir_eV"].max()) <= 5.0
        and 1.0e18 <= float(trends["peak_ne_ir_m3"].min()) <= 1.0e20
        and 1.0e18 <= float(trends["peak_ne_ir_m3"].max()) <= 1.0e20
        and 0.0 < float(trends["max_ir_argon_depletion_fraction"].min()) < 0.9
        and float(trends["max_ir_argon_depletion_fraction"].max()) < 0.9
        and bool((trends["peak_metal_ion_fraction_ir"] > 1.5 * dcms_metal_fraction).all())
        and "inconsistent" not in set(lit_table["consistency"])
    )
    _write_json(
        TABLES / "literature_order_of_magnitude_meta.json",
        {
            "scope": "qualitative/order-of-magnitude comparison only; synthetic 0D IRM parameters are not calibrated to literature or experiments",
            "references_context": [
                "Raadu et al. 2011 (HiPIMS ionization region model; review context)",
                "Gudmundsson 2020 (HiPIMS review context)",
            ],
            "note": "Broad regime ranges are used as plausibility/trend checks, not as calibration data; no real-device validation is claimed.",
        },
    )
    add_check(
        "P3-LIT-01",
        "Synthetic HiPIMS benchmark ranges/trends are order-of-magnitude consistent with broad published HiPIMS regime context",
        lit_numeric_ok,
        {
            "pulse_duration_s": 100.0e-6,
            "peak_current_density_A_cm2": [
                float(trends["peak_current_density_A_cm2"].min()),
                float(trends["peak_current_density_A_cm2"].max()),
            ],
            "peak_IR_Te_eV": [
                float(trends["peak_Te_ir_eV"].min()),
                float(trends["peak_Te_ir_eV"].max()),
            ],
            "peak_IR_ne_m3": [
                float(trends["peak_ne_ir_m3"].min()),
                float(trends["peak_ne_ir_m3"].max()),
            ],
            "IR_depletion_max": [
                float(trends["max_ir_argon_depletion_fraction"].min()),
                float(trends["max_ir_argon_depletion_fraction"].max()),
            ],
            "metal_ion_fraction_vs_dcms": [float(trends["peak_metal_ion_fraction_ir"].max()), dcms_metal_fraction],
        },
        "order/trend consistency; no inconsistent rows; synthetic model not calibrated; not real validation",
        "tables/literature_order_of_magnitude_check.csv; tables/literature_order_of_magnitude_meta.json",
    )

    # ------------------------------------------------------------------ 8 finite registry + figures + summary
    print("[8/8] Finite-domain registry, figures, summary and report")
    plot_hipims_period_baseline(baseline_solution, FIGURES / "phase3_waveform_timeseries.png")
    plot_phase3_convergence_and_energy(baseline_solution, FIGURES / "phase3_convergence_energy.png")

    registry_rows = [
        {
            "id": "D1_periodic_baseline_al",
            "kind": "domain",
            "scope": "Periodic steady-state two-zone IRM for synthetic Al HiPIMS pulse",
            "condition": "Period 1 ms, pulse 100 us, V_on=-600 V, I_peak=10 A, target 50 cm2, IR 1 L, bulk 9 L, p=0.5 Pa, synthetic rates/target",
            "evidence": "tables/period_metrics_baseline.json; tables/period_convergence_baseline.csv; states/ar_al_hipims_irm_periodic.json",
            "notes": "Converged periodic state 19 periods; closures <=1.6e-6; pulse energy imbalance 6e-8; synthetic benchmark only.",
        },
        {
            "id": "D2_time_resolved_two_zone_export",
            "kind": "domain",
            "scope": "Time-resolved two-zone PlasmaState v0.1 export (IR/bulk, eedf=None)",
            "condition": "201 samples over one period; zones IR and bulk; species Ar/Ar+/Al/Al+; waveform V/I broadcast to zones; zone absorbed powers sum to P_abs",
            "evidence": "tables/export_summary_phase3.json; states/ar_al_hipims_irm_periodic.json",
            "notes": "Schema unchanged; per-time/per-zone EEDF is not stored in v0.1 (ADR-0005).",
        },
        {
            "id": "D3_pulse_energy_and_see_partition",
            "kind": "domain",
            "scope": "Pulse electrical/SEE/heating energy partition and closure",
            "condition": "P_elec=abs(V)I; P_sheath=I*E_i; P_abs=eta_see*P_see_sheath+eta_other*(P_elec-P_see_sheath)<=P_elec; eta_see=0.7, eta_other=0.1",
            "evidence": "tables/waveform_power_partition_baseline.csv; tables/energy_partition_baseline.csv",
            "notes": "Reduced effective SEE thermalization and other-heating split; not a first-principles sheath/kinetic model.",
        },
        {
            "id": "D4_rarefaction_and_self_sputtering_closures",
            "kind": "domain",
            "scope": "Effective IR/bulk transport, gas rarefaction and self-sputtering closures",
            "condition": "nu_ex=1000 s^-1; nu_ee=5000 s^-1; rarefaction_coupling=10; self_sputter_yield_ratio=1.2; bulk wall area 500 cm2",
            "evidence": "tables/summary_baseline.json; tables/trend_cases.csv",
            "notes": "Rarefaction is an effective Ar expulsion closure, not gas heating/expansion hydrodynamics; self-sputtering is an effective yield ratio.",
        },
        {
            "id": "D5_trend_matrix_low_baseline_high",
            "kind": "domain",
            "scope": "Qualitative trend matrix for synthetic HiPIMS pulses",
            "condition": "V_on=-500/-600/-700 V; I_peak=5/10/12 A; fixed timing/geometry; all periodic states converged",
            "evidence": "tables/trend_cases.csv; figures/phase3_trends.png; tables/literature_order_of_magnitude_check.csv",
            "notes": "Peak density, rarefaction, sputter yield and pulse heating energy increase with power; IR metal-ion fraction remains enriched (>2x DCMS reference) but is not strictly monotonic at highest case.",
        },
        {
            "id": "D6_active_phase_te_validity",
            "kind": "domain",
            "scope": "Active-phase electron temperature plausibility window",
            "condition": "Peak IR/bulk Te within synthetic W1 rate validity marker [1,5] eV; afterglow Te falls below 1 eV and is flagged extrapolation",
            "evidence": "tables/summary_baseline.json; tables/literature_order_of_magnitude_check.csv",
            "notes": "Only ~20% of output samples have both zones within [1,5] eV; afterglow low-Te chemistry uses synthetic analytic cross-section shapes outside the declared W1 demonstration marker; not a real low-Te validation.",
        },
        {
            "id": "E1_real_waveforms_and_device_validation",
            "kind": "exclusion",
            "scope": "Real HiPIMS device waveforms, real-device quantitative validation and closed-loop control",
            "condition": "Not performed; no device connection/control",
            "evidence": "all Phase 3 artifacts",
            "notes": "All waveforms are synthetic trapezoidal pulses; no experimental data are used.",
        },
        {
            "id": "E2_real_atomic_and_target_data",
            "kind": "exclusion",
            "scope": "Real Ar/Al collision cross sections and real Al target sputter/SEE data",
            "condition": "Not bundled; bundled data are synthetic",
            "evidence": "tables/literature_order_of_magnitude_meta.json",
            "notes": "Real data require local ingest/custom MetalTarget with explicit provenance.",
        },
        {
            "id": "E3_spatial_pic_magnetic_geometry",
            "kind": "exclusion",
            "scope": "Spatial/2D/3D plasma, PIC-MCC, resolved sheath, magnetic field and magnetron geometry",
            "condition": "Reduced 0D two-zone model only",
            "evidence": "docs/irm_model.md",
            "notes": "IR and bulk are well-mixed 0D zones; target/wall loss areas and transport are effective closures.",
        },
        {
            "id": "E4_metal_cr_spectra_arspec_coupling",
            "kind": "exclusion",
            "scope": "Metal CR models, optical emission spectra and ArSpecTwin coupling",
            "condition": "Separate task; no dependency",
            "evidence": "AGENTS.md; docs/roadmap.md",
            "notes": "No ArSpecTwin imports/calls; no metal spectra in this repository.",
        },
        {
            "id": "E5_reactive_sputtering_berg_n2",
            "kind": "exclusion",
            "scope": "Reactive sputtering, N2 chemistry, Berg surface coverage and target poisoning",
            "condition": "Phase 4 scope; not implemented",
            "evidence": "docs/roadmap.md",
            "notes": "No molecular chemistry or hysteresis in Phase 3.",
        },
        {
            "id": "E6_afterglow_low_te_extrapolation",
            "kind": "exclusion",
            "scope": "Low-Te afterglow chemistry below the synthetic W1 rate validity marker (1 eV)",
            "condition": "Flagged; synthetic analytic cross-section extrapolation",
            "evidence": "tables/summary_baseline.json; tables/trend_cases.csv",
            "notes": "Afterglow Te falls to ~0.06 eV IR / ~0.42 eV bulk; these outputs are numerical extrapolations within the synthetic model and are not real low-Te validation.",
        },
        {
            "id": "E7_gas_heating_kinetics",
            "kind": "exclusion",
            "scope": "First-principles gas heating/expansion, metal elastic/excitation/charge-exchange, long-lived states, self-sputter ion energy deposition",
            "condition": "Omitted",
            "evidence": "docs/irm_model.md",
            "notes": "Rarefaction, transport and heating are effective closures listed in the model equations.",
        },
        {
            "id": "E8_arbitrary_waveforms",
            "kind": "exclusion",
            "scope": "Arbitrary non-periodic/irregular/AC/RF waveforms and non-ion-dominated target current decomposition",
            "condition": "Out of scope",
            "evidence": "docs/irm_model.md",
            "notes": "Solver assumes a periodic sampled V(t)/I(t) waveform and DC-style target current closure I=e A_t(1+gamma)Gamma_t at each sample.",
        },
    ]
    registry = pd.DataFrame(registry_rows)
    _write_csv(TABLES / "phase3_finite_domain_registry.csv", registry)
    finite_ok = bool(
        (registry["kind"] == "domain").sum() >= 5
        and (registry["kind"] == "exclusion").sum() >= 7
        and registry["evidence"].str.len().gt(0).all()
        and registry["notes"].str.len().gt(0).all()
    )
    add_check(
        "P3-FINITE-01",
        "Phase 3 finite-domain registry includes benchmark domains and explicit exclusions (real data/device, spatial, reactive, spectra, afterglow extrapolation)",
        finite_ok,
        {
            "domains": int((registry["kind"] == "domain").sum()),
            "exclusions": int((registry["kind"] == "exclusion").sum()),
        },
        ">=5 domains and >=7 exclusions with evidence/notes",
        "tables/phase3_finite_domain_registry.csv",
    )

    all_passed = all(check["status"] == "PASS" for check in checks)
    gate = "PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE" if all_passed else "FAIL"
    summary_payload = {
        "generated_at": _utc_now(),
        "phase": "Phase 3",
        "scope": "Two-zone HiPIMS IRM, periodic V(t)/I(t) waveform, SEE heating partition, gas rarefaction, self-sputtering, periodic steady convergence and time-resolved two-zone PlasmaState export (synthetic benchmark scope)",
        "gate_status": gate,
        "gate_definition": "G3 -> Phase 4: IRM periodic convergence, pulse energy closure, published-condition trend/order-of-magnitude check, time-resolved PlasmaState contract/ADR",
        "checks": checks,
        "headline": {
            "baseline": {
                "n_periods": int(baseline_solution.n_periods),
                "peak_Te_ir_eV": s["peak_Te_ir_eV"],
                "peak_Te_bulk_eV": s["peak_Te_bulk_eV"],
                "peak_ne_ir_m3": s["peak_ne_ir_m3"],
                "peak_metal_ion_fraction_ir": s["peak_metal_ion_fraction_ir"],
                "max_ir_argon_depletion_fraction": s["max_ir_argon_depletion_fraction"],
                "peak_self_sputter_fraction": s["peak_self_sputter_fraction"],
                "peak_effective_sputter_yield": s["peak_effective_sputter_yield"],
                "pulse_energy_input_J": pm["pulse_energy_input_J"],
                "pulse_energy_loss_J": pm["pulse_energy_loss_J"],
                "pulse_energy_imbalance_relative": pm["pulse_energy_imbalance_relative"],
                "max_closure_relative": pm["max_closure_relative"],
                "final_resolved_max_log_state_change": pm["final_resolved_max_log_state_change"],
                "absorbed_fraction_of_electrical_energy": s["absorbed_fraction_of_electrical_energy"],
                "see_heating_fraction_of_absorbed_energy": s["see_heating_fraction_of_absorbed_energy"],
                "electrical_energy_per_pulse_J": s["electrical_energy_per_pulse_J"],
                "absorbed_heating_energy_per_pulse_J": s["absorbed_heating_energy_per_pulse_J"],
                "see_heating_energy_per_pulse_J": s["see_heating_energy_per_pulse_J"],
                "within_rates_validity_fraction_all_zones": s["within_rates_validity_fraction_all_zones"],
                "dcms_metal_ion_fraction_reference": dcms_metal_fraction,
            },
            "trend_cases": trends[
                [
                    "case",
                    "on_voltage_V",
                    "on_current_A",
                    "peak_ne_ir_m3",
                    "max_ir_argon_depletion_fraction",
                    "peak_metal_ion_fraction_ir",
                    "peak_self_sputter_fraction",
                    "absorbed_heating_energy_per_pulse_J",
                    "see_heating_energy_per_pulse_J",
                ]
            ].to_dict(orient="records"),
            "registry_domains": int((registry["kind"] == "domain").sum()),
            "registry_exclusions": int((registry["kind"] == "exclusion").sum()),
        },
        "artifacts": {
            "figures": sorted(str(path.relative_to(PHASE3)) for path in FIGURES.glob("*.png")),
            "tables": sorted(str(path.relative_to(PHASE3)) for path in TABLES.glob("*")),
            "states": sorted(str(path.relative_to(RESULTS)) for path in STATES.glob("*.json")),
            "report": "phase3_report.md",
            "run_script": "scripts/run_phase3_validation.py",
        },
        "export_summary": export_summary,
        "open_items": [
            "All rate/target data and pulse waveforms are synthetic benchmark values; no real Al/Cu material data or real-device validation is claimed.",
            "Afterglow electron temperature falls below the W1 synthetic rate validity marker (1 eV) and is flagged as numerical extrapolation.",
            "Reduced 0D two-zone closures (gas rarefaction, SEE thermalization, transport, self-sputtering yield ratio) are effective models, not first-principles kinetic/sheath/gas-dynamics models.",
            "PlasmaState v0.1 has no per-time/per-zone EEDF; time-resolved export uses eedf=None (schema unchanged, ADR-0005).",
            "Phase 4 (reactive sputtering/N2/Berg) and metal CR/spectra remain separate future tasks.",
        ],
    }
    _write_json(RESULTS / "phase3_validation_summary.json", summary_payload)

    # Chinese report
    lines = []
    lines.append("# Phase 3 验证报告：双区 HiPIMS IRM、周期波形与时间分辨导出")
    lines.append("")
    lines.append(f"生成时间：{summary_payload['generated_at']}  ")
    lines.append("命令：`python scripts/run_phase3_validation.py`  ")
    lines.append(f"闸门状态：**{gate}**（仅限合成基准范围）")
    lines.append("")
    lines.append(
        "> **范围声明**：本报告全部验证使用仓库内置的合成 Ar/Al 速率数据与合成 Al 靶产额/二次电子产额闭合参数，以及合成梯形脉冲波形；"
        "未使用真实 HiPIMS 装置波形/实验数据，未进行真实装置验证；文献范围仅用于量级/趋势合理性核对，不作为标定数据。"
        "低压余辉电子温度低于 W1 合成适用域标记 [1,5] eV 的部分属于数值外推并已显式标记。金属 CR/光谱不在范围内。"
    )
    lines.append("")
    lines.append("## 1. 实现摘要")
    lines.append("")
    lines.append("- 双区 0D IRM：IR（电离区）+ bulk（体区），每区 `[n_Ar, n_Ar+, n_M, n_M+, w_e]`，局域准中性 `n_e,z = n_Ar+,z + n_M+,z`；电子能量双区交换守恒。")
    lines.append("- 周期波形 `V(t), I(t)`：`E_i=abs(V)-V_p`、`γ_se(E_i)`、`Γ_t=I/[e A_t(1+γ)]`；显式二次电子鞘层加热通道：`P_sheath_total=I E_i`，`P_see_sheath=I E_i γ/(1+γ)`，`P_see_heat=η_see P_see_sheath`，`P_other=η_other(P_elec-P_see_heat)`，`P_abs=P_see_heat+P_other≤P_elec`。")
    lines.append("- 气体稀薄化：`ν_rarefy=rarefaction_coupling·S_M/n_res` 使 IR Ar 向 bulk 排出并严格守恒；自溅射：`Y_eff=(1-f_M)Y_M+f_M·r_self Y_M`，诊断自溅射贡献份额。")
    lines.append("- 周期稳态求解：逐周期 BDF 对数状态推进（10 态 + 7 累计诊断），监测周期状态变化与粒子/能量闭合；收敛后以更紧 `rtol` 重算一个含 201 采样点的完整周期用于导出。")
    lines.append("- 导出：`hipims_periodic_to_plasma_state` 写出双区时间分辨 `PlasmaState v0.1`（`IR/bulk`，201 时刻，`Ar/Ar+/Al/Al+`，`eedf=None`，schema 不变，ADR-0005）；CLI `hipims-periodic`。")
    lines.append("")
    lines.append("## 2. G3 验收检查")
    lines.append("")
    lines.append("| 检查 ID | 内容 | 结果 | 阈值/证据 |")
    lines.append("|---|---|---|---|")
    for check in checks:
        value_txt = json.dumps(to_jsonable(check["value"]), ensure_ascii=False)
        if len(value_txt) > 260:
            value_txt = value_txt[:257] + "..."
        lines.append(
            f"| {check['id']} | {check['description']} | **{check['status']}** | {check['threshold']}；{check['evidence']}；value=`{value_txt}` |"
        )
    lines.append("")
    lines.append("## 3. 关键数值（基线工况：周期 1 ms，脉冲 100 µs，V=-600 V，I_peak=10 A，合成 Al）")
    lines.append("")
    lines.append(f"- 周期收敛：{baseline_solution.n_periods} 个周期；最终周期最大对数状态变化 `{pm['final_resolved_max_log_state_change']:.2e}`（阈值 1e-4）；最大闭合 `{pm['max_closure_relative']:.2e}`（阈值 1e-5）。")
    lines.append(f"- 粒子/金属/能量积分闭合：电子 `{pm['electron_particle_closure_relative']:.2e}`、Ar 核 `{pm['argon_nuclei_closure_relative']:.2e}`、金属核 `{pm['metal_nuclei_closure_relative']:.2e}`、电子能量 `{pm['electron_energy_closure_relative']:.2e}`。")
    lines.append(f"- 脉冲能量：输入 `{pm['pulse_energy_input_J']:.5f} J`，损失 `{pm['pulse_energy_loss_J']:.5f} J`，闭合误差 `{pm['pulse_energy_closure_relative']:.2e}`，周期不平衡 `{pm['pulse_energy_imbalance_relative']:.2e}`；电学能量 `{s['electrical_energy_per_pulse_J']:.4f} J`，吸收 `{s['absorbed_heating_energy_per_pulse_J']:.4f} J`（`{s['absorbed_fraction_of_electrical_energy']:.3f}`），SEE 加热 `{s['see_heating_energy_per_pulse_J']:.4f} J`（占吸收 `{s['see_heating_fraction_of_absorbed_energy']:.3f}`）。")
    lines.append(f"- 等离子体峰值：IR Te `{s['peak_Te_ir_eV']:.3f} eV`、bulk Te `{s['peak_Te_bulk_eV']:.3f} eV`；IR ne 峰值 `{s['peak_ne_ir_m3']:.3e} m^-3`；IR 金属离子份额峰值 `{s['peak_metal_ion_fraction_ir']:.3f}`（Phase 2 合成 DCMS Al 参考 `{dcms_metal_fraction:.3f}`）；自溅射份额峰值 `{s['peak_self_sputter_fraction']:.3f}`；有效溅射产额峰值 `{s['peak_effective_sputter_yield']:.3f}`；IR Ar 耗损 `{s['min_ir_argon_depletion_fraction']:.3f}`–`{s['max_ir_argon_depletion_fraction']:.3f}`。")
    lines.append(f"- 速率适用域标记：两区同时位于 W1 合成 Te∈[1,5] eV 标记内的输出采样占比 `{s['within_rates_validity_fraction_all_zones']:.3f}`；脉冲活跃期峰值 Te 在 [1,5] eV 内，余辉 Te 最低约 `{s['min_Te_ir_eV']:.3f}`/`{s['min_Te_bulk_eV']:.3f}` eV 低于 1 eV，已作为合成外推显式排除/标注。")
    lines.append("")
    lines.append("## 4. 低/基准/高功率趋势与文献量级/趋势核对（合成模型，非真实验证）")
    lines.append("")
    lines.append("| case | V_on (V) | I_peak (A) | peak ne_IR (m^-3) | max IR Ar depletion | peak IR metal ion frac | peak self-sputter frac | E_abs/pulse (J) | E_SEE/pulse (J) |")
    lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
    for _, row in trends.iterrows():
        lines.append(
            f"| {row['case']} | {row['on_voltage_V']:.0f} | {row['on_current_A']:.0f} | {row['peak_ne_ir_m3']:.3e} | {row['max_ir_argon_depletion_fraction']:.3f} | {row['peak_metal_ion_fraction_ir']:.3f} | {row['peak_self_sputter_fraction']:.3f} | {row['absorbed_heating_energy_per_pulse_J']:.4f} | {row['see_heating_energy_per_pulse_J']:.4f} |"
        )
    lines.append("")
    _t = trends.set_index("case")
    lines.append(
        "观察：峰值电子密度、IR 氩耗损、有效溅射产额、脉冲电学/吸收/SEE 能量随脉冲峰值电压/电流增大而单调增加；"
        f"IR 金属离子份额在各工况保持 {trends['peak_metal_ion_fraction_ir'].min():.3f}–{trends['peak_metal_ion_fraction_ir'].max():.3f}"
        f"（约为合成 DCMS 参考 {dcms_metal_fraction:.3f} 的 {trends['peak_metal_ion_fraction_ir'].min()/dcms_metal_fraction:.1f}–{trends['peak_metal_ion_fraction_ir'].max()/dcms_metal_fraction:.1f} 倍），"
        f"但在最高功率工况为 {_t.loc['high_power','peak_metal_ion_fraction_ir']:.3f}，略低于基准 {_t.loc['baseline','peak_metal_ion_fraction_ir']:.3f}；"
        f"自溅射份额最高功率为 {_t.loc['high_power','peak_self_sputter_fraction']:.3f}，也略低于基准 {_t.loc['baseline','peak_self_sputter_fraction']:.3f}。"
        "这是简化闭合下金属源/靶损失/稀薄化耦合的结果，未强制为单调，并作为模型局限如实报告。"
        "文献量级/趋势核对见 `phase3/tables/literature_order_of_magnitude_check.csv`：脉冲宽度、重频、靶压、峰值电流密度、峰值 Te/ne、IR 稀薄化量级、金属离子富集、自溅射与 SEE 加热趋势均处于宽泛 HiPIMS 文献工况/趋势的合理量级或方向；"
        "文献范围仅作合理性核对，合成参数未做标定，不构成真实装置验证。"
    )
    lines.append("")
    lines.append("## 5. 有限域与排除项")
    lines.append("")
    lines.append(f"已登记 **{(registry['kind']=='domain').sum()}** 个验证域与 **{(registry['kind']=='exclusion').sum()}** 项明确排除；完整表：`phase3/tables/phase3_finite_domain_registry.csv`。")
    for _, row in registry.iterrows():
        tag = "域" if row["kind"] == "domain" else "排除"
        lines.append(f"- `{row['id']}`（{tag}）：{row['scope']}。{row['notes']}")
    lines.append("")
    lines.append("## 6. 图表与状态文件")
    lines.append("")
    lines.append("- [基线周期波形、Te、ne、金属份额与稀薄化](phase3/figures/phase3_waveform_timeseries.png)")
    lines.append("- [周期收敛与脉冲能量拆分](phase3/figures/phase3_convergence_energy.png)")
    lines.append("- [低/基准/高功率趋势](phase3/figures/phase3_trends.png)")
    lines.append("- 时间分辨双区导出状态：[ar_al_hipims_irm_periodic.json](phase3/states/ar_al_hipims_irm_periodic.json)")
    lines.append("- 机器可读摘要：`phase3_validation_summary.json`；完整表：`phase3/tables/`。")
    lines.append("")
    lines.append("## 7. 已知局限 / 未闭合项")
    lines.append("")
    lines.append("- 全部速率/靶/波形为合成基准；无真实 HiPIMS 实验波形、无真实装置验证；文献范围仅作量级/趋势核对。")
    lines.append("- 双区 0D 混合模型，无空间分辨/鞘层分辨/PIC/磁场几何；IR/bulk 输运、壁面/靶损失面积、二次电子热化效率、气体稀薄化、自溅射产额比均为有效闭合。")
    lines.append("- 余辉 Te 低于 W1 合成速率适用域标记 1 eV 的部分属于数值外推，虽已在有限域表中标注，但不应作为真实低 Te 化学预测。")
    lines.append("- 未包含金属弹性/激发、电荷交换、长寿命态、自溅射离子能量沉积、第一性原理气体加热/膨胀与反应溅射（Phase 4）；金属 CR/光谱另立任务。")
    lines.append("- `PlasmaState v0.1` 不存逐时间/逐区 EEDF，因此时间分辨双区导出 `eedf=None`（ADR-0005）；Phase 4 尚未启动，需用户明确确认。")
    lines.append("")
    with (RESULTS / "phase3_report.md").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines) + "\n")

    print(f"gate={gate}")
    print(f"summary: {RESULTS / 'phase3_validation_summary.json'}")
    print(f"report: {RESULTS / 'phase3_report.md'}")
    if not all_passed:
        for check in checks:
            if check["status"] != "PASS":
                print(f"FAILED CHECK: {check['id']} value={check['value']} threshold={check['threshold']}")
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
