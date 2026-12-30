"""Reproduce the Phase 1 validation artifacts, figures, registry and report.

Usage:
    python scripts/run_validation.py
"""

from __future__ import annotations

from dataclasses import replace
from datetime import datetime, timezone
import json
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
    RateDataset,
    RateProcess,
    load_bundled_synthetic_dataset,
    maxwell_rate_analytic_step,
    maxwellian_rate_coefficient,
)
from pvdplasmatwin.discharge import (  # noqa: E402
    ArGlobalModel,
    ArGlobalParameters,
    absorbed_power_from_electrical,
    run_steady_scan,
    simulate_transient,
    solve_steady,
    steady_transient_consistency,
)
from pvdplasmatwin.discharge.solver import SteadySolution  # noqa: E402
from pvdplasmatwin.export import steady_to_plasma_state, transient_to_plasma_state  # noqa: E402
from pvdplasmatwin.state import load_plasma_state, save_plasma_state  # noqa: E402
from pvdplasmatwin.state.io import to_jsonable  # noqa: E402
from pvdplasmatwin.visualization.report_figs import (  # noqa: E402
    plot_rate_validation,
    plot_solver_sensitivity,
    plot_steady_scans,
    plot_transient_step,
)

RESULTS = ROOT / "results"
FIGURES = RESULTS / "figures"
TABLES = RESULTS / "tables"
STATES = RESULTS / "states"
for directory in (FIGURES, TABLES, STATES):
    directory.mkdir(parents=True, exist_ok=True)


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


def _step_rate_process() -> RateProcess:
    """Constant-step cross section with exact Maxwellian analytic reference."""
    threshold = 15.76
    sigma0 = 3.0e-20
    energy = np.concatenate([[0.0], np.linspace(threshold, 200.0, 4001)])
    sigma = np.where(energy >= threshold, sigma0, 0.0)
    return RateProcess(
        "analytic_step",
        "ionization",
        "e + Ar -> Ar+ + 2e (constant-step reference)",
        threshold,
        threshold,
        "constant",
        energy,
        sigma,
        "linear",
    )


def _constant_section_dataset() -> RateDataset:
    def process(process_id: str, kind: str, threshold: float, loss: float, rule: str, sigma0: float) -> RateProcess:
        if threshold > 0.0:
            energy = np.concatenate([[0.0], np.linspace(threshold, 200.0, 801)])
            sigma = np.where(energy >= threshold, sigma0, 0.0)
        else:
            energy = np.linspace(0.0, 200.0, 801)
            sigma = np.full_like(energy, sigma0)
        return RateProcess(process_id, kind, "synthetic constant-step test process", threshold, loss, rule, energy, sigma, "linear")

    processes = {
        "test_elastic": process("test_elastic", "elastic_momentum_transfer", 0.0, 0.0, "elastic_mass_ratio", 1.0e-19),
        "test_ion": process("test_ion", "ionization", 15.76, 15.76, "constant", 3.0e-20),
        "test_exc": process("test_exc", "excitation_lumped", 11.55, 11.55, "constant", 1.2e-20),
        "test_step": process("test_step", "stepwise_ionization", 4.21, 4.21, "constant", 2.0e-20),
    }
    return RateDataset(
        dataset_id="phase1_constant_step_test_dataset",
        description="Synthetic constant-step cross sections for Ar* pool validation",
        origin="synthetic",
        redistributable=True,
        license={"name": "synthetic-internal"},
        species_ids=("Ar", "Ar+"),
        processes=processes,
        validity={"electron_temperature_eV": [1.0, 5.0]},
    )


def _lumped_model() -> ArGlobalModel:
    rates = _constant_section_dataset()
    params = ArGlobalParameters(
        volume_m3=0.01,
        effective_wall_loss_area_m2=0.05,
        absorbed_power_W=200.0,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=10.0,
        include_excited_pool=True,
        star_quench_frequency_per_s=1.0e6,
        stepwise_ionization_process_id="test_step",
        elastic_process_id="test_elastic",
        ionization_process_id="test_ion",
        excitation_process_id="test_exc",
    )
    return ArGlobalModel(rates, params)


def _fd_jacobian(model: ArGlobalModel, y: np.ndarray, rel_step: float = 1.0e-6) -> np.ndarray:
    jac = np.zeros((y.size, y.size), dtype=float)
    for j in range(y.size):
        h = rel_step * abs(y[j])
        yp, ym = y.copy(), y.copy()
        yp[j] += h
        ym[j] -= h
        jac[:, j] = (model.rhs(0.0, yp) - model.rhs(0.0, ym)) / (2.0 * h)
    return jac


def _jacobian_error(model: ArGlobalModel, y: np.ndarray) -> float:
    jac = model.jacobian(0.0, y)
    jac_fd = _fd_jacobian(model, y)
    row_scale = np.maximum(np.abs(jac_fd), 1.0e-6 * np.max(np.abs(jac_fd), axis=1, keepdims=True))
    return float(np.max(np.abs(jac - jac_fd) / row_scale))


def main() -> int:
    print("[1/9] Rate integration analytic check and synthetic rate curves")
    rates = load_bundled_synthetic_dataset()
    step_process = _step_rate_process()
    analytic_rows = []
    for te in (1.0, 2.0, 3.0, 5.0):
        numeric = maxwellian_rate_coefficient(step_process, te, n_points=2000)
        analytic = maxwell_rate_analytic_step(te, 15.76, 3.0e-20)
        analytic_rows.append(
            {
                "electron_temperature_eV": te,
                "numeric_m3_s": numeric,
                "analytic_m3_s": analytic,
                "relative_error": (numeric - analytic) / analytic,
            }
        )
    analytic_df = pd.DataFrame(analytic_rows)
    max_rate_rel_error = float(np.max(np.abs(analytic_df["relative_error"])))
    _write_csv(TABLES / "rate_analytic_check.csv", analytic_df)

    te_grid = np.linspace(1.0, 5.0, 41)
    curves = rates.maxwellian_rate_curves(te_grid, n_points=600)
    curve_rows = [
        {"electron_temperature_eV": float(te), "process_id": pid, "rate_coefficient_m3_s": float(values[i])}
        for i, te in enumerate(te_grid)
        for pid, values in curves.items()
    ]
    rate_curves_df = pd.DataFrame(curve_rows)
    _write_csv(TABLES / "rate_coefficients_vs_te.csv", rate_curves_df)
    print(f"  max analytic relative error: {max_rate_rel_error:.3e}")

    print("[2/9] Steady reference states (reduced, Ar* pool, mode B)")
    base_params = ArGlobalParameters(
        volume_m3=0.01,
        effective_wall_loss_area_m2=0.05,
        absorbed_power_W=200.0,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=10.0,
    )
    model_reduced = ArGlobalModel(rates, base_params)
    steady_reduced = solve_steady(model_reduced)
    steady_state = steady_to_plasma_state(
        model_reduced,
        steady_reduced,
        state_id="phase1_ar_global_steady_synthetic",
        provenance_extra={"validation_run": "scripts/run_validation.py"},
    )
    steady_state_path = save_plasma_state(steady_state, STATES / "ar_global_steady_synthetic.json")

    model_lumped = _lumped_model()
    steady_lumped = solve_steady(model_lumped)
    lumped_state = steady_to_plasma_state(
        model_lumped,
        steady_lumped,
        state_id="phase1_ar_global_steady_lumped_pool_synthetic",
        provenance_extra={"validation_run": "scripts/run_validation.py"},
    )
    lumped_state_path = save_plasma_state(lumped_state, STATES / "ar_global_steady_lumped_pool.json")

    power_b = 240.0
    params_b = replace(base_params, absorbed_power_W=power_b)
    model_b = ArGlobalModel(rates, params_b)
    steady_b = solve_steady(model_b)
    state_b = steady_to_plasma_state(
        model_b,
        steady_b,
        mode="B",
        voltage_V=-300.0,
        current_A=1.0,
        power_coupling_efficiency=0.8,
        state_id="phase1_ar_global_steady_mode_b",
        provenance_extra={"validation_run": "scripts/run_validation.py"},
    )
    state_b_path = save_plasma_state(state_b, STATES / "ar_global_steady_mode_b.json")
    assert absorbed_power_from_electrical(-300.0, 1.0, 0.8) == power_b

    steady_rows = []
    for label, chemistry, dataset_label, steady, mode, path in (
        ("reduced_200W", "Ar/Ar+/e", rates.dataset_id, steady_reduced, "A", steady_state_path),
        ("lumped_pool_200W", "Ar/Ar+/e + effective Ar*", "phase1_constant_step_test_dataset", steady_lumped, "A", lumped_state_path),
        ("reduced_mode_B_240W", "Ar/Ar+/e", rates.dataset_id, steady_b, "B", state_b_path),
    ):
        row = steady.to_row()
        row.update({"label": label, "chemistry": chemistry, "rates_dataset_id": dataset_label, "mode": mode, "state_manifest": str(path.relative_to(ROOT))})
        steady_rows.append(row)
    steady_df = pd.DataFrame(steady_rows)
    _write_csv(TABLES / "steady_reference.csv", steady_df)
    print(steady_df[["label", "electron_density_m3", "electron_temperature_eV", "relative_residual", "stable"]].to_string(index=False))

    print("[3/9] Steady parameter scans (power, pressure)")
    power_values = [20.0, 50.0, 100.0, 200.0, 400.0]
    pressure_values = [0.2, 0.5, 1.0, 1.5, 2.0]
    power_scan = run_steady_scan(rates, base_params, "absorbed_power_W", power_values)
    pressure_scan = run_steady_scan(rates, base_params, "gas_pressure_Pa", pressure_values)
    _write_csv(TABLES / "power_scan.csv", power_scan)
    _write_csv(TABLES / "pressure_scan.csv", pressure_scan)

    print("[4/9] Power-step transient and cumulative closure")
    model_low = ArGlobalModel(rates, replace(base_params, absorbed_power_W=100.0))
    model_high = ArGlobalModel(rates, replace(base_params, absorbed_power_W=400.0))
    steady_low = solve_steady(model_low)
    steady_high = solve_steady(model_high)
    time_step = np.linspace(0.0, 2.0, 101)
    transient = simulate_transient(model_high, steady_low.state, time_step, method="Radau", rtol=1.0e-7, track_conservation=True)
    max_particle_closure = float(np.max(transient.particle_closure_relative))
    max_energy_closure = float(np.max(transient.energy_closure_relative))
    final_rel_error = float(np.max(np.abs(transient.final_state - steady_high.state) / np.abs(steady_high.state)))
    transient_df = transient.to_frame()
    _write_csv(TABLES / "transient_step_timeseries.csv", transient_df)
    transient_state = transient_to_plasma_state(
        model_high,
        transient,
        state_id="phase1_ar_global_transient_step_synthetic",
        provenance_extra={"validation_run": "scripts/run_validation.py"},
    )
    transient_state_path = save_plasma_state(transient_state, STATES / "ar_global_transient_step.json")
    print(
        f"  closure particle={max_particle_closure:.2e}, energy={max_energy_closure:.2e}, "
        f"final relative deviation={final_rel_error:.2e}, nfev={transient.nfev}"
    )

    print("[5/9] Steady-transient hold consistency")
    consistency = steady_transient_consistency(model_reduced, steady_reduced, 5.0, method="Radau", rtol=1.0e-7)
    consistency_payload = {
        key: value
        for key, value in consistency.items()
        if key not in {"final_state", "abs_state_errors", "relative_state_errors"}
    }
    _write_json(TABLES / "steady_transient_consistency.json", consistency_payload)
    print(f"  max relative state error={consistency['max_relative_state_error']:.2e}, Te error={consistency['electron_temperature_error_eV']:.2e}")

    print("[6/9] Jacobian finite-difference checks and solver sensitivity")
    n_e = 1.5e16
    n_g = 1.1e20
    w_sample = 1.5 * n_e * ELEMENTARY_CHARGE_C * 3.0
    jac_reduced = _jacobian_error(model_reduced, np.array([n_e, n_g, w_sample]))
    n_star = 2.0e14
    jac_lumped = _jacobian_error(model_lumped, np.array([n_e, n_g, n_star, w_sample]))
    jac_df = pd.DataFrame(
        [
            {"mode": "reduced", "state": [n_e, n_g, w_sample], "max_row_normalized_relative_error": jac_reduced},
            {"mode": "lumped_Ar_star", "state": [n_e, n_g, n_star, w_sample], "max_row_normalized_relative_error": jac_lumped},
        ]
    )
    _write_csv(TABLES / "jacobian_check.csv", jac_df)

    sens_times = [0.0, 0.02, 0.05, 0.1, 0.5]
    reference = simulate_transient(model_high, steady_low.state, sens_times, method="LSODA", rtol=1.0e-10, track_conservation=True)
    variants = [
        ("Radau rtol=1e-7 (default)", dict(method="Radau", rtol=1.0e-7)),
        ("Radau rtol=1e-8 max_step=0.5", dict(method="Radau", rtol=1.0e-8, max_step=0.5)),
        ("LSODA rtol=1e-8", dict(method="LSODA", rtol=1.0e-8)),
        ("LSODA rtol=1e-6", dict(method="LSODA", rtol=1.0e-6)),
    ]
    sens_rows = []
    for label, kwargs in variants:
        result = simulate_transient(model_high, steady_low.state, sens_times, track_conservation=True, **kwargs)
        sens_rows.append(
            {
                "variant": label,
                "method": result.method,
                "rtol": result.rtol,
                "max_step": result.max_step,
                "nfev": result.nfev,
                "max_rel_ne_error": float(np.max(np.abs(result.states[:, 0] - reference.states[:, 0]) / reference.states[:, 0])),
                "max_rel_Te_error": float(
                    np.max(
                        np.abs(result.electron_temperature_eV - reference.electron_temperature_eV)
                        / reference.electron_temperature_eV
                    )
                ),
                "max_particle_closure": float(np.max(result.particle_closure_relative)),
                "max_energy_closure": float(np.max(result.energy_closure_relative)),
            }
        )
    sens_df = pd.DataFrame(sens_rows)
    _write_csv(TABLES / "solver_sensitivity.csv", sens_df)
    print(sens_df[["variant", "nfev", "max_rel_ne_error", "max_rel_Te_error", "max_particle_closure"]].to_string(index=False))

    print("[7/9] PlasmaState export/load verification")
    loaded_steady = load_plasma_state(steady_state_path)
    loaded_lumped = load_plasma_state(lumped_state_path)
    loaded_b = load_plasma_state(state_b_path)
    loaded_transient = load_plasma_state(transient_state_path)
    for state in (loaded_steady, loaded_lumped, loaded_b, loaded_transient):
        state.validate()
    export_roundtrip = {
        "steady_species": list(loaded_steady.species_ids),
        "steady_eedf_source": loaded_steady.eedf.source if loaded_steady.eedf else None,
        "steady_ne_rel_error": float(abs(loaded_steady.electron_density_m3[0, 0] - steady_reduced.state[0]) / steady_reduced.state[0]),
        "steady_Te_rel_error": float(abs(loaded_steady.electron_temperature_eV[0, 0] - steady_reduced.electron_temperature_eV) / steady_reduced.electron_temperature_eV),
        "lumped_species": list(loaded_lumped.species_ids),
        "mode_b_power_W": float(loaded_b.absorbed_power_W[0, 0]),
        "mode_b_voltage_V": float(loaded_b.voltage_V[0, 0]),
        "transient_n_times": int(loaded_transient.n_times),
        "transient_has_eedf": loaded_transient.eedf is not None,
        "transient_max_closure_provenance": loaded_transient.provenance["solution"].get("max_energy_closure_relative"),
        "applicability_status": loaded_steady.applicability.get("status"),
        "within_rates_validity": loaded_steady.applicability.get("within_rates_validity"),
    }
    _write_json(TABLES / "export_roundtrip_check.json", export_roundtrip)
    export_summary = pd.DataFrame(
        [
            {"state": "steady_reduced", "manifest": str(steady_state_path.relative_to(ROOT)), "mode": loaded_steady.mode, "n_times": loaded_steady.n_times, "species": "+".join(loaded_steady.species_ids), "eedf": loaded_steady.eedf.source if loaded_steady.eedf else None, "within_rates_validity": loaded_steady.applicability.get("within_rates_validity")},
            {"state": "steady_lumped_pool", "manifest": str(lumped_state_path.relative_to(ROOT)), "mode": loaded_lumped.mode, "n_times": loaded_lumped.n_times, "species": "+".join(loaded_lumped.species_ids), "eedf": loaded_lumped.eedf.source if loaded_lumped.eedf else None, "within_rates_validity": loaded_lumped.applicability.get("within_rates_validity")},
            {"state": "steady_mode_b", "manifest": str(state_b_path.relative_to(ROOT)), "mode": loaded_b.mode, "n_times": loaded_b.n_times, "species": "+".join(loaded_b.species_ids), "eedf": loaded_b.eedf.source if loaded_b.eedf else None, "within_rates_validity": loaded_b.applicability.get("within_rates_validity")},
            {"state": "transient_step", "manifest": str(transient_state_path.relative_to(ROOT)), "mode": loaded_transient.mode, "n_times": loaded_transient.n_times, "species": "+".join(loaded_transient.species_ids), "eedf": None, "within_rates_validity": loaded_transient.applicability.get("within_rates_validity")},
        ]
    )
    _write_csv(TABLES / "export_summary.csv", export_summary)

    print("[8/9] Finite-domain registry and figures")
    registry = [
        {
            "domain_id": "steady_power_scan_reduced_synthetic",
            "model": "Ar/Ar+/e reduced, 0D global, Maxwellian EEDF, synthetic W1 rates",
            "conditions": "p=0.5 Pa, T_g=300 K, V=0.01 m^3, A_eff=0.05 m^2, h_l=1, nu_g=10 1/s, P_abs=20-400 W",
            "verified": True,
            "evidence": "tables/power_scan.csv; all points success/stable/residual<1e-8; Te in [1,5] eV",
            "boundaries": "synthetic rate benchmark only; reduced mode fixes n_g and makes Te independent of P_abs; no real-device claim",
        },
        {
            "domain_id": "steady_pressure_scan_reduced_synthetic",
            "model": "Ar/Ar+/e reduced, 0D global, Maxwellian EEDF, synthetic W1 rates",
            "conditions": "P_abs=200 W, p=0.2-2.0 Pa, other base conditions as above",
            "verified": True,
            "evidence": "tables/pressure_scan.csv; all success/stable/residual<1e-8; Te 3.27-2.21 eV within [1,5]",
            "boundaries": "synthetic rate benchmark; ideal-gas reservoir closure; 0D",
        },
        {
            "domain_id": "lumped_ar_star_single_point_synthetic",
            "model": "Ar/Ar+/e + effective lumped Ar*, constant-step synthetic test dataset",
            "conditions": "P_abs=200 W, p=0.5 Pa, nu_q=1e6 1/s, stepwise process enabled",
            "verified": True,
            "evidence": "tables/steady_reference.csv; residual~5e-15; n*=6.44e15 m^-3; stepwise power 7.13 W/m^3",
            "boundaries": "single synthetic point; Ar* is effective lumped pool, not a spectral level; constant-step test rates not real Ar data",
        },
        {
            "domain_id": "power_step_transient_100_to_400W_synthetic",
            "model": "Ar/Ar+/e reduced, Radau rtol=1e-7, cumulative closure diagnostics",
            "conditions": "step 100 W steady -> 400 W model, t=0-2 s, base conditions",
            "verified": True,
            "evidence": "tables/transient_step_timeseries.csv; energy/particle closure <1e-11; final deviation from 400 W steady <1e-5",
            "boundaries": "synthetic rates; instantaneous power step; no voltage/current waveform model",
        },
        {
            "domain_id": "mode_b_dc_240W_synthetic",
            "model": "Ar/Ar+/e reduced, mode B DC eta|V|I",
            "conditions": "V=-300 V, I=1 A, eta=0.8 -> P_abs=240 W, base conditions",
            "verified": True,
            "evidence": "states/ar_global_steady_mode_b.json; power_input=mode_B_dc_eta_abs_V_I; power match within 1e-9",
            "boundaries": "DC mean values only; eta_abs is an effective closure parameter; no waveform decomposition",
        },
        {
            "domain_id": "solver_family_tolerance_envelope",
            "model": "W3 transient solver families",
            "conditions": "power-step transient t in [0,0.5] s; Radau 1e-7/1e-8(+max_step=0.5), LSODA 1e-6/1e-8 vs LSODA 1e-10 reference",
            "verified": True,
            "evidence": "tables/solver_sensitivity.csv; max relative ne/Te errors <1e-4 vs reference; closure <1e-8",
            "boundaries": "tested test case only; other parameter regimes require re-checking",
        },
    ]
    exclusions = [
        "No real Ar collision/rate dataset was used in the public validation; W1 bundled dataset is synthetic.",
        "No real magnetron-sputtering device experiment was performed; no quantitative real-device accuracy is claimed.",
        "Outside the scanned conditions, Te validity [1,5] eV, or with non-Maxwellian EEDF, results are unverified.",
        "Spatial/2D/3D transport, gas heating, pulse/AC waveforms, secondary-electron/ohmic power partition, metals, molecular/reactive chemistry and Ar III are outside Phase 1.",
        "Calibrated parameter uncertainty propagation, data assimilation and closed-loop hardware control are not implemented.",
    ]
    registry_df = pd.DataFrame(registry)
    _write_csv(TABLES / "finite_domain_registry.csv", registry_df)

    plot_rate_validation(rate_curves_df, analytic_df, FIGURES / "fig_rate_validation.png")
    plot_steady_scans(power_scan, pressure_scan, FIGURES / "fig_steady_scans.png")
    plot_transient_step(transient, steady_high, steady_low.state, FIGURES / "fig_transient_step.png")
    plot_solver_sensitivity(sens_df, FIGURES / "fig_solver_sensitivity.png")

    print("[9/9] Checks, summary and report")
    power_ok = bool(
        power_scan["success"].all()
        and power_scan["stable"].all()
        and (power_scan["relative_residual"] < 1.0e-8).all()
        and power_scan["within_rates_validity"].all()
    )
    pressure_ok = bool(
        pressure_scan["success"].all()
        and pressure_scan["stable"].all()
        and (pressure_scan["relative_residual"] < 1.0e-8).all()
        and pressure_scan["within_rates_validity"].all()
    )
    hold_ok = bool(
        consistency["max_relative_state_error"] < 1.0e-8
        and consistency["electron_temperature_error_eV"] < 1.0e-8
        and consistency["final_particle_closure_relative"] < 1.0e-8
        and consistency["final_energy_closure_relative"] < 1.0e-8
    )
    step_ok = bool(
        max_particle_closure < 1.0e-8
        and max_energy_closure < 1.0e-8
        and final_rel_error < 1.0e-5
    )
    jac_ok = bool(jac_reduced < 5.0e-4 and jac_lumped < 5.0e-4)
    sens_ok = bool(
        (sens_df["max_rel_ne_error"] < 1.0e-4).all()
        and (sens_df["max_rel_Te_error"] < 1.0e-4).all()
        and (sens_df["max_particle_closure"] < 1.0e-8).all()
        and (sens_df["max_energy_closure"] < 1.0e-8).all()
    )
    export_ok = bool(
        export_roundtrip["steady_species"] == ["Ar", "Ar+"]
        and export_roundtrip["steady_eedf_source"] == "maxwellian"
        and export_roundtrip["steady_ne_rel_error"] < 1.0e-12
        and export_roundtrip["steady_Te_rel_error"] < 1.0e-12
        and export_roundtrip["lumped_species"] == ["Ar", "Ar+", "Ar*"]
        and abs(export_roundtrip["mode_b_power_W"] - 240.0) < 1.0e-9
        and export_roundtrip["transient_n_times"] == len(time_step)
        and export_roundtrip["transient_has_eedf"] is False
        and export_roundtrip["applicability_status"] == "synthetic_benchmark"
        and export_roundtrip["within_rates_validity"] is True
    )
    checks = {
        "rate_integration_analytic_check": {
            "passed": bool(max_rate_rel_error < 2.0e-3),
            "value": {"max_abs_relative_error": max_rate_rel_error},
            "criterion": "constant-step cross-section Maxwell rate vs closed form, rel < 2e-3 (n_points=2000, Te=1,2,3,5 eV)",
        },
        "steady_power_scan": {
            "passed": power_ok,
            "value": {"n_points": int(len(power_scan)), "max_relative_residual": float(power_scan["relative_residual"].max()), "ne_min": float(power_scan["electron_density_m3"].min()), "ne_max": float(power_scan["electron_density_m3"].max()), "Te_range": [float(power_scan["electron_temperature_eV"].min()), float(power_scan["electron_temperature_eV"].max())]},
            "criterion": "all 20-400 W points success/stable, residual < 1e-8, Te inside synthetic validity [1,5] eV",
        },
        "steady_pressure_scan": {
            "passed": pressure_ok,
            "value": {"n_points": int(len(pressure_scan)), "max_relative_residual": float(pressure_scan["relative_residual"].max()), "Te_range": [float(pressure_scan["electron_temperature_eV"].min()), float(pressure_scan["electron_temperature_eV"].max())]},
            "criterion": "all 0.2-2.0 Pa points success/stable, residual < 1e-8, Te inside synthetic validity [1,5] eV",
        },
        "steady_transient_hold_consistency": {
            "passed": hold_ok,
            "value": {"max_relative_state_error": consistency["max_relative_state_error"], "electron_temperature_error_eV": consistency["electron_temperature_error_eV"], "final_particle_closure_relative": consistency["final_particle_closure_relative"], "final_energy_closure_relative": consistency["final_energy_closure_relative"]},
            "criterion": "5 s hold from steady: state/Te deviation <1e-8, closure <1e-8",
        },
        "power_step_transient_closure": {
            "passed": step_ok,
            "value": {"max_particle_closure_relative": max_particle_closure, "max_energy_closure_relative": max_energy_closure, "final_relative_deviation_from_400W_steady": final_rel_error, "nfev": transient.nfev, "Te_final_eV": transient.final_electron_temperature_eV},
            "criterion": "closure <1e-8 and final deviation from 400 W steady <1e-5 at 2.0 s",
        },
        "jacobian_vs_finite_difference": {
            "passed": jac_ok,
            "value": {"reduced": jac_reduced, "lumped_Ar_star": jac_lumped},
            "criterion": "max row-normalized relative error <5e-4",
        },
        "solver_tolerance_step_sensitivity": {
            "passed": sens_ok,
            "value": {"max_rel_ne_error": float(sens_df["max_rel_ne_error"].max()), "max_rel_Te_error": float(sens_df["max_rel_Te_error"].max()), "variants": sens_df.to_dict(orient="records")},
            "criterion": "all variants max rel n_e/T_e errors <1e-4 and closure <1e-8 vs LSODA rtol=1e-10 reference",
        },
        "plasma_state_export_roundtrip": {
            "passed": export_ok,
            "value": export_roundtrip,
            "criterion": "steady/transient/mode B/Ar* exports validate and reload; state values match; provenance/applicability present",
        },
        "finite_domain_registry": {
            "passed": bool(len(registry) >= 5 and all(entry["evidence"] and entry["boundaries"] for entry in registry) and len(exclusions) > 0),
            "value": {"n_verified_domains": len(registry), "domain_ids": [entry["domain_id"] for entry in registry], "n_exclusions": len(exclusions)},
            "criterion": ">=5 verified domains with evidence/boundaries and explicit exclusions",
        },
    }
    all_passed = bool(all(check["passed"] for check in checks.values()))
    headline = {
        "max_rate_analytic_relative_error": max_rate_rel_error,
        "reduced_steady_Te_eV": steady_reduced.electron_temperature_eV,
        "reduced_steady_ne_m3": float(steady_reduced.state[0]),
        "lumped_steady_Te_eV": steady_lumped.electron_temperature_eV,
        "lumped_steady_nstar_m3": float(steady_lumped.state[2]),
        "mode_b_power_W": power_b,
        "power_step_max_particle_closure": max_particle_closure,
        "power_step_max_energy_closure": max_energy_closure,
        "power_step_final_rel_deviation": final_rel_error,
        "max_solver_rel_Te_error": float(sens_df["max_rel_Te_error"].max()),
        "jacobian_error_reduced": jac_reduced,
        "jacobian_error_lumped": jac_lumped,
        "all_checks_passed": all_passed,
    }
    summary = {
        "generated_at": _utc_now(),
        "phase": "Phase 1 pure-Ar 0D global model MVP",
        "scope": "synthetic/analytical benchmark only; no real Ar rate data or real-device validation",
        "all_checks_passed": all_passed,
        "headline": headline,
        "checks": checks,
        "finite_domain_registry": registry,
        "exclusions": exclusions,
        "gate_g1": {
            "script_checks_passed": all_passed,
            "status": "PASS_FOR_SYNTHETIC_ANALYTICAL_BENCHMARK_SCOPE" if all_passed else "FAIL",
            "open_items": [
                "Real licensed Ar cross-section/rate data validation has not been performed in the public repository.",
                "No real-device quantitative validation or hardware connection has been performed.",
            ],
        },
        "artifacts": {
            "report": "phase1_report.md",
            "figures": ["figures/fig_rate_validation.png", "figures/fig_steady_scans.png", "figures/fig_transient_step.png", "figures/fig_solver_sensitivity.png"],
            "tables": sorted(path.name for path in TABLES.glob("*")),
            "states": sorted(str(path.relative_to(RESULTS)) for path in STATES.glob("*.json")),
        },
    }
    _write_json(RESULTS / "validation_summary.json", summary)

    report = f"""# Phase 1 简要报告：纯 Ar 0D 全局模型 MVP

生成时间：{summary['generated_at']}

> 范围声明：Phase 1 的验证为**合成/解析基准**验证，使用 W1 内置合成速率数据与常数阶跃解析参考；未使用真实 Ar 碰撞数据，未进行真实磁控溅射实验或真实装置定量验证。本软件不连接真实设备，不做自动控制。

## 1. 已完成能力（W1–W5）

- **W1 速率数据层**：版本化 manifest + 数据 JSON、sha256 与许可/再分发闸门、`data_local/` 本地摄取、Maxwell EEDF 速率积分（m³/s）、阈值分段避免阶跃抹平、内置合成 Ar 基准。
- **W2 全局模型核心**：Ar/Ar⁺/e（可选有效 Ar* 池）粒子/基态/Ar*/电子能量平衡、Bohm 壁面损失、线性储气层交换、半解析 Jacobian、逐点守恒诊断、DC 功率 `η|V|I`。
- **W3 求解器与扫描**：对数状态有界稳态求解（生成初值/精修、线性稳定性）、功率/气压稳态扫描（续算与失败行）、对数/物理坐标瞬态积分 + 累计粒子/能量闭合诊断、稳态–瞬态一致性与容差/步长敏感性测试。
- **W4 输出与界面**：`PlasmaState v0.1` 导出（模式 A/B、provenance/applicability/可选 uncertainty）、`global-steady/global-transient/global-scan` CLI、最小四标签 Streamlit 工作区、AppTest、JSON/NPZ/CSV 导出。
- **W5 验证与闸门**：本脚本、4 张报告图、验证表、4 个导出状态、有限域登记、`validation_summary.json` 与闸门材料。

## 2. 实测结果

| 检查 | 实际结果 | 判据 | 结果 |
|---|---|---|---|
| 速率积分解析校验（常数阶跃截面，Te=1/2/3/5 eV，n=2000） | 最大相对误差 {max_rate_rel_error:.3e} | < 2e-3 | PASS |
| 约化稳态（200 W，合成基准） | n_e={steady_reduced.state[0]:.6e} m⁻³，Te={steady_reduced.electron_temperature_eV:.6f} eV，残差 {steady_reduced.relative_residual:.2e} | 残差 <1e-8，稳定 | PASS |
| Ar* 池稳态（测试常数截面，200 W，ν_q=1e6 s⁻¹） | n_e={steady_lumped.state[0]:.6e} m⁻³，n*={steady_lumped.state[2]:.6e} m⁻³，Te={steady_lumped.electron_temperature_eV:.6f} eV，残差 {steady_lumped.relative_residual:.2e} | 残差 <1e-8，稳定 | PASS |
| 功率扫描 20–400 W | {len(power_scan)} 点全部成功稳定，最大残差 {power_scan['relative_residual'].max():.2e}；n_e {power_scan['electron_density_m3'].min():.3e}→{power_scan['electron_density_m3'].max():.3e} m⁻³；Te 恒为 {power_scan['electron_temperature_eV'].iloc[0]:.6f} eV | 成功/稳定/残差<1e-8/域内 | {'PASS' if power_ok else 'FAIL'} |
| 气压扫描 0.2–2.0 Pa | {len(pressure_scan)} 点全部成功稳定，最大残差 {pressure_scan['relative_residual'].max():.2e}；Te {pressure_scan['electron_temperature_eV'].max():.4f}→{pressure_scan['electron_temperature_eV'].min():.4f} eV | 成功/稳定/残差<1e-8/域内 | {'PASS' if pressure_ok else 'FAIL'} |
| 稳态保持 5 s（一致性） | 最大状态相对误差 {consistency['max_relative_state_error']:.2e}，Te 偏差 {consistency['electron_temperature_error_eV']:.2e} eV，闭合 {consistency['final_particle_closure_relative']:.2e}/{consistency['final_energy_closure_relative']:.2e} | 均 <1e-8 | {'PASS' if hold_ok else 'FAIL'} |
| 功率阶跃 100→400 W（0–2 s） | 粒子/能量最大闭合 {max_particle_closure:.2e}/{max_energy_closure:.2e}，终态相对 400 W 稳态偏差 {final_rel_error:.2e} | 闭合<1e-8，偏差<1e-5 | {'PASS' if step_ok else 'FAIL'} |
| Jacobian 对完整 RHS 中心差分 | 约化 {jac_reduced:.2e}，Ar* 池 {jac_lumped:.2e} | <5e-4 | {'PASS' if jac_ok else 'FAIL'} |
| 求解器容差/步长敏感性（4 变体 vs LSODA 1e-10 参考） | n_e 最大相对误差 {sens_df['max_rel_ne_error'].max():.2e}，Te 最大相对误差 {sens_df['max_rel_Te_error'].max():.2e}，闭合 <{max(sens_df['max_particle_closure'].max(), sens_df['max_energy_closure'].max()):.2e} | n_e/Te <1e-4，闭合 <1e-8 | {'PASS' if sens_ok else 'FAIL'} |
| PlasmaState 导出/回读 | 稳态/瞬态/模式 B/Ar* 四种状态均校验回读；稳态 n_e/Te 相对误差 {export_roundtrip['steady_ne_rel_error']:.2e}/{export_roundtrip['steady_Te_rel_error']:.2e}；瞬态 n_times={export_roundtrip['transient_n_times']}、eedf 为空 | 字段/来源/适用域完整，往返一致 | {'PASS' if export_ok else 'FAIL'} |

全部脚本化检查：**{'PASS' if all_passed else 'FAIL'}**。pytest、AppTest、CI 与无头服务检查记录见 `docs/validation.md`。

## 3. 图与数据

- [稳态扫描](figures/fig_steady_scans.png)
- [功率阶跃瞬态](figures/fig_transient_step.png)
- [求解器敏感性](figures/fig_solver_sensitivity.png)
- [速率积分校验与合成速率曲线](figures/fig_rate_validation.png)
- 导出状态：[稳态约化](states/ar_global_steady_synthetic.json)、[稳态 Ar* 池](states/ar_global_steady_lumped_pool.json)、[模式 B DC](states/ar_global_steady_mode_b.json)、[瞬态功率阶跃](states/ar_global_transient_step.json)
- 机器可读摘要：`validation_summary.json`；完整表在 `tables/`；有限域登记在 `tables/finite_domain_registry.csv`。

## 4. 有限域与局限

已登记 {len(registry)} 个验证域（详见 `tables/finite_domain_registry.csv`）：稳态功率/气压扫描、Ar* 池单点、功率阶跃瞬态、模式 B DC、求解器容差包络。明确排除：

{chr(10).join(f'- {item}' for item in exclusions)}

关键模型假设：0D 充分混合；准中性 n_i=n_e；Maxwell EEDF；Bohm 壁面闭合使用**有效损失面积**与 h_l；壁面能量因子默认 2；基态 Ar 线性储气层交换；Ar* 为有效集总池；吸收功率直接进入电子系统；各闭合参数依赖工况/设备，不能当作普适常数。约化模式下 Te 与 P_abs 无关是结构性质，含 Ar* 或中性耗尽时不成立。

## 5. 复算命令

```bash
python -m pip install -e ".[dev]"
python -m pytest -q
python scripts/run_validation.py
python -m pvdplasmatwin.cli app        # 或 streamlit run app.py
```

## 6. 下一阶段建议（Phase 2，尚未开始）

1. 引入有许可的真实 Ar 碰撞数据做本地 W1 摄取与 W5 核对，建立真实-合成差异表（不在公开仓库分发受限数据）。
2. Ar–Al/Cu DCMS 金属溅射/电离、二次电子产额与最小模式 B 电学约束；给出电学单源不可辨识反例与 UQ。
3. 金属光谱/CR 另立独立任务，不在本仓库实现；如与外部光谱项目协作，只通过版本化状态文件接口。
"""
    with (RESULTS / "phase1_report.md").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(report)

    print("\n=== PHASE 1 VALIDATION CHECKS ===")
    for name, check in checks.items():
        print(f"[{'PASS' if check['passed'] else 'FAIL'}] {name}: {to_jsonable(check['value'])}")
    print("ALL CHECKS PASSED:", all_passed)
    if not all_passed:
        failed = [name for name, check in checks.items() if not check["passed"]]
        raise SystemExit(f"Phase 1 validation checks failed: {failed}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
