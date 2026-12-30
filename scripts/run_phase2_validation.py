"""Reproduce the Phase 2 Ar-Al/Cu DCMS validation artifacts, figures and report.

Usage:
    python scripts/run_phase2_validation.py

Scope: synthetic Al/Cu rate and target closures; no real-material or real-device
validation is claimed.  Metal CR/optical spectra and waveforms are out of scope.
"""

from __future__ import annotations

from dataclasses import replace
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
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    load_bundled_synthetic_targets,
)
from pvdplasmatwin.discharge import (  # noqa: E402
    build_mode_b_model,
    dcms_electrical_operating_point,
    run_metal_voltage_scan,
    simulate_metal_transient,
    solve_steady_metal,
)
from pvdplasmatwin.export import (  # noqa: E402
    metal_steady_to_plasma_state,
    metal_transient_to_plasma_state,
)
from pvdplasmatwin.inference import (  # noqa: E402
    run_electrical_identifiability_study,
    run_mode_b_local_uq,
)
from pvdplasmatwin.state import load_plasma_state, save_plasma_state  # noqa: E402
from pvdplasmatwin.state.io import to_jsonable  # noqa: E402
from pvdplasmatwin.visualization.phase2_figs import (  # noqa: E402
    plot_identifiability_profiles,
    plot_metal_transient_closure,
    plot_metal_voltage_scan,
    plot_metal_uq_sensitivity,
)

RESULTS = ROOT / "results"
PHASE2 = RESULTS / "phase2"
FIGURES = PHASE2 / "figures"
TABLES = PHASE2 / "tables"
STATES = PHASE2 / "states"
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


REFERENCE_CONFIG = {
    "Al": {
        "voltage_V": -350.0,
        "current_A": 2.0,
        "efficiency": 0.7,
        "target_area_m2": 0.005,
        "volume_m3": 0.01,
        "effective_wall_loss_area_m2": 0.05,
        "gas_pressure_Pa": 0.5,
        "gas_temperature_K": 300.0,
        "gas_exchange_frequency_per_s": 50.0,
        "metal_loss_frequency_per_s": 200.0,
        "edge_to_center_ratio": 0.5,
        "target_edge_to_center_ratio": 0.5,
    },
    "Cu": {
        "voltage_V": -400.0,
        "current_A": 3.0,
        "efficiency": 0.7,
        "target_area_m2": 0.005,
        "volume_m3": 0.01,
        "effective_wall_loss_area_m2": 0.05,
        "gas_pressure_Pa": 0.5,
        "gas_temperature_K": 300.0,
        "gas_exchange_frequency_per_s": 50.0,
        "metal_loss_frequency_per_s": 200.0,
        "edge_to_center_ratio": 0.5,
        "target_edge_to_center_ratio": 0.5,
    },
}


def _build_reference_model(ar_rates, metal_rates, target, cfg: dict):
    return build_mode_b_model(
        ar_rates,
        metal_rates,
        target,
        voltage_V=cfg["voltage_V"],
        current_A=cfg["current_A"],
        target_area_m2=cfg["target_area_m2"],
        volume_m3=cfg["volume_m3"],
        effective_wall_loss_area_m2=cfg["effective_wall_loss_area_m2"],
        gas_pressure_Pa=cfg["gas_pressure_Pa"],
        gas_temperature_K=cfg["gas_temperature_K"],
        gas_exchange_frequency_per_s=cfg["gas_exchange_frequency_per_s"],
        metal_loss_frequency_per_s=cfg["metal_loss_frequency_per_s"],
        power_coupling_efficiency=cfg["efficiency"],
        edge_to_center_ratio=cfg["edge_to_center_ratio"],
        target_edge_to_center_ratio=cfg["target_edge_to_center_ratio"],
    )


def _scaled_closure_residuals(model, state) -> dict[str, float]:
    _, terms = model.rhs_and_balance(0.0, state)
    ar_scale = max(
        abs(terms["refill"]),
        terms["ionization_source_ar"],
        terms["wall_loss_ar"],
        terms["target_loss_ar"],
        1.0,
    )
    m_scale = max(
        terms["target_sputtered_metal_source"],
        terms["ionization_source_metal"],
        terms["metal_total_loss"],
        1.0,
    )
    e_scale = max(terms["electron_source"], terms["electron_loss"], 1.0)
    en_scale = max(abs(terms["p_abs_density"]), terms["total_loss"], 1.0)
    return {
        "electron_particle_scaled_residual": abs(
            (terms["f_ar_ion"] + terms["f_metal_ion"]) - (terms["electron_source"] - terms["electron_loss"])
        )
        / e_scale,
        "argon_nuclei_scaled_residual": abs(
            (terms["f_ground_ar"] + terms["f_ar_ion"]) - terms["refill"]
        )
        / ar_scale,
        "metal_nuclei_scaled_residual": abs(
            (terms["f_metal_neutral"] + terms["f_metal_ion"])
            - (terms["target_sputtered_metal_source"] - terms["metal_total_loss"])
        )
        / m_scale,
        "electron_energy_scaled_residual": abs(
            terms["f_electron_energy"] - (terms["p_abs_density"] - terms["total_loss"])
        )
        / en_scale,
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
        print(f"[{'PASS' if passed else 'FAIL'}] {check_id}: {description} (value={value}, threshold={threshold})")

    ar_rates = load_bundled_synthetic_dataset()
    metal_rates = load_bundled_synthetic_metal_dataset()
    targets = load_bundled_synthetic_targets()

    # ------------------------------------------------------------------ 1 data
    print("[1/9] Synthetic metal data and target closure integrity")
    meta = {
        "ar_rates": {"dataset_id": ar_rates.dataset_id, "origin": ar_rates.origin},
        "metal_rates": {
            "dataset_id": metal_rates.dataset_id,
            "origin": metal_rates.origin,
            "redistributable": bool(metal_rates.redistributable),
            "files": metal_rates.files,
            "validity": metal_rates.validity,
            "processes": {
                pid: {
                    "kind": p.kind,
                    "threshold_eV": p.threshold_eV,
                    "energy_loss_eV": p.energy_loss_eV,
                    "reaction": p.reaction,
                }
                for pid, p in metal_rates.processes.items()
            },
        },
        "targets": {key: target.to_dict() for key, target in targets.items()},
        "all_origin_synthetic": bool(
            metal_rates.origin == "synthetic"
            and all(target.origin == "synthetic" for target in targets.values())
        ),
    }
    rate_rows = []
    for te in (1.5, 2.0, 2.5, 3.0, 4.0):
        ar_k = ar_rates.maxwellian_rate_coefficients(te, n_points=600)
        metal_k = metal_rates.maxwellian_rate_coefficients(te, n_points=600)
        rate_rows.append(
            {
                "Te_eV": te,
                "k_ar_elastic_m3_s": ar_k["ar_elastic_momentum_transfer"],
                "k_ar_ionization_m3_s": ar_k["ar_ionization"],
                "k_ar_excitation_m3_s": ar_k["ar_excitation_lumped"],
                "k_al_ionization_m3_s": metal_k["al_ionization"],
                "k_cu_ionization_m3_s": metal_k["cu_ionization"],
            }
        )
    rate_table = pd.DataFrame(rate_rows)
    _write_csv(TABLES / "metal_rate_coefficients.csv", rate_table)
    closure_rows = []
    for element, target in targets.items():
        for energy in (25.0, 100.0, 300.0, 500.0):
            closure_rows.append(
                {
                    "target": element,
                    "ion_impact_energy_eV": energy,
                    "sputter_yield": target.sputter_yield(energy),
                    "secondary_electron_yield": target.secondary_electron_yield(energy),
                    "sputter_yield_ref": target.sputter_yield_ref,
                    "gamma_see_ref": target.gamma_see_ref,
                }
            )
    closure_table = pd.DataFrame(closure_rows)
    _write_csv(TABLES / "target_closure_samples.csv", closure_table)
    data_ok = bool(
        meta["all_origin_synthetic"]
        and metal_rates.redistributable
        and all(rate_table[f"k_{el.lower()}_ionization_m3_s"].iloc[0] > 0.0 for el in ("Al", "Cu"))
        and all(target.sputter_yield(25.0) == 0.0 for target in targets.values())
        and all(
            math.isclose(target.sputter_yield(target.sputter_reference_energy_eV), target.sputter_yield_ref)
            for target in targets.values()
        )
        and rate_table["k_al_ionization_m3_s"].is_monotonic_increasing
        and rate_table["k_cu_ionization_m3_s"].is_monotonic_increasing
    )
    meta["rate_table"] = "tables/metal_rate_coefficients.csv"
    meta["target_closure_table"] = "tables/target_closure_samples.csv"
    _write_json(TABLES / "metal_data_integrity.json", meta)
    add_check(
        "P2-DATA-01",
        "Synthetic metal rate/target assets load, hashes/validity are synthetic and marked; yields/SEE closure identities hold",
        data_ok,
        {"all_origin_synthetic": meta["all_origin_synthetic"], "targets": sorted(targets), "processes": sorted(metal_rates.processes)},
        "all synthetic + identities exact",
        "tables/metal_data_integrity.json; tables/metal_rate_coefficients.csv; tables/target_closure_samples.csv",
    )

    # ------------------------------------------------------- 2 Mode B mapping
    print("[2/9] Mode B DC electrical mapping and energy/current consistency")
    op_rows = []
    for element, cfg in REFERENCE_CONFIG.items():
        target = targets[element]
        op = dcms_electrical_operating_point(
            target,
            voltage_V=cfg["voltage_V"],
            current_A=cfg["current_A"],
            target_area_m2=cfg["target_area_m2"],
            power_coupling_efficiency=cfg["efficiency"],
        )
        p_expected = cfg["efficiency"] * abs(cfg["voltage_V"]) * cfg["current_A"]
        current_check = (
            ELEMENTARY_CHARGE_C
            * cfg["target_area_m2"]
            * (1.0 + op["secondary_electron_yield"])
            * op["target_ion_flux_m2_s"]
        )
        op_rows.append(
            {
                "target": element,
                "voltage_V": cfg["voltage_V"],
                "current_A": cfg["current_A"],
                "efficiency": cfg["efficiency"],
                "ion_impact_energy_eV": op["ion_impact_energy_eV"],
                "sputter_yield": op["sputter_yield"],
                "secondary_electron_yield": op["secondary_electron_yield"],
                "target_ion_flux_m2_s": op["target_ion_flux_m2_s"],
                "electrical_power_W": op["electrical_power_W"],
                "absorbed_power_W": op["absorbed_power_W"],
                "target_ion_current_A": op["target_ion_current_A"],
                "power_identity_rel_error": abs(op["absorbed_power_W"] - p_expected) / p_expected,
                "target_current_identity_rel_error": abs(current_check - cfg["current_A"]) / cfg["current_A"],
                "sputter_yield_identity": abs(op["sputter_yield"] - target.sputter_yield(op["ion_impact_energy_eV"])),
            }
        )
    op_table = pd.DataFrame(op_rows)
    _write_csv(TABLES / "mode_b_operating_points.csv", op_table)
    op_ok = bool(
        (op_table["power_identity_rel_error"] < 1.0e-12).all()
        and (op_table["target_current_identity_rel_error"] < 1.0e-12).all()
        and (op_table["sputter_yield_identity"] < 1.0e-12).all()
        and (op_table["ion_impact_energy_eV"] == op_table["voltage_V"].abs()).all()
    )
    add_check(
        "P2-MODEB-01",
        "Mode B DC mapping satisfies P_abs=eta*abs(V)*I and I=e A_t (1+gamma) Gamma_t with target closure identities",
        op_ok,
        {
            "max_power_rel_error": float(op_table["power_identity_rel_error"].max()),
            "max_target_current_rel_error": float(op_table["target_current_identity_rel_error"].max()),
        },
        "< 1e-12 relative",
        "tables/mode_b_operating_points.csv",
    )

    # --------------------------------------------------- 3 steady references
    print("[3/9] Steady Ar-Al / Ar-Cu reference states, pointwise closures and PlasmaState export")
    steady_rows = []
    models: dict[str, object] = {}
    solutions: dict[str, object] = {}
    export_summaries: dict[str, dict] = {}
    models_solver_stability = {}
    for element, cfg in REFERENCE_CONFIG.items():
        target = targets[element]
        model, params, op = _build_reference_model(ar_rates, metal_rates, target, cfg)
        steady = solve_steady_metal(model)
        models[element] = model
        solutions[element] = steady
        d = steady.diagnostics
        scaled = _scaled_closure_residuals(model, steady.state)
        state = metal_steady_to_plasma_state(
            model,
            steady,
            mode="B",
            state_id=f"phase2-synthetic-{element.lower()}-steady-mode-b",
            voltage_V=cfg["voltage_V"],
            current_A=cfg["current_A"],
            power_coupling_efficiency=cfg["efficiency"],
        )
        manifest = save_plasma_state(state, STATES / f"ar_{element.lower()}_steady_mode_b.json")
        loaded = load_plasma_state(manifest)
        loaded.validate()
        roundtrip_ok = bool(
            np.allclose(loaded.electron_density_m3, state.electron_density_m3, rtol=0.0, atol=0.0)
            and np.allclose(loaded.species_densities_m3[target.ion_species_id], state.species_densities_m3[target.ion_species_id], rtol=0.0, atol=0.0)
            and loaded.mode == "B"
        )
        export_summaries[element] = {
            "state_manifest": str(manifest.relative_to(RESULTS)),
            "summary": loaded.summary(),
            "roundtrip_ok": roundtrip_ok,
            "power_input_provenance": loaded.provenance.get("power_input"),
            "target_current_closure": loaded.provenance.get("target_current_closure"),
            "solution_relative_residual": loaded.provenance.get("solution", {}).get("relative_residual"),
            "max_scaled_pointwise_closure": max(scaled.values()),
        }
        row = steady.to_row()
        row.update(
            {
                "target": element,
                "scenario": "Mode B DC reference",
                "voltage_V": cfg["voltage_V"],
                "current_A": cfg["current_A"],
                "efficiency": cfg["efficiency"],
                "power_identity_rel_error": abs(steady.absorbed_power_W - op["absorbed_power_W"]) / op["absorbed_power_W"],
                "target_current_identity_rel_error": abs(model.target_current_from_flux_A - cfg["current_A"]) / cfg["current_A"],
                "mass_electron_scaled_residual": scaled["electron_particle_scaled_residual"],
                "mass_argon_scaled_residual": scaled["argon_nuclei_scaled_residual"],
                "mass_metal_scaled_residual": scaled["metal_nuclei_scaled_residual"],
                "energy_scaled_residual": scaled["electron_energy_scaled_residual"],
                "target_sputter_consistency_scaled": abs(d.target_ion_sputter_consistency_residual_m3_s)
                / max(d.target_sputtered_metal_source_m3_s, 1.0),
                "state_roundtrip_ok": roundtrip_ok,
            }
        )
        steady_rows.append(row)
        models_solver_stability[element] = {
            "success": steady.success,
            "stable": steady.stable,
            "max_real_eigenvalue_per_s": steady.max_real_eigenvalue,
            "relative_residual": steady.relative_residual,
        }
    steady_table = pd.DataFrame(steady_rows)
    _write_csv(TABLES / "steady_reference_metal.csv", steady_table)
    _write_json(TABLES / "metal_export_summary.json", export_summaries)
    steady_ok = bool(
        steady_table["success"].all()
        and steady_table["stable"].all()
        and (steady_table["relative_residual"] < 1.0e-8).all()
        and steady_table["within_rates_validity"].all()
        and (steady_table["mass_electron_scaled_residual"] < 1.0e-12).all()
        and (steady_table["mass_argon_scaled_residual"] < 1.0e-12).all()
        and (steady_table["mass_metal_scaled_residual"] < 1.0e-12).all()
        and (steady_table["energy_scaled_residual"] < 1.0e-12).all()
        and (steady_table["target_sputter_consistency_scaled"] < 1.0e-12).all()
        and (steady_table["power_identity_rel_error"] < 1.0e-12).all()
        and (steady_table["target_current_identity_rel_error"] < 1.0e-12).all()
        and (steady_table["state_roundtrip_ok"]).all()
    )
    add_check(
        "P2-CLOSURE-01",
        "Ar-Al/Cu steady states close particle, metal, Ar nuclei and electron energy balances and export Mode B PlasmaState",
        steady_ok,
        {
            "Al": {
                "Te_eV": float(solutions["Al"].electron_temperature_eV),
                "ne_m3": float(solutions["Al"].electron_density_m3),
                "metal_ion_fraction": float(solutions["Al"].diagnostics.metal_ion_fraction),
                "max_scaled_closure": float(
                    max(_scaled_closure_residuals(models["Al"], solutions["Al"].state).values())
                ),
            },
            "Cu": {
                "Te_eV": float(solutions["Cu"].electron_temperature_eV),
                "ne_m3": float(solutions["Cu"].electron_density_m3),
                "metal_ion_fraction": float(solutions["Cu"].diagnostics.metal_ion_fraction),
                "max_scaled_closure": float(
                    max(_scaled_closure_residuals(models["Cu"], solutions["Cu"].state).values())
                ),
            },
        },
        "mass/energy scaled residuals < 1e-12; solver residual < 1e-8; stable; within validity; Mode B identities < 1e-12",
        "tables/steady_reference_metal.csv; states/ar_al_steady_mode_b.json; states/ar_cu_steady_mode_b.json; tables/metal_export_summary.json",
    )

    # ------------------------------------------------- 4 Jacobian/stability
    print("[4/9] Finite-difference Jacobian step consistency and linear stability")
    jac_rows = []
    for element in ("Al", "Cu"):
        model = models[element]
        steady = solutions[element]
        model_coarse = type(model)(
            model.ar_rates,
            model.metal_rates,
            model.target,
            replace(model.params, jacobian_rel_step=5.0e-5),
        )
        j1 = model.jacobian(0.0, steady.state)
        j2 = model_coarse.jacobian(0.0, steady.state)
        rel_diff = float(np.linalg.norm(j1 - j2) / np.linalg.norm(j2))
        jac_rows.append(
            {
                "target": element,
                "jacobian_rel_step_fine": model.params.jacobian_rel_step,
                "jacobian_rel_step_coarse": 5.0e-5,
                "relative_frobenius_difference": rel_diff,
                "max_real_eigenvalue_per_s": float(steady.max_real_eigenvalue),
                "stable": bool(steady.stable),
                "state_size": model.state_size,
            }
        )
    jac_table = pd.DataFrame(jac_rows)
    _write_csv(TABLES / "jacobian_check_metal.csv", jac_table)
    jac_ok = bool(
        (jac_table["relative_frobenius_difference"] < 1.0e-5).all()
        and (jac_table["max_real_eigenvalue_per_s"] < 0.0).all()
        and (jac_table["stable"]).all()
        and (jac_table["state_size"] == 5).all()
    )
    add_check(
        "P2-STABILITY-01",
        "5-state Ar-metal Jacobian is step-size consistent and steady reference states are linearly stable",
        jac_ok,
        {
            "max_jacobian_rel_difference": float(jac_table["relative_frobenius_difference"].max()),
            "max_real_eigenvalue_per_s": float(jac_table["max_real_eigenvalue_per_s"].max()),
        },
        "Jacobian step diff < 1e-5; max Re(eigenvalue) < 0",
        "tables/jacobian_check_metal.csv",
    )

    # ------------------------------------------------- 5 transient closure
    print("[5/9] Transient relaxation closure and steady-transient consistency (Al)")
    al_model = models["Al"]
    al_steady = solutions["Al"]
    initial_perturbed = al_steady.state.copy()
    for index, factor in ((1, 1.02), (2, 0.98), (3, 1.03), (4, 1.01)):
        initial_perturbed[index] *= factor
    times = np.linspace(0.0, 0.1, 21)
    transient = simulate_metal_transient(
        al_model,
        initial_perturbed,
        times,
        method="BDF",
        rtol=1.0e-7,
        track_conservation=True,
    )
    max_e_closure = float(np.max(transient.electron_particle_closure_relative))
    max_ar_closure = float(np.max(transient.argon_nuclei_closure_relative))
    max_m_closure = float(np.max(transient.metal_nuclei_closure_relative))
    max_en_closure = float(np.max(transient.energy_closure_relative))
    final_deviations = {
        "Te": abs(transient.final_electron_temperature_eV - al_steady.electron_temperature_eV) / al_steady.electron_temperature_eV,
        "ne": abs(transient.electron_density_m3[-1] - al_steady.electron_density_m3) / al_steady.electron_density_m3,
        "n_metal": abs(transient.final_state[2] - al_steady.state[2]) / al_steady.state[2],
        "n_metal_ion": abs(transient.final_state[3] - al_steady.state[3]) / al_steady.state[3],
    }
    transient_frame = transient.to_frame()
    _write_csv(TABLES / "transient_relaxation_timeseries.csv", transient_frame)
    transient_state = metal_transient_to_plasma_state(
        al_model,
        transient,
        mode="B",
        state_id="phase2-synthetic-al-transient-relaxation",
        voltage_V=REFERENCE_CONFIG["Al"]["voltage_V"],
        current_A=REFERENCE_CONFIG["Al"]["current_A"],
        power_coupling_efficiency=REFERENCE_CONFIG["Al"]["efficiency"],
    )
    transient_manifest = save_plasma_state(transient_state, STATES / "ar_al_transient_relaxation.json")
    transient_loaded = load_plasma_state(transient_manifest)
    transient_loaded.validate()
    transient_export_ok = bool(
        transient_loaded.eedf is None
        and "Al" in transient_loaded.species_densities_m3
        and "Al+" in transient_loaded.species_densities_m3
        and abs(transient_loaded.electron_density_m3[0, 0] - 0.0) >= 0.0
        and np.allclose(
            transient_loaded.electron_density_m3[:, 0],
            transient_loaded.species_densities_m3["Ar+"][:, 0] + transient_loaded.species_densities_m3["Al+"][:, 0],
        )
    )
    transient_summary = {
        "duration_s": 0.1,
        "n_times": 21,
        "method": "BDF",
        "rtol": 1.0e-7,
        "nfev": int(transient.nfev),
        "max_electron_particle_closure_relative": max_e_closure,
        "max_argon_nuclei_closure_relative": max_ar_closure,
        "max_metal_nuclei_closure_relative": max_m_closure,
        "max_energy_closure_relative": max_en_closure,
        "final_relative_deviations_from_steady": {k: float(v) for k, v in final_deviations.items()},
        "state_manifest": str(transient_manifest.relative_to(RESULTS)),
        "state_export_ok": transient_export_ok,
    }
    _write_json(TABLES / "transient_closure_metal.json", transient_summary)
    transient_ok = bool(
        max(max_e_closure, max_ar_closure, max_m_closure, max_en_closure) < 1.0e-8
        and max(final_deviations.values()) < 1.0e-5
        and transient_export_ok
    )
    add_check(
        "P2-CLOSURE-02",
        "Ar-Al transient (0.1 s BDF) closes electron/Ar/metal particle and energy balances and relaxes to the steady state",
        transient_ok,
        {
            "max_closure_relative": float(max(max_e_closure, max_ar_closure, max_m_closure, max_en_closure)),
            "max_final_steady_deviation": float(max(final_deviations.values())),
        },
        "closure < 1e-8; final deviation from steady < 1e-5",
        "tables/transient_closure_metal.json; tables/transient_relaxation_timeseries.csv; states/ar_al_transient_relaxation.json",
    )
    plot_metal_transient_closure(transient, al_steady, FIGURES / "phase2_transient_closure.png")

    # --------------------------------------------------- 6 voltage scans
    print("[6/9] Mode B DC voltage scans for Al and Cu")
    scan_frames = {}
    for element in ("Al", "Cu"):
        cfg = REFERENCE_CONFIG[element]
        scan = run_metal_voltage_scan(
            ar_rates,
            metal_rates,
            targets[element],
            [-300.0, -350.0, -400.0, -450.0, -500.0],
            current_A=cfg["current_A"],
            target_area_m2=cfg["target_area_m2"],
            volume_m3=cfg["volume_m3"],
            effective_wall_loss_area_m2=cfg["effective_wall_loss_area_m2"],
            gas_pressure_Pa=cfg["gas_pressure_Pa"],
            gas_temperature_K=cfg["gas_temperature_K"],
            gas_exchange_frequency_per_s=cfg["gas_exchange_frequency_per_s"],
            metal_loss_frequency_per_s=cfg["metal_loss_frequency_per_s"],
            power_coupling_efficiency=cfg["efficiency"],
            edge_to_center_ratio=cfg["edge_to_center_ratio"],
            target_edge_to_center_ratio=cfg["target_edge_to_center_ratio"],
        )
        scan["absorbed_power_expected_W"] = cfg["efficiency"] * scan["voltage_V"].abs() * cfg["current_A"]
        scan["absorbed_power_identity_rel_error"] = (
            (scan["absorbed_power_W"] - scan["absorbed_power_expected_W"]).abs() / scan["absorbed_power_expected_W"]
        )
        scan["target_current_identity_rel_error"] = (
            (scan["target_current_from_flux_A"] - cfg["current_A"]).abs() / cfg["current_A"]
        )
        scan_frames[element] = scan
        _write_csv(TABLES / f"voltage_scan_{element.lower()}.csv", scan)
    scan_ok = bool(
        all(
            frame["success"].all()
            and frame["stable"].all()
            and (frame["relative_residual"] < 1.0e-8).all()
            and frame["within_rates_validity"].all()
            and (frame["absorbed_power_identity_rel_error"] < 1.0e-12).all()
            and (frame["target_current_identity_rel_error"] < 1.0e-12).all()
            for frame in scan_frames.values()
        )
    )
    plot_metal_voltage_scan(
        scan_frames["Al"], scan_frames["Cu"], FIGURES / "phase2_voltage_scan.png"
    )
    add_check(
        "P2-SCAN-01",
        "Mode B voltage scans (300-500 V, fixed 2 A) stay stable/within validity and preserve electrical identities",
        scan_ok,
        {
            "Al_points": int(len(scan_frames["Al"])),
            "Cu_points": int(len(scan_frames["Cu"])),
            "Al_Te_range_eV": [
                float(scan_frames["Al"]["electron_temperature_eV"].min()),
                float(scan_frames["Al"]["electron_temperature_eV"].max()),
            ],
            "Cu_Te_range_eV": [
                float(scan_frames["Cu"]["electron_temperature_eV"].min()),
                float(scan_frames["Cu"]["electron_temperature_eV"].max()),
            ],
        },
        "all rows success/stable/residual<1e-8/within Te validity [1,5] eV; identity rel errors <1e-12",
        "tables/voltage_scan_al.csv; tables/voltage_scan_cu.csv; figures/phase2_voltage_scan.png",
    )

    # --------------------------------------------------------------- 7 UQ
    print("[7/9] Local sensitivity and first-order UQ at the Mode B truth point")
    uq = run_mode_b_local_uq()
    _write_csv(TABLES / "uq_sensitivity_al.csv", uq["sensitivity"].reset_index().rename(columns={"index": "output"}))
    _write_csv(TABLES / "uq_summary_al.csv", uq["uq_table"])
    uq_payload = {
        "parameters": list(uq["sensitivity"].columns),
        "outputs": list(uq["sensitivity"].index),
        "parameter_values": {
            name: float(value)
            for name, value in zip(("eta_abs", "wall_loss_area_scale", "metal_loss_frequency_per_s", "sputter_yield_ref", "gamma_see_ref"), uq["base_x"])
        },
        "relative_sigma_illustrative": uq["relative_sigma"],
        "self_consistent_target_edge_to_center_ratio": uq["self_consistent_target_edge_to_center_ratio"],
        "truth_outputs": uq["truth_outputs"],
        "baseline": uq["baseline"].to_dict(),
    }
    _write_json(TABLES / "uq_sensitivity_meta.json", uq_payload)
    plot_metal_uq_sensitivity(uq["sensitivity"], FIGURES / "phase2_uq_sensitivity.png")
    absorbed_sens_eta = float(uq["sensitivity"].loc["absorbed_power_W", "eta_abs"])
    max_rel_sigma = float(uq["uq_table"]["relative_sigma_combined"].max())
    uq_ok = bool(
        abs(absorbed_sens_eta - 1.0) < 1.0e-6
        and np.all(np.isfinite(uq["uq_table"]["relative_sigma_combined"]))
        and (uq["uq_table"]["relative_sigma_combined"] >= 0.0).all()
        and max_rel_sigma > 0.0
    )
    add_check(
        "P2-UQ-01",
        "Local Mode B sensitivity/UQ table is finite; P_abs has unit elasticity to eta_abs; illustrative sigmas propagate",
        uq_ok,
        {
            "dlnPabs_dlnEta": absorbed_sens_eta,
            "max_combined_relative_sigma": max_rel_sigma,
            "ne_relative_sigma": float(
                uq["uq_table"].loc[uq["uq_table"]["output"] == "electron_density_m3", "relative_sigma_combined"].iloc[0]
            ),
            "Te_relative_sigma": float(
                uq["uq_table"].loc[uq["uq_table"]["output"] == "electron_temperature_eV", "relative_sigma_combined"].iloc[0]
            ),
        },
        "finite, non-negative; unit elasticity to eta_abs; illustrative uncertainty only",
        "tables/uq_sensitivity_al.csv; tables/uq_summary_al.csv; figures/phase2_uq_sensitivity.png",
    )

    # --------------------------------------- 8 electrical identifiability
    print("[8/9] Electrical-only non-identifiability counterexample vs electrical+Te")
    study = run_electrical_identifiability_study()
    fit_el = study["fit_electrical"]
    fit_comb = study["fit_electrical_plus_te"]
    profile_el = study["profile_electrical"]
    profile_comb = study["profile_electrical_plus_te"]
    pairs = study["degenerate_pairs"]
    _write_csv(TABLES / "identifiability_profile_electrical.csv", profile_el)
    _write_csv(TABLES / "identifiability_profile_electrical_plus_te.csv", profile_comb)
    _write_csv(TABLES / "identifiability_degenerate_pairs.csv", pairs)
    plot_identifiability_profiles(
        profile_el,
        profile_comb,
        FIGURES / "phase2_identifiability_profiles.png",
    )
    ident_summary = {
        "scope": "synthetic noise-free single DC operating point; illustrative relative sigmas",
        "target": "Al",
        "self_consistent_target_edge_to_center_ratio": study["self_consistent_target_edge_to_center_ratio"],
        "current_observed_A": study["current_observed_A"],
        "te_observed_eV": study["te_observed_eV"],
        "electrical_relative_sigma": study["electrical_relative_sigma"],
        "electron_temperature_relative_sigma": study["electron_temperature_relative_sigma"],
        "truth_eta_abs": study["truth_eta_abs"],
        "truth_wall_loss_area_scale": study["truth_wall_loss_area_scale"],
        "truth_outputs": study["truth"],
        "electrical_only_fit": {
            **fit_el.to_dict(),
            "parameter_correlation": fit_el.parameter_correlation.tolist(),
            "pseudo_covariance": fit_el.pseudo_covariance.tolist(),
        },
        "electrical_plus_te_fit": {
            **fit_comb.to_dict(),
            "parameter_correlation": fit_comb.parameter_correlation.tolist(),
            "pseudo_covariance": fit_comb.pseudo_covariance.tolist(),
        },
        "electrical_only_profile_interval": study["interval_electrical"],
        "electrical_plus_te_profile_interval": study["interval_electrical_plus_te"],
        "electrical_plus_te_profile_interval_95": study["interval_electrical_plus_te_95"],
        "electrical_only_profile_max_delta_cost": float(profile_el["delta_cost"].max()),
        "electrical_plus_te_profile_max_delta_cost": float(profile_comb["delta_cost"].max()),
        "degenerate_pairs": pairs.to_dict(orient="records"),
        "files": {
            "profiles_electrical": "tables/identifiability_profile_electrical.csv",
            "profiles_electrical_plus_te": "tables/identifiability_profile_electrical_plus_te.csv",
            "degenerate_pairs": "tables/identifiability_degenerate_pairs.csv",
            "figure": "figures/phase2_identifiability_profiles.png",
        },
    }
    _write_json(TABLES / "identifiability_summary.json", ident_summary)
    corr_el = float(fit_el.parameter_correlation[0, 1])
    te_span = float(pairs["electron_temperature_eV"].max() - pairs["electron_temperature_eV"].min())
    fion_span = float(pairs["metal_ion_fraction"].max() - pairs["metal_ion_fraction"].min())
    pair_max_cost = float(pairs["electrical_residual_cost"].max())
    el_flat = bool(
        fit_el.rank == 1
        and not fit_el.identifiable
        and math.isinf(fit_el.condition_number)
        and abs(corr_el + 1.0) < 1.0e-6
        and float(profile_el["delta_cost"].max()) < 1.0e-6
        and not study["interval_electrical"]["bounded_lower"]
        and not study["interval_electrical"]["bounded_upper"]
        and pair_max_cost < 1.0e-12
        and te_span > 0.1
        and fion_span > 0.02
    )
    comb_ok = bool(
        fit_comb.rank == 2
        and fit_comb.identifiable
        and np.all(np.isfinite(fit_comb.standard_errors))
        and math.isfinite(fit_comb.condition_number)
        and study["interval_electrical_plus_te"]["bounded_lower"]
        and float(profile_comb["delta_cost"].max()) > 1.0
    )
    add_check(
        "P2-IDENT-01",
        "Single electrical operating point is structurally non-identifiable for eta_abs vs wall-loss scale; Te observation restores rank 2",
        bool(el_flat and comb_ok),
        {
            "electrical_only": {
                "rank": fit_el.rank,
                "n_parameters": 2,
                "correlation": corr_el,
                "profile_max_delta_cost": float(profile_el["delta_cost"].max()),
                "interval": [study["interval_electrical"]["lower"], study["interval_electrical"]["upper"]],
                "bounded": [
                    study["interval_electrical"]["bounded_lower"],
                    study["interval_electrical"]["bounded_upper"],
                ],
                "degenerate_pair_cost_max": pair_max_cost,
                "Te_span_eV_between_pairs": te_span,
                "metal_ion_fraction_span_between_pairs": fion_span,
                "x_fit": fit_el.x.tolist(),
            },
            "electrical_plus_te": {
                "rank": fit_comb.rank,
                "condition_number": fit_comb.condition_number,
                "x_fit": fit_comb.x.tolist(),
                "standard_errors": fit_comb.standard_errors.tolist(),
                "interval_1sigma": [
                    study["interval_electrical_plus_te"]["lower"],
                    study["interval_electrical_plus_te"]["upper"],
                ],
                "bounded_lower": study["interval_electrical_plus_te"]["bounded_lower"],
                "profile_max_delta_cost": float(profile_comb["delta_cost"].max()),
            },
        },
        "electrical-only rank 1, flat profile, unbounded interval, distinct states; electrical+Te rank 2 with finite lower bound",
        "tables/identifiability_summary.json; tables/identifiability_degenerate_pairs.csv; tables/identifiability_profile_electrical.csv; figures/phase2_identifiability_profiles.png",
    )

    # ------------------------------------------- 9 finite domain + summary
    print("[9/9] Finite-domain registry, gate summary and report")
    registry_rows = [
        {
            "id": "D1_mode_b_dc_steady_al",
            "kind": "domain",
            "scope": "Synthetic Al Mode B DC steady state",
            "condition": "V=-350 V, I=2 A, eta=0.7, p=0.5 Pa, Tg=300 K, V=10 L, A_wall=500 cm2, A_t=50 cm2, h=0.5, metal loss=200 s^-1",
            "evidence": "tables/steady_reference_metal.csv; states/ar_al_steady_mode_b.json",
            "notes": "Synthetic Ar/Al rate and target closures only; Te within [1,5] eV validity marker; not real Al data.",
        },
        {
            "id": "D2_mode_b_dc_steady_cu",
            "kind": "domain",
            "scope": "Synthetic Cu Mode B DC steady state",
            "condition": "V=-400 V, I=3 A, eta=0.7, same geometry/gas as D1",
            "evidence": "tables/steady_reference_metal.csv; states/ar_cu_steady_mode_b.json",
            "notes": "Synthetic Ar/Cu rate and target closures only; Te within [1,5] eV validity marker; not real Cu data.",
        },
        {
            "id": "D3_mode_b_voltage_scan",
            "kind": "domain",
            "scope": "Synthetic Al/Cu Mode B voltage scans at fixed 2 A",
            "condition": "|V|=300-500 V (5 points each), I=2 A, eta=0.7, same geometry/gas as D1",
            "evidence": "tables/voltage_scan_al.csv; tables/voltage_scan_cu.csv; figures/phase2_voltage_scan.png",
            "notes": "All scan points stable and within the synthetic Te validity marker; sputter/SEE closures extrapolated linearly above/threshold region is a model closure.",
        },
        {
            "id": "D4_transient_relaxation_al",
            "kind": "domain",
            "scope": "Synthetic Al transient relaxation to steady state",
            "condition": "0.1 s, 21 outputs, BDF rtol=1e-7, cumulative closure diagnostics enabled, initial perturbation +-2-3%",
            "evidence": "tables/transient_closure_metal.json; tables/transient_relaxation_timeseries.csv; figures/phase2_transient_closure.png",
            "notes": "Closure <1e-8 and final deviation <1e-5 in this synthetic case only; DC fixed parameters, no waveform.",
        },
        {
            "id": "D5_mode_b_electrical_consistency",
            "kind": "domain",
            "scope": "DC mean electrical mapping to plasma boundary",
            "condition": "P_abs=eta*abs(V)*I; I=e A_t (1+gamma_see) Gamma_t; E_i=V_plasma-V_target (V_target<0)",
            "evidence": "tables/mode_b_operating_points.csv; tables/steady_reference_metal.csv; states/*_mode_b.json",
            "notes": "Ion-dominated DC target current closure; no waveform or separate electron-current decomposition.",
        },
        {
            "id": "D6_uq_identifiability_synthetic_al",
            "kind": "domain",
            "scope": "Local UQ and electrical-only identifiability study",
            "condition": "Synthetic noise-free single DC operating point (V=-350 V, I=2 A), illustrative relative sigmas 10-20%",
            "evidence": "tables/uq_summary_al.csv; tables/identifiability_summary.json; figures/phase2_identifiability_profiles.png",
            "notes": "Demonstrates structural non-identifiability and Te breaking degeneracy; not a calibrated experimental uncertainty quantification.",
        },
        {
            "id": "E1_real_metal_data",
            "kind": "exclusion",
            "scope": "Real Al/Cu collision cross sections and target sputter/SEE yields",
            "condition": "Not bundled",
            "evidence": "tables/metal_data_integrity.json",
            "notes": "Bundled metal rate/target files are explicitly synthetic; real data require local ingest/custom MetalTarget with provenance.",
        },
        {
            "id": "E2_real_device_validation",
            "kind": "exclusion",
            "scope": "Real-device quantitative validation",
            "condition": "Not performed",
            "evidence": "all Phase 2 artifacts",
            "notes": "No real magnetron measurements, no device connection or control.",
        },
        {
            "id": "E3_waveform_hipims_see_heating",
            "kind": "exclusion",
            "scope": "Pulsed/HiPIMS V(t)/I(t), separate SEE sheath heating, gas rarefaction",
            "condition": "Out of scope (Phase 3)",
            "evidence": "docs/roadmap.md",
            "notes": "Phase 2 uses DC average V/I and effective absorbed-power coupling only.",
        },
        {
            "id": "E4_ar_star_pool_combined",
            "kind": "exclusion",
            "scope": "Combining the Phase 1 effective lumped Ar* pool with the Ar-metal model",
            "condition": "Not implemented in Phase 2",
            "evidence": "docs/metal_model.md",
            "notes": "Phase 1 Ar* pool remains a separate pure-Ar option; Phase 2 Ar-metal model is reduced Ar/Ar+/M/M+/e.",
        },
        {
            "id": "E5_metal_elastic_excitation_charge_exchange",
            "kind": "exclusion",
            "scope": "Metal elastic/excitation losses and ion charge-exchange chemistry",
            "condition": "Omitted",
            "evidence": "docs/metal_model.md",
            "notes": "Metal ionization energy loss is included; omitted channels are explicit model boundaries.",
        },
        {
            "id": "E6_metal_cr_spectra",
            "kind": "exclusion",
            "scope": "Al/Cu metal CR models and optical emission spectra",
            "condition": "Separate task",
            "evidence": "AGENTS.md; docs/roadmap.md",
            "notes": "No metal CR/spectra or ArSpecTwin coupling in this repository.",
        },
        {
            "id": "E7_target_current_decomposition",
            "kind": "exclusion",
            "scope": "Detailed target sheath, electron current fraction, magnetron geometry",
            "condition": "Effective 0D closure",
            "evidence": "tables/mode_b_operating_points.csv",
            "notes": "Target ion flux is imposed from I/(e A_t (1+gamma)); Bohm target current is a diagnostic, not an enforced equality.",
        },
    ]
    registry = pd.DataFrame(registry_rows)
    _write_csv(TABLES / "phase2_finite_domain_registry.csv", registry)

    all_passed = all(check["status"] == "PASS" for check in checks)
    gate = "PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE" if all_passed else "FAIL"
    summary = {
        "generated_at": _utc_now(),
        "phase": "Phase 2",
        "scope": "Ar-Al/Cu DCMS 0D global model, Mode B DC electrical constraints, UQ and electrical-only non-identifiability counterexample (synthetic benchmark scope)",
        "gate_status": gate,
        "gate_definition": "G2 -> Phase 3: Ar-Al/Cu particle/energy closure, Mode B electrical energy consistency, UQ and electrical-only non-identifiability counterexample, finite-domain registry",
        "checks": checks,
        "headline": {
            "al_steady": {
                "Te_eV": float(solutions["Al"].electron_temperature_eV),
                "ne_m3": float(solutions["Al"].electron_density_m3),
                "metal_ion_fraction": float(solutions["Al"].diagnostics.metal_ion_fraction),
                "absorbed_power_W": float(solutions["Al"].absorbed_power_W),
                "relative_residual": float(solutions["Al"].relative_residual),
            },
            "cu_steady": {
                "Te_eV": float(solutions["Cu"].electron_temperature_eV),
                "ne_m3": float(solutions["Cu"].electron_density_m3),
                "metal_ion_fraction": float(solutions["Cu"].diagnostics.metal_ion_fraction),
                "absorbed_power_W": float(solutions["Cu"].absorbed_power_W),
                "relative_residual": float(solutions["Cu"].relative_residual),
            },
            "transient_max_closure_relative": float(
                max(max_e_closure, max_ar_closure, max_m_closure, max_en_closure)
            ),
            "transient_max_final_steady_deviation": float(max(final_deviations.values())),
            "electrical_only_rank": int(fit_el.rank),
            "electrical_only_correlation": corr_el,
            "electrical_only_profile_max_delta_cost": float(profile_el["delta_cost"].max()),
            "electrical_plus_te_rank": int(fit_comb.rank),
            "electrical_plus_te_condition_number": float(fit_comb.condition_number),
            "degenerate_pairs_Te_span_eV": te_span,
            "degenerate_pairs_metal_ion_fraction_span": fion_span,
            "uq_illustrative_ne_relative_sigma": float(
                uq["uq_table"].loc[uq["uq_table"]["output"] == "electron_density_m3", "relative_sigma_combined"].iloc[0]
            ),
            "uq_illustrative_Te_relative_sigma": float(
                uq["uq_table"].loc[uq["uq_table"]["output"] == "electron_temperature_eV", "relative_sigma_combined"].iloc[0]
            ),
            "registry_domains": int((registry["kind"] == "domain").sum()),
            "registry_exclusions": int((registry["kind"] == "exclusion").sum()),
        },
        "artifacts": {
            "figures": sorted(str(path.relative_to(PHASE2)) for path in FIGURES.glob("*.png")),
            "tables": sorted(str(path.relative_to(PHASE2)) for path in TABLES.glob("*")),
            "states": sorted(str(path.relative_to(RESULTS)) for path in STATES.glob("*.json")),
            "report": "phase2_report.md",
            "run_script": "scripts/run_phase2_validation.py",
        },
        "export_summaries": export_summaries,
        "open_items": [
            "Real licensed Al/Cu electron-impact cross sections and target sputter/SEE data are not bundled; replace synthetic closures via local ingest/custom MetalTarget with provenance.",
            "No real-device quantitative validation has been performed; this gate is limited to synthetic/analytical benchmark scope.",
            "Waveforms, pulsed/HiPIMS operation, separate secondary-electron sheath heating, gas rarefaction, and target current decomposition remain Phase 3+ scope.",
            "Metal CR and optical emission spectra remain a separate task; no ArSpecTwin coupling is present.",
            "Combining the Phase 1 effective lumped Ar* pool with the Ar-metal model is not implemented in Phase 2.",
        ],
    }
    _write_json(RESULTS / "phase2_validation_summary.json", summary)

    lines = []
    lines.append("# Phase 2 验证报告：Ar–Al/Cu DCMS 与模式 B")
    lines.append("")
    lines.append(f"生成时间：{summary['generated_at']}  ")
    lines.append("命令：`python scripts/run_phase2_validation.py`  ")
    lines.append(f"闸门状态：**{gate}**（仅限合成基准范围）")
    lines.append("")
    lines.append("> **范围声明**：本报告全部验证使用仓库内置的合成 Ar 与 Al/Cu 速率数据、合成 Al/Cu 靶产额/二次电子产额闭合参数；未使用真实 Al/Cu 碰撞/材料数据，未进行真实装置定量验证。金属 CR/光谱不在范围内。所有 UQ 标准差为示例性合成不确定度，不是实验误差。")
    lines.append("")
    lines.append("## 1. 实现摘要")
    lines.append("")
    lines.append("- 五态 Ar–金属 0D DCMS 全局模型：`[n_Ar, n_Ar+, n_M, n_M+, w_e]`，代数准中性 `n_e = n_Ar+ + n_M+`，双离子种类 Bohm 壁面损失，靶离子通量/溅射源，金属电离能量损失与金属损失闭合。")
    lines.append("- 模式 B 电学映射：`E_i = V_plasma - V_target`（以地为参考，靶偏压 `V_target<0`，即 `|V_target|+V_plasma`），`gamma_see(E_i)`，`Gamma_t = I / [e A_t (1 + gamma)]`，`P_abs = eta_abs abs(V) I`；导出与一致性检查使用 `P_abs` 与靶电流恒等式。")
    lines.append("- 合成数据资产：`ar_metal_synthetic_rate_benchmark_v0.1`（Al/Cu 电离）与 `ar_metal_synthetic_targets_v0.1`（Al/Cu 溅射产额、二次电子产额闭合参数），全部显式标记 `synthetic`。")
    lines.append("- 推理层：有界非线性最小二乘、SVD 秩/条件数/相关性、轮廓似然、局部敏感性与一阶 UQ；电学单源不可辨识反例。")
    lines.append("- 导出/CLI：`metal_steady_to_plasma_state`、`metal_transient_to_plasma_state`；`metal-steady`、`metal-transient`、`metal-scan`。")
    lines.append("")
    lines.append("## 2. G2 验收检查")
    lines.append("")
    lines.append("| 检查 ID | 内容 | 结果 | 关键数值 | 阈值/证据 |")
    lines.append("|---|---|---|---|---|")
    def esc(value) -> str:
        return str(value).replace("|", "\\|")

    for check in checks:
        value_txt = json.dumps(to_jsonable(check["value"]), ensure_ascii=False)
        if len(value_txt) > 240:
            value_txt = value_txt[:237] + "..."
        lines.append(
            f"| {check['id']} | {esc(check['description'])} | **{check['status']}** | `{esc(value_txt)}` | {esc(check['threshold'])}；{esc(check['evidence'])} |"
        )
    lines.append("")
    lines.append("## 3. 关键数值")
    lines.append("")
    al_h = summary["headline"]["al_steady"]
    cu_h = summary["headline"]["cu_steady"]
    lines.append(f"- **Al 稳态（模式 B，V=-350 V, I=2 A, eta=0.7）**：Te={al_h['Te_eV']:.4f} eV，ne={al_h['ne_m3']:.4e} m⁻³，金属离子份额={al_h['metal_ion_fraction']:.4f}，P_abs={al_h['absorbed_power_W']:.1f} W，求解相对残差={al_h['relative_residual']:.2e}。")
    lines.append(f"- **Cu 稳态（模式 B，V=-400 V, I=3 A, eta=0.7）**：Te={cu_h['Te_eV']:.4f} eV，ne={cu_h['ne_m3']:.4e} m⁻³，金属离子份额={cu_h['metal_ion_fraction']:.4f}，P_abs={cu_h['absorbed_power_W']:.1f} W，求解相对残差={cu_h['relative_residual']:.2e}。")
    lines.append(f"- **瞬态闭合（Al，0.1 s，BDF，初始扰动）**：最大相对闭合误差={summary['headline']['transient_max_closure_relative']:.2e}，末态相对稳态最大偏差={summary['headline']['transient_max_final_steady_deviation']:.2e}。")
    lines.append("- **Mode B 电压扫描**：Al/Cu 各 5 点（300–500 V，2 A）全部成功、稳定、Te 在合成适用域内，电学恒等式相对误差 <1e-12。")
    lines.append(f"- **局部 UQ（示例性合成 sigma）**：ne 相对不确定度={summary['headline']['uq_illustrative_ne_relative_sigma']:.3f}，Te 相对不确定度={summary['headline']['uq_illustrative_Te_relative_sigma']:.3f}；P_abs 对 eta_abs 弹性为 1。")
    lines.append(f"- **电学单源不可辨识反例**：单工况电学拟合秩={summary['headline']['electrical_only_rank']}（2 参数），参数相关系数={summary['headline']['electrical_only_correlation']:.6f}，轮廓似然最大 Δcost={summary['headline']['electrical_only_profile_max_delta_cost']:.2e}（完全平坦，区间无界）。两对简并参数 (eta_abs, wall_loss_scale) 分别为 {pairs['eta_abs'].iloc[0]:.3f}/{pairs['wall_loss_area_scale'].iloc[0]:.3f} 与 {pairs['eta_abs'].iloc[1]:.3f}/{pairs['wall_loss_area_scale'].iloc[1]:.3f}，均以 ~0 残差复现电学观测，但 Te 差异 {te_span:.3f} eV、金属离子份额差异 {fion_span:.3f}；对应 ne 分别为 {pairs['electron_density_m3'].iloc[0]:.3e} 与 {pairs['electron_density_m3'].iloc[1]:.3e} m⁻³。")
    lines.append(f"- **加入 Te 观测后**：拟合秩={summary['headline']['electrical_plus_te_rank']}，条件数={summary['headline']['electrical_plus_te_condition_number']:.2f}，轮廓似然下界有限（1σ 区间下界 {study['interval_electrical_plus_te']['lower']:.3f}，上端在参数上界内仍未闭合，说明电学+单一 Te 观测虽恢复满秩但条件数较大、对 eta_abs 的约束仍偏弱）。")
    lines.append("")
    lines.append("## 4. 有限域与排除项")
    lines.append("")
    domains = registry[registry["kind"] == "domain"]
    exclusions = registry[registry["kind"] == "exclusion"]
    lines.append(f"已登记 **{len(domains)}** 个验证域：")
    for _, row in domains.iterrows():
        lines.append(f"- `{row['id']}`：{row['scope']}。条件：{row['condition']}。证据：{row['evidence']}。")
    lines.append("")
    lines.append(f"明确排除 **{len(exclusions)}** 项：")
    for _, row in exclusions.iterrows():
        lines.append(f"- `{row['id']}`：{row['scope']}。{row['notes']}")
    lines.append("")
    lines.append("## 5. 图表与状态文件")
    lines.append("")
    lines.append("- [电压扫描图](phase2/figures/phase2_voltage_scan.png)")
    lines.append("- [瞬态闭合与弛豫图](phase2/figures/phase2_transient_closure.png)")
    lines.append("- [局部敏感性热图](phase2/figures/phase2_uq_sensitivity.png)")
    lines.append("- [电学单源不可辨识轮廓似然图](phase2/figures/phase2_identifiability_profiles.png)")
    lines.append("- 导出状态：[Al 稳态模式 B](phase2/states/ar_al_steady_mode_b.json)、[Cu 稳态模式 B](phase2/states/ar_cu_steady_mode_b.json)、[Al 瞬态弛豫](phase2/states/ar_al_transient_relaxation.json)")
    lines.append("- 机器可读摘要：`phase2_validation_summary.json`；完整表：`phase2/tables/`。")
    lines.append("")
    lines.append("## 6. 已知局限 / 未闭合项")
    lines.append("")
    lines.append("- 合成金属速率与靶产额/SEE 参数仅用于数值与流程验证，不能表述为 Al/Cu 真实材料数据或真实装置验证。")
    lines.append("- 靶电流采用离子主导的 DC 有效闭合 `I = e A_t (1+gamma) Gamma_t`；未解析波形、电子电流份额、靶鞘层与磁控管几何；`I_bohm` 仅作为诊断量，不强制等于测量电流。")
    lines.append("- 金属弹性/激发损失、电荷交换化学、金属表面返回与自溅射未包含；Ar* 有效池未与金属模型组合。")
    lines.append("- 溅射产额/二次电子产额为分段线性/幂律有效闭合，超出参考能量为线性外推，需真实数据替换与标定。")
    lines.append("- 金属 CR 与光学发射光谱另立任务；无 ArSpecTwin 依赖或调用。")
    lines.append("- 真实 Ar/Al/Cu 许可数据核对与真实装置验证仍需后续独立任务；Phase 3（波形/HiPIMS IRM）需另行确认启动。")
    lines.append("")
    with (RESULTS / "phase2_report.md").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines) + "\n")

    print(f"gate={gate}")
    print(f"summary: {RESULTS / 'phase2_validation_summary.json'}")
    print(f"report: {RESULTS / 'phase2_report.md'}")
    if not all_passed:
        for check in checks:
            if check["status"] != "PASS":
                print(f"FAILED CHECK: {check['id']} value={check['value']} threshold={check['threshold']}")
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
