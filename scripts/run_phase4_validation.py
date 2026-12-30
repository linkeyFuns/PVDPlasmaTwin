"""Reproduce Phase 4 Berg reactive-sputtering migration and coupling validation artifacts.

Usage:
    python scripts/run_phase4_validation.py

Scope: reduced Berg Ar-N2-Al (AlN, z=1) surface chemistry with synthetic
parameters, legacy PVDStateLab O2 regression fixtures, and steady two-way
PlasmaState coupling.  No real-material or real-device validation is claimed.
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

from pvdplasmatwin.data import (  # noqa: E402
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
)
from pvdplasmatwin.discharge import (  # noqa: E402
    build_mode_b_model,
    solve_steady_metal,
)
from pvdplasmatwin.export import metal_steady_to_plasma_state  # noqa: E402
from pvdplasmatwin.state import load_plasma_state, save_plasma_state  # noqa: E402
from pvdplasmatwin.state.io import to_jsonable  # noqa: E402
from pvdplasmatwin.surface import (  # noqa: E402
    CASE_INFO,
    CHANNEL_INFO,
    DEFAULT_NOISE,
    BergParameters,
    al_n2_synthetic_case,
    analyze_scan,
    build_default_protocols,
    compute_steady_branch,
    evaluate_berg_predictions,
    extract_plasma_boundary_inputs,
    find_steady_states,
    fit_berg_parameters,
    fit_steady_oes_benchmark,
    generate_synthetic_observations,
    legacy_literature_o2_case,
    legacy_synthetic_o2_case,
    run_bidirectional_scan,
    select_steady_state,
    simulate_protocol,
    solve_coupled_plasma_surface,
    surface_response_from_plasma_state,
)
from pvdplasmatwin.surface.berg import (  # noqa: E402
    classify_mode,
    derived_outputs,
    theta_target_steady_at_pressure,
)
from pvdplasmatwin.surface.parameters import KB, SCCM_TO_PA_M3_S  # noqa: E402
from pvdplasmatwin.surface.solver import steady_consistency_for_simulation, steady_state_at_q  # noqa: E402
from pvdplasmatwin.visualization.phase4_figs import (  # noqa: E402
    plot_boundary_inputs,
    plot_coupling_convergence,
    plot_n2_hysteresis,
)

RESULTS = ROOT / "results"
PHASE4 = RESULTS / "phase4"
FIGURES = PHASE4 / "figures"
TABLES = PHASE4 / "tables"
STATES = PHASE4 / "states"
for directory in (FIGURES, TABLES, STATES):
    directory.mkdir(parents=True, exist_ok=True)

N2_FLOW_SCCM = 0.80
COUPLING_DISCHARGE_CONFIG = {
    "voltage_V": -350.0,
    "current_A": 0.32,
    "target_area_m2": 0.008,
    "volume_m3": 0.01,
    "effective_wall_loss_area_m2": 0.05,
    "gas_pressure_Pa": 0.5,
    "gas_temperature_K": 300.0,
    "gas_exchange_frequency_per_s": 50.0,
    "metal_loss_frequency_per_s": 200.0,
    "power_coupling_efficiency": 0.7,
    "edge_to_center_ratio": 0.5,
    "target_edge_to_center_ratio": 0.5,
}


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


def _berg_steady_gas_balance(params: BergParameters, state) -> float:
    p = float(state.p_Pa)
    tt = float(state.theta_target)
    ts = float(state.theta_collector)
    q_pa = float(state.q_sccm) * SCCM_TO_PA_M3_S
    kbt = KB * params.gas_temperature_K
    gamma = params.effective_flux_coefficient_m2_s_pa * p
    consumption = kbt * gamma * (
        params.alpha_target * params.target_area_m2 * (1.0 - tt)
        + params.alpha_collector * params.collector_area_m2 * (1.0 - ts)
    )
    sink = params.pumping_speed_m3_s * p + consumption
    return abs(q_pa - sink) / max(abs(q_pa), 1.0e-30)


def _plasma_scaled_closures(model, steady) -> dict[str, float]:
    _, terms = model.rhs_and_balance(0.0, steady.state)
    return {
        "electron_particle_scaled_residual": abs(
            (terms["f_ar_ion"] + terms["f_metal_ion"]) - (terms["electron_source"] - terms["electron_loss"])
        )
        / max(terms["electron_source"], terms["electron_loss"], 1.0),
        "argon_nuclei_scaled_residual": abs(
            (terms["f_ground_ar"] + terms["f_ar_ion"]) - terms["refill"]
        )
        / max(abs(terms["refill"]), terms["ionization_source_ar"], 1.0),
        "metal_nuclei_scaled_residual": abs(
            (terms["f_metal_neutral"] + terms["f_metal_ion"])
            - (terms["target_sputtered_metal_source"] - terms["metal_total_loss"])
        )
        / max(terms["target_sputtered_metal_source"], terms["metal_total_loss"], 1.0),
        "electron_energy_scaled_residual": abs(
            terms["f_electron_energy"] - (terms["p_abs_density"] - terms["total_loss"])
        )
        / max(abs(terms["p_abs_density"]), terms["total_loss"], 1.0),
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

    reference = json.loads((TABLES / "legacy_regression_reference.json").read_text(encoding="utf-8"))
    legacy_synth = legacy_synthetic_o2_case()
    legacy_lit = legacy_literature_o2_case()
    n2_params = al_n2_synthetic_case()
    ar_rates = load_bundled_synthetic_dataset()
    metal_rates = load_bundled_synthetic_metal_dataset()
    target = get_bundled_synthetic_target("Al")

    # ------------------------------------------------------------------ 1 legacy regression
    print("[1/8] Legacy Berg regression: steady folds, roots, dynamics and bidirectional scan")
    synth_branch = compute_steady_branch(legacy_synth)
    lit_branch = compute_steady_branch(legacy_lit)
    ref_synth = reference["synthetic_o2"]
    ref_lit = reference["literature_o2"]
    fold_errors = []
    for name, new_metrics, ref_metrics, new_folds, ref_folds in (
        ("synthetic_o2", synth_branch.metrics, ref_synth["metrics"], synth_branch.folds, ref_synth["folds"]),
        ("literature_o2", lit_branch.metrics, ref_lit["metrics"], lit_branch.folds, ref_lit["folds"]),
    ):
        for key in ("q_flow_upper_fold_sccm", "q_flow_lower_fold_sccm", "hysteresis_width_sccm"):
            fold_errors.append(abs(float(new_metrics[key]) - float(ref_metrics[key])) / max(abs(float(ref_metrics[key])), 1e-30))
        for fold_key in ("upper_flow_fold", "lower_flow_fold"):
            for key in ("q_sccm", "p_Pa", "theta_target", "theta_collector"):
                fold_errors.append(
                    abs(float(new_folds[fold_key][key]) - float(ref_folds[fold_key][key]))
                    / max(abs(float(ref_folds[fold_key][key])), 1e-30)
                )
    max_fold_rel_error = float(max(fold_errors))
    roots_mid = find_steady_states(legacy_synth, float(ref_synth["q_mid_sccm"]))
    root_theta_errors = [
        abs(float(s.theta_target) - float(r["theta_target"])) / max(abs(float(r["theta_target"])), 1e-30)
        for s, r in zip(roots_mid, ref_synth["roots_at_q_mid"])
    ]
    root_stability_match = [bool(s.stable) for s in roots_mid] == [
        bool(r["stable"]) for r in ref_synth["roots_at_q_mid"]
    ]
    protocols, _ = build_default_protocols(legacy_synth)
    dynamic_results = {}
    max_dynamic_error = 0.0
    max_dynamic_closure = 0.0
    for protocol in protocols[:2]:
        sim = simulate_protocol(legacy_synth, protocol, compute_budget=True, rtol=1.0e-9)
        assert sim.budget is not None
        key = f"dynamic_{protocol.name}"
        ref_dyn = ref_synth[key]
        max_dynamic_error = max(
            max_dynamic_error,
            abs(float(sim.p_Pa[-1]) - float(ref_dyn["final_p_Pa"])) / max(abs(float(ref_dyn["final_p_Pa"])), 1e-30),
            abs(float(sim.theta_target[-1]) - float(ref_dyn["final_theta_target"])),
            abs(float(sim.theta_collector[-1]) - float(ref_dyn["final_theta_collector"])),
            abs(float(sim.p_Pa.min()) - float(ref_dyn["min_p_Pa"])) / max(abs(float(ref_dyn["min_p_Pa"])), 1e-30),
            abs(float(sim.theta_target.max()) - float(ref_dyn["max_theta_target"])),
            abs(float(sim.theta_target.min()) - float(ref_dyn["min_theta_target"])),
        )
        closure = float(np.max(sim.budget["relative_closure_error"]))
        max_dynamic_closure = max(max_dynamic_closure, closure)
        dynamic_results[key] = {
            "final_p_Pa": float(sim.p_Pa[-1]),
            "final_theta_target": float(sim.theta_target[-1]),
            "final_theta_collector": float(sim.theta_collector[-1]),
            "max_relative_closure_error": closure,
            "nfev": int(sim.nfev),
        }
    scan = run_bidirectional_scan(legacy_synth, 0.5, 3.5, duration_s=200.0, n_points=201)
    scan_analysis = analyze_scan(scan, synth_branch)
    ref_scan = ref_synth["bidirectional_scan_200s"]
    scan_errors = {
        "forward_jump_sccm_diff": abs(scan_analysis["forward"]["jump_flow_sccm"] - float(ref_scan["forward_jump_flow_sccm"])),
        "reverse_jump_sccm_diff": abs(scan_analysis["reverse"]["jump_flow_sccm"] - float(ref_scan["reverse_jump_flow_sccm"])),
        "forward_lag_sccm_diff": abs(scan_analysis["forward_finite_rate_lag_sccm"] - float(ref_scan["forward_finite_rate_lag_sccm"])),
        "reverse_lag_sccm_diff": abs(scan_analysis["reverse_finite_rate_lag_sccm"] - float(ref_scan["reverse_finite_rate_lag_sccm"])),
    }
    max_scan_diff = float(max(scan_errors.values()))
    legacy_check = {
        "max_fold_relative_error": max_fold_rel_error,
        "root_count": len(roots_mid),
        "root_theta_max_relative_error": float(max(root_theta_errors)) if root_theta_errors else None,
        "root_stability_match": root_stability_match,
        "dynamic_max_error": float(max_dynamic_error),
        "dynamic_max_closure_relative": float(max_dynamic_closure),
        "dynamic_results": dynamic_results,
        "scan_errors": scan_errors,
        "scan_analysis": {
            "forward_jump_flow_sccm": scan_analysis["forward"]["jump_flow_sccm"],
            "reverse_jump_flow_sccm": scan_analysis["reverse"]["jump_flow_sccm"],
            "static_hysteresis_width_sccm": scan_analysis["static_hysteresis_width_sccm"],
            "dynamic_hysteresis_width_sccm": scan_analysis["dynamic_hysteresis_width_sccm"],
        },
    }
    _write_json(TABLES / "legacy_regression_check.json", legacy_check)
    legacy_ok = bool(
        max_fold_rel_error < 1.0e-9
        and len(roots_mid) == len(ref_synth["roots_at_q_mid"])
        and root_stability_match
        and max(root_theta_errors) < 1.0e-8
        and max_dynamic_error < 1.0e-6
        and max_dynamic_closure < 1.0e-10
        and max_scan_diff < 1.0e-6
    )
    add_check(
        "P4-LEGACY-01",
        "Migrated Berg surface core reproduces legacy PVDStateLab folds, roots, dynamics, conservation and 200 s scan reference",
        legacy_ok,
        {
            "max_fold_rel_error": max_fold_rel_error,
            "root_theta_max_rel_error": float(max(root_theta_errors)) if root_theta_errors else None,
            "root_stability_match": root_stability_match,
            "dynamic_max_error": float(max_dynamic_error),
            "dynamic_max_closure_relative": float(max_dynamic_closure),
            "scan_max_abs_diff_sccm": max_scan_diff,
        },
        "fold rel err <1e-9; root theta <1e-8; dynamic <1e-6; closure <1e-10; scan diff <1e-6 sccm",
        "tables/legacy_regression_reference.json; tables/legacy_regression_check.json",
    )

    # ------------------------------------------------------------------ 2 N2 hysteresis
    print("[2/8] Synthetic Ar-N2-Al (AlN, z=1) hysteresis branch, folds and stability")
    n2_branch = compute_steady_branch(n2_params)
    n2_roots_at_flow = find_steady_states(n2_params, N2_FLOW_SCCM)
    n2_metrics = n2_branch.metrics
    dq = np.gradient(n2_branch.q_sccm, np.log(n2_branch.p_Pa))
    interior = np.abs(dq) > 1.0e-3 * np.max(np.abs(dq))
    stability_agreement = float(np.mean(n2_branch.stable[interior] == (dq[interior] > 0.0)))
    n2_root_balances = [_berg_steady_gas_balance(n2_params, s) for s in n2_roots_at_flow]
    branch_frame = pd.DataFrame(
        {
            "p_Pa": n2_branch.p_Pa,
            "q_sccm": n2_branch.q_sccm,
            "theta_target": n2_branch.theta_target,
            "theta_collector": n2_branch.theta_collector,
            "relative_deposition_flux": n2_branch.relative_deposition_flux,
            "max_real_eigenvalue": n2_branch.max_real_eigenvalue,
            "stable": n2_branch.stable,
        }
    ).iloc[::2]
    _write_csv(TABLES / "n2_hysteresis_branch.csv", branch_frame)
    _write_json(TABLES / "n2_hysteresis_metrics.json", {"metrics": n2_metrics, "folds": n2_branch.folds, "case_info": CASE_INFO["al_n2_synthetic"]})
    # process window roots across flows and pumping-speed influence
    window_rows = []
    for q in (0.55, 0.65, 0.70, 0.80, 0.90, 0.94, 0.96, 1.05, 1.20):
        try:
            states = find_steady_states(n2_params, q)
        except ValueError:
            states = []
        for idx, state in enumerate(states, start=1):
            window_rows.append({"flow_sccm": q, "root_index": idx, "n_roots": len(states), **state.to_row()})
    window = pd.DataFrame(window_rows)
    _write_csv(TABLES / "n2_process_window.csv", window)
    influence_rows = []
    for sp in (7.5e-3, 15.0e-3, 30.0e-3):
        br = compute_steady_branch(n2_params.with_updates(pumping_speed_m3_s=sp))
        influence_rows.append(
            {
                "pumping_speed_m3_s": sp,
                "q_lower_fold_sccm": br.metrics["q_flow_lower_fold_sccm"],
                "q_upper_fold_sccm": br.metrics["q_flow_upper_fold_sccm"],
                "hysteresis_width_sccm": br.metrics["hysteresis_width_sccm"],
            }
        )
    influence = pd.DataFrame(influence_rows)
    _write_csv(TABLES / "n2_parameter_influence.csv", influence)
    plot_n2_hysteresis(n2_branch, n2_roots_at_flow, N2_FLOW_SCCM, FIGURES / "phase4_n2_hysteresis.png")
    n2_ok = bool(
        n2_metrics["has_hysteresis"] is True
        and n2_metrics["q_flow_upper_fold_sccm"] > n2_metrics["q_flow_lower_fold_sccm"] > 0.0
        and n2_metrics["hysteresis_width_sccm"] == pytest_approx(
            n2_metrics["q_flow_upper_fold_sccm"] - n2_metrics["q_flow_lower_fold_sccm"]
        )
        and stability_agreement > 0.98
        and len(n2_roots_at_flow) == 3
        and [s.stable for s in n2_roots_at_flow] == [True, False, True]
        and all(b < 1.0e-12 for b in n2_root_balances)
        and bool(np.all(np.diff(influence["hysteresis_width_sccm"].to_numpy()) < 0.0))
        and all(0.0 <= s.theta_target <= 1.0 and 0.0 <= s.theta_collector <= 1.0 for s in n2_roots_at_flow)
    )
    add_check(
        "P4-BERG-01",
        "Synthetic Ar-N2-Al (AlN) Berg branch shows hysteresis, 3 steady roots at Q=0.80 sccm, stable/unstable structure and pumping-speed narrowing",
        n2_ok,
        {
            "q_lower_fold_sccm": n2_metrics["q_flow_lower_fold_sccm"],
            "q_upper_fold_sccm": n2_metrics["q_flow_upper_fold_sccm"],
            "hysteresis_width_sccm": n2_metrics["hysteresis_width_sccm"],
            "stability_agreement": stability_agreement,
            "roots_at_0.80_sccm": [s.to_row() for s in n2_roots_at_flow],
            "max_gas_balance_residual": float(max(n2_root_balances)),
            "pumping_widths_sccm": influence["hysteresis_width_sccm"].tolist(),
        },
        "hysteresis width >0; 3 roots [stable, unstable, stable]; gas balance <1e-12; stability agreement >98%; higher pumping narrows window",
        "tables/n2_hysteresis_metrics.json; tables/n2_process_window.csv; tables/n2_parameter_influence.csv; figures/phase4_n2_hysteresis.png",
    )

    # ------------------------------------------------------------------ 3 N2 chemistry boundary
    print("[3/8] Reduced N2/AlN chemistry accounting and boundary declaration")
    root_low = select_steady_state(n2_roots_at_flow, "low_p")
    out = derived_outputs(n2_params, root_low.p_Pa, root_low.theta_target, root_low.theta_collector)
    inlet_molecules_s = float(root_low.q_sccm) * SCCM_TO_PA_M3_S / (KB * n2_params.gas_temperature_K)
    sink_molecules_s = (
        float(out["pump_molecules_s"])
        + float(out["target_chemisorption_molecules_s"])
        + float(out["collector_chemisorption_molecules_s"])
    )
    molecule_balance_rel = abs(inlet_molecules_s - sink_molecules_s) / max(inlet_molecules_s, 1.0e-30)
    n_atom_target_consumption = 2.0 * float(out["target_chemisorption_molecules_s"])
    n_atom_compound_release = 2.0 * float(out["target_reactive_release_equiv_molecules_s"])
    target_n_balance_rel = abs(n_atom_target_consumption - n_atom_compound_release) / max(
        n_atom_target_consumption, n_atom_compound_release, 1.0e-30
    )
    release_identity_rel = abs(
        float(out["target_reactive_release_equiv_molecules_s"])
        - (n2_params.stoichiometry_z / 2.0)
        * n2_params.ion_flux_m2_s
        * n2_params.yield_compound
        * root_low.theta_target
        * n2_params.target_area_m2
    ) / max(float(out["target_reactive_release_equiv_molecules_s"]), 1.0e-30)
    chemistry_boundary = {
        "case": "al_n2_synthetic",
        "case_info": CASE_INFO["al_n2_synthetic"],
        "reactive_gas": "N2 (diatomic, standard molar mass 0.0280134 kg/mol)",
        "target": "Al",
        "film_compound": "AlN (z = 1 reactive N atom per Al atom)",
        "site_balance": "each compound site binds z/2 = 0.5 N2 molecules (1 N atom)",
        "gas_phase_species_resolved": ["N2 reactive gas (partial pressure p)"],
        "surface_states": ["theta_target (AlN target coverage)", "theta_collector (AlN collector coverage)"],
        "species_not_resolved": ["N atoms", "N2+ ions", "N+ ions", "vibrational/electronic excited N2", "spatial profiles"],
        "reaction_mechanism": "effective reactive-gas chemisorption on bare metal sites + ion sputtering of metal/compound; no detailed plasma N2 chemistry or CR",
        "molar_mass_kg_mol": n2_params.reactive_gas_molar_mass_kg_mol,
        "stoichiometry_z": n2_params.stoichiometry_z,
        "molecules_per_compound_site": n2_params.molecules_per_compound_site,
        "state_at_q_0.80_low_branch": root_low.to_row(),
        "accounting": {
            "inlet_molecules_s": inlet_molecules_s,
            "sink_molecules_s": sink_molecules_s,
            "molecule_balance_relative_error": molecule_balance_rel,
            "target_chemisorption_molecules_s": float(out["target_chemisorption_molecules_s"]),
            "target_reactive_release_equiv_molecules_s": float(out["target_reactive_release_equiv_molecules_s"]),
            "n_atom_target_consumption_s": n_atom_target_consumption,
            "n_atom_compound_release_s": n_atom_compound_release,
            "target_n_balance_relative_error": target_n_balance_rel,
            "compound_release_identity_relative_error": release_identity_rel,
        },
        "source": "N2 molar mass standard physical constant; AlN z=1 stoichiometry; all sticking/yield/site parameters are synthetic effective closures (see case_info).",
    }
    _write_json(TABLES / "n2_chemistry_boundary.json", chemistry_boundary)
    n2_chem_ok = bool(
        n2_params.stoichiometry_z == 1.0
        and n2_params.molecules_per_compound_site == pytest_approx(0.5)
        and CASE_INFO["al_n2_synthetic"]["status"] == "synthetic"
        and molecule_balance_rel < 1.0e-12
        and target_n_balance_rel < 1.0e-12
        and release_identity_rel < 1.0e-12
    )
    add_check(
        "P4-N2-01",
        "Reduced N2/AlN chemistry accounting (0.5 N2 per compound site, 1 N per AlN) closes molecular and target N-atom balances; boundaries explicit",
        n2_chem_ok,
        {
            "stoichiometry_z": n2_params.stoichiometry_z,
            "molecules_per_compound_site": n2_params.molecules_per_compound_site,
            "molecule_balance_relative_error": molecule_balance_rel,
            "target_n_balance_relative_error": target_n_balance_rel,
            "compound_release_identity_relative_error": release_identity_rel,
        },
        "z=1, 0.5 N2/site; molecule and target N balances and release identity <1e-12; case origin synthetic; boundaries listed",
        "tables/n2_chemistry_boundary.json",
    )

    # ------------------------------------------------------------------ 4 coupling
    print("[4/8] Two-way PlasmaState <-> Berg surface coupling convergence and feedback")
    coupled = solve_coupled_plasma_surface(
        ar_rates,
        metal_rates,
        target,
        COUPLING_DISCHARGE_CONFIG,
        n2_params,
        N2_FLOW_SCCM,
        branch="low_p",
        compound_to_metal_see_ratio=0.7,
        reference_ion_energy_eV=300.0,
        max_iterations=25,
        tolerance=1.0e-5,
        state_id="phase4-synthetic-al-coupled-berg-n2",
    )
    combined_state = coupled.plasma_state
    combined_state.validate()
    manifest = save_plasma_state(combined_state, STATES / "ar_al_coupled_berg_n2.json")
    _write_csv(TABLES / "coupling_iterations.csv", coupled.iterations)
    coupling_summary = coupled.summary()
    coupling_summary["coupling_iterations"] = coupled.iterations.to_dict(orient="records")
    _write_json(TABLES / "coupling_summary.json", coupling_summary)
    plot_coupling_convergence(coupled.iterations, FIGURES / "phase4_coupling_convergence.png")
    fb = coupled.surface_response.feedback
    coupled_ok = bool(
        coupled.converged
        and 2 <= coupled.n_iterations <= 25
        and coupled.residual <= coupled.tolerance
        and coupled.discharge_steady.success
        and coupled.discharge_steady.stable
        and coupled.discharge_steady.relative_residual < 1.0e-8
        and coupled.discharge_steady.diagnostics.within_rates_validity is True
        and abs(fb["metal_yield_factor"] - 1.0) > 0.05
        and fb["see_yield_factor"] < 1.0
        and 0.05 < fb["theta_target"] < 0.8
        and combined_state.zone_ids == ("chamber",)
        and combined_state.mode == "B"
        and combined_state.provenance["plasma_surface_coupling"]["coupled"] is True
        and combined_state.provenance["plasma_surface_coupling"]["converged"] is True
        and combined_state.applicability["surface_coupling"] == "berg_steady_two_way_coupling"
        and combined_state.zones[0].target_area_m2 == pytest_approx(n2_params.target_area_m2)
    )
    add_check(
        "P4-COUPLING-01",
        "Two-way PlasmaState <-> Berg coupling converges with nontrivial surface feedback and complete coupled-state provenance",
        coupled_ok,
        {
            "n_iterations": coupled.n_iterations,
            "residual": coupled.residual,
            "tolerance": coupled.tolerance,
            "theta_target": fb["theta_target"],
            "theta_collector": fb["theta_collector"],
            "metal_yield_factor": fb["metal_yield_factor"],
            "see_yield_factor": fb["see_yield_factor"],
            "reactive_partial_pressure_Pa": fb["reactive_partial_pressure_Pa"],
            "mode": coupled.surface_response.berg_state.mode,
            "plasma_Te_eV": coupled.discharge_steady.electron_temperature_eV,
            "plasma_ne_m3": coupled.discharge_steady.electron_density_m3,
            "plasma_metal_ion_fraction": coupled.discharge_steady.diagnostics.metal_ion_fraction,
            "state_manifest": str(manifest.relative_to(RESULTS)),
        },
        "converged; residual <=1e-5; iterations 2-25; metal factor differs >0.05; SEE factor <1; coverage in (0.05,0.8); PlasmaState provenance/applicability coupled",
        "tables/coupling_iterations.csv; tables/coupling_summary.json; figures/phase4_coupling_convergence.png; states/ar_al_coupled_berg_n2.json",
    )

    # ------------------------------------------------------------------ 5 conservation
    print("[5/8] Coupled conservation: plasma particle/energy and surface reactive-gas/coverage balances")
    plasma_closures = _plasma_scaled_closures(coupled.plasma_model, coupled.discharge_steady)
    max_plasma_closure = float(max(plasma_closures.values()))
    berg_cons = coupled.surface_response.conservation
    max_berg_balance = float(berg_cons["max_balance_relative"])
    feedback_identity = abs(
        fb["metal_yield_factor"] - fb["relative_deposition_flux"]
    ) / max(fb["metal_yield_factor"], 1.0e-30)
    yield_identity = abs(
        fb["effective_metal_sputter_yield"]
        - coupled.surface_response.berg_parameters_effective.yield_metal * fb["metal_yield_factor"]
    ) / max(fb["effective_metal_sputter_yield"], 1.0e-30)
    power_expected = (
        COUPLING_DISCHARGE_CONFIG["power_coupling_efficiency"]
        * abs(COUPLING_DISCHARGE_CONFIG["voltage_V"])
        * COUPLING_DISCHARGE_CONFIG["current_A"]
    )
    power_error = abs(float(combined_state.absorbed_power_W[0, 0]) - power_expected) / max(power_expected, 1e-30)
    conservation_payload = {
        "plasma_scaled_closures": plasma_closures,
        "max_plasma_scaled_closure": max_plasma_closure,
        "plasma_steady_relative_residual": float(coupled.discharge_steady.relative_residual),
        "berg_conservation": dict(berg_cons),
        "max_berg_balance_relative": max_berg_balance,
        "feedback_metal_factor_vs_relative_flux_relative_error": feedback_identity,
        "effective_yield_identity_relative_error": yield_identity,
        "mode_b_power_expected_W": power_expected,
        "mode_b_power_relative_error": power_error,
        "coupling_residual": coupled.residual,
    }
    _write_json(TABLES / "conservation_check_phase4.json", conservation_payload)
    conservation_ok = bool(
        max_plasma_closure < 1.0e-12
        and coupled.discharge_steady.relative_residual < 1.0e-8
        and max_berg_balance < 1.0e-12
        and feedback_identity < 1.0e-12
        and yield_identity < 1.0e-12
        and power_error < 1.0e-12
        and coupled.residual <= coupled.tolerance
    )
    add_check(
        "P4-CONSERVATION-01",
        "Coupled steady state closes plasma electron/Ar/metal/energy balances, Berg reactive-gas/target/collector balances and surface-feedback identities",
        conservation_ok,
        {
            "max_plasma_scaled_closure": max_plasma_closure,
            "plasma_relative_residual": float(coupled.discharge_steady.relative_residual),
            "max_berg_balance_relative": max_berg_balance,
            "feedback_identity_rel_error": feedback_identity,
            "yield_identity_rel_error": yield_identity,
            "mode_b_power_rel_error": power_error,
            "coupling_residual": coupled.residual,
        },
        "plasma scaled closures and Berg balances <1e-12; steady residual <1e-8; identities <1e-12; coupling residual <=1e-5",
        "tables/conservation_check_phase4.json",
    )

    # ------------------------------------------------------------------ 6 PlasmaState boundary extraction
    print("[6/8] PlasmaState boundary extraction: ion flux, ion energy and gas rarefaction")
    coupled_boundary = extract_plasma_boundary_inputs(combined_state)
    phase3_state = load_plasma_state(RESULTS / "phase3" / "states" / "ar_al_hipims_irm_periodic.json")
    phase3_boundary = extract_plasma_boundary_inputs(phase3_state)
    _write_csv(
        TABLES / "phase3_boundary_inputs_timeseries.csv",
        pd.DataFrame(
            {
                "time_s": phase3_boundary.time_s,
                "ion_flux_m2_s": phase3_boundary.ion_flux_m2_s,
                "ion_impact_energy_eV": phase3_boundary.ion_impact_energy_eV,
                "rarefaction_factor": phase3_boundary.rarefaction_factor,
                "gas_pressure_Pa": phase3_boundary.gas_pressure_Pa,
            }
        ),
    )
    plot_boundary_inputs(phase3_boundary, FIGURES / "phase4_boundary_inputs.png")
    target_flux_expected = float(coupled.plasma_model.params.target_ion_flux_m2_s)
    coupled_flux_identity = abs(
        coupled_boundary.effective_ion_flux_m2_s - target_flux_expected
    ) / max(target_flux_expected, 1.0e-30)
    # Surface response from Phase 3 time-resolved state (effective flux-weighted boundary).
    phase3_gas = n2_params.with_updates(target_area_m2=float(phase3_state.zones[0].target_area_m2))
    phase3_branch = compute_steady_branch(phase3_gas)
    q_phase3 = 0.5 * (
        float(phase3_branch.metrics["q_flow_lower_fold_sccm"])
        + float(phase3_branch.metrics["q_flow_upper_fold_sccm"])
    )
    phase3_response = surface_response_from_plasma_state(
        phase3_state,
        phase3_gas,
        target,
        q_phase3,
        branch="low_p",
        compound_to_metal_see_ratio=0.7,
        reference_ion_energy_eV=300.0,
    )
    boundary_rows = []
    for label, state, boundary in (
        ("coupled_phase2_single_zone", combined_state, coupled_boundary),
        ("phase3_hipims_irm_two_zone", phase3_state, phase3_boundary),
    ):
        boundary_rows.append(
            {
                "label": label,
                "state_id": boundary.state_id,
                "zone_id": boundary.zone_id,
                "n_times": int(boundary.time_s.size),
                "aggregation": boundary.aggregation,
                "effective_ion_flux_m2_s": boundary.effective_ion_flux_m2_s,
                "effective_ion_impact_energy_eV": boundary.effective_ion_impact_energy_eV,
                "effective_rarefaction_factor": boundary.effective_rarefaction_factor,
                "rarefaction_min": float(np.min(boundary.rarefaction_factor)),
                "rarefaction_max": float(np.max(boundary.rarefaction_factor)),
                "ion_flux_source": boundary.ion_flux_source,
                "ion_energy_source": boundary.ion_energy_source,
                "rarefaction_source": boundary.rarefaction_source,
            }
        )
    boundary_table = pd.DataFrame(boundary_rows)
    _write_csv(TABLES / "boundary_inputs_comparison.csv", boundary_table)
    phase3_response_payload = {
        "boundary": phase3_boundary.to_dict(),
        "response_summary": phase3_response.summary(),
        "gas_parameters_used": phase3_gas.to_dict(),
        "flow_sccm": q_phase3,
        "branch": "low_p",
    }
    _write_json(TABLES / "phase3_surface_response.json", phase3_response_payload)
    boundary_ok = bool(
        coupled_boundary.ion_flux_source == "target_closure_from_state_waveform_and_target_provenance"
        and coupled_boundary.ion_energy_source == "voltage_minus_plasma_potential"
        and coupled_boundary.rarefaction_source == "unity_single_zone_or_missing_dual_ar"
        and coupled_boundary.effective_rarefaction_factor == pytest_approx(1.0)
        and coupled_flux_identity < 1.0e-9
        and phase3_boundary.zone_id == "IR"
        and phase3_boundary.n_times == 201
        and phase3_boundary.rarefaction_source == "ir_ar_density_over_bulk_ar_density_clipped_to_1"
        and 0.3 < phase3_boundary.effective_rarefaction_factor < 0.95
        and 350.0 < phase3_boundary.effective_ion_impact_energy_eV < 700.0
        and phase3_boundary.effective_ion_flux_m2_s > 0.0
        and phase3_boundary.effective_ion_flux_m2_s < float(np.max(phase3_boundary.ion_flux_m2_s))
        and phase3_response.conservation["max_balance_relative"] < 1.0e-12
        and 0.0 < phase3_response.feedback["metal_yield_factor"] <= 1.0
        and 0.0 < phase3_response.feedback["see_yield_factor"] <= 1.0
    )
    add_check(
        "P4-BOUNDARY-01",
        "PlasmaState boundary extraction provides ion flux, ion energy and IR/bulk gas rarefaction; surface response closes balances",
        boundary_ok,
        {
            "coupled_single_zone": boundary_rows[0],
            "phase3_two_zone": boundary_rows[1],
            "coupled_flux_identity_rel_error": coupled_flux_identity,
            "phase3_flux_peak_ratio": phase3_boundary.effective_ion_flux_m2_s
            / float(np.max(phase3_boundary.ion_flux_m2_s)),
            "phase3_surface_response_feedback": phase3_response.feedback,
            "phase3_surface_response_conservation": phase3_response.conservation,
        },
        "ion flux from target closure; energy from voltage; two-zone rarefaction factor IR/bulk in (0.3,0.95); Phase2 rarefaction=1; response balances <1e-12",
        "tables/boundary_inputs_comparison.csv; tables/phase3_boundary_inputs_timeseries.csv; tables/phase3_surface_response.json; figures/phase4_boundary_inputs.png",
    )

    # ------------------------------------------------------------------ 7 inversion
    print("[7/8] Legacy inversion regression and OES-only non-identifiability benchmark")
    protocols_legacy, _ = build_default_protocols(legacy_synth)
    observations = generate_synthetic_observations(
        legacy_synth,
        protocols_legacy,
        seed=int(reference["inversion_reference"]["seed"]),
        noise=DEFAULT_NOISE,
    )
    fit = fit_berg_parameters(
        legacy_synth,
        observations,
        protocols_legacy,
        ["alpha_target", "alpha_collector", "yield_compound"],
        {"alpha_target": 0.02, "alpha_collector": 0.01, "yield_compound": 0.02},
        {"alpha_target": 0.50, "alpha_collector": 0.40, "yield_compound": 0.30},
        channels=["p_Pa", "rel_flux"],
        initial={"alpha_target": 0.24, "alpha_collector": 0.15, "yield_compound": 0.14},
        noise=DEFAULT_NOISE,
        dataset="train",
        max_nfev=90,
    )
    truth = {
        "alpha_target": legacy_synth.alpha_target,
        "alpha_collector": legacy_synth.alpha_collector,
        "yield_compound": legacy_synth.yield_compound,
    }
    fit_frame = fit.to_frame(truth)
    legacy_fit = reference["inversion_reference"]["fit_parameters"]
    fit_frame["legacy_estimate"] = [legacy_fit[name]["estimate"] for name in fit.param_names]
    fit_frame["relative_difference_vs_legacy"] = [
        abs(fit.param_dict()[name] - legacy_fit[name]["estimate"])
        / abs(legacy_fit[name]["estimate"])
        for name in fit.param_names
    ]
    _write_csv(TABLES / "inversion_fit_parameters.csv", fit_frame)
    max_fit_rel_error = float(fit_frame["rel_error"].abs().max())
    max_fit_vs_legacy = float(fit_frame["relative_difference_vs_legacy"].max())
    validation = evaluate_berg_predictions(
        legacy_synth.with_updates(**fit.param_dict()),
        observations,
        protocols_legacy,
        ["p_Pa", "rel_flux"],
        noise=DEFAULT_NOISE,
        dataset="validation",
    )
    validation_rmse = float(validation["overall"]["rmse_over_sigma"])
    oes = fit_steady_oes_benchmark(legacy_synth)
    oes_profile = oes["profile"].copy()
    _write_csv(TABLES / "oes_benchmark_profile.csv", oes_profile)
    ref_oes = reference["unidentifiable_oes_benchmark"]
    new_starts = [list(map(float, f.x)) for f in oes["fits"]]
    legacy_starts = [ref_oes["fit_a_x"], ref_oes["fit_b_x"]]
    oes_starts_match = all(
        len(new) == len(ref) and all(abs(x - y) < 1.0e-12 for x, y in zip(new, ref))
        for new, ref in zip(new_starts, legacy_starts)
    )
    p_star_error = max(
        abs(float(p) - float(oes["p_star_true_Pa"])) / float(oes["p_star_true_Pa"])
        for p in oes["p_star_fits_Pa"]
    )
    inversion_payload = {
        "fit": {
            "success": bool(fit.success),
            "rank": int(fit.rank),
            "identifiable": bool(fit.identifiable),
            "condition_number": float(fit.condition_number),
            "chi2": float(fit.chi2),
            "reduced_chi2": float(fit.reduced_chi2),
            "dof": int(fit.dof),
            "n_residuals": int(fit.n_residuals),
            "max_rel_error_vs_truth": max_fit_rel_error,
            "max_rel_difference_vs_legacy": max_fit_vs_legacy,
            "validation_rmse_over_sigma": validation_rmse,
            "legacy_validation_rmse_over_sigma": float(reference["inversion_reference"]["validation_rmse_over_sigma"]),
            "parameters": fit.to_frame(truth).to_dict(orient="records"),
        },
        "oes_only_benchmark": {
            "rank": int(oes["rank"]),
            "identifiable": bool(oes["identifiable"]),
            "condition_number": float(oes["condition_number"]),
            "correlation": oes["correlation"].tolist(),
            "p_star_true_Pa": float(oes["p_star_true_Pa"]),
            "p_star_fits_Pa": list(oes["p_star_fits_Pa"]),
            "p_star_max_relative_error": p_star_error,
            "fit_starts": new_starts,
            "legacy_fit_starts": legacy_starts,
            "oes_starts_match_legacy": oes_starts_match,
            "interval_95": oes["interval_95"],
            "profile_max_delta_chi2": float(oes["profile"]["delta_chi2"].max()),
            "legacy_interval": ref_oes["ci_alpha"],
            "legacy_practical_rank": int(ref_oes["practical_rank"]),
        },
        "channels": dict(CHANNEL_INFO),
        "noise": dict(DEFAULT_NOISE),
    }
    _write_json(TABLES / "inversion_summary.json", inversion_payload)
    inversion_ok = bool(
        fit.success
        and fit.rank == 3
        and fit.identifiable
        and fit.condition_number < 100.0
        and 0.5 < fit.reduced_chi2 < 1.5
        and max_fit_rel_error < 0.05
        and max_fit_vs_legacy < 1.0e-4
        and 0.5 < validation_rmse < 1.5
        and abs(validation_rmse - float(reference["inversion_reference"]["validation_rmse_over_sigma"])) < 1.0e-3
        and oes["rank"] == 1
        and oes["identifiable"] is False
        and math.isinf(oes["condition_number"])
        and abs(float(oes["correlation"][0, 1]) + 1.0) < 1.0e-6
        and p_star_error < 1.0e-9
        and not oes["interval_95"]["bounded_lower"]
        and not oes["interval_95"]["bounded_upper"]
        and oes_starts_match
    )
    add_check(
        "P4-INVERSION-01",
        "Legacy Berg inversion regression recovers parameters/validation noise level and reproduces OES-only structural non-identifiability",
        inversion_ok,
        {
            "fit_rank": int(fit.rank),
            "fit_condition_number": float(fit.condition_number),
            "reduced_chi2": float(fit.reduced_chi2),
            "max_rel_error_vs_truth": max_fit_rel_error,
            "max_rel_diff_vs_legacy": max_fit_vs_legacy,
            "validation_rmse_over_sigma": validation_rmse,
            "oes_rank": int(oes["rank"]),
            "oes_identifiable": bool(oes["identifiable"]),
            "oes_correlation": oes["correlation"].tolist(),
            "oes_profile_max_delta_chi2": float(oes["profile"]["delta_chi2"].max()),
            "oes_interval_95": oes["interval_95"],
            "p_star_max_relative_error": p_star_error,
        },
        "rank 3 identifiable; red chi2 in (0.5,1.5); truth error <5%; legacy diff <1e-4; validation RMSE ~1 and legacy diff <1e-3; OES rank 1 flat profile/unbounded CI/two starts equal p*",
        "tables/inversion_fit_parameters.csv; tables/inversion_summary.json; tables/oes_benchmark_profile.csv",
    )

    # ------------------------------------------------------------------ 8 finite registry
    print("[8/8] Finite-domain registry, summary and report")
    registry_rows = [
        {
            "id": "D1_legacy_berg_regression",
            "kind": "domain",
            "scope": "Legacy PVDStateLab Berg O2 z=2 regression (synthetic_lab and literature_berg2005)",
            "condition": "Steady branch/folds, 3 steady roots, step dynamics with cumulative budget, 200 s bidirectional scan; legacy golden reference fixture",
            "evidence": "tables/legacy_regression_reference.json; tables/legacy_regression_check.json",
            "notes": "Legacy archived O2 cases used only for migration regression; not Phase 4 N2 prediction.",
        },
        {
            "id": "D2_n2_aln_berg_hysteresis",
            "kind": "domain",
            "scope": "Synthetic Ar-N2-Al (AlN, z=1) Berg branch, hysteresis window and process states",
            "condition": "Q_window=0.663-0.950 sccm; 3 roots at Q=0.80 sccm; pumping speed 7.5-30 L/s sweep; all surface parameters synthetic",
            "evidence": "tables/n2_hysteresis_metrics.json; tables/n2_process_window.csv; tables/n2_parameter_influence.csv; figures/phase4_n2_hysteresis.png",
            "notes": "Reduced N2 dosed as molecular reactive gas; AlN z=1; no real Al-N2 surface data.",
        },
        {
            "id": "D3_two_way_coupling",
            "kind": "domain",
            "scope": "Steady two-way PlasmaState (Phase 2 Ar-Al/Cu Mode B) <-> Berg (Ar-N2-Al) coupling",
            "condition": "V=-350 V, I=0.32 A, eta=0.7, target area 80 cm2, p=0.5 Pa, IR/bulk chamber volume 10 L, Q_N2=0.80 sccm, low_p branch, times_see ratio=0.7",
            "evidence": "tables/coupling_iterations.csv; tables/coupling_summary.json; states/ar_al_coupled_berg_n2.json; figures/phase4_coupling_convergence.png",
            "notes": "4 iterations; residual ~5e-7; surface feedback changes metal yield factor ~0.76 and SEE factor ~0.92; steady only.",
        },
        {
            "id": "D4_plasma_state_boundary_extraction",
            "kind": "domain",
            "scope": "PlasmaState -> ion flux, ion energy and two-zone IR/bulk Ar rarefaction extraction",
            "condition": "Phase 2 single-zone state (rarefaction=1) and Phase 3 201-point periodic two-zone state (flux-weighted mean E~590 eV, rarefaction~0.62); surface response at adjusted target area with time-averaged boundary",
            "evidence": "tables/boundary_inputs_comparison.csv; tables/phase3_boundary_inputs_timeseries.csv; tables/phase3_surface_response.json; figures/phase4_boundary_inputs.png",
            "notes": "Phase 3 pulsed boundary is reduced to flux-weighted effective scalars for steady Berg coupling; full pulse-resolved surface coverage is not solved.",
        },
        {
            "id": "D5_inversion_and_oes_benchmark",
            "kind": "domain",
            "scope": "Legacy synthetic inversion regression and steady OES-only non-identifiability benchmark",
            "condition": "Seed 20261229, 3 training + 2 validation protocols, channels p_Pa + rel_flux; OES-only pressure-controlled theta_t(p) over p=1e-4-0.05 Pa",
            "evidence": "tables/inversion_fit_parameters.csv; tables/inversion_summary.json; tables/oes_benchmark_profile.csv",
            "notes": "Synthetic O2 regression reproduces legacy estimates to ~1e-7 relative; OES-only practical rank 1, flat profile, unbounded CI.",
        },
        {
            "id": "D6_coupled_validity_window",
            "kind": "domain",
            "scope": "Coupled discharge/surface state inside synthetic validity and stability window",
            "condition": "Coupled Al plasma Te ~2.5 eV within W1 synthetic rate validity [1,5] eV; steady stable; rates valid; Berg coverages in [0,1]; gas/metal closures verified",
            "evidence": "tables/conservation_check_phase4.json; tables/coupling_summary.json",
            "notes": "Synthetic benchmark only; no real material/device validation.",
        },
        {
            "id": "E1_real_surface_parameters",
            "kind": "exclusion",
            "scope": "Real Al-N2/AlN sticking coefficients, sputter yields, SEE yield ratio, site densities and surface kinetics",
            "condition": "Not measured/bundled; synthetic effective parameters only",
            "evidence": "tables/n2_chemistry_boundary.json; docs/berg_surface.md",
            "notes": "All N2-Al surface parameters are synthetic; legacy O2 cases are regression only. Real data require replacement with provenance.",
        },
        {
            "id": "E2_real_device_validation",
            "kind": "exclusion",
            "scope": "Real reactive-sputtering device data, hysteresis measurements and closed-loop control",
            "condition": "Not performed; no device connection",
            "evidence": "all Phase 4 artifacts",
            "notes": "No real experimental validation is claimed.",
        },
        {
            "id": "E3_detailed_n2_plasma_chemistry",
            "kind": "exclusion",
            "scope": "Detailed N/N2 plasma kinetics, N2 vibrational/electronic states, N2+/N+ ions, N2 CR/spectra",
            "condition": "Omitted; reduced molecular reactive gas only",
            "evidence": "tables/n2_chemistry_boundary.json; docs/berg_surface.md",
            "notes": "Plasma discharge state remains Ar/Al/e from Phase 2/3; N2 is a surface-dosed molecular gas in Berg with explicit N accounting.",
        },
        {
            "id": "E4_spatial_surface_kinetics",
            "kind": "exclusion",
            "scope": "Spatial/2D/3D plasma, surface diffusion, ion implantation/knock-on, sub-surface composition, target redeposition, compound layer thickness",
            "condition": "Reduced site-balance Berg model only",
            "evidence": "docs/berg_surface.md",
            "notes": "Target/collector lumped-site model with 2 coverages and gas partial pressure.",
        },
        {
            "id": "E5_time_resolved_surface_coupling",
            "kind": "exclusion",
            "scope": "Pulse-resolved HiPIMS surface coverage and feedback",
            "condition": "Not solved; Phase 3 state reduced to flux/energy/rarefaction effective scalars",
            "evidence": "tables/phase3_surface_response.json; docs/berg_surface.md",
            "notes": "Steady Berg coupling with flux-weighted effective boundary; pulse-resolved surface dynamics remain future work.",
        },
        {
            "id": "E6_stoichiometry_generalization",
            "kind": "exclusion",
            "scope": "General compound stoichiometries, multi-gas mixtures, nitridation depth profiles, other target materials",
            "condition": "AlN z=1 default (synthetic); legacy O2 z=2 only for regression",
            "evidence": "docs/berg_surface.md",
            "notes": "No claim for other nitrides, oxynitrides or mixed reactive gases.",
        },
        {
            "id": "E7_generic_plasma_states_without_boundary_info",
            "kind": "exclusion",
            "scope": "Arbitrary PlasmaState without target closure provenance/waveform or explicit boundary overrides",
            "condition": "Boundary extraction requires current/voltage + target provenance or explicit ion flux/energy override",
            "evidence": "tables/boundary_inputs_comparison.csv; docs/berg_surface.md",
            "notes": "States without these inputs raise a ValueError; no silent fallback.",
        },
        {
            "id": "E8_spectra_arspec_and_phase5",
            "kind": "exclusion",
            "scope": "Metal CR/optical spectra, ArSpecTwin coupling and Phase 5 data assimilation",
            "condition": "Out of scope",
            "evidence": "AGENTS.md; docs/roadmap.md",
            "notes": "No ArSpecTwin imports/calls; no CR/spectra; Phase 5 not started.",
        },
    ]
    registry = pd.DataFrame(registry_rows)
    _write_csv(TABLES / "phase4_finite_domain_registry.csv", registry)
    finite_ok = bool(
        (registry["kind"] == "domain").sum() >= 5
        and (registry["kind"] == "exclusion").sum() >= 7
        and registry["evidence"].str.len().gt(0).all()
        and registry["notes"].str.len().gt(0).all()
    )
    add_check(
        "P4-FINITE-01",
        "Phase 4 finite-domain registry covers migration/coupling domains and explicit exclusions (real data/device, detailed N2 chemistry, spatial surface kinetics, pulse-resolved coupling, spectra/ArSpecTwin)",
        finite_ok,
        {"domains": int((registry["kind"] == "domain").sum()), "exclusions": int((registry["kind"] == "exclusion").sum())},
        ">=5 domains and >=7 exclusions with evidence/notes",
        "tables/phase4_finite_domain_registry.csv",
    )

    all_passed = all(check["status"] == "PASS" for check in checks)
    gate = "PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE" if all_passed else "FAIL"
    report_summary = {
        "generated_at": _utc_now(),
        "phase": "Phase 4",
        "scope": "Ar-N2-Al reduced Berg reactive-sputtering surface migration, legacy O2 regression, steady two-way PlasmaState coupling and N2 chemistry boundaries (synthetic benchmark scope)",
        "gate_status": gate,
        "gate_definition": "G4 -> Phase 5: Berg surface module migrated with two-way coupling convergence/conservation, legacy conservation/fold/inversion regression and clear reduced N2 chemistry sources/boundaries",
        "checks": checks,
        "headline": {
            "legacy_fold_max_rel_error": max_fold_rel_error,
            "legacy_dynamic_max_error": float(max_dynamic_error),
            "legacy_dynamic_max_closure": float(max_dynamic_closure),
            "legacy_scan_max_abs_diff_sccm": max_scan_diff,
            "n2_hysteresis_width_sccm": float(n2_metrics["hysteresis_width_sccm"]),
            "n2_q_lower_fold_sccm": float(n2_metrics["q_flow_lower_fold_sccm"]),
            "n2_q_upper_fold_sccm": float(n2_metrics["q_flow_upper_fold_sccm"]),
            "n2_roots_at_0.80": [s.to_row() for s in n2_roots_at_flow],
            "n2_molecule_balance_relative_error": molecule_balance_rel,
            "n2_target_n_balance_relative_error": target_n_balance_rel,
            "coupling_iterations": int(coupled.n_iterations),
            "coupling_residual": float(coupled.residual),
            "coupling_theta_target": float(fb["theta_target"]),
            "coupling_theta_collector": float(fb["theta_collector"]),
            "coupling_metal_yield_factor": float(fb["metal_yield_factor"]),
            "coupling_see_yield_factor": float(fb["see_yield_factor"]),
            "coupling_reactive_partial_pressure_Pa": float(fb["reactive_partial_pressure_Pa"]),
            "coupling_mode": str(coupled.surface_response.berg_state.mode),
            "coupling_plasma_Te_eV": float(coupled.discharge_steady.electron_temperature_eV),
            "coupling_plasma_ne_m3": float(coupled.discharge_steady.electron_density_m3),
            "coupling_plasma_metal_ion_fraction": float(coupled.discharge_steady.diagnostics.metal_ion_fraction),
            "max_plasma_scaled_closure": max_plasma_closure,
            "max_berg_balance_relative": max_berg_balance,
            "phase3_boundary": phase3_boundary.to_dict(),
            "phase3_response_feedback": phase3_response.feedback,
            "phase3_response_conservation": phase3_response.conservation,
            "inversion_max_rel_error": max_fit_rel_error,
            "inversion_max_rel_diff_vs_legacy": max_fit_vs_legacy,
            "inversion_validation_rmse_over_sigma": validation_rmse,
            "oes_rank": int(oes["rank"]),
            "oes_p_star_Pa": float(oes["p_star_true_Pa"]),
            "registry_domains": int((registry["kind"] == "domain").sum()),
            "registry_exclusions": int((registry["kind"] == "exclusion").sum()),
        },
        "artifacts": {
            "figures": sorted(str(path.relative_to(PHASE4)) for path in FIGURES.glob("*.png")),
            "tables": sorted(str(path.relative_to(PHASE4)) for path in TABLES.glob("*")),
            "states": sorted(str(path.relative_to(RESULTS)) for path in STATES.glob("*.json")),
            "report": "phase4_report.md",
            "run_script": "scripts/run_phase4_validation.py",
        },
        "open_items": [
            "All Ar-N2-Al surface parameters are synthetic effective values; real Al-N2/AlN sticking, yields, SEE ratio, site densities and surface kinetics are not bundled and require provenance-tracked replacement.",
            "Legacy O2 regression uses archived PVDStateLab synthetic/literature-completion cases; it is migration regression, not real O2 validation.",
            "No real reactive-sputtering device or hysteresis measurement validation has been performed.",
            "Detailed N/N2 plasma chemistry, N2+/N+ ions, vibrational/electronic states and N2 CR/spectra are not resolved; N2 is a reduced molecular reactive gas in the Berg surface model.",
            "PlasmaState v0.1 has no N/N2 fields: reactive partial pressure and surface coverages are stored in coupled-result provenance/return objects (schema unchanged, ADR-0006); pulse-resolved surface coupling is not solved (Phase 3 state reduced to flux-weighted effective boundary).",
            "Phase 5 (data assimilation/AI) and metal CR/spectra remain future tasks; no ArSpecTwin coupling.",
        ],
    }
    _write_json(RESULTS / "phase4_validation_summary.json", report_summary)

    lines = []
    lines.append("# Phase 4 验证报告：Berg 反应溅射表面迁移与 PlasmaState 双向耦合")
    lines.append("")
    lines.append(f"生成时间：{report_summary['generated_at']}  ")
    lines.append("命令：`python scripts/run_phase4_validation.py`  ")
    lines.append(f"闸门状态：**{gate}**（仅限合成基准范围）")
    lines.append("")
    lines.append(
        "> **范围声明**：本报告验证 Berg 模块迁移、Ar–N₂–Al (AlN, z=1) 合成表面参数迟滞/工艺窗口、双向耦合与 N₂ 降阶化学边界；"
        "未使用真实 Al–N₂/AlN 表面数据，未进行真实反应溅射装置验证。旧版 O₂ 案例仅用于迁移回归。PlasmaState v0.1 schema 不变，"
        "反应气体分压与表面覆盖率记录在耦合结果/provenance 中。金属 CR/光谱不在范围内。"
    )
    lines.append("")
    lines.append("## 1. 实现摘要")
    lines.append("")
    lines.append("- 迁移 legacy PVDStateLab Berg 核心至 `src/pvdplasmatwin/surface/`：`parameters.py`（单位换算、O₂ 回归案例、N₂/AlN 合成默认案例）、`berg.py`（ODE、解析 Jacobian、派生通量、6 态守恒预算、模式分类、表面反馈描述符）、`solver.py`（稳态分支/折叠/根、解析稳定性、动态积分、双向扫描与跃迁分析）、`protocols.py`、`inference.py`（合成观测、有界 NLS 反演、轮廓似然、留出验证、OES-only 不可辨识基准）。")
    lines.append("- N₂ 降阶化学：反应气体为双原子 N₂（标准摩尔质量 0.0280134 kg/mol），化合物 AlN 取 `z=1`，每个化合物位点结合 `z/2=0.5` 个 N₂ 分子（1 个 N 原子）；仅解析分压 `p_RG` 与靶/收集面覆盖率 `θ_t, θ_s`；不解析 N/N₂⁺/N⁺、振动/电子激发态、N₂ CR/光谱与空间分布（有限域 E3/E4/E6）。")
    lines.append("- 双向耦合 `surface/coupling.py`：从 `PlasmaState` 提取靶离子通量（由 state 电流/电压与 provenance 靶闭合重建）、离子轰击能量（`|V|-V_p`）和气体稀薄化因子（两区 IR/bulk 的 Ar 密度比，单区为 1）；通量加权时间平均得到有效边界；表面反馈为总金属溅射产额因子 `(1-θ_t)+(Y_c/Y_m)θ_t` 与 SEE 产额因子 `(1-θ_t)+r_see θ_t`，分别缩放靶金属产额与 SEE 闭合；表面气体通量乘以稀薄化因子。稳态迭代直至反馈与等离子体变化收敛；耦合结果记录迭代历史、守恒与完整 provenance；`PlasmaState v0.1` schema 不变（ADR-0006）。")
    lines.append("- CLI：新增 `berg-branch`（分支/折叠/根）与 `berg-coupled`（Ar–N₂–Al 双向耦合，输出耦合状态与迭代表）。")
    lines.append("")
    lines.append("## 2. G4 验收检查")
    lines.append("")
    lines.append("| 检查 ID | 内容 | 结果 | 阈值/证据 |")
    lines.append("|---|---|---|---|")
    for check in checks:
        value_txt = json.dumps(to_jsonable(check["value"]), ensure_ascii=False)
        if len(value_txt) > 240:
            value_txt = value_txt[:237] + "..."
        lines.append(
            f"| {check['id']} | {check['description']} | **{check['status']}** | {check['threshold']}；{check['evidence']}；value=`{value_txt}` |"
        )
    lines.append("")
    lines.append("## 3. 关键数值")
    lines.append("")
    lines.append(f"- **Legacy 回归（O₂ z=2）**：synthetic/literature 折叠点最大相对误差 `{max_fold_rel_error:.2e}`；Q_mid 三根稳定性与覆盖率一致；动态阶跃最大偏差 `{max_dynamic_error:.2e}`，累计守恒闭合 `{max_dynamic_closure:.2e}`；200 s 双向扫描跃迁流量最大绝对差 `{max_scan_diff:.2e} sccm`。")
    lines.append(f"- **N₂/AlN 合成迟滞**：Q_lower=`{n2_metrics['q_flow_lower_fold_sccm']:.4f}` sccm、Q_upper=`{n2_metrics['q_flow_upper_fold_sccm']:.4f}` sccm、宽度 `{n2_metrics['hysteresis_width_sccm']:.4f}` sccm；Q=0.80 sccm 三根 θ_t = {', '.join(f'{s.theta_target:.3f}' for s in n2_roots_at_flow)}（稳定={[s.stable for s in n2_roots_at_flow]}；模式={[s.mode for s in n2_roots_at_flow]}）；抽速 7.5→15→30 L/s 时窗口宽度 {', '.join(f'{w:.3f}' for w in influence['hysteresis_width_sccm'])} sccm（单调收窄）。")
    lines.append(f"- **N₂ 化学计量与守恒**：每 AlN 位点 0.5 N₂/1 N 原子；气相分子平衡相对误差 `{molecule_balance_rel:.2e}`；靶面 N 原子消耗与化合物溅射释放平衡 `{target_n_balance_rel:.2e}`；释放当量恒等式误差 `{release_identity_rel:.2e}`。")
    lines.append(f"- **双向耦合（Al 放电 V=-350 V, I=0.32 A, η=0.7, 靶 80 cm², Q_N2=0.80 sccm, low_p 分支）**：{coupled.n_iterations} 次迭代收敛，残余 `{coupled.residual:.2e}`；θ_t=`{fb['theta_target']:.4f}`、θ_s=`{fb['theta_collector']:.4f}`（{coupled.surface_response.berg_state.mode}），p_RG=`{fb['reactive_partial_pressure_Pa']:.4e} Pa`；金属产额反馈因子 `{fb['metal_yield_factor']:.4f}`、SEE 反馈因子 `{fb['see_yield_factor']:.4f}`；放电 Te=`{coupled.discharge_steady.electron_temperature_eV:.4f} eV`、ne=`{coupled.discharge_steady.electron_density_m3:.4e} m^-3`、金属离子份额 `{coupled.discharge_steady.diagnostics.metal_ion_fraction:.4f}`；等离子体最大缩放闭合 `{max_plasma_closure:.2e}`、Berg 最大平衡误差 `{max_berg_balance:.2e}`。")
    lines.append(f"- **PlasmaState 边界提取**：单区 Phase 2 耦合状态：rarefaction=1，离子通量重建与模型靶通量相对差 <1e-9；Phase 3 双区 HiPIMS 状态（201 时刻，IR/bulk）：通量加权有效离子能量 `{phase3_boundary.effective_ion_impact_energy_eV:.1f} eV`、时间平均离子通量 `{phase3_boundary.effective_ion_flux_m2_s:.3e} m^-2 s^-1`（峰值比 `{phase3_boundary.effective_ion_flux_m2_s/np.max(phase3_boundary.ion_flux_m2_s):.3f}`）、有效稀薄化因子 `{phase3_boundary.effective_rarefaction_factor:.3f}`（范围 `{np.min(phase3_boundary.rarefaction_factor):.3f}–{np.max(phase3_boundary.rarefaction_factor):.3f}`）；由此边界驱动 Berg 表面响应守恒误差 `{phase3_response.conservation['max_balance_relative']:.2e}`。")
    lines.append(f"- **反演与可辨识性回归（O₂ synthetic_lab, seed 20261229）**：3 参数拟合秩 {fit.rank}/3、条件数 `{fit.condition_number:.2f}`、reduced χ² `{fit.reduced_chi2:.3f}`、参数相对真值最大误差 `{max_fit_rel_error*100:.2f}%`、与 legacy 估计最大相对差 `{max_fit_vs_legacy:.2e}`；独立验证 RMSE/σ `{validation_rmse:.4f}`（legacy `{reference['inversion_reference']['validation_rmse_over_sigma']:.4f}`）。OES-only 基准：实用秩 {oes['rank']}/2、不可辨识、相关 |r|=1、两起点均精确复现 p*=`{oes['p_star_true_Pa']:.6f} Pa`，95% 轮廓区间 `[{oes['interval_95']['lower']:.2f}, {oes['interval_95']['upper']:.2f}]` 上下均无界，轮廓最大 Δχ²=`{oes['profile']['delta_chi2'].max():.4f}`。")
    lines.append("")
    lines.append("## 4. 有限域与排除项")
    lines.append("")
    lines.append(f"已登记 **{int((registry['kind']=='domain').sum())}** 个验证域与 **{int((registry['kind']=='exclusion').sum())}** 项排除；完整表：`phase4/tables/phase4_finite_domain_registry.csv`。")
    for _, row in registry.iterrows():
        tag = "域" if row["kind"] == "domain" else "排除"
        lines.append(f"- `{row['id']}`（{tag}）：{row['scope']}。{row['notes']}")
    lines.append("")
    lines.append("## 5. 图表与状态文件")
    lines.append("")
    lines.append("- [N₂/AlN 合成迟滞分支与三根](phase4/figures/phase4_n2_hysteresis.png)")
    lines.append("- [双向耦合迭代收敛](phase4/figures/phase4_coupling_convergence.png)")
    lines.append("- [Phase 3 时间分辨状态提取的离子通量/能量/稀薄化边界](phase4/figures/phase4_boundary_inputs.png)")
    lines.append("- 耦合导出状态：[ar_al_coupled_berg_n2.json](phase4/states/ar_al_coupled_berg_n2.json)")
    lines.append("- 机器可读摘要：`phase4_validation_summary.json`；完整表：`phase4/tables/`；legacy 基准：`phase4/tables/legacy_regression_reference.json`。")
    lines.append("")
    lines.append("## 6. 已知局限 / 未闭合项")
    lines.append("")
    lines.append("- N₂/AlN 全部表面参数为合成有效值；真实 Al–N₂ 粘附/溅射产额/SEE 比/表面动力学需真实数据替换；legacy O₂ 仅作回归。")
    lines.append("- 无真实反应溅射装置数据/迟滞测量/闭环；不宣称真实实验验证。")
    lines.append("- 降阶 N₂ 化学只解析分子分压与两位点覆盖率；无 N/N₂⁺/N⁺ 等离子体化学、振动/电子激发态、N₂ CR/光谱、空间/亚表面/注入/扩散、靶再沉积与化合物层厚度。")
    lines.append("- 仅稳态双向耦合；Phase 3 周期状态被加权为有效边界（通量平均、通量加权能量/稀薄化），未做脉冲分辨表面覆盖动力学。")
    lines.append("- PlasmaState v0.1 无 N/N₂ 字段（schema 不变，ADR-0006）：反应气体分压和表面覆盖率只存于耦合结果/provenance；未来若纳入 PlasmaState 需升 schema + ADR。")
    lines.append("- Phase 5 数据同化/AI 尚未启动；金属 CR/光谱另立任务；无 ArSpecTwin 依赖。")
    lines.append("")
    with (RESULTS / "phase4_report.md").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines) + "\n")

    print(f"gate={gate}")
    print(f"summary: {RESULTS / 'phase4_validation_summary.json'}")
    print(f"report: {RESULTS / 'phase4_report.md'}")
    if not all_passed:
        for check in checks:
            if check["status"] != "PASS":
                print(f"FAILED CHECK: {check['id']} value={check['value']} threshold={check['threshold']}")
    return 0 if all_passed else 1


def pytest_approx(value, rel=1e-12, abs=1e-12):
    return _Approx(value, rel, abs)


class _Approx:
    def __init__(self, expected, rel, abs_tol):
        self.expected = float(expected)
        self.rel = float(rel)
        self.abs_tol = float(abs_tol)

    def __eq__(self, other):
        return math.isclose(float(other), self.expected, rel_tol=self.rel, abs_tol=self.abs_tol)


if __name__ == "__main__":
    raise SystemExit(main())
