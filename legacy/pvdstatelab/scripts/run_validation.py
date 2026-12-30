"""Reproduce all scientific validation checks, tables and figures.

Usage
-----
    python scripts/run_validation.py
"""

from __future__ import annotations

from datetime import datetime
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from pvdstatelab.data.cases import (  # noqa: E402
    CASE_INFO,
    DEFAULT_NOISE,
    literature_case,
    synthetic_case,
)
from pvdstatelab.data.io import export_frame_csv, save_json, to_jsonable  # noqa: E402
from pvdstatelab.data.protocols import build_default_protocols  # noqa: E402
from pvdstatelab.data.synthetic import ALL_CHANNELS, generate_synthetic_observations  # noqa: E402
from pvdstatelab.inference.experiments import (  # noqa: E402
    evaluate_predictions,
    fit_steady_target_oes_benchmark,
    run_identification_experiment,
)
from pvdstatelab.physics.berg import derived_outputs  # noqa: E402
from pvdstatelab.solver.analysis import (  # noqa: E402
    analyze_scan,
    run_bidirectional_scan,
    run_scan_rate_study,
    solver_sensitivity_study,
    steady_consistency_for_simulation,
    sweep_hysteresis_parameter,
)
from pvdstatelab.solver.dynamic import simulate_protocol  # noqa: E402
from pvdstatelab.solver.steady import compute_steady_branch, find_steady_states  # noqa: E402
from pvdstatelab.visualization.static_figs import (  # noqa: E402
    plot_dynamics_report,
    plot_hysteresis_report,
    plot_identifiability_report,
    plot_parameter_effects_report,
    plot_solver_validation_report,
    plot_unidentifiable_report,
    plot_validation_report,
)

FIGURES = ROOT / "results" / "figures"
TABLES = ROOT / "results" / "tables"
CASES = ROOT / "results" / "cases"
for directory in (FIGURES, TABLES, CASES):
    directory.mkdir(parents=True, exist_ok=True)


def _steady_balance_error(state, params) -> float:
    out = derived_outputs(params, state.p_Pa, state.theta_target, state.theta_collector)
    kbt = 1.380649e-23 * params.gas_temperature_K
    q_pa = state.q_sccm * (101325.0 * 1.0e-6 / 60.0)
    inlet = q_pa / kbt
    sink = (
        float(out["pump_molecules_s"])
        + float(out["target_chemisorption_molecules_s"])
        + float(out["collector_chemisorption_molecules_s"])
    )
    return abs(inlet - sink) / max(inlet, 1.0)


def main() -> None:
    print("[1/8] Steady branches and steady-state roots")
    syn = synthetic_case()
    lit = literature_case()
    cases_payload = {
        "synthetic_lab": {
            "info": CASE_INFO["synthetic_lab"],
            "parameters_si": syn.to_dict(),
        },
        "literature_berg2005": {
            "info": CASE_INFO["literature_berg2005"],
            "parameters_si": lit.to_dict(),
        },
    }
    save_json(CASES / "cases.json", cases_payload)

    branch_syn = compute_steady_branch(syn)
    branch_lit = compute_steady_branch(lit)
    for name, branch in (("synthetic", branch_syn), ("literature", branch_lit)):
        export_frame_csv(
            pd.DataFrame(
                {
                    "q_sccm": branch.q_sccm,
                    "p_Pa": branch.p_Pa,
                    "theta_target": branch.theta_target,
                    "theta_collector": branch.theta_collector,
                    "relative_deposition_flux": branch.relative_deposition_flux,
                    "max_real_eigenvalue": branch.max_real_eigenvalue,
                    "stable": branch.stable,
                }
            ),
            TABLES / f"steady_branch_{name}.csv",
        )
    print("  synthetic folds:", branch_syn.metrics)
    print("  literature folds:", branch_lit.metrics)

    # Steady roots across representative flows (including bistable windows)
    root_rows = []
    q_examples = {
        "synthetic": [0.5, float(branch_syn.metrics["q_mid_hysteresis_sccm"]), 3.0],
        "literature": [2.0, float(branch_lit.metrics["q_mid_hysteresis_sccm"]), 8.0],
    }
    for case_key, params, q_list in (("synthetic", syn, q_examples["synthetic"]), ("literature", lit, q_examples["literature"])):
        for q in q_list:
            states = find_steady_states(params, q)
            for idx, state in enumerate(states):
                row = state.to_row()
                row.update({"case": case_key, "root_index": idx + 1, "n_roots": len(states)})
                row["steady_balance_rel_error"] = _steady_balance_error(state, params)
                root_rows.append(row)
    roots_df = pd.DataFrame(root_rows)
    export_frame_csv(roots_df, TABLES / "steady_states_examples.csv")
    max_steady_balance_error = float(roots_df["steady_balance_rel_error"].max())
    print("  max steady-state molecule balance relative error:", max_steady_balance_error)

    print("[2/8] Synthetic observations, dynamic runs, conservation and consistency")
    protocols, p_info = build_default_protocols(syn)
    obs = generate_synthetic_observations(syn, protocols, channels=ALL_CHANNELS, noise=DEFAULT_NOISE, seed=20261229)
    export_frame_csv(obs, ROOT / "results" / "synthetic_observations.csv")

    # Literature protocols too (same builders, case-specific flows)
    lit_protocols, lit_info = build_default_protocols(lit)

    dynamic_frames = []
    sims_by_name = {}
    consistency_rows = []
    closure_values = []
    theta_min, theta_max = np.inf, -np.inf
    nonneg_min = np.inf

    for case_key, params, protos in (("synthetic", syn, protocols), ("literature", lit, lit_protocols)):
        for protocol in protos:
            sim = simulate_protocol(params, protocol, compute_budget=True, rtol=1.0e-8)
            closure_values.append(float(np.max(sim.budget["relative_closure_error"])))
            theta_min = min(theta_min, float(sim.theta_target.min()), float(sim.theta_collector.min()))
            theta_max = max(theta_max, float(sim.theta_target.max()), float(sim.theta_collector.max()))
            nonneg_min = min(
                nonneg_min,
                float(sim.p_Pa.min()),
                float(sim.theta_target.min()),
                float(sim.theta_collector.min()),
                float(sim.derived["relative_deposition_flux"].min()),
                float(sim.derived["target_metal_sputter_flux_m2_s"].min()),
                float(sim.derived["target_compound_sputter_flux_m2_s"].min()),
                float(sim.derived["collector_metal_deposition_flux_m2_s"].min()),
                float(sim.derived["collector_compound_deposition_flux_m2_s"].min()),
            )
            if case_key == "synthetic":
                frame = sim.to_frame()
                dynamic_frames.append(frame)
                sims_by_name[protocol.name] = sim
            consistency = steady_consistency_for_simulation(params, sim)
            consistency_rows.append(
                {
                    "case": case_key,
                    "protocol_id": protocol.name,
                    "final_q_sccm": consistency["final_q_sccm"],
                    "steady_p_error_Pa": consistency["steady_p_error_Pa"],
                    "steady_theta_target_error": consistency["steady_theta_target_error"],
                    "steady_theta_collector_error": consistency["steady_theta_collector_error"],
                    "steady_relative_flux_error": consistency["steady_relative_flux_error"],
                }
            )
    export_frame_csv(pd.concat(dynamic_frames, ignore_index=True), TABLES / "dynamic_runs_synthetic.csv")
    consistency_df = pd.DataFrame(consistency_rows)
    export_frame_csv(consistency_df, TABLES / "steady_dynamic_consistency.csv")
    max_closure = max(closure_values)
    print("  coverage range:", theta_min, theta_max, "| nonneg min:", nonneg_min, "| max closure:", max_closure)
    print(consistency_df[["case", "protocol_id", "steady_p_error_Pa", "steady_theta_target_error", "steady_relative_flux_error"]].to_string(index=False))

    print("[3/8] Hysteresis scans and scan-rate convergence")
    q_low = float(p_info["q_low_sccm"])
    q_high = float(p_info["q_high_sccm"])
    scan = run_bidirectional_scan(syn, q_low, q_high, duration_s=200.0, n_points=401)
    scan_analysis = analyze_scan(scan, branch_syn)
    scan_df = pd.concat(
        [scan["forward"].to_frame().assign(scan_direction="forward"), scan["reverse"].to_frame().assign(scan_direction="reverse")],
        ignore_index=True,
    )
    export_frame_csv(scan_df, TABLES / "hysteresis_scan_synthetic.csv")
    save_json(TABLES / "hysteresis_metrics_synthetic.json", scan_analysis)
    rate_df = run_scan_rate_study(syn, branch_syn, q_low, q_high, base_duration_s=200.0, n_points=401, durations=[25.0, 50.0, 100.0, 200.0, 400.0])
    export_frame_csv(rate_df, TABLES / "scan_rate_convergence.csv")
    print(scan_analysis["forward"])
    print(scan_analysis["reverse"])
    print(rate_df[["duration_s", "forward_jump_sccm", "reverse_jump_sccm", "forward_finite_rate_lag_sccm", "reverse_finite_rate_lag_sccm"]].to_string(index=False))

    print("[4/8] Parameter influence sweeps")
    sweep_fields = ["pumping_speed_m3_s", "target_area_m2", "ion_current_density_A_m2", "alpha_target"]
    sweeps = {field: sweep_hysteresis_parameter(syn, field, n_points=15) for field in sweep_fields}
    sweeps_all = pd.concat(sweeps.values(), ignore_index=True)
    export_frame_csv(sweeps_all, TABLES / "parameter_sweeps.csv")
    for field, df in sweeps.items():
        print(f"  {field}: width {df['hysteresis_width_sccm'].min():.4g} -> {df['hysteresis_width_sccm'].max():.4g} sccm")

    print("[5/8] Solver sensitivity study")
    sens_df = solver_sensitivity_study(syn, protocols[0])
    export_frame_csv(sens_df, TABLES / "solver_sensitivity.csv")
    print(sens_df[["variant", "nfev", "max_abs_p_error_Pa", "max_abs_theta_t_error", "max_abs_rel_flux_error"]].to_string(index=False))
    default_solver_row = sens_df[sens_df["variant"] == "LSODA tol 1e-8"].iloc[0]

    print("[6/8] Identification experiment (synthetic data)")
    result = run_identification_experiment(
        "synthetic_lab",
        seed=20261229,
        channels=("p_Pa", "rel_flux"),
        run_profiles_flag=True,
        run_channel_comparison=True,
        max_nfev=100,
        n_profile_points=11,
        profile_max_nfev=50,
    )
    fit = result["fit"]
    truth = result["truth"]
    ident = result["identifiability"]
    profiles = result["profiles"]
    val_eval = result["validation_eval"]
    truth_val_eval = result["truth_validation_eval"]
    channel_comp = result["channel_comparison"]
    export_frame_csv(fit.to_frame(truth), TABLES / "fit_parameters.csv")
    fit_summary = fit.summary_dict()
    fit_summary["identifiability"] = ident
    fit_summary["train_overall"] = result["train_eval"]["overall"]
    fit_summary["validation_overall"] = val_eval["overall"]
    fit_summary["truth_validation_overall"] = truth_val_eval["overall"]
    save_json(TABLES / "fit_summary.json", fit_summary)
    export_frame_csv(val_eval["metrics"], TABLES / "validation_metrics.csv")
    export_frame_csv(val_eval["predictions"], TABLES / "validation_predictions.csv")
    profile_frames = []
    for name, prof in profiles.items():
        pf = prof.to_frame()
        profile_frames.append(pf)
        save_json(TABLES / f"profile_{name}.json", prof.summary_dict())
    export_frame_csv(pd.concat(profile_frames, ignore_index=True), TABLES / "profile_likelihood.csv")
    export_frame_csv(channel_comp["summary"], TABLES / "channel_comparison.csv")
    comp_payload = []
    for _, row in channel_comp["summary"].iterrows():
        key = row["key"]
        comp_payload.append(
            {
                "summary": row.to_dict(),
                "identifiability": {k: v for k, v in channel_comp["identifiability"][key].items() if k != "correlation"},
                "validation_overall": channel_comp["validation"][key]["overall"],
                "validation_metrics": channel_comp["validation"][key]["metrics"].to_dict(orient="records"),
            }
        )
    save_json(TABLES / "channel_comparison.json", comp_payload)
    print(fit.to_frame(truth).to_string(index=False))
    print("  identifiability:", ident["identifiable"], ident["flags"], "cond", ident["condition_number"])
    print("  train RMS/sigma:", result["train_eval"]["overall"]["rmse_over_sigma"], "| validation RMS/sigma:", val_eval["overall"]["rmse_over_sigma"], "| truth validation:", truth_val_eval["overall"]["rmse_over_sigma"])
    print(channel_comp["summary"][["key", "condition_number", "max_abs_correlation", "identifiable_no_profile", "val_rmse_over_sigma"]].to_string(index=False))
    for name, prof in profiles.items():
        print(f"  profile {name}: CI [{prof.ci_low:.6g}, {prof.ci_high:.6g}] bounded=({prof.ci_bounded_low},{prof.ci_bounded_high})")

    print("[7/8] Non-identifiability counterexample")
    bench = fit_steady_target_oes_benchmark(syn)
    bench_frames = []
    for label, f in (("A", bench["fit_a"]), ("B", bench["fit_b"])):
        bf = f.to_frame(bench["true_values"])
        bf.insert(0, "solution", label)
        bench_frames.append(bf)
    export_frame_csv(pd.concat(bench_frames, ignore_index=True), TABLES / "unidentifiable_fits.csv")
    export_frame_csv(bench["profile"].to_frame(), TABLES / "unidentifiable_profile.csv")
    save_json(
        TABLES / "unidentifiable_summary.json",
        {
            "fit_a": bench["fit_a"].summary_dict(),
            "fit_b": bench["fit_b"].summary_dict(),
            "identifiability": bench["identifiability"],
            "true_values": bench["true_values"],
            "true_ratio_yield_over_alpha": bench["true_ratio_yield_over_alpha"],
            "p_star_true_Pa": bench["p_star_true_Pa"],
            "p_star_a_Pa": bench["p_star_a_Pa"],
            "p_star_b_Pa": bench["p_star_b_Pa"],
            "profile": bench["profile"].summary_dict(),
        },
    )
    print("  fit A:", bench["fit_a"].param_dict(), "chi2", bench["fit_a"].chi2)
    print("  fit B:", bench["fit_b"].param_dict(), "chi2", bench["fit_b"].chi2)
    print("  verdict:", bench["identifiability"]["verdict"])
    print("  profile CI:", bench["profile"].ci_low, bench["profile"].ci_high, "bounded:", bench["profile"].ci_bounded_low, bench["profile"].ci_bounded_high)

    print("[8/8] Figures and validation summary")
    plot_hysteresis_report(branch_syn, scan, scan_analysis, FIGURES / "fig_hysteresis.png")
    plot_dynamics_report(
        {"Flow step up": sims_by_name["train_step_up"], "Flow step down": sims_by_name["train_step_down"]},
        FIGURES / "fig_dynamics.png",
    )
    plot_parameter_effects_report(sweeps, FIGURES / "fig_parameter_effects.png")
    plot_solver_validation_report(sens_df, rate_df, FIGURES / "fig_solver_validation.png")
    plot_validation_report(
        val_eval["predictions"],
        ["p_Pa", "rel_flux"],
        FIGURES / "fig_validation_predictions.png",
        truth_predictions=truth_val_eval["predictions"],
    )
    plot_identifiability_report(
        fit,
        profiles,
        channel_comp["summary"],
        ident,
        FIGURES / "fig_identifiability.png",
    )
    plot_unidentifiable_report(bench, FIGURES / "fig_unidentifiable.png")

    # ---------------------------------------------------------------- checks
    fit_rows = fit.to_frame(truth).set_index("parameter")
    max_rel_error = float(fit_rows["rel_error"].abs().max())
    max_abs_z = float(fit_rows["z_score"].abs().max())
    hold_consistency = consistency_df[consistency_df["protocol_id"].isin(["train_step_up", "train_step_down", "val_step_into_window"])]
    max_consistency_p = float(hold_consistency["steady_p_error_Pa"].max())
    max_consistency_theta = float(hold_consistency["steady_theta_target_error"].max())
    max_consistency_flux = float(hold_consistency["steady_relative_flux_error"].max())
    comparisons = {row["key"]: row for _, row in channel_comp["summary"].iterrows()}
    multi = comparisons["multi_p_flux"]
    single_p = comparisons["single_p"]
    single_flux = comparisons["single_flux"]
    rate_sorted = rate_df.sort_values("duration_s")
    shortest = rate_sorted.iloc[0]
    longest = rate_sorted.iloc[-1]
    prof_bounded = all(p.ci_bounded_low and p.ci_bounded_high for p in profiles.values())
    unid_profile = bench["profile"]

    checks = {
        "coverage_in_unit_interval": {
            "passed": bool(theta_min >= -1e-8 and theta_max <= 1.0 + 1e-8),
            "value": [float(theta_min), float(theta_max)],
            "criterion": "0 <= theta_t, theta_s <= 1 (tolerance 1e-8) across all simulated protocols",
        },
        "nonnegative_physical_quantities": {
            "passed": bool(nonneg_min >= -1e-9),
            "value": float(nonneg_min),
            "criterion": "p, coverages, fluxes and relative flux >= -1e-9",
        },
        "reactive_molecule_conservation": {
            "passed": bool(max_closure < 1.0e-8),
            "value": float(max_closure),
            "criterion": "max relative closed-budget error < 1e-8 (extended diagnostic ODE states)",
        },
        "steady_state_molecule_balance": {
            "passed": bool(max_steady_balance_error < 1.0e-10),
            "value": float(max_steady_balance_error),
            "criterion": "|inlet - pump - chemisorption| / inlet < 1e-10 at all reported steady roots",
        },
        "solver_tolerance_insensitivity": {
            "passed": bool(
                float(default_solver_row["max_abs_theta_t_error"]) < 1e-5
                and float(default_solver_row["max_abs_rel_flux_error"]) < 1e-5
                and float(default_solver_row["max_abs_p_error_Pa"]) < 1e-5
            ),
            "value": {
                "max_abs_p_error_Pa": float(default_solver_row["max_abs_p_error_Pa"]),
                "max_abs_theta_t_error": float(default_solver_row["max_abs_theta_t_error"]),
                "max_abs_rel_flux_error": float(default_solver_row["max_abs_rel_flux_error"]),
            },
            "criterion": "LSODA rtol=1e-8 vs tight Radau reference: errors < 1e-5",
        },
        "steady_dynamic_consistency": {
            "passed": bool(
                max_consistency_p < 1e-4 and max_consistency_theta < 1e-4 and max_consistency_flux < 1e-4
            ),
            "value": {
                "max_p_error_Pa": max_consistency_p,
                "max_theta_target_error": max_consistency_theta,
                "max_relative_flux_error": max_consistency_flux,
            },
            "criterion": "after long constant-flow holds, final dynamic state matches nearest steady state (<1e-4)",
        },
        "finite_rate_scan_convergence": {
            "passed": bool(
                abs(longest["forward_finite_rate_lag_sccm"]) < abs(shortest["forward_finite_rate_lag_sccm"])
                and abs(longest["reverse_finite_rate_lag_sccm"]) < abs(shortest["reverse_finite_rate_lag_sccm"])
                and abs(longest["forward_finite_rate_lag_sccm"]) < 0.5 * abs(shortest["forward_finite_rate_lag_sccm"])
                and abs(longest["reverse_finite_rate_lag_sccm"]) < 0.5 * abs(shortest["reverse_finite_rate_lag_sccm"])
            ),
            "value": {
                "duration_short_s": float(shortest["duration_s"]),
                "duration_long_s": float(longest["duration_s"]),
                "forward_lag_short_sccm": float(shortest["forward_finite_rate_lag_sccm"]),
                "forward_lag_long_sccm": float(longest["forward_finite_rate_lag_sccm"]),
                "reverse_lag_short_sccm": float(shortest["reverse_finite_rate_lag_sccm"]),
                "reverse_lag_long_sccm": float(longest["reverse_finite_rate_lag_sccm"]),
            },
            "criterion": "jump lags shrink by >2x and approach static folds as ramp duration increases 25 -> 400 s",
        },
        "identifiable_case_parameter_recovery": {
            "passed": bool(fit.success and max_rel_error < 0.05 and max_abs_z < 3.5),
            "value": {
                "max_abs_relative_error": max_rel_error,
                "max_abs_z_score": max_abs_z,
                "estimates": fit.param_dict(),
                "std_errors": fit.std_error_dict(),
            },
            "criterion": "synthetic recovery: success, max relative error < 5%, max |z| < 3.5",
        },
        "identifiable_case_diagnostics": {
            "passed": bool(ident["identifiable"] and prof_bounded and ident["practical_rank"] == len(fit.param_names)),
            "value": {
                "identifiable": ident["identifiable"],
                "condition_number": ident["condition_number"],
                "max_abs_correlation": ident["max_abs_correlation"],
                "profile_ci": {name: [p.ci_low, p.ci_high] for name, p in profiles.items()},
            },
            "criterion": "identifiability verdict true, full practical rank, all profile CIs bounded",
        },
        "independent_validation_prediction": {
            "passed": bool(0.5 <= val_eval["overall"]["rmse_over_sigma"] <= 1.5),
            "value": {
                "fit_rmse_over_sigma": val_eval["overall"]["rmse_over_sigma"],
                "truth_rmse_over_sigma": truth_val_eval["overall"]["rmse_over_sigma"],
                "held_out_protocols": sorted(val_eval["predictions"]["protocol_id"].unique().tolist()),
            },
            "criterion": "held-out validation standardized residual RMS in [0.5, 1.5] (noise-limited)",
        },
        "multi_channel_improves_precision": {
            "passed": bool(
                multi["alpha_target_std_error"] < single_p["alpha_target_std_error"]
                and multi["yield_compound_std_error"] < single_p["yield_compound_std_error"]
                and multi["condition_number"] < single_flux["condition_number"]
                and bool(single_flux["identifiable_no_profile"]) is False
                and bool(multi["identifiable_no_profile"]) is True
            ),
            "value": {
                "alpha_target_se_single_p": float(single_p["alpha_target_std_error"]),
                "alpha_target_se_multi": float(multi["alpha_target_std_error"]),
                "yield_compound_se_single_p": float(single_p["yield_compound_std_error"]),
                "yield_compound_se_multi": float(multi["yield_compound_std_error"]),
                "condition_single_flux": float(single_flux["condition_number"]),
                "condition_multi": float(multi["condition_number"]),
                "single_flux_flagged": not bool(single_flux["identifiable_no_profile"]),
            },
            "criterion": "multi-channel lowers SEs and condition number; flux-only is flagged for |r|>0.98",
        },
        "unidentifiable_counterexample": {
            "passed": bool(
                bench["fit_a"].chi2 < 1e-12
                and bench["fit_b"].chi2 < 1e-12
                and abs(bench["fit_a"].x[0] - bench["fit_b"].x[0]) > 0.1
                and not bench["identifiability"]["identifiable"]
                and (not unid_profile.ci_bounded_low)
                and (not unid_profile.ci_bounded_high)
                and bench["identifiability"]["practical_rank"] < 2
            ),
            "value": {
                "fit_a": bench["fit_a"].param_dict(),
                "fit_b": bench["fit_b"].param_dict(),
                "chi2_a": bench["fit_a"].chi2,
                "chi2_b": bench["fit_b"].chi2,
                "p_star_true_Pa": bench["p_star_true_Pa"],
                "p_star_a_Pa": bench["p_star_a_Pa"],
                "p_star_b_Pa": bench["p_star_b_Pa"],
                "practical_rank": bench["identifiability"]["practical_rank"],
                "conditional_number": bench["fit_a"].condition_number,
                "profile_ci": [unid_profile.ci_low, unid_profile.ci_high],
                "profile_ci_bounded": [unid_profile.ci_bounded_low, unid_profile.ci_bounded_high],
            },
            "criterion": "two distinct pairs fit chi2~0, practical rank<2, profile CI unbounded over full bounds",
        },
    }

    all_passed = all(bool(v["passed"]) for v in checks.values())
    headline = {
        "synthetic_Q_upper_fold_sccm": branch_syn.metrics["q_flow_upper_fold_sccm"],
        "synthetic_Q_lower_fold_sccm": branch_syn.metrics["q_flow_lower_fold_sccm"],
        "synthetic_hysteresis_width_sccm": branch_syn.metrics["hysteresis_width_sccm"],
        "synthetic_dynamic_forward_jump_sccm": scan_analysis["forward"]["jump_flow_sccm"],
        "synthetic_dynamic_reverse_jump_sccm": scan_analysis["reverse"]["jump_flow_sccm"],
        "max_conservation_closure_error": max_closure,
        "validation_rmse_over_sigma": val_eval["overall"]["rmse_over_sigma"],
        "fit_max_abs_relative_error": max_rel_error,
        "unidentifiable_chi2_A": bench["fit_a"].chi2,
        "all_checks_passed": all_passed,
    }
    summary = {
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "all_checks_passed": all_passed,
        "headline": headline,
        "checks": checks,
        "cases": {
            "synthetic_lab": {"parameters_si": syn.to_dict(), "branch_metrics": branch_syn.metrics, "protocol_info": p_info},
            "literature_berg2005": {"parameters_si": lit.to_dict(), "branch_metrics": branch_lit.metrics, "protocol_info": lit_info},
        },
        "conservation": {
            "max_relative_closure_error": max_closure,
            "per_protocol_max": float(max(closure_values)),
            "coverage_min": float(theta_min),
            "coverage_max": float(theta_max),
            "nonnegativity_min": float(nonneg_min),
            "max_steady_balance_rel_error": max_steady_balance_error,
        },
        "scan": {
            "analysis": scan_analysis,
            "rate_convergence": rate_df.to_dict(orient="records"),
        },
        "inference": {
            "seed": result["seed"],
            "channels": result["channels"],
            "fit_parameters": fit.to_frame(truth).to_dict(orient="records"),
            "identifiability": ident,
            "validation_overall": val_eval["overall"],
            "truth_validation_overall": truth_val_eval["overall"],
            "validation_metrics": val_eval["metrics"].to_dict(orient="records"),
            "profiles": {name: {k: v for k, v in prof.summary_dict().items() if k not in {"fixed_values", "chi2", "delta_chi2", "free_estimates"}} for name, prof in profiles.items()},
        },
        "channel_comparison": comp_payload,
        "unidentifiable": {
            "fit_a": bench["fit_a"].summary_dict(),
            "fit_b": bench["fit_b"].summary_dict(),
            "identifiability": bench["identifiability"],
            "profile": {k: v for k, v in unid_profile.summary_dict().items() if k not in {"fixed_values", "chi2", "delta_chi2", "free_estimates"}},
        },
    }
    save_json(ROOT / "results" / "validation_summary.json", summary)

    print("\n=== VALIDATION CHECKS ===")
    for name, item in checks.items():
        status = "PASS" if item["passed"] else "FAIL"
        print(f"[{status}] {name}: {to_jsonable(item['value'])}")
    print("ALL CHECKS PASSED:", all_passed)
    if not all_passed:
        failed = [k for k, v in checks.items() if not v["passed"]]
        raise SystemExit(f"Validation checks failed: {failed}")


if __name__ == "__main__":
    main()
