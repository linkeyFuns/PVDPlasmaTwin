"""Reproduce Phase 5 Mode C assimilation, UQ, surrogate and process-window artifacts.

Usage:
    python scripts/run_phase5_validation.py

Scope: synthetic Ar-Al DCMS Mode C demonstration (electrical + Ar OES + metal
absorption proxies), surrogate-assisted inference with physics refinement,
held-out operating-condition validation, UQ/identifiability, Mode C PlasmaState
export and simulation-only Berg process-window optimization.  No real device,
real experimental data or closed-loop control is involved.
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

from pvdplasmatwin.inference import (  # noqa: E402
    PARAMETER_NAMES,
    default_assimilation_config,
    export_mode_c_state,
    generate_synthetic_observations,
    optimize_nitride_process_window,
    run_assimilation_study,
)
from pvdplasmatwin.state import SCHEMA_VERSION, load_plasma_state, save_plasma_state  # noqa: E402
from pvdplasmatwin.state.io import to_jsonable  # noqa: E402
from pvdplasmatwin.surface import al_n2_synthetic_case  # noqa: E402
from pvdplasmatwin.visualization.phase5_figs import (  # noqa: E402
    plot_fusion_identifiability,
    plot_profile_likelihood,
    plot_surrogate_and_uq,
)

RESULTS = ROOT / "results"
PHASE5 = RESULTS / "phase5"
FIGURES = PHASE5 / "figures"
TABLES = PHASE5 / "tables"
STATES = PHASE5 / "states"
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

    print("[1/9] Synthetic Mode C observation model and datasets")
    config = default_assimilation_config(profile_grid_points=15)
    study = run_assimilation_study(config)
    model = study["model"]
    assisted = study["assisted_fit"]
    baseline = study["baseline_fit"]
    fusion = study["fusion"]
    surrogate = study["surrogate"]
    uq = study["uq"]
    validation = study["heldout_validation"]
    profiles = study["profiles"]
    speed = study["surrogate_speed"]

    train_frame = study["train_frame"]
    heldout_frame = study["heldout_frame"]
    # Deterministic reproducibility check for training replicate 0.
    repeat0 = generate_synthetic_observations(
        model,
        config.truth_parameters,
        config.reference_condition,
        channels=config.channels,
        relative_sigma=config.relative_sigma,
        seed=config.training_seed,
        dataset="train",
        condition_id="reference",
    )
    rep0 = train_frame[train_frame["replicate"] == 0].reset_index(drop=True)
    deterministic_train = bool(np.allclose(rep0["observed"], repeat0["observed"], rtol=0.0, atol=0.0))
    heldout_conditions = [str(c["name"]) for c in config.heldout_conditions]
    train_conditions = set(train_frame["condition_id"].unique())
    validation_conditions = set(heldout_frame["condition_id"].unique())
    obs_ok = bool(
        len(train_frame) == int(config.training_replicates) * len(config.channels) == 9
        and len(heldout_frame) == len(config.heldout_conditions) * len(config.channels) == 18
        and deterministic_train
        and train_conditions.isdisjoint(validation_conditions)
        and set(heldout_frame["dataset"]) == {"validation"}
        and set(train_frame["dataset"]) == {"train"}
        and set(train_frame["channel"]) == set(config.channels)
        and set(heldout_frame["channel"]) == set(config.channels)
        and np.all(train_frame["observed"].to_numpy() > 0.0)
        and np.all(heldout_frame["observed"].to_numpy() > 0.0)
        and np.all(train_frame["sigma"].to_numpy() > 0.0)
        and bool((train_frame["relative_sigma"] > 0.0).all())
        and len(validation_conditions) == 6
    )
    _write_csv(TABLES / "training_observations.csv", train_frame)
    _write_csv(TABLES / "heldout_observations.csv", heldout_frame)
    add_check(
        "P5-OBS-01",
        "Synthetic Mode C observation model: electrical current + Ar OES proxy + metal absorption density, deterministic replicates, disjoint held-out conditions",
        obs_ok,
        {
            "channels": list(config.channels),
            "relative_sigma": dict(config.relative_sigma),
            "training_rows": int(len(train_frame)),
            "training_replicates": int(config.training_replicates),
            "heldout_rows": int(len(heldout_frame)),
            "heldout_conditions": heldout_conditions,
            "deterministic_training_replicate": deterministic_train,
            "train_vs_holdout_conditions_disjoint": train_conditions.isdisjoint(validation_conditions),
        },
        "3 channels; 3 replicates x3 =9 training rows; 6 heldout conditions x3 =18 rows; disjoint; deterministic; positive values/sigmas",
        "tables/training_observations.csv; tables/heldout_observations.csv",
    )

    # ------------------------------------------------------------------ 2 fusion identifiability
    print("[2/9] Progressive multi-observation fusion identifiability")
    fusion_table = fusion["table"]
    _write_csv(TABLES / "fusion_identifiability.csv", fusion_table)
    _write_json(TABLES / "fusion_identifiability_details.json", fusion["details"])
    by_subset = fusion_table.set_index("subset")
    full_row = by_subset.loc["full_fusion"]
    full_std = [float(full_row[f"relative_std_{name}"]) for name in PARAMETER_NAMES]
    fusion_ok = bool(
        int(by_subset.loc["electrical_only", "rank"]) == 1
        and not bool(by_subset.loc["electrical_only", "identifiable"])
        and math.isinf(float(by_subset.loc["electrical_only", "condition_number"]))
        and int(by_subset.loc["electrical_plus_oes", "rank"]) == 2
        and not bool(by_subset.loc["electrical_plus_oes", "identifiable"])
        and math.isinf(float(by_subset.loc["electrical_plus_oes", "condition_number"]))
        and int(full_row["rank"]) == 3
        and bool(full_row["identifiable"])
        and math.isfinite(float(full_row["condition_number"]))
        and float(full_row["condition_number"]) < 10.0
        and all(np.isfinite(v) and v > 0.0 for v in full_std)
        and np.all(np.isnan([float(by_subset.loc["electrical_only", f"relative_std_{n}"]) for n in PARAMETER_NAMES]))
        and np.all(np.isnan([float(by_subset.loc["electrical_plus_oes", f"relative_std_{n}"]) for n in PARAMETER_NAMES]))
    )
    add_check(
        "P5-FUSION-01",
        "Single-point fusion progression: electrical-only rank 1/3, +Ar OES rank 2/3, +metal absorption rank 3/3 with finite condition number and covariance",
        fusion_ok,
        {
            "electrical_only": {
                "rank": int(by_subset.loc["electrical_only", "rank"]),
                "identifiable": bool(by_subset.loc["electrical_only", "identifiable"]),
                "condition_number": float(by_subset.loc["electrical_only", "condition_number"]),
                "singular_values": by_subset.loc["electrical_only", "singular_values"],
            },
            "electrical_plus_oes": {
                "rank": int(by_subset.loc["electrical_plus_oes", "rank"]),
                "identifiable": bool(by_subset.loc["electrical_plus_oes", "identifiable"]),
                "condition_number": float(by_subset.loc["electrical_plus_oes", "condition_number"]),
                "singular_values": by_subset.loc["electrical_plus_oes", "singular_values"],
            },
            "full_fusion": {
                "rank": int(full_row["rank"]),
                "identifiable": bool(full_row["identifiable"]),
                "condition_number": float(full_row["condition_number"]),
                "relative_std_errors": dict(zip(PARAMETER_NAMES, full_std)),
            },
        },
        "ranks 1,2,3; electrical/+OES non-identifiable condition inf; full rank 3 finite condition <10; finite covariance/std only full",
        "tables/fusion_identifiability.csv; tables/fusion_identifiability_details.json; figures/phase5_fusion_identifiability.png",
    )

    # ------------------------------------------------------------------ 3 assimilation truth recovery
    print("[3/9] Mode C assimilation truth recovery and baseline comparison")
    parameter_table = uq["parameter_table"].copy()
    fit_param_dict = assisted.param_dict()
    fit_parameter_frame = pd.DataFrame(
        [
            {
                "parameter": name,
                "truth": float(assisted.truth[j]),
                "estimate": float(assisted.x[j]),
                "std_error": float(assisted.std_errors[j]),
                "relative_std_error": float(assisted.relative_std_errors[j]),
                "relative_error": float(assisted.truth_relative_errors[j]),
                "z_score": float(assisted.truth_z_scores[j]),
                "lower_95_linear": float(parameter_table.iloc[j]["lower_95_linear"]),
                "upper_95_linear": float(parameter_table.iloc[j]["upper_95_linear"]),
            }
            for j, name in enumerate(PARAMETER_NAMES)
        ]
    )
    _write_csv(TABLES / "fit_parameters.csv", fit_parameter_frame)
    _write_csv(TABLES / "uq_parameters.csv", parameter_table)
    baseline_payload = {
        "x": baseline["x"].tolist(),
        "timing_s": baseline["time_s"],
        "nfev": baseline["nfev"],
        "chi2": baseline["chi2"],
        "cost": baseline["cost"],
        "rank": baseline["rank"],
        "condition_number": baseline["condition_number"],
        "identifiable": baseline["identifiable"],
        "std_errors": baseline["std_errors"].tolist(),
        "correlation": baseline["correlation"].tolist(),
        "singular_values": baseline["singular_values"].tolist(),
    }
    _write_json(TABLES / "baseline_physics_fit.json", baseline_payload)
    baseline_x_diff = float(np.max(np.abs(baseline["x"] - assisted.x) / np.abs(assisted.x)))
    baseline_chi2_diff = abs(float(baseline["chi2"]) - float(assisted.chi2)) / max(abs(float(assisted.chi2)), 1e-30)
    truth_recovery_ok = bool(
        int(assisted.rank) == 3
        and bool(assisted.identifiable)
        and 0.3 <= float(assisted.reduced_chi2) <= 1.8
        and float(np.max(np.abs(assisted.truth_relative_errors))) < 0.05
        and float(np.max(np.abs(assisted.truth_z_scores))) < 3.0
        and int(baseline["rank"]) == 3
        and bool(baseline["identifiable"])
        and baseline_x_diff < 1.0e-4
        and baseline_chi2_diff < 1.0e-4
    )
    assisted_summary = assisted.summary()
    assisted_summary["physics_residual_norm"] = float(np.linalg.norm(assisted.residual))
    assisted_summary["baseline_comparison"] = {
        "baseline_x": baseline["x"].tolist(),
        "baseline_time_s": baseline["time_s"],
        "max_relative_parameter_difference_vs_baseline": baseline_x_diff,
        "chi2_relative_difference_vs_baseline": baseline_chi2_diff,
        "assisted_fit_only_time_s": float(assisted.timing["assisted_fit_only_time_s"]),
        "baseline_over_assisted_fit_only_speedup": float(
            baseline["time_s"] / assisted.timing["assisted_fit_only_time_s"]
        ),
    }
    _write_json(TABLES / "assimilation_summary.json", assisted_summary)
    add_check(
        "P5-ASSIM-01",
        "Mode C multi-observation assimilation recovers synthetic truth and matches physics-only baseline fit",
        truth_recovery_ok,
        {
            "rank": int(assisted.rank),
            "identifiable": bool(assisted.identifiable),
            "condition_number": float(assisted.condition_number),
            "reduced_chi2": float(assisted.reduced_chi2),
            "chi2": float(assisted.chi2),
            "dof": int(assisted.dof),
            "estimates": fit_param_dict,
            "truth_relative_errors": assisted.truth_relative_errors.tolist(),
            "truth_z_scores": assisted.truth_z_scores.tolist(),
            "baseline_max_relative_parameter_difference": baseline_x_diff,
            "baseline_chi2_relative_difference": baseline_chi2_diff,
        },
        "rank 3 identifiable; reduced chi2 in [0.3,1.8]; truth rel err <5%; |z|<3; baseline params agree <1e-4 and chi2 <1e-4",
        "tables/fit_parameters.csv; tables/assimilation_summary.json; tables/baseline_physics_fit.json",
    )

    # ------------------------------------------------------------------ 4 held-out validation
    print("[4/9] Held-out operating-condition validation")
    _write_csv(TABLES / "heldout_validation_predictions.csv", validation["frame"])
    _write_csv(TABLES / "heldout_validation_metrics.csv", validation["per_condition"])
    _write_json(TABLES / "heldout_validation_overall.json", validation["overall"])
    heldout_ok = bool(
        validation["overall"]["n"] == 18
        and 0.5 <= validation["overall"]["rmse_over_sigma"] <= 1.5
        and float(validation["per_condition"]["rmse_over_sigma"].max()) < 2.0
        and math.isfinite(validation["overall"]["chi2"])
        and train_conditions.isdisjoint(validation_conditions)
    )
    add_check(
        "P5-VALID-01",
        "Assimilated parameters predict held-out DC operating conditions at noise-limited standardized residuals",
        heldout_ok,
        {
            "n_heldout_residuals": int(validation["overall"]["n"]),
            "rmse_over_sigma": float(validation["overall"]["rmse_over_sigma"]),
            "mae_over_sigma": float(validation["overall"]["mae_over_sigma"]),
            "max_abs_standardized_residual": float(validation["overall"]["max_abs_standardized_residual"]),
            "per_condition_rmse_max": float(validation["per_condition"]["rmse_over_sigma"].max()),
            "heldout_conditions": heldout_conditions,
        },
        "n=18; overall RMSE/sigma in [0.5,1.5]; per-condition max <2; heldout conditions disjoint from fit",
        "tables/heldout_validation_predictions.csv; tables/heldout_validation_metrics.csv; tables/heldout_validation_overall.json",
    )

    # ------------------------------------------------------------------ 5 UQ & profiles
    print("[5/9] Parameter/output uncertainty, Monte Carlo check and profile likelihood")
    _write_csv(TABLES / "uq_outputs.csv", uq["output_table"])
    profile_frames = {}
    for key, frame in profiles["profiles"].items():
        profile_frames[key] = frame
        _write_csv(TABLES / f"profile_{key}.csv", frame)
    profiles_meta = {
        "threshold_95": float(profiles["threshold"]),
        "grid_eta_abs": list(map(float, profiles["grid"])),
        "intervals_95": {key: dict(value) for key, value in profiles["intervals"].items()},
        "max_delta_chi2": {key: float(frame["delta_cost"].max()) for key, frame in profile_frames.items()},
        "method": "surrogate response surface for fast profile sweep; final parameters/covariance/state are physics-based",
    }
    _write_json(TABLES / "profile_summary.json", profiles_meta)
    full_interval = profiles["intervals"]["full_fusion"]
    electrical_interval = profiles["intervals"]["electrical_only"]
    full_profile_ok = bool(
        full_interval["bounded_lower"]
        and full_interval["bounded_upper"]
        and full_interval["lower"] <= float(assisted.truth[0]) <= full_interval["upper"]
    )
    weak_profile_ok = bool(
        not electrical_interval["bounded_lower"]
        and not electrical_interval["bounded_upper"]
        and float(profiles["profiles"]["electrical_only"]["delta_cost"].max()) < 1.0e-6
    )
    ratios = uq["output_table"]["mc_to_linear_ratio"].to_numpy(dtype=float)
    uq_ok = bool(
        bool(parameter_table["truth_inside_95_linear"].all())
        and float(np.max(np.abs(assisted.truth_z_scores))) < 3.0
        and np.all(np.isfinite(ratios))
        and np.all((ratios >= 0.75) & (ratios <= 1.25))
        and bool(uq["output_table"]["truth_in_2sigma_linear"].all())
        and bool(uq["output_table"]["truth_in_mc_90pct"].all())
        and math.isfinite(float(uq["metal_ion_density_relative_sigma_linear"]))
        and full_profile_ok
        and weak_profile_ok
    )
    add_check(
        "P5-UQ-01",
        "Parameter/output UQ: covariance intervals contain truth, Monte Carlo agrees with linear propagation, full-fusion profile bounded while electrical-only profile is flat/unbounded",
        uq_ok,
        {
            "parameter_table": parameter_table.to_dict(orient="records"),
            "output_relative_sigma": uq["output_table"][
                ["output", "relative_sigma_linear", "relative_sigma_mc_surrogate", "mc_to_linear_ratio"]
            ].to_dict(orient="records"),
            "metal_ion_density_relative_sigma_linear": float(uq["metal_ion_density_relative_sigma_linear"]),
            "mc_in_domain_fraction": float(uq["in_domain_mc_fraction"]),
            "full_fusion_profile_interval_95": full_interval,
            "electrical_only_profile_interval_95": electrical_interval,
            "electrical_only_profile_max_delta_cost": float(profile_frames["electrical_only"]["delta_cost"].max()),
            "full_fusion_profile_max_delta_cost": float(profile_frames["full_fusion"]["delta_cost"].max()),
        },
        "truth inside 95% linear intervals; MC/linear ratio in [0.75,1.25]; truth in 2σ linear and MC 90%; full profile bounded containing truth; electrical-only flat delta<1e-6 and unbounded",
        "tables/uq_parameters.csv; tables/uq_outputs.csv; tables/profile_summary.json; tables/profile_*.csv; figures/phase5_profile_likelihood.png",
    )

    # ------------------------------------------------------------------ 6 surrogate error/speed
    print("[6/9] Bounded-domain Chebyshev surrogate accuracy and speed evidence")
    error_summary = study["surrogate_error_summary"]
    surrogate_errors = study["surrogate_errors"]
    _write_csv(TABLES / "surrogate_error_summary.csv", error_summary)
    _write_csv(TABLES / "surrogate_test_points.csv", surrogate_errors)
    speed_payload = {
        **speed.to_dict(),
        "surrogate_metadata": surrogate.metadata(),
        "assisted_fit_only_time_s": float(assisted.timing["assisted_fit_only_time_s"]),
        "assisted_including_training_time_s": float(assisted.timing["assisted_including_training_s"]),
        "baseline_physics_fit_time_s": float(baseline["time_s"]),
        "speedup_fit_only": float(baseline["time_s"] / assisted.timing["assisted_fit_only_time_s"]),
        "speedup_including_training": float(baseline["time_s"] / assisted.timing["assisted_including_training_s"]),
        "amortized_break_even_fits": float(
            assisted.timing["surrogate_training_time_s"]
            / max(baseline["time_s"] - assisted.timing["assisted_fit_only_time_s"], 1.0e-12)
        ),
    }
    _write_json(TABLES / "surrogate_speed.json", speed_payload)
    max_surrogate_error = float(error_summary["max_relative_error"].max())
    max_mean_error = float(error_summary["mean_relative_error"].max())
    fit_only_speedup = speed_payload["speedup_fit_only"]
    surrogate_ok = bool(
        max_surrogate_error < 0.01
        and max_mean_error < 0.005
        and float(speed.speedup) > 100.0
        and fit_only_speedup > 2.0
        and surrogate.metadata()["n_training_nodes"] == (config.surrogate_nodes**3)
        and surrogate.metadata()["trained"] is True
        and baseline_x_diff < 1.0e-4
    )
    add_check(
        "P5-SURROGATE-01",
        "Bounded-domain Chebyshev surrogate meets error/speed evidence and is used only to accelerate physics-refined inference",
        surrogate_ok,
        {
            "max_relative_error": max_surrogate_error,
            "max_mean_relative_error": max_mean_error,
            "error_by_output": error_summary.to_dict(orient="records"),
            "forward_eval_speedup": float(speed.speedup),
            "surrogate_per_eval_us": float(speed.surrogate_per_eval_s * 1.0e6),
            "physics_per_eval_ms": float(speed.physics_per_eval_s * 1.0e3),
            "fit_only_speedup": fit_only_speedup,
            "fit_including_training_speedup": speed_payload["speedup_including_training"],
            "amortized_break_even_fits": speed_payload["amortized_break_even_fits"],
            "n_training_nodes": surrogate.metadata()["n_training_nodes"],
        },
        "max surrogate rel error <1%; mean <0.5%; forward speedup >100x; fit-only speedup >2x; final parameters physics-refined matching baseline <1e-4",
        "tables/surrogate_error_summary.csv; tables/surrogate_test_points.csv; tables/surrogate_speed.json; figures/phase5_surrogate_uq.png",
    )

    # ------------------------------------------------------------------ 7 Mode C export
    print("[7/9] Mode C PlasmaState export with uncertainty and provenance")
    state = export_mode_c_state(
        model,
        assisted,
        uq,
        state_id="phase5-ar-al-assimilated-mode-c",
        heldout_overall=validation["overall"],
        profiles=profiles["intervals"],
    )
    state.validate()
    manifest = save_plasma_state(state, STATES / "ar_al_assimilated_mode_c.json")
    loaded = load_plasma_state(manifest)
    loaded.validate()
    physics_check = model.predict(assisted.x)
    export_payload = {
        "state_manifest": manifest.relative_to(RESULTS).as_posix(),
        "summary": loaded.summary(),
        "mode": loaded.mode,
        "uncertainty_keys": sorted(loaded.uncertainty.keys()),
        "uncertainty": {key: float(np.asarray(value).reshape(-1)[0]) for key, value in loaded.uncertainty.items()},
        "provenance_model": loaded.provenance["model"],
        "power_input": loaded.provenance["power_input"],
        "mode_c_present": "mode_c_assimilation" in loaded.provenance,
        "heldout_rmse_over_sigma": loaded.provenance["mode_c_assimilation"]["heldout_validation"]["rmse_over_sigma"],
        "roundtrip_electron_density_error": float(
            abs(loaded.electron_density_m3[0, 0] - state.electron_density_m3[0, 0])
        ),
        "physics_prediction_Te_eV": float(physics_check["electron_temperature_eV"]),
        "physics_prediction_ne_m3": float(physics_check["electron_density_m3"]),
    }
    _write_json(TABLES / "export_summary_phase5.json", export_payload)
    export_ok = bool(
        loaded.mode == "C"
        and loaded.schema_version == SCHEMA_VERSION
        and set(loaded.uncertainty.keys()) == {"electron_density_m3", "electron_temperature_eV", "species/Al", "species/Al+"}
        and all(float(np.asarray(v).reshape(-1)[0]) > 0.0 for v in loaded.uncertainty.values())
        and loaded.provenance["power_input"] == "mode_C_assimilated_absorbed_power"
        and loaded.provenance["model"] == "ar_metal_0d_global_model"
        and "mode_c_assimilation" in loaded.provenance
        and loaded.provenance["mode_c_assimilation"]["rank"] == 3
        and loaded.provenance["mode_c_assimilation"]["identifiable"] is True
        and loaded.provenance["mode_c_assimilation"]["heldout_validation"]["rmse_over_sigma"] == float(
            validation["overall"]["rmse_over_sigma"]
        )
        and loaded.applicability["assimilation_mode"] == "C"
        and loaded.applicability["observations_origin"] == "synthetic"
        and loaded.applicability["status"] == "synthetic_benchmark"
        and loaded.electron_temperature_eV[0, 0] == pytest_approx(float(physics_check["electron_temperature_eV"]), rel=1e-10)
        and loaded.electron_density_m3[0, 0] == pytest_approx(float(physics_check["electron_density_m3"]), rel=1e-10)
        and export_payload["roundtrip_electron_density_error"] == 0.0
    )
    add_check(
        "P5-EXPORT-01",
        "Mode C PlasmaState export validates/roundtrips with parameter-propagated uncertainties and full assimilation provenance",
        export_ok,
        {
            "mode": loaded.mode,
            "n_times": loaded.n_times,
            "species": list(loaded.species_ids),
            "uncertainty": export_payload["uncertainty"],
            "power_input": loaded.provenance["power_input"],
            "heldout_rmse_over_sigma": export_payload["heldout_rmse_over_sigma"],
            "physics_prediction_Te_eV": export_payload["physics_prediction_Te_eV"],
            "physics_prediction_ne_m3": export_payload["physics_prediction_ne_m3"],
        },
        f"mode C; uncertainty 4 positive keys; provenance assimilation rank3/heldout; applicability synthetic Mode C; schema {SCHEMA_VERSION} (v0.1 load migration preserved); roundtrip exact",
        "tables/export_summary_phase5.json; states/ar_al_assimilated_mode_c.json",
    )

    # ------------------------------------------------------------------ 8 process optimization
    print("[8/9] Simulation-only Berg process-window optimization")
    opt = optimize_nitride_process_window(al_n2_synthetic_case())
    opt_scan = opt["scan"]
    _write_csv(TABLES / "process_optimization_scan.csv", opt_scan)
    opt_summary = {
        "best": opt["best"],
        "baseline": opt["baseline"],
        "objective_improvement_fraction_vs_baseline": opt["objective_improvement_fraction_vs_baseline"],
        "constraints": opt["constraints"],
        "scope": opt["scope"],
        "n_feasible_rows": int(opt_scan["feasible"].sum()),
    }
    _write_json(TABLES / "process_optimization_summary.json", opt_summary)
    improvement = opt["objective_improvement_fraction_vs_baseline"]
    best = opt["best"]
    baseline_opt = opt["baseline"]
    opt_ok = bool(
        best is not None
        and baseline_opt is not None
        and bool(best["feasible"]) is True
        and float(best["theta_target"]) <= float(opt["constraints"]["max_target_coverage"]) + 1.0e-12
        and str(best["branch"]) == "low_p"
        and float(best["flow_sccm"]) != float(baseline_opt["flow_sccm"])
        and improvement is not None
        and float(improvement) > 0.20
        and bool(baseline_opt["feasible"]) is True
        and int(opt_scan["feasible"].sum()) > 10
        and "no real device" in opt["scope"].lower()
        and "closed-loop" in opt["scope"].lower()
    )
    add_check(
        "P5-OPT-01",
        "Simulation-layer N2 process-window optimization increases compound deposition flux under target-coverage constraint (no real device/closed loop)",
        opt_ok,
        {
            "best": {
                "flow_sccm": float(best["flow_sccm"]),
                "theta_target": float(best["theta_target"]),
                "compound_deposition_flux_m2_s": float(best["compound_deposition_flux_m2_s"]),
                "film_compound_fraction_proxy": float(best["film_compound_fraction_proxy"]),
                "branch": str(best["branch"]),
                "mode": str(best["mode"]),
                "feasible": bool(best["feasible"]),
            },
            "baseline_flow_sccm": float(baseline_opt["flow_sccm"]),
            "baseline_compound_deposition_flux_m2_s": float(baseline_opt["compound_deposition_flux_m2_s"]),
            "objective_improvement_fraction": float(improvement),
            "n_feasible_rows": int(opt_scan["feasible"].sum()),
        },
        "stable feasible optimum; theta_target <=0.5; improvement >20%; flow differs from baseline; scope states simulation-only/no closed-loop",
        "tables/process_optimization_scan.csv; tables/process_optimization_summary.json",
    )

    # ------------------------------------------------------------------ 9 finite registry & figures/summary
    print("[9/9] Finite-domain registry, figures, summary and report")
    plot_fusion_identifiability(fusion["details"], fusion_table, FIGURES / "phase5_fusion_identifiability.png")
    plot_profile_likelihood(profiles["profiles"], profiles["intervals"], float(assisted.truth[0]), FIGURES / "phase5_profile_likelihood.png")
    plot_surrogate_and_uq(error_summary, speed, uq["output_table"], validation["frame"], FIGURES / "phase5_surrogate_uq.png")

    registry_rows = [
        {
            "id": "D1_mode_c_multi_observation_fusion",
            "kind": "domain",
            "scope": "Synthetic Ar-Al DCMS Mode C fusion of electrical current diagnostic + Ar OES proxy + metal absorption density",
            "condition": "DC V=-350 V, I=2 A, target 50 cm2, p=0.5 Pa; truth params [eta_abs=0.70, wall_loss_scale=1.0, sputter_yield_scale=1.0]; relative sigmas 2%/3%/4%",
            "evidence": "tables/fusion_identifiability.csv; tables/fusion_identifiability_details.json; figures/phase5_fusion_identifiability.png",
            "notes": "Observations are synthetic instrument proxies (OES calibration 1e-22 arbitrary units; no real OES calibration). Progressive rank 1->2->3 and condition ~5.2.",
        },
        {
            "id": "D2_mode_c_assimilation_and_uq",
            "kind": "domain",
            "scope": "Synthetic truth recovery, covariance/profile/Monte Carlo UQ and held-out operating-condition validation",
            "condition": "3 training replicates x3 channels =9 residuals; seed 20261230; 6 held-out DC conditions x3 channels =18 residuals (seed 20261231+i); fitted by surrogate search + physics refinement",
            "evidence": "tables/fit_parameters.csv; tables/assimilation_summary.json; tables/uq_outputs.csv; tables/heldout_validation_predictions.csv; tables/profile_summary.json",
            "notes": "Synthetic noise only; parameter truth recovered within ~1%, held-out RMSE/sigma ~1.14; linear and MC output UQ agree ~3%; no real experiment.",
        },
        {
            "id": "D3_bounded_domain_chebyshev_surrogate",
            "kind": "domain",
            "scope": "Bounded-domain 3D Chebyshev response surface for inference acceleration",
            "condition": "Box eta_abs in [0.55,0.85], wall_scale in [0.70,1.40], yield_scale in [0.80,1.20]; 3^3=27 physics nodes; 6 outputs; log-space interpolation; random interior test points",
            "evidence": "tables/surrogate_error_summary.csv; tables/surrogate_test_points.csv; tables/surrogate_speed.json; figures/phase5_surrogate_uq.png",
            "notes": f"Max relative error {max_surrogate_error*100:.2f}%; forward eval speedup ~{speed.speedup:.0f}x; used only for search/profile acceleration; final parameters/covariance/state are physics-refined; outside domain raises/falls back to physics.",
        },
        {
            "id": "D4_mode_c_plasma_state_export",
            "kind": "domain",
            "scope": "Mode C assimilated PlasmaState v0.1 with propagated uncertainty and provenance",
            "condition": "Physics state at fitted parameters reference condition; delta-method uncertainty for ne, Te, Al, Al+; provenance includes observations, fit/covariance, profile intervals, heldout validation, surrogate metadata",
            "evidence": "tables/export_summary_phase5.json; states/ar_al_assimilated_mode_c.json",
            "notes": "Schema v0.1 unchanged; mode_C_assimilated_absorbed_power; no new fields; synthetic observations.",
        },
        {
            "id": "D5_simulation_process_optimization",
            "kind": "domain",
            "scope": "Simulation-layer N2 flow optimization on synthetic Berg steady states",
            "condition": "Q in [0.50,1.20] sccm; maximize compound deposition flux subject to stable state and theta_target <=0.5; baseline Q=0.80 sccm",
            "evidence": "tables/process_optimization_scan.csv; tables/process_optimization_summary.json",
            "notes": "Optimum Q~0.946 sccm, theta_t~0.464, compound flux improvement ~55%; simulation-only no real device/closed-loop control.",
        },
        {
            "id": "D6_unidentifiability_reporting",
            "kind": "domain",
            "scope": "Weak/unidentifiable observation-subset reporting",
            "condition": "Same reference condition and parameter vector; electrical-only (1 obs), electrical+OES (2 obs), full (3 obs)",
            "evidence": "tables/fusion_identifiability.csv; tables/profile_electrical_only.csv; tables/profile_full_fusion.csv; figures/phase5_profile_likelihood.png",
            "notes": "Rank-deficient cases report NaN standard errors/infinite condition number; electrical-only profile flat/unbounded; no pseudo-unique solution issued.",
        },
        {
            "id": "E1_real_experiment_or_device",
            "kind": "exclusion",
            "scope": "Real OES calibration, real electrical/absorption measurements, real device validation and closed-loop control",
            "condition": "Not used/performed; all observations and noise synthetic",
            "evidence": "tables/training_observations.csv; tables/heldout_observations.csv; docs/data_assimilation.md",
            "notes": "No real instrument calibration, no experimental data, no device connection or control; OES calibration constant is an arbitrary synthetic scale.",
        },
        {
            "id": "E2_end_to_end_black_box_surrogate",
            "kind": "exclusion",
            "scope": "End-to-end black-box process->Te/ne machine-learning surrogate",
            "condition": "Not trained/deployed",
            "evidence": "tables/surrogate_speed.json; docs/decision ADR-0007",
            "notes": "Surrogate is a bounded-domain physics-generated Chebyshev response surface for search/profile acceleration only; final results are physics-refined and verified; outside-domain raises or falls back to physics.",
        },
        {
            "id": "E3_real_material_and_plasma_data",
            "kind": "exclusion",
            "scope": "Real Ar/Al collision data, real target closures and real-mode-C observations",
            "condition": "Synthetic Phase 2/3 data only",
            "evidence": "docs/data_provenance.md; docs/data_assimilation.md",
            "notes": "No real atomic or material data; all inference/validation is synthetic-benchmark scope.",
        },
        {
            "id": "E4_global_multiobjective_optimization",
            "kind": "exclusion",
            "scope": "Global/multi-objective optimization, design of experiments and production control",
            "condition": "Only a 1D simulation-layer Berg flow scan demonstrated",
            "evidence": "tables/process_optimization_summary.json",
            "notes": "No real-time optimization, hardware actuation or closed-loop control; multi-objective/robust optimization remains future work.",
        },
        {
            "id": "E5_pulsed_surface_and_n2_chemistry",
            "kind": "exclusion",
            "scope": "Pulse-resolved surface coupling, detailed N/N2 plasma chemistry, N2 CR/spectra, time-resolved OES",
            "condition": "Out of scope; steady Berg and time-averaged plasma coupling only",
            "evidence": "docs/berg_surface.md; docs/data_assimilation.md",
            "notes": "Phase 5 assimilation uses steady Ar-Al DCMS Mode B at a DC operating point; no time-resolved HiPIMS/reactive coupling.",
        },
        {
            "id": "E6_metal_cr_spectra_arspec",
            "kind": "exclusion",
            "scope": "Metal CR models, optical spectra and ArSpecTwin coupling",
            "condition": "Separate task; no dependency",
            "evidence": "AGENTS.md",
            "notes": "No ArSpecTwin imports/calls; no metal CR/spectra.",
        },
        {
            "id": "E7_out_of_domain_extrapolation",
            "kind": "exclusion",
            "scope": "Extrapolation outside the surrogate box or outside plasma rate validity",
            "condition": "Surrogate raises/falls back outside box; physics state restricted to synthetic validity Te in [1,5] eV",
            "evidence": "tables/surrogate_speed.json; tables/assimilation_summary.json",
            "notes": "No extrapolation claim for closure parameters or process conditions outside declared bounds; non-Maxwellian EEDF not considered.",
        },
        {
            "id": "E8_plasma_state_schema_extension",
            "kind": "exclusion",
            "scope": "New PlasmaState fields for observation/UQ/surrogate metadata",
            "condition": "No Phase 5-specific fields added; Mode C reuses core state fields, uncertainty mapping and provenance/applicability",
            "evidence": "tables/export_summary_phase5.json; docs/plasma_state_contract.md",
            "notes": "Current additive schema is 0.2.0 (Phase 16B ADR-0018) and v0.1 manifests migrate on load; Phase 5 metadata remains in provenance/applicability/uncertainty.",
        },
    ]
    registry = pd.DataFrame(registry_rows)
    _write_csv(TABLES / "phase5_finite_domain_registry.csv", registry)
    finite_ok = bool(
        (registry["kind"] == "domain").sum() >= 5
        and (registry["kind"] == "exclusion").sum() >= 7
        and registry["evidence"].str.len().gt(0).all()
        and registry["notes"].str.len().gt(0).all()
    )
    add_check(
        "P5-FINITE-01",
        "Phase 5 finite-domain registry covers fusion/assimilation/UQ/surrogate/optimization domains and explicit exclusions (real data, black-box surrogate, global optimization, pulsed/N2 chemistry, spectra)",
        finite_ok,
        {"domains": int((registry["kind"] == "domain").sum()), "exclusions": int((registry["kind"] == "exclusion").sum())},
        ">=5 domains and >=7 exclusions with evidence/notes",
        "tables/phase5_finite_domain_registry.csv",
    )

    all_passed = all(check["status"] == "PASS" for check in checks)
    gate = "PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE" if all_passed else "FAIL"
    report_summary = {
        "generated_at": _utc_now(),
        "phase": "Phase 5",
        "scope": "Synthetic Mode C multi-observation data assimilation (electrical + Ar OES + metal absorption), UQ/identifiability, bounded-domain Chebyshev surrogate with physics refinement, held-out operating-condition validation, Mode C PlasmaState export and simulation-layer process-window optimization",
        "gate_status": gate,
        "gate_definition": "Phase 5 acceptance: synthetic truth recovery, held-out validation, UQ and identifiability/unidentifiability report, surrogate error-speedup evidence; baseline-first no end-to-end black box, no real device closed-loop",
        "checks": checks,
        "headline": {
            "assisted_parameters": fit_param_dict,
            "truth_parameters": dict(zip(PARAMETER_NAMES, map(float, assisted.truth))),
            "assisted_std_errors": dict(zip(PARAMETER_NAMES, map(float, assisted.std_errors))),
            "truth_relative_errors": dict(zip(PARAMETER_NAMES, map(float, assisted.truth_relative_errors))),
            "truth_z_scores": dict(zip(PARAMETER_NAMES, map(float, assisted.truth_z_scores))),
            "reduced_chi2": float(assisted.reduced_chi2),
            "dof": int(assisted.dof),
            "rank": int(assisted.rank),
            "condition_number": float(assisted.condition_number),
            "fusion_ranks": {row["subset"]: int(row["rank"]) for _, row in fusion_table.iterrows()},
            "fusion_conditions": {
                row["subset"]: ("inf" if math.isinf(float(row["condition_number"])) else float(row["condition_number"]))
                for _, row in fusion_table.iterrows()
            },
            "heldout_rmse_over_sigma": float(validation["overall"]["rmse_over_sigma"]),
            "heldout_n": int(validation["overall"]["n"]),
            "heldout_per_condition_rmse_max": float(validation["per_condition"]["rmse_over_sigma"].max()),
            "surrogate_max_relative_error": max_surrogate_error,
            "surrogate_forward_speedup": float(speed.speedup),
            "assisted_fit_only_time_s": float(assisted.timing["assisted_fit_only_time_s"]),
            "assisted_including_training_time_s": float(assisted.timing["assisted_including_training_s"]),
            "baseline_physics_fit_time_s": float(baseline["time_s"]),
            "assisted_fit_only_speedup": fit_only_speedup,
            "assisted_including_training_speedup": float(speed_payload["speedup_including_training"]),
            "profile_full_fusion_95": dict(full_interval),
            "profile_electrical_only_95": dict(electrical_interval),
            "profile_electrical_only_max_delta_cost": float(profile_frames["electrical_only"]["delta_cost"].max()),
            "uq_mc_to_linear_ratio_range": [float(ratios.min()), float(ratios.max())],
            "uq_outputs": uq["output_table"][
                ["output", "baseline", "relative_sigma_linear", "relative_sigma_mc_surrogate", "mc_to_linear_ratio"]
            ].to_dict(orient="records"),
            "metal_ion_density_relative_sigma_linear": float(uq["metal_ion_density_relative_sigma_linear"]),
            "mode_c_state_manifest": manifest.relative_to(RESULTS).as_posix(),
            "mode_c_state_uncertainty": export_payload["uncertainty"],
            "process_optimization": {
                "best_flow_sccm": float(best["flow_sccm"]),
                "best_theta_target": float(best["theta_target"]),
                "best_compound_flux_m2_s": float(best["compound_deposition_flux_m2_s"]),
                "baseline_flow_sccm": float(baseline_opt["flow_sccm"]),
                "baseline_compound_flux_m2_s": float(baseline_opt["compound_deposition_flux_m2_s"]),
                "improvement_fraction": float(improvement),
            },
            "registry_domains": int((registry["kind"] == "domain").sum()),
            "registry_exclusions": int((registry["kind"] == "exclusion").sum()),
        },
        "artifacts": {
            "figures": sorted(str(path.relative_to(PHASE5)) for path in FIGURES.glob("*.png")),
            "tables": sorted(str(path.relative_to(PHASE5)) for path in TABLES.glob("*")),
            "states": sorted(str(path.relative_to(RESULTS)) for path in STATES.glob("*.json")),
            "report": "phase5_report.md",
            "run_script": "scripts/run_phase5_validation.py",
        },
        "open_items": [
            "All observations, instrument calibrations (including the OES proxy scale), noise and parameters are synthetic; no real OES calibration, experimental data or real-device validation is claimed.",
            "Mode C assimilation is demonstrated at a steady single DC operating point plus held-out DC conditions; time-resolved/pulsed Mode C assimilation and reactive-gas assimilation are not solved.",
            "The surrogate is a bounded-domain Chebyshev response surface for search/profile acceleration only; it is not an end-to-end black-box process->Te/ne model and is always physics-refined/verified for reported parameters and states; outside-domain use raises or falls back to physics.",
            "Process optimization is a 1D simulation-layer Berg demonstration; no multi-objective optimization, hardware actuation or closed-loop control.",
            "PlasmaState v0.1 schema is unchanged; observation/UQ/surrogate metadata are stored in provenance/applicability/uncertainty; any new fields require schema bump + ADR.",
            "No ArSpecTwin coupling, metal CR/spectra or detailed N2 plasma chemistry; real data acquisition/calibration remains future work.",
        ],
    }
    _write_json(RESULTS / "phase5_validation_summary.json", report_summary)

    lines = []
    lines.append("# Phase 5 验证报告：模式 C 多观测同化、UQ、代理模型与工艺窗口优化")
    lines.append("")
    lines.append(f"生成时间：{report_summary['generated_at']}  ")
    lines.append("命令：`python scripts/run_phase5_validation.py`  ")
    lines.append(f"状态：**{gate}**（仅限合成基准范围）")
    lines.append("")
    lines.append(
        "> **范围声明**：本报告验证模式 C 多观测同化（合成电学电流代理 + Ar OES 代理 + 金属吸收/密度观测）、"
        "UQ/可辨识性、受限参数域 Chebyshev 响应代理（仅搜索加速，最终物理模型精修/校验）、留出工况验证、"
        "Mode C PlasmaState 导出与仿真层工艺窗口优化。全部观测、仪器标定（含 OES 任意单位标定）、噪声与参数为合成基准；"
        "未使用真实实验数据，未连接真实设备，未做闭环控制；未训练“工艺→Te/ne”端到端黑箱。"
    )
    lines.append("")
    lines.append("## 1. 实现摘要")
    lines.append("")
    lines.append("- 观测模型 `ModeCObservationModel`：在参考 DC 工况（V=-350 V, I=2 A, 靶 50 cm², p=0.5 Pa）下，观测通道为 `electrical_current_A`（靶 Bohm 电流诊断）、`oes_ar_au`（Ar I 激发发射代理 `K_OES n_e n_g k_exc,Ar(Te)`，`K_OES=1e-22` 为合成任意标定）、`metal_absorption_density_m3`（金属中性密度，吸收/其他诊断代理）；相对噪声 2%/3%/4%。未知闭合并联参数 `[η_abs, 壁面损失面积尺度, 溅射产额尺度]`，合成真值 `[0.70, 1.00, 1.00]`，域 `[0.55,0.85]×[0.70,1.40]×[0.80,1.20]`。")
    lines.append("- 渐进融合可辨识性：电学单观测量秩 1/3（不可辨识）；+Ar OES 秩 2/3（仍不可辨识）；+金属吸收观测秩 3/3、条件数 ~5.2，协方差/标准误有限。")
    lines.append("- 代理模型 `ChebyshevResponseSurrogate`：3D 张量 Chebyshev 响应面（3^3=27 物理节点，log 输出插值），仅用于搜索/轮廓加速；最终参数、协方差和导出状态由物理模型精修/计算；域外抛出 `SurrogateDomainError` 或回退物理。")
    lines.append("- 模式 C 同化：3 次独立重复×3 通道训练观测（9 残差，seed 20261230）→ 代理 NLS 搜索 + 物理残差 Gauss–Newton 精修（代理 Jacobian）→ 物理有限差分协方差；6 个留出 DC 工况（18 残差，独立噪声 seed）验证；物理基线 NLS（同初值/训练数据）用于精度/加速比对。")
    lines.append("- UQ/可辨识性：物理协方差、log 参数相关、剖面对比（电学单源平坦无界 vs 全融合有界且覆盖真值）、线性传播 vs 代理 Monte Carlo 输出不确定度；弱/不可辨识时标准误 NaN、条件数 inf，不输出伪唯一解。")
    lines.append("- Mode C 导出：`metal_steady_to_plasma_state(..., mode=\"C\", uncertainty=..., provenance_extra=...)`，传播 ne/Te/Al/Al+ 的 1σ 不确定度，provenance 记录观测、参数/协方差、剖面区间、留出验证与代理元数据；`PlasmaState v0.1` schema 不变。")
    lines.append("- 仿真层工艺优化：在合成 N₂/AlN Berg 稳态窗口扫描 Q∈[0.50,1.20] sccm，最大化化合物沉积通量并约束稳定态与 `θ_t≤0.5`；无真实设备/闭环控制。")
    lines.append("")
    lines.append("## 2. 验收检查")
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
    lines.append(f"- **渐进融合秩/条件数**：electrical-only rank 1/3（cond=inf）、+OES rank 2/3（cond=inf）、+metal absorption rank 3/3（cond={float(full_row['condition_number']):.3f}）；全融合参数相对标准误 " + ", ".join(f"{n}={v*100:.2f}%" for n, v in zip(PARAMETER_NAMES, full_std)) + "。")
    lines.append("- **真值恢复（噪声合成训练）**：估计值 " + ", ".join(f"{n}={fit_param_dict[n]:.5f}" for n in PARAMETER_NAMES) + f"；相对真值最大误差 `{float(np.max(np.abs(assisted.truth_relative_errors)))*100:.3f}%`；最大 |z| `{float(np.max(np.abs(assisted.truth_z_scores))):.3f}`；reduced χ² `{assisted.reduced_chi2:.3f}`（dof {assisted.dof}）；代理辅助/物理基线参数最大相对差 `{baseline_x_diff:.2e}`、χ² 相对差 `{baseline_chi2_diff:.2e}`。")
    lines.append(f"- **留出工况验证**：6 个未见 DC 工况×3 通道=18 残差；总体 RMSE/σ=`{validation['overall']['rmse_over_sigma']:.3f}`，MAE/σ=`{validation['overall']['mae_over_sigma']:.3f}`，最大 |标准化残差| `{validation['overall']['max_abs_standardized_residual']:.2f}`；分工况 RMSE/σ 最大 `{validation['per_condition']['rmse_over_sigma'].max():.3f}`。")
    lines.append(f"- **UQ**：全融合参数 95% 线性区间均覆盖真值；完整融合 η_abs 95% 剖面区间 `[{full_interval['lower']:.4f}, {full_interval['upper']:.4f}]`（有界，含真值 0.70）；电学单源剖面完全平坦（max Δχ² `{profile_frames['electrical_only']['delta_cost'].max():.2e}`）且区间无界；输出线性 vs 代理 MC 相对 1σ 比值范围 `[{ratios.min():.3f}, {ratios.max():.3f}]`，真值均落在 2σ 线性区间与 MC 90% 区间内。")
    lines.append(f"- **代理误差/加速**：独立内点测试最大相对误差 `{max_surrogate_error*100:.2f}%`（各输出见 `surrogate_error_summary.csv`）；单次前向加速 `{speed.speedup:.0f}×`（物理 `{speed.physics_per_eval_s*1e3:.1f} ms` vs 代理 `{speed.surrogate_per_eval_s*1e6:.1f} µs`）；仅拟合耗时 `{assisted.timing['assisted_fit_only_time_s']:.2f} s` vs 物理基线 `{baseline['time_s']:.2f} s`（`{fit_only_speedup:.2f}×`）；含 27 点训练 `{assisted.timing['assisted_including_training_s']:.2f} s`（`{speed_payload['speedup_including_training']:.2f}×`，重复反演摊销拐点约 `{speed_payload['amortized_break_even_fits']:.1f}` 次拟合）。")
    lines.append(f"- **Mode C 状态导出**：`mode=C`、schema `{loaded.schema_version}`、`power_input=mode_C_assimilated_absorbed_power`；不确定度键 `{sorted(loaded.uncertainty.keys())}`；状态 Te=`{loaded.electron_temperature_eV[0,0]:.4f} eV`、ne=`{loaded.electron_density_m3[0,0]:.4e} m⁻³`；保存/回读一致。")
    lines.append(f"- **仿真层工艺窗口优化**：Q 扫描 [0.50,1.20] sccm，约束 `θ_t≤0.5`、稳定态、最大化化合物沉积通量；最优 Q=`{float(best['flow_sccm']):.4f}` sccm（`θ_t={float(best['theta_target']):.3f}`、mode={best['mode']}、branch={best['branch']}），化合物沉积通量 `{float(best['compound_deposition_flux_m2_s']):.3e}` m⁻² s⁻¹，相对基线 Q=0.80 sccm 提升 `{float(improvement)*100:.2f}%`。")
    lines.append("")
    lines.append("## 4. 有限域与排除项")
    lines.append("")
    lines.append(f"已登记 **{int((registry['kind']=='domain').sum())}** 个验证域与 **{int((registry['kind']=='exclusion').sum())}** 项排除；完整表：`phase5/tables/phase5_finite_domain_registry.csv`。")
    for _, row in registry.iterrows():
        tag = "域" if row["kind"] == "domain" else "排除"
        lines.append(f"- `{row['id']}`（{tag}）：{row['scope']}。{row['notes']}")
    lines.append("")
    lines.append("## 5. 图表与状态文件")
    lines.append("")
    lines.append("- [渐进融合灵敏度与奇异值](phase5/figures/phase5_fusion_identifiability.png)")
    lines.append("- [剖面似然：电学单源平坦 vs 全融合有界](phase5/figures/phase5_profile_likelihood.png)")
    lines.append("- [代理误差/加速、UQ 一致性与留出验证](phase5/figures/phase5_surrogate_uq.png)")
    lines.append("- Mode C 同化状态：[ar_al_assimilated_mode_c.json](phase5/states/ar_al_assimilated_mode_c.json)")
    lines.append("- 机器可读摘要：`phase5_validation_summary.json`；完整表：`phase5/tables/`。")
    lines.append("")
    lines.append("## 6. 已知局限 / 未闭合项")
    lines.append("")
    lines.append("- 全部观测、噪声、OES 任意单位标定与噪声 seed 为合成基准；无真实 OES 标定/实验数据/真实装置验证/闭环控制；不宣称真实测量不确定度。")
    lines.append("- 模式 C 同化仅在稳态单 DC 工况训练 + 留出 DC 工况验证；未做时间分辨/脉冲或反应溅射模式 C 同化。")
    lines.append("- 代理为受限参数域 Chebyshev 响应面，仅用于搜索/轮廓加速，最终参数/协方差/状态均由物理模型精修/校验；不是端到端黑箱工艺→Te/ne 模型；域外抛错或回退物理。")
    lines.append("- 工艺窗口优化仅为一维仿真层 Berg 稳态扫描；无多目标/鲁棒优化、无硬件执行与闭环控制。")
    lines.append(f"- Phase 5 未引入专属 PlasmaState 字段；当前 PlasmaState schema 为加法升级后的 `{SCHEMA_VERSION}`（保留 v0.1 加载迁移，ADR-0018），观测/UQ/代理信息仍存入 provenance/applicability/uncertainty。")
    lines.append("- 未包含金属 CR/光谱、详细 N₂ 等离子体化学、脉冲分辨表面耦合或 ArSpecTwin 耦合；真实数据采集/标定留待后续。")
    lines.append("")
    with (RESULTS / "phase5_report.md").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines) + "\n")

    print(f"gate={gate}")
    print(f"summary: {RESULTS / 'phase5_validation_summary.json'}")
    print(f"report: {RESULTS / 'phase5_report.md'}")
    if not all_passed:
        for check in checks:
            if check["status"] != "PASS":
                print(f"FAILED CHECK: {check['id']} value={check['value']} threshold={check['threshold']}")
    return 0 if all_passed else 1


def pytest_approx(value, rel=1e-6, abs=1e-9):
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
