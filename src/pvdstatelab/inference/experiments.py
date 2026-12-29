"""Reproducible inversion experiments and validation utilities."""

from __future__ import annotations

from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from pvdstatelab.data.cases import (
    DEFAULT_NOISE,
    default_fit_setup,
    get_case,
)
from pvdstatelab.data.io import observation_frame, to_jsonable
from pvdstatelab.data.protocols import Protocol, build_default_protocols
from pvdstatelab.data.synthetic import ALL_CHANNELS, generate_synthetic_observations, noise_sigma
from pvdstatelab.inference.identifiability import (
    PROFILE_THRESHOLD_95,
    ProfileResult,
    identifiability_summary,
    profile_likelihood_generic,
    run_profiles,
)
from pvdstatelab.inference.least_squares import (
    DIFF_STEP,
    FIT_ATOL,
    FIT_METHOD,
    FIT_RTOL,
    FitResult,
    _covariance_from_jacobian,
    fit_parameters,
    select_protocols,
)
from pvdstatelab.physics.berg import theta_target_steady_at_pressure
from pvdstatelab.physics.parameters import BergParameters
from pvdstatelab.solver.dynamic import _atol_vector, simulate_protocol


def evaluate_predictions(
    params: BergParameters,
    observations: pd.DataFrame,
    protocols: Sequence[Protocol],
    channels: Sequence[str],
    *,
    noise: Mapping[str, Mapping[str, float]] | None = None,
    dataset: str | None = "validation",
    method: str = FIT_METHOD,
    rtol: float = FIT_RTOL,
    atol=FIT_ATOL,
) -> dict[str, Any]:
    """Simulate held-out protocols and compare predictions with observations."""
    noise_cfg = DEFAULT_NOISE if noise is None else noise
    frame = observation_frame(observations)
    selected = select_protocols(protocols, dataset)
    names = {protocol.name for protocol in selected}
    frame = frame[frame["protocol_id"].isin(names)]
    if dataset is not None:
        frame = frame[frame["dataset"] == dataset]
    if len(frame) == 0:
        raise ValueError(f"数据集中没有 dataset={dataset!r} 的观测")

    atol_vec = _atol_vector(atol)
    prediction_frames: list[pd.DataFrame] = []
    metric_rows: list[dict[str, Any]] = []
    all_std_residuals: list[np.ndarray] = []

    for protocol in selected:
        group = frame[frame["protocol_id"] == protocol.name].sort_values("time_s", kind="mergesort")
        if len(group) == 0:
            continue
        sim = simulate_protocol(params, protocol, method=method, rtol=rtol, atol=atol_vec)
        times_all = group["time_s"].to_numpy(dtype=float)
        q_all = group["q_sccm"].to_numpy(dtype=float)
        for channel in channels:
            if channel not in group.columns:
                continue
            values = group[channel].to_numpy(dtype=float)
            mask = np.isfinite(values)
            if not np.any(mask):
                continue
            obs = values[mask]
            times = times_all[mask]
            pred = np.interp(times, sim.time_s, sim.observations[channel])
            sigma = np.maximum(noise_sigma(channel, obs, noise_cfg), 1.0e-15)
            std_res = (pred - obs) / sigma
            all_std_residuals.append(std_res)
            err = pred - obs
            rmse = float(np.sqrt(np.mean(err**2)))
            mae = float(np.mean(np.abs(err)))
            bias = float(np.mean(err))
            mean_abs = max(float(np.mean(np.abs(obs))), 1.0e-15)
            ss_res = float(np.sum(err**2))
            ss_tot = float(np.sum((obs - np.mean(obs)) ** 2))
            metric_rows.append(
                {
                    "protocol_id": protocol.name,
                    "channel": channel,
                    "n": int(obs.size),
                    "rmse": rmse,
                    "mae": mae,
                    "bias": bias,
                    "max_abs_error": float(np.max(np.abs(err))),
                    "nrmse_mean": rmse / mean_abs,
                    "rmse_over_sigma": float(np.sqrt(np.mean(std_res**2))),
                    "r2": 1.0 - ss_res / ss_tot if ss_tot > 0.0 else np.nan,
                }
            )
            prediction_frames.append(
                pd.DataFrame(
                    {
                        "protocol_id": protocol.name,
                        "dataset": protocol.dataset,
                        "channel": channel,
                        "time_s": times,
                        "q_sccm": q_all[mask],
                        "observed": obs,
                        "predicted": pred,
                        "residual": err,
                        "sigma": sigma,
                        "standardized_residual": std_res,
                    }
                )
            )

    predictions = pd.concat(prediction_frames, ignore_index=True) if prediction_frames else pd.DataFrame()
    metrics = pd.DataFrame(metric_rows)
    if all_std_residuals:
        stacked = np.concatenate(all_std_residuals)
        overall = {
            "n": int(stacked.size),
            "chi2": float(np.dot(stacked, stacked)),
            "rmse_over_sigma": float(np.sqrt(np.mean(stacked**2))),
            "mean_abs_standardized_residual": float(np.mean(np.abs(stacked))),
            "max_abs_standardized_residual": float(np.max(np.abs(stacked))),
        }
    else:
        overall = {"n": 0, "chi2": float("nan"), "rmse_over_sigma": float("nan")}
    return {"predictions": predictions, "metrics": metrics, "overall": overall}


COMPARISON_PRESETS: list[tuple[str, list[str], str, str]] = [
    ("single_p", ["p_Pa"], "仅分压 p(t)", "单观测量"),
    ("single_flux", ["rel_flux"], "仅相对沉积通量", "单观测量"),
    ("multi_p_flux", ["p_Pa", "rel_flux"], "分压 + 相对沉积通量", "多观测量"),
    ("multi_all", ["p_Pa", "rel_flux", "oes"], "分压 + 沉积通量 + OES", "多观测量"),
]


def single_vs_multi_comparison(
    base_params: BergParameters,
    observations: pd.DataFrame,
    protocols: Sequence[Protocol],
    param_names: Sequence[str],
    lower: Mapping[str, float],
    upper: Mapping[str, float],
    initial: Mapping[str, float],
    *,
    noise: Mapping[str, Mapping[str, float]] | None = None,
    true_values: Mapping[str, float] | None = None,
    presets: Sequence[tuple[str, Sequence[str], str, str]] | None = None,
    dataset: str = "train",
    validation_dataset: str = "validation",
    max_nfev: int = 80,
) -> dict[str, Any]:
    """Fit the same parameters with single- vs multi-channel observations."""
    frame = observation_frame(observations)
    available = {ch for ch in ALL_CHANNELS if ch in frame.columns and frame[ch].notna().any()}
    chosen = list(presets) if presets is not None else list(COMPARISON_PRESETS)
    rows: list[dict[str, Any]] = []
    fits: dict[str, FitResult] = {}
    identifiability: dict[str, dict[str, Any]] = {}
    validations: dict[str, dict[str, Any]] = {}
    for key, channels, label, kind in chosen:
        if not set(channels).issubset(available):
            continue
        fit = fit_parameters(
            base_params,
            observations,
            protocols,
            param_names,
            lower,
            upper,
            channels=list(channels),
            initial=initial,
            noise=noise,
            dataset=dataset,
            max_nfev=max_nfev,
        )
        ident = identifiability_summary(fit, profiles=None)
        val = evaluate_predictions(
            base_params.with_updates(**fit.param_dict()),
            observations,
            protocols,
            channels=list(channels),
            noise=noise,
            dataset=validation_dataset,
        )
        fits[key] = fit
        identifiability[key] = ident
        validations[key] = val
        row: dict[str, Any] = {
            "key": key,
            "label": label,
            "kind": kind,
            "channels": "+".join(channels),
            "success": fit.success,
            "chi2": fit.chi2,
            "reduced_chi2": fit.reduced_chi2,
            "dof": fit.dof,
            "condition_number": fit.condition_number,
            "relative_rank": fit.relative_rank,
            "max_abs_correlation": ident["max_abs_correlation"],
            "identifiable_no_profile": ident["identifiable"],
            "val_rmse_over_sigma": val["overall"]["rmse_over_sigma"],
            "val_nRMSE_mean": float(
                np.mean(val["metrics"]["nrmse_mean"]) if len(val["metrics"]) else np.nan
            ),
        }
        for i, name in enumerate(param_names):
            row[f"{name}_estimate"] = float(fit.x[i])
            row[f"{name}_std_error"] = float(fit.std_errors[i])
            if true_values is not None and name in true_values:
                truth = float(true_values[name])
                row[f"{name}_rel_error"] = float((fit.x[i] - truth) / truth)
        rows.append(row)
    return {
        "summary": pd.DataFrame(rows),
        "fits": fits,
        "identifiability": identifiability,
        "validation": validations,
    }


def fit_steady_target_oes_benchmark(
    true_params: BergParameters,
    *,
    param_names: Sequence[str] = ("alpha_target", "yield_compound"),
    lower: Mapping[str, float] | None = None,
    upper: Mapping[str, float] | None = None,
    initial_a: Mapping[str, float] | None = None,
    initial_b: Mapping[str, float] | None = None,
    p_min_Pa: float = 1.0e-4,
    p_max_Pa: float = 0.05,
    n_points: int = 40,
    noise_relative: float = 0.0,
    seed: int = 7,
    max_nfev: int = 150,
) -> dict[str, Any]:
    """Structural non-identifiability benchmark: steady target OES at controlled pressure.

    In this reduced experiment only theta_t(p) is observed while p is prescribed.
    Since theta_t(p) = p / (p + p*) with p* = (z/2) Phi_i Y_c / (alpha_t kappa),
    only the ratio Y_c / alpha_t is identifiable: every pair on the valley
    Y_c / alpha_t = const fits exactly.  The full flow-controlled dynamic
    reactor breaks this degeneracy through the gas balance and relaxation rates.
    """
    names = list(param_names)
    setup = default_fit_setup("synthetic_lab")
    lo_map = {"alpha_target": 0.05, "yield_compound": 0.02, "alpha_collector": 0.01}
    hi_map = {"alpha_target": 0.50, "yield_compound": 0.30, "alpha_collector": 0.40}
    lower = lower or {name: lo_map[name] for name in names}
    upper = upper or {name: hi_map[name] for name in names}
    initial_a = initial_a or {"alpha_target": 0.30, "yield_compound": 0.20}
    initial_b = initial_b or {"alpha_target": 0.075, "yield_compound": 0.05}

    p_grid = np.geomspace(p_min_Pa, p_max_Pa, int(n_points))
    theta_true = theta_target_steady_at_pressure(true_params, p_grid)
    oes_true = 1.0 - theta_true
    rng = np.random.default_rng(int(seed))
    if noise_relative > 0.0:
        sigma = np.maximum(noise_relative * np.abs(oes_true), 1.0e-4)
        observed = oes_true + rng.normal(0.0, sigma)
    else:
        sigma = np.ones_like(oes_true)
        observed = oes_true.copy()

    def residual_fun(x: np.ndarray) -> np.ndarray:
        candidate = true_params.with_updates(**{name: float(v) for name, v in zip(names, x)})
        pred = 1.0 - theta_target_steady_at_pressure(candidate, p_grid)
        return (pred - observed) / sigma

    lo = np.array([lower[name] for name in names], dtype=float)
    hi = np.array([upper[name] for name in names], dtype=float)

    def run_fit(initial: Mapping[str, float], label: str) -> FitResult:
        x0 = np.array([float(initial[name]) for name in names], dtype=float)
        result = least_squares(
            residual_fun,
            x0,
            bounds=(lo, hi),
            method="trf",
            jac="3-point",
            diff_step=1.0e-4,
            x_scale="jac",
            ftol=1.0e-12,
            xtol=1.0e-12,
            gtol=1.0e-12,
            max_nfev=int(max_nfev),
        )
        residual = np.asarray(result.fun, dtype=float)
        chi2 = float(np.dot(residual, residual))
        dof = int(residual.size - len(names))
        reduced = chi2 / dof if dof > 0 else float("nan")
        jac = np.zeros((residual.size, len(names)))
        for j in range(len(names)):
            h = 1.0e-5 * max(abs(result.x[j]), 1.0e-3)
            xp, xm = result.x.copy(), result.x.copy()
            xp[j] += h
            xm[j] -= h
            jac[:, j] = (residual_fun(xp) - residual_fun(xm)) / (2.0 * h)
        cov, se, cov_s, se_s, corr, s, s_rel, _, _, rel_rank, condition = _covariance_from_jacobian(
            jac, result.x, reduced, dof
        )
        return FitResult(
            param_names=names,
            x0=x0,
            x=result.x.astype(float),
            lower=lo,
            upper=hi,
            channels=["steady_target_oes"],
            dataset="steady_pressure_controlled",
            success=bool(result.success),
            status=int(result.status),
            message=f"{label}: {result.message}",
            nfev=int(result.nfev),
            njev=int(result.njev),
            chi2=chi2,
            dof=dof,
            reduced_chi2=reduced,
            n_residuals=int(residual.size),
            residual_vector=residual,
            jacobian=jac,
            covariance=cov,
            std_errors=se,
            covariance_scaled=cov_s,
            std_errors_scaled=se_s,
            correlation=corr,
            singular_values=s,
            relative_singular_values=s_rel,
            relative_rank=int(rel_rank),
            condition_number=float(condition),
            config={
                "model": "steady_target_oes_controlled_pressure",
                "noise_relative": float(noise_relative),
                "p_grid_Pa": p_grid,
                "observed": observed,
                "sigma": sigma,
            },
        )

    fit_a = run_fit(initial_a, "start_A")
    fit_b = run_fit(initial_b, "start_B")
    profile = profile_likelihood_generic(
        residual_fun,
        fit_a.x,
        lo,
        hi,
        names,
        chi2_min=fit_a.chi2,
        se_by_param=fit_a.std_error_dict(),
        parameter="alpha_target",
        fixed_grid=np.linspace(float(lower["alpha_target"]), float(upper["alpha_target"]), 21),
        max_nfev=100,
        diff_step=1.0e-4,
    )
    summary = identifiability_summary(fit_a, {"alpha_target": profile})
    truth_values = {name: float(getattr(true_params, name)) for name in names}
    truth_ratio = truth_values["yield_compound"] / truth_values["alpha_target"]

    def p_star(x: np.ndarray) -> float:
        candidate = true_params.with_updates(**{name: float(v) for name, v in zip(names, x)})
        return float(
            (candidate.stoichiometry_z / 2.0)
            * candidate.ion_flux_m2_s
            * candidate.yield_compound
            / (candidate.alpha_target * candidate.flux_coefficient_m2_s_pa)
        )

    pred_a = 1.0 - theta_target_steady_at_pressure(
        true_params.with_updates(**fit_a.param_dict()), p_grid
    )
    pred_b = 1.0 - theta_target_steady_at_pressure(
        true_params.with_updates(**fit_b.param_dict()), p_grid
    )
    return {
        "true_params": true_params,
        "fit_a": fit_a,
        "fit_b": fit_b,
        "profile": profile,
        "identifiability": summary,
        "p_grid_Pa": p_grid,
        "observed": observed,
        "oes_true": oes_true,
        "prediction_a": pred_a,
        "prediction_b": pred_b,
        "true_values": truth_values,
        "true_ratio_yield_over_alpha": truth_ratio,
        "p_star_a_Pa": p_star(fit_a.x),
        "p_star_b_Pa": p_star(fit_b.x),
        "p_star_true_Pa": float(
            (true_params.stoichiometry_z / 2.0)
            * true_params.ion_flux_m2_s
            * true_params.yield_compound
            / (true_params.alpha_target * true_params.flux_coefficient_m2_s_pa)
        ),
        "threshold": PROFILE_THRESHOLD_95,
    }


def run_identification_experiment(
    case_name: str = "synthetic_lab",
    *,
    seed: int = 20261229,
    channels: Sequence[str] = ("p_Pa", "rel_flux"),
    run_profiles_flag: bool = True,
    run_channel_comparison: bool = True,
    noise: Mapping[str, Mapping[str, float]] | None = None,
    max_nfev: int = 80,
    n_profile_points: int = 11,
    profile_max_nfev: int = 50,
    method: str = FIT_METHOD,
) -> dict[str, Any]:
    """Full synthetic-data identification workflow used by the CLI and UI."""
    noise_cfg = DEFAULT_NOISE if noise is None else noise
    params = get_case(case_name)
    protocols, info = build_default_protocols(params)
    observations = generate_synthetic_observations(
        params,
        protocols,
        channels=ALL_CHANNELS,
        noise=noise_cfg,
        seed=seed,
        method=method,
    )
    setup = default_fit_setup(case_name)
    truth = {
        "alpha_target": params.alpha_target,
        "alpha_collector": params.alpha_collector,
        "yield_compound": params.yield_compound,
        "yield_metal": params.yield_metal,
    }
    fit = fit_parameters(
        params,
        observations,
        protocols,
        setup["param_names"],
        setup["lower"],
        setup["upper"],
        channels=list(channels),
        initial=setup["initial"],
        noise=noise_cfg,
        dataset="train",
        method=method,
        max_nfev=max_nfev,
    )
    profiles: dict[str, ProfileResult] = {}
    if run_profiles_flag:
        profiles = run_profiles(
            fit,
            params,
            observations,
            protocols,
            noise=noise_cfg,
            n_points=n_profile_points,
            max_nfev=profile_max_nfev,
        )
    ident = identifiability_summary(fit, profiles if profiles else None)
    fitted_params = params.with_updates(**fit.param_dict())
    train_eval = evaluate_predictions(
        fitted_params,
        observations,
        protocols,
        list(channels),
        noise=noise_cfg,
        dataset="train",
        method=method,
    )
    val_eval = evaluate_predictions(
        fitted_params,
        observations,
        protocols,
        list(channels),
        noise=noise_cfg,
        dataset="validation",
        method=method,
    )
    truth_val_eval = evaluate_predictions(
        params,
        observations,
        protocols,
        list(channels),
        noise=noise_cfg,
        dataset="validation",
        method=method,
    )
    channel_comparison = None
    if run_channel_comparison:
        presets = [
            (key, chs, label, kind)
            for key, chs, label, kind in COMPARISON_PRESETS
            if not (key == "multi_all" and "oes" not in observations.columns)
        ]
        channel_comparison = single_vs_multi_comparison(
            params,
            observations,
            protocols,
            setup["param_names"],
            setup["lower"],
            setup["upper"],
            setup["initial"],
            noise=noise_cfg,
            true_values=truth,
            presets=presets,
            dataset="train",
            validation_dataset="validation",
            max_nfev=max_nfev,
        )
    return {
        "case_name": case_name,
        "params": params,
        "truth": truth,
        "seed": int(seed),
        "noise": to_jsonable(noise_cfg),
        "channels": list(channels),
        "protocol_info": info,
        "protocols": protocols,
        "observations": observations,
        "setup": setup,
        "fit": fit,
        "profiles": profiles,
        "identifiability": ident,
        "train_eval": train_eval,
        "validation_eval": val_eval,
        "truth_validation_eval": truth_val_eval,
        "channel_comparison": channel_comparison,
    }
