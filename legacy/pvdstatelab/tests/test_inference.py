"""Inference tests: synthetic data, CSV roundtrip, recovery, profiles, identifiability."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from pvdstatelab.data.cases import DEFAULT_NOISE, default_fit_setup, synthetic_case
from pvdstatelab.data.io import (
    export_observations_csv,
    load_observations_csv,
    protocols_from_observations,
)
from pvdstatelab.data.protocols import build_default_protocols
from pvdstatelab.data.synthetic import ALL_CHANNELS, generate_synthetic_observations
from pvdstatelab.inference.experiments import (
    evaluate_predictions,
    fit_steady_target_oes_benchmark,
    single_vs_multi_comparison,
)
from pvdstatelab.inference.identifiability import (
    PROFILE_THRESHOLD_95,
    identifiability_summary,
    profile_likelihood,
)
from pvdstatelab.inference.least_squares import fit_parameters

SEED = 20261229


@pytest.fixture(scope="module")
def bundle():
    params = synthetic_case()
    protocols, info = build_default_protocols(params)
    observations = generate_synthetic_observations(
        params, protocols, channels=ALL_CHANNELS, noise=DEFAULT_NOISE, seed=SEED
    )
    setup = default_fit_setup()
    fit = fit_parameters(
        params,
        observations,
        protocols,
        setup["param_names"],
        setup["lower"],
        setup["upper"],
        channels=["p_Pa", "rel_flux"],
        initial=setup["initial"],
        noise=DEFAULT_NOISE,
        dataset="train",
        max_nfev=90,
    )
    truth = {
        "alpha_target": params.alpha_target,
        "alpha_collector": params.alpha_collector,
        "yield_compound": params.yield_compound,
    }
    return {
        "params": params,
        "protocols": protocols,
        "info": info,
        "observations": observations,
        "setup": setup,
        "fit": fit,
        "truth": truth,
    }


def test_synthetic_observations_are_deterministic_and_include_held_out_set(bundle):
    params = bundle["params"]
    protocols = bundle["protocols"]
    frame = bundle["observations"]
    assert set(frame["dataset"]) == {"train", "validation"}
    train_names = set(frame.loc[frame["dataset"] == "train", "protocol_id"])
    val_names = set(frame.loc[frame["dataset"] == "validation", "protocol_id"])
    assert train_names.isdisjoint(val_names)
    assert len(val_names) == 2
    assert {"p_Pa", "rel_flux", "oes"}.issubset(frame.columns)
    repeat = generate_synthetic_observations(params, protocols, seed=SEED)
    assert np.allclose(frame["p_Pa"].to_numpy(), repeat["p_Pa"].to_numpy(), rtol=0, atol=0)
    different = generate_synthetic_observations(params, protocols, seed=SEED + 1)
    assert not np.allclose(frame["p_Pa"].to_numpy(), different["p_Pa"].to_numpy())
    # Observation noise is present but small compared with the signal.
    assert (frame["p_Pa"] > 0).all()
    assert (frame["rel_flux"] > 0).all()
    assert ((frame["oes"] >= -0.2) & (frame["oes"] <= 1.2)).all()


def test_observations_csv_roundtrip_preserves_protocols(bundle, tmp_path):
    frame = bundle["observations"]
    path = tmp_path / "observations.csv"
    export_observations_csv(frame, path)
    loaded = load_observations_csv(path)
    assert list(loaded.columns) == list(frame.columns)
    assert np.allclose(loaded["p_Pa"].to_numpy(), frame["p_Pa"].to_numpy(), rtol=1e-12, atol=1e-14)
    protocols = protocols_from_observations(loaded)
    original = {p.name: p for p in bundle["protocols"]}
    assert [p.name for p in protocols] == [p.name for p in bundle["protocols"]]
    for p in protocols:
        ref = original[p.name]
        assert np.allclose(p.time_s, ref.time_s, rtol=0, atol=1e-12)
        assert np.allclose(p.q_sccm, ref.q_sccm, rtol=1e-12, atol=1e-14)
        assert p.initial_q_sccm == pytest.approx(ref.initial_q_sccm, rel=1e-12)
        assert p.initial_branch == ref.initial_branch
        assert p.dataset == ref.dataset


def test_single_channel_csv_import_is_supported(tmp_path):
    params = synthetic_case()
    protocols, _ = build_default_protocols(params)
    full = generate_synthetic_observations(
        params, protocols[:1], channels=ALL_CHANNELS, noise=DEFAULT_NOISE, seed=SEED
    )
    partial = full.drop(columns=["rel_flux", "oes"])
    path = tmp_path / "p_only.csv"
    export_observations_csv(partial, path)
    loaded = load_observations_csv(path)
    assert "p_Pa" in loaded.columns and "rel_flux" not in loaded.columns
    rebuilt = protocols_from_observations(loaded)
    assert len(rebuilt) == 1
    assert rebuilt[0].name == protocols[0].name
    fit = fit_parameters(
        params,
        loaded,
        rebuilt,
        ["alpha_target", "yield_compound"],
        {"alpha_target": 0.02, "yield_compound": 0.02},
        {"alpha_target": 0.5, "yield_compound": 0.3},
        channels=["p_Pa"],
        initial={"alpha_target": 0.24, "yield_compound": 0.14},
        noise=DEFAULT_NOISE,
        dataset="train",
        max_nfev=30,
    )
    assert fit.success
    assert fit.n_residuals == len(loaded)
    assert fit.relative_rank == 2


def test_observations_validation_rejects_bad_tables(bundle):
    frame = bundle["observations"].copy()
    bad = pd.concat([frame.iloc[[0]], frame.iloc[[0]]], ignore_index=True)
    with pytest.raises(ValueError, match="重复时间点"):
        protocols_from_observations(bad)
    with pytest.raises(ValueError, match="缺少必需列"):
        protocols_from_observations(frame.drop(columns=["time_s"]))
    with pytest.raises(ValueError, match="至少需要包含"):
        protocols_from_observations(frame[["protocol_id", "time_s", "q_sccm"]])


def test_identifiable_case_recovers_parameters_and_passes_diagnostics(bundle):
    fit = bundle["fit"]
    truth = bundle["truth"]
    assert fit.success
    assert fit.relative_rank == 3
    assert fit.n_residuals > 300
    assert fit.dof > 0
    assert 0.5 < fit.reduced_chi2 < 1.5
    table = fit.to_frame(truth).set_index("parameter")
    assert table["rel_error"].abs().max() < 0.05
    assert table["z_score"].abs().max() < 3.5
    for name in truth:
        assert abs(table.loc[name, "estimate"] - table.loc[name, "true_value"]) < 3.0 * table.loc[name, "std_error"] + 1e-15
    assert table["std_error_scaled"].notna().all()
    assert np.allclose(fit.correlation, fit.correlation.T, atol=1e-12)
    assert np.allclose(np.diag(fit.correlation), 1.0)
    ident = identifiability_summary(fit, profiles=None)
    assert ident["identifiable"] is True
    assert ident["practical_rank"] == 3
    assert ident["condition_number"] < 100.0
    assert ident["max_abs_correlation"] < 0.95
    assert not any(ident["flags"].values())


def test_profile_likelihood_gives_bounded_interval_containing_truth(bundle):
    fit = bundle["fit"]
    profile = profile_likelihood(
        fit,
        bundle["params"],
        bundle["observations"],
        bundle["protocols"],
        parameter="alpha_target",
        noise=DEFAULT_NOISE,
        n_points=11,
        span_sigma=4.0,
        max_nfev=50,
    )
    assert profile.ci_bounded_low and profile.ci_bounded_high
    assert profile.ci_low < fit.x[0] < profile.ci_high
    assert profile.ci_low < bundle["truth"]["alpha_target"] < profile.ci_high
    assert profile.delta_chi2.max() > PROFILE_THRESHOLD_95
    assert profile.threshold == pytest.approx(3.841458820694124, rel=1e-12)
    half_width = 0.5 * (profile.ci_high - profile.ci_low)
    se = fit.std_error_dict()["alpha_target"]
    assert 1.7 * se < half_width < 2.2 * se
    assert profile.n_failed == 0
    frame = profile.to_frame()
    assert {"fixed_value", "delta_chi2", "fit_alpha_collector", "fit_yield_compound"}.issubset(frame.columns)
    ident = identifiability_summary(fit, {"alpha_target": profile})
    assert ident["identifiable"] is True


def test_independent_validation_predictions_are_noise_limited(bundle):
    fit = bundle["fit"]
    params = bundle["params"].with_updates(**fit.param_dict())
    val = evaluate_predictions(
        params,
        bundle["observations"],
        bundle["protocols"],
        ["p_Pa", "rel_flux"],
        noise=DEFAULT_NOISE,
        dataset="validation",
    )
    assert set(val["predictions"]["protocol_id"]) == {"val_step_into_window", "val_ramp_down"}
    assert 0.5 < val["overall"]["rmse_over_sigma"] < 1.5
    assert len(val["metrics"]) == 4
    assert (val["metrics"]["rmse_over_sigma"] < 1.6).all()
    assert (val["metrics"]["r2"] > 0.85).all()
    # Validation protocols are never used during fitting.
    fit_protocol_names = {
        p.name for p in bundle["protocols"] if p.dataset == "train"
    }
    assert fit_protocol_names.isdisjoint(set(val["predictions"]["protocol_id"]))
    with pytest.raises(ValueError, match="没有 dataset"):
        evaluate_predictions(
            params,
            bundle["observations"],
            bundle["protocols"],
            ["p_Pa"],
            dataset="does_not_exist",
        )


def test_single_vs_multi_channel_comparison(bundle):
    setup = bundle["setup"]
    presets = [
        ("single_p", ["p_Pa"], "p only", "single"),
        ("single_flux", ["rel_flux"], "flux only", "single"),
        ("multi_p_flux", ["p_Pa", "rel_flux"], "p + flux", "multi"),
    ]
    comp = single_vs_multi_comparison(
        bundle["params"],
        bundle["observations"],
        bundle["protocols"],
        setup["param_names"],
        setup["lower"],
        setup["upper"],
        setup["initial"],
        noise=DEFAULT_NOISE,
        true_values=bundle["truth"],
        presets=presets,
        dataset="train",
        validation_dataset="validation",
        max_nfev=90,
    )
    summary = comp["summary"].set_index("key")
    assert list(summary.index) == ["single_p", "single_flux", "multi_p_flux"]
    multi = summary.loc["multi_p_flux"]
    p_only = summary.loc["single_p"]
    flux_only = summary.loc["single_flux"]
    assert multi["alpha_target_std_error"] < p_only["alpha_target_std_error"]
    assert multi["yield_compound_std_error"] < p_only["yield_compound_std_error"]
    assert multi["condition_number"] < flux_only["condition_number"]
    assert comp["identifiability"]["single_flux"]["flags"]["strong_correlation"] is True
    assert comp["identifiability"]["single_flux"]["identifiable"] is False
    assert comp["identifiability"]["multi_p_flux"]["identifiable"] is True
    assert multi["val_rmse_over_sigma"] < p_only["val_rmse_over_sigma"]
    assert multi["val_rmse_over_sigma"] < flux_only["val_rmse_over_sigma"]


def test_unidentifiable_steady_oes_counterexample():
    params = synthetic_case()
    bench = fit_steady_target_oes_benchmark(params)
    fa, fb = bench["fit_a"], bench["fit_b"]
    assert fa.chi2 < 1e-12
    assert fb.chi2 < 1e-12
    assert fa.success and fb.success
    assert abs(fa.x[0] - fb.x[0]) > 0.1  # distinct parameter pairs
    # Same target transition-pressure ratio p* and identical predictions.
    assert bench["p_star_a_Pa"] == pytest.approx(bench["p_star_true_Pa"], rel=1e-12)
    assert bench["p_star_b_Pa"] == pytest.approx(bench["p_star_true_Pa"], rel=1e-12)
    assert np.allclose(bench["prediction_a"], bench["prediction_b"], atol=1e-12)
    ident = bench["identifiability"]
    assert ident["identifiable"] is False
    assert ident["practical_rank"] == 1
    assert ident["flags"]["strong_correlation"] is True
    profile = bench["profile"]
    assert (not profile.ci_bounded_low) and (not profile.ci_bounded_high)
    assert profile.ci_low == pytest.approx(float(profile.fixed_values.min()))
    assert profile.ci_high == pytest.approx(float(profile.fixed_values.max()))
    assert profile.delta_chi2.max() < 0.2
    assert profile.threshold == pytest.approx(PROFILE_THRESHOLD_95)
