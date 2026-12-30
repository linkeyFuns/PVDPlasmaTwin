"""Tests for Berg steady branches, dynamic/scan solvers, inversion and OES benchmark."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from pvdplasmatwin.surface import (
    DEFAULT_NOISE,
    al_n2_synthetic_case,
    analyze_scan,
    build_default_protocols,
    compute_steady_branch,
    constant_protocol,
    evaluate_berg_predictions,
    find_steady_states,
    fit_berg_parameters,
    fit_steady_oes_benchmark,
    generate_synthetic_observations,
    legacy_literature_o2_case,
    legacy_synthetic_o2_case,
    run_bidirectional_scan,
    simulate_protocol,
    steady_consistency_for_simulation,
    steady_state_at_q,
)


@pytest.fixture(scope="module")
def legacy_reference():
    path = Path(__file__).resolve().parents[2] / "results" / "phase4" / "tables" / "legacy_regression_reference.json"
    return json.loads(path.read_text(encoding="utf-8"))


def test_steady_branches_match_legacy_regression_fixture(legacy_reference):
    for name, params, key in (
        ("synthetic_o2", legacy_synthetic_o2_case(), "synthetic_o2"),
        ("literature_o2", legacy_literature_o2_case(), "literature_o2"),
    ):
        branch = compute_steady_branch(params)
        ref = legacy_reference[key]
        assert branch.metrics["has_hysteresis"] is True
        for metric in ("q_flow_upper_fold_sccm", "q_flow_lower_fold_sccm", "hysteresis_width_sccm"):
            assert branch.metrics[metric] == pytest.approx(ref["metrics"][metric], rel=1e-12)
        for fold_key in ("upper_flow_fold", "lower_flow_fold"):
            for field in ("q_sccm", "p_Pa", "theta_target", "theta_collector"):
                assert branch.folds[fold_key][field] == pytest.approx(ref["folds"][fold_key][field], rel=1e-12)
        assert branch.metrics["hysteresis_width_sccm"] == pytest.approx(
            branch.metrics["q_flow_upper_fold_sccm"] - branch.metrics["q_flow_lower_fold_sccm"], rel=1e-12
        )
        assert np.any(branch.stable) and np.any(~branch.stable)
        roots = find_steady_states(params, float(ref["q_mid_sccm"]))
        assert len(roots) == len(ref["roots_at_q_mid"]) == 3
        for root, ref_root in zip(roots, ref["roots_at_q_mid"]):
            assert root.theta_target == pytest.approx(ref_root["theta_target"], rel=1e-10)
            assert root.p_Pa == pytest.approx(ref_root["p_Pa"], rel=1e-10)
            assert root.stable == ref_root["stable"]
        low = steady_state_at_q(params, 0.4 * float(ref["metrics"]["q_flow_lower_fold_sccm"]))
        high = steady_state_at_q(params, 1.8 * float(ref["metrics"]["q_flow_upper_fold_sccm"]))
        assert low.theta_target == pytest.approx(ref["steady_q_low"]["theta_target"], rel=1e-10)
        assert high.theta_target == pytest.approx(ref["steady_q_high"]["theta_target"], rel=1e-10)
        assert 0.0 <= low.theta_target <= 1.0 and 0.0 <= high.theta_collector <= 1.0


def test_n2_hysteresis_roots_stability_and_pumping_trend():
    params = al_n2_synthetic_case()
    branch = compute_steady_branch(params)
    metrics = branch.metrics
    assert metrics["has_hysteresis"] is True
    assert metrics["q_flow_upper_fold_sccm"] > metrics["q_flow_lower_fold_sccm"] > 0.0
    assert metrics["hysteresis_width_sccm"] == pytest.approx(
        metrics["q_flow_upper_fold_sccm"] - metrics["q_flow_lower_fold_sccm"]
    )
    dq = np.gradient(branch.q_sccm, np.log(branch.p_Pa))
    interior = np.abs(dq) > 1.0e-3 * np.max(np.abs(dq))
    assert np.mean(branch.stable[interior] == (dq[interior] > 0.0)) > 0.98
    roots = find_steady_states(params, 0.80)
    assert len(roots) == 3
    assert [s.stable for s in roots] == [True, False, True]
    assert roots[0].p_Pa < roots[1].p_Pa < roots[2].p_Pa
    assert roots[0].theta_target < 0.5 < roots[2].theta_target
    assert roots[2].mode == "compound"
    widths = []
    for sp in (7.5e-3, 15.0e-3, 30.0e-3):
        br = compute_steady_branch(params.with_updates(pumping_speed_m3_s=sp))
        widths.append(br.metrics["hysteresis_width_sccm"])
    assert widths[0] > widths[1] > widths[2]


def test_dynamic_step_closure_and_steady_consistency():
    params = legacy_synthetic_o2_case()
    protocols, _ = build_default_protocols(params)
    sim = simulate_protocol(params, protocols[0], compute_budget=True, rtol=1e-9)
    assert sim.success and sim.budget is not None
    assert float(np.max(sim.budget["relative_closure_error"])) < 1e-10
    assert sim.p_Pa.min() >= -1e-12
    assert 0.0 - 1e-10 <= sim.theta_target.min() and sim.theta_target.max() <= 1.0 + 1e-10
    consistency = steady_consistency_for_simulation(params, sim)
    assert consistency["steady_p_error_Pa"] < 1e-4
    assert consistency["steady_theta_target_error"] < 1e-4
    assert consistency["steady_relative_flux_error"] < 1e-4
    assert consistency["nearest_steady_stable"] is True
    with pytest.raises(ValueError):
        simulate_protocol(params, constant_protocol("bad", 0.8, duration_s=1.0, n_points=3), method="not-a-method")
    with pytest.raises(ValueError):
        build_default_protocols(params.with_updates(yield_compound=0.0, alpha_target=0.001))


def test_bidirectional_scan_shows_dynamic_hysteresis_outside_static_folds():
    params = legacy_synthetic_o2_case()
    branch = compute_steady_branch(params)
    scan = run_bidirectional_scan(params, 0.5, 3.5, duration_s=50.0, n_points=101)
    analysis = analyze_scan(scan, branch)
    assert analysis["forward"]["jump_flow_sccm"] > analysis["static_q_upper_fold_sccm"]
    assert analysis["reverse"]["jump_flow_sccm"] < analysis["static_q_lower_fold_sccm"]
    assert analysis["forward_finite_rate_lag_sccm"] > 0.0
    assert analysis["reverse_finite_rate_lag_sccm"] < 0.0
    assert analysis["dynamic_hysteresis_width_sccm"] > analysis["static_hysteresis_width_sccm"]
    assert analysis["forward"]["theta_before"] < analysis["forward"]["theta_after"]
    with pytest.raises(ValueError):
        run_bidirectional_scan(params, 3.0, 0.5)


def test_compact_inversion_recovers_parameters_and_validates():
    params = legacy_synthetic_o2_case()
    protocols, _ = build_default_protocols(params)
    subset = protocols[:2]
    observations = generate_synthetic_observations(params, protocols, seed=20261229, noise=DEFAULT_NOISE)
    fit = fit_berg_parameters(
        params,
        observations,
        subset,
        ["alpha_target", "alpha_collector", "yield_compound"],
        {"alpha_target": 0.02, "alpha_collector": 0.01, "yield_compound": 0.02},
        {"alpha_target": 0.50, "alpha_collector": 0.40, "yield_compound": 0.30},
        channels=["p_Pa", "rel_flux"],
        initial={"alpha_target": 0.145, "alpha_collector": 0.082, "yield_compound": 0.102},
        noise=DEFAULT_NOISE,
        dataset="train",
        max_nfev=30,
    )
    assert fit.success
    assert fit.rank == 3 and fit.identifiable
    assert fit.condition_number < 100.0
    assert 0.5 < fit.reduced_chi2 < 1.5
    truth = {"alpha_target": 0.15, "alpha_collector": 0.08, "yield_compound": 0.10}
    frame = fit.to_frame(truth).set_index("parameter")
    assert frame["rel_error"].abs().max() < 0.02
    assert frame["std_error"].notna().all()
    assert fit.correlation.shape == (3, 3)
    assert np.allclose(np.diag(fit.correlation), 1.0)
    validation = evaluate_berg_predictions(
        params.with_updates(**fit.param_dict()),
        observations,
        protocols,
        ["p_Pa", "rel_flux"],
        noise=DEFAULT_NOISE,
        dataset="validation",
    )
    assert 0.5 < validation["overall"]["rmse_over_sigma"] < 1.5
    assert "val_ramp_down" in set(validation["predictions"]["protocol_id"])


def test_oes_only_benchmark_is_non_identifiable_and_matches_legacy(legacy_reference):
    params = legacy_synthetic_o2_case()
    result = fit_steady_oes_benchmark(params)
    ref = legacy_reference["unidentifiable_oes_benchmark"]
    assert result["rank"] == 1
    assert result["identifiable"] is False
    assert np.isinf(result["condition_number"])
    assert abs(float(result["correlation"][0, 1]) + 1.0) < 1e-6
    assert result["p_star_true_Pa"] == pytest.approx(float(ref["p_star_true_Pa"]), rel=1e-12)
    for p_star in result["p_star_fits_Pa"]:
        assert p_star == pytest.approx(float(ref["p_star_true_Pa"]), rel=1e-9)
    starts = [list(map(float, f.x)) for f in result["fits"]]
    assert starts[0] == pytest.approx(ref["fit_a_x"], abs=1e-12)
    assert starts[1] == pytest.approx(ref["fit_b_x"], abs=1e-12)
    interval = result["interval_95"]
    assert interval["lower"] == pytest.approx(ref["ci_alpha"][0])
    assert interval["upper"] == pytest.approx(ref["ci_alpha"][1])
    assert not interval["bounded_lower"] and not interval["bounded_upper"]
    assert float(result["profile"]["delta_chi2"].max()) < 3.84
    with pytest.raises(ValueError):
        evaluate_berg_predictions(params, pd.DataFrame({"protocol_id": []}), [], ["p_Pa"])
