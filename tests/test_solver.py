"""Solver tests: steady branches, stability, dynamic accuracy, scans and sweeps."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from pvdstatelab.data.cases import literature_case, synthetic_case
from pvdstatelab.data.protocols import build_default_protocols
from pvdstatelab.solver.analysis import (
    analyze_scan,
    parameter_from_ui,
    parameter_to_ui,
    run_bidirectional_scan,
    run_scan_rate_study,
    solver_sensitivity_study,
    steady_consistency_for_simulation,
    sweep_hysteresis_parameter,
)
from pvdstatelab.solver.dynamic import simulate_protocol
from pvdstatelab.solver.steady import (
    compute_steady_branch,
    find_steady_states,
    select_steady_state,
    steady_q_of_p_sccm,
    steady_state_at_q,
)


@pytest.fixture(scope="module")
def synthetic_branch():
    return compute_steady_branch(synthetic_case())


def test_literature_and_synthetic_cases_show_hysteresis():
    for params in (synthetic_case(), literature_case()):
        branch = compute_steady_branch(params)
        m = branch.metrics
        assert m["has_hysteresis"] is True
        assert m["q_flow_upper_fold_sccm"] > m["q_flow_lower_fold_sccm"] > 0.0
        assert m["hysteresis_width_sccm"] == pytest.approx(
            m["q_flow_upper_fold_sccm"] - m["q_flow_lower_fold_sccm"], rel=1e-12
        )
        assert np.any(branch.stable) and np.any(~branch.stable)
        # Fold points are extrema of Q(p): Q(p_fold) equals fold Q.
        for fold in branch.folds.values():
            q_here = float(steady_q_of_p_sccm(params, float(fold["p_Pa"])))
            assert q_here == pytest.approx(float(fold["q_sccm"]), rel=1e-8)
        # Linear stability agrees with the sign of dQ/dp away from folds.
        dq = np.gradient(branch.q_sccm, np.log(branch.p_Pa))
        interior = np.abs(dq) > 1e-3 * np.max(np.abs(dq))
        agreement = np.mean(branch.stable[interior] == (dq[interior] > 0.0))
        assert agreement > 0.98


def test_steady_roots_inside_and_outside_hysteresis_window(synthetic_branch):
    params = synthetic_case()
    q_mid = float(synthetic_branch.metrics["q_mid_hysteresis_sccm"])
    roots_mid = find_steady_states(params, q_mid)
    assert len(roots_mid) == 3
    assert [s.stable for s in roots_mid] == [True, False, True]
    assert roots_mid[0].p_Pa < roots_mid[1].p_Pa < roots_mid[2].p_Pa
    theta_upper_fold = float(synthetic_branch.metrics["forward_jump_theta_target"])
    theta_lower_fold = float(synthetic_branch.metrics["reverse_jump_theta_target"])
    assert roots_mid[0].theta_target < theta_upper_fold
    assert theta_upper_fold < roots_mid[1].theta_target < theta_lower_fold
    assert roots_mid[2].theta_target > theta_lower_fold
    assert not roots_mid[1].stable
    assert max(s.max_real_eigenvalue for s in roots_mid[:1]) < 0.0
    assert roots_mid[1].max_real_eigenvalue > 0.0

    q_low = 0.4 * float(synthetic_branch.metrics["q_flow_lower_fold_sccm"])
    q_high = 1.8 * float(synthetic_branch.metrics["q_flow_upper_fold_sccm"])
    assert len(find_steady_states(params, q_low)) == 1
    assert len(find_steady_states(params, q_high)) == 1
    assert select_steady_state(roots_mid, "low_p").p_Pa == pytest.approx(roots_mid[0].p_Pa)
    assert select_steady_state(roots_mid, "high_p").p_Pa == pytest.approx(roots_mid[2].p_Pa)
    with pytest.raises(ValueError):
        find_steady_states(params, 1.0, p_min_Pa=1e-3, p_max_Pa=1e-3 * 1.1, n_scan=5)


def test_steady_error_handler_negative_flow():
    with pytest.raises(ValueError):
        find_steady_states(synthetic_case(), -1.0)


def test_solver_accuracy_and_step_size_insensitivity_against_radau_reference():
    params = synthetic_case()
    protocols, _ = build_default_protocols(params)
    step_up = protocols[0]
    reference = simulate_protocol(
        params,
        step_up,
        method="Radau",
        rtol=1e-10,
        atol=(1e-12, 1e-13, 1e-13),
        max_step=0.25,
    )
    for kwargs in (
        {"method": "LSODA", "rtol": 1e-8, "atol": (1e-10, 1e-11, 1e-11)},
        {"method": "LSODA", "rtol": 1e-8, "atol": (1e-10, 1e-11, 1e-11), "max_step": 0.5},
        {"method": "BDF", "rtol": 1e-8, "atol": (1e-10, 1e-11, 1e-11)},
    ):
        test = simulate_protocol(params, step_up, **kwargs)
        assert np.max(np.abs(test.p_Pa - reference.p_Pa)) < 1e-5
        assert np.max(np.abs(test.theta_target - reference.theta_target)) < 1e-5
        assert np.max(np.abs(test.theta_collector - reference.theta_collector)) < 1e-5
        assert np.max(
            np.abs(test.derived["relative_deposition_flux"] - reference.derived["relative_deposition_flux"])
        ) < 1e-5


def test_long_hold_matches_steady_state_and_conserves_particles():
    params = synthetic_case()
    protocols, _ = build_default_protocols(params)
    sim = simulate_protocol(params, protocols[0], compute_budget=True, rtol=1e-9)
    consistency = steady_consistency_for_simulation(params, sim)
    assert consistency["steady_p_error_Pa"] < 1e-4
    assert consistency["steady_theta_target_error"] < 1e-4
    assert consistency["steady_relative_flux_error"] < 1e-4
    assert consistency["nearest_steady_stable"] is True
    assert float(np.max(sim.budget["relative_closure_error"])) < 1e-10


def test_bidirectional_scan_jumps_and_finite_rate_convergence(synthetic_branch):
    params = synthetic_case()
    q_low = 0.5
    q_high = 3.5
    fast = run_bidirectional_scan(params, q_low, q_high, duration_s=50.0, n_points=201)
    slow = run_bidirectional_scan(params, q_low, q_high, duration_s=200.0, n_points=201)
    fast_a = analyze_scan(fast, synthetic_branch)
    slow_a = analyze_scan(slow, synthetic_branch)
    upper = synthetic_branch.metrics["q_flow_upper_fold_sccm"]
    lower = synthetic_branch.metrics["q_flow_lower_fold_sccm"]
    # Dynamic transitions occur outside the static folds and lag inward with faster ramps.
    assert slow_a["forward"]["jump_flow_sccm"] > upper
    assert slow_a["reverse"]["jump_flow_sccm"] < lower
    assert slow_a["forward"]["jump_flow_sccm"] < fast_a["forward"]["jump_flow_sccm"]
    assert slow_a["reverse"]["jump_flow_sccm"] > fast_a["reverse"]["jump_flow_sccm"]
    assert abs(slow_a["forward_finite_rate_lag_sccm"]) < abs(fast_a["forward_finite_rate_lag_sccm"])
    assert abs(slow_a["reverse_finite_rate_lag_sccm"]) < abs(fast_a["reverse_finite_rate_lag_sccm"])
    assert slow_a["dynamic_hysteresis_width_sccm"] > slow_a["static_hysteresis_width_sccm"]
    assert slow_a["forward"]["theta_before"] < 0.6 and slow_a["forward"]["theta_after"] > 0.85
    assert slow_a["reverse"]["theta_before"] > 0.75 and slow_a["reverse"]["theta_after"] < 0.35

    rate_df = run_scan_rate_study(
        params,
        synthetic_branch,
        q_low,
        q_high,
        base_duration_s=100.0,
        n_points=201,
        durations=[25.0, 100.0, 400.0],
    )
    assert list(rate_df["duration_s"]) == [25.0, 100.0, 400.0]
    assert rate_df["forward_finite_rate_lag_sccm"].is_monotonic_decreasing
    assert rate_df["reverse_finite_rate_lag_sccm"].is_monotonic_increasing
    assert rate_df["forward_jump_sccm"].is_monotonic_decreasing
    assert rate_df["reverse_jump_sccm"].is_monotonic_increasing


def test_parameter_sweeps_have_expected_qualitative_trends():
    base = synthetic_case()
    sp = sweep_hysteresis_parameter(base, "pumping_speed_m3_s", n_points=7)
    area = sweep_hysteresis_parameter(base, "target_area_m2", n_points=7)
    ji = sweep_hysteresis_parameter(base, "ion_current_density_A_m2", n_points=7)
    alpha = sweep_hysteresis_parameter(base, "alpha_target", n_points=7)
    for df in (sp, area, ji, alpha):
        assert isinstance(df, pd.DataFrame)
        assert len(df) == 7
        assert df["has_hysteresis"].all()
        assert (df["hysteresis_width_sccm"] > 0.0).all()
        assert (df["q_upper_fold_sccm"] > df["q_lower_fold_sccm"]).all()
    # Higher pumping speed narrows hysteresis; larger target area and ion current widen it.
    assert np.all(np.diff(sp["hysteresis_width_sccm"].to_numpy()) < 0.0)
    assert np.all(np.diff(area["hysteresis_width_sccm"].to_numpy()) > 0.0)
    assert np.all(np.diff(ji["hysteresis_width_sccm"].to_numpy()) > 0.0)
    assert sp["hysteresis_width_sccm"].iloc[-1] < sp["hysteresis_width_sccm"].iloc[0]
    # UI <-> SI conversion consistency for the target sticking coefficient.
    assert parameter_from_ui("alpha_target", parameter_to_ui("alpha_target", 0.17)) == pytest.approx(0.17)


def test_solver_sensitivity_study_reports_small_errors():
    params = synthetic_case()
    protocols, _ = build_default_protocols(params)
    df = solver_sensitivity_study(
        params,
        protocols[0],
        variants=[
            {"label": "LSODA tol 1e-8", "method": "LSODA", "rtol": 1e-8},
            {"label": "Radau tol 1e-8", "method": "Radau", "rtol": 1e-8},
        ],
    )
    assert len(df) == 2
    assert (df["max_abs_p_error_Pa"] < 1e-5).all()
    assert (df["max_abs_theta_t_error"] < 1e-5).all()
    assert (df["max_abs_rel_flux_error"] < 1e-5).all()
    assert (df["nfev"] > 0).all()
