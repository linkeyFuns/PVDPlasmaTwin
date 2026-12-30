"""Tests for bounded NLS, identifiability diagnostics, profile likelihood and UQ."""

from __future__ import annotations

import math

import numpy as np
import pytest

from pvdplasmatwin.inference import (
    ElectricalStudyConfig,
    least_squares_identifiability,
    local_sensitivity,
    profile_interval,
    profile_likelihood,
    run_electrical_identifiability_study,
    run_mode_b_local_uq,
)


def test_least_squares_full_rank_covariance_and_correlation():
    def residual(x):
        return np.array([(x[0] - 2.0) / 0.1, (x[1] - 3.0) / 0.2])

    result = least_squares_identifiability(
        residual,
        [1.0, 1.0],
        [0.0, 0.0],
        [5.0, 5.0],
        parameter_names=["a", "b"],
    )
    assert result.success and result.identifiable
    assert result.rank == 2
    assert result.condition_number == pytest.approx(2.0, rel=1e-6)
    np.testing.assert_allclose(result.x, [2.0, 3.0], atol=1e-8)
    np.testing.assert_allclose(result.standard_errors, [0.1, 0.2], rtol=1e-6)
    np.testing.assert_allclose(result.parameter_correlation, np.eye(2), atol=1e-8)
    np.testing.assert_allclose(result.pseudo_covariance, np.diag([0.01, 0.04]), rtol=1e-6)
    payload = result.to_dict()
    assert payload["parameter_names"] == ["a", "b"]
    assert payload["rank"] == 2


def test_least_squares_rank_deficient_reports_non_identifiability():
    def residual(x):
        return np.array([(x[0] + x[1] - 3.0) / 0.1])

    result = least_squares_identifiability(
        residual, [1.0, 1.0], [0.0, 0.0], [5.0, 5.0], parameter_names=["eta", "wall"]
    )
    assert result.success
    assert result.rank == 1
    assert not result.identifiable
    assert math.isinf(result.condition_number)
    assert np.all(np.isnan(result.standard_errors))
    assert abs(result.parameter_correlation[0, 1]) == pytest.approx(1.0)
    assert result.x.sum() == pytest.approx(3.0, abs=1e-8)


def test_profile_likelihood_flat_vs_curved_and_interval():
    def flat_residual(x):
        return np.array([(x[0] + x[1] - 3.0) / 0.1])

    grid = [0.5, 1.5, 2.5]
    profile_flat = profile_likelihood(
        flat_residual, [1.0, 2.0], ["eta", "wall"], "eta", grid, [0.0, 0.0], [5.0, 5.0], reference_cost=0.0
    )
    assert profile_flat["success"].all()
    assert profile_flat["cost"].max() < 1.0e-18
    assert profile_flat["delta_cost"].max() < 1.0e-18
    np.testing.assert_allclose(profile_flat["x_wall"], [2.5, 1.5, 0.5], atol=1e-8)
    interval_flat = profile_interval(profile_flat, threshold=1.0)
    assert interval_flat["lower"] == 0.5 and interval_flat["upper"] == 2.5
    assert not interval_flat["bounded_lower"] and not interval_flat["bounded_upper"]
    assert interval_flat["n_inside"] == 3

    def curved_residual(x):
        return np.array([(x[0] - 2.0) / 0.5, (x[1] - 1.0) / 0.2])

    profile_curved = profile_likelihood(
        curved_residual,
        [2.0, 1.0],
        ["a", "b"],
        "a",
        np.linspace(0.5, 3.5, 13),
        [0.0, 0.0],
        [5.0, 5.0],
        reference_cost=0.0,
    )
    assert profile_curved["delta_cost"].idxmin() == 6
    interval_1sigma = profile_interval(profile_curved, threshold=1.0)
    assert interval_1sigma["bounded_lower"] and interval_1sigma["bounded_upper"]
    interval_tight = profile_interval(profile_curved, threshold=0.1)
    assert interval_tight["upper"] - interval_tight["lower"] < interval_1sigma["upper"] - interval_1sigma["lower"]


def test_profile_likelihood_single_parameter_and_errors():
    def residual(x):
        return np.array([x[0] - 2.0])

    profile = profile_likelihood(residual, [2.0], ["a"], "a", [1.0, 2.0, 3.0], [0.0], [5.0])
    np.testing.assert_allclose(profile["delta_cost"], [0.5, 0.0, 0.5])
    interval = profile_interval(profile, threshold=0.1)
    assert interval["lower"] == 2.0 and interval["upper"] == 2.0
    assert interval["bounded_lower"] and interval["bounded_upper"]
    with pytest.raises(ValueError):
        profile_likelihood(residual, [2.0], ["a"], "missing", [1.0], [0.0], [5.0])
    with pytest.raises(ValueError):
        profile_likelihood(residual, [2.0], ["a"], "a", [], [0.0], [5.0])
    with pytest.raises(ValueError):
        profile_likelihood(residual, [2.0], ["a"], "a", [-1.0], [0.0], [5.0])
    with pytest.raises(ValueError):
        least_squares_identifiability(residual, [1.0], [2.0], [0.0])
    with pytest.raises(ValueError):
        least_squares_identifiability(residual, [1.0], [0.0], [5.0], parameter_names=["a", "b"])


def test_local_sensitivity_and_first_order_uq():
    def function(x):
        return {"f1": x[0] ** 2, "f2": x[1] / x[0], "f0": np.ones_like(x[0]) * 5.0}

    sens = local_sensitivity(
        function,
        [2.0, 4.0],
        ["x0", "x1"],
        output_names=["f1", "f2", "f0"],
        relative=True,
        rel_step=1.0e-5,
    )
    np.testing.assert_allclose(sens.sensitivity.loc["f1"], [2.0, 0.0], atol=1e-4)
    np.testing.assert_allclose(sens.sensitivity.loc["f2"], [-1.0, 1.0], atol=1e-4)
    np.testing.assert_allclose(sens.sensitivity.loc["f0"], [0.0, 0.0], atol=1e-6)
    uq = sens.uq({"x0": 0.1, "x1": 0.2})
    row_f1 = uq.set_index("output").loc["f1"]
    row_f2 = uq.set_index("output").loc["f2"]
    assert row_f1["relative_sigma_combined"] == pytest.approx(0.2, rel=1e-4)
    assert row_f1["absolute_sigma"] == pytest.approx(0.8, rel=1e-4)
    assert row_f2["relative_sigma_combined"] == pytest.approx(math.sqrt(0.01 + 0.04), rel=1e-4)
    with pytest.raises(ValueError):
        sens.uq({"x0": 0.1})
    with pytest.raises(ValueError):
        sens.uq({"x0": 0.1, "x1": -0.2})


def test_electrical_only_counterexample_and_te_breaks_degeneracy():
    config = ElectricalStudyConfig(
        profile_eta_grid=(0.45, 0.65, 0.85),
        ensemble_eta_values=(0.4, 0.9),
    )
    study = run_electrical_identifiability_study(config)
    fit_el = study["fit_electrical"]
    assert fit_el.rank == 1 and not fit_el.identifiable
    assert math.isinf(fit_el.condition_number)
    assert fit_el.parameter_correlation[0, 1] == pytest.approx(-1.0)
    assert np.all(np.isnan(fit_el.standard_errors))
    assert study["profile_electrical"]["delta_cost"].max() < 1.0e-8
    assert not study["interval_electrical"]["bounded_lower"]
    assert not study["interval_electrical"]["bounded_upper"]
    pairs = study["degenerate_pairs"]
    assert len(pairs) == 2
    assert pairs["electrical_residual_cost"].max() < 1.0e-12
    assert float(pairs["electron_temperature_eV"].max() - pairs["electron_temperature_eV"].min()) > 0.1
    assert float(pairs["metal_ion_fraction"].max() - pairs["metal_ion_fraction"].min()) > 0.02
    assert float(pairs["electron_density_m3"].max() - pairs["electron_density_m3"].min()) > 1.0e16
    assert float(study["truth"]["target_bohm_current_A"]) == pytest.approx(study["current_observed_A"])

    fit_comb = study["fit_electrical_plus_te"]
    assert fit_comb.rank == 2 and fit_comb.identifiable
    assert np.all(np.isfinite(fit_comb.standard_errors))
    assert math.isfinite(fit_comb.condition_number)
    assert fit_comb.x[0] == pytest.approx(0.70, abs=1e-5)
    assert fit_comb.x[1] == pytest.approx(1.00, abs=1e-5)
    assert study["profile_electrical_plus_te"]["delta_cost"].max() > 1.0
    assert study["interval_electrical_plus_te"]["bounded_lower"]


def test_mode_b_local_uq_unit_elasticity():
    result = run_mode_b_local_uq()
    sensitivity = result["sensitivity"]
    assert sensitivity.loc["absorbed_power_W", "eta_abs"] == pytest.approx(1.0, abs=1e-6)
    assert sensitivity.loc["absorbed_power_W", "wall_loss_area_scale"] == pytest.approx(0.0, abs=1e-6)
    uq = result["uq_table"]
    assert len(uq) == len(sensitivity)
    assert np.all(np.isfinite(uq["relative_sigma_combined"]))
    assert (uq["relative_sigma_combined"] > 0.0).all()
    assert result["base_x"].shape == (5,)
