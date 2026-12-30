"""Tests for W3 steady/transient solvers, scans, closure and consistency."""

from __future__ import annotations

import numpy as np
import pytest

from pvdplasmatwin.constants import ELEMENTARY_CHARGE_C
from pvdplasmatwin.data import RateDataset, RateProcess, load_bundled_synthetic_dataset
from pvdplasmatwin.discharge import (
    ArGlobalModel,
    ArGlobalParameters,
    SteadySolveError,
    TransientSolveError,
    run_steady_scan,
    simulate_transient,
    solve_steady,
    steady_transient_consistency,
)


def reduced_params(**overrides) -> ArGlobalParameters:
    payload = dict(
        volume_m3=0.01,
        effective_wall_loss_area_m2=0.05,
        absorbed_power_W=200.0,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=10.0,
    )
    payload.update(overrides)
    return ArGlobalParameters(**payload)


def reduced_model(**overrides) -> ArGlobalModel:
    return ArGlobalModel(load_bundled_synthetic_dataset(), reduced_params(**overrides))


def _process(process_id: str, kind: str, threshold: float, loss: float, rule: str, sigma0: float) -> RateProcess:
    if threshold > 0.0:
        energy = np.concatenate([[0.0], np.linspace(threshold, 200.0, 801)])
        sigma = np.where(energy >= threshold, sigma0, 0.0)
    else:
        energy = np.linspace(0.0, 200.0, 801)
        sigma = np.full_like(energy, sigma0)
    return RateProcess(
        process_id,
        kind,
        "synthetic test process",
        threshold,
        loss,
        rule,
        energy,
        sigma,
        "linear",
    )


def lumped_model() -> ArGlobalModel:
    processes = {
        "test_elastic": _process("test_elastic", "elastic_momentum_transfer", 0.0, 0.0, "elastic_mass_ratio", 1.0e-19),
        "test_ion": _process("test_ion", "ionization", 15.76, 15.76, "constant", 3.0e-20),
        "test_exc": _process("test_exc", "excitation_lumped", 11.55, 11.55, "constant", 1.2e-20),
        "test_step": _process("test_step", "stepwise_ionization", 4.21, 4.21, "constant", 2.0e-20),
    }
    rates = RateDataset(
        dataset_id="unit_test_constant_sections",
        description="Synthetic constant step cross sections for W3 tests",
        origin="synthetic",
        redistributable=True,
        license={"name": "synthetic-internal"},
        species_ids=("Ar", "Ar+"),
        processes=processes,
        validity={"electron_temperature_eV": [1.0, 5.0]},
    )
    return ArGlobalModel(
        rates,
        ArGlobalParameters(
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
        ),
    )


# ---------------------------------------------------------------------------
# Steady solver
# ---------------------------------------------------------------------------


def test_solve_steady_reduced_matches_reference_and_stability():
    model = reduced_model()
    solution = solve_steady(model)
    assert solution.success
    assert solution.relative_residual <= solution.residual_tolerance == 1.0e-8
    assert solution.relative_residual < 1.0e-10
    assert solution.electron_temperature_eV == pytest.approx(2.749129, rel=1.0e-5)
    assert solution.mean_electron_energy_eV == pytest.approx(1.5 * solution.electron_temperature_eV, rel=1.0e-14)
    assert solution.state[0] == pytest.approx(2.269330e17, rel=2.0e-4)
    assert solution.state[1] == pytest.approx(model.params.reservoir_density_m3, rel=1.0e-8)
    assert solution.state[2] > 0.0
    assert solution.absorbed_power_W == 200.0
    assert solution.stable is True
    assert solution.max_real_eigenvalue < 0.0
    assert solution.eigenvalues.shape == (3,)
    assert solution.nfev > 0
    diag = solution.diagnostics
    assert diag.absorbed_power_density_W_m3 == pytest.approx(200.0 / 0.01, rel=1.0e-14)
    assert diag.total_loss_power_W_m3 == pytest.approx(200.0 / 0.01, rel=1.0e-8)
    row = solution.to_row()
    assert row["success"] is True and row["stable"] is True
    assert row["absorbed_power_W"] == pytest.approx(200.0)
    assert row["total_loss_power_density_W_m3"] == pytest.approx(20000.0, rel=1.0e-8)
    assert row["within_rates_validity"] is True


def test_solve_steady_lumped_pool():
    model = lumped_model()
    solution = solve_steady(model)
    assert solution.success
    assert solution.state.size == 4
    assert solution.relative_residual < 1.0e-10
    assert solution.electron_temperature_eV == pytest.approx(1.985568, rel=1.0e-5)
    assert solution.state[0] == pytest.approx(2.326075e17, rel=2.0e-4)
    assert solution.state[2] == pytest.approx(6.438052e15, rel=2.0e-3)
    assert solution.state[2] < solution.state[0]
    assert solution.stable is True
    assert solution.diagnostics.stepwise_inelastic_power_W_m3 > 0.0
    assert solution.to_row()["excited_ar_density_m3"] == pytest.approx(float(solution.state[2]))


def test_solve_steady_fallbacks_and_validation():
    model = reduced_model()
    n_res = model.params.reservoir_density_m3
    # A physically valid but deliberately poor guess (Te=1.2 eV, n_e=1e14) still converges.
    poor_guess = np.array([1.0e14, n_res, 1.5 * 1.0e14 * ELEMENTARY_CHARGE_C * 1.2])
    solution = solve_steady(model, initial_guess=poor_guess)
    assert solution.success
    assert solution.electron_temperature_eV == pytest.approx(2.749129, rel=1.0e-4)

    zero_power = reduced_model(absorbed_power_W=0.0)
    with pytest.raises(SteadySolveError, match="absorbed_power_W"):
        solve_steady(zero_power)
    # A deliberately tiny nfev budget must not be able to satisfy the polished root tolerance.
    with pytest.raises(SteadySolveError):
        solve_steady(model, te_guesses=[10.0], residual_tolerance=1.0e-14, max_nfev=10, log_span=0.2)

    with pytest.raises(ValueError, match="residual_tolerance"):
        solve_steady(model, residual_tolerance=0.0)
    with pytest.raises(ValueError, match="log_span"):
        solve_steady(model, log_span=-1.0)
    with pytest.raises(ValueError, match="max_nfev"):
        solve_steady(model, max_nfev=5)
    with pytest.raises(ValueError):
        solve_steady(model, initial_guess=np.array([-1.0, n_res, 1.0]))
    with pytest.raises(ValueError, match="te_guesses"):
        solve_steady(model, te_guesses=[])
    with pytest.raises(ValueError, match="te_guesses"):
        solve_steady(model, te_guesses=[-1.0, 0.0])
    with pytest.raises(TypeError):
        solve_steady("not a model")  # type: ignore[arg-type]


def test_steady_scans_power_pressure_and_failed_points():
    rates = load_bundled_synthetic_dataset()
    params = reduced_params()
    power_scan = run_steady_scan(rates, params, "absorbed_power_W", [20.0, 50.0, 100.0, 200.0, 400.0])
    assert power_scan["success"].all()
    assert list(power_scan["value"]) == [20.0, 50.0, 100.0, 200.0, 400.0]
    assert np.all(np.diff(power_scan["electron_density_m3"].to_numpy()) > 0.0)
    # Reduced-mode structural property: Te is set by pressure/neutral balance and independent of power.
    assert np.allclose(power_scan["electron_temperature_eV"].to_numpy(), power_scan["electron_temperature_eV"].iloc[0], rtol=1e-6)
    assert (power_scan["relative_residual"] < 1.0e-8).all()
    assert (power_scan["absorbed_power_W"] == power_scan["value"]).all()
    assert power_scan["stable"].all()

    pressure_scan = run_steady_scan(rates, params, "gas_pressure_Pa", [0.2, 0.5, 1.0, 2.0])
    assert pressure_scan["success"].all()
    assert np.all(np.diff(pressure_scan["electron_temperature_eV"].to_numpy()) < 0.0)
    assert (pressure_scan["relative_residual"] < 1.0e-8).all()
    assert pressure_scan["within_rates_validity"].all()

    with_failure = run_steady_scan(rates, params, "absorbed_power_W", [0.0, 100.0])
    assert with_failure.loc[0, "success"] == False  # noqa: E712
    assert "absorbed_power_W" in with_failure.loc[0, "message"]
    assert with_failure.loc[1, "success"] == True  # noqa: E712
    assert with_failure.loc[1, "electron_density_m3"] > 0.0

    with pytest.raises(ValueError, match="unsupported scan parameter"):
        run_steady_scan(rates, params, "volume_m3_invalid", [1.0])
    with pytest.raises(ValueError, match="non-empty"):
        run_steady_scan(rates, params, "absorbed_power_W", [])
    with pytest.raises(ValueError, match="non-empty"):
        run_steady_scan(rates, params, "absorbed_power_W", [100.0, np.nan])


# ---------------------------------------------------------------------------
# Transient solver
# ---------------------------------------------------------------------------


def test_transient_from_steady_hold_and_power_step_relaxation():
    low_model = reduced_model(absorbed_power_W=100.0)
    high_model = reduced_model(absorbed_power_W=400.0)
    low = solve_steady(low_model)
    high = solve_steady(high_model)

    hold = simulate_transient(high_model, high.state, [0.0, 0.5, 2.0, 5.0])
    assert hold.success and hold.used_log_state is True
    assert hold.states.shape == (4, 3)
    assert hold.time_s.tolist() == [0.0, 0.5, 2.0, 5.0]
    assert np.max(hold.particle_closure_relative) < 1.0e-9
    assert np.max(hold.energy_closure_relative) < 1.0e-9
    relative_drift = np.max(np.abs(hold.final_state - high.state) / high.state)
    assert relative_drift < 1.0e-8
    frame = hold.to_frame()
    assert {
        "time_s",
        "electron_density_m3",
        "ground_ar_density_m3",
        "electron_energy_density_J_m3",
        "electron_temperature_eV",
        "cumulative_source_m3",
        "cumulative_wall_loss_m3",
        "cumulative_energy_in_J_m3",
        "cumulative_energy_loss_J_m3",
        "particle_closure_relative",
        "energy_closure_relative",
    }.issubset(frame.columns)

    # Step from a low-power steady state to the high-power model: relaxes to the new steady state.
    step = simulate_transient(high_model, low.state, [0.0, 0.02, 0.05, 0.1, 0.5, 1.0])
    assert step.success
    assert np.max(step.particle_closure_relative) < 1.0e-9
    assert np.max(step.energy_closure_relative) < 1.0e-9
    assert step.states[-1, 0] > low.state[0]
    assert np.max(np.abs(step.final_state - high.state) / high.state) < 1.0e-5
    assert abs(step.final_electron_temperature_eV - high.electron_temperature_eV) < 1.0e-3


def test_transient_lumped_pool_and_zero_excited_initial_state():
    model = lumped_model()
    steady = solve_steady(model)
    tref = simulate_transient(model, steady.state, [0.0, 0.2, 1.0])
    assert tref.success and tref.used_log_state is True
    assert np.max(tref.particle_closure_relative) < 1.0e-9
    assert np.max(tref.energy_closure_relative) < 1.0e-9
    assert np.max(np.abs(tref.final_state - steady.state) / steady.state) < 1.0e-8
    assert tref.states.shape == (3, 4)

    # Excited pool starting at exactly zero cannot use log coordinates; physical fallback must grow n* > 0.
    y0 = steady.state.copy()
    y0[2] = 0.0
    tzero = simulate_transient(model, y0, [0.0, 0.05, 0.5])
    assert tzero.success and tzero.used_log_state is False
    assert tzero.states[0, 2] == 0.0
    assert tzero.states[-1, 2] > 0.0
    assert np.max(tzero.particle_closure_relative) < 1.0e-8
    assert np.max(tzero.energy_closure_relative) < 1.0e-8
    assert np.max(np.abs(tzero.final_state - steady.state) / steady.state) < 1.0e-4


def test_transient_without_conservation_tracking_is_consistent_with_tracked_run():
    model = reduced_model()
    steady = solve_steady(model)
    times = [0.0, 0.05, 0.2, 1.0]
    tracked = simulate_transient(model, steady.state, times, track_conservation=True)
    plain = simulate_transient(model, steady.state, times, track_conservation=False)
    assert plain.success and tracked.success
    assert plain.cumulative_source_m3 is None
    assert plain.particle_closure_relative is None
    assert plain.used_log_state is True
    assert np.max(np.abs(plain.states[:, 0] - tracked.states[:, 0]) / tracked.states[:, 0]) < 1.0e-6
    assert np.max(
        np.abs(plain.electron_temperature_eV - tracked.electron_temperature_eV) / tracked.electron_temperature_eV
    ) < 1.0e-6
    frame = plain.to_frame()
    assert "cumulative_source_m3" not in frame.columns


def test_transient_edge_cases_and_validation():
    model = reduced_model()
    steady = solve_steady(model)
    y0 = steady.state
    instant = simulate_transient(model, y0, [0.0])
    assert instant.success and instant.nfev == 0
    assert instant.states.shape == (1, 3)
    assert instant.particle_closure_relative[0] == 0.0
    assert instant.energy_closure_relative[0] == 0.0

    flat = simulate_transient(model, y0, [0.0, 1.0], method="LSODA", rtol=1.0e-6, atol=1.0e-9, max_step=2.0)
    assert flat.success and flat.method == "LSODA" and flat.rtol == 1.0e-6 and flat.max_step == 2.0
    assert flat.atol.shape == (7,) and np.all(flat.atol == 1.0e-9)

    for bad_time in ([], [0.0, 0.0], [1.0, 0.5], [-0.1, 1.0], [0.0, np.nan]):
        with pytest.raises(ValueError):
            simulate_transient(model, y0, bad_time)
    with pytest.raises(ValueError, match="rtol"):
        simulate_transient(model, y0, [0.0, 1.0], rtol=0.0)
    with pytest.raises(ValueError, match="max_step"):
        simulate_transient(model, y0, [0.0, 1.0], max_step=0.0)
    with pytest.raises(ValueError, match="atol"):
        simulate_transient(model, y0, [0.0, 1.0], atol=[1.0, 2.0])
    with pytest.raises(ValueError, match="atol"):
        simulate_transient(model, y0, [0.0, 1.0], atol=-1.0)
    with pytest.raises(ValueError):
        simulate_transient(model, [-1.0, y0[1], y0[2]], [0.0, 1.0])
    with pytest.raises(TypeError):
        simulate_transient("not a model", y0, [0.0, 1.0])  # type: ignore[arg-type]


def test_solver_tolerance_and_step_size_sensitivity():
    low_model = reduced_model(absorbed_power_W=100.0)
    high_model = reduced_model(absorbed_power_W=400.0)
    low = solve_steady(low_model)
    times = [0.0, 0.02, 0.05, 0.1, 0.5]
    reference = simulate_transient(high_model, low.state, times, method="LSODA", rtol=1.0e-10, track_conservation=True)
    assert reference.success
    variants = {
        "Radau 1e-7 default": dict(method="Radau", rtol=1.0e-7),
        "Radau 1e-8 max_step=0.5": dict(method="Radau", rtol=1.0e-8, max_step=0.5),
        "LSODA 1e-8": dict(method="LSODA", rtol=1.0e-8),
        "LSODA 1e-6": dict(method="LSODA", rtol=1.0e-6),
    }
    results = {}
    for label, kwargs in variants.items():
        variant = simulate_transient(high_model, low.state, times, track_conservation=True, **kwargs)
        results[label] = variant
        n_rel = float(np.max(np.abs(variant.states[:, 0] - reference.states[:, 0]) / reference.states[:, 0]))
        te_rel = float(
            np.max(
                np.abs(variant.electron_temperature_eV - reference.electron_temperature_eV)
                / reference.electron_temperature_eV
            )
        )
        assert n_rel < 1.0e-4, (label, n_rel)
        assert te_rel < 1.0e-4, (label, te_rel)
        assert np.max(variant.particle_closure_relative) < 1.0e-8
        assert np.max(variant.energy_closure_relative) < 1.0e-8
    # Default Radau and tighter Radau settings should agree much better than the 1e-6 LSODA tolerance.
    tight = results["Radau 1e-8 max_step=0.5"]
    default = results["Radau 1e-7 default"]
    tight_te = float(
        np.max(
            np.abs(tight.electron_temperature_eV - reference.electron_temperature_eV)
            / reference.electron_temperature_eV
        )
    )
    default_te = float(
        np.max(
            np.abs(default.electron_temperature_eV - reference.electron_temperature_eV)
            / reference.electron_temperature_eV
        )
    )
    assert tight_te < 1.0e-5
    assert default_te < 1.0e-5


def test_steady_transient_consistency_helper():
    model = reduced_model()
    steady = solve_steady(model)
    consistency = steady_transient_consistency(model, steady, 5.0)
    assert consistency["duration_s"] == 5.0
    assert consistency["max_relative_state_error"] < 1.0e-8
    assert consistency["electron_temperature_error_eV"] < 1.0e-8
    assert consistency["final_particle_closure_relative"] < 1.0e-8
    assert consistency["final_energy_closure_relative"] < 1.0e-8
    assert consistency["nfev"] > 0
    for name in model.state_names:
        assert f"{name}_relative_error" in consistency
    assert consistency["final_state"].shape == steady.state.shape

    with pytest.raises(ValueError, match="duration_s"):
        steady_transient_consistency(model, steady, 0.0)
    with pytest.raises(TypeError):
        steady_transient_consistency(model, "not steady", 1.0)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        steady_transient_consistency("not model", steady, 1.0)  # type: ignore[arg-type]
