"""Tests for Phase 2 Ar-metal steady/transient solvers and Mode B scans."""

from __future__ import annotations

import numpy as np
import pytest

from pvdplasmatwin.data import (
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
)
from pvdplasmatwin.discharge import (
    ArMetalGlobalModel,
    MetalSteadySolveError,
    MetalTransientSolveError,
    build_mode_b_model,
    run_metal_voltage_scan,
    simulate_metal_transient,
    solve_steady_metal,
)

BASE_KWARGS = dict(
    voltage_V=-350.0,
    current_A=2.0,
    target_area_m2=0.005,
    volume_m3=0.01,
    effective_wall_loss_area_m2=0.05,
    gas_pressure_Pa=0.5,
    gas_temperature_K=300.0,
    gas_exchange_frequency_per_s=50.0,
    metal_loss_frequency_per_s=200.0,
    power_coupling_efficiency=0.7,
    edge_to_center_ratio=0.5,
    target_edge_to_center_ratio=0.5,
)


@pytest.fixture(scope="module")
def ar_rates():
    return load_bundled_synthetic_dataset()


@pytest.fixture(scope="module")
def metal_rates():
    return load_bundled_synthetic_metal_dataset()


@pytest.fixture(scope="module")
def al_model(ar_rates, metal_rates):
    model, _, _ = build_mode_b_model(
        ar_rates, metal_rates, get_bundled_synthetic_target("Al"), **BASE_KWARGS
    )
    return model


def test_steady_solver_argument_validation_and_warm_guess(al_model):
    with pytest.raises(TypeError):
        solve_steady_metal("model")
    with pytest.raises(ValueError):
        solve_steady_metal(al_model, residual_tolerance=0.0)
    with pytest.raises(ValueError):
        solve_steady_metal(al_model, log_span=0.0)
    with pytest.raises(ValueError):
        solve_steady_metal(al_model, max_nfev=5)
    with pytest.raises(ValueError):
        solve_steady_metal(al_model, te_guesses=[])
    with pytest.raises(ValueError):
        solve_steady_metal(al_model, initial_guess=np.array([1.0, 2.0]))
    steady = solve_steady_metal(al_model)
    warm = solve_steady_metal(al_model, initial_guess=steady.state)
    assert warm.success and warm.relative_residual < 1.0e-10
    np.testing.assert_allclose(warm.state, steady.state, rtol=1.0e-8)
    assert warm.nfev <= steady.nfev


def test_mode_b_voltage_scan_continuation(ar_rates, metal_rates):
    target = get_bundled_synthetic_target("Al")
    scan = run_metal_voltage_scan(
        ar_rates,
        metal_rates,
        target,
        [300.0, 350.0, 400.0, 500.0],
        current_A=2.0,
        target_area_m2=0.005,
        volume_m3=0.01,
        effective_wall_loss_area_m2=0.05,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=50.0,
        metal_loss_frequency_per_s=200.0,
        power_coupling_efficiency=0.7,
        edge_to_center_ratio=0.5,
        target_edge_to_center_ratio=0.5,
    )
    assert len(scan) == 4
    assert scan["success"].all()
    assert scan["stable"].all()
    assert (scan["relative_residual"] < 1.0e-8).all()
    assert (scan["mode"] == "B").all()
    assert (scan["current_A"] == 2.0).all()
    assert np.allclose(scan["absorbed_power_W"], 0.7 * scan["voltage_V"].abs() * 2.0, rtol=1e-12)
    assert np.allclose(scan["target_current_from_flux_A"], 2.0, rtol=1e-12)
    assert (scan["sputter_yield"].diff().dropna() > 0.0).all()
    assert (scan["within_rates_validity"]).all()
    with pytest.raises(ValueError):
        run_metal_voltage_scan(
            ar_rates,
            metal_rates,
            target,
            [],
            current_A=2.0,
            target_area_m2=0.005,
            volume_m3=0.01,
            effective_wall_loss_area_m2=0.05,
            gas_pressure_Pa=0.5,
            gas_temperature_K=300.0,
            gas_exchange_frequency_per_s=50.0,
            metal_loss_frequency_per_s=200.0,
        )


def test_transient_closure_and_relaxation(al_model):
    steady = solve_steady_metal(al_model)
    y0 = steady.state.copy()
    y0[1] *= 1.02
    y0[2] *= 0.98
    y0[3] *= 1.03
    y0[4] *= 1.01
    times = np.linspace(0.0, 0.1, 11)
    transient = simulate_metal_transient(
        al_model, y0, times, method="BDF", rtol=1.0e-7, track_conservation=True
    )
    assert transient.success
    assert transient.used_log_state
    assert transient.states.shape == (11, 5)
    assert np.all(transient.electron_temperature_eV > 0.0)
    for values in (
        transient.electron_particle_closure_relative,
        transient.argon_nuclei_closure_relative,
        transient.metal_nuclei_closure_relative,
        transient.energy_closure_relative,
    ):
        assert values is not None
        assert np.all(np.isfinite(values))
        assert float(np.max(np.abs(values))) < 1.0e-8
    final = transient.final_state
    assert abs(transient.final_electron_temperature_eV - steady.electron_temperature_eV) / steady.electron_temperature_eV < 1.0e-5
    assert abs(final[1] - steady.state[1]) / steady.state[1] < 1.0e-5
    assert abs(final[2] - steady.state[2]) / steady.state[2] < 1.0e-5
    assert abs(final[3] - steady.state[3]) / steady.state[3] < 1.0e-5
    frame = transient.to_frame()
    assert len(frame) == 11
    assert "metal_nuclei_closure_relative" in frame.columns
    # Disabling conservation diagnostics yields no cumulative arrays.
    plain = simulate_metal_transient(al_model, steady.state, [0.0, 1.0e-4], track_conservation=False)
    assert plain.electron_particle_closure_relative is None
    assert plain.energy_closure_error_J_m3 is None
    assert "particle_closure_relative" not in plain.to_frame().columns


def test_transient_input_validation(al_model):
    steady = solve_steady_metal(al_model)
    with pytest.raises(TypeError):
        simulate_metal_transient("model", steady.state, [0.0, 1.0e-4])
    with pytest.raises(ValueError):
        simulate_metal_transient(al_model, steady.state, [0.0])
    with pytest.raises(ValueError):
        simulate_metal_transient(al_model, steady.state, [0.0, 1.0, 0.5])
    with pytest.raises(ValueError):
        simulate_metal_transient(al_model, steady.state, [0.0, 1.0e-4], rtol=0.0)
    with pytest.raises(ValueError):
        simulate_metal_transient(al_model, steady.state, [0.0, 1.0e-4], max_step=-1.0)
    with pytest.raises(ValueError):
        simulate_metal_transient(al_model, steady.state, [0.0, 1.0e-4], atol=np.ones(3))
    with pytest.raises(ValueError):
        simulate_metal_transient(al_model, np.array([1.0, 0.0]), [0.0, 1.0e-4])
