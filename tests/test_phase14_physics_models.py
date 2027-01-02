"""Phase 14 reduced physics closures: neutral gas, two-group electrons and Ar* pool."""

from __future__ import annotations

import numpy as np
import pytest

from pvdplasmatwin.constants import KB_J_PER_K, ELEMENTARY_CHARGE_C
from pvdplasmatwin.discharge import (
    ArStarPoolParameters,
    NeutralGasParameters,
    TwoGroupParameters,
    ar_star_pool_rhs,
    ar_star_qss,
    simulate_ar_star_pool,
    simulate_neutral_gas_pulse,
    simulate_two_group_electrons,
    two_group_rhs,
)


def _gas_params(**overrides):
    base = dict(
        volume_ir_m3=3.2e-5,
        volume_bulk_m3=0.01,
        target_area_m2=0.00196,
        reservoir_density_m3=1.2e20,
        reservoir_temperature_K=300.0,
        refill_frequency_per_s=0.0,
        pressure_exchange_volume_flow_m3_s=0.01,
        sputter_wind_thermalization_efficiency=0.01,
        sputter_wind_speed_m_s=1.0e3,
        gas_heating_power_ir_W_m3=0.0,
    )
    base.update(overrides)
    return NeutralGasParameters(**base)


def _gas_initial(params):
    n = params.reservoir_density_m3
    e = 1.5 * n * KB_J_PER_K * params.reservoir_temperature_K
    return np.array([n, n, e, e], dtype=float)


def test_neutral_gas_preserves_particles_and_energy_when_isolated():
    params = _gas_params()
    result = simulate_neutral_gas_pulse(params, _gas_initial(params), window_s=1.0e-4, n_output=101)
    assert abs(result["particle_balance_residual_m3"]) < 1.0e-6
    assert abs(result["energy_balance_residual_J"]) < 1.0e-8
    np.testing.assert_allclose(result["states"][0], result["states"][-1], rtol=1e-10, atol=1e-12)


def test_sputter_wind_heats_ir_and_drives_rarefaction_conservatively():
    params = _gas_params()
    result = simulate_neutral_gas_pulse(
        params, _gas_initial(params), window_s=1.0e-4,
        sputter_flux_m2_s=1.0e23, n_output=101,
    )
    assert result["peak_T_g_ir_K"] > params.reservoir_temperature_K
    assert result["final_argon_depletion_ir"] > 0.0
    total_particles = params.reservoir_density_m3 * (params.volume_ir_m3 + params.volume_bulk_m3)
    assert abs(result["particle_balance_residual_m3"]) < 1.0e-9 * total_particles
    assert abs(result["energy_balance_residual_J"]) < 1.0e-4


def test_two_group_electrons_conserve_particles_and_energy():
    params = TwoGroupParameters(
        cold_ionization_rate_m3_s=1.0e-16,
        hot_ionization_rate_m3_s=1.0e-15,
        cold_excitation_rate_m3_s=0.0,
        hot_excitation_rate_m3_s=0.0,
        intergroup_energy_exchange_frequency_per_s=1.0e3,
        input_power_density_W_m3=1.0e4,
        input_hot_fraction=0.5,
    )
    n_c = 1.0e17
    n_h = 1.0e16
    n_g = 1.0e20
    te_c = 2.0
    te_h = 10.0
    y0 = np.array([
        n_g, n_c, n_h,
        1.5 * n_c * ELEMENTARY_CHARGE_C * te_c,
        1.5 * n_h * ELEMENTARY_CHARGE_C * te_h,
    ])
    rhs = two_group_rhs(0.0, y0, params)
    np.testing.assert_allclose(rhs["f"], np.asarray(rhs["f"], dtype=float))
    result = simulate_two_group_electrons(params, y0, window_s=1.0e-6, n_output=51)
    assert np.all(np.isfinite(result["states"]))
    assert result["peak_Te_hot_eV"] > result["peak_Te_cold_eV"]
    assert abs(result["particle_balance_residual_m3"]) < 1.0e-3 * max(
        abs(result["integrated_ionization_source_m3"]), 1.0
    )
    assert abs(result["energy_balance_residual_J_m3"]) < 1.0e-4 * max(
        float(np.max(result["states"][:, 3] + result["states"][:, 4])), 1.0
    )


def test_ar_star_pool_couples_penning_online_with_copper_conservation():
    params = ArStarPoolParameters(
        electron_density_m3=1.0e18,
        argon_ground_density_m3=1.0e20,
        excitation_rate_m3_s=1.0e-16,
        stepwise_ionization_rate_m3_s=1.0e-16,
        quenching_frequency_per_s=1.0e5,
        wall_loss_frequency_per_s=2.0e4,
        penning_rate_m3_s=4.2e-15,
    )
    y0 = np.array([1.0e15, 1.0e18, 1.0e12], dtype=float)
    rhs = ar_star_pool_rhs(0.0, y0, params)
    assert rhs["penning_source_m3_s"] > 0.0
    result = simulate_ar_star_pool(params, y0, window_s=1.0e-6, n_output=51)
    assert result["peak_n_star_m3"] > 0.0
    assert result["integrated_penning_source_m3"] > 0.0
    assert abs(result["ar_star_balance_residual_m3"]) < 1.0e-6 * max(result["peak_n_star_m3"], 1.0)
    assert abs(result["copper_nuclei_balance_residual_m3"]) < 1.0e-6 * 1.0e18
    qss = ar_star_qss(params, 1.0e18)
    assert np.isfinite(qss["n_star_qss_m3"]) and qss["penning_source_qss_m3_s"] > 0.0
    # Penning must not be silently absent from the online closure.
    assert result["final_n_cu_plus_m3"] > y0[2]


def test_series_resistance_voltage_limited_sample_reports_exact_kvl():
    from pvdplasmatwin.data import (
        get_bundled_synthetic_target,
        load_bundled_synthetic_dataset,
        load_bundled_synthetic_metal_dataset,
    )
    from pvdplasmatwin.discharge import HipimsIrmModel, IrmParameters, build_trapezoidal_pulse_waveform

    wf = build_trapezoidal_pulse_waveform(
        period_s=1.0e-3, on_voltage_V=-600.0, on_current_A=10.0,
        pulse_duration_s=1.0e-4, rise_s=1.0e-5, fall_s=1.0e-5, current_delay_s=1.0e-5, n_uniform=31,
    )
    params = IrmParameters(
        volume_ir_m3=0.001, volume_bulk_m3=0.009, target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05, current_closure="predicted",
        control_mode="voltage", circuit_model="series_resistance", series_resistance_ohm=20.0,
        plasma_potential_V=20.0,
    )
    model = HipimsIrmModel(
        load_bundled_synthetic_dataset(), load_bundled_synthetic_metal_dataset(),
        get_bundled_synthetic_target("Al"), params, wf,
    )
    y = model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=3.0)
    # Create a low-voltage tail sample where the circuit cannot deliver I_Bohm.
    from pvdplasmatwin.discharge import HipimsWaveform
    low_v = HipimsWaveform(
        time_s=np.array([0.0, 1.0e-4, 1.0e-4 + 1.0e-9, 2.0e-4, 1.0e-3]),
        voltage_V=np.array([0.0, -0.05, -0.05, 0.0, 0.0]),
        current_A=np.array([0.0, 0.0, 0.0, 0.0, 0.0]),
    )
    tail_model = HipimsIrmModel(
        load_bundled_synthetic_dataset(), load_bundled_synthetic_metal_dataset(),
        get_bundled_synthetic_target("Al"), params, low_v,
    )
    terms = tail_model._evaluate(1.05e-4, *tail_model._unpack(y))
    elec = terms["electrical"]
    assert elec["circuit_voltage_limited"] is True
    assert elec["circuit_voltage_residual_V"] < 1.0e-12
    assert elec["effective_current_A"] >= 0.0
    # Current is limited/zero at the tail, not a spurious zero-voltage/zero-current
    # pair: target voltage remains the undropped supply voltage.
    assert elec["voltage_V"] < 0.0
    assert elec["voltage_V"] == pytest.approx(elec["supply_voltage_V"], rel=1e-12)
