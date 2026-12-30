"""Physics-level tests: units, algebra, conservation, invariance and limits."""

from __future__ import annotations

import math

import numpy as np
import pytest

from pvdstatelab.data.cases import literature_case, synthetic_case
from pvdstatelab.data.protocols import constant_protocol
from pvdstatelab.physics.berg import (
    berg_jacobian,
    berg_rhs,
    classify_mode,
    derived_outputs,
    theta_target_steady_at_pressure,
)
from pvdstatelab.physics.parameters import (
    ELECTRON_CHARGE,
    KB,
    SCCM_TO_PA_M3_S,
    BergParameters,
)
from pvdstatelab.solver.dynamic import simulate_protocol
from pvdstatelab.solver.steady import steady_state_from_p, steady_state_at_q


def test_sccm_conversion_has_atmospheric_pressure_factor():
    expected = 101325.0 * 1.0e-6 / 60.0
    assert SCCM_TO_PA_M3_S == pytest.approx(expected, rel=1e-15)
    assert SCCM_TO_PA_M3_S == pytest.approx(1.68875e-3, rel=1e-9)


def test_flux_coefficient_matches_hertz_knudsen_for_o2():
    params = synthetic_case()
    kappa = params.flux_coefficient_m2_s_pa
    # O2 at 300 K: ~2.689e22 molecules m^-2 s^-1 Pa^-1
    assert kappa == pytest.approx(2.6892e22, rel=2e-3)
    m = params.reactive_gas_molar_mass_kg_mol / 6.02214076e23
    expected = 1.0 / math.sqrt(2.0 * math.pi * m * KB * params.gas_temperature_K)
    assert kappa == pytest.approx(expected, rel=1e-14)


def test_ion_flux_uses_electron_charge_and_secondary_electron_correction():
    base = synthetic_case()
    params = base.with_updates(secondary_electron_yield=0.25)
    expected = params.ion_current_density_A_m2 / (ELECTRON_CHARGE * 1.25)
    assert params.ion_flux_m2_s == pytest.approx(expected, rel=1e-14)
    assert base.ion_flux_m2_s == pytest.approx(base.ion_current_density_A_m2 / ELECTRON_CHARGE, rel=1e-14)


def test_derived_flux_definitions():
    params = synthetic_case()
    p, theta_t, theta_s = 0.012, 0.35, 0.62
    out = derived_outputs(params, p, theta_t, theta_s)
    phi = params.ion_flux_m2_s
    r_area = params.target_area_m2 / params.collector_area_m2
    expected_rel = (1.0 - theta_t) + (params.yield_compound / params.yield_metal) * theta_t
    assert float(out["relative_deposition_flux"]) == pytest.approx(expected_rel, rel=1e-14)
    assert 0.0 < float(out["relative_deposition_flux"]) <= 1.0
    assert float(out["collector_metal_deposition_flux_m2_s"]) == pytest.approx(
        r_area * phi * params.yield_metal * (1.0 - theta_t), rel=1e-14
    )
    assert float(out["collector_compound_deposition_flux_m2_s"]) == pytest.approx(
        r_area * phi * params.yield_compound * theta_t, rel=1e-14
    )
    total = float(out["collector_total_metal_deposition_flux_m2_s"])
    assert total == pytest.approx(
        float(out["collector_metal_deposition_flux_m2_s"]) + float(out["collector_compound_deposition_flux_m2_s"]),
        rel=1e-14,
    )
    assert float(out["target_chemisorption_molecules_s"]) >= 0.0
    assert float(out["film_compound_fraction_proxy"]) == pytest.approx(
        float(out["collector_compound_deposition_flux_m2_s"]) / total, rel=1e-14
    )


def test_target_steady_coverage_limits_and_scaling():
    params = synthetic_case()
    low = float(theta_target_steady_at_pressure(params, 1e-9))
    high = float(theta_target_steady_at_pressure(params, 1e3))
    assert 0.0 <= low < 1e-6
    assert 1.0 - 1e-4 < high <= 1.0
    mid = float(theta_target_steady_at_pressure(params, 0.006))
    assert 0.0 < mid < 1.0
    # Only the ratio Y_c / alpha_t enters target steady coverage.
    scaled = params.with_updates(alpha_target=params.alpha_target * 1.5, yield_compound=params.yield_compound * 1.5)
    p_test = np.geomspace(1e-5, 0.1, 25)
    assert np.allclose(
        theta_target_steady_at_pressure(params, p_test),
        theta_target_steady_at_pressure(scaled, p_test),
        rtol=1e-14,
        atol=0.0,
    )


def test_rhs_and_steady_state_balance():
    params = literature_case()
    q = 5.0
    state = steady_state_at_q(params, q, branch="low_p")
    y = np.array([state.p_Pa, state.theta_target, state.theta_collector])
    rhs = berg_rhs(0.0, y, params, state.q_sccm)
    assert np.max(np.abs(rhs)) < 1e-7
    out = derived_outputs(params, *y)
    inlet = state.q_sccm * SCCM_TO_PA_M3_S / (KB * params.gas_temperature_K)
    sink = (
        float(out["pump_molecules_s"])
        + float(out["target_chemisorption_molecules_s"])
        + float(out["collector_chemisorption_molecules_s"])
    )
    assert abs(inlet - sink) / inlet < 1e-12


def test_analytic_jacobian_matches_finite_differences():
    params = synthetic_case()
    y = np.array([0.02, 0.42, 0.67])
    q = 1.7
    jac = berg_jacobian(0.0, y, params, q)
    fd = np.zeros((3, 3))
    for j in range(3):
        h = 1e-6 * max(abs(y[j]), 1.0) if j > 0 else 1e-7
        yp = y.copy()
        ym = y.copy()
        yp[j] += h
        ym[j] -= h
        fd[:, j] = (berg_rhs(0.0, yp, params, q) - berg_rhs(0.0, ym, params, q)) / (2.0 * h)
    assert np.allclose(jac, fd, rtol=2e-5, atol=1e-10)


def test_steady_state_closed_form_satisfies_target_and_collector_balances():
    params = synthetic_case()
    for p in [1e-4, 0.006, 0.05, 0.4]:
        state = steady_state_from_p(params, p)
        gamma = params.flux_coefficient_m2_s_pa * p
        phi = params.ion_flux_m2_s
        r_area = params.target_area_m2 / params.collector_area_m2
        z = params.stoichiometry_z
        target_residual = (2.0 / z) * params.alpha_target * gamma * (1.0 - state.theta_target) - phi * params.yield_compound * state.theta_target
        collector_residual = (
            (2.0 / z) * params.alpha_collector * gamma * (1.0 - state.theta_collector)
            - r_area * phi * params.yield_metal * (1.0 - state.theta_target) * state.theta_collector
            + r_area * phi * params.yield_compound * state.theta_target * (1.0 - state.theta_collector)
        )
        assert abs(target_residual) < 1e-10 * max(1.0, phi * params.yield_compound)
        assert abs(collector_residual) < 1e-10 * max(1.0, r_area * phi * params.yield_metal)
        assert 0.0 <= state.theta_target <= 1.0
        assert 0.0 <= state.theta_collector <= 1.0


def test_dynamic_solution_stays_in_physical_bounds_and_conserves_molecules():
    params = synthetic_case()
    protocol = constant_protocol("step_budget", 3.2, initial_q_sccm=0.5, duration_s=12.0, n_points=61, initial_branch="low_p")
    sim = simulate_protocol(params, protocol, compute_budget=True, rtol=1e-9, atol=(1e-11, 1e-12, 1e-12))
    assert sim.success
    assert sim.p_Pa.min() >= -1e-12
    assert sim.theta_target.min() >= -1e-10
    assert sim.theta_target.max() <= 1.0 + 1e-10
    assert sim.theta_collector.min() >= -1e-10
    assert sim.theta_collector.max() <= 1.0 + 1e-10
    for key in (
        "target_metal_sputter_flux_m2_s",
        "target_compound_sputter_flux_m2_s",
        "collector_metal_deposition_flux_m2_s",
        "collector_compound_deposition_flux_m2_s",
        "relative_deposition_flux",
    ):
        assert float(np.min(sim.derived[key])) >= -1e-10
    assert sim.budget is not None
    closure = float(np.max(sim.budget["relative_closure_error"]))
    assert closure < 1e-10
    # Physical bound on the compound coverage is preserved by the ODE flow.
    assert sim.theta_target[0] < 0.2
    assert sim.theta_target[-1] > 0.9


def test_mode_classification_thresholds():
    assert classify_mode(0.0) == "metal"
    assert classify_mode(0.1) == "metal"
    assert classify_mode(0.5) == "transition"
    assert classify_mode(0.9) == "compound"
    assert list(classify_mode([0.05, 0.4, 0.95])) == ["metal", "transition", "compound"]


@pytest.mark.parametrize(
    "updates",
    [
        {"alpha_target": 0.0},
        {"alpha_collector": 1.2},
        {"pumping_speed_m3_s": 0.0},
        {"yield_metal": 0.0},
        {"gas_temperature_K": -1.0},
    ],
)
def test_parameter_validation_rejects_unphysical_values(updates):
    with pytest.raises(ValueError):
        synthetic_case().with_updates(**updates)


def test_parameter_serialization_roundtrip_and_unknown_key():
    base = literature_case()
    restored = BergParameters.from_dict(base.to_dict())
    assert restored == base
    with pytest.raises(ValueError):
        BergParameters.from_dict({"not_a_parameter": 1.0})
