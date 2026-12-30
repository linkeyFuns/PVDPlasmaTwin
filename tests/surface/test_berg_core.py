"""Tests for the migrated Berg reactive-sputtering surface core."""

from __future__ import annotations

import math

import numpy as np
import pytest

from pvdplasmatwin.surface import (
    noise_sigma,
    CASE_INFO,
    BergParameters,
    DEFAULT_NOISE,
    al_n2_synthetic_case,
    berg_jacobian,
    berg_rhs,
    classify_mode,
    constant_protocol,
    derived_outputs,
    extended_berg_jacobian,
    extended_berg_rhs,
    get_case,
    legacy_literature_o2_case,
    legacy_synthetic_o2_case,
    reactive_budget_from_extended,
    simulate_protocol,
    surface_feedback_descriptors,
    theta_target_steady_at_pressure,
)
from pvdplasmatwin.surface.parameters import (
    ELECTRON_CHARGE,
    KB,
    NITROGEN_MOLAR_MASS_KG_MOL,
    OXYGEN_MOLAR_MASS_KG_MOL,
    SCCM_TO_PA_M3_S,
)


def test_units_cases_and_flux_coefficients():
    assert SCCM_TO_PA_M3_S == pytest.approx(101325.0 * 1.0e-6 / 60.0, rel=1e-15)
    assert SCCM_TO_PA_M3_S == pytest.approx(1.68875e-3, rel=1e-9)
    n2 = al_n2_synthetic_case()
    o2 = legacy_synthetic_o2_case()
    lit = legacy_literature_o2_case()
    assert n2.stoichiometry_z == 1.0
    assert n2.reactive_gas_molar_mass_kg_mol == pytest.approx(NITROGEN_MOLAR_MASS_KG_MOL)
    assert n2.molecules_per_compound_site == pytest.approx(0.5)
    assert o2.stoichiometry_z == 2.0 and o2.molecules_per_compound_site == pytest.approx(1.0)
    assert o2.reactive_gas_molar_mass_kg_mol == pytest.approx(OXYGEN_MOLAR_MASS_KG_MOL)
    assert lit.target_area_m2 == pytest.approx(150.0e-4)
    assert lit.ion_current_density_A_m2 == pytest.approx(0.5 / 150.0e-4)
    assert CASE_INFO["al_n2_synthetic"]["status"] == "synthetic"
    assert CASE_INFO["legacy_synthetic_o2"]["gas"] == "O2"
    with pytest.raises(KeyError):
        get_case("unknown")
    m = o2.reactive_gas_mass_kg
    expected_kappa = 1.0 / math.sqrt(2.0 * math.pi * m * KB * o2.gas_temperature_K)
    assert o2.flux_coefficient_m2_s_pa == pytest.approx(expected_kappa, rel=1e-14)
    assert o2.flux_coefficient_m2_s_pa == pytest.approx(2.6892e22, rel=2e-3)
    corrected = o2.with_updates(secondary_electron_yield=0.25)
    assert corrected.ion_flux_m2_s == pytest.approx(corrected.ion_current_density_A_m2 / (ELECTRON_CHARGE * 1.25))
    assert o2.ion_flux_m2_s == pytest.approx(o2.ion_current_density_A_m2 / ELECTRON_CHARGE)


def test_parameter_validation_and_serialization():
    base = al_n2_synthetic_case()
    restored = BergParameters.from_dict(base.to_dict())
    assert restored == base
    with pytest.raises(ValueError):
        BergParameters.from_dict({"not_a_parameter": 1.0})
    for name, bad in (
        ("pumping_speed_m3_s", 0.0),
        ("chamber_volume_m3", -1.0),
        ("target_area_m2", 0.0),
        ("collector_area_m2", 0.0),
        ("ion_current_density_A_m2", 0.0),
        ("gas_temperature_K", 0.0),
        ("reactive_gas_molar_mass_kg_mol", 0.0),
        ("stoichiometry_z", 0.0),
        ("alpha_target", 0.0),
        ("alpha_target", 1.2),
        ("alpha_collector", 0.0),
        ("alpha_collector", 1.1),
        ("yield_metal", 0.0),
        ("yield_compound", -0.1),
        ("site_density_target_m2", 0.0),
        ("site_density_collector_m2", 0.0),
        ("secondary_electron_yield", -0.1),
        ("surface_rarefaction_factor", 0.0),
        ("gas_temperature_K", float("nan")),
    ):
        with pytest.raises(ValueError):
            BergParameters(**{**base.to_dict(), name: bad})
    rare = base.with_updates(surface_rarefaction_factor=0.5)
    assert rare.effective_flux_coefficient_m2_s_pa == pytest.approx(0.5 * rare.flux_coefficient_m2_s_pa)


def test_derived_outputs_feedback_and_n2_accounting():
    params = al_n2_synthetic_case()
    p, tt, ts = 0.02, 0.35, 0.62
    out = derived_outputs(params, p, tt, ts)
    phi = params.ion_flux_m2_s
    r_area = params.target_area_m2 / params.collector_area_m2
    expected_rel = (1.0 - tt) + (params.yield_compound / params.yield_metal) * tt
    assert float(out["relative_deposition_flux"]) == pytest.approx(expected_rel, rel=1e-14)
    assert float(out["target_effective_metal_yield_factor"]) == pytest.approx(expected_rel, rel=1e-14)
    assert float(out["collector_metal_deposition_flux_m2_s"]) == pytest.approx(
        r_area * phi * params.yield_metal * (1.0 - tt), rel=1e-14
    )
    assert float(out["collector_compound_deposition_flux_m2_s"]) == pytest.approx(
        r_area * phi * params.yield_compound * tt, rel=1e-14
    )
    total = float(out["collector_total_metal_deposition_flux_m2_s"])
    assert total == pytest.approx(
        float(out["collector_metal_deposition_flux_m2_s"])
        + float(out["collector_compound_deposition_flux_m2_s"]),
        rel=1e-14,
    )
    assert float(out["film_compound_fraction_proxy"]) == pytest.approx(
        float(out["collector_compound_deposition_flux_m2_s"]) / total, rel=1e-14
    )
    expected_release = 0.5 * params.yield_compound * phi * tt * params.target_area_m2
    assert float(out["target_reactive_release_equiv_molecules_s"]) == pytest.approx(expected_release, rel=1e-14)
    fb = surface_feedback_descriptors(params, p, tt, ts, compound_to_metal_see_ratio=0.7)
    assert fb["metal_yield_factor"] == pytest.approx(expected_rel, rel=1e-14)
    assert fb["relative_deposition_flux"] == pytest.approx(expected_rel, rel=1e-14)
    assert fb["see_yield_factor"] == pytest.approx((1.0 - tt) + 0.7 * tt, rel=1e-14)
    assert fb["effective_metal_sputter_yield"] == pytest.approx(params.yield_metal * expected_rel)
    assert fb["reactive_partial_pressure_Pa"] == pytest.approx(p)
    with pytest.raises(ValueError):
        surface_feedback_descriptors(params, p, tt, ts, compound_to_metal_see_ratio=1.1)
    rare = params.with_updates(surface_rarefaction_factor=0.5)
    out_rare = derived_outputs(rare, p, tt, ts)
    assert float(out_rare["gamma_reactive_m2_s"]) == pytest.approx(0.5 * float(out["gamma_reactive_m2_s"]))
    assert float(out_rare["gamma_reactive_ideal_m2_s"]) == pytest.approx(float(out["gamma_reactive_ideal_m2_s"]))


def test_target_steady_coverage_limits_scaling_and_rarefaction():
    params = al_n2_synthetic_case()
    low = float(theta_target_steady_at_pressure(params, 1e-9))
    high = float(theta_target_steady_at_pressure(params, 1e3))
    assert 0.0 <= low < 1e-5
    assert 1.0 - 1e-4 < high <= 1.0
    scaled = params.with_updates(alpha_target=params.alpha_target * 1.5, yield_compound=params.yield_compound * 1.5)
    grid = np.geomspace(1e-5, 0.1, 25)
    np.testing.assert_allclose(
        theta_target_steady_at_pressure(params, grid),
        theta_target_steady_at_pressure(scaled, grid),
        rtol=1e-14,
        atol=0.0,
    )
    rare = params.with_updates(surface_rarefaction_factor=0.5)
    np.testing.assert_allclose(
        theta_target_steady_at_pressure(rare, grid),
        theta_target_steady_at_pressure(params, 0.5 * grid),
        rtol=1e-14,
        atol=0.0,
    )


def test_rhs_analytic_jacobian_and_extended_budget():
    params = al_n2_synthetic_case()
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
    ext = np.concatenate([y, np.zeros(3)])
    ext_jac = extended_berg_jacobian(0.0, ext, params, q)
    assert ext_jac.shape == (6, 6)
    fd_ext = np.zeros((6, 6))
    for j in range(6):
        h = 1e-6 * max(abs(ext[j]), 1.0) if j > 0 else 1e-7
        yp = ext.copy()
        ym = ext.copy()
        yp[j] += h
        ym[j] -= h
        fd_ext[:, j] = (extended_berg_rhs(0.0, yp, params, q) - extended_berg_rhs(0.0, ym, params, q)) / (2.0 * h)
    assert np.allclose(ext_jac, fd_ext, rtol=2e-5, atol=1e-10)
    protocol = constant_protocol("budget", 0.8, initial_q_sccm=0.5, duration_s=3.0, n_points=31)
    sim = simulate_protocol(params, protocol, compute_budget=True, rtol=1e-9)
    assert sim.success and sim.budget is not None
    assert np.max(sim.budget["relative_closure_error"]) < 1e-10
    assert sim.p_Pa.min() >= -1e-12
    assert -1e-10 <= sim.theta_target.min() and sim.theta_target.max() <= 1.0 + 1e-10
    assert -1e-10 <= sim.theta_collector.min() and sim.theta_collector.max() <= 1.0 + 1e-10
    for key in (
        "target_metal_sputter_flux_m2_s",
        "target_compound_sputter_flux_m2_s",
        "collector_metal_deposition_flux_m2_s",
        "collector_compound_deposition_flux_m2_s",
        "relative_deposition_flux",
    ):
        assert float(np.min(sim.derived[key])) >= -1e-12


def test_mode_classification_and_noise_sigma():
    assert classify_mode(0.0) == "metal"
    assert classify_mode(0.1) == "metal"
    assert classify_mode(0.5) == "transition"
    assert classify_mode(0.9) == "compound"
    assert list(classify_mode([0.05, 0.4, 0.95])) == ["metal", "transition", "compound"]
    sigma = noise_sigma("p_Pa", np.array([0.0, 0.01, 0.1]), DEFAULT_NOISE)
    np.testing.assert_allclose(
        sigma,
        [DEFAULT_NOISE["p_Pa"]["absolute"], np.hypot(0.02 * 0.01, 1e-5), np.hypot(0.02 * 0.1, 1e-5)],
        rtol=1e-14,
    )
