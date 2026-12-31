"""Tests for the Phase 2 Ar-metal 0D DCMS global model core."""

from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from pvdplasmatwin.data import (
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
)
from pvdplasmatwin.discharge import (
    ArMetalGlobalModel,
    ArMetalParameters,
    build_mode_b_model,
    dcms_electrical_operating_point,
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
    model, params, op = build_mode_b_model(
        ar_rates, metal_rates, get_bundled_synthetic_target("Al"), **BASE_KWARGS
    )
    return model, params, op


def test_dcms_mapping_identities_and_validation():
    target = get_bundled_synthetic_target("Al")
    op = dcms_electrical_operating_point(
        target,
        voltage_V=-350.0,
        current_A=2.0,
        target_area_m2=0.005,
        power_coupling_efficiency=0.7,
        plasma_potential_V=20.0,
    )
    assert op["ion_impact_energy_eV"] == pytest.approx(370.0)
    assert op["electrical_power_W"] == pytest.approx(700.0)
    assert op["absorbed_power_W"] == pytest.approx(490.0)
    gamma = target.secondary_electron_yield(370.0)
    assert op["secondary_electron_yield"] == pytest.approx(gamma)
    assert op["sputter_yield"] == pytest.approx(target.sputter_yield(370.0))
    assert op["target_ion_flux_m2_s"] == pytest.approx(
        2.0 / (1.602176634e-19 * 0.005 * (1.0 + gamma))
    )
    assert (
        op["target_ion_current_A"]
        * (1.0 + op["secondary_electron_yield"])
        == pytest.approx(2.0, rel=1.0e-14)
    )
    with pytest.raises(ValueError):
        dcms_electrical_operating_point(target, 0.0, 2.0, 0.005)
    with pytest.raises(ValueError):
        dcms_electrical_operating_point(target, -350.0, 0.0, 0.005)
    with pytest.raises(ValueError):
        dcms_electrical_operating_point(target, -350.0, 2.0, 0.005, power_coupling_efficiency=1.2)
    with pytest.raises(ValueError):
        dcms_electrical_operating_point(target, -350.0, 2.0, 0.005, plasma_potential_V=-1.0)
    with pytest.raises(TypeError):
        dcms_electrical_operating_point("Al", -350.0, 2.0, 0.005)
    # Plasma potential is ground-referenced: -10 V target with +20 V plasma gives 30 eV.
    assert dcms_electrical_operating_point(target, -10.0, 2.0, 0.005, plasma_potential_V=20.0)[
        "ion_impact_energy_eV"
    ] == pytest.approx(30.0)
    with pytest.raises(ValueError):
        dcms_electrical_operating_point(target, 350.0, 2.0, 0.005, plasma_potential_V=20.0)
    with pytest.raises(ValueError):
        dcms_electrical_operating_point(target, -350.0, 2.0, 0.005, power_coupling_efficiency=0.0)


def test_parameters_validation():
    good = dict(
        volume_m3=0.01,
        effective_wall_loss_area_m2=0.05,
        target_area_m2=0.005,
        absorbed_power_W=490.0,
        target_ion_flux_m2_s=2.2e21,
        ion_impact_energy_eV=350.0,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=50.0,
        metal_loss_frequency_per_s=200.0,
    )
    params = ArMetalParameters(**good)
    assert params.reservoir_density_m3 == pytest.approx(0.5 / (1.380649e-23 * 300.0))
    assert params.neutral_mass_kg == pytest.approx(0.039948 / 6.02214076e23)
    for name, bad in (
        ("volume_m3", 0.0),
        ("target_area_m2", -1.0),
        ("absorbed_power_W", 0.0),
        ("target_ion_flux_m2_s", 0.0),
        ("ion_impact_energy_eV", 0.0),
        ("metal_loss_frequency_per_s", 0.0),
        ("edge_to_center_ratio", 0.0),
        ("target_edge_to_center_ratio", 1.5),
        ("gas_exchange_frequency_per_s", -1.0),
        ("wall_sheath_energy_eV", -1.0),
        ("ionization_process_id", " "),
        ("eedf_n_points", 100),
        ("jacobian_rel_step", 0.0),
    ):
        with pytest.raises(ValueError):
            ArMetalParameters(**{**good, name: bad})


def test_model_structure_quasineutrality_and_closures(al_model):
    model, params, op = al_model
    assert isinstance(model, ArMetalGlobalModel)
    assert model.state_size == 5 and model.energy_index == 4
    assert model.state_names == (
        "ground_ar_density_m3",
        "ar_ion_density_m3",
        "metal_neutral_density_m3",
        "metal_ion_density_m3",
        "electron_energy_density_J_m3",
    )
    assert model.sputter_yield == pytest.approx(op["sputter_yield"])
    assert model.secondary_electron_yield == pytest.approx(op["secondary_electron_yield"])
    assert model.target_current_from_flux_A == pytest.approx(2.0)
    te = 2.5
    n_e = 8.0e17
    y = np.array([1.2e20, 0.9 * n_e, 4.0e17, 0.1 * n_e, 1.5 * n_e * 1.602176634e-19 * te])
    q = model.state_quantities(y)
    assert q["electron_density_m3"] == pytest.approx(n_e)
    assert q["electron_temperature_eV"] == pytest.approx(te)
    assert q["mean_electron_energy_eV"] == pytest.approx(1.5 * te)
    assert q["metal_ion_fraction"] == pytest.approx(0.1)
    rhs, terms = model.rhs_and_balance(0.0, y)
    assert rhs.shape == (5,)
    assert np.all(np.isfinite(rhs))
    assert terms["f_ground_ar"] + terms["f_ar_ion"] == pytest.approx(terms["refill"], rel=1e-13)
    # Electron particle balance is the sum of the two ion equations.
    assert terms["f_ar_ion"] + terms["f_metal_ion"] == pytest.approx(
        terms["electron_source"] - terms["electron_loss"], rel=1e-13, abs=1e-8
    )
    # Metal balance and sputter source identities.
    assert terms["f_metal_neutral"] + terms["f_metal_ion"] == pytest.approx(
        terms["target_sputtered_metal_source"] - terms["metal_total_loss"], rel=1e-13, abs=1e-8
    )
    assert terms["target_sputtered_metal_source"] == pytest.approx(
        terms["target_ion_loss_per_volume"] * model.sputter_yield
    )
    assert terms["target_ion_loss_per_volume"] == pytest.approx(
        params.target_area_m2 / params.volume_m3 * params.target_ion_flux_m2_s
    )
    # Energy balance is pointwise closed by construction.
    assert terms["f_electron_energy"] == pytest.approx(
        terms["p_abs_density"] - terms["total_loss"], rel=1e-14, abs=1e-8
    )
    assert terms["p_abs_density"] == pytest.approx(49000.0)
    assert terms["p_wall"] > 0.0 and terms["p_inelastic_ar"] > 0.0 and terms["p_inelastic_metal"] > 0.0
    assert terms["wall_loss_ar"] > 0.0 and terms["wall_loss_metal"] > 0.0
    d = model.diagnostics(y)
    assert d.n_e == pytest.approx(n_e)
    assert abs(d.electron_particle_balance_residual_m3_s) / max(
        d.electron_source_m3_s, d.electron_loss_m3_s, 1.0
    ) < 1.0e-12
    assert abs(d.argon_nuclei_balance_residual_m3_s) / max(
        abs(terms["refill"]), d.ionization_source_ar_m3_s, 1.0
    ) < 1.0e-12
    assert abs(d.metal_nuclei_balance_residual_m3_s) / max(
        d.target_sputtered_metal_source_m3_s, d.metal_total_loss_m3_s, 1.0
    ) < 1.0e-12
    assert abs(d.electron_energy_balance_residual_W_m3) / max(
        d.absorbed_power_density_W_m3, d.total_loss_W_m3, 1.0
    ) < 1.0e-12
    assert abs(d.target_ion_sputter_consistency_residual_m3_s) / max(
        d.target_sputtered_metal_source_m3_s, 1.0
    ) < 1.0e-12
    assert d.target_current_from_flux_A == pytest.approx(2.0)
    assert d.target_bohm_current_A > 0.0
    assert d.target_current_ratio_bohm_to_measured > 0.0
    assert set(d.rate_coefficients_m3_s) == {
        "ar_elastic",
        "ar_ionization",
        "ar_excitation",
        "metal_ionization",
    }


def test_state_validation_rejects_invalid_states(al_model):
    model, _, _ = al_model
    good = np.array([1.0e20, 1.0e17, 1.0e17, 1.0e16, 1.0])
    with pytest.raises(ValueError):
        model.rhs(0.0, good[:-1])
    with pytest.raises(ValueError):
        model.rhs(0.0, np.array([np.nan, *good[1:]]))
    with pytest.raises(ValueError):
        model.rhs(0.0, np.array([0.0, *good[1:]]))
    with pytest.raises(ValueError):
        model.rhs(0.0, np.array([good[0], 0.0, good[2], 0.0, good[4]]))
    with pytest.raises(ValueError):
        model.rhs(0.0, np.array([good[0], -1.0, good[2], 1.0e16, good[4]]))
    with pytest.raises(ValueError):
        model.rhs(0.0, np.array([good[0], good[1], -1.0, good[3], good[4]]))
    with pytest.raises(ValueError):
        model.rhs(0.0, np.array([good[0], good[1], good[2], good[3], 0.0]))


@pytest.mark.parametrize("element", ["Al", "Cu"])
def test_al_and_cu_steady_states_close_and_are_stable(ar_rates, metal_rates, element):
    kwargs = dict(BASE_KWARGS)
    if element == "Cu":
        kwargs.update(voltage_V=-400.0, current_A=3.0)
    model, params, op = build_mode_b_model(
        ar_rates, metal_rates, get_bundled_synthetic_target(element), **kwargs
    )
    steady = solve_steady_metal(model)
    assert steady.success and steady.stable
    assert steady.relative_residual < 1.0e-8
    assert steady.max_real_eigenvalue < 0.0
    d = steady.diagnostics
    assert d.within_rates_validity is True
    assert 1.0 <= steady.electron_temperature_eV <= 5.0
    assert steady.electron_density_m3 == pytest.approx(steady.state[1] + steady.state[3], rel=1.0e-14)
    assert steady.electron_density_m3 > 0.0
    assert steady.state[2] > 0.0 and steady.state[3] > 0.0
    assert 0.0 < d.metal_ion_fraction < 1.0
    assert d.metal_total_loss_m3_s == pytest.approx(d.target_sputtered_metal_source_m3_s, rel=1e-9)
    assert d.electron_loss_m3_s == pytest.approx(d.electron_source_m3_s, rel=1e-9)
    assert d.total_loss_W_m3 == pytest.approx(d.absorbed_power_density_W_m3, rel=1e-9)
    assert d.target_current_from_flux_A == pytest.approx(kwargs["current_A"], rel=1.0e-12)
    assert abs(d.electron_particle_balance_residual_m3_s) / max(d.electron_source_m3_s, 1.0) < 1.0e-12
    assert abs(d.argon_nuclei_balance_residual_m3_s) / max(d.ionization_source_ar_m3_s, 1.0) < 1.0e-12
    assert abs(d.metal_nuclei_balance_residual_m3_s) / max(d.target_sputtered_metal_source_m3_s, 1.0) < 1.0e-12
    assert abs(d.electron_energy_balance_residual_W_m3) / max(d.absorbed_power_density_W_m3, 1.0) < 1.0e-12
    jac = model.jacobian(0.0, steady.state)
    assert jac.shape == (5, 5) and np.all(np.isfinite(jac))
    assert np.linalg.eigvals(jac).real.max() == pytest.approx(steady.max_real_eigenvalue)
    rates = model.rate_coefficients(steady.electron_temperature_eV)
    assert rates["metal_ionization"] > 0.0 and rates["ar_ionization"] > 0.0


def test_model_rejects_wrong_datasets_and_process_kinds(ar_rates, metal_rates):
    target = get_bundled_synthetic_target("Al")
    params = ArMetalParameters(
        volume_m3=0.01,
        effective_wall_loss_area_m2=0.05,
        target_area_m2=0.005,
        absorbed_power_W=490.0,
        target_ion_flux_m2_s=2.2e21,
        ion_impact_energy_eV=350.0,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=50.0,
        metal_loss_frequency_per_s=200.0,
    )
    with pytest.raises(ValueError):
        ArMetalGlobalModel(ar_rates, ar_rates, target, params)
    with pytest.raises(ValueError):
        ArMetalGlobalModel(metal_rates, metal_rates, target, params)
    with pytest.raises(ValueError):
        ArMetalGlobalModel(
            ar_rates,
            metal_rates,
            target,
            replace(params, ionization_process_id="missing_process"),
        )
    with pytest.raises(ValueError):
        ArMetalGlobalModel(
            ar_rates,
            metal_rates,
            target,
            replace(params, excitation_process_id="ar_ionization"),
        )
    with pytest.raises(TypeError):
        ArMetalGlobalModel(ar_rates, metal_rates, "Al", params)
    with pytest.raises(TypeError):
        ArMetalGlobalModel(ar_rates, metal_rates, target, "params")
