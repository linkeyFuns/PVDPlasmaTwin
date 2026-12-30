"""Tests for the Phase 1 W2 pure-Ar 0D global model core."""

from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.optimize import least_squares

from pvdplasmatwin.constants import (
    ARGON_MOLAR_MASS_KG_MOL,
    AVOGADRO_PER_MOL,
    ELECTRON_MASS_KG,
    ELEMENTARY_CHARGE_C,
    KB_J_PER_K,
)
from pvdplasmatwin.data import RateDataset, RateProcess, load_bundled_synthetic_dataset
from pvdplasmatwin.discharge import ArGlobalModel, ArGlobalParameters


def make_bundled_model(**overrides) -> ArGlobalModel:
    payload = dict(
        volume_m3=0.01,
        effective_wall_loss_area_m2=0.05,
        absorbed_power_W=200.0,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=10.0,
    )
    payload.update(overrides)
    return ArGlobalModel(load_bundled_synthetic_dataset(), ArGlobalParameters(**payload))


def _process(process_id: str, kind: str, threshold: float, loss: float, rule: str, sigma0: float) -> RateProcess:
    if threshold > 0.0:
        energy = np.concatenate([[0.0], np.linspace(threshold, 200.0, 801)])
        sigma = np.where(energy >= threshold, sigma0, 0.0)
    else:
        energy = np.linspace(0.0, 200.0, 801)
        sigma = np.full_like(energy, sigma0)
    return RateProcess(
        process_id=process_id,
        kind=kind,
        reaction="synthetic test process",
        threshold_eV=threshold,
        energy_loss_eV=loss,
        energy_loss_rule=rule,
        energy_eV=energy,
        cross_section_m2=sigma,
        interpolation="linear",
    )


def make_test_rate_dataset() -> RateDataset:
    processes = {
        "test_elastic": _process("test_elastic", "elastic_momentum_transfer", 0.0, 0.0, "elastic_mass_ratio", 1.0e-19),
        "test_ion": _process("test_ion", "ionization", 15.76, 15.76, "constant", 3.0e-20),
        "test_exc": _process("test_exc", "excitation_lumped", 11.55, 11.55, "constant", 1.2e-20),
        "test_step": _process("test_step", "stepwise_ionization", 4.21, 4.21, "constant", 2.0e-20),
    }
    return RateDataset(
        dataset_id="unit_test_constant_sections",
        description="Synthetic constant step cross sections for W2 tests",
        origin="synthetic",
        redistributable=True,
        license={"name": "synthetic-internal"},
        species_ids=("Ar", "Ar+"),
        processes=processes,
        validity={"electron_temperature_eV": [1.0, 5.0]},
    )


def make_lumped_model(**overrides) -> ArGlobalModel:
    payload = dict(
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
    )
    payload.update(overrides)
    return ArGlobalModel(make_test_rate_dataset(), ArGlobalParameters(**payload))


def w_for(n_e: float, te_eV: float) -> float:
    return 1.5 * n_e * ELEMENTARY_CHARGE_C * te_eV


def solve_steady(model: ArGlobalModel, guess: np.ndarray, span: float = 1.5):
    """Test-only bounded log-state root finder (production solver belongs to W3)."""
    r0 = model.rhs(0.0, guess)
    floor = np.array([1.0e14] * (guess.size - 1) + [1.0])
    scale = np.maximum(np.abs(r0), floor)

    def objective(z: np.ndarray) -> np.ndarray:
        return model.rhs(0.0, np.exp(z)) / scale

    z0 = np.log(guess)
    result = least_squares(
        objective,
        z0,
        bounds=(z0 - span, z0 + span),
        method="trf",
        x_scale="jac",
        ftol=1.0e-13,
        xtol=1.0e-13,
        gtol=1.0e-13,
        max_nfev=300,
    )
    assert result.success
    return np.exp(result.x), result


# ---------------------------------------------------------------------------
# Parameters, validation and state quantities
# ---------------------------------------------------------------------------


def test_parameter_validation_and_derived_properties():
    params = ArGlobalParameters(0.01, 0.05, 200.0, 0.5, 300.0, 10.0)
    assert params.reservoir_density_m3 == pytest.approx(0.5 / (KB_J_PER_K * 300.0), rel=1e-14)
    assert params.neutral_mass_kg == pytest.approx(ARGON_MOLAR_MASS_KG_MOL / AVOGADRO_PER_MOL, rel=1e-15)
    assert params.wall_kinetic_energy_factor == 2.0
    assert params.edge_to_center_ratio == 1.0
    with pytest.raises(ValueError, match="include_excited_pool"):
        ArGlobalParameters(0.01, 0.05, 200.0, 0.5, 300.0, 10.0, include_excited_pool=True)
    with pytest.raises(ValueError, match="requires include_excited_pool"):
        ArGlobalParameters(0.01, 0.05, 200.0, 0.5, 300.0, 10.0, star_quench_frequency_per_s=100.0)
    with pytest.raises(ValueError, match="requires include_excited_pool"):
        ArGlobalParameters(
            0.01, 0.05, 200.0, 0.5, 300.0, 10.0, stepwise_ionization_process_id="step"
        )
    with pytest.raises(ValueError, match="edge_to_center_ratio"):
        ArGlobalParameters(0.01, 0.05, 200.0, 0.5, 300.0, 10.0, edge_to_center_ratio=1.2)
    with pytest.raises(ValueError, match="eedf_n_points"):
        ArGlobalParameters(0.01, 0.05, 200.0, 0.5, 300.0, 10.0, eedf_n_points=50)
    with pytest.raises(ValueError, match="rate_derivative_rel_step"):
        ArGlobalParameters(0.01, 0.05, 200.0, 0.5, 300.0, 10.0, rate_derivative_rel_step=0.5)
    for bad in (
        dict(volume_m3=0.0),
        dict(effective_wall_loss_area_m2=-1.0),
        dict(absorbed_power_W=-1.0),
        dict(gas_pressure_Pa=0.0),
        dict(gas_temperature_K=0.0),
        dict(gas_exchange_frequency_per_s=-1.0),
        dict(wall_kinetic_energy_factor=-1.0),
        dict(wall_sheath_energy_eV=-1.0),
        dict(neutral_molar_mass_kg_mol=0.0),
    ):
        base = dict(
            volume_m3=0.01,
            effective_wall_loss_area_m2=0.05,
            absorbed_power_W=200.0,
            gas_pressure_Pa=0.5,
            gas_temperature_K=300.0,
            gas_exchange_frequency_per_s=10.0,
        )
        base.update(bad)
        with pytest.raises(ValueError):
            ArGlobalParameters(**base)


def test_model_validates_process_ids_kinds_and_state_names():
    rates = load_bundled_synthetic_dataset()
    params = ArGlobalParameters(0.01, 0.05, 200.0, 0.5, 300.0, 10.0)
    model = ArGlobalModel(rates, params)
    assert model.state_size == 3
    assert model.energy_index == 2
    assert model.state_names == (
        "electron_density_m3",
        "ground_ar_density_m3",
        "electron_energy_density_J_m3",
    )
    assert model.include_excited_pool is False
    assert model.rates_validity_electron_temperature_eV == (1.0, 5.0)

    lumped = make_lumped_model()
    assert lumped.state_size == 4 and lumped.energy_index == 3
    assert lumped.state_names[2] == "excited_ar_density_m3"

    with pytest.raises(ValueError, match="lacks process"):
        ArGlobalModel(rates, params.__class__(**{**params.__dict__, "elastic_process_id": "missing"}))
    with pytest.raises(ValueError, match="expected kind"):
        # point ionization_process_id at the elastic process
        ArGlobalModel(
            rates,
            ArGlobalParameters(0.01, 0.05, 200.0, 0.5, 300.0, 10.0, ionization_process_id="ar_elastic_momentum_transfer"),
        )
    with pytest.raises(TypeError):
        ArGlobalModel("not a dataset", params)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        ArGlobalModel(rates, {"volume_m3": 0.01})  # type: ignore[arg-type]


def test_model_with_pool_but_no_stepwise_process_is_allowed():
    rates = make_test_rate_dataset()
    params = ArGlobalParameters(
        0.01,
        0.05,
        200.0,
        0.5,
        300.0,
        10.0,
        include_excited_pool=True,
        star_quench_frequency_per_s=1.0e6,
        elastic_process_id="test_elastic",
        ionization_process_id="test_ion",
        excitation_process_id="test_exc",
    )
    model = ArGlobalModel(rates, params)
    n = 1.0e16
    state = [n, params.reservoir_density_m3, 1.0e13, w_for(n, 3.0)]
    diag = model.diagnostics(state)
    assert diag.rate_coefficients_m3_s["stepwise"] == 0.0
    assert diag.stepwise_inelastic_power_W_m3 == 0.0
    assert diag.excited_ar_density_m3 == pytest.approx(1.0e13)


def test_state_quantities_and_invalid_states():
    model = make_bundled_model()
    n = 1.0e16
    n_g = model.params.reservoir_density_m3
    state = np.array([n, n_g, w_for(n, 3.0)])
    q = model.state_quantities(state)
    assert q["electron_temperature_eV"] == pytest.approx(3.0, rel=1e-14)
    assert q["mean_electron_energy_eV"] == pytest.approx(4.5, rel=1e-14)
    assert q["total_argon_density_m3"] == pytest.approx(n + n_g, rel=1e-15)
    assert model.electron_temperature_from_density(n, w_for(n, 3.0)) == pytest.approx(3.0)

    for bad in (
        [n, n_g],
        [n, n_g, w_for(n, 3.0), 0.0],
        [n, n_g, float("nan")],
        [0.0, n_g, 1.0e-2],
        [n, 0.0, 1.0e-2],
        [n, n_g, 0.0],
        [n, n_g, -1.0],
        np.array([[n, n_g, 1.0e-2]]),
    ):
        with pytest.raises(ValueError):
            model.rhs(0.0, bad)
    lumped = make_lumped_model()
    with pytest.raises(ValueError, match="excited Ar density"):
        lumped.rhs(0.0, [n, n_g, -1.0, w_for(n, 3.0)])
    with pytest.raises(ValueError, match="finite"):
        lumped.rhs(0.0, [n, n_g, 1.0e13, float("inf")])


def test_rate_coefficients_are_consistent_and_validate_temperature():
    model = make_bundled_model()
    rates = model.rate_coefficients(3.0)
    assert set(rates) == {"elastic", "ionization", "excitation", "stepwise"}
    assert rates["stepwise"] == 0.0
    assert rates["elastic"] > 0.0 and rates["ionization"] > 0.0 and rates["excitation"] > 0.0
    assert model.rate_coefficients(4.0)["ionization"] > rates["ionization"]
    for bad in (0.0, -1.0, float("nan")):
        with pytest.raises(ValueError):
            model.rate_coefficients(bad)


# ---------------------------------------------------------------------------
# Pointwise balances, wall closure and conservation diagnostics
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("pool", [False, True])
def test_pointwise_conservation_identities_and_diagnostics(pool):
    model = make_lumped_model() if pool else make_bundled_model()
    n = 2.0e16
    n_g = 1.1e20
    w = w_for(n, 3.2)
    state = [n, n_g, 2.0e14, w] if pool else [n, n_g, w]
    diag = model.diagnostics(state)
    rhs = model.rhs(0.0, state)
    assert diag.electron_temperature_eV == pytest.approx(3.2, rel=1e-13)
    assert diag.mean_electron_energy_eV == pytest.approx(4.8, rel=1e-13)
    assert diag.within_rates_validity is True
    assert diag.rates_validity_electron_temperature_eV == (1.0, 5.0)

    # Particle, argon-nuclei and electron-energy closure residuals.
    electron_scale = max(diag.electron_particle_source_m3_s, diag.electron_wall_loss_m3_s, 1.0)
    argon_terms = max(
        abs(diag.ground_refill_m3_s),
        diag.ground_ionization_loss_m3_s,
        diag.ground_excitation_loss_m3_s,
        abs(diag.star_quench_return_m3_s),
        1.0,
    )
    energy_scale = max(diag.absorbed_power_density_W_m3, diag.total_loss_power_W_m3, 1.0)
    assert abs(diag.electron_particle_residual_m3_s) < 1.0e-12 * electron_scale
    assert abs(diag.argon_balance_residual_m3_s) < 1.0e-12 * argon_terms
    assert abs(diag.electron_energy_residual_W_m3) < 1.0e-12 * energy_scale
    assert diag.electron_particle_rhs_m3_s == pytest.approx(rhs[0], rel=1e-14)
    assert diag.electron_energy_rhs_W_m3 == pytest.approx(rhs[model.energy_index], rel=1e-14)

    # Energy budget identity: P_abs/V = total loss + d w/dt.
    assert diag.absorbed_power_density_W_m3 == pytest.approx(200.0 / 0.01, rel=1e-15)
    assert diag.total_loss_power_W_m3 == pytest.approx(
        diag.inelastic_ground_power_W_m3
        + diag.stepwise_inelastic_power_W_m3
        + diag.elastic_power_W_m3
        + diag.wall_power_W_m3,
        rel=1e-14,
    )
    assert diag.absorbed_power_density_W_m3 == pytest.approx(
        diag.total_loss_power_W_m3 + diag.electron_energy_rhs_W_m3, rel=1e-13, abs=1e-8
    )
    assert diag.stepwise_inelastic_power_W_m3 > 0.0 if pool else diag.stepwise_inelastic_power_W_m3 == 0.0

    # Diagnostics dictionary is JSON-friendly scalar data.
    payload = diag.to_dict()
    assert payload["electron_temperature_eV"] == pytest.approx(3.2)
    assert isinstance(payload["rate_coefficients_m3_s"], dict)
    assert payload["rates_validity_electron_temperature_eV"] == [1.0, 5.0]


def test_wall_loss_closure_uses_bohm_speed_and_explicit_area():
    params = ArGlobalParameters(
        0.02,
        0.08,
        100.0,
        0.4,
        350.0,
        5.0,
        edge_to_center_ratio=0.6,
        wall_kinetic_energy_factor=2.5,
        wall_sheath_energy_eV=12.0,
    )
    model = ArGlobalModel(load_bundled_synthetic_dataset(), params)
    n = 1.0e16
    n_g = params.reservoir_density_m3
    te = 3.0
    diag = model.diagnostics([n, n_g, w_for(n, te)])
    mass = params.neutral_mass_kg
    u_b = math.sqrt(ELEMENTARY_CHARGE_C * te / mass)
    nu_wall = 0.6 * 0.08 / 0.02 * u_b
    assert diag.bohm_speed_m_s == pytest.approx(u_b, rel=1e-14)
    assert diag.wall_loss_frequency_per_s == pytest.approx(nu_wall, rel=1e-14)
    assert diag.wall_energy_per_electron_eV == pytest.approx(2.5 * te + 12.0, rel=1e-14)
    assert diag.electron_wall_loss_m3_s == pytest.approx(nu_wall * n, rel=1e-14)
    assert diag.wall_power_W_m3 == pytest.approx(nu_wall * n * ELEMENTARY_CHARGE_C * (2.5 * te + 12.0), rel=1e-14)


def test_zero_gas_exchange_conserves_total_argon_and_zero_power_decays_energy():
    model = make_bundled_model(gas_exchange_frequency_per_s=0.0, absorbed_power_W=0.0)
    n = 1.0e16
    n_g = model.params.reservoir_density_m3
    state = [n, n_g, w_for(n, 3.0)]
    diag = model.diagnostics(state)
    assert diag.absorbed_power_density_W_m3 == 0.0
    assert diag.argon_external_rhs_m3_s == 0.0
    assert diag.argon_total_rhs_m3_s == pytest.approx(0.0, abs=1e-6)
    assert diag.argon_balance_residual_m3_s == pytest.approx(0.0, abs=1e-6)
    # Without absorbed power the electron energy density can only decrease (strictly, since losses are positive).
    assert diag.electron_energy_rhs_W_m3 < 0.0
    assert diag.total_loss_power_W_m3 > 0.0
    assert diag.electron_energy_rhs_W_m3 == pytest.approx(-diag.total_loss_power_W_m3, rel=1e-15)
    # The instantaneous particle derivative may still be positive at this hot initial
    # state, but without absorbed power the electron energy density strictly decays.
    assert diag.electron_energy_rhs_W_m3 < 0.0


def test_diagnostics_flag_rates_validity_domain():
    model = make_bundled_model()
    n = 1.0e16
    n_g = model.params.reservoir_density_m3
    diag_low = model.diagnostics([n, n_g, w_for(n, 0.5)])
    assert diag_low.within_rates_validity is False
    diag_high = model.diagnostics([n, n_g, w_for(n, 6.0)])
    assert diag_high.within_rates_validity is False
    assert diag_low.electron_temperature_eV == pytest.approx(0.5)


# ---------------------------------------------------------------------------
# Jacobian and analytical / steady-state checks
# ---------------------------------------------------------------------------


def _fd_jacobian(model: ArGlobalModel, y: np.ndarray, rel_step: float = 1.0e-6) -> np.ndarray:
    jac = np.zeros((y.size, y.size), dtype=float)
    for j in range(y.size):
        h = rel_step * abs(y[j])
        yp, ym = y.copy(), y.copy()
        yp[j] += h
        ym[j] -= h
        jac[:, j] = (model.rhs(0.0, yp) - model.rhs(0.0, ym)) / (2.0 * h)
    return jac


@pytest.mark.parametrize("pool", [False, True])
def test_jacobian_matches_central_finite_differences(pool):
    model = make_lumped_model() if pool else make_bundled_model()
    n = 1.5e16
    n_g = 1.1e20
    w = w_for(n, 3.0)
    state = np.array([n, n_g, 2.0e14, w] if pool else [n, n_g, w])
    jac = model.jacobian(0.0, state)
    jac_fd = _fd_jacobian(model, state)
    row_scale = np.maximum(np.abs(jac_fd), 1.0e-6 * np.max(np.abs(jac_fd), axis=1, keepdims=True))
    max_rel_error = float(np.max(np.abs(jac - jac_fd) / row_scale))
    assert jac.shape == (state.size, state.size)
    assert max_rel_error < 5.0e-4
    # Jacobian matches at a different time because the model is autonomous.
    assert np.allclose(model.jacobian(123.0, state), jac, rtol=0, atol=0)


def test_reduced_model_steady_root_satisfies_analytic_balances():
    model = make_bundled_model()
    n_res = model.params.reservoir_density_m3
    guess = np.array([2.27e17, n_res, w_for(2.27e17, 2.75)])
    state, _ = solve_steady(model, guess, span=1.5)
    rhs = model.rhs(0.0, state)
    diag = model.diagnostics(state)
    q = model.state_quantities(state)

    # Root residual is at floating-point round-off level relative to balance terms.
    source_scale = max(diag.electron_particle_source_m3_s, diag.electron_wall_loss_m3_s, 1.0)
    energy_scale = max(diag.absorbed_power_density_W_m3, diag.total_loss_power_W_m3, 1.0)
    assert abs(rhs[0]) < 1.0e-9 * source_scale
    assert abs(rhs[1]) < 1.0e-9 * max(abs(diag.ground_refill_m3_s), diag.ground_ionization_loss_m3_s, 1.0)
    assert abs(rhs[2]) < 1.0e-9 * energy_scale

    # Analytic reduced-model steady-state conditions.
    k_iz = diag.rate_coefficients_m3_s["ionization"]
    assert k_iz * q["ground_ar_density_m3"] == pytest.approx(diag.wall_loss_frequency_per_s, rel=1e-9)
    assert diag.electron_particle_source_m3_s == pytest.approx(diag.electron_wall_loss_m3_s, rel=1e-9)
    assert diag.absorbed_power_density_W_m3 == pytest.approx(diag.total_loss_power_W_m3, rel=1e-9)
    # At steady state ionization is balanced by wall loss, so the small ground-Ar
    # depletion is balanced by a correspondingly small reservoir exchange term.
    assert abs(diag.ground_refill_m3_s) < 1.0e-9 * diag.ground_ionization_loss_m3_s
    assert q["ground_ar_density_m3"] == pytest.approx(n_res, rel=1e-9)
    assert diag.within_rates_validity is True
    assert 1.0 < q["electron_temperature_eV"] < 5.0
    assert state[0] > 0.0 and state[1] > 0.0 and state[2] > 0.0


def test_lumped_pool_model_steady_root_and_stepwise_channel():
    model = make_lumped_model()
    n_res = model.params.reservoir_density_m3
    guess = np.array([2.326e17, n_res, 6.44e15, w_for(2.326e17, 1.986)])
    state, _ = solve_steady(model, guess, span=1.5)
    rhs = model.rhs(0.0, state)
    diag = model.diagnostics(state)
    q = model.state_quantities(state)

    particle_scale = max(diag.electron_particle_source_m3_s, diag.electron_wall_loss_m3_s, 1.0)
    argon_scale = max(
        abs(diag.ground_refill_m3_s),
        diag.ground_ionization_loss_m3_s,
        diag.ground_excitation_loss_m3_s,
        diag.star_quench_return_m3_s,
        1.0,
    )
    energy_scale = max(diag.absorbed_power_density_W_m3, diag.total_loss_power_W_m3, 1.0)
    assert abs(rhs[0]) < 1.0e-9 * particle_scale
    assert abs(rhs[1]) < 1.0e-9 * argon_scale
    assert abs(rhs[2]) < 1.0e-9 * argon_scale
    assert abs(rhs[3]) < 1.0e-9 * energy_scale

    assert diag.absorbed_power_density_W_m3 == pytest.approx(diag.total_loss_power_W_m3, rel=1e-8)
    assert diag.ground_excitation_loss_m3_s == pytest.approx(
        diag.star_quench_return_m3_s + diag.stepwise_inelastic_power_W_m3 / (ELEMENTARY_CHARGE_C * 4.21),
        rel=1e-6,
    )
    assert diag.stepwise_inelastic_power_W_m3 > 0.0
    assert diag.excited_ar_density_m3 > 0.0
    assert diag.within_rates_validity is True
    assert 1.0 < q["electron_temperature_eV"] < 5.0
    assert q["excited_ar_density_m3"] < q["electron_density_m3"]


def test_wall_and_reservoir_limits_are_internal_consistent():
    # High gas exchange drives ground argon toward the reservoir; at zero power, energy strictly decays.
    params_high = ArGlobalParameters(
        0.01, 0.05, 0.0, 0.5, 300.0, 1.0e8  # huge exchange frequency
    )
    model = ArGlobalModel(load_bundled_synthetic_dataset(), params_high)
    n = 1.0e15
    n_res = params_high.reservoir_density_m3
    diag = model.diagnostics([n, n_res, w_for(n, 3.0)])
    assert diag.ground_refill_m3_s == 0.0
    assert diag.electron_energy_rhs_W_m3 < 0.0
    # Ground balance at n_g = n_res has zero refill, so the total argon derivative
    # vanishes identically (ionization and wall recombination cancel internally).
    assert diag.argon_external_rhs_m3_s == 0.0
    assert diag.argon_total_rhs_m3_s == pytest.approx(0.0, abs=1.0e-3)
    # Neutral mass and Bohm speed use explicit SI constants.
    expected_u_b = math.sqrt(ELEMENTARY_CHARGE_C * 3.0 / (params_high.neutral_mass_kg))
    assert diag.bohm_speed_m_s == pytest.approx(expected_u_b, rel=1e-14)
    assert ELECTRON_MASS_KG > 0.0  # constant re-export sanity
