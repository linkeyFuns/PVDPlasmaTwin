"""Tests for the Phase 3 two-zone HiPIMS IRM core and periodic waveform."""

from __future__ import annotations


import numpy as np
import pytest

from pvdplasmatwin.data import (
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
)
from pvdplasmatwin.discharge.irm import (
    HipimsIrmModel,
    HipimsWaveform,
    IrmParameters,
    build_trapezoidal_pulse_waveform,
)


@pytest.fixture(scope="module")
def ar_rates():
    return load_bundled_synthetic_dataset()


@pytest.fixture(scope="module")
def metal_rates():
    return load_bundled_synthetic_metal_dataset()


@pytest.fixture(scope="module")
def al_target():
    return get_bundled_synthetic_target("Al")


def _waveform(**overrides):
    params = dict(
        period_s=1.0e-3,
        pulse_duration_s=1.0e-4,
        rise_s=1.0e-5,
        fall_s=1.0e-5,
        current_delay_s=1.0e-5,
        on_voltage_V=-600.0,
        on_current_A=10.0,
    )
    params.update(overrides)
    return build_trapezoidal_pulse_waveform(**params)


def _params(**overrides):
    base = dict(
        volume_ir_m3=0.001,
        volume_bulk_m3=0.009,
        target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05,
    )
    base.update(overrides)
    return IrmParameters(**base)


def test_waveform_builder_periodicity_and_shape():
    wf = _waveform()
    assert wf.period_s == 1.0e-3
    assert wf.voltage_V[0] == 0.0 and wf.voltage_V[-1] == 0.0
    assert wf.current_A[0] == 0.0 and wf.current_A[-1] == 0.0
    assert wf.voltage_V.min() == pytest.approx(-600.0)
    assert wf.current_A.max() == pytest.approx(10.0)
    assert wf.sample(0.0) == (pytest.approx(0.0), pytest.approx(0.0))
    assert wf.sample(5.0e-6) == (pytest.approx(-300.0), pytest.approx(0.0))
    assert wf.sample(15.0e-6) == (pytest.approx(-600.0), pytest.approx(5.0))
    assert wf.sample(50.0e-6) == (pytest.approx(-600.0), pytest.approx(10.0))
    assert wf.sample(95.0e-6) == (pytest.approx(-300.0), pytest.approx(5.0))
    assert wf.sample(500.0e-6) == (pytest.approx(0.0), pytest.approx(0.0))
    for t in (0.0, 5.0e-6, 50.0e-6, 95.0e-6):
        base = wf.sample(t)
        for shifted in (wf.sample(t + wf.period_s), wf.sample(t - wf.period_s)):
            assert shifted[0] == pytest.approx(base[0], abs=1e-9)
            assert shifted[1] == pytest.approx(base[1], abs=1e-9)
    sampled_v, sampled_i = wf.sampled(np.array([0.0, 50.0e-6, 1.0e-3]))
    np.testing.assert_allclose(sampled_v, [0.0, -600.0, 0.0], atol=1e-9)
    np.testing.assert_allclose(sampled_i, [0.0, 10.0, 0.0], atol=1e-9)
    meta = wf.to_dict()
    assert meta["peak_electrical_power_W"] == pytest.approx(6000.0)
    assert 0.0 < meta["on_time_fraction_current"] < 0.15
    assert meta["time_averaged_electrical_power_W"] > 0.0


def test_waveform_delay_within_voltage_pulse_and_validation():
    wf = _waveform(current_delay_s=2.0e-5)
    # Current onset delays to 20 us and its pulse duration shortens to 80 us
    # so it still ends with the voltage pulse at 100 us.
    assert wf.sample(25.0e-6) == (pytest.approx(-600.0), pytest.approx(5.0))
    assert wf.sample(90.0e-6) == (pytest.approx(-600.0), pytest.approx(10.0))
    assert wf.sample(95.0e-6) == (pytest.approx(-300.0), pytest.approx(5.0))
    with pytest.raises(ValueError):
        _waveform(period_s=0.0)
    with pytest.raises(ValueError):
        _waveform(pulse_duration_s=2.0e-3)
    with pytest.raises(ValueError):
        _waveform(rise_s=6.0e-5, fall_s=6.0e-5)
    with pytest.raises(ValueError):
        _waveform(current_delay_s=9.0e-5, rise_s=1.0e-5, fall_s=1.0e-5)
    with pytest.raises(ValueError):
        _waveform(current_delay_s=-1.0e-6)
    with pytest.raises(ValueError):
        _waveform(on_voltage_V=0.0)
    with pytest.raises(ValueError):
        _waveform(on_current_A=0.0)
    with pytest.raises(ValueError):
        _waveform(n_uniform=5)
    with pytest.raises(ValueError):
        _waveform(rise_s=float("nan"))
    # Constant periodic two-sample waveform is valid.
    const = HipimsWaveform(
        time_s=np.array([0.0, 1.0e-3]),
        voltage_V=np.array([-100.0, -100.0]),
        current_A=np.array([1.0, 1.0]),
    )
    assert const.sample(2.5e-4) == (pytest.approx(-100.0), pytest.approx(1.0))


def test_waveform_dataclass_rejects_bad_arrays():
    t = np.array([0.0, 5.0e-4, 1.0e-3])
    with pytest.raises(ValueError):
        HipimsWaveform(t, np.array([0.0, -1.0]), np.array([0.0, 0.0, 0.0]))
    with pytest.raises(ValueError):
        HipimsWaveform(t, np.array([-1.0, -1.0, 0.0]), np.array([0.0, 1.0, 0.0]))
    with pytest.raises(ValueError):
        HipimsWaveform(t, np.array([0.0, -1.0, 0.0]), np.array([0.0, -1.0, 0.0]))
    with pytest.raises(ValueError):
        HipimsWaveform(np.array([1.0e-5, 1.0e-3]), np.array([0.0, 0.0]), np.array([0.0, 0.0]))
    with pytest.raises(ValueError):
        HipimsWaveform(np.array([0.0, 5.0e-4, 5.0e-4]), np.array([0.0, 0.0, 0.0]), np.array([0.0, 0.0, 0.0]))
    with pytest.raises(ValueError):
        HipimsWaveform(np.array([0.0, 1.0e-3]), np.array([np.nan, np.nan]), np.array([0.0, 0.0]))
    with pytest.raises(ValueError):
        HipimsWaveform(np.array([0.0, 1.0e-3]), np.array([0.0, 0.0]), np.array([0.0, 0.0])).sample(np.nan)


def test_parameters_validation():
    p = _params()
    assert p.volume_total_m3 == pytest.approx(0.01)
    assert p.reservoir_density_m3 == pytest.approx(0.5 / (1.380649e-23 * 300.0))
    for name, bad in (
        ("volume_ir_m3", 0.0),
        ("volume_bulk_m3", -0.1),
        ("target_area_m2", 0.0),
        ("effective_wall_loss_area_bulk_m2", 0.0),
        ("effective_wall_loss_area_ir_m2", -1.0),
        ("gas_pressure_Pa", 0.0),
        ("gas_temperature_K", 0.0),
        ("gas_exchange_frequency_per_s", -1.0),
        ("metal_loss_frequency_per_s", 0.0),
        ("ir_bulk_exchange_frequency_per_s", 0.0),
        ("electron_energy_exchange_frequency_per_s", 0.0),
        ("rarefaction_coupling", -1.0),
        ("see_heating_efficiency", 1.1),
        ("other_heating_efficiency", -0.1),
        ("other_heating_ir_fraction", 2.0),
        ("self_sputter_yield_ratio", 0.0),
        ("plasma_potential_V", -1.0),
        ("edge_to_center_ratio", 0.0),
        ("wall_kinetic_energy_factor", -0.5),
        ("wall_sheath_energy_eV", -1.0),
        ("ionization_process_id", " "),
        ("eedf_n_points", 100),
        ("rate_table_points", 10),
        ("rate_table_te_max_eV", 0.01),
    ):
        with pytest.raises(ValueError):
            _params(**{name: bad})


def test_electrical_terms_identities_and_phase2_reduction(ar_rates, metal_rates, al_target):
    model = HipimsIrmModel(ar_rates, metal_rates, al_target, _params(), _waveform())
    e = model.electrical_terms(-600.0, 10.0)
    gamma = 0.1 * 600.0 / 300.0
    assert e["ion_impact_energy_eV"] == pytest.approx(600.0)
    assert e["secondary_electron_yield"] == pytest.approx(gamma)
    assert e["sputter_yield_ar"] == pytest.approx(0.6 * 575.0 / 275.0)
    assert e["target_ion_flux_m2_s"] == pytest.approx(10.0 / (1.602176634e-19 * 0.005 * (1.0 + gamma)))
    assert e["target_ion_loss_per_volume_ir_m3_s"] == pytest.approx(
        (0.005 / 0.001) * e["target_ion_flux_m2_s"]
    )
    assert e["electrical_power_W"] == pytest.approx(6000.0)
    assert e["ion_target_power_W"] == pytest.approx(5000.0)
    assert e["see_sheath_power_W"] == pytest.approx(1000.0)
    assert e["plasma_potential_power_W"] == pytest.approx(0.0)
    assert e["see_heating_power_W"] == pytest.approx(700.0)
    assert e["other_heating_power_W"] == pytest.approx(500.0)
    assert e["absorbed_heating_power_W"] == pytest.approx(1200.0)
    assert e["heating_ir_power_W"] == pytest.approx(950.0)
    assert e["heating_bulk_power_W"] == pytest.approx(250.0)
    assert e["see_heating_fraction_of_absorbed"] == pytest.approx(700.0 / 1200.0)
    assert e["absorbed_heating_power_W"] <= e["electrical_power_W"]
    assert (
        e["ion_target_power_W"] + e["see_sheath_power_W"]
        - e["plasma_potential_power_W"]
    ) == pytest.approx(e["electrical_power_W"])
    assert (e["see_heating_power_W"] + e["other_heating_power_W"]) == pytest.approx(
        e["absorbed_heating_power_W"]
    )
    assert (e["heating_ir_power_W"] + e["heating_bulk_power_W"]) == pytest.approx(
        e["absorbed_heating_power_W"]
    )

    params_vp = _params(plasma_potential_V=20.0)
    model_vp = HipimsIrmModel(ar_rates, metal_rates, al_target, params_vp, _waveform())
    e = model_vp.electrical_terms(-600.0, 10.0)
    gamma_vp = 0.1 * 620.0 / 300.0
    assert e["ion_impact_energy_eV"] == pytest.approx(620.0)
    assert e["secondary_electron_yield"] == pytest.approx(gamma_vp)
    assert e["plasma_potential_power_W"] == pytest.approx(200.0)
    assert e["ion_target_power_W"] == pytest.approx(6200.0 / (1.0 + gamma_vp))
    assert e["see_sheath_power_W"] == pytest.approx(6200.0 * gamma_vp / (1.0 + gamma_vp))
    assert (
        e["ion_target_power_W"] + e["see_sheath_power_W"]
        - e["plasma_potential_power_W"]
    ) == pytest.approx(6000.0)
    see_ext = 6000.0 * gamma_vp / (1.0 + gamma_vp)
    assert e["see_sheath_external_power_W"] == pytest.approx(see_ext)
    assert e["ion_target_external_power_W"] + e["see_sheath_external_power_W"] == pytest.approx(6000.0)
    assert e["see_heating_power_W"] == pytest.approx(0.7 * see_ext)
    assert e["other_heating_power_W"] == pytest.approx(0.1 * (6000.0 - see_ext))
    assert e["absorbed_heating_power_W"] <= e["electrical_power_W"]
    # Internal plasma-potential exchange amounts cannot be used as an external heating source.
    assert e["plasma_potential_ion_power_W"] + e["plasma_potential_see_power_W"] == pytest.approx(e["plasma_potential_power_W"])

    # Equal SEE/other efficiencies with zero plasma potential reduce exactly to Phase 2 eta*|V|I.
    model_reduced = HipimsIrmModel(
        ar_rates,
        metal_rates,
        al_target,
        _params(see_heating_efficiency=0.8, other_heating_efficiency=0.8),
        _waveform(),
    )
    e_red = model_reduced.electrical_terms(-600.0, 10.0)
    assert e_red["absorbed_heating_power_W"] == pytest.approx(0.8 * 6000.0)

    off = model.electrical_terms(0.0, 0.0)
    assert off["electrical_power_W"] == 0.0 and off["absorbed_heating_power_W"] == 0.0
    assert off["see_heating_fraction_of_absorbed"] == 0.0
    with pytest.raises(ValueError):
        model.electrical_terms(-600.0, -1.0)
    with pytest.raises(ValueError):
        model.electrical_terms(float("nan"), 1.0)
    with pytest.raises(ValueError, match="negative target voltage"):
        model_vp.electrical_terms(10.0, 1.0)
    assert model_vp.electrical_terms(-10.0, 1.0)["ion_impact_energy_eV"] == pytest.approx(30.0)


def test_model_construction_and_state_validation(ar_rates, metal_rates, al_target):
    wf = _waveform()
    with pytest.raises(TypeError):
        HipimsIrmModel("ar", metal_rates, al_target, _params(), wf)
    with pytest.raises(TypeError):
        HipimsIrmModel(ar_rates, metal_rates, "Al", _params(), wf)
    with pytest.raises(TypeError):
        HipimsIrmModel(ar_rates, metal_rates, al_target, _params(), "waveform")
    with pytest.raises(ValueError):
        HipimsIrmModel(ar_rates, ar_rates, al_target, _params(), wf)
    with pytest.raises(ValueError):
        HipimsIrmModel(
            ar_rates,
            metal_rates,
            al_target,
            _params(ionization_process_id="missing"),
            wf,
        )
    # Positive active target voltage is rejected under the signed ground-referenced convention.
    with pytest.raises(ValueError, match="on_voltage_V"):
        _waveform(on_voltage_V=5.0, on_current_A=1.0)
    model = HipimsIrmModel(ar_rates, metal_rates, al_target, _params(), wf)
    assert model.state_size == 10
    assert model.state_names[0] == "ir_ground_ar_density_m3"
    assert model.state_names[-1] == "bulk_electron_energy_density_J_m3"
    assert model.zone_ids == ("IR", "bulk")
    assert model.rates_validity_electron_temperature_eV == (1.0, 5.0)
    assert model.rate_coefficients(3.0)["ar_ionization"] > 0.0
    assert model.rate_coefficients(0.01) == {
        "ar_elastic": 0.0,
        "ar_ionization": 0.0,
        "ar_excitation": 0.0,
        "metal_ionization": 0.0,
    }
    with pytest.raises(ValueError):
        model.rate_coefficients(0.0)
    y = model.initial_state_guess(electron_density_m3=1.0e17, electron_temperature_eV=2.0)
    assert y.shape == (10,)
    with pytest.raises(ValueError):
        model.initial_state_guess(electron_density_m3=0.0)
    with pytest.raises(ValueError):
        model.initial_state_guess(metal_ion_fraction=1.0)
    with pytest.raises(ValueError):
        model.rhs(0.0, y[:-1])
    with pytest.raises(ValueError):
        model.rhs(0.0, np.full(10, np.nan))
    bad = y.copy()
    bad[0] = 0.0
    with pytest.raises(ValueError):
        model.rhs(0.0, bad)
    bad = y.copy()
    bad[5] = 0.0
    with pytest.raises(ValueError):
        model.rhs(0.0, bad)
    bad = y.copy()
    bad[1] = 0.0
    bad[3] = 0.0
    with pytest.raises(ValueError):
        model.rhs(0.0, bad)
    with pytest.raises(ValueError):
        model.rhs(0.0, np.array([np.nan, *y[1:]]))


def test_core_rhs_fluxes_self_sputtering_and_exchange_conservation(ar_rates, metal_rates, al_target):
    params = _params()
    model = HipimsIrmModel(ar_rates, metal_rates, al_target, params, _waveform())
    y = np.array(
        [
            1.0e20, 5.0e18, 2.0e18, 5.0e18, 1.0e19 * 1.602176634e-19 * 2.0 * 1.5,
            1.0e20, 2.0e18, 1.0e18, 1.0e18, 3.0e18 * 1.602176634e-19 * 2.5 * 1.5,
        ],
        dtype=float,
    )
    model.rhs(0.0, y)
    rhs, terms = model.rhs_and_balance(50.0e-6, y)
    assert rhs.shape == (10,) and np.all(np.isfinite(rhs))
    assert terms["te_ir"] == pytest.approx(2.0)
    assert terms["te_bulk"] == pytest.approx(2.5)
    assert terms["f_m_ir"] == pytest.approx(0.5)
    # Phase 12: target species loss/sputter/SEE composition uses Bohm particle
    # flux fractions n_i*u_b, not the simple 0.5/0.5 density fractions.
    flux_m = terms["target_metal_ion_flux_fraction"]
    assert flux_m != pytest.approx(0.5)
    y_ar = al_target.sputter_yield(600.0)
    y_expected = (1.0 - flux_m) * y_ar + flux_m * params.self_sputter_yield_ratio * y_ar
    assert terms["sputter_yield_effective"] == pytest.approx(y_expected)
    assert terms["self_sputter_fraction"] == pytest.approx(
        (flux_m * params.self_sputter_yield_ratio) / (1.0 - flux_m + flux_m * params.self_sputter_yield_ratio)
    )
    assert terms["self_sputter_source"] == pytest.approx(
        terms["target_ion_loss_per_volume_ir"] * flux_m * params.self_sputter_yield_ratio * y_ar
    )
    assert terms["s_m"] == pytest.approx(terms["target_ion_loss_per_volume_ir"] * y_expected)
    # Volume-weighted transport and rarefaction conservation.
    v_ir, v_b = params.volume_ir_m3, params.volume_bulk_m3

    def weighted_balance(ir_value: float, bulk_value: float) -> float:
        left = v_ir * ir_value
        right = v_b * bulk_value
        return abs(left + right) / max(abs(left), abs(right), 1.0)

    assert weighted_balance(terms["ex_g_ir"], terms["ex_g_b"]) < 1.0e-10
    assert weighted_balance(terms["ex_iA_ir"], terms["ex_iA_b"]) < 1.0e-10
    assert weighted_balance(terms["ex_m_ir"], terms["ex_m_b"]) < 1.0e-10
    assert weighted_balance(terms["ex_iM_ir"], terms["ex_iM_b"]) < 1.0e-10
    assert weighted_balance(-terms["rarefy_ar_ir"], terms["rarefy_ar_bulk_gain_density"]) < 1.0e-10
    assert weighted_balance(-terms["p_ex_ir"], terms["p_ex_b"]) < 1.0e-10
    # Pointwise diagnostics close globally.
    diag = model.diagnostics(50.0e-6, y)
    assert diag.metal_ion_fraction_ir == pytest.approx(0.5)
    assert diag.within_rates_validity is True
    assert abs(diag.electron_particle_balance_residual_global_s) / max(
        terms["electron_source_global"], terms["electron_loss_global"], 1.0
    ) < 1.0e-12
    assert abs(diag.argon_nuclei_balance_residual_global_s) / max(
        abs(terms["argon_exchange_global"]), 1.0
    ) < 1.0e-12
    assert abs(diag.metal_nuclei_balance_residual_global_s) / max(
        terms["metal_source_global"], terms["metal_loss_global"], 1.0
    ) < 1.0e-12
    assert abs(diag.electron_energy_balance_residual_global_W) / max(
        terms["energy_in_global"], terms["energy_loss_global"], 1.0
    ) < 1.0e-12
    assert diag.rarefaction_frequency_per_s > 0.0
    assert diag.self_sputter_source_ir_m3_s > 0.0
    frame_dict = diag.to_dict()
    assert "rate_coefficients_ir_m3_s" in frame_dict


def test_rate_table_accuracy_against_direct_integration(ar_rates, metal_rates, al_target):
    model = HipimsIrmModel(ar_rates, metal_rates, al_target, _params(), _waveform())
    for te in (1.0, 2.0, 3.0, 5.0):
        fast = model.rate_coefficients(te)
        direct = model._rates_direct(te)
        for name in ("ar_elastic", "ar_ionization", "ar_excitation", "metal_ionization"):
            assert direct[name] > 0.0
            rel = abs(fast[name] - direct[name]) / direct[name]
            assert rel < 1.5e-3, f"{name} at Te={te}: rel={rel}"
    # Above the table range the model falls back to direct Maxwellian integration.
    above = model.rate_coefficients(20.0)
    direct_above = model._rates_direct(20.0)
    for name in ("ar_ionization", "metal_ionization"):
        assert above[name] == pytest.approx(direct_above[name], rel=1e-12)
