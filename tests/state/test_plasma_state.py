"""Tests for PlasmaState v0.1 invariants and shape conventions."""

from __future__ import annotations

import numpy as np
import pytest

from pvdplasmatwin.state import SCHEMA_VERSION, PlasmaState, Zone, maxwellian_eedf


def make_state(**overrides) -> PlasmaState:
    payload = dict(
        state_id="test-state",
        mode="A",
        time_s=[0.0],
        zones=[Zone("chamber", volume_m3=0.01)],
        species_densities_m3={"Ar": [[1.0e20]], "Ar+": [[1.0e16]]},
        electron_density_m3=[[1.0e16]],
        electron_temperature_eV=[[3.0]],
        gas_pressure_Pa=[[0.5]],
        gas_temperature_K=[[300.0]],
    )
    payload.update(overrides)
    return PlasmaState(**payload)


def test_scalar_and_1d_normalization_shapes():
    steady = make_state(
        species_densities_m3={"Ar": 1.0e20, "Ar+": 1.0e16},
        electron_density_m3=1.0e16,
        electron_temperature_eV=3.0,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
    )
    assert steady.electron_density_m3.shape == (1, 1)
    assert steady.species_densities_m3["Ar"].shape == (1, 1)
    assert steady.is_steady and steady.n_times == 1 and steady.n_zones == 1

    temperatures = np.array([2.0, 3.0, 4.0])
    ramp = make_state(
        time_s=[0.0, 1.0, 2.0],
        zones=[Zone("z1", 0.01), Zone("z2", 0.02)],
        species_densities_m3={"Ar": np.full((3, 2), 1.0e20), "Ar+": np.full((3, 2), 1.0e16)},
        electron_density_m3=np.full((3, 2), 1.0e16),
        electron_temperature_eV=np.column_stack([temperatures, temperatures]),
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
    )
    assert ramp.electron_temperature_eV.shape == (3, 2)
    assert ramp.electron_temperature_eV[:, 1].tolist() == [2.0, 3.0, 4.0]
    assert ramp.summary()["n_times"] == 3 and ramp.summary()["n_zones"] == 2
    assert ramp.summary()["time_s_range"] == [0.0, 2.0]

    single_zone_ramp = make_state(
        time_s=[0.0, 1.0, 2.0],
        electron_temperature_eV=[2.0, 3.0, 4.0],  # 1-D accepted when n_zones == 1
        species_densities_m3={"Ar": np.full(3, 1.0e20), "Ar+": np.full(3, 1.0e16)},
        electron_density_m3=np.full(3, 1.0e16),
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
    )
    assert single_zone_ramp.electron_temperature_eV.shape == (3, 1)


def test_species_are_canonicalised_and_electrons_are_separate():
    state = make_state(
        species_densities_m3={"Ar I": [[1.0e20]], "Ar II": [[1.0e16]], "Ar*": [[1.0e14]]},
    )
    assert set(state.species_ids) == {"Ar", "Ar+", "Ar*"}
    assert np.allclose(state.total_argon_density_m3(), [[1.0e20 + 1.0e16 + 1.0e14]])
    assert np.allclose(state.total_element_density_m3("Ar"), state.total_argon_density_m3())
    assert state.summary()["total_argon_density_m3_range"][1] == pytest.approx(1.0001e20)
    with pytest.raises(ValueError, match="element 'Al'"):
        state.total_element_density_m3("Al")
    with pytest.raises(ValueError, match="electron_density_m3"):
        make_state(species_densities_m3={"Ar": [[1.0e20]], "Ar+": [[1.0e16]], "e": [[1.0e16]]})
    with pytest.raises(ValueError, match="more than once"):
        make_state(species_densities_m3={"Ar": [[1.0e20]], "Ar I": [[1.0e20]], "Ar+": [[1.0e16]]})
    with pytest.raises(ValueError, match="unknown species"):
        make_state(species_densities_m3={"Xe": [[1.0e20]]})


@pytest.mark.parametrize(
    "overrides",
    [
        {"electron_density_m3": [[-1.0]]},
        {"electron_temperature_eV": [[0.0]]},
        {"electron_temperature_eV": [[-1.0]]},
        {"gas_pressure_Pa": [[0.0]]},
        {"gas_temperature_K": [[0.0]]},
        {"species_densities_m3": {"Ar": [[-1.0]], "Ar+": [[1.0e16]]}},
        {"time_s": [-1.0]},
        {"time_s": [0.0, 0.0, 1.0]},
        {"time_s": [1.0, 0.0]},
        {"electron_density_m3": [[np.nan]]},
        {"zones": [Zone("z", 0.01), Zone("z", 0.02)]},
        {"zones": []},
        {"mode": "D"},
        {"schema_version": "9.9.9"},
        {"state_id": "  "},
    ],
)
def test_invalid_state_values_are_rejected(overrides):
    with pytest.raises(ValueError):
        make_state(**overrides)


def test_shape_validation_errors():
    with pytest.raises(ValueError, match="broadcastable"):
        make_state(
            time_s=[0.0, 1.0, 2.0],
            zones=[Zone("z1", 0.01), Zone("z2", 0.02)],
            species_densities_m3={"Ar": np.full((3, 2), 1.0e20), "Ar+": np.full((3, 2), 1.0e16)},
            electron_density_m3=[1.0e16, 2.0e16, 3.0e16],
        )
    with pytest.raises(ValueError, match="shape"):
        make_state(electron_density_m3=[[1.0e16, 2.0e16]])
    with pytest.raises(ValueError, match="shape"):
        make_state(voltage_V=[[1.0], [2.0]])
    with pytest.raises(ValueError, match="shape"):
        make_state(uncertainty={"electron_density_m3": [[1.0, 2.0]]})
    with pytest.raises(ValueError, match="non-negative"):
        make_state(absorbed_power_W=[[-10.0]])
    with pytest.raises(ValueError, match="non-negative"):
        make_state(uncertainty={"electron_density_m3": [[-1.0]]})


def test_optional_fields_eedf_validation_and_validate_method():
    te = 3.1
    state = make_state(
        mean_electron_energy_eV=[[1.5 * te]],
        eedf=maxwellian_eedf(te),
        voltage_V=[[-300.0]],
        current_A=[[1.0]],
        absorbed_power_W=[[250.0]],
        uncertainty={"electron_temperature_eV": [[0.05]]},
    )
    state.validate()
    summary = state.summary()
    assert summary["has_eedf"] is True
    assert summary["eedf_source"] == "maxwellian"
    assert summary["schema_version"] == SCHEMA_VERSION
    assert summary["uncertainty_keys"] == ["electron_temperature_eV"]
    with pytest.raises(ValueError, match="EEDF"):
        make_state(eedf="not an eedf")
    with pytest.raises(ValueError, match="non-finite|finite"):
        make_state(current_A=[[np.inf]])


def test_zone_and_mode_validation():
    with pytest.raises(ValueError, match="volume_m3"):
        Zone("z", volume_m3=0.0)
    with pytest.raises(ValueError, match="target_area_m2"):
        Zone("z", volume_m3=0.01, target_area_m2=-1.0)
    with pytest.raises(ValueError, match="zone id"):
        Zone(" ", volume_m3=0.01)
    for mode, expected in (("a", "A"), ("b", "B"), ("C", "C"), ("unspecified", "unspecified")):
        state = make_state(mode=mode)
        assert state.mode == expected
