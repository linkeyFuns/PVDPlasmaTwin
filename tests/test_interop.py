"""Tests for the versioned PlasmaState -> ArSpecTwin CR request file adapter."""

from __future__ import annotations

import copy
from pathlib import Path

import pytest

from pvdplasmatwin.interop import (
    ARSPEC_CR_REQUEST_SCHEMA,
    ARSPEC_CR_REQUEST_VERSION,
    ArspecAdapterError,
    build_arspec_cr_request,
    load_arspec_cr_request,
    validate_arspec_cr_request,
    write_arspec_cr_request,
)
from pvdplasmatwin.state import PlasmaState, Zone, maxwellian_eedf


def _steady_state() -> PlasmaState:
    return PlasmaState(
        state_id="interop-test-state",
        mode="A",
        time_s=[0.0],
        zones=[Zone(id="chamber", volume_m3=0.01, target_area_m2=0.005, wall_loss_area_m2=0.05)],
        species_densities_m3={
            "Ar": [[1.0e20]],
            "Ar+": [[1.0e16]],
            "Ar*": [[2.0e14]],
            "Al": [[3.0e15]],
            "Al+": [[1.0e15]],
        },
        electron_density_m3=[[1.1e16]],
        electron_temperature_eV=[[2.5]],
        mean_electron_energy_eV=[[3.75]],
        eedf=maxwellian_eedf(2.5, n_points=300),
        gas_pressure_Pa=[[0.5]],
        gas_temperature_K=[[300.0]],
        voltage_V=[[-350.0]],
        current_A=[[2.0]],
        absorbed_power_W=[[490.0]],
        uncertainty={
            "electron_density_m3": [[1.0e14]],
            "electron_temperature_eV": [[0.05]],
            "species/Ar+": [[2.0e14]],
        },
        applicability={
            "status": "synthetic_benchmark",
            "model": "ar_metal_0d_global_model",
            "data_credibility": {"status": "synthetic_benchmark"},
            "model_capability": {"model_id": "ar_metal_0d_global_model"},
            "physical_validation": {"status": "not_validated"},
            "uncertainty_status": "not_calibrated_no_measurement_uncertainty",
            "validated_domain": None,
        },
        provenance={"model": "ar_metal_0d_global_model"},
    )


def test_build_arspec_request_mapping_units_eedf_and_ar_star_policy(tmp_path):
    state = _steady_state()
    request = build_arspec_cr_request(state, request_id="req-test")
    assert request["schema"] == ARSPEC_CR_REQUEST_SCHEMA
    assert request["schema_version"] == ARSPEC_CR_REQUEST_VERSION
    assert request["request_id"] == "req-test"
    assert request["units"]["electron_temperature_eV"] == "eV"
    assert request["units"]["electron_density_m3"] == "m^-3"
    assert request["mapping"]["ar_star_is_spectroscopic_level"] is False
    assert request["mapping"]["ar_excited_level_populations_m3"] is None
    assert request["handling"]["n_records"] == 1
    record = request["records"][0]
    assert record["ar_ground_m3"] == pytest.approx(1.0e20)
    assert record["ar_ion_m3"] == pytest.approx(1.0e16)
    assert record["ar_star_effective_lumped_m3"] == pytest.approx(2.0e14)
    assert record["ar_star_effective_lumped"] is True
    assert record["ar_star_is_spectroscopic_level"] is False
    assert record["ar_excited_level_populations_m3"] is None
    assert record["total_ar_m3"] == pytest.approx(1.0e20 + 2.0e14 + 1.0e16, rel=1.0e-12)
    assert record["electron_temperature_eV"] == pytest.approx(2.5)
    assert record["electron_density_m3"] == pytest.approx(1.1e16)
    assert any("effective lumped" in warning.lower() for warning in request["warnings"])
    assert request["eedf"]["available"] is True
    assert len(request["eedf"]["energy_eV"]) == len(request["eedf"]["probability_per_eV"]) == 300
    assert request["spectral_forward"]["included"] is False
    assert request["spectral_forward"]["calibration"] is None
    assert record["uncertainty_1sigma"]["electron_temperature_eV"] == pytest.approx(0.05)
    assert record["uncertainty_1sigma"]["electron_density_m3"] == pytest.approx(1.0e14)
    assert record["uncertainty_1sigma"]["total_ar_m3"] is None
    path = tmp_path / "request.json"
    write_arspec_cr_request(request, path)
    loaded = load_arspec_cr_request(path)
    assert loaded["request_id"] == "req-test"
    assert loaded["records"] == request["records"]


def test_time_zone_resolved_state_emits_explicit_records_without_aggregation():
    state = PlasmaState(
        state_id="interop-time-zone",
        mode="B",
        time_s=[0.0, 1.0e-6],
        zones=[Zone(id="IR", volume_m3=0.001), Zone(id="bulk", volume_m3=0.009)],
        species_densities_m3={
            "Ar": [[1.0e20, 1.0e20], [1.01e20, 9.9e19]],
            "Ar+": [[1.0e16, 1.0e15], [1.1e16, 1.1e15]],
            "Al": [[2.0e15, 2.0e15], [2.1e15, 1.9e15]],
            "Al+": [[1.0e15, 1.0e14], [1.2e15, 1.1e14]],
        },
        electron_density_m3=[[1.1e16, 1.1e15], [1.22e16, 1.21e15]],
        electron_temperature_eV=[[2.5, 2.0], [2.6, 2.1]],
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
    )
    request = build_arspec_cr_request(state)
    assert len(request["records"]) == 4
    assert request["handling"]["time_resolved"] is True
    assert request["handling"]["multi_zone"] is True
    assert request["handling"]["time_zone_policy"] == "one_record_per_time_zone_no_silent_aggregation"
    pairs = {(r["time_s"], r["zone_id"]) for r in request["records"]}
    assert pairs == {(0.0, "IR"), (0.0, "bulk"), (1.0e-6, "IR"), (1.0e-6, "bulk")}
    assert request["eedf"]["available"] is False
    assert request["handling"]["eedf_policy"] == "not_available_choose_explicit_assumption"
    assert request["records"][0]["ar_star_effective_lumped_m3"] is None
    assert any("EEDF" in warning for warning in request["warnings"])


def test_interop_request_validation_rejects_tampering_and_missing_species():
    state = _steady_state()
    request = build_arspec_cr_request(state)
    bad = copy.deepcopy(request)
    bad["records"][0]["total_ar_m3"] = 1.0
    with pytest.raises(ArspecAdapterError, match="total_ar_m3"):
        validate_arspec_cr_request(bad)
    bad = copy.deepcopy(request)
    bad["records"][0]["ar_star_is_spectroscopic_level"] = True
    with pytest.raises(ArspecAdapterError, match="spectroscopic"):
        validate_arspec_cr_request(bad)
    bad = copy.deepcopy(request)
    bad["mapping"]["ar_excited_level_populations_m3"] = {"Ar(4s)": 1.0e14}
    with pytest.raises(ArspecAdapterError, match="excited-level"):
        validate_arspec_cr_request(bad)
    bad = copy.deepcopy(request)
    bad["spectral_forward"]["included"] = True
    with pytest.raises(ArspecAdapterError):
        validate_arspec_cr_request(bad)
    bad = copy.deepcopy(request)
    bad["schema_version"] = "9.9.9"
    with pytest.raises(ArspecAdapterError, match="schema_version"):
        validate_arspec_cr_request(bad)

    no_ion = PlasmaState(
        state_id="missing-ion",
        mode="A",
        time_s=[0.0],
        zones=[Zone(id="chamber", volume_m3=0.01)],
        species_densities_m3={"Ar": [[1.0e20]]},
        electron_density_m3=[[0.0]],
        electron_temperature_eV=[[2.0]],
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
    )
    with pytest.raises(ArspecAdapterError, match="Ar\\+"):
        build_arspec_cr_request(no_ion)


def test_sample_request_file_is_valid_and_matches_version(tmp_path):
    interop_dir = Path(__file__).resolve().parents[1] / "docs" / "interop"
    sample_v01 = interop_dir / "sample_arspec_cr_request_v0.1.json"
    if not sample_v01.is_file():
        pytest.skip("sample request not yet generated")
    payload = load_arspec_cr_request(sample_v01)
    assert payload["schema_version"] == "0.1.0"
    assert "request_content_sha256" not in payload
    assert "charge_ledger_m3" not in payload["records"][0]
    assert payload["spectral_forward"]["included"] is False
    assert payload["records"]
    sample_v02 = interop_dir / "sample_arspec_cr_request_v0.2.json"
    if not sample_v02.is_file():
        pytest.skip("v0.2 sample request not yet generated")
    payload_v02 = load_arspec_cr_request(sample_v02)
    assert payload_v02["schema_version"] == ARSPEC_CR_REQUEST_VERSION
    assert payload_v02["request_content_sha256"]
    assert payload_v02["records"][0]["charge_ledger_m3"]["includes_all_state_ions"] is True
    assert payload_v02["spectral_forward"]["included"] is False


def test_build_legacy_v01_request_shape_and_reject_unknown_version(tmp_path):
    state = _steady_state()
    request_v01 = build_arspec_cr_request(state, request_id="req-v01", schema_version="0.1.0")
    assert request_v01["schema_version"] == "0.1.0"
    assert "request_content_sha256" not in request_v01
    assert set(request_v01["mapping"].keys()) == {
        "ar_ground_m3",
        "ar_ion_m3",
        "total_ar_m3",
        "ar_star_effective_lumped_m3",
        "ar_star_is_spectroscopic_level",
        "ar_excited_level_populations_m3",
        "excluded_as_excited_levels",
    }
    assert "metal_cr_included" not in request_v01["handling"]
    assert "charge_ledger_m3" not in request_v01["records"][0]
    validate_arspec_cr_request(request_v01)
    path = tmp_path / "legacy_v01.json"
    write_arspec_cr_request(request_v01, path)
    loaded = load_arspec_cr_request(path)
    assert loaded["schema_version"] == "0.1.0"
    with pytest.raises(ArspecAdapterError, match="schema_version"):
        build_arspec_cr_request(state, schema_version="9.9.9")
