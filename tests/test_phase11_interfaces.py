"""Phase 11 tests: CLI/DeviceConfig wiring and credibility propagation to ArSpec."""

from __future__ import annotations

from pathlib import Path

import pytest

from pvdplasmatwin.cli import _hipims_model_from_args, build_parser
from pvdplasmatwin.interop import build_arspec_cr_request
from pvdplasmatwin.state import PlasmaState, Zone
from pvdplasmatwin.workflows import ConfigError, DeviceConfig, _device_irm_parameters

ROOT = Path(__file__).resolve().parents[1]


def test_cli_exposes_current_closure_and_power_deposition_flags():
    parser = build_parser()
    args = parser.parse_args(
        [
            "hipims-periodic",
            "--power-deposition-model",
            "two_channel",
            "--fast-secondary-recapture-fraction",
            "0.25",
            "--fast-secondary-bulk-fraction",
            "0.5",
            "--current-closure",
            "bohm_limited",
            "--other-efficiency",
            "0.4",
            "--max-periods",
            "1",
        ]
    )
    _, _, _, model = _hipims_model_from_args(args)
    params = model.params
    assert params.power_deposition_model == "two_channel"
    assert params.fast_secondary_recapture_fraction == pytest.approx(0.25)
    assert params.fast_secondary_bulk_fraction == pytest.approx(0.5)
    assert params.current_closure == "bohm_limited"
    defaults = parser.parse_args(["hipims-periodic"])
    _, _, _, default_model = _hipims_model_from_args(defaults)
    assert default_model.params.power_deposition_model == "simplified"
    assert default_model.params.current_closure == "imposed"


def test_device_config_new_fields_defaults_validation_and_mapping():
    default = DeviceConfig()
    assert default.power_deposition_model == "simplified"
    assert default.fast_secondary_recapture_fraction == 0.0
    assert default.fast_secondary_bulk_fraction == 0.0
    assert default.current_closure == "imposed"

    cfg = DeviceConfig(
        power_deposition_model="two_channel",
        fast_secondary_recapture_fraction=0.3,
        fast_secondary_bulk_fraction=0.7,
        current_closure="bohm_limited",
    )
    roundtrip = DeviceConfig.from_dict(cfg.to_dict())
    assert roundtrip == cfg
    mapped = _device_irm_parameters(cfg, {})
    assert mapped.power_deposition_model == "two_channel"
    assert mapped.fast_secondary_recapture_fraction == pytest.approx(0.3)
    assert mapped.fast_secondary_bulk_fraction == pytest.approx(0.7)
    assert mapped.current_closure == "bohm_limited"

    with pytest.raises(ConfigError):
        DeviceConfig(current_closure="invalid")
    with pytest.raises(ConfigError):
        DeviceConfig(power_deposition_model="invalid")
    with pytest.raises(ConfigError):
        DeviceConfig(power_deposition_model="simplified", fast_secondary_recapture_fraction=0.2)
    with pytest.raises(ConfigError):
        DeviceConfig(power_deposition_model="two_channel", fast_secondary_bulk_fraction=1.1)


def _state_with_credibility(cred: dict) -> PlasmaState:
    return PlasmaState(
        state_id="phase11-cred-state",
        mode="A",
        time_s=[0.0],
        zones=[Zone(id="chamber", volume_m3=0.01, target_area_m2=0.005, wall_loss_area_m2=0.05)],
        species_densities_m3={
            "Ar": [[1.0e20]],
            "Ar+": [[1.0e18]],
            "Cu": [[1.0e18]],
            "Cu+": [[5.0e18]],
        },
        electron_density_m3=[[6.0e18]],
        electron_temperature_eV=[[4.0]],
        mean_electron_energy_eV=[[6.0]],
        eedf=None,
        gas_pressure_Pa=[[0.5]],
        gas_temperature_K=[[300.0]],
        voltage_V=[[-575.0]],
        current_A=[[20.0]],
        absorbed_power_W=[[500.0]],
        applicability={
            "status": "model_scope",
            "model": "ar_metal_hipims_irm_0d_two_zone",
            "data_credibility": {"status": "model_scope"},
            "model_capability": {"model_id": "ar_metal_hipims_irm_0d_two_zone"},
            "physical_validation": {"status": "not_validated"},
            "uncertainty_status": "not_calibrated_no_measurement_uncertainty",
            "discharge_credibility": cred,
            "device_validation_eligible": False,
        },
        provenance={"model": "ar_metal_hipims_irm_0d_two_zone"},
    )


def test_arspec_request_propagates_discharge_credibility_flags_and_warnings():
    cred = {
        "status_flags": [
            "current_supply_limited",
            "outside_rates_validity_afterglow",
            "imposed_current_exceeds_bohm_supply_not_clipped",
        ],
        "physical_validity_status": "current_supply_limited",
        "current_maintained_full_waveform": False,
        "credible_for_main_current_phase_analysis": False,
        "credible_for_active_phase_analysis": False,
        "credible_for_full_period_analysis": False,
        "device_validation_eligible": False,
    }
    state = _state_with_credibility(cred)
    request = build_arspec_cr_request(state, request_id="phase11-cred")
    assert request["source_provenance"]["discharge_credibility"]["status_flags"] == cred["status_flags"]
    assert request["source_provenance"]["device_validation_eligible"] is False
    assert request["source_provenance"]["credible_for_full_period_analysis"] is False
    app = request["applicability"]
    assert app["status_flags"] == cred["status_flags"]
    assert app["physical_validity_status"] == "current_supply_limited"
    assert app["device_validation_eligible"] is False
    assert app["credible_for_full_period_analysis"] is False
    warnings = " | ".join(request["warnings"])
    assert "current_supply_limited" in warnings
    assert "imposed_current_exceeds_bohm_supply_not_clipped" in warnings
    assert "not marked credible for full-period analysis" in warnings

    main_cred = dict(cred)
    main_cred["status_flags"] = ["outside_rates_validity_afterglow"]
    main_cred["credible_for_main_current_phase_analysis"] = True
    main_cred["credible_for_active_phase_analysis"] = False
    main_cred["physical_validity_status"] = "transition_or_afterglow_rate_extrapolation"
    request_main = build_arspec_cr_request(_state_with_credibility(main_cred))
    warnings_main = " | ".join(request_main["warnings"])
    assert "not marked credible for full-period analysis" in warnings_main
    assert "not marked credible for main-current-phase analysis" not in warnings_main


def test_workbench_source_contains_phase11_wiring():
    source = (ROOT / "src" / "pvdplasmatwin" / "app" / "unified_workbench.py").read_text(encoding="utf-8")
    assert '["imposed", "bohm_limited"]' in source
    assert '["simplified", "two_channel"]' in source
    assert "fast_secondary_recapture_fraction" in source
    assert "current_maintained_during_main_current_phase" in source
    assert "physical_validity_status" in source
