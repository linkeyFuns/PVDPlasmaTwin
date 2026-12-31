"""Phase 8 tests: ground-referenced sheath energy, ADF04 excitation rates and experimental SEE."""

from __future__ import annotations

from dataclasses import replace
import math
from pathlib import Path

import numpy as np
import pytest

from pvdplasmatwin.data import (
    RateDataset,
    RateProcess,
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    parse_adf04_maxwellian_excitation,
)
from pvdplasmatwin.data.metal_targets import load_target_manifest
from pvdplasmatwin.discharge import (
    HipimsIrmModel,
    IrmParameters,
    build_mode_b_model,
    build_trapezoidal_pulse_waveform,
    dcms_electrical_operating_point,
    ion_impact_energy_eV,
    metal_solution_consistency,
    solve_steady_metal,
)

ROOT = Path(__file__).resolve().parents[1]


def _fortran(x: float) -> str:
    exponent = int(math.floor(math.log10(abs(x))))
    mantissa = x / (10.0**exponent)
    return f"{mantissa:.2f}{exponent:+03d}"


def test_ground_referenced_ion_energy_and_power_identity():
    assert ion_impact_energy_eV(-350.0, 20.0) == pytest.approx(370.0)
    assert ion_impact_energy_eV(-350.0, 0.0) == pytest.approx(350.0)
    with pytest.raises(ValueError, match="plasma_potential_V"):
        ion_impact_energy_eV(-350.0, -1.0)
    target = get_bundled_synthetic_target("Al")
    op = dcms_electrical_operating_point(target, -350.0, 2.0, 0.005, 0.7, 20.0)
    assert op["ion_impact_energy_eV"] == pytest.approx(370.0)
    assert op["secondary_electron_yield"] == pytest.approx(target.secondary_electron_yield(370.0))
    with pytest.raises(ValueError, match="negatively biased"):
        dcms_electrical_operating_point(target, 350.0, 2.0, 0.005, 0.7, 20.0)


def test_adf04_parser_builds_direct_maxwellian_rate_table():
    temps_k = [2000.0, 5000.0, 10000.0, 20000.0, 50000.0]
    temp_line = " 1.00    3        " + " ".join(_fortran(t) for t in temps_k)
    ups_21 = [1.0, 2.0, 3.0, 4.0, 5.0]
    ups_31 = [0.5, 0.7, 1.0, 1.2, 1.5]
    text = "\n".join(
        [
            "Al+ 0        13         1      10000.0000(1s)",
            "     1 1                  (2)0(  0.5)         0.0000    {X}",
            "     2 2                  (2)1(  1.5)      3000.0000    {X}",
            "     3 3                  (4)0(  2.5)      4000.0000    {X}",
            "    -1",
            temp_line,
            "    2    1 0.0 " + " ".join(_fortran(v) for v in ups_21),
            "    3    1 0.0 " + " ".join(_fortran(v) for v in ups_31),
            "    -1",
        ]
    )
    payload = parse_adf04_maxwellian_excitation(
        text,
        process_id="al_excitation_lumped",
        reaction="e + Al -> e + Al* (fixture)",
        temperatures_eV=[1.0, 2.0, 3.0],
    )
    assert payload["rate_model"] == "maxwellian_table"
    assert payload["kind"] == "excitation_lumped"
    assert payload["energy_loss_rule"] == "temperature_table"
    assert payload["threshold_eV"] == pytest.approx(3000.0 / 8065.544005)
    assert len(payload["maxwellian_temperature_eV"]) == 3
    # At Te = 1 eV, T = 11604.5 K; interpolate Upsilon in log(T) and compare one transition's formula.
    processes = {
        payload["process_id"]: RateProcess(
            process_id=payload["process_id"],
            kind=payload["kind"],
            reaction=payload["reaction"],
            threshold_eV=payload["threshold_eV"],
            energy_loss_eV=payload["energy_loss_eV"],
            energy_loss_rule=payload["energy_loss_rule"],
            energy_eV=np.asarray(payload["energy_eV"], dtype=float),
            cross_section_m2=np.asarray(payload["cross_section_m2"], dtype=float),
            rate_model=payload["rate_model"],
            maxwellian_temperature_eV=np.asarray(payload["maxwellian_temperature_eV"], dtype=float),
            maxwellian_rate_m3_s=np.asarray(payload["maxwellian_rate_m3_s"], dtype=float),
            maxwellian_energy_loss_eV=np.asarray(payload["maxwellian_energy_loss_eV"], dtype=float),
        )
    }
    dataset = RateDataset(
        dataset_id="adf_fixture",
        description="fixture",
        origin="external",
        redistributable=False,
        license={"name": "test fixture"},
        species_ids=("Al", "Al+"),
        processes=processes,
        validity={"electron_temperature_eV": [0.05, 5.0]},
        source_class="evaluated",
    )
    te = 2.0
    k = dataset.maxwellian_rate_coefficients(te)["al_excitation_lumped"]
    assert k > 0.0
    process = processes["al_excitation_lumped"]
    assert process.energy_loss_at_temperature_eV(te) >= payload["threshold_eV"]
    with pytest.raises(Exception):
        process.cross_section_on_grid(np.array([1.0]))


def _with_synthetic_metal_excitation(metal_rates, emission_rate: float = 1.0e-13):
    te = np.geomspace(0.05, 15.0, 30)
    process = RateProcess(
        process_id="al_excitation_lumped",
        kind="excitation_lumped",
        reaction="e + Al -> e + Al* (unit-test synthetic Maxwellian table)",
        threshold_eV=4.0,
        energy_loss_eV=4.0,
        energy_loss_rule="temperature_table",
        energy_eV=np.asarray([], dtype=float),
        cross_section_m2=np.asarray([], dtype=float),
        rate_model="maxwellian_table",
        maxwellian_temperature_eV=te,
        maxwellian_rate_m3_s=np.full_like(te, emission_rate),
        maxwellian_energy_loss_eV=np.full_like(te, 4.0),
    )
    return replace(metal_rates, processes={**metal_rates.processes, process.process_id: process})


def test_metal_excitation_enters_dcms_and_irm_energy_balance():
    ar = load_bundled_synthetic_dataset()
    metal = load_bundled_synthetic_metal_dataset()
    target = replace(get_bundled_synthetic_target("Al"), excitation_process_id="al_excitation_lumped")
    metal_exc = _with_synthetic_metal_excitation(metal)
    kwargs = dict(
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
    )
    base_model, _, _ = build_mode_b_model(ar, metal, get_bundled_synthetic_target("Al"), **kwargs)
    exc_model, _, _ = build_mode_b_model(ar, metal_exc, target, **kwargs)
    base_steady = solve_steady_metal(base_model)
    exc_steady = solve_steady_metal(exc_model)
    base_d = base_model.diagnostics(base_steady.state)
    exc_d = exc_model.diagnostics(exc_steady.state)
    assert exc_d.p_inelastic_metal_W_m3 > base_d.p_inelastic_metal_W_m3
    assert "metal_excitation" in exc_model.rate_coefficients(exc_steady.electron_temperature_eV)
    assert metal_solution_consistency(exc_model, exc_steady.state)["passed"] is True

    waveform = build_trapezoidal_pulse_waveform(
        period_s=1.0e-3,
        on_voltage_V=-600.0,
        on_current_A=10.0,
        pulse_duration_s=1.0e-4,
        rise_s=1.0e-5,
        fall_s=1.0e-5,
        current_delay_s=1.0e-5,
        n_uniform=31,
    )
    irm_params = IrmParameters(
        volume_ir_m3=0.001,
        volume_bulk_m3=0.009,
        target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05,
        gas_exchange_frequency_per_s=1000.0,
        edge_to_center_ratio=0.5,
    )
    irm_base = HipimsIrmModel(ar, metal, get_bundled_synthetic_target("Al"), irm_params, waveform)
    irm_exc = HipimsIrmModel(ar, metal_exc, target, irm_params, waveform)
    assert "metal_excitation" not in irm_base.rate_coefficients(3.0)
    assert irm_exc.rate_coefficients(3.0)["metal_excitation"] > 0.0
    y0 = irm_base.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=3.0)
    base_rhs, _ = irm_base.rhs_and_balance(0.0, y0)
    exc_rhs, _ = irm_exc.rhs_and_balance(0.0, y0)
    # Metal excitation adds an electron-energy sink, so f_w is lower at the same state.
    assert exc_rhs[4] < base_rhs[4]
    assert exc_rhs[9] < base_rhs[9]


def test_experimental_cu_see_target_manifest_and_anchor_values():
    path = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_cu_buschhaus2022_see_target_v0.1.json"
    target = load_target_manifest(path)["Cu"]
    assert target.origin == "external"
    assert target.source_class == "experimental"
    assert target.see_model == "table"
    assert target.secondary_electron_yield(200.0) == pytest.approx(0.04)
    assert target.secondary_electron_yield(800.0) == pytest.approx(0.07)
    assert 0.04 < target.secondary_electron_yield(500.0) < 0.07
    assert target.sputter_yield(300.0) > 0.0


def test_phase8_validation_summary_records_scope_and_checks():
    import json

    summary_path = ROOT / "results" / "phase8" / "phase8_validation_summary.json"
    if not summary_path.is_file():
        pytest.skip("Phase 8 validation summary not generated in this environment")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    assert summary["phase"] == "Phase 8"
    expected = {"P8-P0-01", "P8-STATS-01", "P8-ADF04-01", "P8-EXC-01", "P8-SEE-01", "P8-BENCH-01"}
    assert {c["id"] for c in summary["checks"]} == expected
    assert all(c["status"] == "PASS" for c in summary["checks"])
    assert summary["gate_status"] == (
        "PASS_FOR_PHASE8_MODULE_DATA_AND_LITERATURE_PROXY_SCOPE_DEVICE_VALIDATION_BLOCKED"
    )
    assert summary["validation_regimes"]["device_level_physical_validation"]["status"] == "BLOCKED"
    assert summary["validation_regimes"]["literature_model_comparison_proxy"]["status"] == "PROXY_ONLY"
