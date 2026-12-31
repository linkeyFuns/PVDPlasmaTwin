"""Phase 9 tests: power closure, SEE projectile species, energy loss and unified data status."""

from __future__ import annotations

from dataclasses import replace
import json
from pathlib import Path

import numpy as np
import pytest

from pvdplasmatwin.data import (
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    load_data_requirement_registry,
    load_rate_dataset,
    requirement_summary,
)
from pvdplasmatwin.data.metal_targets import load_target_manifest
from pvdplasmatwin.discharge import (
    ArGlobalModel,
    ArGlobalParameters,
    HipimsIrmModel,
    IrmParameters,
    build_trapezoidal_pulse_waveform,
    solve_steady,
)

ROOT = Path(__file__).resolve().parents[1]


def _irm_model(target=None, *, voltage=-0.1, current=1.0, vp=20.0):
    ar = load_bundled_synthetic_dataset()
    metal = load_bundled_synthetic_metal_dataset()
    if target is None:
        target = load_target_manifest(
            ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_cu_buschhaus2022_see_target_v0.1.json"
        )["Cu"]
    wf = build_trapezoidal_pulse_waveform(
        period_s=1.0,
        on_voltage_V=voltage,
        on_current_A=current,
        pulse_duration_s=0.1,
        rise_s=1.0e-3,
        fall_s=1.0e-3,
        n_uniform=31,
    )
    params = IrmParameters(
        volume_ir_m3=0.001,
        volume_bulk_m3=0.009,
        target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05,
        plasma_potential_V=vp,
    )
    return HipimsIrmModel(ar, metal, target, params, wf)


def test_low_voltage_external_power_bounds_absorbed_heating():
    model = _irm_model(voltage=-0.1, current=1.0, vp=20.0)
    e = model.electrical_terms(-0.1, 1.0)
    assert e["electrical_power_W"] == pytest.approx(0.1)
    assert 0.0 <= e["absorbed_heating_power_W"] <= 0.1
    assert e["absorbed_heating_power_W"] == pytest.approx(0.012307692307692308)
    assert e["ion_target_external_power_W"] + e["see_sheath_external_power_W"] == pytest.approx(0.1)
    assert e["ion_target_power_W"] + e["see_sheath_power_W"] == pytest.approx(0.1 + 20.0)
    assert e["plasma_potential_ion_power_W"] + e["plasma_potential_see_power_W"] == pytest.approx(e["plasma_potential_power_W"])
    # A full sweep over low voltages/high plasma potential never violates P_abs <= P_elec.
    for vt in (-0.1, -1.0, -10.0, -350.0):
        for vp in (0.0, 20.0):
            m = _irm_model(voltage=vt, current=1.0, vp=vp)
            t = m.electrical_terms(vt, 1.0)
            assert 0.0 <= t["absorbed_heating_power_W"] <= t["electrical_power_W"] + 1.0e-15


def test_see_yield_distinguishes_projectile_species_and_flags_assumption():
    cu = load_target_manifest(
        ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_cu_buschhaus2022_see_target_v0.1.json"
    )["Cu"]
    assert cu.see_projectile_species == "Ar+"
    assert cu.secondary_electron_yield(200.0, "Ar+") == pytest.approx(0.04)
    assert cu.secondary_electron_yield(200.0, "Cu+") == pytest.approx(0.04)
    _, info = cu.effective_secondary_electron_yield(200.0, 0.8)
    assert info["self_ion_see_assumption"] == "self_ion_see_assumed_equal_to_Ar_plus_unverified"
    explicit = replace(cu, self_see_yield_ratio=0.5)
    gamma, info2 = explicit.effective_secondary_electron_yield(200.0, 0.8)
    assert gamma == pytest.approx(0.2 * 0.04 + 0.8 * 0.5 * 0.04)
    assert info2["self_ion_see_assumption"] == "explicit_self_ion_see_ratio"
    with pytest.raises(ValueError, match="no SEE yield parameterization"):
        cu.secondary_electron_yield(200.0, "Ar")
    model = _irm_model(target=explicit, voltage=-600.0, current=10.0, vp=0.0)
    e = model.electrical_terms(-600.0, 10.0, metal_ion_fraction=0.8)
    gamma_600, _ = explicit.effective_secondary_electron_yield(600.0, 0.8)
    assert e["secondary_electron_yield"] == pytest.approx(gamma_600, rel=1e-12)
    assert e["see_self_ion_assumption"] == "explicit_self_ion_see_ratio"
    assert e["absorbed_heating_power_W"] <= e["electrical_power_W"]


def test_ar_star_beb_theoretical_dataset_and_pool_model():
    star = load_rate_dataset(ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_star_stepwise_beb_v0.1.manifest.json")
    assert star.source_class == "theoretical"
    process = star.process("ar_star_stepwise_ionization")
    assert process.kind == "stepwise_ionization"
    assert process.threshold_eV == pytest.approx(4.2113)
    assert float(np.max(process.cross_section_m2)) > 1.0e-21
    assert star.maxwellian_rate_coefficients(3.0)["ar_star_stepwise_ionization"] > 0.0
    ar = load_bundled_synthetic_dataset()
    combined = replace(ar, dataset_id="ar_plus_theoretical_star", processes={**ar.processes, **star.processes})
    params = ArGlobalParameters(
        volume_m3=0.01,
        effective_wall_loss_area_m2=0.05,
        absorbed_power_W=200.0,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=50.0,
        include_excited_pool=True,
        star_quench_frequency_per_s=1000.0,
        stepwise_ionization_process_id="ar_star_stepwise_ionization",
    )
    solution = solve_steady(ArGlobalModel(combined, params))
    assert solution.relative_residual < 1.0e-8
    assert solution.stable is True


def test_requirement_registry_exposes_unified_current_status_and_history():
    registry = load_data_requirement_registry()
    summary = requirement_summary(registry)
    assert sum(summary["current_status_counts"].values()) == 27
    assert summary["phase7_status_counts"]["acquired_callable"] == 9
    assert all(item.get("current_status") for item in registry["requirements"])
    assert all(isinstance(item.get("status_history"), list) and item["status_history"] for item in registry["requirements"])
    by_id = {item["id"]: item for item in registry["requirements"]}
    assert by_id["DATA-AL-EXCITATION"]["current_status"] == "partially_acquired_callable"
    assert by_id["DATA-CU-SEE"]["current_status"] == "partially_acquired_callable"
    assert by_id["DATA-AL-SEE"]["current_status"] == "partially_acquired_callable"


def test_phase9_validation_summary_records_gate_and_diagnostics():
    path = ROOT / "results" / "phase9" / "phase9_validation_summary.json"
    if not path.is_file():
        pytest.skip("Phase 9 validation summary not generated in this environment")
    summary = json.loads(path.read_text(encoding="utf-8"))
    assert summary["phase"] == "Phase 9"
    expected = {
        "P9-POWER-01",
        "P9-DATA-01",
        "P9-ARSTAR-01",
        "P9-SEE-01",
        "P9-ENERGYLOSS-01",
        "P9-ALSEE-01",
        "P9-CUHIPIMS-01",
        "P9-BENCH-REPORTED-01",
    }
    assert {c["id"] for c in summary["checks"]} == expected
    assert all(c["status"] == "PASS" for c in summary["checks"])
    assert summary["gate_status"] == (
        "PASS_FOR_PHASE9_MODULE_CREDIBILITY_AND_DIAGNOSTIC_SCOPE_DEVICE_VALIDATION_BLOCKED"
    )
    assert summary["validation_regimes"]["device_level_physical_validation"]["status"] == "BLOCKED"
