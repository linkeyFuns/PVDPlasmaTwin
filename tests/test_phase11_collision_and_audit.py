"""Phase 11 tests: dynamic reduced Cu metastables and collision-network audit."""

from __future__ import annotations

from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

from pvdplasmatwin.data import load_rate_dataset
from pvdplasmatwin.data.collision_network_audit import build_collision_network_audit
from pvdplasmatwin.data.cu_network import simulate_reduced_cu_metastables_periodic

ROOT = Path(__file__).resolve().parents[1]
LOCAL_CU_REDUCED = ROOT / "data_local" / "rates" / "ar_metal_cu_gudmundsson2022_reduced.manifest.json"


def _fit(value: float):
    return {"form": "constant", "value": float(value)}


def _synthetic_cu_table():
    pids = [
        ("cu_excitation_2d5_2", 8.0e-14),
        ("cu_excitation_2d3_2", 5.0e-14),
        ("cu_excitation_2p", 4.0e-14),
        ("cu_deexcitation_2p_ground", 6.0e-14),
        ("cu_deexcitation_2d5_ground", 4.0e-14),
        ("cu_deexcitation_2d3_ground", 3.0e-14),
        ("cu_deexcitation_2d5_to_2d3", 1.0e-14),
        ("cu_mixing_2d5_to_2d3", 2.0e-14),
        ("cu_ionization", 1.0e-15),
        ("cu_stepwise_ionization_2d5", 8.0e-14),
        ("cu_stepwise_ionization_2d3", 7.0e-14),
        ("cu_stepwise_ionization_2p", 9.0e-14),
    ]
    reactions = [
        {"process_id": pid, "cold_electron_fit": _fit(value)} for pid, value in pids
    ]
    reactions += [
        {
            "process_id": "cu_deexcitation_2p_to_2d3",
            "cold_electron_fit": {"form": "einstein_A", "value": 2.0e8},
        },
        {
            "process_id": "cu_deexcitation_2p_to_2d5",
            "cold_electron_fit": {"form": "einstein_A", "value": 1.0e8},
        },
        {
            "process_id": "cu_deexcitation_2p_to_ground_rad",
            "cold_electron_fit": {"form": "einstein_A", "value": 3.0e8},
        },
        {"process_id": "cu_ionization_to_cu2", "cold_electron_fit": _fit(0.0)},
    ]
    return {
        "reactions": reactions,
        "heavy_particle_processes": [
            {
                "process_id": "cu_charge_transfer_ar_plus",
                "rate_coefficient_m3_s": 1.0e-15,
            },
            {
                "process_id": "cu_penning_ar_metastable",
                "rate_coefficient_m3_s": 4.2e-15,
            },
        ],
    }


def test_dynamic_cu_metastables_periodic_converges_and_is_one_way():
    table = _synthetic_cu_table()
    times = np.linspace(0.0, 40.0e-6, 81)
    te = 5.0 + 1.0 * np.sin(2.0 * np.pi * times / 40.0e-6)
    ne = np.full_like(times, 1.0e20)
    ground = np.full_like(times, 1.0e19)
    ar_plus = np.full_like(times, 1.0e18)
    result = simulate_reduced_cu_metastables_periodic(
        table,
        times_s=times,
        electron_temperature_eV=te,
        electron_density_m3=ne,
        ground_density_m3=ground,
        ar_plus_density_m3=ar_plus,
        ar_star_density_m3=np.zeros_like(times),
        max_periods=40,
    )
    assert result["converged"] is True
    assert result["periods_run"] >= 2
    assert result["two_way_coupling_to_irm"] is False
    assert result["elastic_channel_included"] is False
    assert "not a back-coupled" in result["scope_note"]
    for key in (
        "x_2D5_2_over_ground",
        "x_2D3_2_over_ground",
        "x_2P_over_ground",
        "metastable_total_over_ground",
        "electron_energy_loss_per_ionization_eV",
    ):
        arr = np.asarray(result[key])
        assert arr.shape == times.shape
        assert np.all(np.isfinite(arr))
    assert np.all(np.asarray(result["x_2D5_2_over_ground"]) >= 0.0)
    assert result["peak_metastable_total_over_ground"] > 0.0
    assert np.all(np.asarray(result["electron_energy_loss_rate_per_ground_W"]) > 0.0)
    assert np.all(np.asarray(result["n_2D5_2_m3"]) >= 0.0)
    # Periodic boundary values match within tolerance
    assert np.allclose(
        result["metastable_total_over_ground"][0],
        result["metastable_total_over_ground"][-1],
        rtol=1e-3,
    )


def test_dynamic_cu_metastables_input_validation():
    table = _synthetic_cu_table()
    times = np.linspace(0.0, 1.0e-5, 11)
    te = np.full_like(times, 4.0)
    ne = np.full_like(times, 1.0e18)
    with pytest.raises(ValueError):
        simulate_reduced_cu_metastables_periodic(
            table, times_s=times + 1.0e-6, electron_temperature_eV=te, electron_density_m3=ne
        )
    te_bad = te.copy()
    te_bad[3] = 0.0
    with pytest.raises(ValueError):
        simulate_reduced_cu_metastables_periodic(
            table, times_s=times, electron_temperature_eV=te_bad, electron_density_m3=ne
        )
    with pytest.raises(ValueError):
        simulate_reduced_cu_metastables_periodic(
            table,
            times_s=times,
            electron_temperature_eV=te,
            electron_density_m3=ne,
            ground_density_m3=np.full_like(times, -1.0),
        )
    with pytest.raises(ValueError):
        simulate_reduced_cu_metastables_periodic(
            table,
            times_s=times,
            electron_temperature_eV=te,
            electron_density_m3=ne,
            max_periods=0,
        )


def test_collision_network_audit_separates_irm_offline_and_missing():
    ar = SimpleNamespace(
        dataset_id="ar-test",
        processes={
            "ar_elastic": SimpleNamespace(kind="elastic_momentum_transfer"),
            "ar_exc": SimpleNamespace(kind="excitation_lumped"),
            "ar_iz": SimpleNamespace(kind="ionization"),
        },
    )
    cu = SimpleNamespace(
        dataset_id="cu-test",
        processes={
            "cu_exc": SimpleNamespace(kind="excitation_lumped"),
            "cu_iz": SimpleNamespace(kind="ionization"),
            "cu_step": SimpleNamespace(kind="stepwise_ionization"),
        },
    )
    table = _synthetic_cu_table()
    audit_cu = build_collision_network_audit(
        ar_dataset=ar, metal_dataset=cu, target_element="Cu", cu_network_table=table
    )
    assert audit_cu["all_missing_explicit"] is True
    assert audit_cu["no_fabricated_rates"] is True
    assert any("Ar electron elastic" in e["process"] for e in audit_cu["included_channels"])
    assert any("Cu resolved metastable" in e["process"] for e in audit_cu["offline_diagnostic_channels"])
    missing = " ".join(e["process"] for e in audit_cu["missing_or_blocked_channels"])
    assert "Cu electron elastic" in missing
    assert "Cu heavy-particle losses coupled into 10-state IRM" in missing
    assert "Ar* quenching" in missing

    al = SimpleNamespace(
        dataset_id="al-test",
        processes={
            "al_iz": SimpleNamespace(kind="ionization"),
            "al_exc": SimpleNamespace(kind="excitation_lumped"),
        },
    )
    audit_al = build_collision_network_audit(
        ar_dataset=ar, metal_dataset=al, target_element="Al", cu_network_table=None
    )
    missing_al = " ".join(e["process"] for e in audit_al["missing_or_blocked_channels"])
    assert "Al electron elastic" in missing_al
    assert "Al Ar+ charge transfer" in missing_al
    assert "Al metastable resolved dynamics" in missing_al
    assert "Ar* quenching" in missing_al
    assert not any("Cu" in e["process"] for e in audit_al["included_channels"])


@pytest.mark.skipif(not LOCAL_CU_REDUCED.exists(), reason="local restricted Cu reduced dataset absent")
def test_local_cu_reduced_manifest_validity_is_1_to_7_ev():
    dataset = load_rate_dataset(LOCAL_CU_REDUCED, allow_restricted_local=True)
    assert list(dataset.validity["electron_temperature_eV"]) == [1.0, 7.0]
    assert list(dataset.validity["published_fit_range_eV"]) == [1.0, 7.0]
    assert list(dataset.validity["table_grid_eV"]) == [0.05, 15.0]
    assert "1-7 eV" in str(dataset.validity.get("notes", ""))
