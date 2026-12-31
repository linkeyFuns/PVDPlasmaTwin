"""Tests for Phase 7 external physical-data parsers, literature targets and registry."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from pvdplasmatwin.data import (
    BenchmarkValidationError,
    ExternalDataParseError,
    MetalTarget,
    get_literature_benchmark,
    validate_literature_benchmark_case,
    ParsedProcess,
    process_payload_to_rate_process,
    build_lumped_excitation_process,
    load_bundled_literature_targets,
    load_data_requirement_registry,
    load_rate_dataset,
    parse_aladdin_ionization_html,
    parse_ieej_ar_file,
    parse_lxcat_cross_sections,
    processed_payload,
    requirement_summary,
    write_local_rate_dataset,
)
from pvdplasmatwin.data.requirements import PHASE7_STATUSES

ROOT = Path(__file__).resolve().parents[2]


def _lxcat_fixture() -> str:
    return "\n".join(
        [
            "DATABASE:      Test database",
            "",
            "ELASTIC",
            "Ar",
            " 1.360000e-5",
            "-------",
            "0.0 1.0e-19",
            "5.0 2.0e-19",
            "10.0 3.0e-19",
            "-------",
            "EXCITATION",
            "Ar -> Ar*",
            " 11.5",
            "-------",
            "11.5 0.0",
            "15.0 1.0e-21",
            "20.0 2.0e-21",
            "-------",
            "IONIZATION",
            "Ar",
            " 15.76",
            "-------",
            "15.76 0.0",
            "20.0 1.0e-21",
            "30.0 5.0e-21",
            "-------",
        ]
    )


def _ieej_fixture() -> str:
    return "\n".join(
        [
            "890621  39.94800  3",
            "elastic momentum transfer",
            "3   .000000E+00   .274647E-04",
            "   .00000   6.30000",
            "  1.00000   4.00000",
            " 10.00000   2.00000",
            "electronic excitation 1",
            "3   .115490E+02   .115490E+02",
            "   .00000    .00000",
            " 11.54900    .00000",
            " 20.00000   1.00000",
            "ionization",
            "3   .157550E+02   .157550E+02",
            "   .00000    .00000",
            " 16.00000    .10000",
            " 30.00000    .50000",
        ]
    )


def _aladdin_fixture() -> str:
    return """<HTML><BODY>
$ ION e Al [+00] (G)<BR>
& XS EVAL ACC=B BELFAST DOC=TEST #BELI<BR>
   6.0  1.170  .843  -2.877 1.958 .000 .000<BR>
<TABLE>
<TR ALIGN=CENTER><TD>6.000000e+00</TD><TD>1.000000e-22</TD></TR>
<TR ALIGN=CENTER><TD>6.000000e+00</TD><TD>3.000000e-22</TD></TR>
<TR ALIGN=CENTER><TD>10.000000e+00</TD><TD>2.000000e-18</TD></TR>
<TR ALIGN=CENTER><TD>30.000000e+00</TD><TD>2.000000e-18</TD></TR>
</TABLE></BODY></HTML>"""


def test_lxcat_ieej_and_aladdin_parsers_on_synthetic_format_fixtures():
    database, processes = parse_lxcat_cross_sections(_lxcat_fixture())
    assert database == "Test database"
    assert len(processes) == 3
    kinds = {p.kind for p in processes}
    assert kinds == {"elastic_momentum_transfer", "excitation_lumped", "ionization"}
    ion = [p for p in processes if p.kind == "ionization"][0]
    assert ion.threshold_eV == pytest.approx(15.76)
    assert max(ion.cross_section_m2) == pytest.approx(5.0e-21)

    ieej = parse_ieej_ar_file(_ieej_fixture())
    assert len(ieej) == 3
    by_kind = {p.kind: p for p in ieej}
    assert by_kind["elastic_momentum_transfer"].threshold_eV == 0.0
    assert by_kind["excitation_lumped"].threshold_eV == pytest.approx(11.549)
    assert max(by_kind["ionization"].cross_section_m2) == pytest.approx(5.0e-21)
    # IEEJ values are converted from 10^-16 cm^2 = 1e-20 m^2.
    assert by_kind["elastic_momentum_transfer"].cross_section_m2[0] == pytest.approx(6.3e-20)

    al = parse_aladdin_ionization_html(_aladdin_fixture())
    assert al.kind == "ionization"
    assert al.threshold_eV == pytest.approx(6.0)
    assert max(al.cross_section_m2) == pytest.approx(2.0e-20)
    # Duplicate threshold rows averaged (2e-22) and cm^2 converted to m^2.
    assert al.energy_eV[0] == pytest.approx(6.0)
    assert al.cross_section_m2[0] == pytest.approx(2.0e-22)
    assert al.metadata["duplicate_energies_merged"] == 1
    with pytest.raises(ExternalDataParseError):
        parse_aladdin_ionization_html("<HTML>no table</HTML>")


def test_lumped_excitation_and_local_only_manifest_roundtrip(tmp_path):
    _, processes = parse_lxcat_cross_sections(_lxcat_fixture())
    excitation = [p for p in processes if p.kind == "excitation_lumped"]
    lumped = build_lumped_excitation_process(excitation, reference_temperature_eV=3.0)
    assert lumped["threshold_eV"] == pytest.approx(11.5)
    assert lumped["energy_loss_eV"] == pytest.approx(11.5)
    assert lumped["lumping_metadata"]["n_group_processes"] == 1
    elastic = [p for p in processes if p.kind == "elastic_momentum_transfer"][0]
    ion = [p for p in processes if p.kind == "ionization"][0]
    manifest = write_local_rate_dataset(
        tmp_path,
        dataset_id="test_external_fixture",
        description="Synthetic-format parser test fixture (not physical data)",
        origin="external",
        source_class="literature",
        processes=[
            processed_payload(elastic, process_id="ar_elastic_momentum_transfer", reaction="e + Ar -> e + Ar"),
            lumped,
            processed_payload(ion, process_id="ar_ionization", reaction="e + Ar -> Ar+ + 2e"),
        ],
        license_info={"name": "test fixture"},
        sources=[{"source_id": "test"}],
        validity={"electron_temperature_eV": [1.0, 5.0]},
        species_ids=["Ar", "Ar+"],
        redistributable=False,
    )
    with pytest.raises(Exception, match="non-redistributable"):
        load_rate_dataset(manifest)
    dataset = load_rate_dataset(manifest, allow_restricted_local=True)
    assert dataset.origin == "external" and dataset.source_class == "literature"
    assert dataset.redistributable is False
    assert set(dataset.processes) == {"ar_elastic_momentum_transfer", "ar_excitation_lumped", "ar_ionization"}
    rates = dataset.maxwellian_rate_coefficients(3.0, n_points=300)
    assert all(value > 0.0 for value in rates.values())


def test_literature_target_manifest_fits_match_published_formula():
    targets = load_bundled_literature_targets()
    assert set(targets) == {"Al", "Cu"}
    al = targets["Al"]
    cu = targets["Cu"]
    assert al.origin == "external" and al.source_class == "literature"
    assert al.sputter_model == "power_law_fit"
    assert "10.1088/1361-6595/abb7bd" in json.dumps(al.to_dict())
    # Anders 2010 fits via Gudmundsson 2020 Table 1 (Ar+ -> Al/Cu).
    assert al.sputter_yield(300.0) == pytest.approx(0.0296 * 300.0**0.512)
    assert al.sputter_yield(500.0) == pytest.approx(0.0296 * 500.0**0.512)
    assert cu.sputter_yield(300.0) == pytest.approx(0.1421 * 300.0**0.468)
    assert al.self_sputter_yield(300.0) == pytest.approx(0.1042 * 300.0**0.370)
    assert cu.self_sputter_yield(300.0) == pytest.approx(0.0691 * 300.0**0.556)
    assert al.self_sputter_yield_ratio(300.0) == pytest.approx((0.1042 / 0.0296) * 300.0 ** (0.370 - 0.512))
    assert cu.self_sputter_yield_ratio(300.0) == pytest.approx((0.0691 / 0.1421) * 300.0 ** (0.556 - 0.468))
    assert al.secondary_electron_yield(400.0) == pytest.approx(0.07)
    with pytest.raises(ValueError):
        MetalTarget(**{**al.to_dict(), "sputter_model": "power_law_fit", "sputter_fit_a": None})


def test_requirement_registry_phase7_statuses_complete():
    registry = load_data_requirement_registry()
    summary = requirement_summary(registry)
    assert len(registry["requirements"]) == 28
    assert all(item.get("phase7_status") in PHASE7_STATUSES for item in registry["requirements"])
    assert sum(summary["phase7_status_counts"].values()) == 28
    assert summary["phase7_status_counts"]["acquired_callable"] >= 7
    # Ar data acquired locally; target fits literature; waveform still missing.
    by_id = {item["id"]: item for item in registry["requirements"]}
    assert by_id["DATA-AR-IONIZATION"]["phase7_status"] == "acquired_callable"
    assert by_id["DATA-AL-IONIZATION"]["phase7_status"] == "acquired_callable"
    assert by_id["DATA-AL-SPUTTER"]["phase7_status"] == "acquired_callable"
    assert by_id["DATA-AL-SEE"]["phase7_status"] == "source_found_license_pending"
    assert by_id["DATA-WAVEFORM"]["phase7_status"] == "no_reliable_data"


def test_local_real_data_assets_when_present_are_local_only_and_valid():
    manifest_dir = ROOT / "data_local" / "rates"
    required = [
        "ar_nifs_ieej_20261224.manifest.json",
        "ar_lxcat_puech_20260911.manifest.json",
        "ar_metal_nifs_aladdin_20261230.manifest.json",
        "ar_ionization_nifs_aladdin_20261224.manifest.json",
        "ar_plus_ionization_nifs_aladdin_20261224.manifest.json",
    ]
    if not all((manifest_dir / name).is_file() for name in required):
        pytest.skip("local-only real physical data not generated in this environment")
    for name in required:
        dataset = load_rate_dataset(manifest_dir / name, allow_restricted_local=True)
        assert dataset.origin == "external"
        assert dataset.source_class in {"evaluated", "literature"}
        assert dataset.redistributable is False
        rates = dataset.maxwellian_rate_coefficients(3.0, n_points=400)
        assert rates and all(value >= 0.0 for value in rates.values())


def test_lumped_excitation_refines_grid_to_preserve_channel_sum_rates():
    first = ParsedProcess(
        name="exc_a",
        kind="excitation_lumped",
        target="Ar",
        threshold_eV=1.0,
        energy_loss_eV=1.0,
        energy_eV=(1.0, 10.0),
        cross_section_m2=(1.0e-21, 1.0e-19),
        metadata={},
    )
    second = ParsedProcess(
        name="exc_b",
        kind="excitation_lumped",
        target="Ar",
        threshold_eV=1.0,
        energy_loss_eV=1.0,
        energy_eV=(1.0, 10.0),
        cross_section_m2=(1.0e-19, 1.0e-21),
        metadata={},
    )
    lumped = build_lumped_excitation_process([first, second], reference_temperature_eV=3.0, midpoint_tolerance=1.0e-3)
    assert lumped["lumping_metadata"]["max_midpoint_relative_error"] <= 1.0e-3
    process = process_payload_to_rate_process(lumped)
    midpoint = np.sqrt(10.0)
    expected_mid = 2.0e-20
    actual_mid = float(process.cross_section_on_grid(np.array([midpoint]))[0])
    assert abs(actual_mid - expected_mid) / expected_mid <= 2.0e-3
    from pvdplasmatwin.data.rates import maxwellian_rate_coefficient

    lumped_rate = maxwellian_rate_coefficient(process, 3.0, n_points=600)
    channel_rates = 0.0
    for raw in (first, second):
        channel_process = process_payload_to_rate_process(
            processed_payload(raw, process_id=raw.name, reaction="e + Ar -> Ar*")
        )
        channel_rates += maxwellian_rate_coefficient(channel_process, 3.0, n_points=600)
    assert abs(lumped_rate - channel_rates) / channel_rates <= 2.0e-3


def test_literature_benchmark_gate_rejects_none_and_nonfinite_observables():
    benchmark = get_literature_benchmark()
    case = {
        "benchmark_id": benchmark["benchmark_id"],
        "case_id": "bad-values",
        "observables": {name: 1.0 for name in benchmark["required_observables"]},
        "data_components": [{"component": "rate", "source_class": "literature", "origin": "external"}],
        "source_citations": ["unit-test citation placeholder"],
        "license_status": "verified_local_only",
    }
    ok = validate_literature_benchmark_case(case)
    assert ok["accepted"] is True
    for bad_value in (None, float("inf"), float("nan"), "", {}):
        bad = {**case, "observables": {**case["observables"], "target_voltage_V": bad_value}}
        with pytest.raises(BenchmarkValidationError):
            validate_literature_benchmark_case(bad)
    missing = {**case, "observables": {**case["observables"]}}
    missing["observables"].pop("target_voltage_V")
    with pytest.raises(BenchmarkValidationError, match="missing required observables"):
        validate_literature_benchmark_case(missing)
    textual = {**case, "observables": {**case["observables"], "Ar-Al collision data source/license": "unit-test citation"}}
    assert validate_literature_benchmark_case(textual)["accepted"] is True
