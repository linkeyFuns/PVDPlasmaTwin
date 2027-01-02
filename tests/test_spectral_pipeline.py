"""Tests for the Phase 16B multi-timepoint / dual-zone spectral pipeline."""

from __future__ import annotations

import copy
import csv
import json
from pathlib import Path
import sys

import pytest

from pvdplasmatwin.interop import (
    arspec_request_content_sha256,
    build_arspec_cr_request,
    write_arspec_cr_request,
)
from pvdplasmatwin.spectral_pipeline import (
    SpectralPipelineError,
    _aggregate_spectra,
    run_spectral_pipeline,
)
from pvdplasmatwin.state import PlasmaState, Zone


def _periodic_state() -> PlasmaState:
    times = [0.0, 1.0e-4, 2.0e-4]
    ar = [[1.0e20, 5.0e19], [1.2e20, 6.0e19], [1.1e20, 5.5e19]]
    ar_plus = [[1.0e16, 1.0e15], [2.0e16, 2.0e15], [1.5e16, 1.5e15]]
    al = [[1.0e18, 1.0e18], [1.0e18, 1.0e18], [1.0e18, 1.0e18]]
    al_plus = [[2.0e15, 5.0e14], [3.0e15, 7.0e14], [2.5e15, 6.0e14]]
    ne = [[ar_plus[t][z] + al_plus[t][z] for z in range(2)] for t in range(3)]
    te = [[2.5, 2.0], [3.0, 2.2], [2.7, 2.1]]
    return PlasmaState(
        state_id="pipeline-periodic-mixed",
        mode="B",
        time_s=times,
        zones=[
            Zone(id="IR", volume_m3=0.001),
            Zone(id="bulk", volume_m3=0.009),
        ],
        species_densities_m3={
            "Ar": ar,
            "Ar+": ar_plus,
            "Ar*": [[1.0e14, 5.0e13], [2.0e14, 1.0e14], [1.5e14, 7.0e13]],
            "Al": al,
            "Al+": al_plus,
        },
        electron_density_m3=ne,
        electron_temperature_eV=te,
        gas_pressure_Pa=[[0.5, 0.6], [0.52, 0.62], [0.51, 0.61]],
        gas_temperature_K=[[300.0, 320.0], [310.0, 330.0], [305.0, 325.0]],
        applicability={"status": "synthetic_benchmark", "model_capability": {"device_validation_eligible": False}},
        provenance={"test": "phase16b_spectral_pipeline"},
    )


def _line_entry(transitions: list[dict], transition_id: str) -> dict:
    for entry in transitions:
        if entry["transition_id"] == transition_id:
            return entry
    raise AssertionError(f"missing transition {transition_id}")


def test_contract_pipeline_multi_time_dual_zone_aggregation(tmp_path: Path):
    state = _periodic_state()
    result = run_spectral_pipeline(
        state,
        backend="contract_test",
        request_id="req-contract-multi",
        zone_weights={"IR": 0.25, "bulk": 0.75},
        output_dir=tmp_path,
        include_transitions=True,
    )
    validation = result["validation"]
    assert validation["all_records_ok"] is True
    assert validation["n_records"] == 6
    assert validation["n_failed"] == 0
    assert validation["max_charge_neutrality_relative_error"] <= 1.0e-12
    assert validation["max_constraint_relative_error"] <= 1.0e-12
    assert validation["constraint_vs_external_source_sink_distinguished"] is True
    assert validation["effective_ar_star_not_mapped_to_spectroscopic_level"] is True
    assert validation["metal_cr_included"] is False
    assert validation["background_ions_ledger_preserved"] is True

    assert result["backend"]["name"] == "contract_test"
    assert result["backend"]["contract_test"] is True
    assert result["backend"]["physical_spectrum"] is False
    assert result["backend"]["experimental_validation"] is False
    assert result["selection"]["selected_time_indices"] == [0, 1, 2]
    assert result["selection"]["selected_zone_ids"] == ["IR", "bulk"]
    assert result["selection"]["n_records_requested"] == 6
    assert result["selection"]["zone_weights_source"] == "explicit_zone_weights"
    assert result["selection"]["zone_weights_normalized"] == {"IR": 0.25, "bulk": 0.75}

    agg = result["aggregation"]
    assert agg["steady"] is False
    assert agg["integration_method"] == "trapezoidal"
    assert agg["complete_period"] is True
    assert agg["period_s"] == pytest.approx(2.0e-4)
    assert agg["integration_span_s"] == pytest.approx(2.0e-4)

    tid = "rad:contract:ArI:811p75"
    ir_entry = _line_entry(agg["time_resolved"]["zones"]["IR"]["transitions"], tid)
    bulk_entry = _line_entry(agg["time_resolved"]["zones"]["bulk"]["transitions"], tid)
    spatial_entry = _line_entry(agg["time_resolved"]["spatial_weighted"]["transitions"], tid)

    expected_ir = []
    expected_bulk = []
    for t_index in range(3):
        for target, zone_index, arr in ((expected_ir, 0, expected_ir), (expected_bulk, 1, expected_bulk)):
            ar_i = float(state.species_densities_m3["Ar"][t_index, zone_index])
            te = float(state.electron_temperature_eV[t_index, zone_index])
            radiance = 1.0e-3 * (ar_i / 1.0e20) * (te / 2.5) ** 0.5 + 1.0e-12
            arr.append(radiance)
    assert ir_entry["values"] == pytest.approx(expected_ir, rel=1.0e-12)
    assert bulk_entry["values"] == pytest.approx(expected_bulk, rel=1.0e-12)
    expected_spatial = [0.25 * a + 0.75 * b for a, b in zip(expected_ir, expected_bulk)]
    assert spatial_entry["values"] == pytest.approx(expected_spatial, rel=1.0e-12)

    weights = [0.5e-4, 1.0e-4, 0.5e-4]
    pulse_ir = _line_entry(agg["pulse_integrated"]["zones"]["IR"]["transitions"], tid)
    pulse_spatial = _line_entry(agg["pulse_integrated"]["spatial_weighted"]["transitions"], tid)
    expected_integral_ir = sum(w * v for w, v in zip(weights, expected_ir))
    expected_integral_spatial = sum(w * v for w, v in zip(weights, expected_spatial))
    assert pulse_ir["integrated_radiance_J_m2_sr"] == pytest.approx(expected_integral_ir, rel=1.0e-12)
    assert pulse_ir["time_averaged_radiance_W_m2_sr"] == pytest.approx(expected_integral_ir / 2.0e-4, rel=1.0e-12)
    assert pulse_spatial["integrated_radiance_J_m2_sr"] == pytest.approx(expected_integral_spatial, rel=1.0e-12)
    assert pulse_spatial["time_averaged_radiance_W_m2_sr"] == pytest.approx(
        expected_integral_spatial / 2.0e-4, rel=1.0e-12
    )
    top = agg["top_integrated_lines"]["spatial_weighted"]
    assert top[0]["transition_id"] == tid
    assert top[0]["time_averaged_radiance_W_m2_sr"] == pytest.approx(expected_integral_spatial / 2.0e-4, rel=1.0e-12)

    # Artifacts are strict JSON/CSV and self-consistent with the returned summary.
    for name in (
        "arspec_request.json",
        "pipeline_result.json",
        "time_resolved_spectra.csv",
        "spatial_weighted_time_resolved_spectra.csv",
        "pulse_integrated_spectra.csv",
        "spatial_weighted_pulse_integrated_spectra.csv",
    ):
        assert (tmp_path / name).is_file()
        assert result["artifact_paths"]
    written = json.loads((tmp_path / "pipeline_result.json").read_text(encoding="utf-8"))
    assert written["request_content_sha256"] == result["request_content_sha256"]
    records = sorted((tmp_path / "records").glob("*.json"))
    assert len(records) == 6
    assert {p.name for p in records} == {
        "record_0000_IR.json",
        "record_0001_bulk.json",
        "record_0002_IR.json",
        "record_0003_bulk.json",
        "record_0004_IR.json",
        "record_0005_bulk.json",
    }
    with (tmp_path / "time_resolved_spectra.csv").open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 6 * 4
    with (tmp_path / "spatial_weighted_pulse_integrated_spectra.csv").open(encoding="utf-8", newline="") as handle:
        pulse_rows = list(csv.DictReader(handle))
    assert len(pulse_rows) == 4
    assert any(row["transition_id"] == tid for row in pulse_rows)


def test_pipeline_selection_partial_period_and_validation_errors(tmp_path: Path):
    state = _periodic_state()
    result = run_spectral_pipeline(
        state,
        backend="contract_test",
        request_id="req-subset",
        time_indices=[0, 2],
        zone_ids=["IR"],
        zone_weights={"IR": 2.0},
        include_transitions=False,
        write_csv=False,
    )
    assert result["validation"]["n_records"] == 2
    assert result["selection"]["selected_time_indices"] == [0, 2]
    assert result["selection"]["selected_times_s"] == [0.0, 2.0e-4]
    assert result["selection"]["selected_zone_ids"] == ["IR"]
    assert result["selection"]["zone_weights_normalized"] == {"IR": 1.0}
    assert result["artifact_paths"] == {}
    agg = result["aggregation"]
    assert agg["complete_period"] is False
    assert agg["period_s"] is None
    assert agg["integration_span_s"] == pytest.approx(2.0e-4)
    assert agg["time_resolved"]["zones"]["IR"]["transitions"] is None
    assert agg["time_resolved"]["zones"]["IR"]["transition_count"] == 4
    assert agg["transitions_included_in_result_json"] is False

    tid = "rad:contract:ArI:811p75"
    agg_full = run_spectral_pipeline(
        state,
        backend="contract_test",
        request_id="req-subset-full",
        include_transitions=True,
    )
    values = _line_entry(
        agg_full["aggregation"]["time_resolved"]["zones"]["IR"]["transitions"], tid
    )["values"]
    pulse = _line_entry(
        agg_full["aggregation"]["pulse_integrated"]["zones"]["IR"]["transitions"], tid
    )
    expected_integral = 1.0e-4 * (values[0] + values[2])
    # The full result above uses all three times; compute subset integral for [0, 2].
    full_result = run_spectral_pipeline(
        state,
        backend="contract_test",
        request_id="req-subset-check",
        time_indices=[0, 2],
        zone_ids=["IR"],
        include_transitions=True,
    )
    subset_pulse = _line_entry(
        full_result["aggregation"]["pulse_integrated"]["zones"]["IR"]["transitions"], tid
    )
    assert subset_pulse["integrated_radiance_J_m2_sr"] == pytest.approx(expected_integral, rel=1.0e-12)
    assert subset_pulse["time_averaged_radiance_W_m2_sr"] == pytest.approx(
        (values[0] + values[2]) / 2.0, rel=1.0e-12
    )
    assert pulse["integrated_radiance_J_m2_sr"] != pytest.approx(expected_integral, rel=1.0e-3)

    with pytest.raises(SpectralPipelineError, match="unknown zone"):
        run_spectral_pipeline(state, zone_ids=["missing"])
    with pytest.raises(SpectralPipelineError, match="duplicates"):
        run_spectral_pipeline(state, time_indices=[0, 0])
    with pytest.raises(SpectralPipelineError, match="out of range"):
        run_spectral_pipeline(state, time_indices=[9])
    with pytest.raises(SpectralPipelineError, match="only integers"):
        run_spectral_pipeline(state, time_indices=[True])
    with pytest.raises(SpectralPipelineError, match="only integers"):
        run_spectral_pipeline(state, time_indices=[0.0])
    with pytest.raises(SpectralPipelineError, match="sequence of integers"):
        run_spectral_pipeline(state, time_indices="0")
    with pytest.raises(SpectralPipelineError, match="sequence of integers"):
        run_spectral_pipeline(state, time_indices={"0": 0})
    with pytest.raises(SpectralPipelineError, match="zone_weights missing"):
        run_spectral_pipeline(state, zone_weights={"IR": 1.0})
    with pytest.raises(SpectralPipelineError, match="strictly positive"):
        run_spectral_pipeline(state, zone_weights={"IR": 1.0, "bulk": 0.0})
    with pytest.raises(SpectralPipelineError, match="unsupported spectral backend"):
        run_spectral_pipeline(state, backend="demo")
    with pytest.raises(SpectralPipelineError, match="wavelength range"):
        run_spectral_pipeline(state, backend="contract_test", backend_config={"min_nm": 800.0, "max_nm": 900.0})


def test_request_path_requires_v02_exact_records_and_content_hash(tmp_path: Path):
    state = _periodic_state()
    output = tmp_path / "source"
    run_spectral_pipeline(
        state,
        backend="contract_test",
        request_id="req-path-integrity",
        created_utc="2027-01-02T00:00:00Z",
        time_indices=[0],
        zone_ids=["IR"],
        output_dir=output,
    )
    request_path = output / "arspec_request.json"
    payload = json.loads(request_path.read_text(encoding="utf-8"))

    # Content changed but hash/identity left stale: rejected by request validation.
    stale = copy.deepcopy(payload)
    stale["assumptions"] = [*stale["assumptions"], "unexpected metadata"]
    stale_path = tmp_path / "stale_request.json"
    stale_path.write_text(json.dumps(stale), encoding="utf-8")
    with pytest.raises(Exception, match="request_content_sha256"):
        run_spectral_pipeline(
            state,
            backend="contract_test",
            request_path=stale_path,
            time_indices=[0],
            zone_ids=["IR"],
        )

    # Content changed and hash recomputed: records still match, hash differs from rebuilt state request.
    metadata = copy.deepcopy(payload)
    metadata["assumptions"] = [*metadata["assumptions"], "unexpected metadata"]
    metadata["request_content_sha256"] = arspec_request_content_sha256(metadata)
    metadata_path = tmp_path / "metadata_request.json"
    metadata_path.write_text(json.dumps(metadata), encoding="utf-8")
    with pytest.raises(SpectralPipelineError, match="content/identity hash"):
        run_spectral_pipeline(
            state,
            backend="contract_test",
            request_path=metadata_path,
            time_indices=[0],
            zone_ids=["IR"],
        )

    # Records modified and hash recomputed: state mismatch is reported explicitly.
    records = copy.deepcopy(payload)
    records["records"][0]["gas_pressure_Pa"] = 0.75
    records["request_content_sha256"] = arspec_request_content_sha256(records)
    records_path = tmp_path / "records_request.json"
    records_path.write_text(json.dumps(records), encoding="utf-8")
    with pytest.raises(SpectralPipelineError, match="records do not match"):
        run_spectral_pipeline(
            state,
            backend="contract_test",
            request_path=records_path,
            time_indices=[0],
            zone_ids=["IR"],
        )

    # Historical v0.1 request files are not accepted by the identity-bound pipeline.
    legacy = build_arspec_cr_request(
        state, request_id="req-path-legacy", created_utc="2027-01-02T00:00:00Z", schema_version="0.1.0"
    )
    legacy_path = tmp_path / "legacy_request.json"
    write_arspec_cr_request(legacy, legacy_path)
    with pytest.raises(SpectralPipelineError, match="schema_version 0.2.0"):
        run_spectral_pipeline(
            state,
            backend="contract_test",
            request_path=legacy_path,
            time_indices=[0],
            zone_ids=["IR"],
        )


def test_aggregation_rejects_cross_zone_transition_metadata_mismatch():
    state = _periodic_state()
    selected = [
        {
            "time_index": 0,
            "zone_id": "IR",
            "record_index": 0,
            "response": {
                "lines": [
                    {
                        "transition_id": "tid-1",
                        "species": "ArI",
                        "wavelength_nm": 811.75,
                        "radiance_W_m2_sr": 1.0,
                    }
                ]
            },
        },
        {
            "time_index": 0,
            "zone_id": "bulk",
            "record_index": 1,
            "response": {
                "lines": [
                    {
                        "transition_id": "tid-1",
                        "species": "ArI",
                        "wavelength_nm": 811.80,
                        "radiance_W_m2_sr": 0.5,
                    }
                ]
            },
        },
    ]
    with pytest.raises(SpectralPipelineError, match="across zones"):
        _aggregate_spectra(state, selected, {"IR": 1.0, "bulk": 1.0})


def test_precomputed_backend_identity_strictness_and_validation_rejection(tmp_path: Path):
    state = _periodic_state()
    source_dir = tmp_path / "contract_run"
    contract_result = run_spectral_pipeline(
        state,
        backend="contract_test",
        request_id="req-precomputed",
        created_utc="2027-01-02T00:00:00Z",
        output_dir=source_dir,
    )
    precomputed = run_spectral_pipeline(
        state,
        backend="precomputed",
        backend_config={"response_dir": str(source_dir / "records")},
        request_path=source_dir / "arspec_request.json",
    )
    assert precomputed["validation"]["all_records_ok"] is True
    assert precomputed["validation"]["n_records"] == 6
    assert precomputed["backend"]["name"] == "precomputed"
    assert precomputed["backend"]["physical_spectrum"] is False
    assert precomputed["backend"]["contract_test"] is True
    assert precomputed["aggregation"]["top_integrated_lines"] == contract_result["aggregation"]["top_integrated_lines"]

    # Request identity mismatch is not silently accepted: the response is not found.
    wrong_identity = tmp_path / "wrong_identity"
    wrong_identity.mkdir()
    for path in (source_dir / "records").glob("*.json"):
        payload = json.loads(path.read_text(encoding="utf-8"))
        payload["request_id"] = "other-request"
        (wrong_identity / path.name).write_text(json.dumps(payload), encoding="utf-8")
    with pytest.raises(SpectralPipelineError, match="missing response"):
        run_spectral_pipeline(
            state,
            backend="precomputed",
            backend_config={"response_dir": str(wrong_identity)},
            request_id="req-precomputed",
            created_utc="2027-01-02T00:00:00Z",
        )

    # A response with matching identity but invalid constraint residual fails strict validation.
    bad_residual = tmp_path / "bad_residual"
    bad_residual.mkdir()
    for path in (source_dir / "records").glob("*.json"):
        payload = json.loads(path.read_text(encoding="utf-8"))
        if path.name == "record_0000_IR.json":
            payload["constraint_residuals"]["by_species_m3"]["ArI"] = 1.0e15
        (bad_residual / path.name).write_text(json.dumps(payload), encoding="utf-8")
    with pytest.raises(SpectralPipelineError, match="failed validation"):
        run_spectral_pipeline(
            state,
            backend="precomputed",
            backend_config={"response_dir": str(bad_residual)},
            request_id="req-precomputed",
            created_utc="2027-01-02T00:00:00Z",
        )

    # A response with tampered request hash is rejected/missing by identity matching.
    bad_hash = tmp_path / "bad_hash"
    bad_hash.mkdir()
    for path in (source_dir / "records").glob("*.json"):
        payload = json.loads(path.read_text(encoding="utf-8"))
        if path.name == "record_0000_IR.json":
            payload["request_content_sha256"] = "0" * 64
        (bad_hash / path.name).write_text(json.dumps(payload), encoding="utf-8")
    with pytest.raises(SpectralPipelineError, match="missing response"):
        run_spectral_pipeline(
            state,
            backend="precomputed",
            backend_config={"response_dir": str(bad_hash)},
            request_id="req-precomputed",
            created_utc="2027-01-02T00:00:00Z",
        )

    # NaN in a precomputed response is rejected at strict JSON load time.
    nan_file = tmp_path / "nan_response.json"
    nan_file.write_text(
        '{"request_id":"x","request_content_sha256":"y","request_record_index":0,"value":NaN}',
        encoding="utf-8",
    )
    with pytest.raises(SpectralPipelineError, match="non-finite JSON"):
        run_spectral_pipeline(
            state,
            backend="precomputed",
            backend_config={"response_paths": [str(nan_file)]},
            request_id="req-precomputed",
            created_utc="2027-01-02T00:00:00Z",
        )
    with pytest.raises(SpectralPipelineError, match="response_paths or response_dir"):
        run_spectral_pipeline(state, backend="precomputed", backend_config={})


def _write_dummy_consumer(directory: Path, *, name: str, template: Path | None, data: Path | None = None) -> Path:
    script = directory / name
    template_line = f"Path({str(template)!r})" if template is not None else "None"
    script.write_text(
        "\n".join(
            [
                "import json",
                "from pathlib import Path",
                "import sys",
                "out = None",
                "for i, arg in enumerate(sys.argv):",
                "    if arg == '--out' and i + 1 < len(sys.argv):",
                "        out = Path(sys.argv[i + 1])",
                "assert out is not None",
                "counter = Path(__file__).with_name('invocations.txt')",
                "count = int(counter.read_text()) if counter.exists() else 0",
                "counter.write_text(str(count + 1))",
                f"template_path = {template_line}",
                "payload = json.loads(template_path.read_text()) if template_path is not None else {}",
                "out.write_text(json.dumps(payload))",
                "",
            ]
        ),
        encoding="utf-8",
    )
    return script


def test_external_consumer_backend_cache_and_failure_handling(tmp_path: Path):
    state = _periodic_state()
    contract_dir = tmp_path / "contract"
    run_spectral_pipeline(
        state,
        backend="contract_test",
        request_id="req-external",
        created_utc="2027-01-02T00:00:00Z",
        time_indices=[0],
        zone_ids=["IR"],
        output_dir=contract_dir,
    )
    response = json.loads((contract_dir / "records" / "record_0000_IR.json").read_text(encoding="utf-8"))
    response.pop("contract_test_backend", None)
    response.pop("physical_spectrum", None)
    response["consumer"] = "dummy_external_test_consumer"
    response["consumer_note"] = "Synthetic test fixture emulating external consumer output (not physical)."
    response["applicability"]["contract_test_backend"] = False
    response["applicability"]["physical_spectrum"] = True
    response["applicability"]["warnings"] = [
        "validity domain not declared by synthetic external test fixture"
    ]
    template = tmp_path / "template.json"
    template.write_text(json.dumps(response), encoding="utf-8")
    script = _write_dummy_consumer(tmp_path, name="dummy_consumer.py", template=template)
    cache_dir = tmp_path / "cache"
    options = {
        "python_executable": sys.executable,
        "asset_root": str(tmp_path),
        "consumer_script": str(script),
        "model_id": response["model_id"],
        "temperature_policy": response["temperature_policy"],
        "min_nm": 300.0,
        "max_nm": 900.0,
        "los_m": 0.05,
        "target_tolerance": 1.0e-8,
        "timeout_s": 60.0,
        "cache_dir": str(cache_dir),
    }
    first = run_spectral_pipeline(
        state,
        backend="external_consumer",
        backend_config=options,
        request_id="req-external",
        created_utc="2027-01-02T00:00:00Z",
        time_indices=[0],
        zone_ids=["IR"],
        include_transitions=False,
    )
    assert first["validation"]["all_records_ok"] is True
    assert first["validation"]["n_records"] == 1
    assert first["backend"]["name"] == "external_consumer"
    assert first["backend"]["physical_spectrum"] is True
    assert first["backend"]["contract_test"] is False
    assert (tmp_path / "invocations.txt").read_text(encoding="utf-8") == "1"
    cache_files = list((cache_dir / "spectral_consumer_cache").glob("*.json"))
    assert len(cache_files) == 1

    second = run_spectral_pipeline(
        state,
        backend="external_consumer",
        backend_config=options,
        request_id="req-external",
        created_utc="2027-01-02T00:00:00Z",
        time_indices=[0],
        zone_ids=["IR"],
        include_transitions=False,
    )
    assert second["validation"]["all_records_ok"] is True
    assert (tmp_path / "invocations.txt").read_text(encoding="utf-8") == "1"
    assert second["aggregation"]["top_integrated_lines"] == first["aggregation"]["top_integrated_lines"]

    # Corrupt cache is regenerated by invoking the consumer again.
    cache_file = cache_files[0]
    cache_file.write_text('{"request_id": "broken"}', encoding="utf-8")
    third = run_spectral_pipeline(
        state,
        backend="external_consumer",
        backend_config=options,
        request_id="req-external",
        created_utc="2027-01-02T00:00:00Z",
        time_indices=[0],
        zone_ids=["IR"],
        include_transitions=False,
    )
    assert third["validation"]["all_records_ok"] is True
    assert (tmp_path / "invocations.txt").read_text(encoding="utf-8") == "2"

    with pytest.raises(SpectralPipelineError, match="python_executable"):
        run_spectral_pipeline(
            state,
            backend="external_consumer",
            backend_config={**options, "python_executable": str(tmp_path / "missing_python")},
            request_id="req-external",
            time_indices=[0],
            zone_ids=["IR"],
        )
    with pytest.raises(SpectralPipelineError, match="asset_root"):
        run_spectral_pipeline(
            state,
            backend="external_consumer",
            backend_config={**options, "asset_root": str(tmp_path / "missing_assets")},
            request_id="req-external",
            time_indices=[0],
            zone_ids=["IR"],
        )

    # Changing the external asset root produces a distinct cache entry/provenance key.
    other_assets = tmp_path / "other_assets"
    other_assets.mkdir()
    fourth = run_spectral_pipeline(
        state,
        backend="external_consumer",
        backend_config={**options, "asset_root": str(other_assets)},
        request_id="req-external",
        created_utc="2027-01-02T00:00:00Z",
        time_indices=[0],
        zone_ids=["IR"],
        include_transitions=False,
    )
    assert fourth["validation"]["all_records_ok"] is True
    assert (tmp_path / "invocations.txt").read_text(encoding="utf-8") == "3"
    assert len(list((cache_dir / "spectral_consumer_cache").glob("*.json"))) == 2

    failing_script = tmp_path / "failing_consumer.py"
    failing_script.write_text("import sys\nsys.stderr.write('simulated failure')\nsys.exit(7)\n", encoding="utf-8")
    failure_cache = tmp_path / "cache2"
    with pytest.raises(SpectralPipelineError, match="external consumer failed"):
        run_spectral_pipeline(
            state,
            backend="external_consumer",
            backend_config={**options, "consumer_script": str(failing_script), "cache_dir": str(failure_cache)},
            request_id="req-external",
            time_indices=[0],
            zone_ids=["IR"],
        )
    assert not list((failure_cache / "spectral_consumer_cache").glob("*.tmp"))
    assert not list((failure_cache / "spectral_consumer_cache").glob("*.json"))
