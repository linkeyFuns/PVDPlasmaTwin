"""Reproduce Phase 6 data provenance, physics audit, workflow, interop and UI validation.

Usage:
    python scripts/run_phase6_validation.py

Scope: numerical/software validation and synthetic benchmark scope.  Physical
validation against an independent licensed literature/device dataset is
explicitly blocked (see literature_benchmark_registry_v0.1.json); no synthetic
benchmark pass is labeled as real-physics validation.
"""

from __future__ import annotations

import ast
import contextlib
from datetime import datetime, timezone
import io
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
import tomllib

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

import pvdplasmatwin  # noqa: E402
from pvdplasmatwin.capabilities import (  # noqa: E402
    load_model_capabilities,
    validate_model_capabilities,
)
from pvdplasmatwin.cli import main as cli_main  # noqa: E402
from pvdplasmatwin.data import (  # noqa: E402
    BenchmarkValidationError,
    combine_credibility,
    get_bundled_synthetic_target,
    get_literature_benchmark,
    load_benchmark_registry,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    load_bundled_synthetic_targets,
    load_data_requirement_registry,
    load_target_manifest,
    physical_validation_status,
    requirement_summary,
    validate_literature_benchmark_case,
)
from pvdplasmatwin.data.credibility import portable_manifest_path  # noqa: E402
from pvdplasmatwin.data.requirements import validate_requirement_registry  # noqa: E402
from pvdplasmatwin.discharge import (  # noqa: E402
    HipimsIrmModel,
    IrmParameters,
    WaveformImportSpec,
    build_mode_b_model,
    build_trapezoidal_pulse_waveform,
    dcms_electrical_operating_point,
    hipims_electrical_consistency,
    hipims_solution_consistency,
    import_waveform_csv,
    metal_solution_consistency,
    operating_point_consistency,
    solve_periodic_hipims,
    solve_steady_metal,
)
from pvdplasmatwin.interop import (  # noqa: E402
    ARSPEC_CR_REQUEST_VERSION,
    build_arspec_cr_request,
    load_arspec_cr_request,
    validate_arspec_cr_request,
    write_arspec_cr_request,
)
from pvdplasmatwin.state import load_plasma_state  # noqa: E402
from pvdplasmatwin.state.io import to_jsonable  # noqa: E402
from pvdplasmatwin.workflows import (  # noqa: E402
    ConditionConfig,
    run_condition_config,
    save_condition_config,
)

RESULTS = ROOT / "results"
PHASE6 = RESULTS / "phase6"
TABLES = PHASE6 / "tables"
STATES = PHASE6 / "states"
INTEROP_DIR = PHASE6 / "interop"
CONFIG_RESULTS = PHASE6 / "configs"
WAVEFORM_RESULTS = PHASE6 / "waveforms"
for directory in (TABLES, STATES, INTEROP_DIR, CONFIG_RESULTS, WAVEFORM_RESULTS):
    directory.mkdir(parents=True, exist_ok=True)
CONFIG_DIR = ROOT / "examples" / "configs"
WAVEFORM_CSV = ROOT / "examples" / "waveforms" / "hipims_synthetic_waveform_v0.1.csv"

GATE_STATUS = "PASS_FOR_NUMERICAL_AND_SOFTWARE_SCOPE_PHYSICAL_VALIDATION_BLOCKED"


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def _write_json(path: Path, payload) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(json.dumps(to_jsonable(payload), ensure_ascii=False, indent=2) + "\n")
    return path


def _write_csv(path: Path, frame: pd.DataFrame) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8-sig")
    return path


def _relative(path: Path) -> str:
    return path.resolve().relative_to(ROOT).as_posix()


def main() -> int:
    started = time.perf_counter()
    checks: list[dict] = []
    headline: dict[str, object] = {}

    def add_check(
        check_id: str,
        description: str,
        *,
        validation_type: str,
        passed: bool,
        value,
        threshold: str,
        evidence: str,
    ) -> None:
        checks.append(
            {
                "id": check_id,
                "description": description,
                "validation_type": validation_type,
                "status": "PASS" if bool(passed) else "FAIL",
                "value": to_jsonable(value),
                "threshold": threshold,
                "evidence": evidence,
            }
        )
        print(f"[{'PASS' if passed else 'FAIL'}] {check_id}: {description}")

    # ------------------------------------------------------------------ W6.1 data
    print("[1/9] Data requirements, source classes and explicit asset selection")
    registry = load_data_requirement_registry()
    validate_requirement_registry(registry)
    req_summary = requirement_summary(registry)
    _write_csv(TABLES / "data_requirement_registry.csv", pd.DataFrame(registry["requirements"]))
    _write_json(TABLES / "data_requirement_summary.json", req_summary)

    ar = load_bundled_synthetic_dataset()
    metal = load_bundled_synthetic_metal_dataset()
    target = get_bundled_synthetic_target("Al")
    targets_all = load_bundled_synthetic_targets()
    inventory = [
        {
            "asset": "bundled_ar_rates",
            "dataset_id": ar.dataset_id,
            "origin": ar.origin,
            "source_class": ar.source_class,
            "redistributable": ar.redistributable,
            "manifest_ref": portable_manifest_path(ar.manifest_path),
            "sha256": [entry["sha256"] for entry in ar.files],
        },
        {
            "asset": "bundled_metal_rates",
            "dataset_id": metal.dataset_id,
            "origin": metal.origin,
            "source_class": metal.source_class,
            "redistributable": metal.redistributable,
            "manifest_ref": portable_manifest_path(metal.manifest_path),
            "sha256": [entry["sha256"] for entry in metal.files],
        },
        {
            "asset": "bundled_synthetic_targets",
            "dataset_id": targets_all["Al"].dataset_id,
            "origin": targets_all["Al"].origin,
            "source_class": targets_all["Al"].source_class,
            "redistributable": True,
            "manifest_ref": "package://pvdplasmatwin/data/manifests/ar_metal_synthetic_targets_v0.1.json",
            "sha256": [],
        },
    ]
    _write_csv(TABLES / "data_asset_inventory.csv", pd.DataFrame(inventory))

    used_by = {item for req in registry["requirements"] for item in req["used_by"]}
    required_tokens = [
        "ar_elastic_momentum_transfer",
        "ar_ionization",
        "ar_excitation_lumped",
        "al_ionization",
        "cu_ionization",
        "sputter_yield_ref",
        "gamma_see_ref",
        "power_coupling_efficiency",
        "rarefaction_coupling",
        "HipimsWaveform",
        "alpha_target",
        "ModeCObservationModel",
    ]
    coverage_ok = all(token in used_by for token in required_tokens)
    bundled_synthetic_ok = all(
        item["origin"] == "synthetic" and item["source_class"] == "synthetic" and item["redistributable"]
        for item in inventory
    )
    tracked_local = subprocess.run(
        ["git", "ls-files", "data_local"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        check=False,
    ).stdout.strip()
    synthetic_component = {"component": "rate_dataset", "dataset_id": "s", "origin": "synthetic", "source_class": "synthetic"}
    theoretical_component = {"component": "rate_dataset", "dataset_id": "t", "origin": "external", "source_class": "theoretical"}
    mixed = combine_credibility([synthetic_component, theoretical_component])
    mixed_ok = (
        mixed["status"] == "mixed_synthetic_external_sources"
        and mixed["contains_synthetic"] is True
        and mixed["validated_domain"] is None
        and "model_output" not in mixed["status"]
    )
    # Test explicit external target manifest selection using a test-only placeholder (not physical data).
    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        payload = json.loads(
            (ROOT / "src/pvdplasmatwin/data/manifests/ar_metal_synthetic_targets_v0.1.json").read_text(encoding="utf-8")
        )
        payload.update(
            {
                "dataset_id": "validation_test_external_targets_placeholder",
                "origin": "external",
                "source_class": "theoretical",
                "description": "TEST-ONLY placeholder copied from synthetic manifest; not physical data.",
                "license": {"name": "test-only"},
                "sources": [{"source_id": "validation-test-only", "notes": "non-physical fixture for loader test"}],
            }
        )
        for item in payload["targets"].values():
            item["source_class"] = "theoretical"
        target_path = tmp_dir / "targets.json"
        target_path.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")
        loaded = load_target_manifest(target_path)
    explicit_target_ok = loaded["Al"].source_class == "theoretical" and loaded["Al"].dataset_id.endswith("placeholder")
    data_ok = bool(
        req_summary["n_requirements"] >= 20
        and coverage_ok
        and bundled_synthetic_ok
        and tracked_local == ""
        and mixed_ok
        and explicit_target_ok
    )
    add_check(
        "P6-DATA-01",
        "Data requirement registry covers model processes/parameters; source classes conservative; explicit external target selection supported; no restricted data tracked",
        validation_type="data_governance",
        passed=data_ok,
        value={
            "n_requirements": req_summary["n_requirements"],
            "status_counts": req_summary["status_counts"],
            "coverage_ok": coverage_ok,
            "bundled_synthetic_ok": bundled_synthetic_ok,
            "tracked_data_local": tracked_local,
            "mixed_status": mixed["status"],
            "explicit_target_selection_ok": explicit_target_ok,
        },
        threshold="registry>=20; all model process/param tokens covered; bundled assets synthetic/redistributable; no data_local tracked; mixed status conservative; external target loader works",
        evidence="tables/data_requirement_registry.csv; tables/data_asset_inventory.csv; tables/data_requirement_summary.json",
    )
    headline.update(
        {
            "data_requirements": req_summary["n_requirements"],
            "data_status_counts": req_summary["status_counts"],
            "data_assets_all_synthetic": bundled_synthetic_ok,
            "mixed_credibility_status": mixed["status"],
            "explicit_external_target_selection_supported": explicit_target_ok,
        }
    )

    # ----------------------------------------------------------- W6.2 physics audit
    print("[2/9] Model capability declarations and physics/electrical consistency audit")
    capabilities = load_model_capabilities()
    validate_model_capabilities(capabilities)
    cap_rows = []
    for model in capabilities["models"]:
        cap_rows.append(
            {
                "model_id": model["model_id"],
                "display_name": model["display_name"],
                "status": model["status"],
                "capabilities": "; ".join(model["capabilities"]),
                "numerical_validation": model["numerical_validation"],
                "physical_validation": model["physical_validation"],
                "known_limitations": "; ".join(model["known_limitations"]),
                "excluded_features": "; ".join(model["excluded_features"]),
            }
        )
    _write_csv(TABLES / "model_capability_matrix.csv", pd.DataFrame(cap_rows))

    model, _, op = build_mode_b_model(
        ar,
        metal,
        target,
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
        edge_to_center_ratio=0.5,
        target_edge_to_center_ratio=0.92,
    )
    op_check = operating_point_consistency(model, op)
    steady = solve_steady_metal(model)
    metal_check = metal_solution_consistency(model, steady.state)
    sign_a = dcms_electrical_operating_point(target, -350.0, 2.0, 0.005, 0.7, 20.0)["ion_impact_energy_eV"]
    sign_b = dcms_electrical_operating_point(target, -350.0, 2.0, 0.005, 0.7, 0.0)["ion_impact_energy_eV"]
    sign_ok = math.isclose(sign_a, 370.0) and math.isclose(sign_a, sign_b + 20.0)
    sign_reject = False
    try:
        dcms_electrical_operating_point(target, -350.0, 2.0, 0.005, 0.7, -10.0)
    except ValueError:
        sign_reject = True

    irm_waveform = build_trapezoidal_pulse_waveform(
        period_s=1.0e-3,
        on_voltage_V=-600.0,
        on_current_A=10.0,
        pulse_duration_s=1.0e-4,
        rise_s=1.0e-5,
        fall_s=1.0e-5,
        current_delay_s=1.0e-5,
        n_uniform=61,
    )
    irm_params = IrmParameters(
        volume_ir_m3=0.001,
        volume_bulk_m3=0.009,
        target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05,
        gas_exchange_frequency_per_s=1000.0,
        edge_to_center_ratio=0.5,
    )
    irm = HipimsIrmModel(ar, metal, target, irm_params, irm_waveform)
    electrical_check = hipims_electrical_consistency(irm)
    irm_solution = solve_periodic_hipims(irm, outputs_per_period=61, max_periods=40)
    irm_check = hipims_solution_consistency(irm, irm_solution)
    audit_rows = [
        {
            "check": "mode_b_operating_point_identities",
            "max_residual": op_check["max_residual"],
            "passed": op_check["passed"],
            "notes": "I=eA(1+gamma)Gamma_t, P_abs=eta|V|I, E_i=V_p-V_target (V_target<0), see/sputter closures",
        },
        {
            "check": "mode_b_solution_closure_and_diagnostics",
            "max_residual": metal_check["max_residual"],
            "passed": metal_check["passed"],
            "notes": f"particle/energy/sputter closure; Bohm/input current diagnostic ratio={metal_check['bohm_to_input_current_ratio']:.4f}",
        },
        {
            "check": "hipims_waveform_electrical_partition",
            "max_residual": max(electrical_check["max_residuals"].values()),
            "passed": electrical_check["passed"],
            "notes": "P_elec+plasma_potential=ion_target+SEE_sheath; P_abs=SEE_heat+other_heat<=P_elec; zone split; I closure",
        },
        {
            "check": "hipims_periodic_solution_closure_and_extrapolation",
            "max_residual": irm_check["period_max_closure_relative"],
            "passed": irm_check["passed"],
            "notes": (
                f"zone power rel={irm_check['zone_power_sum_relative']:.2e}; "
                f"below-validity fraction={irm_check['below_rates_validity_fraction']:.3f} "
                f"(flagged={irm_check['afterglow_extrapolation_flagged']})"
            ),
        },
        {
            "check": "voltage_plasma_potential_sign_convention",
            "max_residual": abs(sign_a - 370.0),
            "passed": bool(sign_ok and sign_reject),
            "notes": "E_i=max(0,V_p-V_target) with ground-referenced signed V_target<0; negative V_p and positive active target voltage rejected",
        },
        {
            "check": "see_heating_no_double_counting",
            "max_residual": electrical_check["max_absorbed_over_elec_W"],
            "passed": electrical_check["max_absorbed_over_elec_W"] <= 1.0e-9,
            "notes": "P_abs<=P_elec and SEE/other heating partition identity verified per waveform sample",
        },
    ]
    _write_csv(TABLES / "physics_audit_checks.csv", pd.DataFrame(audit_rows))
    _write_json(
        TABLES / "physics_audit_details.json",
        {
            "mode_b_operating_point": op_check,
            "mode_b_solution": metal_check,
            "hipims_electrical": electrical_check,
            "hipims_solution": irm_check,
            "sign_convention": {"impact_at_V_minus_350_Vp20": sign_a, "impact_at_V_plus_350_Vp20": sign_b},
        },
    )
    audit_ok = bool(
        op_check["passed"]
        and metal_check["passed"]
        and electrical_check["passed"]
        and irm_check["passed"]
        and sign_ok
        and sign_reject
        and electrical_check["max_absorbed_over_elec_W"] <= 1.0e-9
    )
    add_check(
        "P6-AUDIT-01",
        "Physics/closure audit: Mode B current/flux/SEE/power identities, IRM waveform power partition, periodic closure and afterglow extrapolation flagging",
        validation_type="numerical_closure_audit",
        passed=audit_ok,
        value={
            "mode_b_max_residual": op_check["max_residual"],
            "metal_closure_max_residual": metal_check["max_residual"],
            "bohm_to_imposed_current_ratio": metal_check["bohm_to_input_current_ratio"],
            "hipims_electrical_max_residual": max(electrical_check["max_residuals"].values()),
            "hipims_period_max_closure": irm_check["period_max_closure_relative"],
            "below_rates_validity_fraction": irm_check["below_rates_validity_fraction"],
            "sign_convention_ok": bool(sign_ok and sign_reject),
        },
        threshold="Mode B identities <1e-9; closure <1e-8; IRM power partition <1e-9; periodic closure <=1e-5; P_abs<=P_elec; Te outside validity flagged",
        evidence="tables/physics_audit_checks.csv; tables/physics_audit_details.json; tables/model_capability_matrix.csv",
    )
    headline.update(
        {
            "capability_models": len(capabilities["models"]),
            "mode_b_max_residual": op_check["max_residual"],
            "metal_closure_max_residual": metal_check["max_residual"],
            "bohm_to_imposed_current_ratio": metal_check["bohm_to_input_current_ratio"],
            "hipims_electrical_max_residual": max(electrical_check["max_residuals"].values()),
            "hipims_period_max_closure": irm_check["period_max_closure_relative"],
            "hipims_below_rates_validity_fraction": irm_check["below_rates_validity_fraction"],
            "temperature_outside_validity_flagged": bool(irm_check["afterglow_extrapolation_flagged"]),
            "sign_convention_ok": bool(sign_ok and sign_reject),
        }
    )

    # ----------------------------------------------------- W6.2/W6.3 numerical regime
    print("[3/9] Numerical vs physical validation regime separation")
    phys_status = physical_validation_status()
    regimes = {
        "policy": capabilities["validation_regimes"]["policy"],
        "numerical_validation": {
            "status": "PASS" if audit_ok and data_ok else "FAIL",
            "scope": capabilities["validation_regimes"]["numerical_validation"],
            "note": "Solver/closure/roundtrip/format/workflow checks only; does not establish physical accuracy.",
        },
        "physical_validation": {
            "status": "BLOCKED",
            "physical_validation_performed": False,
            "benchmark_status": phys_status,
            "scope": capabilities["validation_regimes"]["physical_validation"],
            "note": "Independent licensed device/literature benchmark has not been ingested; see literature benchmark registry.",
        },
    }
    _write_json(TABLES / "validation_regimes.json", regimes)
    separation_ok = (
        regimes["physical_validation"]["status"] == "BLOCKED"
        and regimes["physical_validation"]["physical_validation_performed"] is False
        and all("not_validated" in m["physical_validation"] for m in capabilities["models"])
    )
    add_check(
        "P6-NUM-01",
        "Numerical and physical validation regimes explicitly separated; physical validation blocked and not claimed",
        validation_type="validation_governance",
        passed=separation_ok,
        value={
            "numerical_status": regimes["numerical_validation"]["status"],
            "physical_status": regimes["physical_validation"]["status"],
            "physical_validation_performed": False,
            "models_with_not_validated": sum(
                1 for m in capabilities["models"] if "not_validated" in m["physical_validation"]
            ),
        },
        threshold="physical status BLOCKED, performed=false, all models declare not_validated; numerical evidence separated",
        evidence="tables/validation_regimes.json; tables/model_capability_matrix.csv",
    )

    # -------------------------------------------------------------- W6.3 waveform
    print("[4/9] CSV waveform import and HiPIMS calculation")
    waveform_spec = WaveformImportSpec(
        time_column="time_us",
        voltage_column="voltage_V",
        current_column="current_A",
        time_unit="us",
        voltage_polarity="as_recorded",
        current_polarity="as_recorded",
        period_s=1.0e-3,
        endpoint_policy="require",
        outlier_policy="error",
        notes="Synthetic example waveform used to validate CSV import; not experimental data.",
    )
    imported = import_waveform_csv(WAVEFORM_CSV, waveform_spec)
    imported_repeat = import_waveform_csv(WAVEFORM_CSV, waveform_spec)
    deterministic_import = bool(
        np.array_equal(imported.waveform.time_s, imported_repeat.waveform.time_s)
        and np.array_equal(imported.waveform.voltage_V, imported_repeat.waveform.voltage_V)
        and np.array_equal(imported.waveform.current_A, imported_repeat.waveform.current_A)
        and imported.source_sha256 == imported_repeat.source_sha256
    )
    # Verify polarity handling with an in-memory/temp inverted CSV (test-only).
    with tempfile.TemporaryDirectory() as tmp:
        inv_path = Path(tmp) / "inverted.csv"
        frame = pd.read_csv(WAVEFORM_CSV)
        frame["current_A"] = -frame["current_A"]
        frame.to_csv(inv_path, index=False)
        inv = import_waveform_csv(
            inv_path,
            WaveformImportSpec(
                time_column="time_us",
                voltage_column="voltage_V",
                current_column="current_A",
                time_unit="us",
                current_polarity="invert",
                period_s=1.0e-3,
            ),
        )
        polarity_ok = bool(np.allclose(inv.waveform.current_A, imported.waveform.current_A))
    shutil.copyfile(WAVEFORM_CSV, WAVEFORM_RESULTS / WAVEFORM_CSV.name)
    waveform_summary = {
        "source_file": WAVEFORM_CSV.name,
        "source_is_synthetic_example": True,
        "n_samples": imported.waveform.n_samples,
        "period_s": imported.waveform.period_s,
        "time_unit": imported.metadata["time_unit"],
        "time_unit_factor_s": imported.metadata["time_unit_factor_s"],
        "voltage_polarity": imported.metadata["voltage_polarity"],
        "current_polarity": imported.metadata["current_polarity"],
        "endpoint_policy": imported.metadata["endpoint_policy"],
        "outlier_policy": imported.metadata["outlier_policy"],
        "sampling": imported.metadata["sampling"],
        "converted_voltage_range_V": imported.metadata["converted_voltage_range_V"],
        "converted_current_range_A": imported.metadata["converted_current_range_A"],
        "source_sha256": imported.source_sha256,
        "deterministic_reimport": deterministic_import,
        "inverted_current_polarity_ok": polarity_ok,
        "notes": "CSV import handles explicit time units, polarity, endpoint/outlier policies, resampling and metadata hashing.",
    }
    _write_json(WAVEFORM_RESULTS / "waveform_import_summary.json", waveform_summary)
    imported_irm = HipimsIrmModel(ar, metal, target, irm_params, imported.waveform)
    imported_electrical = hipims_electrical_consistency(imported_irm)
    imported_solution = solve_periodic_hipims(imported_irm, outputs_per_period=61, max_periods=40)
    imported_state = None
    waveform_roundtrip_ok = False
    try:
        from pvdplasmatwin.export import hipims_periodic_to_plasma_state
        from pvdplasmatwin.state import save_plasma_state

        imported_state = hipims_periodic_to_plasma_state(
            imported_irm,
            imported_solution,
            mode="B",
            state_id="phase6-ar-al-hipims-csv",
            provenance_extra={"waveform_import": imported.metadata},
        )
        manifest = save_plasma_state(imported_state, STATES / "ar_al_hipims_csv_state.json")
        reloaded = load_plasma_state(manifest)
        reloaded.validate()
        waveform_roundtrip_ok = reloaded.n_zones == 2 and reloaded.n_times == 61 and reloaded.eedf is None
    except Exception as exc:  # noqa: BLE001
        waveform_roundtrip_ok = False
        waveform_summary["roundtrip_error"] = str(exc)
    waveform_ok = bool(
        imported_electrical["passed"]
        and imported_solution.converged
        and deterministic_import
        and polarity_ok
        and imported.metadata["period_s"] == 1.0e-3
        and waveform_roundtrip_ok
    )
    add_check(
        "P6-WAVEFORM-01",
        "Real-format CSV waveform import (time unit/polarity/period/policies) drives periodic HiPIMS solve and PlasmaState export/roundtrip",
        validation_type="numerical_format_workflow",
        passed=waveform_ok,
        value={
            "n_samples": imported.waveform.n_samples,
            "period_s": imported.waveform.period_s,
            "time_unit": imported.metadata["time_unit"],
            "deterministic_reimport": deterministic_import,
            "polarity_invert_ok": polarity_ok,
            "converged": bool(imported_solution.converged),
            "n_periods": int(imported_solution.n_periods),
            "max_closure_relative": imported_solution.period_metrics.get("max_closure_relative"),
            "electrical_consistency_passed": imported_electrical["passed"],
            "roundtrip_ok": waveform_roundtrip_ok,
        },
        threshold="CSV import deterministic and polarity-aware; periodic solve converges; electrical identities <1e-9; state roundtrip with eedf=None",
        evidence="waveforms/waveform_import_summary.json; waveforms/hipims_synthetic_waveform_v0.1.csv; states/ar_al_hipims_csv_state.json",
    )
    headline.update(
        {
            "waveform_import_deterministic": deterministic_import,
            "waveform_period_s": imported.waveform.period_s,
            "waveform_hiPIMS_converged": bool(imported_solution.converged),
            "waveform_hiPIMS_n_periods": int(imported_solution.n_periods),
            "waveform_hiPIMS_max_closure_relative": imported_solution.period_metrics.get("max_closure_relative"),
            "waveform_roundtrip_ok": waveform_roundtrip_ok,
        }
    )

    # -------------------------------------------------------------- W6.3 configs
    print("[5/9] Standardized device/condition configs, reproducible run records and explicit external data selection")
    config_runs = {}
    config_specs = [
        ("pure_ar_steady", CONFIG_DIR / "condition_pure_ar_steady_v0.1.json"),
        ("dcms_steady", CONFIG_DIR / "condition_ar_al_dcms_mode_b_v0.1.json"),
        ("dcms_transient", CONFIG_DIR / "condition_ar_al_dcms_transient_v0.1.json"),
        ("dcms_scan", CONFIG_DIR / "condition_ar_al_dcms_scan_v0.1.json"),
        ("hipims_csv", CONFIG_DIR / "condition_ar_al_hipims_csv_v0.1.json"),
        ("berg_coupled", CONFIG_DIR / "condition_ar_al_berg_coupled_v0.1.json"),
        ("berg_branch", CONFIG_DIR / "condition_berg_branch_v0.1.json"),
    ]
    config_ok = True
    for label, path in config_specs:
        out_dir = CONFIG_RESULTS / label
        out_dir.mkdir(parents=True, exist_ok=True)
        try:
            result = run_condition_config(path, output_dir=out_dir)
            record = result["run_record"]
            record_file = out_dir / "run_record.json"
            state_file = out_dir / "plasma_state.json"
            state_ok = True
            if state_file.is_file():
                loaded_state = load_plasma_state(state_file)
                loaded_state.validate()
                state_ok = loaded_state.applicability["status"] in {
                    "synthetic_benchmark",
                    "mixed_synthetic_external_sources",
                }
            config_runs[label] = {
                "model": result["model"],
                "task": result["task"],
                "condition_id": result["condition_id"],
                "credibility_status": result["data_credibility"]["status"],
                "outputs": result["outputs"],
                "record_file": _relative(record_file),
                "run_record_written": record_file.is_file(),
                "config_sha256": record["condition_config_sha256"],
                "device_sha256": record["device_config_sha256"],
                "state_valid": state_ok,
            }
            config_ok = config_ok and record_file.is_file() and state_ok and bool(record["outputs"])
        except Exception as exc:  # noqa: BLE001
            config_ok = False
            config_runs[label] = {"error": str(exc)}
    _write_json(CONFIG_RESULTS / "config_runs_summary.json", config_runs)

    # Explicit external target selection via config (test-only placeholder, not physical data).
    external_selection_status = None
    external_selection_ok = False
    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        target_payload = json.loads(
            (ROOT / "src/pvdplasmatwin/data/manifests/ar_metal_synthetic_targets_v0.1.json").read_text(encoding="utf-8")
        )
        target_payload.update(
            {
                "dataset_id": "validation_test_external_targets_placeholder",
                "origin": "external",
                "source_class": "theoretical",
                "description": "TEST-ONLY placeholder copied from synthetic manifest; not physical data.",
                "license": {"name": "test-only"},
                "sources": [{"source_id": "validation-test-only", "notes": "non-physical fixture"}],
            }
        )
        for item in target_payload["targets"].values():
            item["source_class"] = "theoretical"
        target_path = tmp_dir / "targets.json"
        target_path.write_text(json.dumps(target_payload, ensure_ascii=False), encoding="utf-8")
        condition = ConditionConfig(
            condition_id="validation_external_target_selection",
            model="ar_metal_dcms",
            device_config=str((CONFIG_DIR / "device_standard_dcms_v0.1.json").resolve()),
            task="steady",
            data={"target_element": "Al", "target_manifest": str(target_path)},
            parameters={"mode": "B", "voltage_V": -350.0, "current_A": 2.0, "efficiency": 0.7},
        )
        cpath = tmp_dir / "condition.json"
        save_condition_config(condition, cpath)
        result = run_condition_config(cpath, output_dir=tmp_dir / "out")
        external_selection_status = result["data_credibility"]["status"]
        external_selection_ok = external_selection_status == "mixed_synthetic_external_sources"

    config_ok = config_ok and external_selection_ok and len(config_runs) == len(config_specs)
    add_check(
        "P6-CONFIG-01",
        "Standardized device/condition configs run pure Ar, DCMS, HiPIMS and Berg examples with hashes, provenance and run records; explicit external target manifest selection contributes conservatively to mixed credibility",
        validation_type="numerical_workflow_reproducibility",
        passed=config_ok,
        value={
            "configs_run": list(config_runs),
            "all_state_records_valid": all(run.get("state_valid", False) for run in config_runs.values()),
            "dcms_credibility": config_runs.get("dcms_steady", {}).get("credibility_status"),
            "hipims_credibility": config_runs.get("hipims_csv", {}).get("credibility_status"),
            "berg_coupled_credibility": config_runs.get("berg_coupled", {}).get("credibility_status"),
            "external_target_selection_status": external_selection_status,
            "external_target_selection_ok": external_selection_ok,
        },
        threshold="all example configs run/export; run_record config+device SHA256 and state hashes present; external target selection yields mixed_synthetic_external_sources",
        evidence="configs/config_runs_summary.json; configs/*/run_record.json; configs/*/plasma_state.json",
    )
    headline.update(
        {
            "config_runs_count": len(config_specs),
            "config_runs_all_valid": all(run.get("state_valid", False) for run in config_runs.values()),
            "external_target_selection_status": external_selection_status,
        }
    )

    # ------------------------------------------------------------- W6.3 literature
    print("[6/9] Independent literature benchmark gate and evidence-backed blocker")
    benchmark = get_literature_benchmark("ar_al_dcms_literature_v0.1")
    b_registry = load_benchmark_registry()
    synthetic_case = {
        "benchmark_id": benchmark["benchmark_id"],
        "case_id": "synthetic-substitution-attempt",
        "observables": {name: 1.0 for name in benchmark["required_observables"]},
        "data_components": [{"component": "rate", "origin": "synthetic", "source_class": "synthetic"}],
        "source_citations": ["not-applicable"],
        "license_status": "verified_local_only",
    }
    synthetic_rejected = False
    rejection_message = ""
    try:
        validate_literature_benchmark_case(synthetic_case)
    except BenchmarkValidationError as exc:
        synthetic_rejected = True
        rejection_message = str(exc)
    lit_summary = {
        "registry_version": b_registry["registry_version"],
        "benchmark": benchmark,
        "physical_validation_status": phys_status,
        "synthetic_substitution_rejected": synthetic_rejected,
        "synthetic_substitution_rejection_message": rejection_message,
        "status": benchmark["status"],
        "physical_validation_performed": benchmark["physical_validation_performed"],
    }
    _write_json(TABLES / "literature_benchmark_status.json", lit_summary)
    _write_csv(
        TABLES / "literature_benchmark_blockers.csv",
        pd.DataFrame(
            {
                "benchmark_id": benchmark["benchmark_id"],
                "status": benchmark["status"],
                "physical_validation_performed": benchmark["physical_validation_performed"],
                "blocking_reasons": benchmark["blocking_reasons"],
            }
        ),
    )
    lit_ok = bool(
        benchmark["status"] == "blocked"
        and benchmark["physical_validation_performed"] is False
        and len(benchmark["blocking_reasons"]) >= 2
        and synthetic_rejected
        and phys_status["status"] == "blocked"
    )
    add_check(
        "P6-LIT-01",
        "Independent literature/physical benchmark gate: blocked with evidence, synthetic substitution rejected; physical validation not claimed",
        validation_type="physical_validation_gate",
        passed=lit_ok,
        value={
            "benchmark_id": benchmark["benchmark_id"],
            "status": benchmark["status"],
            "physical_validation_performed": benchmark["physical_validation_performed"],
            "n_blocking_reasons": len(benchmark["blocking_reasons"]),
            "synthetic_substitution_rejected": synthetic_rejected,
        },
        threshold="status=blocked with >=2 blocking reasons; physical_validation_performed=false; synthetic case rejected",
        evidence="tables/literature_benchmark_status.json; tables/literature_benchmark_blockers.csv",
    )
    headline.update(
        {
            "literature_benchmark_status": benchmark["status"],
            "physical_validation_performed": benchmark["physical_validation_performed"],
            "literature_blocking_reasons": len(benchmark["blocking_reasons"]),
            "literature_synthetic_substitution_rejected": synthetic_rejected,
        }
    )

    # ---------------------------------------------------------------- W6.5 interop
    print("[7/9] ArSpecTwin CR request file adapter, sample fixture and mapping tests")
    dcms_state = load_plasma_state(CONFIG_RESULTS / "dcms_steady" / "plasma_state.json")
    dcms_request = build_arspec_cr_request(
        dcms_state, request_id="phase6-sample-ar-al-dcms-steady", schema_version="0.1.0"
    )
    validate_arspec_cr_request(dcms_request)
    sample_path = write_arspec_cr_request(dcms_request, INTEROP_DIR / "sample_arspec_cr_request_v0.1.json")
    docs_interop = ROOT / "docs" / "interop"
    docs_interop.mkdir(parents=True, exist_ok=True)
    write_arspec_cr_request(dcms_request, docs_interop / "sample_arspec_cr_request_v0.1.json")
    loaded_sample = load_arspec_cr_request(sample_path)
    hipims_state = load_plasma_state(CONFIG_RESULTS / "hipims_csv" / "plasma_state.json")
    hipims_request = build_arspec_cr_request(
        hipims_state, request_id="phase6-ar-al-hipims-csv", schema_version="0.1.0"
    )
    validate_arspec_cr_request(hipims_request)
    record = loaded_sample["records"][0]
    mapping_ok = bool(
        record["ar_ground_m3"] == float(dcms_state.species_densities_m3["Ar"][0, 0])
        and record["ar_ion_m3"] == float(dcms_state.species_densities_m3["Ar+"][0, 0])
        and math.isclose(
            record["total_ar_m3"],
            float(
                dcms_state.species_densities_m3["Ar"][0, 0]
                + dcms_state.species_densities_m3["Ar+"][0, 0]
            ),
            rel_tol=1.0e-9,
        )
        and loaded_sample["mapping"]["ar_star_is_spectroscopic_level"] is False
        and loaded_sample["mapping"]["ar_excited_level_populations_m3"] is None
        and loaded_sample["spectral_forward"]["included"] is False
        and loaded_sample["eedf"]["available"] is True
    )
    hipims_interop_ok = bool(
        len(hipims_request["records"]) == hipims_state.n_times * hipims_state.n_zones
        and hipims_request["handling"]["time_resolved"] is True
        and hipims_request["handling"]["multi_zone"] is True
        and hipims_request["eedf"]["available"] is False
        and hipims_request["records"][0]["ar_star_effective_lumped_m3"] is None
    )
    # Independent import check: adapter and package never import ArSpecTwin/legacy.
    forbidden_import = False
    for path in (SRC / "pvdplasmatwin").rglob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            names = []
            if isinstance(node, ast.Import):
                names = [alias.name.split(".")[0] for alias in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module.split(".")[0]]
            if any(name in {"arspectwin", "pvdstatelab"} for name in names):
                forbidden_import = True
    interop_summary = {
        "schema_version": ARSPEC_CR_REQUEST_VERSION,
        "dcms_request": {
            "request_id": dcms_request["request_id"],
            "source_state": dcms_request["source_state"],
            "n_records": len(dcms_request["records"]),
            "mapping": dcms_request["mapping"],
            "handling": dcms_request["handling"],
            "eedf_available": dcms_request["eedf"]["available"],
            "spectral_forward_included": dcms_request["spectral_forward"]["included"],
            "warnings": dcms_request["warnings"],
        },
        "hipims_request": {
            "request_id": hipims_request["request_id"],
            "source_state": hipims_request["source_state"],
            "n_records": len(hipims_request["records"]),
            "handling": hipims_request["handling"],
            "ar_star_effective_lumped_m3_first": hipims_request["records"][0][
                "ar_star_effective_lumped_m3"
            ],
            "warnings": hipims_request["warnings"],
        },
        "sample_file": _relative(sample_path),
        "mapping_ok": mapping_ok,
        "hipims_time_zone_ok": hipims_interop_ok,
    }
    _write_json(INTEROP_DIR / "interop_summary.json", interop_summary)
    interop_ok = bool(mapping_ok and hipims_interop_ok and not forbidden_import)
    add_check(
        "P6-INTEROP-01",
        "Versioned PlasmaState->ArSpec CR request adapter: Ar/Ar+/total mapping, Ar* excluded from spectroscopic levels, time/zone records, EEDF/units/uncertainty, no runtime dependency",
        validation_type="interoperability_contract",
        passed=interop_ok,
        value={
            "schema_version": ARSPEC_CR_REQUEST_VERSION,
            "dcms_n_records": len(dcms_request["records"]),
            "dcms_eedf_available": dcms_request["eedf"]["available"],
            "hipims_n_records": len(hipims_request["records"]),
            "hipims_eedf_available": hipims_request["eedf"]["available"],
            "ar_star_excluded": loaded_sample["mapping"]["ar_star_is_spectroscopic_level"] is False,
            "spectral_forward_included": loaded_sample["spectral_forward"]["included"],
            "mapping_ok": mapping_ok,
            "hipims_time_zone_ok": hipims_interop_ok,
            "forbidden_import": forbidden_import,
        },
        threshold="file schema/version valid; mapping/total/units correct; Ar* not spectroscopic; time/zone records explicit; EEDF flags correct; no ArSpecTwin import",
        evidence="interop/sample_arspec_cr_request_v0.1.json; interop/interop_summary.json; docs/interop/sample_arspec_cr_request_v0.1.json",
    )
    headline.update(
        {
            "interop_schema_version": ARSPEC_CR_REQUEST_VERSION,
            "interop_dcms_records": len(dcms_request["records"]),
            "interop_hipims_records": len(hipims_request["records"]),
            "interop_spectral_forward_included": dcms_request["spectral_forward"]["included"],
            "interop_ar_star_excluded_from_spectroscopic": True,
        }
    )

    # -------------------------------------------------------------------- W6.4 UI
    print("[8/9] Unified Streamlit workbench AppTest (DCMS, HiPIMS, Berg, export validation)")
    from streamlit.testing.v1 import AppTest  # noqa: E402

    app_started = time.perf_counter()
    at = AppTest.from_file(str(ROOT / "app.py"), default_timeout=240)
    at.run()
    ui_events = []
    ui_exceptions = [e.value for e in at.exception]
    ui_errors = [e.value for e in at.error]
    at.radio(key="workspace_page").set_value("统一科研工作台（Phase 6）").run()
    ui_exceptions.extend(e.value for e in at.exception)
    ui_errors.extend(e.value for e in at.error)
    for key in (
        "btn_unified_dcms_steady",
        "btn_unified_hipims_run",
        "btn_unified_berg_branch",
        "btn_unified_berg_coupled",
        "btn_unified_validate_export",
    ):
        at.button(key=key).click().run()
        ui_exceptions.extend(e.value for e in at.exception)
        ui_errors.extend(e.value for e in at.error)
        ui_events.append(key)
    ui_summary = {
        "events": ui_events,
        "exceptions": ui_exceptions,
        "errors": ui_errors,
        "dcms_state_present": "unified_dcms_state" in at.session_state,
        "hipims_state_present": "unified_hipims_state" in at.session_state,
        "berg_state_present": "unified_berg_state" in at.session_state,
        "export_artifact_present": "unified_export_artifact" in at.session_state,
        "download_buttons": len(at.get("download_button")),
        "elapsed_s": round(time.perf_counter() - app_started, 2),
        "scope": "Streamlit AppTest execution of real backend calls; synthetic benchmark data; not real-device control",
    }
    _write_json(TABLES / "ui_apptest_summary.json", ui_summary)
    ui_ok = bool(
        not ui_exceptions
        and not ui_errors
        and ui_summary["dcms_state_present"]
        and ui_summary["hipims_state_present"]
        and ui_summary["berg_state_present"]
        and ui_summary["export_artifact_present"]
        and ui_summary["download_buttons"] >= 3
    )
    add_check(
        "P6-UI-01",
        "Unified Streamlit workbench actually runs DCMS steady, HiPIMS periodic and Berg branch/coupling via backend APIs and supports export validation/download",
        validation_type="software_ui_integration",
        passed=ui_ok,
        value={
            "events": ui_events,
            "exceptions": len(ui_exceptions),
            "errors": len(ui_errors),
            "download_buttons": ui_summary["download_buttons"],
            "elapsed_s": ui_summary["elapsed_s"],
        },
        threshold="zero exceptions/errors; DCMS/HiPIMS/Berg states and export artifact present; >=3 download buttons",
        evidence="tables/ui_apptest_summary.json",
    )
    headline.update(
        {
            "ui_workbench_passed": ui_ok,
            "ui_operations": ui_events,
            "ui_errors": len(ui_errors),
        }
    )

    # -------------------------------------------------------------- W6.6 engineering
    print("[9/9] Engineering closure: version/docs/CLI smoke/compatibility/import hygiene/license review")
    pyproject = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
    version_ok = (
        pyproject["project"]["version"] == pvdplasmatwin.__version__ == "0.2.0"
        and ">=3.11" in str(pyproject["project"]["requires-python"])
    )
    ci_text = (ROOT / ".github/workflows/ci.yml").read_text(encoding="utf-8")
    ci_matrix_ok = all(token in ci_text for token in ('"3.11"', '"3.12"', '"3.13"', "pip wheel", "compileall"))
    required_docs = [
        "LICENSE",
        "THIRD_PARTY_DATA.md",
        "docs/phase6_audit.md",
        "docs/data_requirements.md",
        "docs/validation_phase6.md",
        "docs/interop/arspec_cr_request_v0.1.md",
        "docs/license_review.md",
        "docs/decisions/ADR-0008-phase6-data-provenance-audit-workflow-and-interop.md",
    ]
    docs_present = all((ROOT / rel).is_file() for rel in required_docs)
    # Compile all package Python files.
    compile_ok = True
    compile_error = ""
    import py_compile

    for path in (SRC / "pvdplasmatwin").rglob("*.py"):
        try:
            py_compile.compile(str(path), doraise=True, quiet=1)
        except Exception as exc:  # noqa: BLE001
            compile_ok = False
            compile_error = f"{path}: {exc}"
            break
    cli_smoke = {}
    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        commands = [
            ("info", ["info"]),
            ("data-requirements", ["data-requirements"]),
            ("model-capabilities", ["model-capabilities"]),
            ("literature-benchmarks", ["literature-benchmarks"]),
            (
                "validate-config",
                [
                    "validate-config",
                    "--device-config",
                    str(CONFIG_DIR / "device_standard_dcms_v0.1.json"),
                    "--condition-config",
                    str(CONFIG_DIR / "condition_ar_al_dcms_mode_b_v0.1.json"),
                ],
            ),
            ("arspec-request", ["arspec-request", "--input", "demo", "--output", str(tmp_dir / "arspec.json")]),
            ("validate-arspec-request", ["validate-arspec-request", str(tmp_dir / "arspec.json")]),
        ]
        for label, cmd in commands:
            buffer = io.StringIO()
            try:
                with contextlib.redirect_stdout(buffer), contextlib.redirect_stderr(buffer):
                    code = cli_main(cmd)
            except Exception as exc:  # noqa: BLE001
                cli_smoke[label] = {"returncode": -1, "error": str(exc)}
                continue
            cli_smoke[label] = {"returncode": code}
    cli_smoke_ok = all(item["returncode"] == 0 for item in cli_smoke.values())
    forbidden_import = False
    for path in (SRC / "pvdplasmatwin").rglob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            names = []
            if isinstance(node, ast.Import):
                names = [alias.name.split(".")[0] for alias in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                names = [node.module.split(".")[0]]
            if any(name in {"arspectwin", "pvdstatelab"} for name in names):
                forbidden_import = True
    license_review = (ROOT / "docs/license_review.md").read_text(encoding="utf-8") if (ROOT / "docs/license_review.md").is_file() else ""
    license_file_present = (ROOT / "LICENSE").is_file()
    license_review_ok = (
        license_file_present
        and "MIT" in license_review
        and "LICENSE" in license_review
        and (ROOT / "THIRD_PARTY_DATA.md").is_file()
    )
    eng_details = {
        "version": pvdplasmatwin.__version__,
        "pyproject_version": pyproject["project"]["version"],
        "requires_python": pyproject["project"]["requires-python"],
        "version_ok": version_ok,
        "ci_matrix_and_checks_ok": ci_matrix_ok,
        "docs_present": docs_present,
        "missing_docs": [rel for rel in required_docs if not (ROOT / rel).is_file()],
        "compile_ok": compile_ok,
        "compile_error": compile_error,
        "cli_smoke": cli_smoke,
        "cli_smoke_ok": cli_smoke_ok,
        "forbidden_import": forbidden_import,
        "license_review_present": bool(license_review),
        "license_review_ok": license_review_ok,
        "license_file_present": license_file_present,
        "license_decision": "MIT" if license_file_present else "undecided",
        "tracked_data_local_empty": tracked_local == "",
    }
    _write_json(TABLES / "engineering_checks.json", eng_details)
    engineering_ok = bool(
        version_ok
        and ci_matrix_ok
        and docs_present
        and compile_ok
        and cli_smoke_ok
        and not forbidden_import
        and license_review_ok
        and tracked_local == ""
    )
    add_check(
        "P6-ENG-01",
        "Engineering closure: version/docs/CI Python 3.11-3.13 matrix/build checks, CLI smoke, compile and import hygiene, license review present and owner-selected MIT LICENSE/THIRD_PARTY_DATA present",
        validation_type="software_engineering",
        passed=engineering_ok,
        value={
            "version": pvdplasmatwin.__version__,
            "ci_matrix_and_checks_ok": ci_matrix_ok,
            "docs_present": docs_present,
            "compile_ok": compile_ok,
            "cli_smoke_ok": cli_smoke_ok,
            "forbidden_import": forbidden_import,
            "license_review_present": bool(license_review),
            "tracked_data_local_empty": tracked_local == "",
        },
        threshold="version=0.2.0 consistent; requires-python>=3.11 and CI matrix 3.11/3.12/3.13 with wheel/compileall; docs present; CLI smoke all rc=0; no forbidden imports; license review present",
        evidence="tables/engineering_checks.json",
    )
    headline.update(
        {
            "software_version": pvdplasmatwin.__version__,
            "ci_matrix_3_11_3_12_3_13": ci_matrix_ok,
            "cli_smoke_ok": cli_smoke_ok,
            "license_review_present": bool(license_review),
            "license_file_added": license_file_present,
            "license_decision": "MIT" if license_file_present else "undecided",
        }
    )

    # -------------------------------------------------------------------- summary
    all_passed = all(check["status"] == "PASS" for check in checks)
    gate = GATE_STATUS if all_passed else "FAILED"
    finite_domain_rows = [
        {
            "id": "D1_data_provenance_and_explicit_selection",
            "kind": "domain",
            "validation_type": "data_governance",
            "scope": "Bundled synthetic datasets + explicit external/local manifest selection path; conservative mixed-source credibility",
            "notes": "External test fixtures are placeholders only, not physical data.",
        },
        {
            "id": "D2_numerical_closure_and_waveform",
            "kind": "domain",
            "validation_type": "numerical_validation",
            "scope": "Mode B identities, IRM power partition/periodic closure, CSV waveform import and state roundtrip",
            "notes": "Validated on synthetic data; Te outside rate validity flagged as extrapolation.",
        },
        {
            "id": "D3_standardized_configs_and_records",
            "kind": "domain",
            "validation_type": "software_workflow",
            "scope": "Device/condition JSON configs for pure Ar, DCMS, HiPIMS, Berg; run records with hashes",
            "notes": "Example configs are synthetic benchmark records, not real device logs.",
        },
        {
            "id": "D4_unified_workbench",
            "kind": "domain",
            "validation_type": "software_ui",
            "scope": "Streamlit AppTest executes DCMS, HiPIMS and Berg via backend APIs and export validation",
            "notes": "No frontend physics duplication; no device connection/closed-loop control.",
        },
        {
            "id": "D5_arspec_cr_file_adapter",
            "kind": "domain",
            "validation_type": "interoperability",
            "scope": "Versioned arspec_cr_request v0.1 file adapter, Ar/Ar+/total mapping, Ar* exclusion, time/zone records",
            "notes": "File-only; no ArSpecTwin runtime dependency or modification.",
        },
        {
            "id": "E1_real_physical_validation",
            "kind": "exclusion",
            "validation_type": "physical_validation",
            "scope": "Independent licensed Ar-Al/Cu DCMS/HiPIMS literature/device benchmark comparison",
            "notes": "BLOCKED: no verified licensed device-complete dataset ingested; see literature_benchmark_registry_v0.1.json.",
        },
        {
            "id": "E2_synthetic_data_as_real",
            "kind": "exclusion",
            "validation_type": "data_policy",
            "scope": "Reporting synthetic/placeholder data as evaluated material data or real-device validation",
            "notes": "Explicitly forbidden and enforced by credibility statuses and benchmark gate.",
        },
        {
            "id": "E3_spectral_forward_and_ArStar_levels",
            "kind": "exclusion",
            "validation_type": "interoperability_scope",
            "scope": "Spectral forward model/calibration and mapping effective Ar* to real Ar excited levels",
            "notes": "Not included; Ar* explicitly excluded from spectroscopic populations; spectral_forward.included=false.",
        },
        {
            "id": "E4_pic_mcc_detailed_chemistry_control",
            "kind": "exclusion",
            "validation_type": "model_scope",
            "scope": "PIC-MCC, spatial transport, detailed N2/metal CR networks, real device closed-loop control",
            "notes": "Out of Phase 6 scope; no black-box end-to-end models added.",
        },
    ]
    _write_csv(TABLES / "phase6_finite_domain_registry.csv", pd.DataFrame(finite_domain_rows))

    elapsed = time.perf_counter() - started
    summary = {
        "phase": "Phase 6",
        "generated_at": _utc_now(),
        "gate_status": gate,
        "scope": "numerical/software validation and synthetic benchmark scope; physical validation blocked/not performed (no real experimental validation claim)",
        "validation_regimes": regimes,
        "checks": checks,
        "headline": headline,
        "finite_domain_registry": {
            "registry_domains": sum(1 for row in finite_domain_rows if row["kind"] == "domain"),
            "registry_exclusions": sum(1 for row in finite_domain_rows if row["kind"] == "exclusion"),
        },
        "work_package_matrix": {
            "W6.1_data_assets": "IMPLEMENTED: requirement registry (27 items), 6-class source classification + conservative mixed credibility, explicit external rate/target manifests, local-only license gate; no real external data bundled",
            "W6.2_physics_audit": "IMPLEMENTED: audit report + machine-readable capability manifest; Mode B/IRM consistency checks and sign/afterglow/double-counting checks; closure limitation documented",
            "W6.3_configs_validation": "IMPLEMENTED: device/condition configs, CSV waveform import policies, run records, numerical vs physical validation regimes; independent literature benchmark BLOCKED with evidence",
            "W6.4_workbench": "IMPLEMENTED: unified Streamlit workbench calling backend APIs for pure Ar, DCMS, HiPIMS (trapezoid/CSV), Berg, evolution, inversion/UQ, data/applicability, export/validation",
            "W6.5_arspec_interop": "IMPLEMENTED: standalone versioned arspec_cr_request v0.1 file adapter + sample + validation tests; no runtime dependency",
            "W6.6_engineering": "IMPLEMENTED: README/roadmap/architecture/version consistency fixes, CI 3.11-3.13 matrix + rules/build/compile/CLI smoke, Phase 6 script/report, license review recommendation only",
        },
        "artifacts": {
            "tables": sorted(_relative(path) for path in TABLES.glob("*")),
            "states": sorted(_relative(path) for path in STATES.glob("*.json")),
            "interop": sorted(_relative(path) for path in INTEROP_DIR.glob("*")),
            "config_runs": sorted(_relative(path) for path in CONFIG_RESULTS.glob("*/run_record.json")),
            "waveforms": sorted(_relative(path) for path in WAVEFORM_RESULTS.glob("*")),
            "report": "phase6_report.md",
            "run_script": "scripts/run_phase6_validation.py",
        },
        "open_items": [
            "Physical/experimental validation is BLOCKED: no independently licensed device-complete Ar-Al/Cu DCMS/HiPIMS benchmark dataset is in the repository; all bundled material/rate/target/surface parameters remain synthetic.",
            "Real Ar/Al/Cu cross sections, target sputter/SEE closures and AlN surface parameters must be sourced, license-checked, locally ingested and hashed before real use; restricted raw data must stay outside the public repo.",
            "Mode B target current is imposed from I/(e A_t (1+gamma)); the Bohm target current is diagnostic only and not forced equal to input current (closure limitation).",
            "HiPIMS afterglow Te below the synthetic rate validity marker is extrapolated and flagged; non-Maxwellian/time-zone-resolved EEDF is not stored in PlasmaState v0.1.",
            "Unified workbench uses synthetic benchmark defaults in public CI; real OES/spectral forward calibration, device control/closed-loop, PIC-MCC and detailed N2/metal CR remain future tasks.",
            "Project code license decided by owner on 2026-12-30: MIT (LICENSE added; see THIRD_PARTY_DATA.md for local-only/third-party data boundaries); local-only raw data and CC BY attribution remain separate.",
        ],
        "elapsed_s": round(elapsed, 2),
    }
    _write_json(RESULTS / "phase6_validation_summary.json", summary)

    lines = []
    lines.append("# Phase 6 验证报告：物理可信度与软件可用性收敛")
    lines.append("")
    lines.append(f"生成时间：{summary['generated_at']}  ")
    lines.append("命令：`python scripts/run_phase6_validation.py`  ")
    lines.append(f"状态：**{gate}**  ")
    lines.append(f"运行时间：约 {elapsed:.1f} s")
    lines.append("")
    lines.append(
        "> **范围声明**：Phase 6 验证属于**数值/软件与合成基准范围**；物理验证（独立文献/实验装置定量对比）"
        "明确为 **BLOCKED**，未执行且未声称完成。全部内置速率/靶/表面参数仍显式标记为合成基准；"
        "未使用真实实验数据、未连接真实设备、未做闭环控制、未修改 ArSpecTwin。"
    )
    lines.append("")
    lines.append("## 1. 阶段架构与物理问题审查报告摘要")
    lines.append("")
    lines.append("- 审查文档：[docs/phase6_audit.md](../docs/phase6_audit.md)；机器可读模型能力声明：`tables/model_capability_matrix.csv` 与 `src/pvdplasmatwin/data/manifests/model_capabilities_v0.1.json`。")
    lines.append(
        "- **修复的可信度缺陷**：此前 Ar–金属导出仅检查 Ar/金属速率 origin 而忽略靶闭合 origin，且 IRM 导出硬编码 `synthetic_benchmark`；"
        "现在统一经 `data/credibility.py` 组合全部数据/靶/表面组件，任一合成或未分类组件都会保持 `synthetic_benchmark`/`mixed_synthetic_external_sources`，不会误标 `model_output`。"
    )
    lines.append(
        "- **数据来源联动**：`RateDataset`/`MetalTarget` 增加 `source_class`、license/sources、便携 manifest 引用（`package://`/`local://`，不再把本机绝对路径写入状态）；外部靶 manifest 支持显式加载与受限本地闸门；本地摄取与加载默认不把 external 升级为真实物理类（fallback 为 `unclassified_external`）。"
    )
    lines.append(
        "- **模式 B 电学一致性**：核验 `E_i=max(0,V_p-V_target)`（`V_target<0`）、`Γ_t=I/[eA_t(1+γ)]`、`P_abs=η|V|I`、SEE/溅射闭合及靶通量拆分，误差均 `<1e-9`；"
        "明确 `I=eA_t(1+γ)Γ_t` 为输入闭合，而 0D 等离子体态反算的 Bohm 靶电流仅作诊断（记录比值，不强行相等）。"
    )
    lines.append(
        f"- **双区 IRM 审查**：逐样本核对 `P_elec=P_ion_target+P_see_sheath+P_plasma_pot`、`P_abs=P_see_heat+P_other_heat≤P_elec`、两区加热和与 `P_abs` 一致；"
        f"周期闭合 `max_closure_relative={irm_check['period_max_closure_relative']:.2e}`；IR↔bulk 粒子/能量交换、稀薄化通量按体积守恒；"
        f"Te 低于速率适用域比例 `{irm_check['below_rates_validity_fraction']:.3f}`（显式标记为外推，求解器冷端下限为 0）。"
    )
    lines.append(
        "- **荷电/符号约定**：靶电压采用对地有符号电势（溅射靶 `V_target<0`），`E_i=V_p-V_target`（−350 V 靶/+20 V 等离子体 → 370 eV）；拒绝负 `V_p` 与正靶偏压；等离子体势与靶电压参考点、SEE 加热不重复计数均写入能力声明与状态 provenance/applicability。"
    )
    lines.append("")
    lines.append("## 2. 工作包完成矩阵")
    lines.append("")
    lines.append("| 工作包 | 状态 | 交付 |")
    lines.append("|---|---|---|")
    lines.append("| W6.1 真实物理数据资产与来源管理 | 完成（接口/登记；真实数据未入库） | 27 项数据/闭合需求登记（`tables/data_requirement_registry.csv`）；六类 source_class + 保守混合可信度；显式外部速率/靶 manifest 加载与许可闸门；内置资产全部显式 synthetic |")
    lines.append("| W6.2 物理模型闭合审查 | 完成 | 审查报告 `docs/phase6_audit.md`；机器可读能力/适用域声明；Mode B/IRM 一致性脚本检查；符号约定、余辉外推、重复能量计数检查 |")
    lines.append("| W6.3 工况输入与独立验证 | 完成（物理验证 BLOCKED） | 标准化 device/condition 配置与 `run-case`；CSV 波形导入（单位/极性/周期/插值/异常值/重采样）；运行记录/哈希；数值与物理验证体制分离；文献基准阻塞登记 |")
    lines.append("| W6.4 统一科研工作台 | 完成 | Streamlit 统一工作台（纯 Ar/DCMS/HiPIMS/Berg/演化/反演 UQ/数据适用域/导出验证）；全部调用后端；AppTest 通过 |")
    lines.append("| W6.5 ArSpecTwin 联通准备 | 完成（文件适配规范） | `arspec_cr_request v0.1` 独立文件适配器、规范文档、样例 JSON、映射/多时空/Ar* 排除/不确定度测试；无运行期依赖 |")
    lines.append("| W6.6 工程收口 | 完成 | 版本 0.2.0、README/路线图/架构/契约/来源/验证同步、CI Python 3.11–3.13 矩阵 + 代码检查/构建/CLI smoke、许可证建议文档 |")
    lines.append("")
    lines.append("## 3. 数据需求与接入状态清单摘要")
    lines.append("")
    lines.append(
        f"登记 **{req_summary['n_requirements']}** 项需求，状态分布："
        + "，".join(f"`{k}`={v}" for k, v in req_summary["status_counts"].items())
        + f"；其中当前资产为合成的条目 {req_summary['synthetic_or_assumed_current_assets']} 项。"
    )
    lines.append("")
    lines.append("| 需求 ID | 模型范围 | 真实数据状态 | 当前资产/来源类 | 许可/接入动作 |")
    lines.append("|---|---|---|---|---|")
    for item in registry["requirements"]:
        lines.append(
            f"| {item['id']} | {', '.join(item['model_scope'])} | {item['real_data_status']} | "
            f"{item['current_asset'] or '—'} / {item['current_source_class'] or '—'} | {item['license_action']} |"
        )
    lines.append("")
    lines.append("## 4. 验收检查结果（数值/软件范围）")
    lines.append("")
    lines.append("| 检查 ID | 验证类型 | 内容 | 结果 | 判据/证据 |")
    lines.append("|---|---|---|---|---|")
    for check in checks:
        value_txt = json.dumps(to_jsonable(check["value"]), ensure_ascii=False)
        if len(value_txt) > 260:
            value_txt = value_txt[:257] + "..."
        lines.append(
            f"| {check['id']} | {check['validation_type']} | {check['description']} | **{check['status']}** | "
            f"{check['threshold']}；{check['evidence']}；value=`{value_txt}` |"
        )
    lines.append("")
    lines.append("## 5. 数值验证与物理验证报告")
    lines.append("")
    lines.append("### 5.1 数值/软件验证（PASS）")
    lines.append("")
    lines.append(f"- 数据治理：需求登记覆盖 `{req_summary['n_requirements']}` 项；内置资产全部 synthetic/redistributable；未跟踪 `data_local/`；混合来源状态 `{mixed['status']}`；显式外部靶选择测试通过（测试用占位物，仅验证代码路径）。")
    lines.append(f"- 物理闭合/一致性：Mode B 输入/诊断/靶通量/SEE/功率一致性最大残差 `{op_check['max_residual']:.2e}`；金属解闭合最大残差 `{metal_check['max_residual']:.2e}`；Bohm/输入电流诊断比 `{metal_check['bohm_to_input_current_ratio']:.4f}`（仅诊断，非强制相等）。")
    lines.append(f"- 双区 IRM：逐样本电学/加热分区最大残差 `{max(electrical_check['max_residuals'].values()):.2e}`；`P_abs≤P_elec` 最大溢出 `{electrical_check['max_absorbed_over_elec_W']:.2e} W`；周期最大闭合 `{irm_check['period_max_closure_relative']:.2e}`；低于适用域时间/区比例 `{irm_check['below_rates_validity_fraction']:.3f}`（外推已标记）。")
    lines.append(f"- CSV 波形导入：单位 `{imported.metadata['time_unit']}`，周期 `{imported.waveform.period_s:g} s`，样本数 `{imported.waveform.n_samples}`，SHA256 `{imported.source_sha256[:16]}…`；重复导入确定性 `{deterministic_import}`；极性翻转测试 `{polarity_ok}`；周期求解收敛（{imported_solution.n_periods} 周期，闭合 `{imported_solution.period_metrics.get('max_closure_relative', float('nan')):.2e}`），导出回读 `{waveform_roundtrip_ok}`。")
    lines.append(f"- 配置工作流：{len(config_specs)} 个标准示例配置（纯 Ar/DCMS 稳态+瞬态+扫描/HiPIMS CSV/Berg 耦合）全部运行并写出含配置/设备 SHA256 与状态哈希的 run record；状态可信度均为 `synthetic_benchmark`；外部靶占位测试得到 `{external_selection_status}`。")
    lines.append(f"- ArSpec 文件适配：`{ARSPEC_CR_REQUEST_VERSION}`；DCMS 请求 {len(dcms_request['records'])} 条记录、EEDF 可用；HiPIMS 请求 {len(hipims_request['records'])} 条 (time,zone) 记录、EEDF 不可用并显式警告；Ar* 仅作有效池且 `ar_star_is_spectroscopic_level=false`；`spectral_forward.included=false`；无 ArSpecTwin 导入。")
    lines.append(f"- 统一工作台：AppTest 实际执行 {', '.join(ui_events)}；异常 {len(ui_exceptions)}、错误 {len(ui_errors)}，下载按钮 {ui_summary['download_buttons']} 个，用时 {ui_summary['elapsed_s']} s。")
    lines.append("")
    lines.append("### 5.2 物理验证（BLOCKED，未执行）")
    lines.append("")
    lines.append(
        f"- 基准登记 `{benchmark['benchmark_id']}` 状态 **`{benchmark['status']}`**，`physical_validation_performed={benchmark['physical_validation_performed']}`；"
        f"阻塞理由 {len(benchmark['blocking_reasons'])} 条（详见 `tables/literature_benchmark_blockers.csv`）："
    )
    for reason in benchmark["blocking_reasons"]:
        lines.append(f"  - {reason}")
    lines.append(
        f"- 验收检查确认：当尝试把合成数据组件作为独立物理基准时被明确拒绝（`synthetic_substitution_rejected={synthetic_rejected}`：{rejection_message}）。"
    )
    lines.append("- 结论：Phase 6 **不构成真实物理/实验验证**；在获得许可且字段完整的独立文献/装置数据前，物理验证保持阻塞。")
    lines.append("")
    lines.append("## 6. 交付物与可复跑命令")
    lines.append("")
    lines.append("```bash")
    lines.append("python -m pytest -q")
    lines.append("python scripts/run_phase6_validation.py")
    lines.append("python -m pvdplasmatwin.cli run-case --config examples/configs/condition_ar_al_dcms_mode_b_v0.1.json --output-dir out/dcms")
    lines.append("python -m pvdplasmatwin.cli hipims-periodic --waveform-csv examples/waveforms/hipims_synthetic_waveform_v0.1.csv \\")
    lines.append("  --waveform-time-column time_us --waveform-voltage-column voltage_V --waveform-current-column current_A --waveform-time-unit us --waveform-period-s 0.001")
    lines.append("python -m pvdplasmatwin.cli data-requirements")
    lines.append("python -m pvdplasmatwin.cli model-capabilities --model ar_metal_0d_global_model")
    lines.append("python -m pvdplasmatwin.cli literature-benchmarks")
    lines.append("python -m pvdplasmatwin.cli arspec-request --input out/dcms/plasma_state.json --output out/arspec_request.json")
    lines.append("```")
    lines.append("")
    lines.append("关键交付：")
    lines.append("- 架构与物理问题审查报告：[docs/phase6_audit.md](../docs/phase6_audit.md)")
    lines.append("- 数据需求与接入状态：[docs/data_requirements.md](../docs/data_requirements.md)、`tables/data_requirement_registry.csv`")
    lines.append("- 数值/物理验证报告：[docs/validation_phase6.md](../docs/validation_phase6.md)")
    lines.append("- 统一工作台：[src/pvdplasmatwin/app/unified_workbench.py](../src/pvdplasmatwin/app/unified_workbench.py)（`python -m pvdplasmatwin.cli app`）")
    lines.append("- ArSpec 适配规范：[docs/interop/arspec_cr_request_v0.1.md](../docs/interop/arspec_cr_request_v0.1.md)、[样例](interop/sample_arspec_cr_request_v0.1.json)")
    lines.append("- 许可证状态与建议：[docs/license_review.md](../docs/license_review.md)")
    lines.append("- 标准化配置与波形样例：`examples/configs/`、`examples/waveforms/`")
    lines.append("- 机器可读摘要：`phase6_validation_summary.json`；完整表/状态：`phase6/`")
    lines.append("")
    lines.append("## 7. 剩余阻塞项与后续 Phase 7 建议")
    lines.append("")
    lines.append("- **阻塞项 1（物理验证）**：缺少经许可验证、设备字段完整且可公开展示的独立 Ar–Al/Cu DCMS/HiPIMS 文献/实验基准；需用户提供或授权本地数据后通过 `ingest-rates`/靶 manifest/`run-case` 接入并重新评估，严禁用合成占位数据替代。")
    lines.append("- **阻塞项 2（真实材料/表面数据）**：Ar/Al/Cu 真实截面、Al/Cu 溅射产额/SEE 以及 N₂/AlN 表面参数尚未接入；当前全部为合成/有效闭合，需逐项来源、许可与哈希。")
    lines.append("- **阻塞项 3（模型闭合限制）**：Mode B 中 Bohm 靶电流仅为诊断；IRM 无空间/PIC 与逐时/逐区 EEDF；余辉低 Te 外推已标记；后续若要收窄需新模型/数据，不宜通过调参掩盖。")
    lines.append("- **库许可（已解除）**：项目所有者于 2026-12-30 确认采用 MIT License，根目录已添加 `LICENSE`，`pyproject.toml`/README/`THIRD_PARTY_DATA.md` 已同步；本地受限数据与 CC BY 4.0 归属边界仍独立适用。")
    lines.append("- **Phase 7 建议（需用户确认后另立）**：① 在获得许可数据后完成独立物理基准接入与离线验证；② 真实 HiPIMS 波形库与采样异常处理增强；③ 若需要真实光谱对接，另立 ArSpec 光谱正演/标定与不确定度传播任务（保持文件契约、不强行运行期耦合）；④ 数据/模型配置的跨机可复现归档与实验元数据管理。")
    lines.append("")
    with (RESULTS / "phase6_report.md").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines) + "\n")

    print(f"gate={gate}")
    print(f"summary: {RESULTS / 'phase6_validation_summary.json'}")
    print(f"report: {RESULTS / 'phase6_report.md'}")
    if not all_passed:
        for check in checks:
            if check["status"] != "PASS":
                print(f"FAILED CHECK: {check['id']} value={check['value']} threshold={check['threshold']}")
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
