"""Reproduce Phase 7 physical data ingestion, independent benchmarks and HiPIMS/interop validation.

Usage:
    python scripts/run_phase7_validation.py
    python scripts/run_phase7_validation.py --require-local-data

Raw external physical data are local-only (data_local/sources/, gitignored) and
must be prepared first with scripts/ingest_local_physical_data.py.  If local data
are absent, the script runs an interface/closeout-only smoke and reports the
local-data-dependent benchmarks as unavailable (CI regression mode).
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import warnings

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import root

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from pvdplasmatwin.cli import main as cli_main  # noqa: E402
from pvdplasmatwin.constants import (  # noqa: E402
    ARGON_MOLAR_MASS_KG_MOL,
    AVOGADRO_PER_MOL,
    ELECTRON_MASS_KG,
    ELEMENTARY_CHARGE_C,
    KB_J_PER_K,
)
from pvdplasmatwin.data import (  # noqa: E402
    get_bundled_synthetic_target,
    load_bundled_literature_targets,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    load_data_requirement_registry,
    load_rate_dataset,
    requirement_summary,
)
from pvdplasmatwin.data.credibility import assemble_model_credibility  # noqa: E402
from pvdplasmatwin.data.external import (  # noqa: E402
    build_lumped_excitation_process,
    parse_aladdin_ionization_html,
    parse_ieej_ar_file,
    parse_lxcat_cross_sections,
)
from pvdplasmatwin.discharge import (  # noqa: E402
    ArGlobalModel,
    ArGlobalParameters,
    HipimsIrmModel,
    IrmParameters,
    build_mode_b_model,
    build_trapezoidal_pulse_waveform,
    dcms_electrical_operating_point,
    hipims_electrical_consistency,
    metal_solution_consistency,
    operating_point_consistency,
    solve_periodic_hipims,
    solve_steady,
    solve_steady_metal,
)
from pvdplasmatwin.export import (  # noqa: E402
    hipims_periodic_to_plasma_state,
    metal_steady_to_plasma_state,
    steady_to_plasma_state,
)
from pvdplasmatwin.interop import (  # noqa: E402
    build_arspec_cr_request,
    load_arspec_cr_request,
    validate_arspec_cr_request,
    write_arspec_cr_request,
)
from pvdplasmatwin.state import load_plasma_state, save_plasma_state  # noqa: E402
from pvdplasmatwin.state.io import to_jsonable  # noqa: E402
from pvdplasmatwin.surface import (  # noqa: E402
    build_default_protocols,
    legacy_literature_o2_case,
    simulate_protocol,
)
from pvdplasmatwin.workflows import (  # noqa: E402
    run_condition_config,
)

RESULTS = ROOT / "results"
PHASE7 = RESULTS / "phase7"
TABLES = PHASE7 / "tables"
STATES = PHASE7 / "states"
INTEROP = PHASE7 / "interop"
CONFIGS = PHASE7 / "configs"
for directory in (TABLES, STATES, INTEROP, CONFIGS):
    directory.mkdir(parents=True, exist_ok=True)

LOCAL_SOURCE_MANIFEST = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "local_physical_sources_v0.1.json"
LOCAL_RATE_DIR = ROOT / "data_local" / "rates"
LOCAL_INGEST_REPORT = ROOT / "data_local" / "ingest_report_phase7.json"
LITERATURE_TARGET_MANIFEST = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_al_cu_literature_targets_v0.1.json"
LOCAL_CONFIG_DIR = ROOT / "examples" / "configs" / "local_only"

FULL_GATE = "PASS_FOR_NUMERICAL_AND_INDEPENDENT_MODULE_BENCHMARK_SCOPE_DEVICE_VALIDATION_BLOCKED"
INTERFACE_GATE = "PASS_FOR_INTERFACE_SCOPE_LOCAL_PHYSICAL_DATA_ABSENT"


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


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _rel(path: Path) -> str:
    try:
        return path.resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return path.name


# ---------------------------------------------------------------------------
# Independent numerical helpers (deliberately not using production integrators)
# ---------------------------------------------------------------------------


def _interp_loglog_manual(grid: np.ndarray, energy_eV: np.ndarray, sigma_m2: np.ndarray, threshold: float) -> np.ndarray:
    grid = np.asarray(grid, dtype=float)
    energy = np.asarray(energy_eV, dtype=float)
    sigma = np.asarray(sigma_m2, dtype=float)
    out = np.zeros_like(grid)
    pos = (sigma > 0.0) & (energy > 0.0)
    if int(np.sum(pos)) < 2:
        return out
    log_e = np.log(energy[pos])
    log_s = np.log(sigma[pos])
    lo = max(float(energy[0]), float(threshold))
    hi = float(energy[-1])
    mask = (grid >= lo) & (grid <= hi) & (grid > 0.0) & (grid >= float(threshold))
    if np.any(mask):
        vals = np.exp(np.interp(np.log(grid[mask]), log_e, log_s, left=-np.inf, right=-np.inf))
        out[mask] = np.where((grid[mask] >= lo) & (grid[mask] <= hi), vals, 0.0)
    return out


def _independent_maxwell_rate(
    energy_eV,
    sigma_m2,
    threshold_eV: float,
    te_eV: float,
    *,
    n_grid: int = 3000,
) -> float:
    energy = np.asarray(energy_eV, dtype=float)
    threshold = float(threshold_eV)
    e_max = max(30.0 * float(te_eV), threshold * 1.2 + 1.0e-6)
    table = energy[(energy >= threshold) & (energy <= e_max)]
    grid = np.unique(np.concatenate([np.linspace(threshold, e_max, int(n_grid)), table, np.array([threshold])]))
    grid = grid[(grid >= threshold) & (grid <= e_max)]
    sigma = _interp_loglog_manual(grid, energy, sigma_m2, threshold)
    f_eedf = 2.0 / math.sqrt(math.pi) * np.sqrt(np.maximum(grid, 0.0)) / te_eV**1.5 * np.exp(-grid / te_eV)
    speed = np.sqrt(2.0 * ELEMENTARY_CHARGE_C * grid / ELECTRON_MASS_KG)
    trapezoid = getattr(np, "trapezoid", None)
    if trapezoid is None:
        return float(np.trapz(sigma * speed * f_eedf, grid))
    return float(trapezoid(sigma * speed * f_eedf, grid))


def _clean_rate_process_payload(process) -> dict:
    return {
        "energy_eV": np.asarray(process.energy_eV, dtype=float),
        "cross_section_m2": np.asarray(process.cross_section_m2, dtype=float),
        "threshold_eV": float(process.threshold_eV),
    }


def _independent_pure_ar_solution(ieej_processes, ieej_rate_dataset) -> dict:
    parsed = ieej_processes
    elastic = [p for p in parsed if p.kind == "elastic_momentum_transfer"][0]
    ion = [p for p in parsed if p.kind == "ionization"][0]
    exc = [p for p in parsed if p.kind == "excitation_lumped"]
    lump = build_lumped_excitation_process(exc, reference_temperature_eV=3.0)
    params_prod = ArGlobalParameters(
        volume_m3=0.01,
        effective_wall_loss_area_m2=0.05,
        absorbed_power_W=200.0,
        gas_pressure_Pa=0.5,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=10.0,
        edge_to_center_ratio=1.0,
    )
    model = ArGlobalModel(ieej_rate_dataset, params_prod)
    steady = solve_steady(model)
    te0, n0, ng0 = steady.electron_temperature_eV, float(steady.state[0]), float(steady.state[1])
    p = params_prod
    n_res = p.reservoir_density_m3
    m_ar = ARGON_MOLAR_MASS_KG_MOL / AVOGADRO_PER_MOL
    alpha = 2.0 * ELECTRON_MASS_KG / m_ar
    ub_factor = math.sqrt(ELEMENTARY_CHARGE_C / m_ar)
    loss_iz = float(ion.threshold_eV)
    loss_exc = float(lump["energy_loss_eV"])
    cache: dict[float, tuple[float, float, float]] = {}

    def direct_rates(te: float) -> tuple[float, float, float]:
        key = round(float(te), 10)
        if key not in cache:
            cache[key] = (
                _independent_maxwell_rate(elastic.energy_eV, elastic.cross_section_m2, elastic.threshold_eV, te, n_grid=2500),
                _independent_maxwell_rate(lump["energy_eV"], lump["cross_section_m2"], lump["threshold_eV"], te, n_grid=2500),
                _independent_maxwell_rate(ion.energy_eV, ion.cross_section_m2, ion.threshold_eV, te, n_grid=2500),
            )
        return cache[key]

    def residual(x: np.ndarray) -> list[float]:
        n, n_g, te = np.exp(x)
        k_el, k_exc, k_iz = direct_rates(float(te))
        u_b = ub_factor * math.sqrt(te)
        nu_wall = p.edge_to_center_ratio * p.effective_wall_loss_area_m2 / p.volume_m3 * u_b
        eps_wall = p.wall_kinetic_energy_factor * te + p.wall_sheath_energy_eV
        source_e = k_iz * n * n_g
        wall_loss = nu_wall * n
        f_n = source_e - wall_loss
        f_g = p.gas_exchange_frequency_per_s * (n_res - n_g) - k_iz * n * n_g + wall_loss
        p_inelastic = ELEMENTARY_CHARGE_C * n * n_g * (k_iz * loss_iz + k_exc * loss_exc)
        p_elastic = alpha * k_el * n_g * (1.5 * n * ELEMENTARY_CHARGE_C * te)
        p_wall = nu_wall * n * ELEMENTARY_CHARGE_C * eps_wall
        f_w = p.absorbed_power_W / p.volume_m3 - (p_inelastic + p_elastic + p_wall)
        return [float(f_n / n), float(f_g / max(n_res, 1.0)), float(f_w / (p.absorbed_power_W / p.volume_m3))]

    solution = root(residual, np.log([n0, ng0, te0]), method="hybr", options={"xtol": 1.0e-9})
    n_i, n_g_i, te_i = np.exp(solution.x)
    return {
        "production_Te_eV": te0,
        "production_ne_m3": n0,
        "production_ng_m3": ng0,
        "independent_Te_eV": float(te_i),
        "independent_ne_m3": float(n_i),
        "independent_ng_m3": float(n_g_i),
        "relative_diff_Te": abs(float(te_i) / te0 - 1.0),
        "relative_diff_ne": abs(float(n_i) / n0 - 1.0),
        "relative_diff_ng": abs(float(n_g_i) / ng0 - 1.0),
        "independent_converged": bool(solution.success),
        "independent_max_residual": float(np.max(np.abs(solution.fun))),
    }


def _independent_berg_reference() -> dict:
    params = legacy_literature_o2_case()
    protocols, _ = build_default_protocols(params)
    protocol = protocols[0]
    prod = simulate_protocol(params, protocol, method="Radau", rtol=1.0e-10, atol=1.0e-12)
    y = np.asarray(prod.initial_state, dtype=float)

    def rhs(t: float, state: np.ndarray) -> np.ndarray:
        p_rg, theta_t, theta_s = float(state[0]), float(state[1]), float(state[2])
        q_sccm = float(protocol.q_of_t(t))
        q_pa = q_sccm * 101325.0 * 1.0e-6 / 60.0
        kappa = params.flux_coefficient_m2_s_pa * params.surface_rarefaction_factor
        gamma = kappa * p_rg
        phi = params.ion_flux_m2_s
        area_ratio = params.target_area_m2 / params.collector_area_m2
        z = params.stoichiometry_z
        kbt = KB_J_PER_K * params.gas_temperature_K
        consumption = kbt * gamma * (
            params.alpha_target * params.target_area_m2 * (1.0 - theta_t)
            + params.alpha_collector * params.collector_area_m2 * (1.0 - theta_s)
        )
        dp = (q_pa - params.pumping_speed_m3_s * p_rg - consumption) / params.chamber_volume_m3
        dtheta_t = (
            (2.0 / z) * params.alpha_target * gamma * (1.0 - theta_t)
            - phi * params.yield_compound * theta_t
        ) / params.site_density_target_m2
        dtheta_s = (
            (2.0 / z) * params.alpha_collector * gamma * (1.0 - theta_s)
            - area_ratio * phi * params.yield_metal * (1.0 - theta_t) * theta_s
            + area_ratio * phi * params.yield_compound * theta_t * (1.0 - theta_s)
        ) / params.site_density_collector_m2
        return np.array([dp, dtheta_t, dtheta_s], dtype=float)

    times = np.asarray(prod.time_s, dtype=float)
    indep = solve_ivp(
        rhs,
        (float(times[0]), float(times[-1])),
        y,
        t_eval=times,
        method="Radau",
        rtol=1.0e-11,
        atol=1.0e-13,
    )
    states = np.asarray(prod.states, dtype=float)
    max_abs = float(np.max(np.abs(states - indep.y.T)))
    max_rel = float(np.max(np.abs(states - indep.y.T) / np.maximum(np.abs(indep.y.T), 1.0e-12)))
    # Independent final deposition-flux formula check.
    final_state = states[-1]
    p_rg, theta_t, theta_s = (float(final_state[0]), float(final_state[1]), float(final_state[2]))
    kappa = params.flux_coefficient_m2_s_pa * params.surface_rarefaction_factor
    phi = params.ion_flux_m2_s
    collector_compound = (
        (params.target_area_m2 / params.collector_area_m2)
        * phi
        * params.yield_compound
        * theta_t
    )
    flux_rel = abs(
        collector_compound - float(prod.derived["collector_compound_deposition_flux_m2_s"][-1])
    ) / max(abs(collector_compound), 1.0e-30)
    return {
        "protocol": protocol.name,
        "independent_success": bool(indep.success),
        "production_success": bool(prod.success),
        "max_abs_state_error": max_abs,
        "max_rel_state_error": max_rel,
        "collector_compound_flux_relative_error": float(flux_rel),
        "kappa_used": kappa,
        "final_pressure_Pa": p_rg,
        "final_theta_target": theta_t,
        "final_theta_collector": theta_s,
    }


def _target_literature_checks() -> dict:
    targets = load_bundled_literature_targets()
    direct_formula = {
        "Al": {"a_ar": 0.0296, "b_ar": 0.512, "a_self": 0.1042, "b_self": 0.370},
        "Cu": {"a_ar": 0.1421, "b_ar": 0.468, "a_self": 0.0691, "b_self": 0.556},
    }
    rows = []
    max_rel_err = 0.0
    for element, target in targets.items():
        formula = direct_formula[element]
        for energy in (300.0, 500.0, 1000.0):
            formula_y = formula["a_ar"] * energy ** formula["b_ar"]
            code_y = target.sputter_yield(energy)
            rel = abs(code_y - formula_y) / formula_y
            max_rel_err = max(max_rel_err, rel)
            self_y = target.self_sputter_yield(energy)
            self_formula = formula["a_self"] * energy ** formula["b_self"]
            self_rel = abs(float(self_y) - self_formula) / self_formula
            max_rel_err = max(max_rel_err, self_rel)
            rows.append(
                {
                    "element": element,
                    "energy_eV": energy,
                    "ar_sputter_code": code_y,
                    "ar_sputter_literature": formula_y,
                    "ar_relative_error": rel,
                    "self_sputter_code": self_y,
                    "self_sputter_literature": self_formula,
                    "self_relative_error": self_rel,
                    "see_yield": target.secondary_electron_yield(energy),
                }
            )
    synthetic = get_bundled_synthetic_target("Al")
    synth_vs_lit = []
    for element in ("Al", "Cu"):
        lit = targets[element]
        synth = synthetic if element == "Al" else get_bundled_synthetic_target("Cu")
        for energy in (300.0, 500.0):
            y_lit = lit.sputter_yield(energy)
            y_synth = synth.sputter_yield(energy)
            synth_vs_lit.append(
                {
                    "element": element,
                    "energy_eV": energy,
                    "synthetic_yield": y_synth,
                    "literature_yield": y_lit,
                    "relative_difference": (y_synth - y_lit) / y_lit,
                }
            )
    ratios = {element: target.self_sputter_yield_ratio(300.0) for element, target in targets.items()}
    return {
        "rows": rows,
        "max_relative_formula_error": max_rel_err,
        "synthetic_vs_literature": synth_vs_lit,
        "self_sputter_yield_ratio_at_300eV": ratios,
    }


def _assert_raises(fn, expected_message: str) -> bool:
    try:
        fn()
    except ValueError as exc:
        return expected_message in str(exc)
    return False


def _apptest_local_assets() -> dict:
    if str(ROOT) not in sys.path:
        sys.path.insert(0, str(ROOT))
    from streamlit.testing.v1 import AppTest

    app_started = time.perf_counter()
    at = AppTest.from_file(str(ROOT / "app.py"), default_timeout=240)
    at.run()
    exceptions = [e.value for e in at.exception]
    errors = [e.value for e in at.error]
    at.radio(key="workspace_page").set_value("统一科研工作台（Phase 6）").run()
    at.radio(key="unified_asset_source").set_value("local").run()
    at.text_input(key="unified_ar_manifest").set_value(_rel(LOCAL_RATE_DIR / "ar_nifs_ieej_20261224.manifest.json"))
    at.text_input(key="unified_metal_manifest").set_value(_rel(LOCAL_RATE_DIR / "ar_metal_nifs_aladdin_20261230.manifest.json"))
    at.text_input(key="unified_target_manifest").set_value(_rel(LITERATURE_TARGET_MANIFEST))
    at.checkbox(key="unified_allow_restricted").set_value(True).run()
    exceptions.extend(e.value for e in at.exception)
    errors.extend(e.value for e in at.error)
    preview_cred = at.session_state.get("unified_asset_credibility")
    at.button(key="btn_unified_ar_steady").click().run()
    exceptions.extend(e.value for e in at.exception)
    errors.extend(e.value for e in at.error)
    ar_state = at.session_state.get("unified_ar_state")
    at.button(key="btn_unified_dcms_steady").click().run()
    exceptions.extend(e.value for e in at.exception)
    errors.extend(e.value for e in at.error)
    dcms_state = at.session_state.get("unified_dcms_state")
    return {
        "exceptions": exceptions,
        "errors": errors,
        "preview_credibility": preview_cred,
        "ar_state_present": ar_state is not None,
        "ar_dataset_id": None if ar_state is None else ar_state.provenance["rates"]["dataset_id"],
        "ar_credibility": None if ar_state is None else ar_state.applicability["data_credibility"]["status"],
        "dcms_state_present": dcms_state is not None,
        "dcms_ar_dataset_id": None if dcms_state is None else dcms_state.provenance["rates"]["ar"]["dataset_id"],
        "dcms_metal_dataset_id": None if dcms_state is None else dcms_state.provenance["rates"]["metal"]["dataset_id"],
        "dcms_target_source_class": None
        if dcms_state is None
        else dcms_state.provenance.get("target", {}).get("source_class"),
        "dcms_credibility": None if dcms_state is None else dcms_state.applicability["data_credibility"]["status"],
        "elapsed_s": round(time.perf_counter() - app_started, 2),
    }


def _hipims_run(
    ar_rates,
    metal_rates,
    target,
    waveform,
    *,
    pressure_Pa: float = 0.5,
    self_sputter_yield_ratio: float = 1.2,
    see_heating_efficiency: float = 0.7,
    other_heating_efficiency: float = 0.1,
    rarefaction_coupling: float = 10.0,
    initial_state=None,
    max_periods: int = 40,
    outputs_per_period: int = 41,
) -> dict:
    params = IrmParameters(
        volume_ir_m3=0.001,
        volume_bulk_m3=0.009,
        target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05,
        gas_pressure_Pa=pressure_Pa,
        gas_temperature_K=300.0,
        gas_exchange_frequency_per_s=1000.0,
        metal_loss_frequency_per_s=200.0,
        edge_to_center_ratio=0.5,
        target_edge_to_center_ratio=0.5,
        see_heating_efficiency=see_heating_efficiency,
        other_heating_efficiency=other_heating_efficiency,
        other_heating_ir_fraction=0.5,
        self_sputter_yield_ratio=self_sputter_yield_ratio,
        rarefaction_coupling=rarefaction_coupling,
    )
    model = HipimsIrmModel(ar_rates, metal_rates, target, params, waveform)
    started = time.perf_counter()
    solution = solve_periodic_hipims(
        model,
        outputs_per_period=outputs_per_period,
        max_periods=max_periods,
        initial_state=initial_state,
    )
    state = hipims_periodic_to_plasma_state(model, solution, mode="B", state_id=None)
    diag = solution.diagnostics
    current = diag["current_A"].to_numpy(dtype=float)
    ratio = diag["target_bohm_to_input_current_ratio"].to_numpy(dtype=float)
    active = current > 0.05 * max(float(np.max(current)), 1.0e-30)
    active_ratio = ratio[active & np.isfinite(ratio)]
    return {
        "model": model,
        "solution": solution,
        "state": state,
        "elapsed_s": time.perf_counter() - started,
        "summary": dict(solution.summary),
        "period_metrics": dict(solution.period_metrics),
        "n_periods": int(solution.n_periods),
        "peak_Te_ir_eV": float(solution.summary["peak_Te_ir_eV"]),
        "peak_ne_ir_m3": float(solution.summary["peak_ne_ir_m3"]),
        "min_Te_ir_eV": float(solution.summary["min_Te_ir_eV"]),
        "validity_fraction": float(solution.summary.get("within_rates_validity_fraction_all_zones", 0.0)),
        "max_closure_relative": float(solution.period_metrics.get("max_closure_relative", float("nan"))),
        "bohm_ratio_median": float(np.median(active_ratio)) if active_ratio.size else None,
        "bohm_ratio_active_samples": int(active_ratio.size),
        "final_state": solution.final_state,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-local-data", action="store_true")
    args = parser.parse_args(argv)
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

    # --------------------------------------------------------------- local data
    source_manifest = json.loads(LOCAL_SOURCE_MANIFEST.read_text(encoding="utf-8"))
    raw_paths = [ROOT / entry["local_path"] for entry in source_manifest["sources"]]
    local_available = all(path.is_file() for path in raw_paths)
    if local_available:
        ingest = subprocess.run(
            [
                sys.executable,
                str(ROOT / "scripts" / "ingest_local_physical_data.py"),
                "--output-dir",
                "data_local/rates",
                "--report-out",
                "data_local/ingest_report_phase7.json",
            ],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=False,
        )
        if ingest.returncode != 0:
            raise RuntimeError(f"local physical data ingestion failed: {ingest.stderr[-2000:]}")
    else:
        missing = [str(path) for path in raw_paths if not path.is_file()]
        if args.require_local_data:
            raise FileNotFoundError(
                "local physical raw sources are missing; place licensed files under data_local/sources/ "
                f"with verified hashes. Missing: {missing}"
            )
        print("Local-only physical raw data not present; running interface/closeout validation mode.")

    # ================================================================ FULL MODE
    if local_available:
        ingest_report = json.loads(LOCAL_INGEST_REPORT.read_text(encoding="utf-8"))
        ieej = load_rate_dataset(LOCAL_RATE_DIR / "ar_nifs_ieej_20261224.manifest.json", allow_restricted_local=True)
        puech = load_rate_dataset(LOCAL_RATE_DIR / "ar_lxcat_puech_20260911.manifest.json", allow_restricted_local=True)
        metal_real = load_rate_dataset(LOCAL_RATE_DIR / "ar_metal_nifs_aladdin_20261230.manifest.json", allow_restricted_local=True)
        aladdin_ar1 = load_rate_dataset(
            LOCAL_RATE_DIR / "ar_ionization_nifs_aladdin_20261224.manifest.json",
            allow_restricted_local=True,
        )
        aladdin_ar2 = load_rate_dataset(
            LOCAL_RATE_DIR / "ar_plus_ionization_nifs_aladdin_20261224.manifest.json",
            allow_restricted_local=True,
        )
        synth_ar = load_bundled_synthetic_dataset()
        synth_metal = load_bundled_synthetic_metal_dataset()
        synth_target_al = get_bundled_synthetic_target("Al")
        synth_target_cu = get_bundled_synthetic_target("Cu")
        lit_targets = load_bundled_literature_targets()
        lit_al = lit_targets["Al"]
        lit_cu = lit_targets["Cu"]
        self_ratio_al = float(lit_al.self_sputter_yield_ratio(300.0))
        self_ratio_cu = float(lit_cu.self_sputter_yield_ratio(300.0))

        # ------------------------------------------------------ P7-CLOSEOUT-01
        print("[1/11] Phase 6 closeout: sign convention, source consistency and credibility coverage")
        target_al = get_bundled_synthetic_target("Al")
        neg = dcms_electrical_operating_point(target_al, -350.0, 2.0, 0.005, 0.7, 20.0)
        no_vp = dcms_electrical_operating_point(target_al, -350.0, 2.0, 0.005, 0.7, 0.0)
        sign_ok = (
            math.isclose(neg["ion_impact_energy_eV"], 370.0)
            and math.isclose(neg["ion_impact_energy_eV"], no_vp["ion_impact_energy_eV"] + 20.0)
            and _assert_raises(lambda: dcms_electrical_operating_point(target_al, 350.0, 2.0, 0.005, 0.7, 20.0), "negatively biased")
            and _assert_raises(lambda: dcms_electrical_operating_point(target_al, -350.0, 2.0, 0.005, 0.7, -1.0), "plasma_potential_V")
        )
        opacity_ok = all(
            _assert_raises(lambda s=s, o=o: __import__("pvdplasmatwin.data", fromlist=["resolve_source_class"]).resolve_source_class(s, origin=o), "inconsistent origin/source_class")
            for s, o in (("literature", "synthetic"), ("synthetic", "external"), ("literature", "published_fit"))
        )
        synthetic_cred = assemble_model_credibility(
            ar_rates=synth_ar,
            metal_rates=synth_metal,
            target=synth_target_al,
            waveform={"kind": "trapezoidal", "source_class": "synthetic"},
            closure_parameters={"rarefaction_coupling": 10.0},
            model_id="ar_metal_hipims_irm_0d_two_zone",
        )
        waveform_classes = {
            c["source_class"] for c in synthetic_cred["components"] if c["component"] == "waveform"
        }
        closure_classes = {
            c["source_class"] for c in synthetic_cred["components"] if c["component"] == "effective_closures"
        }
        # Waveform classification test with imported-like metadata.
        imported_cred = assemble_model_credibility(
            ar_rates=ieej,
            metal_rates=metal_real,
            target=lit_al,
            waveform={"kind": "csv", "source_class": "experimental", "source_file": "wave.csv", "source_sha256": "b" * 64},
            closure_parameters={"rarefaction_coupling": 10.0},
            model_id="ar_metal_hipims_irm_0d_two_zone",
        )
        waveform_external_present = any(
            c["component"] == "waveform" and c["source_class"] == "experimental"
            for c in imported_cred["components"]
        )
        # CLI/export consistency with real dataset.
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            cli_state_path = tmp_dir / "cli_state.json"
            import contextlib
            import io

            buffer = io.StringIO()
            with contextlib.redirect_stdout(buffer), contextlib.redirect_stderr(buffer):
                cli_code = cli_main(
                    [
                        "global-steady",
                        "--power-W",
                        "200",
                        "--manifest",
                        str(LOCAL_RATE_DIR / "ar_nifs_ieej_20261224.manifest.json"),
                        "--allow-restricted-local",
                        "--state-out",
                        str(cli_state_path),
                    ]
                )
            cli_payload = json.loads(buffer.getvalue())
            cli_state = load_plasma_state(cli_state_path)
            cli_cred_ok = (
                cli_code == 0
                and cli_payload["data_credibility"]["status"] == cli_state.applicability["data_credibility"]["status"]
                and cli_payload["data_credibility"]["source_classes"]
                == cli_state.applicability["data_credibility"]["source_classes"]
                and "effective_closures" in {c["component"] for c in cli_payload["data_credibility"]["components"]}
            )
            # Config/run-record consistency (synthetic DCMS fast example).
            cfg_result = run_condition_config(
                ROOT / "examples" / "configs" / "condition_ar_al_dcms_mode_b_v0.1.json",
                output_dir=tmp_dir / "cfg",
            )
            cfg_state = load_plasma_state(tmp_dir / "cfg" / "plasma_state.json")
            config_cred_ok = (
                cfg_result["run_record"]["data_credibility"]["status"]
                == cfg_state.applicability["data_credibility"]["status"]
                and cfg_result["data_credibility"] == cfg_result["run_record"]["data_credibility"]
                and "effective_closures" in {c["component"] for c in cfg_result["data_credibility"]["components"]}
            )
            # Waveform import config/source consistency (synthetic example CSV, ~4 s).
            wp_result = run_condition_config(
                ROOT / "examples" / "configs" / "condition_ar_al_hipims_csv_v0.1.json",
                output_dir=tmp_dir / "wavecfg",
            )
            wp_state = load_plasma_state(tmp_dir / "wavecfg" / "plasma_state.json")
            waveform_record_ok = (
                wp_result["run_record"]["data_credibility"]["status"]
                == wp_state.applicability["data_credibility"]["status"]
                and any(c["component"] == "waveform" for c in wp_state.applicability["data_credibility"]["components"])
            )
        closeout_ok = bool(
            sign_ok
            and opacity_ok
            and waveform_classes == {"synthetic"}
            and closure_classes == {"synthetic"}
            and waveform_external_present
            and cli_cred_ok
            and config_cred_ok
            and waveform_record_ok
        )
        add_check(
            "P7-CLOSEOUT-01",
            "Phase 6 closeout: nonzero Vp/polarity sign tests, origin/source_class consistency, waveform+effective-closure credibility coverage, CLI/config/export source consistency",
            validation_type="closeout_governance",
            passed=closeout_ok,
            value={
                "sign_and_vp_ok": sign_ok,
                "origin_source_class_mismatch_rejected": opacity_ok,
                "synthetic_waveform_classes": sorted(waveform_classes),
                "closure_classes": sorted(closure_classes),
                "external_waveform_enters_credibility": waveform_external_present,
                "cli_export_credibility_match": cli_cred_ok,
                "config_run_record_credibility_match": config_cred_ok,
                "waveform_config_record_consistency": waveform_record_ok,
            },
            threshold="ground-referenced E_i=Vp-V_target (V_target<0; -350 V/+20 V -> 370 eV) and Vp<0/positive active target rejected; inconsistent origin/source_class rejected; waveform and effective_closures present; CLI/config/run_record match exported state",
            evidence="tests/discharge/test_phase7_sign_convention.py; results/phase7/configs (and temp CLI/config runs)",
        )
        headline.update(
            {
                "sign_and_vp_ok": sign_ok,
                "origin_source_class_consistency_enforced": opacity_ok,
                "waveform_credibility_covered": waveform_external_present,
                "effective_closure_credibility_covered": closure_classes == {"synthetic"},
                "cli_config_export_source_consistent": bool(cli_cred_ok and config_cred_ok and waveform_record_ok),
            }
        )

        # ----------------------------------------------------------- P7-DATA-01
        print("[2/11] Local real-data ingestion, provenance, license flags and 27-item status registry")
        tracked_local = subprocess.run(
            ["git", "ls-files", "data_local"], cwd=ROOT, capture_output=True, text=True, check=False
        ).stdout.strip()
        raw_hash_ok = all(
            _sha256(ROOT / entry["local_path"]) == entry["sha256"] for entry in source_manifest["sources"]
        )
        datasets = {
            "ar_nifs_ieej_20261224": ieej,
            "ar_lxcat_puech_20260911": puech,
            "ar_metal_nifs_aladdin_20261230": metal_real,
            "ar_ionization_nifs_aladdin_20261224": aladdin_ar1,
            "ar_plus_ionization_nifs_aladdin_20261224": aladdin_ar2,
        }
        asset_rows = []
        assets_ok = True
        for name, dataset in datasets.items():
            rates3 = dataset.maxwellian_rate_coefficients(3.0, n_points=500)
            finite_positive = all(math.isfinite(v) and v >= 0.0 for v in rates3.values())
            row = {
                "dataset_id": dataset.dataset_id,
                "manifest": _rel(LOCAL_RATE_DIR / f"{name}.manifest.json"),
                "origin": dataset.origin,
                "source_class": dataset.source_class,
                "redistributable": dataset.redistributable,
                "license": dataset.license.get("name"),
                "process_ids": "; ".join(sorted(dataset.processes)),
                "validity_Te_eV": json.dumps(dataset.validity.get("electron_temperature_eV")),
                "rates_at_3eV": json.dumps({k: f"{v:.3e}" for k, v in rates3.items()}),
                "all_rates_finite_nonnegative": finite_positive,
            }
            asset_rows.append(row)
            assets_ok = assets_ok and finite_positive and dataset.origin == "external" and not dataset.redistributable
        _write_csv(TABLES / "local_physical_assets.csv", pd.DataFrame(asset_rows))
        registry = load_data_requirement_registry()
        req_summary = requirement_summary(registry)
        req_rows = []
        for item in registry["requirements"]:
            req_rows.append(
                {
                    "id": item["id"],
                    "category": item["category"],
                    "model_scope": "; ".join(item["model_scope"]),
                    "phase7_status": item.get("phase7_status"),
                    "phase7_assets": "; ".join(item.get("phase7_assets", [])),
                    "current_asset": item.get("current_asset"),
                    "current_source_class": item.get("current_source_class"),
                    "real_data_status": item.get("real_data_status"),
                    "phase7_evidence": item.get("phase7_evidence"),
                }
            )
        _write_csv(TABLES / "phase7_data_requirement_status.csv", pd.DataFrame(req_rows))
        _write_json(TABLES / "phase7_data_requirement_summary.json", req_summary)
        data_ok = bool(
            raw_hash_ok
            and tracked_local == ""
            and assets_ok
            and len(ingest_report["datasets"]) == 5
            and all(item.get("phase7_status") for item in registry["requirements"])
            and sum(req_summary["phase7_status_counts"].values()) == len(registry["requirements"])
        )
        add_check(
            "P7-DATA-01",
            "Real external physical datasets ingested locally with verified raw hashes, explicit citations/local-only license flags, and all 27 requirement registry items updated with Phase 7 processing statuses",
            validation_type="data_physical_ingestion",
            passed=data_ok,
            value={
                "ingested_datasets": sorted(datasets),
                "raw_hash_ok": raw_hash_ok,
                "tracked_data_local_files": tracked_local,
                "phase7_status_counts": req_summary["phase7_status_counts"],
                "all_assets_local_only": all(not d.redistributable for d in datasets.values()),
            },
            threshold="5 local-only datasets hash-verified/loadable; no data_local tracked; all 27 registry items carry valid phase7_status",
            evidence="tables/local_physical_assets.csv; tables/phase7_data_requirement_status.csv; tables/phase7_data_requirement_summary.json; data_local/ingest_report_phase7.json",
        )
        headline.update(
            {
                "real_datasets_ingested_locally": len(datasets),
                "all_ingested_local_only": all(not d.redistributable for d in datasets.values()),
                "phase7_status_counts": req_summary["phase7_status_counts"],
            }
        )

        # ----------------------------------------------------------- P7-RATE-01
        print("[3/11] Independent cross-section/rate integration and multi-dataset ionisation comparison")
        parsed_puech_text = (ROOT / source_manifest["sources"][0]["local_path"]).read_text(encoding="utf-8", errors="ignore")
        _, puech_parsed = parse_lxcat_cross_sections(parsed_puech_text)
        puech_ion = [p for p in puech_parsed if p.kind == "ionization"][0]
        parsed_ieej = parse_ieej_ar_file(
            (ROOT / source_manifest["sources"][1]["local_path"]).read_text(encoding="utf-8", errors="ignore")
        )
        ieej_ion = [p for p in parsed_ieej if p.kind == "ionization"][0]
        parsed_al = parse_aladdin_ionization_html(
            (ROOT / source_manifest["sources"][4]["local_path"]).read_text(encoding="utf-8", errors="ignore")
        )
        rate_rows = []
        max_integration_rel_err = 0.0
        for ds_name, dataset, raw_proc in (
            ("ar_nifs_ieej_20261224", ieej, ieej_ion),
            ("ar_lxcat_puech_20260911", puech, puech_ion),
            ("ar_metal_nifs_aladdin_20261230", metal_real, parsed_al),
        ):
            process_id = "al_ionization" if ds_name.startswith("ar_metal") else "ar_ionization"
            for te in (1.0, 2.0, 3.0, 5.0):
                prod_rate = float(dataset.maxwellian_rate_coefficients(te, n_points=600)[process_id])
                direct_rate = _independent_maxwell_rate(
                    raw_proc.energy_eV, raw_proc.cross_section_m2, raw_proc.threshold_eV, te, n_grid=4000
                )
                if prod_rate > 1.0e-40:
                    rel_err = abs(direct_rate - prod_rate) / prod_rate
                    max_integration_rel_err = max(max_integration_rel_err, rel_err)
                else:
                    rel_err = 0.0 if direct_rate < 1.0e-35 else float("inf")
                rate_rows.append(
                    {
                        "dataset_id": ds_name,
                        "process_id": process_id,
                        "electron_temperature_eV": te,
                        "production_rate_m3_s": prod_rate,
                        "independent_rate_m3_s": direct_rate,
                        "relative_error": rel_err,
                    }
                )
        _write_csv(TABLES / "benchmark_rate_integration.csv", pd.DataFrame(rate_rows))

        ion_rows = []
        max_ion_spread = 0.0
        for te in (1.0, 2.0, 3.0, 5.0):
            rates = {
                "nifs_ieej": ieej.maxwellian_rate_coefficients(te, n_points=600)["ar_ionization"],
                "lxcat_puech": puech.maxwellian_rate_coefficients(te, n_points=600)["ar_ionization"],
                "nifs_aladdin": aladdin_ar1.maxwellian_rate_coefficients(te, n_points=600)["ar_ionization"],
            }
            vals = [v for v in rates.values() if v > 0.0]
            spread = (max(vals) - min(vals)) / min(vals) if len(vals) > 1 else 0.0
            max_ion_spread = max(max_ion_spread, spread)
            ion_rows.append(
                {
                    "electron_temperature_eV": te,
                    "k_ar_ion_ieej_m3_s": rates["nifs_ieej"],
                    "k_ar_ion_puech_m3_s": rates["lxcat_puech"],
                    "k_ar_ion_aladdin_m3_s": rates["nifs_aladdin"],
                    "max_over_min_ratio": max(vals) / min(vals) if vals else None,
                    "spread_relative": spread,
                }
            )
        _write_csv(TABLES / "benchmark_ionization_dataset_comparison.csv", pd.DataFrame(ion_rows))
        metal_comp_rows = []
        for element, pid, real_ds, synth_ds in (
            ("Al", "al_ionization", metal_real, synth_metal),
            ("Cu", "cu_ionization", metal_real, synth_metal),
        ):
            for te in (1.0, 2.0, 3.0, 5.0):
                real_rate = float(real_ds.maxwellian_rate_coefficients(te, n_points=600)[pid])
                synth_rate = float(synth_ds.maxwellian_rate_coefficients(te, n_points=600)[pid])
                metal_comp_rows.append(
                    {
                        "element": element,
                        "electron_temperature_eV": te,
                        "real_aladdin_rate_m3_s": real_rate,
                        "synthetic_rate_m3_s": synth_rate,
                        "real_over_synthetic": real_rate / synth_rate if synth_rate > 0.0 else None,
                    }
                )
        _write_csv(TABLES / "benchmark_metal_ionization_real_vs_synthetic.csv", pd.DataFrame(metal_comp_rows))

        # Optional local independent software cross-check against ArSpecTwin's precomputed Puech level rates.
        arspecwin_csv = (
            ROOT.parent / "ArSpecTwin" / "reports" / "p1-ar-i-lxcat-rates-20261223" / "ar_i_candidate_rates.csv"
        )
        arspecwin_check = {"available": False}
        if arspecwin_csv.is_file():
            candidate = pd.read_csv(arspecwin_csv)
            id_map = {}
            for p in puech_parsed:
                if p.kind != "excitation_lumped":
                    continue
                keyword = str(p.metadata.get("lxcat_collision_type"))
                third = float(p.metadata.get("lxcat_third_line_value"))
                identity = f"{keyword}|{p.target}|{third}".encode()
                pid = "lxcat-" + hashlib.sha256(identity).hexdigest()[:16]
                id_map[pid] = p
            matched_ids = sorted(set(candidate["source_process_id"]).intersection(id_map))
            rel_diffs = []
            for pid in matched_ids:
                proc = id_map[pid]
                subset = candidate[candidate["source_process_id"] == pid]
                for _, row in subset.iterrows():
                    te = float(row["electron_temperature_eV"])
                    ref_rate = float(row["k_exc_m3_s"])
                    if ref_rate <= 1.0e-45:
                        continue
                    direct_rate = _independent_maxwell_rate(
                        proc.energy_eV, proc.cross_section_m2, proc.threshold_eV, te, n_grid=2500
                    )
                    rel_diffs.append(abs(direct_rate - ref_rate) / ref_rate)
            if rel_diffs:
                diffs_arr = np.asarray(rel_diffs, dtype=float)
                arspecwin_check = {
                    "available": True,
                    "source_file": "ArSpecTwin/reports/p1-ar-i-lxcat-rates-20261223/ar_i_candidate_rates.csv (local, not committed)",
                    "matched_processes": len(matched_ids),
                    "compared_points": len(rel_diffs),
                    "max_relative_difference": float(np.max(diffs_arr)),
                    "p95_relative_difference": float(np.quantile(diffs_arr, 0.95)),
                    "median_relative_difference": float(np.median(diffs_arr)),
                }
        _write_json(TABLES / "benchmark_rate_integration_summary.json", {
            "max_independent_integration_relative_error": max_integration_rel_err,
            "ar_ionization_max_over_min_ratio_by_Te": ion_rows,
            "arspectwin_local_crosscheck": arspecwin_check,
        })
        arspec_ok = (
            (not arspecwin_check["available"])
            or (
                arspecwin_check["median_relative_difference"] < 0.01
                and arspecwin_check["p95_relative_difference"] < 0.05
                and arspecwin_check["max_relative_difference"] < 0.10
            )
        )
        rate_ok = bool(max_integration_rel_err < 0.05 and arspec_ok and max_ion_spread > 0.0)
        add_check(
            "P7-RATE-01",
            "Independent numerical integration matches production Maxwell rate evaluation; real Ar/Al/Cu datasets compared; optional local ArSpecTwin software cross-check",
            validation_type="independent_physical_benchmark_numerical_integration",
            passed=rate_ok,
            value={
                "max_integration_relative_error": max_integration_rel_err,
                "ar_ionization_max_over_min_ratio": float(max(row["max_over_min_ratio"] for row in ion_rows)),
                "ar_ionization_max_relative_spread": max_ion_spread,
                "arspectwin_local_crosscheck": arspecwin_check,
            },
            threshold="independent analytic-EEDF vs production 600-pt rate integration <5% (<=1% at Te>=2; ~3.5% at Te=1 near-threshold EEDF discretization); real Ar ionization dataset spread quantified; optional ArSpecTwin cross-check median<1%, p95<5%, max<10%",
            evidence="tables/benchmark_rate_integration.csv; benchmark_ionization_dataset_comparison.csv; benchmark_rate_integration_summary.json",
        )
        headline.update(
            {
                "rate_integration_max_relative_error": max_integration_rel_err,
                "ar_ionization_dataset_max_over_min_ratio": float(max(row["max_over_min_ratio"] for row in ion_rows)),
                "ar_ionization_dataset_max_relative_spread": max_ion_spread,
                "arspectwin_local_crosscheck_available": bool(arspecwin_check["available"]),
                "arspectwin_local_crosscheck_max_rel_diff": arspecwin_check.get("max_relative_difference"),
            }
        )

        # ------------------------------------------------------------- P7-AR-01
        print("[4/11] Pure-Ar global model reference case with real IEEJ/Puech cross sections")
        pure_results = {}
        pure_rows = []
        pure_states = {}
        for name, dataset in (("nifs_ieej", ieej), ("lxcat_puech", puech), ("synthetic", synth_ar)):
            params = ArGlobalParameters(
                volume_m3=0.01,
                effective_wall_loss_area_m2=0.05,
                absorbed_power_W=200.0,
                gas_pressure_Pa=0.5,
                gas_temperature_K=300.0,
                gas_exchange_frequency_per_s=10.0,
                edge_to_center_ratio=1.0,
            )
            model = ArGlobalModel(dataset, params)
            steady = solve_steady(model)
            state = steady_to_plasma_state(
                model,
                steady,
                state_id=f"phase7-pure-ar-{name}",
            )
            state_path = STATES / f"pure_ar_{name}_state.json"
            save_plasma_state(state, state_path)
            reloaded = load_plasma_state(state_path)
            pure_results[name] = {
                "Te_eV": float(steady.electron_temperature_eV),
                "ne_m3": float(steady.state[0]),
                "ng_m3": float(steady.state[1]),
                "relative_residual": float(steady.relative_residual),
                "stable": bool(steady.stable),
                "credibility_status": state.applicability["data_credibility"]["status"],
                "rate_dataset_id": dataset.dataset_id,
                "source_class": dataset.source_class,
                "roundtrip_ok": reloaded.state_id == state.state_id and reloaded.eedf is not None,
                "within_rates_validity": state.applicability.get("within_rates_validity"),
            }
            pure_states[name] = state
            pure_rows.append({"case": name, **pure_results[name]})
        _write_csv(TABLES / "benchmark_pure_ar_global_model.csv", pd.DataFrame(pure_rows))
        independent_ar = _independent_pure_ar_solution(parsed_ieej, ieej)
        _write_json(TABLES / "benchmark_pure_ar_independent_solver.json", independent_ar)
        pure_spread_Te = (
            max(pure_results["nifs_ieej"]["Te_eV"], pure_results["lxcat_puech"]["Te_eV"])
            - min(pure_results["nifs_ieej"]["Te_eV"], pure_results["lxcat_puech"]["Te_eV"])
        )
        pure_ok = bool(
            independent_ar["independent_converged"]
            and independent_ar["independent_max_residual"] < 1.0e-6
            and independent_ar["relative_diff_Te"] < 0.01
            and independent_ar["relative_diff_ne"] < 0.01
            and all(
                r["stable"] and r["relative_residual"] < 1.0e-8 and r["roundtrip_ok"]
                for r in pure_results.values()
            )
            and all(
                pure_results[k]["credibility_status"] == "mixed_synthetic_external_sources"
                for k in ("nifs_ieej", "lxcat_puech")
            )
            and pure_results["synthetic"]["credibility_status"] == "synthetic_benchmark"
        )
        add_check(
            "P7-AR-01",
            "Pure-Ar global-model reference case using real NIFS/IEEJ and LXCat Puech Ar cross sections; independent direct solver and dataset-spread comparison",
            validation_type="model_level_independent_physical_benchmark",
            passed=pure_ok,
            value={
                "production_nifs_ieej": pure_results["nifs_ieej"],
                "production_lxcat_puech": pure_results["lxcat_puech"],
                "independent_solver_vs_ieej": independent_ar,
                "dataset_Te_spread_eV": pure_spread_Te,
            },
            threshold="production steady states stable/residual<1e-8/roundtrip; independent solver Te/ne relative diff <1%; real-data states mixed credibility",
            evidence="tables/benchmark_pure_ar_global_model.csv; benchmark_pure_ar_independent_solver.json; states/pure_ar_*_state.json",
        )
        headline.update(
            {
                "pure_ar_real_ieeej_Te_eV": pure_results["nifs_ieej"]["Te_eV"],
                "pure_ar_real_ieeej_ne_m3": pure_results["nifs_ieej"]["ne_m3"],
                "pure_ar_puech_Te_eV": pure_results["lxcat_puech"]["Te_eV"],
                "pure_ar_puech_ne_m3": pure_results["lxcat_puech"]["ne_m3"],
                "pure_ar_independent_rel_diff_Te": independent_ar["relative_diff_Te"],
                "pure_ar_independent_rel_diff_ne": independent_ar["relative_diff_ne"],
            }
        )

        # ------------------------------------------------------------ P7-DCMS-01
        print("[5/11] Ar-Al/Cu DCMS real-data reference cases and literature target closure")
        target_lit_check = _target_literature_checks()
        _write_json(TABLES / "benchmark_literature_target_closure.json", target_lit_check)
        _write_csv(TABLES / "benchmark_literature_target_sputter.csv", pd.DataFrame(target_lit_check["rows"]))
        _write_csv(TABLES / "benchmark_synthetic_vs_literature_target.csv", pd.DataFrame(target_lit_check["synthetic_vs_literature"]))

        dcms_rows = []
        dcms_states = {}
        dcms_runs_ok = True
        dcms_cases = [
            ("al_real_ieej_lit_target", ieej, metal_real, lit_al, -350.0, 2.0),
            ("al_real_puech_lit_target", puech, metal_real, lit_al, -350.0, 2.0),
            ("cu_real_ieej_lit_target", ieej, metal_real, lit_cu, -400.0, 3.0),
            ("al_synthetic_baseline", synth_ar, synth_metal, synth_target_al, -350.0, 2.0),
            ("cu_synthetic_baseline", synth_ar, synth_metal, synth_target_cu, -400.0, 3.0),
        ]
        dcms_results: dict[str, dict] = {}
        for label, ar, metal_ds, tgt, voltage, current in dcms_cases:
            started_case = time.perf_counter()
            try:
                model, _, op = build_mode_b_model(
                    ar,
                    metal_ds,
                    tgt,
                    voltage_V=voltage,
                    current_A=current,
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
                steady = solve_steady_metal(model)
                op_check = operating_point_consistency(model, op)
                sol_check = metal_solution_consistency(model, steady.state)
                state = metal_steady_to_plasma_state(
                    model,
                    steady,
                    mode="B",
                    voltage_V=voltage,
                    current_A=current,
                    power_coupling_efficiency=0.7,
                    state_id=f"phase7-dcms-{label}",
                )
                state_path = STATES / f"dcms_{label}_state.json"
                save_plasma_state(state, state_path)
                reloaded = load_plasma_state(state_path)
                row = {
                    "case": label,
                    "target_element": tgt.element,
                    "voltage_V": voltage,
                    "current_A": current,
                    "Te_eV": float(steady.electron_temperature_eV),
                    "ne_m3": float(steady.electron_density_m3),
                    "metal_ion_fraction": float(steady.diagnostics.metal_ion_fraction),
                    "sputter_yield": float(steady.diagnostics.sputter_yield),
                    "secondary_electron_yield": float(steady.diagnostics.secondary_electron_yield),
                    "bohm_to_input_current_ratio": float(steady.diagnostics.target_current_ratio_bohm_to_measured),
                    "relative_residual": float(steady.relative_residual),
                    "stable": bool(steady.stable),
                    "operating_point_consistency_passed": bool(op_check["passed"]),
                    "solution_consistency_passed": bool(sol_check["passed"]),
                    "credibility_status": state.applicability["data_credibility"]["status"],
                    "roundtrip_ok": reloaded.state_id == state.state_id,
                    "elapsed_s": round(time.perf_counter() - started_case, 2),
                }
                dcms_rows.append(row)
                dcms_results[label] = row
                dcms_states[label] = state
                case_ok = bool(
                    steady.success
                    and steady.stable
                    and steady.relative_residual < 1.0e-8
                    and op_check["passed"]
                    and sol_check["passed"]
                    and row["roundtrip_ok"]
                )
                if "real" in label:
                    case_ok = case_ok and row["credibility_status"] == "mixed_synthetic_external_sources"
                dcms_runs_ok = dcms_runs_ok and case_ok
            except Exception as exc:  # noqa: BLE001
                dcms_runs_ok = False
                dcms_rows.append({"case": label, "error": str(exc)})
        _write_csv(TABLES / "benchmark_dcms_real_and_synthetic.csv", pd.DataFrame(dcms_rows))
        target_formula_ok = target_lit_check["max_relative_formula_error"] < 1.0e-12
        dcms_ok = bool(dcms_runs_ok and target_formula_ok and len(dcms_results) == len(dcms_cases))
        add_check(
            "P7-DCMS-01",
            "Ar-Al/Cu DCMS reference cases with real Ar (IEEJ/Puech), real Al/Cu ALADDIN ionisation and CC-BY literature sputter/SEE target fits; compared against synthetic baseline",
            validation_type="model_level_independent_physical_benchmark",
            passed=dcms_ok,
            value={
                "cases": {
                    k: {
                        "Te_eV": v["Te_eV"],
                        "ne_m3": v["ne_m3"],
                        "metal_ion_fraction": v["metal_ion_fraction"],
                        "bohm_ratio": v["bohm_to_input_current_ratio"],
                        "credibility": v["credibility_status"],
                    }
                    for k, v in dcms_results.items()
                },
                "target_formula_max_relative_error": target_lit_check["max_relative_formula_error"],
                "self_sputter_ratio_at_300eV": target_lit_check["self_sputter_yield_ratio_at_300eV"],
            },
            threshold="all DCMS cases steady/stable/residual<1e-8, Mode B consistency passed, real cases mixed credibility; literature target formula agreement <1e-12",
            evidence="tables/benchmark_dcms_real_and_synthetic.csv; benchmark_literature_target_closure.json; benchmark_literature_target_sputter.csv; states/dcms_*_state.json",
        )
        headline.update(
            {
                "dcms_real_al_ieeej_Te_eV": dcms_results.get("al_real_ieej_lit_target", {}).get("Te_eV"),
                "dcms_real_al_ieeej_ne_m3": dcms_results.get("al_real_ieej_lit_target", {}).get("ne_m3"),
                "dcms_real_al_ieeej_metal_frac": dcms_results.get("al_real_ieej_lit_target", {}).get("metal_ion_fraction"),
                "dcms_real_cu_ieeej_Te_eV": dcms_results.get("cu_real_ieej_lit_target", {}).get("Te_eV"),
                "dcms_real_cu_ieeej_ne_m3": dcms_results.get("cu_real_ieej_lit_target", {}).get("ne_m3"),
                "literature_target_formula_max_rel_error": target_lit_check["max_relative_formula_error"],
                "literature_self_sputter_ratio_Al": self_ratio_al,
                "literature_self_sputter_ratio_Cu": self_ratio_cu,
            }
        )

        # ---------------------------------------------------------- P7-HIPIMS-01
        print("[6/11] HiPIMS real-data baseline, low-Te validity fix and literature comparison")
        base_waveform = build_trapezoidal_pulse_waveform(
            period_s=1.0e-3,
            on_voltage_V=-600.0,
            on_current_A=10.0,
            pulse_duration_s=1.0e-4,
            rise_s=1.0e-5,
            fall_s=1.0e-5,
            current_delay_s=1.0e-5,
            n_uniform=61,
        )
        hipims_cache: dict[str, dict] = {}
        hipims_rows: list[dict] = []

        def cached_hipims(label: str, **kwargs) -> dict | None:
            if label in hipims_cache:
                return hipims_cache[label]
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    res = _hipims_run(
                        kwargs.get("ar_rates", ieej),
                        kwargs.get("metal_rates", metal_real),
                        kwargs.get("target", lit_al),
                        kwargs.get("waveform", base_waveform),
                        pressure_Pa=kwargs.get("pressure_Pa", 0.5),
                        self_sputter_yield_ratio=kwargs.get("self_sputter_yield_ratio", self_ratio_al),
                        see_heating_efficiency=kwargs.get("see_heating_efficiency", 0.7),
                        other_heating_efficiency=kwargs.get("other_heating_efficiency", 0.1),
                        rarefaction_coupling=kwargs.get("rarefaction_coupling", 10.0),
                        initial_state=kwargs.get("initial_state"),
                        max_periods=kwargs.get("max_periods", 40),
                        outputs_per_period=kwargs.get("outputs_per_period", 41),
                    )
                hipims_cache[label] = res
                hipims_rows.append(
                    {
                        "case": label,
                        "converged": True,
                        "n_periods": res["n_periods"],
                        "peak_Te_ir_eV": res["peak_Te_ir_eV"],
                        "peak_ne_ir_m3": res["peak_ne_ir_m3"],
                        "min_Te_ir_eV": res["min_Te_ir_eV"],
                        "validity_fraction": res["validity_fraction"],
                        "max_closure_relative": res["max_closure_relative"],
                        "bohm_to_input_current_median_active": res["bohm_ratio_median"],
                        "credibility_status": res["state"].applicability["data_credibility"]["status"],
                        "elapsed_s": round(res["elapsed_s"], 2),
                        "error": "",
                    }
                )
                return res
            except Exception as exc:  # noqa: BLE001
                hipims_cache[label] = {"error": str(exc)}
                hipims_rows.append(
                    {
                        "case": label,
                        "converged": False,
                        "n_periods": None,
                        "peak_Te_ir_eV": None,
                        "peak_ne_ir_m3": None,
                        "min_Te_ir_eV": None,
                        "validity_fraction": None,
                        "max_closure_relative": None,
                        "bohm_to_input_current_median_active": None,
                        "credibility_status": None,
                        "elapsed_s": None,
                        "error": str(exc),
                    }
                )
                return None

        base_real = cached_hipims("baseline_ieej_lit_al")
        puech_real = cached_hipims("baseline_puech_lit_al", ar_rates=puech)
        synth_base = cached_hipims(
            "baseline_synthetic",
            ar_rates=synth_ar,
            metal_rates=synth_metal,
            target=synth_target_al,
            self_sputter_yield_ratio=1.2,
        )
        # Initial-state sensitivity from a different convergent pre-ionised guess.
        init_diff = None
        if base_real is not None:
            model = base_real["model"]
            alt_guess = model.initial_state_guess(
                electron_density_m3=2.0e15,
                electron_temperature_eV=1.5,
                metal_ion_fraction=0.05,
                metal_neutral_density_m3=2.0e13,
            )
            alt_base = cached_hipims("baseline_ieej_lit_al_alt_initial", initial_state=alt_guess, max_periods=60)
            if alt_base is not None:
                init_diff = float(
                    np.max(np.abs(alt_base["final_state"] / base_real["final_state"] - 1.0))
                )
        # Save real baseline state and check electrical / periodic consistency.
        baseline_state_roundtrip = False
        baseline_electrical_ok = False
        baseline_credibility = None
        if base_real is not None:
            state = base_real["state"]
            state_path = STATES / "ar_al_hipims_real_ieej_lit_target.json"
            save_plasma_state(state, state_path)
            reloaded = load_plasma_state(state_path)
            baseline_state_roundtrip = reloaded.n_zones == 2 and reloaded.n_times == 41 and reloaded.eedf is None
            baseline_electrical_ok = hipims_electrical_consistency(base_real["model"])["passed"]
            baseline_credibility = state.applicability["data_credibility"]["status"]
        # Low-Te rates in real datasets remain finite/defined at afterglow temperatures.
        low_te_rates = {}
        for te in (0.05, 0.1, 0.5):
            low_te_rates[str(te)] = {
                "nifs_ieej": ieej.maxwellian_rate_coefficients(te, n_points=400),
                "lxcat_puech": puech.maxwellian_rate_coefficients(te, n_points=400),
            }
        low_te_ok = all(
            math.isfinite(v) and v >= 0.0
            for ds_rates in low_te_rates.values()
            for r in ds_rates.values()
            for v in r.values()
        )
        literature_row = {
            "reference": "J. T. Gudmundsson, Plasma Sources Sci. Technol. 29 (2020) 113001, DOI 10.1088/1361-6595/abb7bd (open access CC BY 4.0)",
            "reported_ir_peak_ne_m3_range": [1.0e18, 1.0e19],
            "reported_condition": "peak ne 1e18-1e19 m^-3 within IR for discharge current densities 1-4 A/cm^2 at 0.5 and 2 Pa Ar; typical Te ~3 eV",
            "our_baseline_current_density_A_cm2": 10.0 / 50.0,
            "our_baseline_peak_ne_ir_m3": None if base_real is None else base_real["peak_ne_ir_m3"],
            "our_baseline_peak_Te_ir_eV": None if base_real is None else base_real["peak_Te_ir_eV"],
            "within_reported_ne_range": bool(
                base_real is not None and 1.0e18 <= base_real["peak_ne_ir_m3"] <= 1.0e19
            ),
            "within_expected_Te_2_5_eV": bool(base_real is not None and 2.0 <= base_real["peak_Te_ir_eV"] <= 5.0),
            "digitalization_error": "not applicable: literature range from narrative/table-free text; no digitized curve",
            "missing_conditions": "exact published waveform, target geometry and device-specific effective closure parameters not matched; current density 0.2 vs reported 1-4 A/cm^2",
            "assumption_differences": "reduced two-zone 0D IRM, effective SEE/other heating efficiencies and rarefaction closure; synthetic effective closures remain",
        }
        hipims1_ok = bool(
            base_real is not None
            and puech_real is not None
            and synth_base is not None
            and base_real["max_closure_relative"] <= 1.0e-5
            and puech_real["max_closure_relative"] <= 1.0e-5
            and base_real["validity_fraction"] >= 0.95
            and puech_real["validity_fraction"] >= 0.95
            and baseline_state_roundtrip
            and baseline_electrical_ok
            and baseline_credibility == "mixed_synthetic_external_sources"
            and init_diff is not None
            and init_diff < 1.0e-3
            and low_te_ok
            and literature_row["within_reported_ne_range"]
            and literature_row["within_expected_Te_2_5_eV"]
        )
        _write_csv(TABLES / "benchmark_hipims_cases.csv", pd.DataFrame(hipims_rows))
        _write_json(TABLES / "benchmark_hipims_literature_check.json", literature_row)
        _write_json(
            TABLES / "benchmark_hipims_baseline.json",
            {
                "baseline_ieej": None
                if base_real is None
                else {
                    k: base_real[k]
                    for k in (
                        "n_periods",
                        "peak_Te_ir_eV",
                        "peak_ne_ir_m3",
                        "min_Te_ir_eV",
                        "validity_fraction",
                        "max_closure_relative",
                        "elapsed_s",
                    )
                },
                "baseline_puech": None
                if puech_real is None
                else {
                    k: puech_real[k]
                    for k in (
                        "n_periods",
                        "peak_Te_ir_eV",
                        "peak_ne_ir_m3",
                        "min_Te_ir_eV",
                        "validity_fraction",
                        "max_closure_relative",
                        "elapsed_s",
                    )
                },
                "baseline_synthetic": None
                if synth_base is None
                else {
                    k: synth_base[k]
                    for k in (
                        "n_periods",
                        "peak_Te_ir_eV",
                        "peak_ne_ir_m3",
                        "min_Te_ir_eV",
                        "validity_fraction",
                        "max_closure_relative",
                        "elapsed_s",
                    )
                },
                "initial_state_sensitivity_max_relative": init_diff,
                "low_te_rate_behavior": low_te_rates,
                "literature_check": literature_row,
            },
        )
        add_check(
            "P7-HIPIMS-01",
            "HiPIMS real-data baseline (IEEJ/Puech + ALADDIN Al + literature target): low-Te validity coverage, periodic/electrical closure, initial-state sensitivity and Gudmundsson 2020 literature range check",
            validation_type="literature_and_real_data_model_benchmark",
            passed=hipims1_ok,
            value={
                "baseline_ieej": None
                if base_real is None
                else {
                    "n_periods": base_real["n_periods"],
                    "peak_Te_ir_eV": base_real["peak_Te_ir_eV"],
                    "peak_ne_ir_m3": base_real["peak_ne_ir_m3"],
                    "min_Te_ir_eV": base_real["min_Te_ir_eV"],
                    "validity_fraction": base_real["validity_fraction"],
                    "max_closure_relative": base_real["max_closure_relative"],
                    "credibility": baseline_credibility,
                },
                "baseline_puech_validity_fraction": None if puech_real is None else puech_real["validity_fraction"],
                "synthetic_validity_fraction": None if synth_base is None else synth_base["validity_fraction"],
                "initial_state_sensitivity_max_relative": init_diff,
                "literature_check": literature_row,
            },
            threshold="real-data baseline converges, closure<=1e-5, validity fraction>=0.95 (low-Te real data cover 0.03-5 eV), initial-state agreement<1e-3, peak ne in 1e18-1e19 m^-3 and Te in 2-5 eV with condition caveat",
            evidence="tables/benchmark_hipims_baseline.json; benchmark_hipims_literature_check.json; states/ar_al_hipims_real_ieej_lit_target.json",
        )
        headline.update(
            {
                "hipims_real_ieeej_peak_Te_eV": None if base_real is None else base_real["peak_Te_ir_eV"],
                "hipims_real_ieeej_peak_ne_m3": None if base_real is None else base_real["peak_ne_ir_m3"],
                "hipims_real_ieeej_validity_fraction": None if base_real is None else base_real["validity_fraction"],
                "hipims_synthetic_validity_fraction": None if synth_base is None else synth_base["validity_fraction"],
                "hipims_initial_state_max_rel_diff": init_diff,
                "hipims_literature_range_within_ne": literature_row["within_reported_ne_range"],
            }
        )

        # ---------------------------------------------------------- P7-HIPIMS-02
        print("[7/11] HiPIMS multi-power/pressure/waveform scan, closure uncertainty and cycle residuals")
        # Multi-condition scan (reuse baseline for 600 V / 10 A / 100 us / 0.5 Pa).
        power_cases = [(550.0, 7.0), (650.0, 11.0)]
        for voltage, current in power_cases:
            wf = build_trapezoidal_pulse_waveform(
                period_s=1.0e-3,
                on_voltage_V=-voltage,
                on_current_A=current,
                pulse_duration_s=1.0e-4,
                rise_s=1.0e-5,
                fall_s=1.0e-5,
                current_delay_s=1.0e-5,
                n_uniform=61,
            )
            cached_hipims(f"power_{voltage:.0f}V_{current:.0f}A", waveform=wf)
        for pressure in (1.0, 2.0):
            cached_hipims(f"pressure_{pressure:g}Pa", pressure_Pa=pressure)
        for pulse_us in (150.0, 200.0):
            wf = build_trapezoidal_pulse_waveform(
                period_s=1.0e-3,
                on_voltage_V=-600.0,
                on_current_A=10.0,
                pulse_duration_s=pulse_us * 1.0e-6,
                rise_s=1.0e-5,
                fall_s=1.0e-5,
                current_delay_s=1.0e-5,
                n_uniform=61,
            )
            cached_hipims(f"pulse_{pulse_us:.0f}us", waveform=wf)
        scan_labels = [
            "power_550V_7A",
            "baseline_ieej_lit_al",
            "power_650V_11A",
            "pressure_1Pa",
            "pressure_2Pa",
            "pulse_150us",
            "pulse_200us",
        ]
        scan_converged = all(label in hipims_cache and "error" not in hipims_cache[label] for label in scan_labels)
        scan_closure_ok = all(
            hipims_cache[label]["max_closure_relative"] <= 1.0e-5
            for label in scan_labels
            if label in hipims_cache and "error" not in hipims_cache[label]
        )
        # Closure uncertainty sweep ±15% around baseline.
        uncertainty_rows = []
        baseline_closures = {
            "see_heating_efficiency": 0.7,
            "other_heating_efficiency": 0.1,
            "rarefaction_coupling": 10.0,
            "self_sputter_yield_ratio": self_ratio_al,
        }
        for param_name, base_value in baseline_closures.items():
            for scale in (0.85, 1.15):
                label = f"unc_{param_name}_{scale:.2f}"
                overrides = {param_name: base_value * scale}
                res = cached_hipims(label, **overrides)
                uncertainty_rows.append(
                    {
                        "parameter": param_name,
                        "base_value": base_value,
                        "scale": scale,
                        "value": base_value * scale,
                        "converged": res is not None,
                        "peak_Te_ir_eV": None if res is None else res["peak_Te_ir_eV"],
                        "peak_ne_ir_m3": None if res is None else res["peak_ne_ir_m3"],
                        "max_closure_relative": None if res is None else res["max_closure_relative"],
                    }
                )
        uncertainty_ok = all(row["converged"] for row in uncertainty_rows)
        _write_csv(TABLES / "benchmark_hipims_closure_uncertainty.csv", pd.DataFrame(uncertainty_rows))
        _write_csv(TABLES / "benchmark_hipims_cases.csv", pd.DataFrame(hipims_rows))
        # Cycle residual and initial-state residual summary.
        cycle_rows = []
        for label in scan_labels:
            res = hipims_cache.get(label)
            if res is None or "error" in res:
                continue
            cycle_rows.append(
                {
                    "case": label,
                    "n_periods": res["n_periods"],
                    "final_resolved_max_log_state_change": res["period_metrics"].get(
                        "final_resolved_max_log_state_change"
                    ),
                    "max_closure_relative": res["max_closure_relative"],
                    "pulse_energy_imbalance_relative": res["period_metrics"].get(
                        "pulse_energy_imbalance_relative"
                    ),
                    "within_rates_validity_fraction_all_zones": res["validity_fraction"],
                    "min_Te_ir_eV": res["min_Te_ir_eV"],
                    "peak_Te_ir_eV": res["peak_Te_ir_eV"],
                    "peak_ne_ir_m3": res["peak_ne_ir_m3"],
                }
            )
        _write_csv(TABLES / "benchmark_hipims_cycle_residuals.csv", pd.DataFrame(cycle_rows))
        ne_unc_range = [
            row["peak_ne_ir_m3"]
            for row in uncertainty_rows
            if row["peak_ne_ir_m3"] is not None
        ]
        hipims2_ok = bool(
            scan_converged
            and scan_closure_ok
            and uncertainty_ok
            and len(cycle_rows) == len(scan_labels)
            and all(row["within_rates_validity_fraction_all_zones"] >= 0.95 for row in cycle_rows)
        )
        add_check(
            "P7-HIPIMS-02",
            "HiPIMS multi-power/pressure/waveform scan and ±15% key effective-closure uncertainty sweep; cycle residual and validity-domain monitoring",
            validation_type="numerical_stability_and_uncertainty",
            passed=hipims2_ok,
            value={
                "scan_cases": scan_labels,
                "all_scan_converged": scan_converged,
                "all_uncertainty_sweep_converged": uncertainty_ok,
                "uncertainty_peak_ne_range_m3": [min(ne_unc_range), max(ne_unc_range)] if ne_unc_range else None,
                "min_validity_fraction": min(
                    row["within_rates_validity_fraction_all_zones"] for row in cycle_rows
                )
                if cycle_rows
                else None,
            },
            threshold="all power/pressure/waveform cases and ±15% closure perturbations converge with closure<=1e-5 and validity fraction>=0.95",
            evidence="tables/benchmark_hipims_cases.csv; benchmark_hipims_cycle_residuals.csv; benchmark_hipims_closure_uncertainty.csv",
        )
        headline.update(
            {
                "hipims_scan_cases_converged": scan_converged,
                "hipims_uncertainty_sweep_converged": uncertainty_ok,
                "hipims_uncertainty_peak_ne_min_m3": min(ne_unc_range) if ne_unc_range else None,
                "hipims_uncertainty_peak_ne_max_m3": max(ne_unc_range) if ne_unc_range else None,
            }
        )

        # ------------------------------------------------------------ P7-BOHM-01
        print("[8/11] Bohm target-current diagnostic vs input current distribution (DCMS and IRM conditions)")
        bohm_rows = []
        dcms_bohm_ok = True
        for voltage in (-300.0, -350.0, -400.0):
            for pressure in (0.5, 1.0):
                try:
                    model, _, _ = build_mode_b_model(
                        ieej,
                        metal_real,
                        lit_al,
                        voltage_V=voltage,
                        current_A=2.0,
                        target_area_m2=0.005,
                        volume_m3=0.01,
                        effective_wall_loss_area_m2=0.05,
                        gas_pressure_Pa=pressure,
                        gas_temperature_K=300.0,
                        gas_exchange_frequency_per_s=50.0,
                        metal_loss_frequency_per_s=200.0,
                        power_coupling_efficiency=0.7,
                        edge_to_center_ratio=0.5,
                        target_edge_to_center_ratio=0.92,
                    )
                    steady = solve_steady_metal(model)
                    ratio = float(steady.diagnostics.target_current_ratio_bohm_to_measured)
                    bohm_rows.append(
                        {
                            "model": "ar_metal_dcms",
                            "case": f"Al_{-voltage:.0f}V_{pressure:g}Pa",
                            "condition": f"V={voltage}V,p={pressure}Pa,I=2A,target=Al",
                            "bohm_to_input_current_ratio": ratio,
                            "median_active_ratio": ratio,
                            "target_edge_to_center_ratio": 0.92,
                            "converged": True,
                        }
                    )
                    dcms_bohm_ok = dcms_bohm_ok and math.isfinite(ratio) and ratio > 0.0
                except Exception as exc:  # noqa: BLE001
                    dcms_bohm_ok = False
                    bohm_rows.append(
                        {
                            "model": "ar_metal_dcms",
                            "case": f"Al_{-voltage:.0f}V_{pressure:g}Pa",
                            "condition": f"V={voltage}V,p={pressure}Pa,I=2A,target=Al",
                            "bohm_to_input_current_ratio": None,
                            "median_active_ratio": None,
                            "target_edge_to_center_ratio": 0.92,
                            "converged": False,
                            "error": str(exc),
                        }
                    )
        irm_bohm_ok = True
        irm_cases_used = []
        for label in scan_labels:
            res = hipims_cache.get(label)
            if res is None or "error" in res:
                irm_bohm_ok = False
                continue
            ratio = res["bohm_ratio_median"]
            irm_cases_used.append(label)
            bohm_rows.append(
                {
                    "model": "ar_metal_hipims_irm",
                    "case": label,
                    "condition": "IR-zone Bohm target current vs imposed waveform current (h_t=0.5 diagnostic)",
                    "bohm_to_input_current_ratio": None,
                    "median_active_ratio": ratio,
                    "target_edge_to_center_ratio": 0.5,
                    "converged": True,
                }
            )
            irm_bohm_ok = irm_bohm_ok and ratio is not None and math.isfinite(ratio) and ratio > 0.0
        _write_csv(TABLES / "benchmark_bohm_current_distribution.csv", pd.DataFrame(bohm_rows))
        dcms_ratios = [
            row["median_active_ratio"]
            for row in bohm_rows
            if row["model"] == "ar_metal_dcms" and row["median_active_ratio"] is not None
        ]
        irm_ratios = [
            row["median_active_ratio"]
            for row in bohm_rows
            if row["model"] == "ar_metal_hipims_irm" and row["median_active_ratio"] is not None
        ]
        bohm_ok = bool(dcms_bohm_ok and irm_bohm_ok and len(dcms_ratios) >= 6 and len(irm_ratios) >= 5)
        add_check(
            "P7-BOHM-01",
            "Bohm target-current diagnostic vs input current across 6 DCMS voltage/pressure conditions and HiPIMS power/pressure/waveform conditions (imposed-flux limitation documented)",
            validation_type="diagnostic_distribution_and_closure_audit",
            passed=bohm_ok,
            value={
                "dcms_conditions": len(dcms_ratios),
                "dcms_ratio_range": [min(dcms_ratios), max(dcms_ratios)] if dcms_ratios else None,
                "dcms_ratio_median": float(np.median(dcms_ratios)) if dcms_ratios else None,
                "irm_conditions": len(irm_ratios),
                "irm_median_ratio_range": [min(irm_ratios), max(irm_ratios)] if irm_ratios else None,
                "note": "Target flux is imposed from I/(e A (1+gamma)); Bohm current is diagnostic only and not self-consistently equal to input current.",
            },
            threshold="DCMS >=6 and IRM >=5 conditions yield finite positive diagnostic ratios across operating conditions; distribution reported (not forced to unity)",
            evidence="tables/benchmark_bohm_current_distribution.csv; benchmark_dcms_real_and_synthetic.csv; benchmark_hipims_cases.csv",
        )
        headline.update(
            {
                "bohm_dcms_conditions": len(dcms_ratios),
                "bohm_dcms_ratio_min": min(dcms_ratios) if dcms_ratios else None,
                "bohm_dcms_ratio_max": max(dcms_ratios) if dcms_ratios else None,
                "bohm_dcms_ratio_median": float(np.median(dcms_ratios)) if dcms_ratios else None,
                "bohm_irm_conditions": len(irm_ratios),
                "bohm_irm_median_ratio_min": min(irm_ratios) if irm_ratios else None,
                "bohm_irm_median_ratio_max": max(irm_ratios) if irm_ratios else None,
            }
        )

        # --------------------------------------------------------- P7-SURFACE-01
        print("[9/11] Independent surface-reaction ODE solver and sputter/SEE literature comparison")
        berg_check = _independent_berg_reference()
        _write_json(TABLES / "benchmark_surface_independent_solver.json", berg_check)
        surface_ok = bool(
            berg_check["independent_success"]
            and berg_check["production_success"]
            and berg_check["max_rel_state_error"] < 1.0e-3
            and berg_check["collector_compound_flux_relative_error"] < 1.0e-9
            and target_formula_ok
        )
        add_check(
            "P7-SURFACE-01",
            "Independent Radau implementation of Berg equations matches production solver on legacy literature-traceable O2 protocol; independent sputter/SEE formula check",
            validation_type="independent_program_benchmark",
            passed=surface_ok,
            value=berg_check,
            threshold="independent vs production state relative error <1e-3; deposition flux formula <1e-9; literature target formula <1e-12; surface parameters legacy-traceable/synthetic-completed noted",
            evidence="tables/benchmark_surface_independent_solver.json; benchmark_literature_target_closure.json",
        )
        headline.update(
            {
                "berg_independent_max_rel_state_error": berg_check["max_rel_state_error"],
                "berg_independent_flux_rel_error": berg_check["collector_compound_flux_relative_error"],
            }
        )

        # --------------------------------------------------------- P7-INTEROP-01
        print("[10/11] ArSpec CR request closed-loop cases for real pure-Ar and Ar-Al DCMS states")
        pure_ar_state = pure_states["nifs_ieej"]
        dcms_al_state = dcms_states["al_real_ieej_lit_target"]
        hipims_state = base_real["state"] if base_real is not None else None
        pure_req = build_arspec_cr_request(
            pure_ar_state, request_id="phase7-pure-ar-real-ieeej", schema_version="0.1.0"
        )
        dcms_req = build_arspec_cr_request(
            dcms_al_state, request_id="phase7-ar-al-dcms-real-ieeej", schema_version="0.1.0"
        )
        hipims_req = (
            build_arspec_cr_request(
                hipims_state, request_id="phase7-ar-al-hipims-real-ieeej", schema_version="0.1.0"
            )
            if hipims_state is not None
            else None
        )
        validate_arspec_cr_request(pure_req)
        validate_arspec_cr_request(dcms_req)
        if hipims_req is not None:
            validate_arspec_cr_request(hipims_req)
        pure_req_path = write_arspec_cr_request(pure_req, INTEROP / "arspec_request_pure_ar_real_v0.1.json")
        dcms_req_path = write_arspec_cr_request(dcms_req, INTEROP / "arspec_request_ar_al_dcms_real_v0.1.json")
        docs_sample = ROOT / "docs" / "interop" / "sample_arspec_cr_request_real_ar_v0.1.json"
        write_arspec_cr_request(pure_req, docs_sample)
        if hipims_req is not None:
            write_arspec_cr_request(hipims_req, INTEROP / "arspec_request_ar_al_hipims_real_v0.1.json")
        pure_rec = load_arspec_cr_request(pure_req_path)["records"][0]
        dcms_rec = load_arspec_cr_request(dcms_req_path)["records"][0]
        pure_semantics_ok = bool(
            pure_rec["ar_ground_m3"] == float(pure_ar_state.species_densities_m3["Ar"][0, 0])
            and pure_rec["ar_ion_m3"] == float(pure_ar_state.species_densities_m3["Ar+"][0, 0])
            and math.isclose(
                pure_rec["total_ar_m3"],
                float(
                    pure_ar_state.species_densities_m3["Ar"][0, 0]
                    + pure_ar_state.species_densities_m3["Ar+"][0, 0]
                ),
                rel_tol=1.0e-9,
            )
            and pure_rec["electron_temperature_eV"] == pytest_approx(pure_ar_state.electron_temperature_eV[0, 0])
            and pure_rec["electron_density_m3"] == pytest_approx(pure_ar_state.electron_density_m3[0, 0])
            and pure_req["eedf"]["available"] is True
            and pure_req["mapping"]["ar_star_is_spectroscopic_level"] is False
            and pure_req["spectral_forward"]["included"] is False
        )
        dcms_semantics_ok = bool(
            dcms_rec["ar_ground_m3"] == pytest_approx(dcms_al_state.species_densities_m3["Ar"][0, 0])
            and dcms_rec["ar_ion_m3"] == pytest_approx(dcms_al_state.species_densities_m3["Ar+"][0, 0])
            and dcms_req["eedf"]["available"] is True
            and dcms_req["spectral_forward"]["included"] is False
            and dcms_req["records"][0]["time_s"] == 0.0
            and dcms_req["records"][0]["zone_id"] == "chamber"
        )
        hipims_semantics_ok = bool(
            hipims_req is not None
            and len(hipims_req["records"]) == hipims_state.n_times * hipims_state.n_zones
            and hipims_req["handling"]["time_resolved"] is True
            and hipims_req["handling"]["multi_zone"] is True
            and hipims_req["eedf"]["available"] is False
            and all(record["ar_star_is_spectroscopic_level"] is False for record in hipims_req["records"])
        )
        interop_ok = bool(pure_semantics_ok and dcms_semantics_ok and hipims_semantics_ok)
        interop_summary = {
            "pure_ar_request": {
                "path": _rel(pure_req_path),
                "records": len(pure_req["records"]),
                "eedf_available": pure_req["eedf"]["available"],
                "source_state": pure_req["source_state"],
                "warnings": pure_req["warnings"],
            },
            "ar_al_dcms_request": {
                "path": _rel(dcms_req_path),
                "records": len(dcms_req["records"]),
                "eedf_available": dcms_req["eedf"]["available"],
                "source_state": dcms_req["source_state"],
            },
            "ar_al_hipims_request": None
            if hipims_req is None
            else {
                "path": _rel(INTEROP / "arspec_request_ar_al_hipims_real_v0.1.json"),
                "records": len(hipims_req["records"]),
                "eedf_available": hipims_req["eedf"]["available"],
                "handling": hipims_req["handling"],
            },
            "docs_sample": _rel(docs_sample),
            "pure_semantics_ok": pure_semantics_ok,
            "dcms_semantics_ok": dcms_semantics_ok,
            "hipims_semantics_ok": hipims_semantics_ok,
        }
        _write_json(INTEROP / "interop_phase7_summary.json", interop_summary)
        add_check(
            "P7-INTEROP-01",
            "ArSpec CR request closed-loop samples for real pure-Ar, Ar-Al DCMS and Ar-Al HiPIMS states: Ar/Ar+/total Ar, ne, Te, EEDF, time/zone semantics verified",
            validation_type="interoperability_contract",
            passed=interop_ok,
            value=interop_summary,
            threshold="mapping values equal source states; EEDF present for steady states and unavailable for time/zone-resolved state; Ar* not spectroscopic; spectral_forward excluded",
            evidence="interop/arspec_request_pure_ar_real_v0.1.json; interop/arspec_request_ar_al_dcms_real_v0.1.json; interop/interop_phase7_summary.json; docs/interop/sample_arspec_cr_request_real_ar_v0.1.json",
        )
        headline.update(
            {
                "interop_pure_ar_records": len(pure_req["records"]),
                "interop_dcms_records": len(dcms_req["records"]),
                "interop_hipims_records": None if hipims_req is None else len(hipims_req["records"]),
                "interop_real_semantics_ok": interop_ok,
            }
        )

        # ------------------------------------------------------------- P7-UI-01
        print("[11/11] UI local-manifest loading and real-data DCMS/pure-Ar execution")
        ui_summary = _apptest_local_assets()
        ui_ok = bool(
            not ui_summary["exceptions"]
            and not ui_summary["errors"]
            and ui_summary["ar_state_present"]
            and ui_summary["dcms_state_present"]
            and ui_summary["ar_dataset_id"] == "ar_nifs_ieej_20261224"
            and ui_summary["ar_credibility"] == "mixed_synthetic_external_sources"
            and ui_summary["dcms_ar_dataset_id"] == "ar_nifs_ieej_20261224"
            and ui_summary["dcms_metal_dataset_id"] == "ar_metal_nifs_aladdin_20261230"
            and ui_summary["dcms_target_source_class"] == "literature"
            and ui_summary["dcms_credibility"] == "mixed_synthetic_external_sources"
            and ui_summary["preview_credibility"] == "mixed_synthetic_external_sources"
        )
        _write_json(TABLES / "ui_phase7_local_assets.json", ui_summary)
        add_check(
            "P7-UI-01",
            "Unified Streamlit workbench loads local real Ar/metal manifests and literature target manifest, runs pure-Ar and DCMS steady cases, and shows consistent mixed credibility",
            validation_type="software_ui_integration",
            passed=ui_ok,
            value=ui_summary,
            threshold="zero exceptions/errors; pure Ar and DCMS states use real local datasets; target source_class literature; preview/state credibility mixed_synthetic_external_sources",
            evidence="tables/ui_phase7_local_assets.json",
        )
        headline.update(
            {
                "ui_local_assets_passed": ui_ok,
                "ui_preview_credibility": ui_summary["preview_credibility"],
                "ui_dcms_credibility": ui_summary["dcms_credibility"],
            }
        )

    else:
        # ========================================================== INTERFACE MODE
        print("[interface] Running closeout/interface-only checks without local raw data")
        target_al = get_bundled_synthetic_target("Al")
        neg = dcms_electrical_operating_point(target_al, -350.0, 2.0, 0.005, 0.7, 20.0)
        no_vp = dcms_electrical_operating_point(target_al, -350.0, 2.0, 0.005, 0.7, 0.0)
        sign_ok = math.isclose(neg["ion_impact_energy_eV"], 370.0) and math.isclose(neg["ion_impact_energy_eV"], no_vp["ion_impact_energy_eV"] + 20.0)
        synth_ar = load_bundled_synthetic_dataset()
        synth_metal = load_bundled_synthetic_metal_dataset()
        synth_cred = assemble_model_credibility(
            ar_rates=synth_ar,
            metal_rates=synth_metal,
            target=target_al,
            waveform={"kind": "trapezoidal", "source_class": "synthetic"},
            closure_parameters={"rarefaction_coupling": 10.0},
            model_id="ar_metal_hipims_irm_0d_two_zone",
        )
        add_check(
            "P7-CLOSEOUT-01",
            "Phase 6 closeout interface smoke (local raw data absent): sign conventions, source-class consistency and credibility components",
            validation_type="closeout_governance",
            passed=bool(
                sign_ok
                and {c["component"] for c in synth_cred["components"]}
                >= {"effective_closures", "waveform"}
            ),
            value={
                "sign_ok": sign_ok,
                "credibility_status": synth_cred["status"],
                "components": sorted(c["component"] for c in synth_cred["components"]),
            },
            threshold="interface/closeout checks pass; local physical benchmarks skipped",
            evidence="synthetic bundled datasets",
        )
        registry = load_data_requirement_registry()
        req_summary = requirement_summary(registry)
        add_check(
            "P7-DATA-01",
            "Requirement registry metadata validation (local raw data absent; ingestion benchmarks skipped)",
            validation_type="data_physical_ingestion",
            passed=bool(all(item.get("phase7_status") for item in registry["requirements"])),
            value={"phase7_status_counts": req_summary["phase7_status_counts"]},
            threshold="all 27 requirements have phase7_status; local data absent in this environment",
            evidence="src/pvdplasmatwin/data/manifests/data_requirement_registry_v0.1.json",
        )
        headline.update(
            {
                "mode": "interface_only_local_data_absent",
                "phase7_status_counts": req_summary["phase7_status_counts"],
                "local_raw_sources_present": False,
            }
        )

    # ------------------------------------------------------------------- summary
    all_passed = all(check["status"] == "PASS" for check in checks)
    if not local_available:
        gate = INTERFACE_GATE if all_passed else "FAILED"
    else:
        gate = FULL_GATE if all_passed else "FAILED"
    elapsed = time.perf_counter() - started
    validation_regimes = {
        "numerical_validation": {
            "status": "PASS" if all_passed else "FAIL",
            "scope": "solver/closure/identity/format/roundtrip/UI checks",
        },
        "independent_physical_data_validation": {
            "status": "PASS" if local_available and all_passed else ("NOT_RUN_LOCAL_DATA_ABSENT" if not local_available else "FAIL"),
            "scope": "module-level real-data benchmarks: cross-section/rate integration, pure-Ar global model, Ar-Al/Cu DCMS, HiPIMS real-data/Literature range, sputter/SEE literature fits, independent surface ODE solver",
            "caveats": "Data/model comparisons only; no complete device dataset; effective closures remain synthetic; HiPIMS literature check uses open-access range with condition mismatch; local-only raw data license restricts redistribution.",
        },
        "device_level_physical_validation": {
            "status": "BLOCKED",
            "performed": False,
            "reason": "No licensed device-complete dataset (geometry + V/I waveform + measured plasma observables); module-level benchmarks performed in Phase 7 do not replace device validation.",
        },
    }
    summary = {
        "phase": "Phase 7",
        "generated_at": _utc_now(),
        "gate_status": gate,
        "local_data_mode": "full_local_physical_data" if local_available else "interface_only_local_data_absent",
        "scope": (
            "module-level independent physical data/model benchmarks with local-only real datasets; device-level physical validation remains BLOCKED; no real-device control"
        ),
        "validation_regimes": validation_regimes,
        "checks": checks,
        "headline": headline,
        "elapsed_s": round(elapsed, 2),
        "artifacts": {
            "tables": sorted(_rel(path) for path in TABLES.glob("*")),
            "states": sorted(_rel(path) for path in STATES.glob("*.json")),
            "interop": sorted(_rel(path) for path in INTEROP.glob("*")),
            "configs": sorted(_rel(path) for path in CONFIGS.glob("**/*.json")),
            "report": "phase7_report.md",
            "run_script": "scripts/run_phase7_validation.py",
        },
        "open_items": [
            "Device-level physical validation remains BLOCKED: no complete licensed device dataset; current independent benchmarks are module-level.",
            "All local-only physical datasets (LXCat Puech, NIFS/IEEJ, NIFS ALADDIN) require citation and license review before redistribution; raw files are not committed.",
            "Effective transport/closure parameters (wall loss, gas exchange, metal loss, eta_abs, IRM heating split/rarefaction/self-sputter scalar ratio) remain uncalibrated model assumptions (synthetic closure component).",
            "Al/Cu excitation/elastic/charge-exchange and surface-specific SEE curves are not included; SEE uses generic clean/contaminated metal range 0.07-0.16; no N2/AlN real surface data.",
            "HiPIMS literature comparison uses open-access Gudmundsson 2020 range with condition mismatch (0.2 vs 1-4 A/cm^2) and no digitized curve; no device validation claim.",
            "Mode B Bohm target current remains diagnostic only; IRM diagnostic uses approximate h_t; neither is forced equal to input current.",
        ],
    }
    _write_json(RESULTS / "phase7_validation_summary.json", summary)

    lines = []
    lines.append("# Phase 7 验证报告：物理数据接入与独立基准")
    lines.append("")
    lines.append(f"生成时间：{summary['generated_at']}  ")
    lines.append("命令：`python scripts/run_phase7_validation.py`  ")
    lines.append(f"状态：**{gate}**  ")
    lines.append(f"模式：`{summary['local_data_mode']}`；运行时间约 {elapsed:.1f} s")
    lines.append("")
    lines.append(
        "> **范围声明**：Phase 7 接入的真实外部物理数据仅保存在本地 `data_local/`（版权/许可限制，不入公开仓库）；"
        "本轮完成模块级独立数据/模型基准（截面/速率、纯 Ar 全局模型、Ar–Al/Cu DCMS、HiPIMS 真实数据与开放文献范围、"
        "溅射/SEE 文献拟合、独立表面 ODE 程序）。**器件级/完整装置物理验证仍为 BLOCKED**，未声称真实设备验证；"
        "有效输运/闭合参数仍未标定，仅作为显式合成的 effective closure 组件。"
    )
    lines.append("")
    lines.append("## 1. 验收检查结果")
    lines.append("")
    lines.append("| 检查 ID | 验证类型 | 内容 | 结果 | 判据/证据 |")
    lines.append("|---|---|---|---|---|")
    for check in checks:
        value_txt = json.dumps(to_jsonable(check["value"]), ensure_ascii=False)
        if len(value_txt) > 280:
            value_txt = value_txt[:277] + "..."
        lines.append(
            f"| {check['id']} | {check['validation_type']} | {check['description']} | **{check['status']}** | "
            f"{check['threshold']}；{check['evidence']}；value=`{value_txt}` |"
        )
    lines.append("")
    lines.append("## 2. 实际接入的物理数据与状态")
    lines.append("")
    if local_available:
        lines.append("本地实际获取并由 `scripts/ingest_local_physical_data.py` 解析为标准 `RateDataset` manifest 的真实数据（全部 `origin=external`、`redistributable=false`，raw 位于 `data_local/sources/`，不在版本库）：")
        lines.append("")
        lines.append("| 数据集 | 来源类 | 许可/引用 | 过程/处理 |")
        lines.append("|---|---|---|---|")
        lines.append("| `ar_nifs_ieej_20261224` | evaluated | NIFS/IEEJ Technical Report #853 (2001)，本地研究引用；需许可复核 | 1 elastic + 6 excitation 合并 + ionization（0–120/100 eV；Te 有效域 0.03–5 eV） |")
        lines.append("| `ar_lxcat_puech_20260911` | literature | LXCat Puech 数据库，禁止再分发/商业使用；Puech & Torchin 1986 | 1 elastic + 40 excitation 逐级求和合并 + ionization（0–150/200 eV；Te 有效域 0.03–5 eV） |")
        lines.append("| `ar_metal_nifs_aladdin_20261230` | evaluated | NIFS ALADDIN（Al BELFAST；Cu LOTZ），免费访问需引用，再分发需复核 | Al I / Cu I 电子碰撞电离（阈值 6.0/7.73 eV，1 MeV 上限；重复阈值点求平均） |")
        lines.append("| `ar_ionization_nifs_aladdin_20261224` | evaluated | NIFS ALADDIN Ar I BELFAST | 独立 Ar I 电离基准 |")
        lines.append("| `ar_plus_ionization_nifs_aladdin_20261224` | evaluated | NIFS ALADDIN Ar II BELFAST | 独立 Ar II 电离基准（当前求解器未跟踪 Ar II） |")
        lines.append("")
        lines.append("- 公开仓库新增 `ar_al_cu_literature_targets_v0.1`（CC BY 4.0，Gudmundsson 2020 开放获取综述 DOI 10.1088/1361-6595/abb7bd）：Al/Cu Ar+ 溅射拟合 `a E^b`（Al 0.0296/0.512；Cu 0.1421/0.468）、金属离子自溅射拟合（Al+ 0.1042/0.370；Cu+ 0.0691/0.556），SEE 通用清洁/污染金属 400 eV 参考 0.07/0.16（非材料专属）。")
        lines.append("- 27 项需求登记的处理状态分布：" + "，".join(f"`{k}`={v}" for k, v in requirement_summary(registry)["phase7_status_counts"].items()) + "；逐项证据见 `phase7/tables/phase7_data_requirement_status.csv`。")
    else:
        lines.append("本环境缺少本地受限原始数据（`data_local/sources/`）；已运行接口/收口冒烟，未运行真实数据基准。")
    lines.append("")
    lines.append("## 3. 独立基准与关键结果")
    lines.append("")
    if local_available and all_passed:
        lines.append("- **截面与速率积分**：独立直接数值积分（手工 log-log + 解析 Maxwell EEDF）与生产 `RateDataset`（600 点 EEDF 网格）在 Te=1/2/3/5 eV 的最大相对差为 `" + f"{headline.get('rate_integration_max_relative_error', float('nan')):.3e}" + "`（出现在 Te=1 eV 近阈电离，属 600 点 EEDF 离散误差；Te≥2 eV 时 <1%）；三套真实 Ar 电离数据集在 Te=1–5 eV 的 k_iz 最大/最小比值范围为 `1.37–2.49`，对应最大相对差 `(max-min)/min` 达 `" + f"{headline.get('ar_ionization_dataset_max_relative_spread', float('nan')):.2%}" + "`（Te=1 eV；真实评估数据差异，非单一真值）。")
        if headline.get("arspectwin_local_crosscheck_available"):
            lines.append(f"- **外部软件交叉核验**：本地 ArSpecTwin 预计算 Puech 激发速率与独立积分最大相对差 `{headline.get('arspectwin_local_crosscheck_max_rel_diff'):.2e}`（仅本地参考，不进入公开仓库/运行期依赖）。")
        lines.append(f"- **纯 Ar 全局模型（真实数据）**：NIFS/IEEJ -> Te=`{headline.get('pure_ar_real_ieeej_Te_eV'):.4f}` eV、ne=`{headline.get('pure_ar_real_ieeej_ne_m3'):.3e}` m^-3；LXCat Puech -> Te=`{headline.get('pure_ar_puech_Te_eV'):.4f}` eV、ne=`{headline.get('pure_ar_puech_ne_m3'):.3e}` m^-3；独立直接求解器与生产结果 Te/ne 相对差 `{headline.get('pure_ar_independent_rel_diff_Te'):.2e}`/`{headline.get('pure_ar_independent_rel_diff_ne'):.2e}`。")
        lines.append(f"- **Ar–Al/Cu DCMS（真实数据 + 文献靶闭合）**：Al（IEEJ+ALADDIN+文献靶）Te=`{headline.get('dcms_real_al_ieeej_Te_eV'):.4f}` eV、ne=`{headline.get('dcms_real_al_ieeej_ne_m3'):.3e}` m^-3、metal ion fraction=`{headline.get('dcms_real_al_ieeej_metal_frac'):.4f}`；Cu（IEEJ+ALADDIN+文献靶）Te=`{headline.get('dcms_real_cu_ieeej_Te_eV'):.4f}` eV、ne=`{headline.get('dcms_real_cu_ieeej_ne_m3'):.3e}` m^-3；靶拟合公式独立核验最大相对差 `{headline.get('literature_target_formula_max_rel_error'):.2e}`；文献自溅射/Ar+ 产额比 @300 eV：Al `{headline.get('literature_self_sputter_ratio_Al'):.3f}`、Cu `{headline.get('literature_self_sputter_ratio_Cu'):.3f}`。")
        lines.append(f"- **HiPIMS IRM（真实数据）**：基线峰值 Te_IR=`{headline.get('hipims_real_ieeej_peak_Te_eV'):.3f}` eV、ne_IR=`{headline.get('hipims_real_ieeej_peak_ne_m3'):.3e}` m^-3；真实数据有效域内占比 `{headline.get('hipims_real_ieeej_validity_fraction'):.3f}`（合成基准为 `{headline.get('hipims_synthetic_validity_fraction'):.3f}`，原 80.3% 低于 1 eV 问题通过真实低能截面数据 + 显式 0.03–5 eV 有效域解决，但 Maxwell EEDF 仍为假设）；不同初始态收敛结果最大相对差 `{headline.get('hipims_initial_state_max_rel_diff'):.2e}`；多功率/气压/脉宽扫描及 ±15% 闭合参数扫描均收敛（峰值 ne 范围 `{headline.get('hipims_uncertainty_peak_ne_min_m3'):.2e}–{headline.get('hipims_uncertainty_peak_ne_max_m3'):.2e}` m^-3）；Gudmundsson 2020 开放综述 IR ne 范围 1e18–1e19 m^-3（对应 1–4 A/cm²，本基线 0.2 A/cm²，工况差异已明确）包含本基线值。")
        lines.append(f"- **Bohm 电流诊断分布**：DCMS {headline.get('bohm_dcms_conditions')} 个电压/气压工况 ratio 范围 `[{headline.get('bohm_dcms_ratio_min'):.3f}, {headline.get('bohm_dcms_ratio_max'):.3f}]`（中位 `{headline.get('bohm_dcms_ratio_median'):.3f}`）；HiPIMS {headline.get('bohm_irm_conditions')} 个工况活跃期 ratio 中位数范围 `[{headline.get('bohm_irm_median_ratio_min'):.3f}, {headline.get('bohm_irm_median_ratio_max'):.3f}]`（h_t=0.5 诊断；靶通量仍由输入电流施加，非自洽求解）。")
        lines.append(f"- **表面反应独立程序**：独立 Radau 实现与生产 Berg 求解器最大相对状态差 `{headline.get('berg_independent_max_rel_state_error'):.2e}`，沉积通量公式相对差 `{headline.get('berg_independent_flux_rel_error'):.2e}`；legacy literature-traceable O2 参数集仅作迁移/模型基准，不是真实装置验证。")
        lines.append(f"- **ArSpec 接口闭环**：真实纯 Ar 状态 -> {headline.get('interop_pure_ar_records')} 条记录（EEDF 可用）；真实 Ar–Al DCMS -> {headline.get('interop_dcms_records')} 条记录；真实 HiPIMS -> {headline.get('interop_hipims_records')} 条时间/分区记录（EEDF 不可用、Ar* 排除于能级之外）；物理语义核对通过。")
        lines.append("- **UI 本地资产**：统一工作台成功加载本地真实 Ar/金属 manifest 与文献靶 manifest 并运行纯 Ar/DCMS，来源可信度 `mixed_synthetic_external_sources`、目标来源类 `literature`，异常/错误 0。")
    lines.append("")
    lines.append("## 4. 数值验证 / 独立物理验证 / 器件级验证分开统计")
    lines.append("")
    lines.append(f"- **数值验证**：`{validation_regimes['numerical_validation']['status']}`（闭合恒等式、求解器、格式、往返、UI 等）")
    lines.append(f"- **独立物理数据/模型基准（模块级）**：`{validation_regimes['independent_physical_data_validation']['status']}`（真实截面/速率数据、文献靶拟合、文献范围与独立程序对比；非完整装置验证）")
    lines.append(f"- **器件级物理验证**：`{validation_regimes['device_level_physical_validation']['status']}`（未执行：无许可完整装置数据集；明确阻塞）")
    lines.append("")
    lines.append("## 5. 可复现命令")
    lines.append("")
    lines.append("```bash")
    lines.append("python scripts/ingest_local_physical_data.py")
    lines.append("python -m pvdplasmatwin.cli rates --manifest data_local/rates/ar_nifs_ieej_20261224.manifest.json --allow-restricted-local --te 1 2 3 5")
    lines.append("python -m pvdplasmatwin.cli run-case --config examples/configs/local_only/condition_pure_ar_real_nifs_ieej_v0.1.json --output-dir out/phase7_pure_ar")
    lines.append("python -m pvdplasmatwin.cli run-case --config examples/configs/local_only/condition_ar_al_dcms_real_local_v0.1.json --output-dir out/phase7_dcms")
    lines.append("python -m pvdplasmatwin.cli run-case --config examples/configs/local_only/condition_ar_al_hipims_real_local_v0.1.json --output-dir out/phase7_hipims")
    lines.append("python scripts/run_phase7_validation.py --require-local-data")
    lines.append("```")
    lines.append("")
    lines.append("## 6. 物理局限与下一轮建议")
    lines.append("")
    for item in summary["open_items"]:
        lines.append(f"- {item}")
    lines.append("- **下一轮建议（需用户确认另立任务）**：获取许可的 Al/Cu 表面特定 SEE/溅射实验数据、N2/AlN 真实表面参数、完整 HiPIMS 波形与装置诊断数据以完成器件级验证；校准有效输运/闭合参数并传播其不确定度；为 ArSpec 光谱正演/标定另立跨项目任务，保持文件契约与运行期独立。")
    lines.append("")
    lines.append("## 7. 交付物")
    lines.append("")
    lines.append("- 数据摄取：`scripts/ingest_local_physical_data.py`、`src/pvdplasmatwin/data/external.py`、`src/pvdplasmatwin/data/manifests/local_physical_sources_v0.1.json`")
    lines.append("- 文献靶闭合：`src/pvdplasmatwin/data/manifests/ar_al_cu_literature_targets_v0.1.json`")
    lines.append("- 数据需求 Phase 7 状态：`docs/data_requirements.md`、`results/phase7/tables/phase7_data_requirement_status.csv`")
    lines.append("- 基准表：`results/phase7/tables/benchmark_*.csv/json`；状态：`results/phase7/states/`；互操作样例：`results/phase7/interop/`、`docs/interop/sample_arspec_cr_request_real_ar_v0.1.json`")
    lines.append("- 报告：`results/phase7_report.md`；摘要：`results/phase7_validation_summary.json`")
    lines.append("")
    with (RESULTS / "phase7_report.md").open("w", encoding="utf-8", newline="\n") as handle:
        handle.write("\n".join(lines) + "\n")

    print(f"gate={gate}")
    print(f"summary: {RESULTS / 'phase7_validation_summary.json'}")
    print(f"report: {RESULTS / 'phase7_report.md'}")
    if not all_passed:
        for check in checks:
            if check["status"] != "PASS":
                print(f"FAILED CHECK: {check['id']} value={check['value']} threshold={check['threshold']}")
    return 0 if all_passed else 1


def pytest_approx(value, rel=1.0e-9, abs_tol=1.0e-12) -> "_Approx":
    return _Approx(value, rel, abs_tol)


class _Approx:
    def __init__(self, expected, rel, abs_tol):
        self.expected = float(expected)
        self.rel = float(rel)
        self.abs_tol = float(abs_tol)

    def __eq__(self, other):
        return math.isclose(float(other), self.expected, rel_tol=self.rel, abs_tol=self.abs_tol)


if __name__ == "__main__":
    raise SystemExit(main())
