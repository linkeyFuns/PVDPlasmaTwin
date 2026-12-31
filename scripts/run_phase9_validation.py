"""Phase 9 validation: power closure, energy-loss benchmark, Cu-HiPIMS diagnostics and data closure."""

from __future__ import annotations

import argparse
from dataclasses import replace
import json
import math
from pathlib import Path
import sys
import time
import warnings

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from pvdplasmatwin.data import (  # noqa: E402
    load_bundled_literature_targets,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    load_data_requirement_registry,
    load_rate_dataset,
    requirement_summary,
)
from pvdplasmatwin.data.metal_targets import load_target_manifest  # noqa: E402
from pvdplasmatwin.discharge import (  # noqa: E402
    ArGlobalModel,
    ArGlobalParameters,
    HipimsIrmModel,
    IrmParameters,
    build_mode_b_model,
    build_trapezoidal_pulse_waveform,
    metal_solution_consistency,
    solve_periodic_hipims,
    solve_steady,
    solve_steady_metal,
)

LOCAL_RATES = ROOT / "data_local" / "rates"
BEB_MANIFEST = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_star_stepwise_beb_v0.1.manifest.json"
CU_SEE_MANIFEST = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_cu_buschhaus2022_see_target_v0.1.json"
AL_SEE_LOCAL_MANIFEST = LOCAL_RATES / "ar_al_marcak2015_see_target_v0.1.manifest.json"
BENCH_V02 = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_al_cu_literature_hipims_benchmarks_v0.2.json"
OUT = ROOT / "results" / "phase9"
TABLES = OUT / "tables"


def _write_json(path: Path, payload: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, ensure_ascii=False, indent=2, default=str) + "\n", encoding="utf-8")


def _write_csv(path: Path, frame: pd.DataFrame) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, encoding="utf-8-sig")


def _attempt_solve(model, *, initial_state=None, max_periods=10, method="BDF"):
    t0 = time.perf_counter()
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            sol = solve_periodic_hipims(
                model,
                initial_state=initial_state,
                outputs_per_period=21,
                max_periods=max_periods,
                method=method,
            )
        return {
            "status": "converged",
            "converged": True,
            "elapsed_s": time.perf_counter() - t0,
            "n_periods": int(sol.n_periods),
            "peak_Te_ir_eV": float(sol.summary["peak_Te_ir_eV"]),
            "peak_ne_ir_m3": float(sol.summary["peak_ne_ir_m3"]),
            "error_type": "",
            "error_message": "",
        }
    except Exception as exc:  # noqa: BLE001
        message = str(exc)
        status = "integration_failed" if "integration failed" in message.lower() else "not_converged"
        return {
            "status": status,
            "converged": False,
            "elapsed_s": time.perf_counter() - t0,
            "n_periods": None,
            "peak_Te_ir_eV": float("nan"),
            "peak_ne_ir_m3": float("nan"),
            "error_type": type(exc).__name__,
            "error_message": message[:500],
        }


def _scaled_excitation_dataset(dataset, factor: float):
    if factor == 1.0:
        return dataset
    processes = {}
    for pid, proc in dataset.processes.items():
        if pid == "cu_excitation_lumped" and proc.rate_model == "maxwellian_table":
            if factor <= 0.0:
                continue
            processes[pid] = replace(proc, maxwellian_rate_m3_s=proc.maxwellian_rate_m3_s * float(factor))
        else:
            processes[pid] = proc
    return replace(dataset, processes=processes)


def _irm_proxy_params(area: float, pressure: float = 0.5):
    return IrmParameters(
        volume_ir_m3=0.001,
        volume_bulk_m3=0.009,
        target_area_m2=area,
        effective_wall_loss_area_bulk_m2=0.05,
        gas_pressure_Pa=pressure,
        gas_exchange_frequency_per_s=1000.0,
        edge_to_center_ratio=0.5,
        target_edge_to_center_ratio=0.5,
        self_sputter_yield_ratio=1.2,
    )


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--require-local-data", action="store_true")
    args = parser.parse_args(argv)
    OUT.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    checks: list[dict] = []
    headline: dict = {}

    def add(check_id, name, passed, value, threshold, evidence="", validation_type="phase9"):
        checks.append({
            "id": check_id,
            "name": name,
            "validation_type": validation_type,
            "status": "PASS" if passed else "FAIL",
            "passed": bool(passed),
            "value": value,
            "threshold": threshold,
            "evidence": evidence,
        })
        print(f"[{'PASS' if passed else 'FAIL'}] {check_id}: {name}")

    # ---------------------------------------------------------- P9-POWER-01
    ar_syn = load_bundled_synthetic_dataset()
    metal_syn = load_bundled_synthetic_metal_dataset()
    cu_see = load_target_manifest(CU_SEE_MANIFEST)["Cu"]
    low_wf = build_trapezoidal_pulse_waveform(
        period_s=1.0,
        on_voltage_V=-0.1,
        on_current_A=1.0,
        pulse_duration_s=0.1,
        rise_s=1.0e-3,
        fall_s=1.0e-3,
        current_delay_s=0.0,
        n_uniform=31,
    )
    low_params = IrmParameters(
        volume_ir_m3=0.001,
        volume_bulk_m3=0.009,
        target_area_m2=0.005,
        effective_wall_loss_area_bulk_m2=0.05,
        plasma_potential_V=20.0,
    )
    low_model = HipimsIrmModel(ar_syn, metal_syn, cu_see, low_params, low_wf)
    low_terms = low_model.electrical_terms(-0.1, 1.0)
    grid_rows = []
    power_ok = True
    for v_target in (-0.1, -0.5, -1.0, -5.0, -10.0, -350.0):
        for vp in (0.0, 20.0):
            params = replace(low_params, plasma_potential_V=vp)
            wf = build_trapezoidal_pulse_waveform(
                period_s=1.0,
                on_voltage_V=v_target,
                on_current_A=1.0,
                pulse_duration_s=0.1,
                rise_s=1.0e-3,
                fall_s=1.0e-3,
                current_delay_s=0.0,
                n_uniform=21,
            )
            model = HipimsIrmModel(ar_syn, metal_syn, cu_see, params, wf)
            e = model.electrical_terms(v_target, 1.0)
            ok = bool(
                0.0 <= e["absorbed_heating_power_W"] <= e["electrical_power_W"] + 1.0e-15
                and math.isclose(e["ion_target_external_power_W"] + e["see_sheath_external_power_W"], e["electrical_power_W"], rel_tol=1e-12, abs_tol=1e-15)
                and math.isclose(e["ion_target_power_W"] + e["see_sheath_power_W"], e["electrical_power_W"] + e["plasma_potential_power_W"], rel_tol=1e-12, abs_tol=1e-15)
                and math.isclose(e["plasma_potential_ion_power_W"] + e["plasma_potential_see_power_W"], e["plasma_potential_power_W"], rel_tol=1e-12, abs_tol=1e-15)
            )
            power_ok = power_ok and ok
            grid_rows.append({
                "V_target_V": v_target,
                "V_plasma_V": vp,
                "P_elec_W": e["electrical_power_W"],
                "P_abs_W": e["absorbed_heating_power_W"],
                "P_ion_ext_W": e["ion_target_external_power_W"],
                "P_see_ext_W": e["see_sheath_external_power_W"],
                "P_plasma_pot_W": e["plasma_potential_power_W"],
                "seen_ok": ok,
            })
    _write_csv(TABLES / "power_closure_low_voltage_grid.csv", pd.DataFrame(grid_rows))
    add(
        "P9-POWER-01",
        "Low-target-voltage power conservation with external/plasma-potential separation",
        power_ok,
        {
            "historical_case_V_minus0.1_Vp20_I1": {k: low_terms[k] for k in ("electrical_power_W", "absorbed_heating_power_W", "see_heating_power_W", "other_heating_power_W", "plasma_potential_power_W")},
            "n_grid_points": len(grid_rows),
            "all_points_0_le_Pabs_le_Pelec_and_identities": power_ok,
        },
        "0 <= P_abs <= P_elec and P_ion_ext+P_see_ext=P_elec, P_ion+P_see=P_elec+P_plasma_pot on all tested low-voltage/high-Vp points",
        "results/phase9/tables/power_closure_low_voltage_grid.csv",
        validation_type="numerical_physics_consistency",
    )
    headline["power_closure_ok"] = power_ok

    # ---------------------------------------------------------- P9-DATA-01
    registry = load_data_requirement_registry()
    summary = requirement_summary(registry)
    current_counts = summary["current_status_counts"]
    history_ok = all(isinstance(item.get("status_history"), list) and len(item.get("status_history", [])) >= 1 for item in registry["requirements"])
    data_ok = bool(
        sum(current_counts.values()) == len(registry["requirements"])
        and len(registry["requirements"]) >= 27
        and history_ok
        and summary["phase7_status_counts"]["acquired_callable"] == 9
        and current_counts.get("partially_acquired_callable", 0) >= 4
    )
    add(
        "P9-DATA-01",
        "Unified current data-status field with preserved Phase 7/8 status history",
        data_ok,
        {
            "n_requirements": len(registry["requirements"]),
            "current_status_counts": current_counts,
            "phase7_status_counts": summary["phase7_status_counts"],
            "history_complete": history_ok,
        },
        "current_status present for all requirements; history retained; Phase 7 acquired_callable count preserved (9)",
        "src/pvdplasmatwin/data/manifests/data_requirement_registry_v0.1.json; src/pvdplasmatwin/data/requirements.py",
        validation_type="data_governance",
    )
    headline["unified_data_status_ok"] = data_ok

    # ---------------------------------------------------------- P9-ARSTAR-01
    star = load_rate_dataset(BEB_MANIFEST)
    star_proc = star.process("ar_star_stepwise_ionization")
    combined_ar = replace(
        ar_syn,
        dataset_id="ar_synthetic_plus_theoretical_star_beb",
        processes={**ar_syn.processes, **star.processes},
    )
    pool_params = ArGlobalParameters(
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
    pool_model = ArGlobalModel(combined_ar, pool_params)
    pool_sol = solve_steady(pool_model)
    pool_ok = bool(
        star.source_class == "theoretical"
        and star_proc.kind == "stepwise_ionization"
        and np.max(star_proc.cross_section_m2) > 1.0e-21
        and star.maxwellian_rate_coefficients(3.0)["ar_star_stepwise_ionization"] > 0.0
        and pool_sol.relative_residual < 1.0e-8
        and bool(pool_sol.stable)
    )
    add(
        "P9-ARSTAR-01",
        "Theoretical BEB Ar(3P2) stepwise-ionization dataset and optional Ar* pool contract",
        pool_ok,
        {
            "dataset_id": star.dataset_id,
            "source_class": star.source_class,
            "threshold_eV": star_proc.threshold_eV,
            "peak_cross_section_m2": float(np.max(star_proc.cross_section_m2)),
            "k_stepwise_3eV_m3_s": star.maxwellian_rate_coefficients(3.0)["ar_star_stepwise_ionization"],
            "pool_model_residual": pool_sol.relative_residual,
            "pool_state": [float(v) for v in pool_sol.state],
            "quenching": "effective input star_quench_frequency_per_s=1000 (explicit assumption; no traceable Ar* quench dataset acquired)",
        },
        "BEB source_class=theoretical; cross-section/rate positive; pure-Ar optional Ar* pool steady solve converges with explicit quench rate",
        "src/pvdplasmatwin/data/manifests/ar_star_stepwise_beb_v0.1.manifest.json; scripts/build_ar_star_beb_dataset.py",
        validation_type="theoretical_atomic_data",
    )
    headline["ar_star_beb_ok"] = pool_ok

    # ---------------------------------------------------------- P9-SEE-01
    gamma_ar_200 = cu_see.secondary_electron_yield(200.0, "Ar+")
    gamma_self_200 = cu_see.secondary_electron_yield(200.0, "Cu+")
    gamma_mix, mix_info = cu_see.effective_secondary_electron_yield(200.0, 0.8)
    explicit_cu = replace(cu_see, self_see_yield_ratio=0.5)
    gamma_explicit_mix, explicit_info = explicit_cu.effective_secondary_electron_yield(200.0, 0.8)
    irm_see_model = HipimsIrmModel(ar_syn, metal_syn, explicit_cu, low_params, build_trapezoidal_pulse_waveform(
        period_s=1.0, on_voltage_V=-600.0, on_current_A=10.0, pulse_duration_s=0.1, n_uniform=21
    ))
    e_mix = irm_see_model.electrical_terms(-600.0, 10.0, metal_ion_fraction=0.8)
    see_ok = bool(
        math.isclose(gamma_ar_200, gamma_self_200)
        and mix_info["self_ion_see_assumption"] == "self_ion_see_assumed_equal_to_Ar_plus_unverified"
        and math.isclose(gamma_mix, gamma_ar_200)
        and math.isclose(gamma_explicit_mix, 0.2 * gamma_ar_200 + 0.8 * 0.5 * gamma_ar_200)
        and explicit_info["self_ion_see_assumption"] == "explicit_self_ion_see_ratio"
        and math.isclose(e_mix["secondary_electron_yield"], explicit_cu.effective_secondary_electron_yield(e_mix["ion_impact_energy_eV"], 0.8)[0], rel_tol=1e-12)
        and e_mix["see_self_ion_assumption"] == "explicit_self_ion_see_ratio"
    )
    add(
        "P9-SEE-01",
        "Projectile-species-aware SEE yield and explicit self-ion assumption flag",
        see_ok,
        {
            "experimental_Cu_target_see_projectile": cu_see.see_projectile_species,
            "Ar_plus_yield_200eV": gamma_ar_200,
            "self_Cu_plus_yield_200eV_default": gamma_self_200,
            "default_self_assumption": mix_info["self_ion_see_assumption"],
            "explicit_self_ratio_0.5_mix_at_fM0.8": gamma_explicit_mix,
            "IRM_electrical_see_assumption": e_mix["see_self_ion_assumption"],
        },
        "Ar+ anchor used for Ar+; self-ion yield uses explicit ratio when provided and otherwise is flagged as unverified equal-yield assumption; IRM uses composition-weighted gamma",
        "src/pvdplasmatwin/data/metal_targets.py; src/pvdplasmatwin/discharge/irm.py",
        validation_type="surface_model_consistency",
    )
    headline["see_projectile_species_ok"] = see_ok

    # ---------------------------------------------------------- local checks
    local_ready = all(
        (LOCAL_RATES / name).is_file()
        for name in (
            "ar_nifs_ieej_20261224.manifest.json",
            "ar_metal_al_real_20261231.manifest.json",
            "ar_metal_cu_real_20261231.manifest.json",
        )
    ) and AL_SEE_LOCAL_MANIFEST.is_file()
    if not local_ready:
        if args.require_local_data:
            raise FileNotFoundError("local Phase 9 datasets absent; run scripts/ingest_local_physical_data.py and prepare local Al SEE manifest")
        print("Local Phase 9 datasets absent: interface mode only.")
        local_mode = "interface_only"
    else:
        local_mode = "full_local_physical_data"
        ar = load_rate_dataset(LOCAL_RATES / "ar_nifs_ieej_20261224.manifest.json", allow_restricted_local=True)
        al_metal = load_rate_dataset(LOCAL_RATES / "ar_metal_al_real_20261231.manifest.json", allow_restricted_local=True)
        cu_metal = load_rate_dataset(LOCAL_RATES / "ar_metal_cu_real_20261231.manifest.json", allow_restricted_local=True)
        lit = load_bundled_literature_targets()
        al_see_local = load_target_manifest(AL_SEE_LOCAL_MANIFEST, allow_restricted_local=True)["Al"]

        # ------------------------------------------------------ P9-ENERGYLOSS-01
        loss_rows = []
        loss_ok = True
        for element, dataset, target, ion_id, exc_id in (
            ("Al", al_metal, lit["Al"], "al_ionization", "al_excitation_lumped"),
            ("Cu", cu_metal, cu_see, "cu_ionization", "cu_excitation_lumped"),
        ):
            dcms_model, _, _ = build_mode_b_model(
                ar, dataset, target,
                voltage_V=-350.0, current_A=2.0, target_area_m2=0.005, volume_m3=0.01,
                effective_wall_loss_area_m2=0.05, gas_pressure_Pa=0.5, gas_temperature_K=300.0,
                gas_exchange_frequency_per_s=50.0, metal_loss_frequency_per_s=200.0,
                power_coupling_efficiency=0.7,
            )
            ion_proc = dataset.process(ion_id)
            exc_proc = dataset.process(exc_id)
            eps_series = []
            for te in (1.0, 2.0, 3.0, 5.0):
                out = dcms_model.collisional_energy_loss_per_ionization(te)
                rates = dataset.maxwellian_rate_coefficients(te)
                k_iz = rates[ion_id]
                assert k_iz > 0.0
                eps_independent = ion_proc.energy_loss_at_temperature_eV(te) + exc_proc.rate_at_temperature_m3_s(te) * exc_proc.energy_loss_at_temperature_eV(te) / k_iz
                row = {
                    "element": element,
                    "Te_eV": te,
                    "k_ionization_m3_s": k_iz,
                    "k_excitation_lumped_m3_s": exc_proc.rate_at_temperature_m3_s(te),
                    "excitation_to_ionization_ratio": exc_proc.rate_at_temperature_m3_s(te) / k_iz,
                    "E_ionization_eV": ion_proc.energy_loss_at_temperature_eV(te),
                    "E_excitation_eV": exc_proc.energy_loss_at_temperature_eV(te),
                    "epsilon_c_model_eV": out["epsilon_c_eV"],
                    "epsilon_c_independent_eV": eps_independent,
                    "independent_relative_difference": abs(out["epsilon_c_eV"] - eps_independent) / max(abs(eps_independent), 1.0),
                    "metal_elastic_included": False,
                    "note": (
                        "Cu ADF04 7-level set lacks the 1.39/1.64 eV 3d9 4s2 metastable excitation channels used in Gudmundsson 2022; "
                        "literature Fig.1 numerical comparison not accessible in this environment."
                        if element == "Cu"
                        else "Al ADF04 bound-level set; elastic momentum transfer missing."
                    ),
                }
                loss_rows.append(row)
                eps_series.append(eps_independent)
                loss_ok = loss_ok and bool(
                    math.isfinite(out["epsilon_c_eV"])
                    and out["epsilon_c_eV"] > ion_proc.energy_loss_at_temperature_eV(te)
                    and row["independent_relative_difference"] < 1.0e-12
                )
            loss_ok = loss_ok and all(b < a for a, b in zip(eps_series, eps_series[1:]))
        _write_csv(TABLES / "benchmark_metal_collisional_energy_loss.csv", pd.DataFrame(loss_rows))
        add(
            "P9-ENERGYLOSS-01",
            "Independent collisional energy-loss per metal ionization benchmark and missing-channel audit",
            loss_ok,
            {
                "rows": loss_rows,
                "cu_missing_low_metastable_eV": [1.39, 1.64],
                "literature_fig1_comparison": "blocked_text_not_machine_accessible_in_this_environment",
            },
            "epsilon_c finite, > E_iz, decreases with Te for Al/Cu; independent recomputation matches model within 1e-12; missing Cu low metastable/elastic channels explicitly recorded",
            "results/phase9/tables/benchmark_metal_collisional_energy_loss.csv",
            validation_type="independent_physical_benchmark",
        )
        headline["metal_energy_loss_benchmark_ok"] = loss_ok

        # ------------------------------------------------------ P9-ALSEE-01
        al_see_steady, al_see_check = None, None
        try:
            al_model, _, _ = build_mode_b_model(
                ar, al_metal, al_see_local,
                voltage_V=-350.0, current_A=2.0, target_area_m2=0.005, volume_m3=0.01,
                effective_wall_loss_area_m2=0.05, gas_pressure_Pa=0.5, gas_temperature_K=300.0,
                gas_exchange_frequency_per_s=50.0, metal_loss_frequency_per_s=200.0,
                power_coupling_efficiency=0.7, edge_to_center_ratio=0.5, target_edge_to_center_ratio=0.92,
            )
            al_see_steady = solve_steady_metal(al_model)
            al_see_check = metal_solution_consistency(al_model, al_see_steady.state)
        except Exception:
            pass
        al_see_ok = bool(
            al_see_local.source_class == "experimental"
            and al_see_local.see_projectile_species == "Ar+"
            and math.isclose(al_see_local.secondary_electron_yield(400.0), 0.053)
            and math.isclose(al_see_local.secondary_electron_yield(1800.0), 0.131)
            and al_see_steady is not None
            and al_see_check is not None
            and bool(al_see_check["passed"])
            and al_see_steady.relative_residual < 1.0e-8
        )
        add(
            "P9-ALSEE-01",
            "Local-only digitized Marcak 2015 Al Ar+ SEE anchors and DCMS integration",
            al_see_ok,
            {
                "source_class": al_see_local.source_class,
                "gamma_400eV": al_see_local.secondary_electron_yield(400.0),
                "gamma_1800eV": al_see_local.secondary_electron_yield(1800.0),
                "uncertainty": "~25% paper-stated; Ei<250 eV excluded due oscillations",
                "dcms_Te_eV": None if al_see_steady is None else al_see_steady.electron_temperature_eV,
                "dcms_ne_m3": None if al_see_steady is None else al_see_steady.electron_density_m3,
                "dcms_consistency_passed": None if al_see_check is None else bool(al_see_check["passed"]),
                "license": "local-only AIP archive digitization; PDF/derived points under gitignored data_local/",
            },
            "local target source_class=experimental with digitized anchors; DCMS converges and consistency passes; no redistribution of AIP figure",
            "data_local/rates/ar_al_marcak2015_see_target_v0.1.manifest.json; data_local/sources/marcak2015_al_see/",
            validation_type="physical_surface_data",
        )
        headline["al_see_local_ok"] = al_see_ok

        # ------------------------------------------------------ P9-CUHIPIMS-01
        cu_wf = build_trapezoidal_pulse_waveform(
            period_s=1.0e-3, on_voltage_V=-600.0, on_current_A=10.0,
            pulse_duration_s=1.0e-4, rise_s=1.0e-5, fall_s=1.0e-5,
            current_delay_s=1.0e-5, n_uniform=31,
        )
        cu_params = _irm_proxy_params(0.005)
        cu_model = HipimsIrmModel(ar, cu_metal, cu_see, cu_params, cu_wf)
        initial_diag_rows = []
        for label, ne_guess, te_guess in (
            ("standard", 1.0e18, 3.0),
            ("high_density_cool", 1.0e19, 2.0),
            ("low_density_cool", 1.0e18, 1.5),
        ):
            y0 = cu_model.initial_state_guess(electron_density_m3=ne_guess, electron_temperature_eV=te_guess)
            rhs, terms = cu_model.rhs_and_balance(5.0e-5, y0)
            initial_diag_rows.append({
                "initial_label": label,
                "ne_guess_m3": ne_guess,
                "Te_guess_eV": te_guess,
                "Te_ir_eV": terms["te_ir"],
                "p_inelastic_ir_W_m3": terms["p_inelastic_ir"],
                "p_inelastic_bulk_W_m3": terms["p_inelastic_b"],
                "p_wall_ir_W_m3": terms["p_wall_ir"],
                "f_w_ir": float(rhs[4]),
                "f_w_bulk": float(rhs[9]),
                "metal_excitation_rate_m3_s": cu_model.rate_coefficients(terms["te_ir"]).get("metal_excitation", 0.0),
            })
        _write_csv(TABLES / "cu_hipims_initial_state_diagnostics.csv", pd.DataFrame(initial_diag_rows))
        solve_rows = []
        for label, ne_guess, te_guess in (
            ("standard", 1.0e18, 3.0),
            ("high_density_cool", 1.0e19, 2.0),
            ("low_density_cool", 1.0e18, 1.5),
        ):
            y0 = cu_model.initial_state_guess(electron_density_m3=ne_guess, electron_temperature_eV=te_guess)
            outcome = _attempt_solve(cu_model, initial_state=y0, max_periods=12, method="BDF")
            outcome.update({"case": "full_cu_adf04_excitation_plus_experimental_see", "initial_label": label, "method": "BDF"})
            solve_rows.append(outcome)
        # Method comparison for the standard initial state.
        y_std = cu_model.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=3.0)
        for method in ("Radau", "LSODA"):
            outcome = _attempt_solve(cu_model, initial_state=y_std, max_periods=8, method=method)
            outcome.update({"case": "full_cu_adf04_excitation_plus_experimental_see", "initial_label": "standard", "method": method})
            solve_rows.append(outcome)
        # Excitation continuation with experimental Cu SEE target.
        continuation_rows = []
        for factor in (0.0, 0.25, 0.5, 0.75, 1.0):
            ds_factor = _scaled_excitation_dataset(cu_metal, factor)
            model_factor = HipimsIrmModel(ar, ds_factor, cu_see, cu_params, cu_wf)
            y0 = model_factor.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=3.0)
            outcome = _attempt_solve(model_factor, initial_state=y0, max_periods=12, method="BDF")
            outcome.update({"excitation_scale": factor, "method": "BDF", "target": "experimental_Cu_see"})
            continuation_rows.append(outcome)
        # Excitation continuation with literature SEE target isolates the cooling effect of ADF04 excitation.
        continuation_lit_rows = []
        for factor in (0.0, 0.1, 0.3, 0.5, 0.7, 1.0):
            ds_factor = _scaled_excitation_dataset(cu_metal, factor)
            model_factor = HipimsIrmModel(ar, ds_factor, lit["Cu"], cu_params, cu_wf)
            y0 = model_factor.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=3.0)
            outcome = _attempt_solve(model_factor, initial_state=y0, max_periods=20, method="BDF")
            outcome.update({"excitation_scale": factor, "method": "BDF", "target": "literature_Cu_see_fit"})
            continuation_lit_rows.append(outcome)
        _write_csv(TABLES / "cu_hipims_periodic_solve_attempts.csv", pd.DataFrame(solve_rows))
        _write_csv(TABLES / "cu_hipims_excitation_continuation.csv", pd.DataFrame(continuation_rows))
        _write_csv(TABLES / "cu_hipims_excitation_continuation_literature_see.csv", pd.DataFrame(continuation_lit_rows))
        actual_solver_called = len(solve_rows) >= 3 and len(continuation_rows) >= 5 and len(continuation_lit_rows) >= 5
        all_outcomes_recorded = all(
            row["status"] in {"converged", "not_converged", "integration_failed"}
            and (row["converged"] or row["error_message"])
            for row in solve_rows + continuation_rows + continuation_lit_rows
        )
        cu_hipims_ok = bool(actual_solver_called and all_outcomes_recorded)
        add(
            "P9-CUHIPIMS-01",
            "Actual Cu-HiPIMS periodic solve diagnostics, initial-state tests and excitation continuation",
            cu_hipims_ok,
            {
                "full_case_all_converged": all(row["converged"] for row in solve_rows),
                "full_case_outcomes": [
                    {"initial_label": row["initial_label"], "method": row["method"], "status": row["status"], "error_type": row["error_type"], "error_message": row["error_message"]}
                    for row in solve_rows
                ],
                "continuation_experimental_see_converged_by_factor": {str(row["excitation_scale"]): bool(row["converged"]) for row in continuation_rows},
                "continuation_literature_see_converged_by_factor": {str(row["excitation_scale"]): bool(row["converged"]) for row in continuation_lit_rows},
                "initial_diagnostics": initial_diag_rows,
                "solver_invoked": actual_solver_called,
            },
            "Actual periodic solver invoked for 3 initial states + 2 methods + 5 continuation factors; every outcome/error logged; convergence flagged only from solver result",
            "results/phase9/tables/cu_hipims_periodic_solve_attempts.csv; cu_hipims_excitation_continuation*.csv; cu_hipims_initial_state_diagnostics.csv",
            validation_type="numerical_solver_diagnostics",
        )
        headline["cu_hipims_diagnostics_ok"] = cu_hipims_ok
        headline["cu_hipims_full_converged"] = all(row["converged"] for row in solve_rows)

        # ------------------------------------------------------ P9-BENCH-REPORTED-01
        bench_v2 = json.loads(BENCH_V02.read_text(encoding="utf-8"))
        reported_rows = []
        for case in bench_v2["cases"]:
            reported = case["reported_conditions"]
            assumed = case["assumed_unresolved_parameters"]
            if case["target_material"] == "Al":
                metal_case = al_metal
                target_case = al_see_local
                area = float(reported["target_area_m2"])
                current = float(reported["peak_current_A"])
                voltage = float(reported["peak_voltage_V"])
                period = float(reported["period_s"])
                pressure = float(assumed["gas_pressure_Pa"])
            else:
                metal_case = cu_metal
                target_case = cu_see
                area = float(assumed["target_area_m2"])
                current = float(assumed["peak_current_A"])
                voltage = float(assumed["peak_voltage_V"])
                period = float(assumed["period_s"])
                pressure = float(reported["gas_pressure_Pa"])
            waveform = build_trapezoidal_pulse_waveform(
                period_s=period,
                on_voltage_V=voltage,
                on_current_A=current,
                pulse_duration_s=float(assumed.get("pulse_duration_s", reported.get("pulse_duration_s", 1.0e-4))),
                rise_s=1.0e-5,
                fall_s=1.0e-5,
                current_delay_s=1.0e-5,
                n_uniform=31,
            )
            params = IrmParameters(
                volume_ir_m3=float(assumed["volume_ir_m3"]),
                volume_bulk_m3=float(assumed["volume_bulk_m3"]),
                target_area_m2=area,
                effective_wall_loss_area_bulk_m2=float(assumed["effective_wall_loss_area_bulk_m2"]),
                gas_pressure_Pa=pressure,
                gas_exchange_frequency_per_s=float(assumed["gas_exchange_frequency_per_s"]),
                edge_to_center_ratio=float(assumed["edge_to_center_ratio"]),
                target_edge_to_center_ratio=float(assumed["target_edge_to_center_ratio"]),
                self_sputter_yield_ratio=float(assumed["self_sputter_yield_ratio"]),
            )
            model_rep = HipimsIrmModel(ar, metal_case, target_case, params, waveform)
            y0 = model_rep.initial_state_guess(electron_density_m3=1.0e18, electron_temperature_eV=3.0)
            outcome = _attempt_solve(model_rep, initial_state=y0, max_periods=8, method="BDF")
            reported_rows.append({
                "case_id": case["case_id"],
                "target_material": case["target_material"],
                "proxy_status": case["proxy_status"],
                "target_area_m2": area,
                "peak_current_A": current,
                "peak_current_density_A_cm2": current / (area * 1.0e4),
                "peak_voltage_V": voltage,
                "pressure_Pa": pressure,
                "period_s": period,
                "status": outcome["status"],
                "converged": outcome["converged"],
                "error_type": outcome["error_type"],
                "error_message": outcome["error_message"],
                "unresolved_fields": "; ".join(case["unresolved_fields"]),
            })
        _write_csv(TABLES / "benchmark_reported_condition_attempts.csv", pd.DataFrame(reported_rows))
        reported_ok = bool(len(reported_rows) == 2 and all(row["status"] in {"converged", "not_converged", "integration_failed"} for row in reported_rows))
        add(
            "P9-BENCH-REPORTED-01",
            "Reported-condition HiPIMS attempt with unresolved geometry/waveform explicitly logged",
            reported_ok,
            {"cases": reported_rows, "scope": bench_v2["scope"], "not_claimed_as_full_reproduction": True},
            "Both reported-condition attempts actually run and outcomes logged; unresolved geometry/waveform fields explicit; failures not hidden",
            "src/pvdplasmatwin/data/manifests/ar_al_cu_literature_hipims_benchmarks_v0.2.json; results/phase9/tables/benchmark_reported_condition_attempts.csv",
            validation_type="literature_condition_attempt",
        )
        headline["reported_condition_attempts_ok"] = reported_ok

    all_passed = all(c["passed"] for c in checks)
    gate = (
        "PASS_FOR_PHASE9_MODULE_CREDIBILITY_AND_DIAGNOSTIC_SCOPE_DEVICE_VALIDATION_BLOCKED"
        if all_passed and local_mode == "full_local_physical_data"
        else ("PASS_FOR_PHASE9_INTERFACE_SCOPE_LOCAL_STATE_VALIDATION_BLOCKED" if all_passed else "FAIL")
    )
    summary_payload = {
        "phase": "Phase 9",
        "date": "2026-12-31",
        "local_data_mode": local_mode,
        "gate_status": gate,
        "checks": checks,
        "headline": headline,
        "validation_regimes": {
            "numerical_physics_consistency": {"status": "PASS" if all(c["passed"] for c in checks if c["id"] in {"P9-POWER-01", "P9-SEE-01", "P9-DATA-01"}) else "FAIL"},
            "independent_real_data_module_benchmark": {"status": "PASS" if local_mode == "full_local_physical_data" and all(c["passed"] for c in checks) else "NOT_RUN_LOCAL_DATA_ABSENT"},
            "literature_model_comparison_proxy": {"status": "PROXY_ONLY_ATTEMPTS_LOGGED" if local_mode == "full_local_physical_data" else "NOT_RUN_LOCAL_DATA_ABSENT"},
            "cu_hipims_periodic_convergence": {"status": "CONVERGED" if headline.get("cu_hipims_full_converged") else "NOT_CONVERGED_DIAGNOSTICALLY_LOGGED" if local_mode == "full_local_physical_data" else "NOT_RUN_LOCAL_DATA_ABSENT"},
            "device_level_physical_validation": {"status": "BLOCKED", "performed": False},
        },
        "limitations": [
            "Cu periodic IRM with ADF04 excitation and experimental Cu SEE remains a reproducible failure/non-convergence case unless the actual solver log shows convergence; it is not hidden by falling back to old data.",
            "Cu ADF04 7-level dataset lacks the 1.39/1.64 eV 3d9 4s2 metastable excitation channels used in Gudmundsson 2022; collisional energy-loss comparison with the paper Fig.1 is not completed because full text was not machine-accessible here.",
            "Al SEE digitization is local-only from the university-archived AIP PDF; ~25% stated uncertainty and Ei<250 eV low-energy limitations apply; no redistribution.",
            "Self-ion SEE yields (Cu+->Cu, Al+->Al) are not measured in the available experiments; composition-weighted use flags equal-to-Ar+ as an unverified assumption unless an explicit ratio is supplied.",
            "Ar* BEB stepwise ionization is theoretical; Ar* quenching still requires an explicit effective quench rate and has no traceable acquired dataset.",
            "Reported-condition HiPIMS attempts use synthetic trapezoidal waveforms and unresolved IR geometry; they are not full literature waveform/geometry reproductions.",
        ],
        "reproduce": [
            "python scripts/ingest_local_physical_data.py",
            "python scripts/run_phase9_validation.py --require-local-data",
        ],
    }
    _write_json(OUT / "phase9_validation_summary.json", summary_payload)
    _write_csv(TABLES / "phase9_validation_checks.csv", pd.DataFrame([
        {"id": c["id"], "status": c["status"], "validation_type": c["validation_type"], "name": c["name"], "threshold": c["threshold"], "evidence": c["evidence"]}
        for c in checks
    ]))
    lines = [
        "# Phase 9 验证报告（物理可信度收敛、能量损失基准与 Cu-HiPIMS 诊断）",
        "",
        "日期：2026-12-31。Gate：`" + gate + "`（local mode: `" + local_mode + "`）。",
        "",
        "> 范围：数值/物理一致性、模块级真实数据与理论基准、Cu-HiPIMS 求解诊断；文献工况为显式假设代理/尝试；器件级物理验证仍 BLOCKED。",
        "",
        "## 检查结果",
        "",
        "| ID | 状态 | 类型 | 内容 | 判据/证据 |",
        "|---|---|---|---|---|",
    ]
    for c in checks:
        lines.append(f"| {c['id']} | {c['status']} | {c['validation_type']} | {c['name']} | {c['threshold']} |")
    lines += ["", "## 局限", ""] + [f"- {item}" for item in summary_payload["limitations"]]
    (ROOT / "results" / "phase9_report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"gate={gate}")
    print(f"summary: {OUT / 'phase9_validation_summary.json'}")
    return 0 if all_passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
