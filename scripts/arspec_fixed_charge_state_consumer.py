"""Read-only fixed-charge-state ArSpecTwin spectrum consumer (Phase 15 WP2).

Run with the ArSpecTwin Python environment. This script never modifies the
ArSpecTwin repository; it reads the versioned arspec_cr_request file, loads the
existing local ArSpecTwin dataset, imposes exact Ar I / Ar II population
constraints by replacing one steady-state balance row per species block, and
reports residual/charge-state/quasi-neutrality diagnostics plus thin line
radiances. Ar III levels are excluded (population fixed to zero).
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Any

import numpy as np


def _parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--request", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--asset-root", required=True, type=Path)
    parser.add_argument("--model-id", default="crv13_mcelroy45_r494_integrated_research_candidate")
    parser.add_argument("--record-index", type=int, default=0)
    parser.add_argument("--temperature-policy", default="continuous_upsilon_logte_v1")
    parser.add_argument("--min-nm", type=float, default=300.0)
    parser.add_argument("--max-nm", type=float, default=900.0)
    parser.add_argument("--los-m", type=float, default=0.05)
    parser.add_argument("--arspectwin-src", type=Path, default=None)
    parser.add_argument("--target-tolerance", type=float, default=1.0e-8)
    return parser.parse_args()


def _load_arspectwin_modules(arspectwin_src: Path | None):
    if arspectwin_src is not None:
        sys.path.insert(0, str(arspectwin_src))
    from arspectwin.kinetics.atomic_dataset_solver import (
        _dataset_component_matrices_with_diagnostics,
        _dataset_matrix,
    )
    from arspectwin.simulate.cr_research import load_cr_research_model
    from arspectwin.spectra.cr_observables import KEY_LINES, thin_line_radiances

    return (
        load_cr_research_model,
        _dataset_component_matrices_with_diagnostics,
        _dataset_matrix,
        thin_line_radiances,
        KEY_LINES,
    )


def main() -> int:
    args = _parse_args()
    (
        load_cr_research_model,
        component_matrices,
        dataset_matrix,
        thin_line_radiances,
        key_line_specs,
    ) = _load_arspectwin_modules(args.arspectwin_src)

    request = json.loads(args.request.read_text(encoding="utf-8"))
    if request.get("schema") != "arspec_cr_request" or str(request.get("schema_version")) != "0.1.0":
        raise SystemExit("request must be arspec_cr_request 0.1.0")
    if request.get("mapping", {}).get("ar_star_is_spectroscopic_level") is not False:
        raise SystemExit("Ar* must not be declared a spectroscopic level")
    records = request.get("records") or []
    if not (0 <= args.record_index < len(records)):
        raise SystemExit("record index out of range")
    record = records[args.record_index]
    te_eV = float(record["electron_temperature_eV"])
    ne_m3 = float(record["electron_density_m3"])
    ar_i_target = float(record["ar_ground_m3"])
    ar_ii_target = float(record["ar_ion_m3"])
    ar_star = record.get("ar_star_effective_lumped_m3")
    ar_star_m3 = 0.0 if ar_star is None else float(ar_star)

    model = load_cr_research_model(args.model_id, asset_root=args.asset_root)
    dataset = model.dataset
    state_ids, matrices, _eval_diag, _evaluations = component_matrices(
        dataset,
        te_eV,
        temperature_policy=args.temperature_policy,
    )
    matrix = dataset_matrix(matrices, ne_m3)
    levels = {level.level_id: level for level in dataset.snapshot.levels}
    level_species = [str(level.species) for level in dataset.snapshot.levels]
    side = {sid: idx for idx, sid in enumerate(state_ids)}
    species_by_state = [level_species[side[sid]] if side[sid] < len(level_species) else "" for sid in state_ids]

    selected = [idx for idx, sp in enumerate(species_by_state) if sp in ("ArI", "ArII")]
    selected_ids = [state_ids[idx] for idx in selected]
    reduced = matrix[np.ix_(selected, selected)]
    reduced_species = [species_by_state[idx] for idx in selected]
    constrained = reduced.copy()
    rhs = np.zeros(len(selected), dtype=np.float64)
    targets = {"ArI": ar_i_target, "ArII": ar_ii_target, "ArIII": 0.0}
    constraint_rows: dict[str, int] = {}
    for species in ("ArI", "ArII"):
        cols = [j for j, sp in enumerate(reduced_species) if sp == species]
        if not cols:
            raise SystemExit(f"dataset has no levels for {species}")
        row = cols[0]
        constraint_rows[species] = row
        constrained[row, :] = 0.0
        constrained[row, cols] = 1.0
        rhs[row] = targets[species]

    population = np.linalg.solve(constrained, rhs)
    finite_ok = bool(np.all(np.isfinite(population)))
    if not finite_ok:
        raise SystemExit("fixed charge-state linear solve produced non-finite populations")

    residual = reduced @ population
    constraint_row_set = set(constraint_rows.values())
    nonconstraint_mask = np.ones(len(selected), dtype=bool)
    for row in constraint_row_set:
        nonconstraint_mask[row] = False
    nonconstraint_residual = residual[nonconstraint_mask]
    max_abs_residual = float(np.max(np.abs(nonconstraint_residual))) if nonconstraint_residual.size else 0.0
    matrix_scale = float(np.max(np.abs(reduced))) if reduced.size else 0.0
    pop_scale = float(np.max(np.abs(population))) if population.size else 0.0
    normalized_residual = max_abs_residual / max(matrix_scale * pop_scale, 1.0e-300)
    removed_row_residual = {
        species: float(residual[row]) for species, row in constraint_rows.items()
    }

    species_totals = {
        species: float(sum(population[j] for j, sp in enumerate(reduced_species) if sp == species))
        for species in ("ArI", "ArII", "ArIII")
    }
    species_rel_errors = {
        species: (
            abs(species_totals[species] - targets[species]) / max(abs(targets[species]), 1.0e-30)
            if targets[species] > 0.0
            else abs(species_totals[species])
        )
        for species in ("ArI", "ArII")
    }
    target_tol = float(args.target_tolerance)
    nonnegative_ok = bool(np.all(population >= 0.0))
    targets_exact = bool(all(err <= target_tol for err in species_rel_errors.values()))
    total_accounted = species_totals["ArI"] + species_totals["ArII"] + species_totals["ArIII"]
    total_requested = float(record["total_ar_m3"])
    accounted_expected = total_requested - ar_star_m3
    total_accounting_rel_error = abs(total_accounted - accounted_expected) / max(accounted_expected, 1.0e-30)
    charge_density = species_totals["ArII"] + 2.0 * species_totals["ArIII"]
    charge_neutrality_rel_error = abs(charge_density - ne_m3) / max(ne_m3, 1.0e-30)
    charge_neutrality_ok = bool(charge_neutrality_rel_error <= 1.0e-6)
    residual_ok = bool(finite_ok and normalized_residual <= 1.0e-8)
    particle_conservation_ok = bool(targets_exact and total_accounting_rel_error <= 1.0e-6)

    pop_map = {sid: 0.0 for sid in state_ids}
    for j, sid in enumerate(selected_ids):
        pop_map[sid] = float(population[j])
    radiance_by_id = thin_line_radiances(dataset, pop_map, line_of_sight_m=float(args.los_m))
    lines: list[dict[str, Any]] = []
    line_counts = {"ArI": 0, "ArII": 0, "ArIII": 0}
    for transition in dataset.snapshot.transitions:
        wavelength = float(transition.wavelength_nm)
        if not (args.min_nm <= wavelength <= args.max_nm):
            continue
        upper_level = levels[transition.upper_level_id]
        species = str(upper_level.species)
        if species not in line_counts:
            continue
        radiance = float(radiance_by_id.get(transition.transition_id, 0.0))
        if radiance <= 0.0 or not np.isfinite(radiance):
            continue
        line_counts[species] += 1
        lines.append(
            {
                "transition_id": transition.transition_id,
                "upper_level_id": transition.upper_level_id,
                "lower_level_id": transition.lower_level_id,
                "species": species,
                "wavelength_nm": wavelength,
                "radiance_W_m2_sr": radiance,
            }
        )
    lines.sort(key=lambda item: item["radiance_W_m2_sr"], reverse=True)

    transitions_by_id = {t.transition_id: t for t in dataset.snapshot.transitions}
    key_lines: list[dict[str, Any]] = []
    for name, spec in key_line_specs.items():
        tid = str(spec["transition_id"])
        transition = transitions_by_id.get(tid)
        if transition is None:
            key_lines.append({
                "name": name, "transition_id": tid, "species": str(spec["species"]),
                "wavelength_nm": float(spec["vacuum_nm"]), "radiance_W_m2_sr": None,
                "status": "missing_transition",
            })
            continue
        species = str(levels[transition.upper_level_id].species)
        radiance = float(radiance_by_id.get(tid, 0.0))
        key_lines.append({
            "name": name,
            "transition_id": tid,
            "upper_level_id": transition.upper_level_id,
            "lower_level_id": transition.lower_level_id,
            "species": species,
            "wavelength_nm": float(transition.wavelength_nm),
            "radiance_W_m2_sr": radiance if np.isfinite(radiance) else None,
            "status": "defined" if np.isfinite(radiance) and radiance >= 0.0 else "invalid",
        })

    acceptance = {
        "full_matrix_residual_ok": residual_ok,
        "nonnegative_ok": nonnegative_ok,
        "particle_number_conservation_ok": particle_conservation_ok,
        "fixed_charge_state_conservation_ok": bool(targets_exact),
        "charge_neutrality_ok": charge_neutrality_ok,
        "all_imposed_targets_exact": targets_exact,
    }
    result = {
        "schema": "arspec_fixed_charge_state_spectrum",
        "schema_version": "0.1.0",
        "consumer": "pvd_fixed_charge_state_read_only_reader",
        "consumer_note": (
            "Read-only ArSpecTwin dataset/rate-matrix consumer; one balance row per "
            "Ar I / Ar II block is replaced by an exact particle-number constraint. "
            "No ArSpecTwin repository modification and no PVD runtime dependency."
        ),
        "request_id": request.get("request_id"),
        "request_schema": request.get("schema"),
        "request_schema_version": request.get("schema_version"),
        "request_record_index": int(args.record_index),
        "model_id": str(model.entry.get("model_id", args.model_id)),
        "dataset_sha256": str(model.entry.get("dataset_sha256")),
        "temperature_policy": args.temperature_policy,
        "electron_temperature_eV": te_eV,
        "electron_density_m3": ne_m3,
        "ar_star_effective_lumped_m3": ar_star_m3,
        "ar_star_note": "effective lumped pool is excluded from spectroscopic levels",
        "input_targets_m3": {**targets, "total_ar_m3": total_requested},
        "species_totals_m3": species_totals,
        "species_relative_errors": species_rel_errors,
        "species_charge_fractions": {
            "ArI": species_totals["ArI"] / max(total_accounted, 1.0e-300),
            "ArII": species_totals["ArII"] / max(total_accounted, 1.0e-300),
            "ArIII": species_totals["ArIII"] / max(total_accounted, 1.0e-300),
        },
        "accounted_total_ar_m3": total_accounted,
        "accounted_total_ar_expected_m3": accounted_expected,
        "accounted_total_ar_relative_error": float(total_accounting_rel_error),
        "charge_density_m3": float(charge_density),
        "charge_neutrality_relative_error": float(charge_neutrality_rel_error),
        "charge_neutrality_ok": charge_neutrality_ok,
        "fixed_constraint_rows": constraint_rows,
        "removed_row_external_source_m3_s": removed_row_residual,
        "full_matrix_normalized_residual": float(normalized_residual),
        "full_matrix_max_abs_nonconstraint_residual_m3_s": max_abs_residual,
        "min_population_m3": float(np.min(population)),
        "max_population_m3": float(np.max(population)),
        "level_count_solved": int(len(selected)),
        "solver_acceptance": acceptance,
        "line_count": len(lines),
        "line_counts_by_species": line_counts,
        "lines": lines,
        "key_lines": key_lines,
        "wavelength_range_nm": [float(args.min_nm), float(args.max_nm)],
        "los_m": float(args.los_m),
        "populations_m3": {sid: float(pop_map[sid]) for sid in state_ids},
        "simulation_assumption_only": True,
        "experimental_validation": False,
    }
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
