"""Charge-state consistency acceptance for PVD -> ArSpecTwin spectral outputs.

The consumer must preserve the requested Ar I and Ar II particle numbers,
report quasi-neutrality, and emit exact species identifiers on every line.
Substring matching on transition ids is intentionally not accepted here.
"""

from __future__ import annotations

from typing import Any, Mapping

from pvdplasmatwin.interop import validate_arspec_cr_request

FIXED_STATE_SPECTRUM_SCHEMA = "arspec_fixed_charge_state_spectrum"
FIXED_STATE_SPECTRUM_VERSION = "0.1.0"

REQUIRED_SOLVER_ACCEPTANCE = (
    "full_matrix_residual_ok",
    "nonnegative_ok",
    "particle_number_conservation_ok",
    "fixed_charge_state_conservation_ok",
    "charge_neutrality_ok",
    "all_imposed_targets_exact",
)

EXACT_SPECTRAL_SPECIES = ("ArI", "ArII")


def _species_matches_line(line: Mapping[str, Any], species: str) -> bool:
    if line.get("species") != species:
        return False
    transition_id = str(line.get("transition_id", ""))
    if not transition_id.startswith("rad:") and "_rad:" not in transition_id:
        return False
    # ArSpecTwin dataset transition ids sometimes omit the species token (for
    # example rad:MC250NIST:047->023). When a species token is present it must
    # match the declared species; level ids are always checked explicitly.
    tokens = set(transition_id.replace("->", ":").split(":"))
    explicit_species_tokens = tokens & {"ArI", "ArII", "ArIII"}
    if explicit_species_tokens and species not in explicit_species_tokens:
        return False
    for key in ("upper_level_id", "lower_level_id"):
        level_id = line.get(key)
        if level_id is None or not str(level_id).startswith(f"{species}:"):
            return False
    return True


def validate_spectral_charge_state_consistency(
    request_payload: Mapping[str, Any],
    spectrum_result: Mapping[str, Any],
    *,
    rel_tol: float = 1.0e-6,
    record_index: int | None = None,
) -> dict[str, Any]:
    """Check exact Ar I / Ar II preservation, neutral neutrality and line species."""
    validate_arspec_cr_request(request_payload)
    records = list(request_payload["records"])
    if record_index is None:
        record_index = int(spectrum_result.get("request_record_index", 0))
    if record_index < 0 or record_index >= len(records):
        raise ValueError(f"record_index {record_index} out of range for request with {len(records)} records")
    record = records[record_index]
    ar_star = record.get("ar_star_effective_lumped_m3")
    ar_star_value = 0.0 if ar_star is None else float(ar_star)
    targets = {
        "ArI": float(record["ar_ground_m3"]),
        "ArII": float(record["ar_ion_m3"]),
        "ArIII": 0.0,
        "total_ar_m3": float(record["total_ar_m3"]),
        "electron_density_m3": float(record["electron_density_m3"]),
        "ar_star_effective_lumped_m3": ar_star_value,
    }
    failures: list[str] = []

    if str(spectrum_result.get("schema")) != FIXED_STATE_SPECTRUM_SCHEMA:
        failures.append(
            f"schema must be {FIXED_STATE_SPECTRUM_SCHEMA!r}, got {spectrum_result.get('schema')!r}"
        )
    if str(spectrum_result.get("schema_version")) != FIXED_STATE_SPECTRUM_VERSION:
        failures.append(
            f"schema_version must be {FIXED_STATE_SPECTRUM_VERSION!r}, "
            f"got {spectrum_result.get('schema_version')!r}"
        )

    declared_targets = spectrum_result.get("input_targets_m3")
    if not isinstance(declared_targets, Mapping):
        failures.append("input_targets_m3 missing")
    else:
        for key in ("ArI", "ArII", "ArIII"):
            if key not in declared_targets:
                failures.append(f"input_targets_m3 missing {key}")
                continue
            expected = targets[key]
            got = float(declared_targets[key])
            if abs(got - expected) > rel_tol * max(abs(expected), 1.0e-30):
                failures.append(f"input_targets_m3[{key}] does not match request")

    totals = spectrum_result.get("species_totals_m3")
    if not isinstance(totals, Mapping):
        failures.append("species_totals_m3 missing")
        totals = {}
    species_rel_errors: dict[str, float] = {}
    for key in ("ArI", "ArII", "ArIII"):
        if key not in totals:
            failures.append(f"species_totals_m3 missing {key}")
            continue
        value = float(totals[key])
        if value < 0.0 or value != value:
            failures.append(f"species_totals_m3[{key}] invalid: {value}")
        target = targets[key]
        rel = abs(value - target) / max(abs(target), 1.0e-30) if target > 0.0 else abs(value)
        species_rel_errors[key] = float(rel)
        if rel > rel_tol:
            failures.append(
                f"species_total[{key}]={value:.6e} does not preserve target {target:.6e} (rel={rel:.3e})"
            )

    accounted = float(totals.get("ArI", 0.0)) + float(totals.get("ArII", 0.0)) + float(totals.get("ArIII", 0.0))
    expected_accounted = targets["total_ar_m3"] - ar_star_value
    total_rel = abs(accounted - expected_accounted) / max(abs(expected_accounted), 1.0e-30)
    if total_rel > max(rel_tol, 10.0 * rel_tol):
        failures.append(
            f"accounted total Ar={accounted:.6e} != request total minus effective Ar*={expected_accounted:.6e}"
        )

    ne = float(spectrum_result.get("electron_density_m3", targets["electron_density_m3"]))
    if ne <= 0.0 or ne != ne:
        failures.append(f"electron_density_m3 invalid: {ne}")
    charge_density = float(totals.get("ArII", 0.0)) + 2.0 * float(totals.get("ArIII", 0.0))
    declared_charge_density = spectrum_result.get("charge_density_m3")
    if declared_charge_density is not None:
        if abs(float(declared_charge_density) - charge_density) > rel_tol * max(abs(charge_density), 1.0e-30):
            failures.append("declared charge_density_m3 inconsistent with species totals")
    charge_rel = abs(charge_density - ne) / max(abs(ne), 1.0e-30)
    declared_charge_rel = spectrum_result.get("charge_neutrality_relative_error")
    if declared_charge_rel is not None:
        if not (declared_charge_rel == declared_charge_rel) or abs(float(declared_charge_rel) - charge_rel) > 1.0e-6:
            failures.append("declared charge_neutrality_relative_error inconsistent with species totals/ne")
    if charge_rel > rel_tol:
        failures.append(
            f"charge neutrality violated: ArII+2*ArIII={charge_density:.6e} vs ne={ne:.6e} (rel={charge_rel:.3e})"
        )

    input_charge_rel = abs(targets["ArII"] - ne) / max(abs(ne), 1.0e-30)
    if input_charge_rel > rel_tol:
        failures.append(
            f"input request is not charge neutral for pure-Ar fixed-state solve: "
            f"Ar+={targets['ArII']:.6e} vs ne={ne:.6e} (rel={input_charge_rel:.3e})"
        )

    acceptance = spectrum_result.get("solver_acceptance")
    if not isinstance(acceptance, Mapping):
        failures.append("solver_acceptance missing")
        acceptance = {}
    for key in REQUIRED_SOLVER_ACCEPTANCE:
        if acceptance.get(key) is not True:
            failures.append(f"solver_acceptance[{key}] must be true, got {acceptance.get(key)!r}")

    lines = spectrum_result.get("lines")
    if not isinstance(lines, list) or not lines:
        failures.append("lines must be a non-empty list")
        lines = []
    line_counts = {"ArI": 0, "ArII": 0, "ArIII": 0}
    bad_species_lines = 0
    for line in lines:
        if not isinstance(line, Mapping):
            bad_species_lines += 1
            continue
        species = line.get("species")
        radiance = line.get("radiance_W_m2_sr")
        if species not in line_counts:
            bad_species_lines += 1
            continue
        if not _species_matches_line(line, str(species)):
            bad_species_lines += 1
            continue
        if radiance is None or float(radiance) < 0.0 or float(radiance) != float(radiance):
            bad_species_lines += 1
            continue
        if float(radiance) > 0.0:
            line_counts[str(species)] += 1
    if bad_species_lines:
        failures.append(f"{bad_species_lines} spectral lines lack exact, consistent species identifiers")
    for species in EXACT_SPECTRAL_SPECIES:
        if line_counts[species] <= 0:
            failures.append(f"no positive-radiance spectral lines with exact species identifier {species!r}")

    declared_counts = spectrum_result.get("line_counts_by_species")
    if isinstance(declared_counts, Mapping):
        for species in EXACT_SPECTRAL_SPECIES:
            if int(declared_counts.get(species, 0)) != line_counts[species]:
                failures.append(
                    f"declared line_counts_by_species[{species}]="
                    f"{declared_counts.get(species)!r} != observed {line_counts[species]}"
                )
    else:
        failures.append("line_counts_by_species missing")

    key_lines = spectrum_result.get("key_lines")
    key_species: set[str] = set()
    if not isinstance(key_lines, list) or not key_lines:
        failures.append("key_lines must be a non-empty list")
        key_lines = []
    for line in key_lines:
        if not isinstance(line, Mapping):
            failures.append("key_lines entry is not an object")
            continue
        species = line.get("species")
        radiance = line.get("radiance_W_m2_sr")
        if species not in EXACT_SPECTRAL_SPECIES:
            failures.append(f"key line lacks exact species identifier: {species!r}")
            continue
        if not _species_matches_line(line, str(species)):
            failures.append(f"key line species/transition mismatch for {species!r}")
            continue
        if radiance is None or float(radiance) <= 0.0 or float(radiance) != float(radiance):
            failures.append(f"key line {line.get('name')!r} has invalid radiance")
            continue
        key_species.add(str(species))
    for species in EXACT_SPECTRAL_SPECIES:
        if species not in key_species:
            failures.append(f"key_lines has no positive exact-species line for {species!r}")

    return {
        "ok": len(failures) == 0,
        "failures": failures,
        "record_index": int(record_index),
        "request_id": request_payload.get("request_id"),
        "input_targets_m3": targets,
        "species_totals_m3": {
            "ArI": float(totals.get("ArI", 0.0)),
            "ArII": float(totals.get("ArII", 0.0)),
            "ArIII": float(totals.get("ArIII", 0.0)),
        },
        "species_relative_errors": species_rel_errors,
        "accounted_total_ar_relative_error": float(total_rel),
        "charge_density_m3": float(charge_density),
        "electron_density_m3": float(ne),
        "charge_neutrality_relative_error": float(charge_rel),
        "input_charge_neutrality_relative_error": float(input_charge_rel),
        "line_counts_by_species": line_counts,
        "key_line_species": sorted(key_species),
        "bad_species_line_count": int(bad_species_lines),
        "solver_acceptance": dict(acceptance),
    }
