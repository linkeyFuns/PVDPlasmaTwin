"""Parsers and asset builders for local-only external physical datasets (Phase 7).

Supported formats:
- LXCat cross-section export text (Puech Ar complete set);
- NIFS/IEEJ recommended Ar cross-section text (IEEJ Technical Report #853);
- NIFS ALADDIN HTML ionization cross-section tables (Ar I, Ar II, Al I, Cu I).

Raw datasets are read locally under data_local/ and are never committed to the
public repository.  The resulting manifests preserve source citations, hashes,
units, validity ranges and explicit local-only redistribution flags.
"""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
import math
from pathlib import Path
import re
from typing import Any, Mapping, Sequence

import numpy as np

from pvdplasmatwin.data.rates import (
    RATE_DATA_VERSION,
    RATE_MANIFEST_VERSION,
    RateProcess,
    maxwellian_rate_coefficient,
)


LXCAT_PROCESS_KINDS = {"ELASTIC", "EFFECTIVE", "EXCITATION", "IONIZATION", "ATTACHMENT"}
IEEJ_UNIT_TO_M2 = 1.0e-20  # data in 10^-16 cm^2 = 1e-20 m^2
ALADDIN_UNIT_TO_M2 = 1.0e-4  # HTML table header cm^2 -> m^2


class ExternalDataParseError(ValueError):
    """Malformed or unsupported external physical data file."""


@dataclass(frozen=True)
class ParsedProcess:
    name: str
    kind: str
    target: str
    threshold_eV: float
    energy_loss_eV: float
    energy_eV: tuple[float, ...]
    cross_section_m2: tuple[float, ...]
    metadata: Mapping[str, Any]


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _deduplicate_sorted(energy: Sequence[float], sigma: Sequence[float]) -> tuple[list[float], list[float], int]:
    """Average duplicate energy samples and sort, recording merged duplicate count."""
    pairs: dict[float, list[float]] = {}
    duplicates = 0
    for e, s in zip(energy, sigma):
        key = float(e)
        if key in pairs:
            pairs[key].append(float(s))
            duplicates += 1
        else:
            pairs[key] = [float(s)]
    energies = sorted(pairs)
    sigmas = [float(np.mean(pairs[e])) for e in energies]
    return energies, sigmas, duplicates


def parse_lxcat_cross_sections(text: str) -> tuple[str, list[ParsedProcess]]:
    """Parse LXCat TXT export blocks (energies eV, cross sections m^2)."""
    lines = text.splitlines()
    db_lines = [line for line in lines if line.startswith("DATABASE:")]
    database = db_lines[0].split(":", 1)[1].strip() if db_lines else "unknown"
    processes: list[ParsedProcess] = []
    i = 0
    while i < len(lines):
        keyword = lines[i].strip()
        if keyword not in LXCAT_PROCESS_KINDS:
            i += 1
            continue
        if i + 2 >= len(lines):
            raise ExternalDataParseError("truncated LXCat process header")
        target = lines[i + 1].strip()
        if not target:
            raise ExternalDataParseError("empty LXCat target")
        try:
            third = float(lines[i + 2].split()[0])
        except (IndexError, ValueError) as exc:
            raise ExternalDataParseError("invalid LXCat third line") from exc
        if not math.isfinite(third) or third < 0.0:
            raise ExternalDataParseError("invalid LXCat threshold/mass ratio")
        j = i + 3
        metadata: dict[str, Any] = {}
        while j < len(lines):
            stripped = lines[j].strip()
            if len(stripped) >= 5 and set(stripped) == {"-"}:
                break
            if ":" in lines[j]:
                key, value = lines[j].split(":", 1)
                metadata[key.strip()] = value.strip()
            j += 1
        if j >= len(lines):
            raise ExternalDataParseError("LXCat process missing opening separator")
        j += 1
        energies: list[float] = []
        sigmas: list[float] = []
        while j < len(lines):
            stripped = lines[j].strip()
            if len(stripped) >= 5 and set(stripped) == {"-"}:
                break
            fields = stripped.split()
            if len(fields) == 2:
                try:
                    energies.append(float(fields[0]))
                    sigmas.append(float(fields[1]))
                except ValueError as exc:
                    raise ExternalDataParseError("non-numeric LXCat cross-section row") from exc
            j += 1
        if j >= len(lines):
            raise ExternalDataParseError("LXCat process missing closing separator")
        if len(energies) < 2:
            raise ExternalDataParseError("LXCat process has fewer than two rows")
        energy_arr = np.asarray(energies, dtype=float)
        sigma_arr = np.asarray(sigmas, dtype=float)
        if not (np.all(np.isfinite(energy_arr)) and np.all(np.isfinite(sigma_arr))):
            raise ExternalDataParseError("non-finite LXCat values")
        if np.any(energy_arr < 0.0) or np.any(sigma_arr < 0.0):
            raise ExternalDataParseError("negative LXCat energy or cross section")
        if np.any(np.diff(energy_arr) <= 0.0):
            energies, sigmas, duplicates = _deduplicate_sorted(energy_arr, sigma_arr)
            metadata["duplicate_energies_merged"] = duplicates
        if keyword == "ATTACHMENT":
            kind = "custom"
            threshold = 0.0
            energy_loss = 0.0
        elif keyword in {"ELASTIC", "EFFECTIVE"}:
            kind = "elastic_momentum_transfer"
            threshold = 0.0
            energy_loss = 0.0
        elif keyword == "IONIZATION":
            kind = "ionization"
            threshold = float(third)
            energy_loss = float(third)
        else:
            kind = "excitation_lumped"
            threshold = float(third)
            energy_loss = float(third)
        processes.append(
            ParsedProcess(
                name=f"{keyword}:{target}",
                kind=kind,
                target=target,
                threshold_eV=threshold,
                energy_loss_eV=energy_loss,
                energy_eV=tuple(float(v) for v in energies),
                cross_section_m2=tuple(float(v) for v in sigmas),
                metadata={
                    **metadata,
                    "lxcat_collision_type": keyword,
                    "lxcat_third_line_value": third,
                },
            )
        )
        i = j + 1
    if not processes:
        raise ExternalDataParseError("no LXCat processes parsed")
    return database, processes


def parse_ieej_ar_file(text: str) -> list[ParsedProcess]:
    """Parse NIFS/IEEJ Ar.dat format (cross section units 10^-16 cm^2 = 1e-20 m^2)."""
    lines = [line for line in text.splitlines() if line.strip()]
    if not lines:
        raise ExternalDataParseError("empty IEEJ file")
    header_tokens = lines[0].split()
    if len(header_tokens) < 3:
        raise ExternalDataParseError("invalid IEEJ header")
    nprocess = int(header_tokens[2])
    processes: list[ParsedProcess] = []
    cursor = 1
    for index in range(nprocess):
        if cursor + 2 >= len(lines):
            raise ExternalDataParseError("truncated IEEJ process block")
        name = lines[cursor].strip()
        cursor += 1
        header = lines[cursor].split()
        cursor += 1
        if len(header) < 3:
            raise ExternalDataParseError(f"IEEJ process {name!r}: invalid header")
        nrows = int(header[0])
        threshold_raw = float(header[1])
        loss_raw = float(header[2])
        if nrows < 2 or cursor + nrows > len(lines):
            raise ExternalDataParseError(f"IEEJ process {name!r}: invalid row count")
        energies: list[float] = []
        sigmas: list[float] = []
        for row in lines[cursor : cursor + nrows]:
            fields = row.split()
            if len(fields) != 2:
                raise ExternalDataParseError(f"IEEJ process {name!r}: malformed data row")
            try:
                energies.append(float(fields[0]))
                sigmas.append(float(fields[1]) * IEEJ_UNIT_TO_M2)
            except ValueError as exc:
                raise ExternalDataParseError(f"IEEJ process {name!r}: non-numeric data") from exc
        cursor += nrows
        energy_arr = np.asarray(energies, dtype=float)
        sigma_arr = np.asarray(sigmas, dtype=float)
        if not (np.all(np.isfinite(energy_arr)) and np.all(np.isfinite(sigma_arr))):
            raise ExternalDataParseError(f"IEEJ process {name!r}: non-finite values")
        if np.any(energy_arr < 0.0) or np.any(sigma_arr < 0.0):
            raise ExternalDataParseError(f"IEEJ process {name!r}: negative values")
        duplicates = 0
        if np.any(np.diff(energy_arr) <= 0.0):
            energies, sigmas, duplicates = _deduplicate_sorted(energy_arr, sigma_arr)
        lower = name.lower()
        if "elastic" in lower:
            kind = "elastic_momentum_transfer"
            threshold = 0.0
            energy_loss = 0.0
        elif "excitation" in lower:
            kind = "excitation_lumped"
            threshold = threshold_raw
            energy_loss = loss_raw if loss_raw > 0.0 else threshold_raw
        elif "ionization" in lower:
            kind = "ionization"
            threshold = threshold_raw
            energy_loss = loss_raw if loss_raw > 0.0 else threshold_raw
        else:
            kind = "custom"
            threshold = threshold_raw
            energy_loss = loss_raw
        processes.append(
            ParsedProcess(
                name=name,
                kind=kind,
                target="Ar",
                threshold_eV=float(threshold),
                energy_loss_eV=float(energy_loss),
                energy_eV=tuple(float(v) for v in energies),
                cross_section_m2=tuple(float(v) for v in sigmas),
                metadata={
                    "ieej_header_threshold_eV": threshold_raw,
                    "ieej_header_loss_eV": loss_raw,
                    "ieej_units_input": "10^-16 cm^2 = 1e-20 m^2",
                    "duplicate_energies_merged": duplicates,
                },
            )
        )
    if cursor != len(lines):
        raise ExternalDataParseError("IEEJ file has trailing unparsed lines")
    return processes


def parse_aladdin_ionization_html(text: str) -> ParsedProcess:
    """Parse NIFS ALADDIN HTML ionization cross-section table (cm^2 -> m^2)."""
    match_title = re.search(r"\$\s*ION\s+e\s+([A-Za-z0-9+\-]+)\s*\[([^\]]+)\]\s*\(G\)", text)
    species_label = match_title.group(1) if match_title else "unknown"
    charge_label = match_title.group(2) if match_title else "unknown"
    meta_line = ""
    for line in text.splitlines():
        if line.strip().startswith("&"):
            meta_line = line.strip()
            break
    rows = re.findall(r"<TR[^>]*>\s*<TD>([^<]+)</TD>\s*<TD>([^<]+)</TD>\s*</TR>", text)
    if len(rows) < 2:
        raise ExternalDataParseError("ALADDIN HTML table has fewer than two rows")
    energies: list[float] = []
    sigmas: list[float] = []
    for e_text, s_text in rows:
        try:
            energies.append(float(e_text))
            sigmas.append(float(s_text) * ALADDIN_UNIT_TO_M2)
        except ValueError as exc:
            raise ExternalDataParseError("non-numeric ALADDIN row") from exc
    energy_arr = np.asarray(energies, dtype=float)
    sigma_arr = np.asarray(sigmas, dtype=float)
    if not (np.all(np.isfinite(energy_arr)) and np.all(np.isfinite(sigma_arr))):
        raise ExternalDataParseError("non-finite ALADDIN values")
    if np.any(energy_arr < 0.0) or np.any(sigma_arr < 0.0):
        raise ExternalDataParseError("negative ALADDIN values")
    duplicates = 0
    if np.any(np.diff(energy_arr) <= 0.0):
        energies, sigmas, duplicates = _deduplicate_sorted(energy_arr, sigma_arr)
    # Threshold: first numeric value on the parameter line after EVAL header.
    threshold = float(energies[0])
    param_line = ""
    for line in text.splitlines():
        stripped = line.strip()
        if stripped and stripped[0].isdigit() and "<" not in stripped:
            tokens = stripped.split()
            if tokens:
                try:
                    threshold = float(tokens[0])
                    param_line = stripped
                    break
                except ValueError:
                    pass
    # Use lowest positive-energy table point as effective threshold if consistent.
    threshold = min(threshold, float(energies[0])) if threshold > 0.0 else float(energies[0])
    return ParsedProcess(
        name=f"ION:{species_label}[{charge_label}]",
        kind="ionization",
        target=species_label,
        threshold_eV=float(threshold),
        energy_loss_eV=float(threshold),
        energy_eV=tuple(float(v) for v in energies),
        cross_section_m2=tuple(float(v) for v in sigmas),
        metadata={
            "aladdin_meta_line": meta_line,
            "aladdin_param_line": param_line,
            "aladdin_species_label": species_label,
            "aladdin_charge_label": charge_label,
            "aladdin_units_input": "cm^2 -> m^2 (x1e-4)",
            "duplicate_energies_merged": duplicates,
        },
    )


def _raw_to_process(process: ParsedProcess, process_id: str) -> RateProcess:
    return RateProcess(
        process_id=process_id,
        kind=process.kind,
        reaction={
            "elastic_momentum_transfer": "e + Ar -> e + Ar (momentum transfer)",
            "ionization": "e + target -> target+ + 2e",
            "excitation_lumped": "e + Ar -> Ar* (lumped excitation)",
            "custom": "e + target -> products",
        }[process.kind],
        threshold_eV=process.threshold_eV,
        energy_loss_eV=process.energy_loss_eV,
        energy_loss_rule="elastic_mass_ratio" if process.kind == "elastic_momentum_transfer" else "constant",
        energy_eV=np.asarray(process.energy_eV, dtype=float),
        cross_section_m2=np.asarray(process.cross_section_m2, dtype=float),
        interpolation="log_log",
    )


def build_lumped_excitation_process(
    excitation_processes: Sequence[ParsedProcess],
    *,
    process_id: str = "ar_excitation_lumped",
    reference_temperature_eV: float = 3.0,
    midpoint_tolerance: float = 1.0e-3,
    max_refinement_iterations: int = 12,
    max_grid_points: int = 6000,
) -> dict[str, Any]:
    """Sum many excitation cross sections and derive an effective constant energy loss.

    The summed cross section reproduces the total excitation rate exactly at any
    EEDF (linearity of integral).  The project's reduced 0D model uses one
    effective energy-loss value; it is computed as the Maxwellian rate-weighted
    mean threshold at the reference electron temperature and recorded explicitly.
    """
    if not excitation_processes:
        raise ExternalDataParseError("no excitation processes to lump")
    raw_objects = [
        _raw_to_process(proc, f"group_{idx}")
        for idx, proc in enumerate(excitation_processes, start=1)
    ]
    grids = [obj.energy_eV for obj in raw_objects]
    threshold_min = float(min(proc.threshold_eV for proc in excitation_processes))
    common_upper = float(min(float(proc.energy_eV[-1]) for proc in excitation_processes))
    grid = np.unique(np.concatenate(grids))
    grid = grid[(grid >= threshold_min) & (grid <= common_upper)]
    if grid[-1] < common_upper:
        grid = np.append(grid, common_upper)
    if grid.size < 2:
        raise ExternalDataParseError("insufficient energy grid for lumped excitation")
    tolerance = float(midpoint_tolerance)
    if not math.isfinite(tolerance) or tolerance <= 0.0:
        raise ExternalDataParseError("midpoint_tolerance must be finite and > 0")
    iterations = 0
    max_midpoint_error = 0.0
    max_points = int(max_grid_points)
    while iterations < int(max_refinement_iterations) and grid.size < max_points:
        total_grid = np.zeros_like(grid)
        for obj in raw_objects:
            total_grid += obj.cross_section_on_grid(grid)
        midpoints = 0.5 * (grid[:-1] + grid[1:])
        exact_mid = np.zeros_like(midpoints)
        for obj in raw_objects:
            exact_mid += obj.cross_section_on_grid(midpoints)
        predicted_mid = np.empty_like(midpoints)
        for index in range(midpoints.size):
            e0, e1 = float(grid[index]), float(grid[index + 1])
            s0, s1 = float(total_grid[index]), float(total_grid[index + 1])
            em = float(midpoints[index])
            if s0 > 0.0 and s1 > 0.0 and e0 > 0.0 and e1 > 0.0:
                log_s = math.log(s0) + (math.log(em) - math.log(e0)) / (
                    math.log(e1) - math.log(e0)
                ) * (math.log(s1) - math.log(s0))
                predicted_mid[index] = math.exp(log_s)
            else:
                predicted_mid[index] = s0 + (s1 - s0) * (em - e0) / (e1 - e0)
        positive = exact_mid > 0.0
        if not np.any(positive):
            max_midpoint_error = 0.0
            break
        rel_err = np.zeros_like(midpoints)
        rel_err[positive] = np.abs(predicted_mid[positive] - exact_mid[positive]) / exact_mid[positive]
        max_midpoint_error = float(np.max(rel_err))
        if max_midpoint_error <= tolerance:
            break
        refine = midpoints[(rel_err > tolerance) & positive]
        if refine.size == 0:
            break
        grid = np.unique(np.concatenate([grid, refine]))
        iterations += 1
    total_sigma = np.zeros_like(grid)
    for obj in raw_objects:
        total_sigma += obj.cross_section_on_grid(grid)
    rates: list[float] = []
    thresholds: list[float] = []
    for proc, obj in zip(excitation_processes, raw_objects):
        rates.append(maxwellian_rate_coefficient(obj, float(reference_temperature_eV), n_points=600))
        thresholds.append(float(proc.threshold_eV))
    rate_arr = np.asarray(rates, dtype=float)
    thr_arr = np.asarray(thresholds, dtype=float)
    if float(np.sum(rate_arr)) <= 0.0:
        effective_loss = float(np.mean(thr_arr))
    else:
        effective_loss = float(np.sum(rate_arr * thr_arr) / np.sum(rate_arr))
    # Ensure positive above threshold.
    valid = (grid >= threshold_min) & (total_sigma > 0.0)
    if not np.any(valid):
        raise ExternalDataParseError("lumped excitation has no positive cross section")
    return {
        "process_id": process_id,
        "kind": "excitation_lumped",
        "reaction": "e + Ar -> Ar* (sum of resolved excitation cross sections; effective energy loss)",
        "threshold_eV": threshold_min,
        "energy_loss_eV": effective_loss,
        "energy_loss_rule": "constant",
        "interpolation": "log_log",
        "energy_eV": [float(v) for v in grid],
        "cross_section_m2": [float(v) for v in total_sigma],
        "lumping_metadata": {
            "n_group_processes": len(excitation_processes),
            "group_thresholds_eV": thresholds,
            "reference_temperature_eV": float(reference_temperature_eV),
            "rate_weighted_mean_threshold_eV": effective_loss,
            "midpoint_refinement_tolerance": tolerance,
            "midpoint_refinement_iterations": iterations,
            "max_midpoint_relative_error": max_midpoint_error,
            "n_grid_points": int(grid.size),
            "common_upper_energy_eV": common_upper,
            "channels_truncated_to_common_upper": [
                proc.name for proc in excitation_processes if float(proc.energy_eV[-1]) > common_upper
            ],
            "note": (
                "Channel cross sections are summed and the grid is adaptively refined until the "
                "log-log interpolant of the sum matches the sum of channel interpolants within "
                "midpoint_tolerance on all refined intervals; constant effective energy loss replaces "
                "the true multi-threshold energy loss in the reduced 0D model."
            ),
            "group_names": [proc.name for proc in excitation_processes],
        },
    }


_ADF_FLOAT_RE = re.compile(r"[+-]?\d+\.\d+(?:[+-]\d+)?")
_ADF_LEVEL_RE = re.compile(
    r"^\s*(\d+)\s+(\S+)\s+\((\d+)\)(\S)\(\s*([-\d.]+)\)\s+([-\d.]+)"
)
_ADF_RATE_CONSTANT_M3_S_SQRT_K = 8.629e-12  # 8.629e-6 cm^3/s * 1e-6 m^3/cm^3
_KELVIN_PER_EV = 11604.51812
_CM1_PER_EV = 8065.544005


def _parse_fortran_float(token: str) -> float:
    text = token.strip()
    if not text:
        raise ExternalDataParseError("empty numeric token")
    match = re.match(r"^([+-]?\d+\.\d+)([+-]\d+)$", text)
    if match:
        return float(f"{match.group(1)}e{match.group(2)}")
    return float(text)


def parse_adf04_maxwellian_excitation(
    text: str,
    *,
    process_id: str,
    reaction: str,
    reference_temperature_eV: float = 3.0,
    temperatures_eV: Sequence[float] | None = None,
) -> dict[str, Any]:
    """Parse an OPEN-ADAS ADF04 (cophps/copmm) file into a Maxwellian excitation table.

    ADF04 provides thermally averaged effective collision strengths Upsilon(T)
    and Einstein A-values, not energy-resolved cross sections.  Ground-term
    electron-impact excitation rates are therefore built on an independent
    Maxwellian path:

        q_{l->u}(T) = 8.629e-6 cm^3/s * Upsilon_{l->u}(T)
                      / (g_l * sqrt(T[K])) * exp(-DeltaE / Te)

    with an effective ground-term average over fine-structure ground levels
    (levels within 100 cm^-1, weighted by g=2J+1 or LS term weight).  Only
    bound upper levels below the ionization potential are retained.  The rate
    table covers a supplied or default Te grid and stores the rate-weighted
    excitation energy loss at each Te; no cross-section table is fabricated.

    Raw OPEN-ADAS files are personal-use/non-redistributable; callers must keep
    the parsed local manifest under data_local/ and retain the citation.
    """
    raw_lines = [line for line in text.splitlines() if line.strip()]
    if not raw_lines:
        raise ExternalDataParseError("ADF04 file is empty")
    header = raw_lines[0].strip()
    lines = [raw_lines[0]] + [
        line for line in raw_lines[1:] if not line.lstrip().startswith(("C", "c", "!"))
    ]
    header_numbers = re.findall(r"[+-]?\d+\.\d+", header)
    if not header_numbers:
        raise ExternalDataParseError("ADF04 header lacks ionization potential")
    ionization_cm1 = float(header_numbers[-1])
    if not math.isfinite(ionization_cm1) or ionization_cm1 <= 0.0:
        raise ExternalDataParseError("ADF04 header ionization potential must be positive")

    levels: list[dict[str, float | int]] = []
    index = 1
    while index < len(lines):
        line = lines[index]
        if line.lstrip().startswith("-1"):
            break
        match = _ADF_LEVEL_RE.match(line)
        if match:
            level_index = int(match.group(1))
            xj = float(match.group(5))
            energy_cm1 = float(match.group(6))
            if not (math.isfinite(xj) and math.isfinite(energy_cm1)):
                raise ExternalDataParseError(f"non-finite ADF04 level record: {line!r}")
            levels.append(
                {
                    "index": level_index,
                    "energy_cm1": energy_cm1,
                    "energy_eV": energy_cm1 / _CM1_PER_EV,
                    "statistical_weight": 2.0 * xj + 1.0,
                    "term": f"({match.group(3)}){match.group(4)}({xj})",
                    "configuration": match.group(2),
                }
            )
        index += 1
    if index >= len(lines):
        raise ExternalDataParseError("ADF04 level list terminator (-1) not found")
    index += 1

    temperature_K: list[float] | None = None
    while index < len(lines):
        matches = _ADF_FLOAT_RE.findall(lines[index])
        if re.match(r"^\s*\d+\.\d+\s+3\s+", lines[index]):
            values = [_parse_fortran_float(token) for token in matches]
            candidate = values[1:]
            if len(candidate) >= 2 and all(math.isfinite(v) and v > 0.0 for v in candidate) and all(
                b > a for a, b in zip(candidate, candidate[1:])
            ):
                temperature_K = candidate
                index += 1
                break
        index += 1
    if temperature_K is None:
        raise ExternalDataParseError("ADF04 temperature table line (ITYP=3) not found")
    n_temps = len(temperature_K)

    ground_levels = [lv for lv in levels if float(lv["energy_cm1"]) <= 100.0]
    if not ground_levels:
        raise ExternalDataParseError("ADF04 has no ground level near 0 cm^-1")
    ground_indices = {int(lv["index"]) for lv in ground_levels}
    ground_weight_total = float(sum(float(lv["statistical_weight"]) for lv in ground_levels))
    bound_levels = [lv for lv in levels if float(lv["energy_cm1"]) < ionization_cm1 - 1.0e-6]
    bound_indices = {int(lv["index"]) for lv in bound_levels}

    transitions: list[dict[str, Any]] = []
    skipped_rows = 0
    while index < len(lines):
        line = lines[index]
        index += 1
        if line.lstrip().startswith("-1"):
            break
        head = re.match(r"^\s*(\d+)\s+(\d+)\b", line)
        if not head:
            continue
        upper = int(head.group(1))
        lower = int(head.group(2))
        if lower not in ground_indices or upper not in bound_indices or upper in ground_indices:
            continue
        tokens = _ADF_FLOAT_RE.findall(line)
        if len(tokens) < 1 + n_temps:
            skipped_rows += 1
            continue
        # First numeric field is the A-value/Bethe field; Upsilon values follow.
        upsilon = np.asarray([_parse_fortran_float(t) for t in tokens[1 : 1 + n_temps]], dtype=float)
        if not np.all(np.isfinite(upsilon)):
            skipped_rows += 1
            continue
        lower_level = next(lv for lv in ground_levels if int(lv["index"]) == lower)
        upper_level = next(lv for lv in bound_levels if int(lv["index"]) == upper)
        delta_eV = (float(upper_level["energy_cm1"]) - float(lower_level["energy_cm1"])) / _CM1_PER_EV
        if delta_eV <= 0.0:
            continue
        transitions.append(
            {
                "upper_index": upper,
                "lower_index": lower,
                "lower_weight": float(lower_level["statistical_weight"]),
                "delta_eV": delta_eV,
                "upsilon": np.maximum(upsilon, 0.0),
            }
        )
    if not transitions:
        raise ExternalDataParseError("ADF04 contains no ground-term bound excitation transitions")

    if temperatures_eV is None:
        te_grid = np.geomspace(0.05, 15.0, 80)
    else:
        te_grid = np.asarray(temperatures_eV, dtype=float)
        if te_grid.ndim != 1 or te_grid.size < 2 or np.any(te_grid <= 0.0) or np.any(np.diff(te_grid) <= 0.0):
            raise ExternalDataParseError("temperatures_eV must be a positive strictly increasing 1-D grid")
    temps_log_k = np.log(np.asarray(temperature_K, dtype=float))
    upsilon_log = [np.log(np.maximum(tr["upsilon"], 1.0e-300)) for tr in transitions]
    te_k = te_grid * _KELVIN_PER_EV
    log_te_k = np.log(te_k)
    rate_grid = np.zeros(te_grid.size, dtype=float)
    loss_weighted = np.zeros(te_grid.size, dtype=float)
    use = np.ones(te_grid.size, dtype=bool)
    # Upsilon is tabulated from 100 K to 2e6 K (Al) / 500 K to 5e5 K (Cu).
    use &= (te_k >= math.exp(temps_log_k[0])) & (te_k <= math.exp(temps_log_k[-1]))
    log_te_clipped = np.clip(log_te_k, temps_log_k[0], temps_log_k[-1])
    for tr, log_up in zip(transitions, upsilon_log):
        up_eval = np.exp(np.interp(log_te_clipped, temps_log_k, log_up))
        delta = float(tr["delta_eV"])
        # Effective ground-term rate per atom:
        # sum_l (g_l/G) * [C * Upsilon_lu / (g_l sqrt(T)) exp(-dE/Te)]
        # = C * Upsilon_lu / (G sqrt(T)) exp(-dE/Te), so g_l cancels.
        contribution = (
            _ADF_RATE_CONSTANT_M3_S_SQRT_K
            * up_eval
            / (np.sqrt(te_k) * ground_weight_total)
            * np.exp(-delta / te_grid)
        )
        rate_grid += contribution
        loss_weighted += contribution * delta
    loss_grid = np.where(rate_grid > 0.0, loss_weighted / np.maximum(rate_grid, 1.0e-300), 0.0)
    if not np.any(rate_grid[use] > 0.0):
        raise ExternalDataParseError("ADF04 excitation rate table is empty inside the source temperature range")
    ref_te = float(reference_temperature_eV)
    ref_idx = int(np.argmin(np.abs(te_grid - ref_te)))
    if rate_grid[ref_idx] <= 0.0:
        raise ExternalDataParseError("ADF04 excitation rate is zero at the reference temperature")
    threshold_eV = min(float(tr["delta_eV"]) for tr in transitions)
    return {
        "process_id": process_id,
        "kind": "excitation_lumped",
        "reaction": reaction,
        "threshold_eV": threshold_eV,
        "energy_loss_eV": float(loss_grid[ref_idx]),
        "energy_loss_rule": "temperature_table",
        "interpolation": "log_log",
        "rate_model": "maxwellian_table",
        "energy_eV": [],
        "cross_section_m2": [],
        "maxwellian_temperature_eV": [float(v) for v in te_grid],
        "maxwellian_rate_m3_s": [float(v) for v in rate_grid],
        "maxwellian_energy_loss_eV": [float(v) for v in loss_grid],
        "adf04_metadata": {
            "format": "ADF04 ITYP=3 effective collision strengths (Upsilon vs T[K])",
            "header": header,
            "ionization_potential_cm1": ionization_cm1,
            "n_levels_total": len(levels),
            "n_bound_levels": len(bound_levels),
            "ground_level_indices": sorted(ground_indices),
            "ground_weight_total": ground_weight_total,
            "n_transitions_used": len(transitions),
            "n_transition_rows_skipped": skipped_rows,
            "n_temperatures_source": n_temps,
            "source_temperature_range_K": [float(temperature_K[0]), float(temperature_K[-1])],
            "rate_constant_m3_s_sqrt_K": _ADF_RATE_CONSTANT_M3_S_SQRT_K,
            "formula": "q_lu=8.629e-6 cm^3/s * Upsilon/(g_l sqrt(T[K])) exp(-DeltaE/Te); ground-term weighted average; effective loss=rate-weighted DeltaE",
            "reference_temperature_eV": ref_te,
            "reference_energy_loss_eV": float(loss_grid[ref_idx]),
            "note": (
                "ADF04 stores thermally averaged effective collision strengths, not cross sections; "
                "this process uses a direct Maxwellian rate-table path and must not be treated as an EEDF cross-section integral."
            ),
        },
    }


# BEB parameters from Ali & Stone, Int. J. Mass Spectrom. 271 (2008) 51-57,
# Table 4 (Ar 3p5 4s 3P2): orbital, B [eV], U [eV], N, m.
_AR_STAR_3P2_BEB_ORBITALS = (
    ("3p1/2", 22.7356, 87.4876, 2.0, 3.0),
    ("3p3/2", 22.8087, 87.6014, 3.0, 3.0),
    ("4s", 4.2113, 7.2572, 1.0, 4.0),
)
_BOHR_SQUARED_M2 = (0.529177210903e-10) ** 2
_RYDBERG_EV = 13.605693122994


def _beb_orbital_cross_section_m2(
    incident_energy_eV: np.ndarray, *, binding_eV: float, kinetic_eV: float, n_electrons: float, m: float
) -> np.ndarray:
    t = incident_energy_eV / binding_eV
    u = kinetic_eV / binding_eV
    safe_t = np.where(t > 1.0, t, np.nan)
    log_t = np.log(safe_t)
    bracket = 0.5 * log_t * (1.0 - 1.0 / safe_t**2) + (1.0 - 1.0 / safe_t) - log_t / (safe_t + 1.0)
    # BEB normalization S = 4 * pi * a0^2 * N * (R/B)^2 (Ali & Stone 2008, Sec. 2).
    s_factor = 4.0 * math.pi * _BOHR_SQUARED_M2 * n_electrons * (_RYDBERG_EV / binding_eV) ** 2
    sigma = s_factor / (safe_t + (u + 1.0) / m) * bracket
    return np.where(np.isfinite(sigma) & (sigma > 0.0), sigma, 0.0)


def build_ar_star_beb_stepwise_process(
    *,
    level: str = "3P2",
    process_id: str = "ar_star_stepwise_ionization",
    max_energy_eV: float = 500.0,
    n_points: int = 700,
) -> dict[str, Any]:
    """BEB theoretical electron-impact ionization cross section for Ar(3p5 4s 3P2).

    Uses the Binary-Encounter-Bethe expression (Eq. 3) with B, U, N and m from
    Table 4 of M. A. Ali and P. M. Stone, Int. J. Mass Spectrom. 271 (2008)
    51-57, DOI 10.1016/j.ijms.2007.10.006 (NIST archived author copy).  This is
    a traceable theoretical supplement for the Ar* stepwise-ionization channel;
    it is not an evaluated experimental dataset and does not provide Ar*
    quenching rates.
    """
    if level != "3P2":
        raise ExternalDataParseError("only Ar 3p5 4s 3P2 BEB parameters are implemented")
    threshold_eV = 4.2113
    if max_energy_eV <= threshold_eV or n_points < 50:
        raise ExternalDataParseError("invalid BEB energy grid request")
    energy = np.concatenate(
        [np.array([threshold_eV]), np.geomspace(threshold_eV * (1.0 + 1.0e-6), float(max_energy_eV), int(n_points))]
    )
    sigma = np.zeros(energy.size, dtype=float)
    for _name, binding, kinetic, n_electrons, m in _AR_STAR_3P2_BEB_ORBITALS:
        sigma += _beb_orbital_cross_section_m2(
            energy, binding_eV=binding, kinetic_eV=kinetic, n_electrons=n_electrons, m=m
        )
    if not np.any(sigma > 0.0):
        raise ExternalDataParseError("BEB cross section is empty")
    peak_index = int(np.argmax(sigma))
    return {
        "process_id": process_id,
        "kind": "stepwise_ionization",
        "reaction": "e + Ar(3p5 4s 3P2) -> Ar+ + 2e (BEB theoretical cross section)",
        "threshold_eV": threshold_eV,
        "energy_loss_eV": threshold_eV,
        "energy_loss_rule": "constant",
        "interpolation": "log_log",
        "energy_eV": [float(v) for v in energy],
        "cross_section_m2": [float(v) for v in sigma],
        "beb_metadata": {
            "method": "Binary-Encounter-Bethe (Kim-Rudd), modified denominator Eq. (3)",
            "source": "M. A. Ali, P. M. Stone, Int. J. Mass Spectrom. 271 (2008) 51-57, DOI 10.1016/j.ijms.2007.10.006, Table 4",
            "level": "Ar 3p5 4s 3P2",
            "threshold_eV": threshold_eV,
            "orbitals": [
                {"orbital": name, "B_eV": b, "U_eV": u, "N": n, "m": m}
                for name, b, u, n, m in _AR_STAR_3P2_BEB_ORBITALS
            ],
            "peak_energy_eV": float(energy[peak_index]),
            "peak_cross_section_m2": float(sigma[peak_index]),
            "note": "Traceable theoretical supplement; does not supply Ar* quenching rates or claim experimental validation.",
        },
    }


def process_payload_to_rate_process(payload: Mapping[str, Any]) -> RateProcess:
    return RateProcess(
        process_id=str(payload["process_id"]),
        kind=str(payload["kind"]),
        reaction=str(payload["reaction"]),
        threshold_eV=float(payload["threshold_eV"]),
        energy_loss_eV=float(payload["energy_loss_eV"]),
        energy_loss_rule=str(payload["energy_loss_rule"]),
        energy_eV=np.asarray(payload["energy_eV"], dtype=float),
        cross_section_m2=np.asarray(payload.get("cross_section_m2", []), dtype=float),
        interpolation=str(payload.get("interpolation", "log_log")),
        rate_model=str(payload.get("rate_model", "cross_section")),
        maxwellian_temperature_eV=(
            None if payload.get("maxwellian_temperature_eV") is None else np.asarray(payload["maxwellian_temperature_eV"], dtype=float)
        ),
        maxwellian_rate_m3_s=(
            None if payload.get("maxwellian_rate_m3_s") is None else np.asarray(payload["maxwellian_rate_m3_s"], dtype=float)
        ),
        maxwellian_energy_loss_eV=(
            None if payload.get("maxwellian_energy_loss_eV") is None else np.asarray(payload["maxwellian_energy_loss_eV"], dtype=float)
        ),
    )


def processed_payload(process: ParsedProcess, *, process_id: str, reaction: str) -> dict[str, Any]:
    return {
        "process_id": process_id,
        "kind": process.kind,
        "reaction": reaction,
        "threshold_eV": float(process.threshold_eV),
        "energy_loss_eV": float(process.energy_loss_eV),
        "energy_loss_rule": "elastic_mass_ratio" if process.kind == "elastic_momentum_transfer" else "constant",
        "interpolation": "log_log",
        "energy_eV": [float(v) for v in process.energy_eV],
        "cross_section_m2": [float(v) for v in process.cross_section_m2],
        "source_metadata": dict(process.metadata),
    }


def write_local_rate_dataset(
    output_dir: str | Path,
    *,
    dataset_id: str,
    description: str,
    origin: str,
    source_class: str,
    processes: Sequence[Mapping[str, Any]],
    license_info: Mapping[str, Any],
    sources: Sequence[Mapping[str, Any]],
    validity: Mapping[str, Any],
    species_ids: Sequence[str],
    redistributable: bool = False,
    metadata: Mapping[str, Any] | None = None,
) -> Path:
    """Write a standard RateDataset data/manifest pair (LF line endings + sha256)."""
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    data_path = output / f"{dataset_id}.data.json"
    manifest_path = output / f"{dataset_id}.manifest.json"
    # Validate every process before writing.
    clean_processes: list[dict[str, Any]] = []
    for raw in processes:
        payload = dict(raw)
        process_payload = {
            "process_id": payload["process_id"],
            "kind": payload["kind"],
            "reaction": payload["reaction"],
            "threshold_eV": payload["threshold_eV"],
            "energy_loss_eV": payload["energy_loss_eV"],
            "energy_loss_rule": payload["energy_loss_rule"],
            "interpolation": payload.get("interpolation", "log_log"),
            "rate_model": payload.get("rate_model", "cross_section"),
            "energy_eV": payload.get("energy_eV", []),
            "cross_section_m2": payload.get("cross_section_m2", []),
        }
        if process_payload["rate_model"] == "maxwellian_table":
            for key in ("maxwellian_temperature_eV", "maxwellian_rate_m3_s", "maxwellian_energy_loss_eV"):
                process_payload[key] = payload[key]
        RateProcess(
            process_id=str(process_payload["process_id"]),
            kind=str(process_payload["kind"]),
            reaction=str(process_payload["reaction"]),
            threshold_eV=float(process_payload["threshold_eV"]),
            energy_loss_eV=float(process_payload["energy_loss_eV"]),
            energy_loss_rule=str(process_payload["energy_loss_rule"]),
            energy_eV=np.asarray(process_payload["energy_eV"], dtype=float),
            cross_section_m2=np.asarray(process_payload["cross_section_m2"], dtype=float),
            interpolation=str(process_payload["interpolation"]),
            rate_model=str(process_payload["rate_model"]),
            maxwellian_temperature_eV=(
                None if process_payload.get("maxwellian_temperature_eV") is None else np.asarray(process_payload["maxwellian_temperature_eV"], dtype=float)
            ),
            maxwellian_rate_m3_s=(
                None if process_payload.get("maxwellian_rate_m3_s") is None else np.asarray(process_payload["maxwellian_rate_m3_s"], dtype=float)
            ),
            maxwellian_energy_loss_eV=(
                None if process_payload.get("maxwellian_energy_loss_eV") is None else np.asarray(process_payload["maxwellian_energy_loss_eV"], dtype=float)
            ),
        )
        clean_processes.append(process_payload)
    data_payload = {
        "data_version": RATE_DATA_VERSION,
        "dataset_id": dataset_id,
        "processes": clean_processes,
    }
    if metadata:
        data_payload["source_metadata"] = dict(metadata)
    with data_path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(json.dumps(data_payload, ensure_ascii=False, indent=2) + "\n")
    data_hash = _sha256(data_path)
    manifest = {
        "manifest_version": RATE_MANIFEST_VERSION,
        "dataset_id": dataset_id,
        "description": description,
        "origin": origin,
        "source_class": source_class,
        "redistributable": bool(redistributable),
        "license": dict(license_info),
        "species_ids": list(species_ids),
        "validity": dict(validity),
        "sources": [dict(item) for item in sources],
        "files": [
            {
                "path": data_path.name,
                "sha256": data_hash,
                "kind": "rate_data",
                "redistributable": bool(redistributable),
            }
        ],
    }
    if metadata:
        manifest["source_metadata"] = dict(metadata)
    with manifest_path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")
    return manifest_path
