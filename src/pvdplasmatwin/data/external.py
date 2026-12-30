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


def process_payload_to_rate_process(payload: Mapping[str, Any]) -> RateProcess:
    return RateProcess(
        process_id=str(payload["process_id"]),
        kind=str(payload["kind"]),
        reaction=str(payload["reaction"]),
        threshold_eV=float(payload["threshold_eV"]),
        energy_loss_eV=float(payload["energy_loss_eV"]),
        energy_loss_rule=str(payload["energy_loss_rule"]),
        energy_eV=np.asarray(payload["energy_eV"], dtype=float),
        cross_section_m2=np.asarray(payload["cross_section_m2"], dtype=float),
        interpolation=str(payload.get("interpolation", "log_log")),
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
            "energy_eV": payload["energy_eV"],
            "cross_section_m2": payload["cross_section_m2"],
        }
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
