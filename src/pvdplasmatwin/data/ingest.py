"""Local ingestion of external/restricted rate tables into the manifest format.

The output is intended for ``data_local/`` and is gitignored.  Non-redistributable
datasets are refused outside a ``data_local`` directory unless explicitly allowed.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Any, Mapping

import numpy as np

from pvdplasmatwin.data.credibility import resolve_source_class
from pvdplasmatwin.data.rates import (
    RATE_DATA_VERSION,
    RATE_MANIFEST_VERSION,
    RateDataError,
    RateDataLicenseError,
    RateProcess,
    _parse_process,
    sha256_file,
)
from pvdplasmatwin.state import canonical_species_id

INGEST_SPEC_VERSION = "0.1.0"
_SAFE_DATASET_CHARS = set("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789._-")


def _write_json_lf(path: Path, payload: Mapping[str, Any]) -> None:
    """Write LF-normalised UTF-8 JSON so sha256 is platform-independent."""
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(json.dumps(payload, ensure_ascii=False, indent=2) + "\n")


def _safe_dataset_id(dataset_id: str) -> str:
    if not dataset_id or any(ch not in _SAFE_DATASET_CHARS for ch in dataset_id):
        raise RateDataError(
            "dataset_id must be non-empty and contain only letters, digits, '.', '_' or '-'"
        )
    return dataset_id


def _read_cross_section_csv(path: Path, *, process_id: str) -> tuple[list[float], list[float]]:
    if not path.is_file():
        raise RateDataError(f"process {process_id!r}: CSV file not found: {path}")
    energies: list[float] = []
    sigmas: list[float] = []
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise RateDataError(f"process {process_id!r}: empty CSV {path.name}")
        missing = [col for col in ("energy_eV", "cross_section_m2") if col not in reader.fieldnames]
        if missing:
            raise RateDataError(f"process {process_id!r}: CSV {path.name} missing columns {missing}")
        for row_number, row in enumerate(reader, start=2):
            try:
                energy = float(row["energy_eV"])
                sigma = float(row["cross_section_m2"])
            except (TypeError, ValueError) as exc:
                raise RateDataError(
                    f"process {process_id!r}: CSV {path.name} row {row_number}: non-numeric energy/sigma"
                ) from exc
            if not (np.isfinite(energy) and np.isfinite(sigma)):
                raise RateDataError(
                    f"process {process_id!r}: CSV {path.name} row {row_number}: non-finite energy/sigma"
                )
            energies.append(energy)
            sigmas.append(sigma)
    return energies, sigmas


def ingest_rate_dataset(
    spec_path: str | Path,
    output_dir: str | Path,
    *,
    enforce_restricted_location: bool = True,
) -> Path:
    """Build a manifest + data JSON pair from a local ingest specification.

    The spec JSON contains dataset metadata and a list of process specs, each
    pointing to a CSV (relative to the spec) with ``energy_eV,cross_section_m2``.
    Returns the written manifest path.
    """
    spec_path = Path(spec_path).resolve()
    if not spec_path.is_file():
        raise RateDataError(f"ingest spec not found: {spec_path}")
    try:
        spec = json.loads(spec_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise RateDataError(f"invalid JSON in ingest spec {spec_path}: {exc}") from exc
    if not isinstance(spec, Mapping):
        raise RateDataError("ingest spec root must be a JSON object")
    spec_version = str(spec.get("spec_version", INGEST_SPEC_VERSION))
    if spec_version != INGEST_SPEC_VERSION:
        raise RateDataError(
            f"unsupported ingest spec_version {spec_version!r}; expected {INGEST_SPEC_VERSION!r}"
        )
    for required in ("dataset_id", "description", "origin", "redistributable", "license", "species_ids", "processes"):
        if required not in spec:
            raise RateDataError(f"ingest spec missing required field {required!r}")

    dataset_id = _safe_dataset_id(str(spec["dataset_id"]).strip())
    origin = str(spec["origin"]).strip()
    if origin not in {"synthetic", "external", "published_fit"}:
        raise RateDataError(f"origin must be synthetic/external/published_fit, got {origin!r}")
    try:
        source_class = resolve_source_class(spec.get("source_class"), origin=origin)
    except ValueError as exc:
        raise RateDataError(str(exc)) from exc
    redistributable = spec["redistributable"]
    if not isinstance(redistributable, bool):
        raise RateDataError("redistributable must be a JSON boolean")
    if not isinstance(spec["license"], Mapping):
        raise RateDataError("license must be a JSON object")
    species_ids = [canonical_species_id(str(sid)) for sid in spec["species_ids"]]
    if not species_ids:
        raise RateDataError("species_ids must not be empty")

    output_dir = Path(output_dir).resolve()
    if enforce_restricted_location and not redistributable:
        if "data_local" not in [part.lower() for part in output_dir.parts]:
            raise RateDataLicenseError(
                "non-redistributable datasets must be written under a data_local/ directory "
                "(or pass enforce_restricted_location=False explicitly)"
            )

    process_specs = spec["processes"]
    if not isinstance(process_specs, list) or not process_specs:
        raise RateDataError("processes must be a non-empty list")
    processes: list[RateProcess] = []
    seen_ids: set[str] = set()
    for index, raw in enumerate(process_specs):
        if not isinstance(raw, Mapping):
            raise RateDataError(f"processes[{index}] must be a JSON object")
        required = (
            "process_id",
            "kind",
            "reaction",
            "threshold_eV",
            "energy_loss_eV",
            "energy_loss_rule",
            "csv",
        )
        missing = [key for key in required if key not in raw]
        if missing:
            raise RateDataError(f"processes[{index}] missing fields {missing}")
        csv_rel = Path(str(raw["csv"]))
        if csv_rel.is_absolute():
            raise RateDataError(f"processes[{index}].csv must be relative to the ingest spec")
        csv_path = (spec_path.parent / csv_rel).resolve()
        energies, sigmas = _read_cross_section_csv(csv_path, process_id=str(raw["process_id"]))
        process_payload: dict[str, Any] = {
            "process_id": raw["process_id"],
            "kind": raw["kind"],
            "reaction": raw["reaction"],
            "threshold_eV": raw["threshold_eV"],
            "energy_loss_eV": raw["energy_loss_eV"],
            "energy_loss_rule": raw["energy_loss_rule"],
            "interpolation": raw.get("interpolation", "log_log"),
            "energy_eV": energies,
            "cross_section_m2": sigmas,
        }
        process = _parse_process(process_payload, where=f"processes[{index}]")
        if process.process_id in seen_ids:
            raise RateDataError(f"duplicate process_id {process.process_id!r}")
        seen_ids.add(process.process_id)
        processes.append(process)

    output_dir.mkdir(parents=True, exist_ok=True)
    data_path = output_dir / f"{dataset_id}.data.json"
    manifest_path = output_dir / f"{dataset_id}.manifest.json"
    data_payload = {
        "data_version": RATE_DATA_VERSION,
        "dataset_id": dataset_id,
        "processes": [process.to_dict() for process in processes],
    }
    _write_json_lf(data_path, data_payload)
    data_hash = sha256_file(data_path)
    manifest = {
        "manifest_version": RATE_MANIFEST_VERSION,
        "dataset_id": dataset_id,
        "description": str(spec["description"]),
        "origin": origin,
        "source_class": source_class,
        "redistributable": redistributable,
        "license": dict(spec["license"]),
        "species_ids": species_ids,
        "validity": dict(spec.get("validity", {})),
        "sources": [dict(source) for source in spec.get("sources", [])],
        "files": [
            {
                "path": data_path.name,
                "sha256": data_hash,
                "kind": "rate_data",
                "redistributable": redistributable,
            }
        ],
    }
    _write_json_lf(manifest_path, manifest)
    return manifest_path
