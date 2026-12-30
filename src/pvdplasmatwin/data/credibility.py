"""Data provenance classification and conservative mixed-source credibility.

Phase 6 distinguishes six source classes (synthetic, evaluated, literature,
theoretical, experimental, calibrated).  Legacy manifests that only carry the
older ``origin`` field (synthetic / external / published_fit) receive an
explicit ``unclassified_external`` fallback for external entries rather than
being upgraded to an unsupported physical-data label.

Credibility is always conservative: any synthetic component makes the combined
output a synthetic/mixed benchmark, never a real-physics validation.
"""

from __future__ import annotations

import hashlib
import importlib.resources
from pathlib import Path
from typing import Any, Mapping, Sequence

SOURCE_CLASSES = (
    "synthetic",
    "evaluated",
    "literature",
    "theoretical",
    "experimental",
    "calibrated",
)
UNCLASSIFIED_EXTERNAL = "unclassified_external"
ALL_SOURCE_CLASSES = SOURCE_CLASSES + (UNCLASSIFIED_EXTERNAL,)
CREDIBILITY_SCHEMA_VERSION = "0.1.0"


def validate_source_class(value: str) -> str:
    text = str(value).strip()
    if text not in ALL_SOURCE_CLASSES:
        raise ValueError(
            f"source_class must be one of {SOURCE_CLASSES} (or {UNCLASSIFIED_EXTERNAL!r}), got {value!r}"
        )
    return text


def source_class_from_origin(origin: str) -> str:
    """Legacy fallback mapping; never upgrades external data to a physical class."""
    text = str(origin).strip()
    if text == "synthetic":
        return "synthetic"
    if text == "published_fit":
        return "calibrated"
    if text == "external":
        return UNCLASSIFIED_EXTERNAL
    raise ValueError(f"unknown data origin {origin!r}")


def resolve_source_class(value: str | None, *, origin: str) -> str:
    if value is None or not str(value).strip():
        return source_class_from_origin(origin)
    return validate_source_class(str(value))


def portable_manifest_path(path: str | Path | None) -> str | None:
    """Return a portable provenance reference without local absolute paths."""
    if path is None:
        return None
    resolved = Path(path).resolve()
    try:
        package_root = Path(importlib.resources.files("pvdplasmatwin.data")).resolve()
    except Exception:  # pragma: no cover - defensive for unusual installs
        package_root = None
    if package_root is not None:
        try:
            rel = resolved.relative_to(package_root).as_posix()
            return f"package://pvdplasmatwin/data/{rel}"
        except ValueError:
            pass
    return f"local://{resolved.name}"


def file_sha256(path: str | Path | None) -> str | None:
    if path is None:
        return None
    candidate = Path(path)
    if not candidate.is_file():
        return None
    digest = hashlib.sha256()
    with candidate.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def rate_dataset_credential(dataset: Any) -> dict[str, Any]:
    """Build a provenance/credibility component for a RateDataset."""
    manifest_path = getattr(dataset, "manifest_path", None)
    return {
        "component": "rate_dataset",
        "dataset_id": str(getattr(dataset, "dataset_id", "")),
        "origin": str(getattr(dataset, "origin", "")),
        "source_class": str(getattr(dataset, "source_class", ""))
        or source_class_from_origin(str(getattr(dataset, "origin", "synthetic"))),
        "redistributable": bool(getattr(dataset, "redistributable", False)),
        "license": dict(getattr(dataset, "license", {}) or {}),
        "manifest_path": portable_manifest_path(manifest_path),
        "manifest_sha256": file_sha256(manifest_path),
        "files": [
            {
                "path": str(entry.get("path")),
                "sha256": str(entry.get("sha256")),
                "redistributable": bool(entry.get("redistributable", False)),
            }
            for entry in (getattr(dataset, "files", ()) or ())
        ],
        "validity": dict(getattr(dataset, "validity", {}) or {}),
        "sources": [dict(source) for source in (getattr(dataset, "sources", ()) or ())],
    }


def target_credential(target: Any) -> dict[str, Any]:
    """Build a provenance/credibility component for a MetalTarget."""
    source_class = str(getattr(target, "source_class", "")) or source_class_from_origin(
        str(getattr(target, "origin", "synthetic"))
    )
    return {
        "component": "metal_target",
        "dataset_id": getattr(target, "dataset_id", None),
        "element": str(getattr(target, "element", "")),
        "origin": str(getattr(target, "origin", "")),
        "source_class": source_class,
        "license": dict(getattr(target, "license", {}) or {}),
        "sources": [dict(source) for source in (getattr(target, "sources", ()) or ())],
        "notes": str(getattr(target, "notes", "")),
    }


def surface_credential(parameters: Any, *, case_info: Mapping[str, Any] | None = None) -> dict[str, Any]:
    """Credibility component for Berg surface parameters.

    Only explicitly labelled legacy literature cases are marked as partially
    literature; all default N2/AlN surface parameters remain synthetic.
    """
    info = dict(case_info or {})
    status = str(info.get("status", "synthetic"))
    if status == "synthetic":
        source_class = "synthetic"
    elif status.startswith("literature"):
        source_class = "literature"
    elif status.startswith("synthetic"):
        source_class = "synthetic"
    else:
        source_class = UNCLASSIFIED_EXTERNAL
    return {
        "component": "surface_parameters",
        "dataset_id": info.get("case_id") or info.get("label"),
        "origin": status,
        "source_class": source_class,
        "license": {"name": "synthetic-internal" if source_class == "synthetic" else "legacy-traceable"},
        "sources": [{"source_id": "surface_parameters", "notes": str(info.get("provenance", ""))}]
        if info.get("provenance")
        else [],
        "notes": str(info.get("provenance", "")),
        "parameters": parameters.to_dict() if hasattr(parameters, "to_dict") else None,
    }


def combine_credibility(
    components: Sequence[Mapping[str, Any]],
    *,
    notes: Sequence[str] = (),
) -> dict[str, Any]:
    """Combine provenance components into a conservative credibility declaration."""
    clean: list[dict[str, Any]] = []
    for raw in components:
        if raw is None:
            continue
        item = dict(raw)
        source_class = str(item.get("source_class", "")).strip()
        if not source_class:
            source_class = source_class_from_origin(str(item.get("origin", "synthetic")))
        item["source_class"] = validate_source_class(source_class)
        clean.append(item)
    if not clean:
        return {
            "schema_version": CREDIBILITY_SCHEMA_VERSION,
            "components": [],
            "source_classes": [],
            "contains_synthetic": False,
            "contains_unclassified_external": False,
            "mixed_sources": False,
            "all_synthetic": False,
            "status": "unspecified",
            "support_level": "unspecified",
            "validated_domain": None,
            "notes": list(notes),
        }
    classes = sorted({item["source_class"] for item in clean})
    contains_synthetic = "synthetic" in classes
    contains_unclassified = UNCLASSIFIED_EXTERNAL in classes
    all_synthetic = all(item["source_class"] == "synthetic" for item in clean)
    non_synthetic = [c for c in classes if c != "synthetic"]
    mixed = len(classes) > 1
    if all_synthetic:
        status = "synthetic_benchmark"
        support_level = "synthetic_only"
    elif contains_synthetic:
        status = "mixed_synthetic_external_sources"
        support_level = "not_real_physics_validated_mixed_sources"
    elif contains_unclassified:
        status = "external_unclassified_sources"
        support_level = "not_physical_validation_unclassified"
    elif mixed:
        status = "mixed_external_sources"
        support_level = "mixed_external_sources_not_validated"
    else:
        status = "external_data_model_output"
        support_level = f"{classes[0]}_data_not_device_validated"
    messages = list(notes)
    if contains_synthetic:
        messages.append(
            "At least one key data/model component is synthetic or effective closure; "
            "outputs are not supported by evaluated physical data or experimental validation."
        )
    if non_synthetic:
        messages.append(
            "External-source components require local license/source traceability; "
            "no real-device validation is implied by their presence."
        )
    return {
        "schema_version": CREDIBILITY_SCHEMA_VERSION,
        "components": clean,
        "source_classes": classes,
        "contains_synthetic": contains_synthetic,
        "contains_unclassified_external": contains_unclassified,
        "mixed_sources": mixed,
        "all_synthetic": all_synthetic,
        "status": status,
        "support_level": support_level,
        "validated_domain": None,
        "notes": messages,
    }


def merge_credibility(base: Mapping[str, Any], *, extra_components: Sequence[Mapping[str, Any]] = ()) -> dict[str, Any]:
    components: list[Mapping[str, Any]] = list(base.get("components", []) or [])
    components.extend(extra_components)
    return combine_credibility(components)
