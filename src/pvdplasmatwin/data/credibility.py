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
ORIGIN_SOURCE_CLASS_COMPATIBILITY = {
    "synthetic": ("synthetic",),
    "published_fit": ("calibrated",),
    "external": (
        "evaluated",
        "literature",
        "theoretical",
        "experimental",
        "calibrated",
        "unclassified_external",
    ),
}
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


def validate_origin_source_class(origin: str, source_class: str) -> tuple[str, str]:
    """Validate that origin and source_class describe a consistent data category.

    Rules: synthetic origin requires synthetic source_class; published_fit
    requires calibrated; external may use evaluated/literature/theoretical/
    experimental/calibrated/unclassified_external but never synthetic.
    """
    origin_text = str(origin).strip()
    if origin_text not in ORIGIN_SOURCE_CLASS_COMPATIBILITY:
        raise ValueError(f"unknown data origin {origin!r}")
    class_text = validate_source_class(str(source_class))
    allowed = ORIGIN_SOURCE_CLASS_COMPATIBILITY[origin_text]
    if class_text not in allowed:
        raise ValueError(
            f"inconsistent origin/source_class: origin={origin_text!r} requires source_class in "
            f"{allowed}, got {class_text!r}"
        )
    return origin_text, class_text


def resolve_source_class(value: str | None, *, origin: str) -> str:
    if value is None or not str(value).strip():
        resolved = source_class_from_origin(origin)
    else:
        resolved = validate_source_class(str(value))
    validate_origin_source_class(origin, resolved)
    return resolved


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


def closure_credential(
    parameters: Mapping[str, Any] | None = None,
    *,
    model_id: str = "unspecified_model",
    source_class: str = "synthetic",
) -> dict[str, Any]:
    """Declare effective closure parameters explicitly in credibility combinations.

    Default effective closures (wall loss area, gas exchange, rarefaction, SEE
    heating split, target yield scaling, eta_abs unless externally calibrated)
    are model assumptions/effective parameters, not measured physical data.
    """
    resolved = validate_source_class(source_class)
    origin = "synthetic" if resolved == "synthetic" else "external"
    return {
        "component": "effective_closures",
        "dataset_id": f"{model_id}_effective_closures",
        "model_id": str(model_id),
        "origin": origin,
        "source_class": resolved,
        "license": {"name": "model_effective_closure_assumption"},
        "sources": [],
        "parameters": {
            str(key): value
            for key, value in dict(parameters or {}).items()
            if isinstance(value, (int, float, str, bool)) or value is None
        },
        "notes": (
            "Effective closure parameters are assumed/model-effective values, not measured "
            "physical constants; they remain synthetic unless explicitly calibrated with "
            "experimental data."
        ),
    }


def waveform_credential(
    waveform_or_metadata: Any,
    *,
    fallback_source_class: str = "synthetic",
) -> dict[str, Any]:
    """Credibility component for a trapezoidal or imported waveform."""
    if isinstance(waveform_or_metadata, Mapping):
        metadata = dict(waveform_or_metadata)
    else:
        metadata = dict(getattr(waveform_or_metadata, "metadata", {}) or {})
    source_class = metadata.get("source_class")
    if not source_class:
        kind = str(metadata.get("kind", ""))
        if kind == "trapezoidal" or not metadata:
            source_class = "synthetic"
        else:
            source_class = fallback_source_class
    source_class = validate_source_class(str(source_class))
    origin = metadata.get("origin")
    if origin is None:
        origin = "synthetic" if source_class == "synthetic" else "external"
    validate_origin_source_class(str(origin), source_class)
    kind = str(metadata.get("kind", "unspecified"))
    return {
        "component": "waveform",
        "dataset_id": metadata.get("source_file") or f"waveform_{kind}",
        "kind": kind,
        "origin": str(origin),
        "source_class": source_class,
        "source_file": metadata.get("source_file"),
        "source_sha256": metadata.get("source_sha256"),
        "license": {"name": "synthetic_waveform" if source_class == "synthetic" else "user_supplied_waveform"},
        "sources": [],
        "metadata": {
            key: value
            for key, value in metadata.items()
            if key in {"kind", "source_file", "source_sha256", "time_unit", "period_s", "synthetic_example"}
        },
        "notes": "Waveform source class is included conservatively in model credibility.",
    }


def assemble_model_credibility(
    *,
    ar_rates: Any = None,
    metal_rates: Any = None,
    target: Any = None,
    surface_component: Mapping[str, Any] | None = None,
    waveform: Any = None,
    closure_parameters: Mapping[str, Any] | None = None,
    model_id: str = "unspecified_model",
    extra_components: Sequence[Mapping[str, Any]] = (),
) -> dict[str, Any]:
    """Single source of truth for model credibility used by export/workflows/UI."""
    components: list[Mapping[str, Any]] = []
    if ar_rates is not None:
        components.append(rate_dataset_credential(ar_rates))
    if metal_rates is not None:
        components.append(rate_dataset_credential(metal_rates))
    if target is not None:
        components.append(target_credential(target))
    if surface_component is not None:
        components.append(dict(surface_component))
    if waveform is not None:
        components.append(waveform_credential(waveform))
    components.append(closure_credential(closure_parameters, model_id=model_id))
    components.extend(dict(item) for item in extra_components)
    return combine_credibility(components)
