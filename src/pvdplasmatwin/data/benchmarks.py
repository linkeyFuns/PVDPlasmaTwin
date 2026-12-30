"""Independent literature/physical validation benchmark gate (Phase 6 W6.3)."""

from __future__ import annotations

import importlib.resources
import json
import math
from pathlib import Path
from typing import Any, Mapping, Sequence

from pvdplasmatwin.data.credibility import source_class_from_origin

BENCHMARK_REGISTRY_VERSION = "0.1.0"
BENCHMARK_REGISTRY_MANIFEST = "literature_benchmark_registry_v0.1.json"
PHYSICAL_SOURCE_CLASSES = {"evaluated", "literature", "experimental"}
ALLOWED_ASSET_CLASSES = PHYSICAL_SOURCE_CLASSES | {"theoretical", "calibrated"}


class BenchmarkValidationError(ValueError):
    """A candidate benchmark case violates the physical-validation data policy."""


def benchmark_registry_path() -> Path:
    resource = importlib.resources.files("pvdplasmatwin.data").joinpath(
        "manifests", BENCHMARK_REGISTRY_MANIFEST
    )
    return Path(str(resource))


def load_benchmark_registry() -> dict[str, Any]:
    path = benchmark_registry_path()
    if not path.is_file():
        raise FileNotFoundError(f"literature benchmark registry not found: {path}")
    payload = json.loads(path.read_text(encoding="utf-8"))
    validate_benchmark_registry(payload)
    return payload


def validate_benchmark_registry(payload: Mapping[str, Any]) -> None:
    if not isinstance(payload, Mapping):
        raise BenchmarkValidationError("benchmark registry root must be an object")
    if str(payload.get("registry_version")) != BENCHMARK_REGISTRY_VERSION:
        raise BenchmarkValidationError(
            f"unsupported registry_version {payload.get('registry_version')!r}; "
            f"expected {BENCHMARK_REGISTRY_VERSION!r}"
        )
    if not str(payload.get("policy", "")).strip():
        raise BenchmarkValidationError("benchmark policy must not be empty")
    entries = payload.get("benchmarks")
    if not isinstance(entries, list) or not entries:
        raise BenchmarkValidationError("benchmarks must be a non-empty list")
    seen: set[str] = set()
    for index, entry in enumerate(entries):
        if not isinstance(entry, Mapping):
            raise BenchmarkValidationError(f"benchmarks[{index}] must be an object")
        for required in (
            "benchmark_id",
            "type",
            "model_target",
            "status",
            "physical_validation_performed",
            "required_observables",
            "required_data_assets",
            "ingestion_interface",
        ):
            if required not in entry:
                raise BenchmarkValidationError(f"benchmarks[{index}] missing {required!r}")
        benchmark_id = str(entry["benchmark_id"]).strip()
        if not benchmark_id or benchmark_id in seen:
            raise BenchmarkValidationError(f"duplicate or empty benchmark_id {benchmark_id!r}")
        seen.add(benchmark_id)
        status = str(entry["status"])
        if status not in {"blocked", "available", "passed"}:
            raise BenchmarkValidationError(f"benchmark {benchmark_id}: unsupported status {status!r}")
        if status == "blocked":
            reasons = entry.get("blocking_reasons")
            if not isinstance(reasons, list) or len(reasons) < 2 or not all(str(r).strip() for r in reasons):
                raise BenchmarkValidationError(
                    f"benchmark {benchmark_id}: blocked entry requires at least two substantive blocking_reasons"
                )
            if bool(entry["physical_validation_performed"]):
                raise BenchmarkValidationError(
                    f"benchmark {benchmark_id}: blocked benchmark cannot claim physical_validation_performed=True"
                )


def get_literature_benchmark(benchmark_id: str = "ar_al_dcms_literature_v0.1") -> dict[str, Any]:
    registry = load_benchmark_registry()
    for entry in registry["benchmarks"]:
        if entry["benchmark_id"] == benchmark_id:
            result = dict(entry)
            result["registry_version"] = registry["registry_version"]
            return result
    raise BenchmarkValidationError(f"unknown benchmark_id {benchmark_id!r}")


def validate_literature_benchmark_case(case: Mapping[str, Any]) -> dict[str, Any]:
    """Gate an external literature benchmark case before allowing physical validation claims.

    Required keys: benchmark_id, case_id, observables (mapping with all required
    observables present and finite/non-empty), data_components (sequence of
    provenance mappings), source_citations (non-empty sequence), license_status.
    Synthetic data, missing/None/non-finite values, or missing citations are rejected.
    """
    if not isinstance(case, Mapping):
        raise BenchmarkValidationError("benchmark case must be a mapping")
    benchmark = get_literature_benchmark(str(case.get("benchmark_id", "ar_al_dcms_literature_v0.1")))
    case_id = str(case.get("case_id", "")).strip()
    if not case_id:
        raise BenchmarkValidationError("case_id must not be empty")
    components: Sequence[Mapping[str, Any]] = case.get("data_components", ())
    if not components:
        raise BenchmarkValidationError("benchmark case requires explicit data_components provenance")
    classes: list[str] = []
    for component in components:
        if not isinstance(component, Mapping):
            raise BenchmarkValidationError("each data component must be a provenance mapping")
        source_class = str(component.get("source_class", "")).strip()
        if not source_class:
            origin = component.get("origin")
            if origin is None:
                raise BenchmarkValidationError("data component lacks source_class/origin")
            source_class = source_class_from_origin(str(origin))
        if source_class == "synthetic":
            raise BenchmarkValidationError(
                "synthetic component cannot be used as an independent physical benchmark"
            )
        if source_class not in ALLOWED_ASSET_CLASSES:
            raise BenchmarkValidationError(
                f"data component source_class {source_class!r} is not acceptable for a physical benchmark"
            )
        classes.append(source_class)
    if not any(source_class in PHYSICAL_SOURCE_CLASSES for source_class in classes):
        raise BenchmarkValidationError(
            "benchmark case must contain at least one evaluated/literature/experimental data component"
        )
    citations = case.get("source_citations")
    if not isinstance(citations, (list, tuple)) or not citations or not all(str(c).strip() for c in citations):
        raise BenchmarkValidationError("benchmark case requires non-empty source_citations")
    license_status = str(case.get("license_status", "")).strip()
    if license_status not in {"verified_redistributable", "verified_local_only", "user_authorized_local"}:
        raise BenchmarkValidationError(
            "license_status must be verified_redistributable/verified_local_only/user_authorized_local"
        )
    observables = case.get("observables")
    if not isinstance(observables, Mapping):
        raise BenchmarkValidationError("observables must be a mapping")
    required = list(benchmark["required_observables"])
    missing_obs = [
        name
        for name in required
        if name not in observables and not any(key.split(" ")[0] == name.split(" ")[0] for key in observables)
    ]
    if missing_obs:
        raise BenchmarkValidationError(f"benchmark case missing required observables: {missing_obs}")
    descriptive_hints = ("source", "license", "citation", "geometry_or_volume", "notes")
    for name, value in observables.items():
        if value is None:
            raise BenchmarkValidationError(f"observable {name!r} must not be None")
        if isinstance(value, bool):
            raise BenchmarkValidationError(f"observable {name!r} must be a measurement or descriptive value, not boolean")
        if isinstance(value, (int, float)):
            if not math.isfinite(float(value)):
                raise BenchmarkValidationError(f"observable {name!r} must be finite")
        elif isinstance(value, str):
            if not value.strip():
                raise BenchmarkValidationError(f"observable {name!r} must not be an empty string")
        elif isinstance(value, Mapping):
            if not value:
                raise BenchmarkValidationError(f"observable {name!r} must not be an empty mapping")
        elif isinstance(value, (list, tuple)):
            if not value:
                raise BenchmarkValidationError(f"observable {name!r} must not be empty")
        else:
            raise BenchmarkValidationError(f"observable {name!r} has unsupported value type {type(value).__name__}")
        if not any(hint in name.lower() for hint in descriptive_hints):
            if not isinstance(value, (int, float)) or isinstance(value, bool):
                raise BenchmarkValidationError(
                    f"measurement observable {name!r} must be a finite numeric value"
                )
    return {
        "accepted": True,
        "benchmark_id": benchmark["benchmark_id"],
        "case_id": case_id,
        "source_classes": sorted(set(classes)),
        "license_status": license_status,
        "citation_count": len(citations),
    }

def physical_validation_status() -> dict[str, Any]:
    registry = load_benchmark_registry()
    entries = [
        {
            "benchmark_id": entry["benchmark_id"],
            "status": entry["status"],
            "physical_validation_performed": bool(entry["physical_validation_performed"]),
            "blocking_reasons": list(entry.get("blocking_reasons", [])),
        }
        for entry in registry["benchmarks"]
    ]
    blocked = [entry for entry in entries if entry["status"] == "blocked"]
    performed = [entry for entry in entries if entry["physical_validation_performed"]]
    return {
        "registry_version": registry["registry_version"],
        "physical_validation_performed": bool(performed),
        "status": "blocked" if blocked and not performed else ("passed" if performed else "not_started"),
        "benchmarks": entries,
    }
