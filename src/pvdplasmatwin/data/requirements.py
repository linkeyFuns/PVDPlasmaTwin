"""Machine-readable data and closure requirement registry (Phase 6 W6.1)."""

from __future__ import annotations

import importlib.resources
import json
from pathlib import Path
from typing import Any, Mapping

from pvdplasmatwin.data.credibility import ALL_SOURCE_CLASSES

REQUIREMENT_REGISTRY_VERSION = "0.1.0"
REQUIREMENT_REGISTRY_MANIFEST = "data_requirement_registry_v0.1.json"
REQUIRED_STATUSES = ("available", "acquirable", "needs_theory", "missing")
PHASE7_STATUSES = (
    "acquired_callable",
    "source_found_license_pending",
    "theoretically_supplemented",
    "no_reliable_data",
)
CURRENT_STATUSES = PHASE7_STATUSES + ("partially_acquired_callable",)


class RequirementRegistryError(ValueError):
    """Invalid data-requirement registry or lookup."""


def requirement_registry_path() -> Path:
    resource = importlib.resources.files("pvdplasmatwin.data").joinpath(
        "manifests", REQUIREMENT_REGISTRY_MANIFEST
    )
    return Path(str(resource))


def load_data_requirement_registry() -> dict[str, Any]:
    path = requirement_registry_path()
    if not path.is_file():
        raise FileNotFoundError(f"data requirement registry not found: {path}")
    payload = json.loads(path.read_text(encoding="utf-8"))
    validate_requirement_registry(payload)
    return payload


def validate_requirement_registry(payload: Mapping[str, Any]) -> None:
    if not isinstance(payload, Mapping):
        raise RequirementRegistryError("requirement registry root must be an object")
    if str(payload.get("registry_version")) != REQUIREMENT_REGISTRY_VERSION:
        raise RequirementRegistryError(
            f"unsupported registry_version {payload.get('registry_version')!r}; "
            f"expected {REQUIREMENT_REGISTRY_VERSION!r}"
        )
    vocabulary = payload.get("status_vocabulary", {})
    if set(vocabulary) != set(REQUIRED_STATUSES):
        raise RequirementRegistryError(f"status_vocabulary must define {REQUIRED_STATUSES}")
    items = payload.get("requirements")
    if not isinstance(items, list) or not items:
        raise RequirementRegistryError("requirements must be a non-empty list")
    seen: set[str] = set()
    for index, item in enumerate(items):
        if not isinstance(item, Mapping):
            raise RequirementRegistryError(f"requirements[{index}] must be an object")
        for required in (
            "id",
            "model_scope",
            "category",
            "quantity",
            "unit",
            "used_by",
            "real_data_status",
            "evidence",
            "current_asset",
            "current_source_class",
            "license_action",
        ):
            if required not in item:
                raise RequirementRegistryError(f"requirements[{index}] missing field {required!r}")
        req_id = str(item["id"]).strip()
        if not req_id or req_id in seen:
            raise RequirementRegistryError(f"duplicate or empty requirement id {req_id!r}")
        seen.add(req_id)
        if str(item["real_data_status"]) not in REQUIRED_STATUSES:
            raise RequirementRegistryError(
                f"requirement {req_id}: invalid real_data_status {item['real_data_status']!r}"
            )
        source_class = item.get("current_source_class")
        if source_class is not None and str(source_class) not in ALL_SOURCE_CLASSES:
            raise RequirementRegistryError(
                f"requirement {req_id}: invalid current_source_class {source_class!r}"
            )
        if not str(item["evidence"]).strip():
            raise RequirementRegistryError(f"requirement {req_id}: evidence must not be empty")
        if not isinstance(item["used_by"], list):
            raise RequirementRegistryError(f"requirement {req_id}: used_by must be a list")
        if "phase7_status" in item and str(item["phase7_status"]) not in PHASE7_STATUSES:
            raise RequirementRegistryError(
                f"requirement {req_id}: invalid phase7_status {item['phase7_status']!r}"
            )
        if "phase8_status" in item and str(item["phase8_status"]) not in CURRENT_STATUSES:
            raise RequirementRegistryError(
                f"requirement {req_id}: invalid phase8_status {item['phase8_status']!r}"
            )
        if "current_status" in item and str(item["current_status"]) not in CURRENT_STATUSES:
            raise RequirementRegistryError(
                f"requirement {req_id}: invalid current_status {item['current_status']!r}"
            )
        history = item.get("status_history")
        if history is not None:
            if not isinstance(history, list):
                raise RequirementRegistryError(f"requirement {req_id}: status_history must be a list")
            for entry in history:
                if not isinstance(entry, Mapping) or str(entry.get("status")) not in CURRENT_STATUSES:
                    raise RequirementRegistryError(
                        f"requirement {req_id}: invalid status_history entry {entry!r}"
                    )


def find_requirement(requirement_id: str, registry: Mapping[str, Any] | None = None) -> dict[str, Any]:
    data = load_data_requirement_registry() if registry is None else registry
    for item in data["requirements"]:
        if item["id"] == requirement_id:
            return dict(item)
    raise RequirementRegistryError(f"unknown requirement id {requirement_id!r}")


def requirement_summary(registry: Mapping[str, Any] | None = None) -> dict[str, Any]:
    data = load_data_requirement_registry() if registry is None else registry
    counts = {status: 0 for status in REQUIRED_STATUSES}
    phase7_counts = {status: 0 for status in PHASE7_STATUSES}
    current_counts = {status: 0 for status in CURRENT_STATUSES}
    categories: dict[str, int] = {}
    for item in data["requirements"]:
        counts[item["real_data_status"]] += 1
        categories[item["category"]] = categories.get(item["category"], 0) + 1
        phase7_status = item.get("phase7_status")
        if phase7_status in phase7_counts:
            phase7_counts[phase7_status] += 1
        current_status = item.get("current_status", item.get("phase8_status", phase7_status))
        if current_status in current_counts:
            current_counts[current_status] += 1
    return {
        "registry_version": data["registry_version"],
        "n_requirements": len(data["requirements"]),
        "status_counts": counts,
        "phase7_status_counts": phase7_counts,
        "current_status_counts": current_counts,
        "category_counts": categories,
        "synthetic_or_assumed_current_assets": sum(
            1
            for item in data["requirements"]
            if item.get("current_source_class") == "synthetic"
        ),
    }
