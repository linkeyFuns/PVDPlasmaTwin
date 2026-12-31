"""Machine-readable model capability and applicability declarations (Phase 6 W6.2)."""

from __future__ import annotations

import importlib.resources
import json
from pathlib import Path
from typing import Any, Mapping

CAPABILITY_MANIFEST_VERSION = "0.1.0"
CAPABILITY_MANIFEST = "model_capabilities_v0.1.json"


class CapabilityError(ValueError):
    """Invalid or unknown model capability declaration."""


def capability_manifest_path() -> Path:
    resource = importlib.resources.files("pvdplasmatwin.data").joinpath(
        "manifests", CAPABILITY_MANIFEST
    )
    return Path(str(resource))


def load_model_capabilities() -> dict[str, Any]:
    path = capability_manifest_path()
    if not path.is_file():
        raise FileNotFoundError(f"model capability manifest not found: {path}")
    payload = json.loads(path.read_text(encoding="utf-8"))
    validate_model_capabilities(payload)
    return payload


def validate_model_capabilities(payload: Mapping[str, Any]) -> None:
    if not isinstance(payload, Mapping):
        raise CapabilityError("capability manifest root must be an object")
    if str(payload.get("manifest_version")) != CAPABILITY_MANIFEST_VERSION:
        raise CapabilityError(
            f"unsupported capability manifest_version {payload.get('manifest_version')!r}; "
            f"expected {CAPABILITY_MANIFEST_VERSION!r}"
        )
    conventions = payload.get("sign_and_unit_conventions")
    if not isinstance(conventions, Mapping) or not conventions:
        raise CapabilityError("sign_and_unit_conventions must be a non-empty mapping")
    models = payload.get("models")
    if not isinstance(models, list) or not models:
        raise CapabilityError("models must be a non-empty list")
    seen: set[str] = set()
    for index, model in enumerate(models):
        if not isinstance(model, Mapping):
            raise CapabilityError(f"models[{index}] must be an object")
        for required in (
            "model_id",
            "display_name",
            "status",
            "capabilities",
            "species",
            "equations_summary",
            "operating_envelope",
            "numerical_validation",
            "physical_validation",
            "known_limitations",
            "excluded_features",
        ):
            if required not in model:
                raise CapabilityError(f"models[{index}] missing field {required!r}")
        model_id = str(model["model_id"]).strip()
        if not model_id or model_id in seen:
            raise CapabilityError(f"duplicate or empty model_id {model_id!r}")
        seen.add(model_id)
        if "not_validated" not in str(model["physical_validation"]) and "validated" not in str(
            model["physical_validation"]
        ):
            raise CapabilityError(f"model {model_id}: physical_validation must state validation status")
        if not str(model["physical_validation"]).strip():
            raise CapabilityError(f"model {model_id}: physical_validation must not be empty")
    regimes = payload.get("validation_regimes")
    if not isinstance(regimes, Mapping):
        raise CapabilityError("validation_regimes must be a mapping")
    for key in ("numerical_validation", "physical_validation", "policy"):
        if key not in regimes:
            raise CapabilityError(f"validation_regimes missing {key!r}")


def get_model_capability(model_id: str) -> dict[str, Any]:
    data = load_model_capabilities()
    for model in data["models"]:
        if model["model_id"] == model_id:
            result = dict(model)
            result["manifest_version"] = data["manifest_version"]
            result["sign_and_unit_conventions"] = dict(data["sign_and_unit_conventions"])
            result["validation_regimes"] = dict(data["validation_regimes"])
            return result
    raise CapabilityError(
        f"unknown model_id {model_id!r}; available: {[m['model_id'] for m in data['models']]}"
    )


def capability_reference(model_id: str) -> dict[str, Any]:
    """Compact capability declaration suitable for PlasmaState applicability/provenance."""
    model = get_model_capability(model_id)
    return {
        "model_id": model["model_id"],
        "manifest_version": model["manifest_version"],
        "status": model["status"],
        "capabilities": list(model["capabilities"]),
        "operating_envelope": dict(model["operating_envelope"]),
        "numerical_validation": model["numerical_validation"],
        "physical_validation": model["physical_validation"],
        "known_limitations": list(model["known_limitations"]),
        "excluded_features": list(model["excluded_features"]),
    }
