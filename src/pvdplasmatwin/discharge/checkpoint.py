"""Content-addressed model/configuration fingerprints for solver checkpoints.

A checkpoint may only be reused when the full ODE model definition, waveform,
configuration, rate/target data hashes, package/schema versions and solver
state-transform version are identical.  This prevents stale checkpoints from a
different model or edited local dataset being reported as already converged.
"""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Any, Mapping

import numpy as np

from pvdplasmatwin import __version__ as PACKAGE_VERSION
from pvdplasmatwin.data.credibility import file_sha256
from pvdplasmatwin.state import SCHEMA_VERSION as PLASMA_STATE_SCHEMA_VERSION

CHECKPOINT_FINGERPRINT_SCHEMA = "pvdplasmatwin_checkpoint_fingerprint"
CHECKPOINT_FINGERPRINT_VERSION = "1.0.0"


def _jsonable(value: Any) -> Any:
    if isinstance(value, Mapping):
        return {str(k): _jsonable(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [_jsonable(v) for v in value]
    if isinstance(value, np.ndarray):
        return [_jsonable(v) for v in value.tolist()]
    if isinstance(value, (np.bool_, bool)):
        return bool(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, (np.floating, float)):
        out = float(value)
        if not math.isfinite(out):
            return str(out)
        return out
    if isinstance(value, Path):
        return value.name
    return value


def canonical_json(payload: Any) -> str:
    return json.dumps(_jsonable(payload), ensure_ascii=False, sort_keys=True, separators=(",", ":"))


def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _array_sha256(array: np.ndarray) -> str:
    arr = np.ascontiguousarray(np.asarray(array, dtype="<f8").reshape(-1))
    digest = hashlib.sha256()
    digest.update(str(arr.size).encode("ascii"))
    digest.update(b":")
    digest.update(arr.tobytes())
    return digest.hexdigest()


def _dataset_fingerprint(dataset: Any) -> dict[str, Any] | None:
    if dataset is None:
        return None
    manifest_path = getattr(dataset, "manifest_path", None)
    manifest_dir = None if manifest_path is None else Path(str(manifest_path)).resolve().parent
    files = []
    for entry in getattr(dataset, "files", ()) or ():
        path = entry.get("path") if isinstance(entry, Mapping) else getattr(entry, "path", None)
        name = Path(str(path)).name if path is not None else None
        sha = entry.get("sha256") if isinstance(entry, Mapping) else getattr(entry, "sha256", None)
        actual_sha = None
        if manifest_dir is not None and path is not None:
            raw_path = Path(str(path))
            candidates = [manifest_dir / raw_path]
            if "\\" in str(path):
                candidates.append(manifest_dir / Path(str(path).replace("\\", "/")))
            for candidate in candidates:
                resolved = candidate.resolve()
                if resolved.is_file():
                    actual_sha = file_sha256(resolved)
                    break
        files.append(
            {
                "name": name,
                "sha256": None if sha is None else str(sha),
                "actual_file_sha256": actual_sha,
            }
        )
    files.sort(key=lambda item: (str(item["name"]), str(item["sha256"])))
    metadata = getattr(dataset, "metadata", {}) or {}
    return {
        "dataset_id": str(getattr(dataset, "dataset_id", "")),
        "origin": str(getattr(dataset, "origin", "")),
        "source_class": str(getattr(dataset, "source_class", "")),
        "manifest_name": None if manifest_path is None else Path(str(manifest_path)).name,
        "manifest_sha256": file_sha256(manifest_path),
        "files": files,
        "validity": _jsonable(dict(getattr(dataset, "validity", {}) or {})),
        "metadata_sha256": sha256_text(canonical_json(metadata)),
    }


def _target_fingerprint(target: Any) -> dict[str, Any]:
    fields: dict[str, Any] = {}
    for name in getattr(target, "__dataclass_fields__", {}) or {}:
        try:
            fields[name] = getattr(target, name)
        except AttributeError:
            continue
    return _jsonable(fields)


def _waveform_fingerprint(waveform: Any) -> dict[str, Any]:
    return {
        "period_s": float(waveform.period_s),
        "n_samples": int(waveform.n_samples),
        "time_sha256": _array_sha256(waveform.time_s),
        "voltage_sha256": _array_sha256(waveform.voltage_V),
        "current_sha256": _array_sha256(waveform.current_A),
        "metadata": _jsonable(dict(getattr(waveform, "metadata", {}) or {})),
    }


def _params_fingerprint(model: Any) -> dict[str, Any]:
    params = model.params
    fields: dict[str, Any] = {}
    for name in getattr(params, "__dataclass_fields__", {}) or {}:
        try:
            fields[name] = getattr(params, name)
        except AttributeError:
            continue
    return _jsonable(fields)


def build_model_fingerprint(
    model: Any,
    *,
    extra: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    """Full deterministic model/config/data/version fingerprint for checkpoints."""
    transform_signature = None
    if hasattr(model, "solver_transform_signature"):
        transform_signature = model.solver_transform_signature()
    model_metadata = {
        "energy_loss_eV": _jsonable(dict(getattr(model, "_energy_loss_eV", {}) or {})),
        "cu_radiative_decays_per_s": _jsonable(
            dict(getattr(model, "_cu_radiative_decays_per_s", {}) or {})
        ),
        "cu_deexcitation_fits": _jsonable(dict(getattr(model, "_cu_deexcitation_fits", {}) or {})),
        "cu_heavy_rates": _jsonable(dict(getattr(model, "_cu_heavy_rates", {}) or {})),
        "cu_excitation_formulas": _jsonable(dict(getattr(model, "_cu_excitation_formulas", {}) or {})),
        "low_te_mixing_anchor_m3_s": float(getattr(model, "_low_te_mixing_anchor_m3_s", 0.0)),
    }
    extensions = {
        str(key): {"start": int(sl.start), "stop": int(sl.stop)}
        for key, sl in sorted((getattr(model, "_extension_slices", {}) or {}).items())
    }
    fingerprint = {
        "schema": CHECKPOINT_FINGERPRINT_SCHEMA,
        "schema_version": CHECKPOINT_FINGERPRINT_VERSION,
        "package_version": str(PACKAGE_VERSION),
        "plasma_state_schema_version": str(PLASMA_STATE_SCHEMA_VERSION),
        "model_class": type(model).__name__,
        "state_names": [str(name) for name in model.state_names],
        "state_size": int(model.state_size),
        "base_state_size": int(getattr(model, "_base_state_size", mode_state_size(model))),
        "extension_slices": extensions,
        "params": _params_fingerprint(model),
        "waveform": _waveform_fingerprint(model.waveform),
        "target": _target_fingerprint(model.target),
        "rate_datasets": {
            "ar_rates": _dataset_fingerprint(getattr(model, "ar_rates", None)),
            "metal_rates": _dataset_fingerprint(getattr(model, "metal_rates", None)),
            "low_te_metal_rates": _dataset_fingerprint(getattr(model, "_low_te_metal_rates", None)),
        },
        "model_metadata": model_metadata,
        "solver_state_transform": _jsonable(transform_signature),
        "extra": _jsonable(dict(extra or {})),
    }
    return fingerprint


def mode_state_size(model: Any) -> int:
    # Fallback for models without _base_state_size; resolved Cu has 14 base states.
    return 14 if getattr(model, "_metal_level_model", "") == "resolved_cu" else 10


def fingerprint_digest(fingerprint: Mapping[str, Any]) -> str:
    return sha256_text(canonical_json(fingerprint))


def checkpoint_fingerprint_payload(
    model: Any,
    *,
    extra: Mapping[str, Any] | None = None,
) -> dict[str, Any]:
    fingerprint = build_model_fingerprint(model, extra=extra)
    return {
        "fingerprint": fingerprint,
        "fingerprint_sha256": fingerprint_digest(fingerprint),
    }


def verify_checkpoint_fingerprint(
    payload: Mapping[str, Any],
    model: Any,
    *,
    extra: Mapping[str, Any] | None = None,
) -> tuple[bool, str | None]:
    """Validate stored fingerprint structure, digest and exact model match."""
    stored = payload.get("fingerprint")
    stored_digest = payload.get("fingerprint_sha256")
    if not isinstance(stored, Mapping) or not isinstance(stored_digest, str):
        return False, "checkpoint has no model/config/data/version fingerprint (legacy or stale)"
    if stored.get("schema") != CHECKPOINT_FINGERPRINT_SCHEMA:
        return False, f"unexpected checkpoint fingerprint schema {stored.get('schema')!r}"
    if stored.get("schema_version") != CHECKPOINT_FINGERPRINT_VERSION:
        return False, f"unsupported checkpoint fingerprint version {stored.get('schema_version')!r}"
    if fingerprint_digest(stored) != stored_digest:
        return False, "checkpoint fingerprint digest mismatch (corrupted or edited)"
    current = build_model_fingerprint(model, extra=extra)
    if canonical_json(current) != canonical_json(stored):
        differing = []
        for key in sorted(set(current) | set(stored)):
            if canonical_json(current.get(key)) != canonical_json(stored.get(key)):
                differing.append(str(key))
        return False, (
            "checkpoint fingerprint does not match current model/waveform/config/data/version; "
            f"stale checkpoint refused (mismatch in: {', '.join(differing[:8])})"
        )
    return True, None
