"""Synthetic Al/Cu target closure parameters for Phase 2 DCMS benchmarking.

These are NOT evaluated material data.  Thresholds, yield references and
secondary-electron coefficients are physically motivated synthetic values used
to exercise the coupled Ar-metal global model and its electrical constraints.
Real target data must be ingested/overridden explicitly with provenance.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import importlib.resources
import json
import math
from pathlib import Path
from typing import Any, Mapping

import numpy as np

from pvdplasmatwin.data.credibility import resolve_source_class, validate_source_class
from pvdplasmatwin.state import canonical_species_id

BUNDLED_SYNTHETIC_TARGETS_MANIFEST = "ar_metal_synthetic_targets_v0.1.json"
TARGET_MANIFEST_VERSION = "0.1.0"


@dataclass(frozen=True)
class MetalTarget:
    element: str
    neutral_species_id: str
    ion_species_id: str
    ionization_process_id: str
    molar_mass_kg_mol: float
    sputter_threshold_eV: float
    sputter_reference_energy_eV: float
    sputter_yield_ref: float
    sputter_exponent: float
    gamma_see_threshold_eV: float
    gamma_see_reference_energy_eV: float
    gamma_see_ref: float
    gamma_see_max: float
    origin: str = "synthetic"
    notes: str = ""
    source_class: str = ""
    dataset_id: str | None = None
    license: Mapping[str, Any] = field(default_factory=dict)
    sources: tuple[Mapping[str, Any], ...] = ()

    def __post_init__(self) -> None:
        element = str(self.element).strip()
        if not element:
            raise ValueError("target element must not be empty")
        neutral = canonical_species_id(self.neutral_species_id)
        ion = canonical_species_id(self.ion_species_id)
        if neutral != element or ion != f"{element}+":
            raise ValueError(
                f"target species mismatch: element={element!r}, neutral={neutral!r}, ion={ion!r}"
            )
        process_id = str(self.ionization_process_id).strip()
        if not process_id:
            raise ValueError("ionization_process_id must not be empty")
        object.__setattr__(self, "element", element)
        object.__setattr__(self, "neutral_species_id", neutral)
        object.__setattr__(self, "ion_species_id", ion)
        object.__setattr__(self, "ionization_process_id", process_id)
        positive = (
            "molar_mass_kg_mol",
            "sputter_reference_energy_eV",
            "sputter_yield_ref",
            "sputter_exponent",
            "gamma_see_reference_energy_eV",
            "gamma_see_max",
        )
        for name in positive:
            value = float(getattr(self, name))
            if not math.isfinite(value) or value <= 0.0:
                raise ValueError(f"{name} must be finite and > 0")
            object.__setattr__(self, name, value)
        for name in ("sputter_threshold_eV", "gamma_see_threshold_eV", "gamma_see_ref"):
            value = float(getattr(self, name))
            if not math.isfinite(value) or value < 0.0:
                raise ValueError(f"{name} must be finite and >= 0")
            object.__setattr__(self, name, value)
        if self.sputter_threshold_eV >= self.sputter_reference_energy_eV:
            raise ValueError("sputter_threshold_eV must be < sputter_reference_energy_eV")
        if self.gamma_see_ref > self.gamma_see_max:
            raise ValueError("gamma_see_ref must be <= gamma_see_max")
        object.__setattr__(self, "origin", str(self.origin).strip() or "unspecified")
        object.__setattr__(self, "notes", str(self.notes))
        try:
            resolved_class = resolve_source_class(self.source_class, origin=self.origin)
        except ValueError as exc:
            raise ValueError(str(exc)) from exc
        object.__setattr__(self, "source_class", resolved_class)
        object.__setattr__(
            self,
            "dataset_id",
            None if self.dataset_id is None else str(self.dataset_id),
        )
        if not isinstance(self.license, Mapping):
            raise ValueError("license must be a mapping")
        object.__setattr__(self, "license", dict(self.license))
        if not isinstance(self.sources, (list, tuple)):
            raise ValueError("sources must be a sequence of mappings")
        object.__setattr__(self, "sources", tuple(dict(item) for item in self.sources))

    def sputter_yield(self, ion_impact_energy_eV: float) -> float:
        """Effective metal atoms sputtered per incident ion (piecewise power closure).

        Y = 0 below threshold; above threshold Y = Y_ref * ((E - E_th)/(E_ref - E_th))^p.
        Linear extrapolation above E_ref is a model closure, not a validated law.
        """
        energy = float(ion_impact_energy_eV)
        if not math.isfinite(energy) or energy < 0.0:
            raise ValueError("ion_impact_energy_eV must be finite and >= 0")
        if energy <= self.sputter_threshold_eV:
            return 0.0
        scaled = (energy - self.sputter_threshold_eV) / (
            self.sputter_reference_energy_eV - self.sputter_threshold_eV
        )
        return float(self.sputter_yield_ref * scaled**self.sputter_exponent)

    def secondary_electron_yield(self, ion_impact_energy_eV: float) -> float:
        """Effective secondary-electron yield gamma_see(E) clamped to [0, gamma_see_max]."""
        energy = float(ion_impact_energy_eV)
        if not math.isfinite(energy) or energy < 0.0:
            raise ValueError("ion_impact_energy_eV must be finite and >= 0")
        if energy <= self.gamma_see_threshold_eV:
            return 0.0
        if self.gamma_see_threshold_eV >= self.gamma_see_reference_energy_eV:
            if energy > self.gamma_see_threshold_eV:
                return float(min(self.gamma_see_ref, self.gamma_see_max))
            return 0.0
        scaled = (energy - self.gamma_see_threshold_eV) / (
            self.gamma_see_reference_energy_eV - self.gamma_see_threshold_eV
        )
        return float(np.clip(self.gamma_see_ref * scaled, 0.0, self.gamma_see_max))

    def to_dict(self) -> dict[str, Any]:
        return {
            "element": self.element,
            "neutral_species_id": self.neutral_species_id,
            "ion_species_id": self.ion_species_id,
            "ionization_process_id": self.ionization_process_id,
            "molar_mass_kg_mol": self.molar_mass_kg_mol,
            "sputter_threshold_eV": self.sputter_threshold_eV,
            "sputter_reference_energy_eV": self.sputter_reference_energy_eV,
            "sputter_yield_ref": self.sputter_yield_ref,
            "sputter_exponent": self.sputter_exponent,
            "gamma_see_threshold_eV": self.gamma_see_threshold_eV,
            "gamma_see_reference_energy_eV": self.gamma_see_reference_energy_eV,
            "gamma_see_ref": self.gamma_see_ref,
            "gamma_see_max": self.gamma_see_max,
            "origin": self.origin,
            "source_class": self.source_class,
            "dataset_id": self.dataset_id,
            "license": dict(self.license),
            "sources": [dict(item) for item in self.sources],
            "notes": self.notes,
        }


def bundled_targets_manifest_path() -> Path:
    resource = importlib.resources.files("pvdplasmatwin.data").joinpath(
        "manifests", BUNDLED_SYNTHETIC_TARGETS_MANIFEST
    )
    return Path(str(resource))


def load_target_manifest(
    manifest_path: str | Path,
    *,
    allow_restricted_local: bool = False,
) -> dict[str, MetalTarget]:
    """Load an explicit target-parameter manifest (bundled or user-provided).

    Non-redistributable target manifests require ``allow_restricted_local=True``
    and should live under ``data_local/``; raw restricted files never belong in
    the public repository.
    """
    path = Path(manifest_path).resolve()
    if not path.is_file():
        raise FileNotFoundError(f"target manifest not found: {path}")
    manifest = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(manifest, Mapping):
        raise ValueError("target manifest root must be a JSON object")
    version = str(manifest.get("manifest_version", ""))
    if version != TARGET_MANIFEST_VERSION:
        raise ValueError(
            f"unsupported target manifest_version {version!r}; expected {TARGET_MANIFEST_VERSION!r}"
        )
    origin = str(manifest.get("origin", "")).strip()
    if origin not in {"synthetic", "external", "published_fit"}:
        raise ValueError(f"target manifest origin must be synthetic/external/published_fit, got {origin!r}")
    redistributable = manifest.get("redistributable", origin == "synthetic")
    if not isinstance(redistributable, bool):
        raise ValueError("target manifest redistributable must be a boolean")
    if not redistributable and not allow_restricted_local:
        raise ValueError(
            "target manifest is marked non-redistributable; load it from data_local/ with "
            "allow_restricted_local=True and do not commit the raw data"
        )
    try:
        top_source_class = resolve_source_class(manifest.get("source_class"), origin=origin)
    except ValueError as exc:
        raise ValueError(str(exc)) from exc
    top_license = manifest.get("license", {})
    if not isinstance(top_license, Mapping):
        raise ValueError("target manifest license must be a JSON object")
    top_sources = manifest.get("sources", [])
    if not isinstance(top_sources, (list, tuple)):
        raise ValueError("target manifest sources must be a list")
    dataset_id = str(manifest.get("dataset_id", "")).strip() or None
    raw_targets: Mapping[str, Mapping[str, Any]] = manifest.get("targets", {})
    if not isinstance(raw_targets, Mapping) or not raw_targets:
        raise ValueError("target manifest contains no targets")
    targets: dict[str, MetalTarget] = {}
    for key, raw in raw_targets.items():
        if not isinstance(raw, Mapping):
            raise ValueError(f"target entry {key!r} must be a JSON object")
        payload = dict(raw)
        payload.setdefault("element", key)
        payload.setdefault("origin", origin)
        payload.setdefault("source_class", top_source_class)
        try:
            validate_source_class(str(payload["source_class"]))
        except ValueError as exc:
            raise ValueError(str(exc)) from exc
        payload.setdefault("dataset_id", dataset_id)
        payload.setdefault("license", dict(top_license))
        payload.setdefault("sources", [dict(item) for item in top_sources])
        targets[str(key)] = MetalTarget(**payload)
    return targets


def load_bundled_synthetic_targets() -> dict[str, MetalTarget]:
    """Load bundled Al/Cu synthetic target closure parameters."""
    path = bundled_targets_manifest_path()
    if not path.is_file():
        raise FileNotFoundError(f"bundled target manifest not found: {path}")
    manifest = json.loads(path.read_text(encoding="utf-8"))
    if manifest.get("origin") != "synthetic":
        raise ValueError("this loader only accepts the bundled synthetic target manifest")
    return load_target_manifest(path)


def get_bundled_synthetic_target(element: str) -> MetalTarget:
    targets = load_bundled_synthetic_targets()
    if element not in targets:
        raise KeyError(f"unknown bundled target {element!r}; available: {sorted(targets)}")
    return targets[element]
