"""Synthetic Al/Cu target closure parameters for Phase 2 DCMS benchmarking.

These are NOT evaluated material data.  Thresholds, yield references and
secondary-electron coefficients are physically motivated synthetic values used
to exercise the coupled Ar-metal global model and its electrical constraints.
Real target data must be ingested/overridden explicitly with provenance.
"""

from __future__ import annotations

from dataclasses import dataclass
import importlib.resources
import json
import math
from pathlib import Path
from typing import Any, Mapping

import numpy as np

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
            "notes": self.notes,
        }


def bundled_targets_manifest_path() -> Path:
    resource = importlib.resources.files("pvdplasmatwin.data").joinpath(
        "manifests", BUNDLED_SYNTHETIC_TARGETS_MANIFEST
    )
    return Path(str(resource))


def load_bundled_synthetic_targets() -> dict[str, MetalTarget]:
    """Load bundled Al/Cu synthetic target closure parameters."""
    path = bundled_targets_manifest_path()
    if not path.is_file():
        raise FileNotFoundError(f"bundled target manifest not found: {path}")
    manifest = json.loads(path.read_text(encoding="utf-8"))
    version = str(manifest.get("manifest_version", ""))
    if version != TARGET_MANIFEST_VERSION:
        raise ValueError(
            f"unsupported target manifest_version {version!r}; expected {TARGET_MANIFEST_VERSION!r}"
        )
    if manifest.get("origin") != "synthetic":
        raise ValueError("this loader only accepts the bundled synthetic target manifest")
    targets: dict[str, MetalTarget] = {}
    raw_targets: Mapping[str, Mapping[str, Any]] = manifest.get("targets", {})
    if not raw_targets:
        raise ValueError("target manifest contains no targets")
    for key, raw in raw_targets.items():
        payload = dict(raw)
        payload.setdefault("element", key)
        payload.setdefault("origin", "synthetic")
        targets[str(key)] = MetalTarget(**payload)
    return targets


def get_bundled_synthetic_target(element: str) -> MetalTarget:
    targets = load_bundled_synthetic_targets()
    if element not in targets:
        raise KeyError(f"unknown bundled target {element!r}; available: {sorted(targets)}")
    return targets[element]
