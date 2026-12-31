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
    sputter_model: str = "threshold_power"
    sputter_fit_a: float | None = None
    sputter_fit_b: float | None = None
    sputter_fit_min_energy_eV: float = 20.0
    sputter_fit_max_energy_eV: float = 5000.0
    self_sputter_fit_a: float | None = None
    self_sputter_fit_b: float | None = None
    self_sputter_ion: str | None = None
    see_fit_note: str = ""
    excitation_process_id: str | None = None
    see_model: str = "linear"
    see_table_energy_eV: tuple[float, ...] = ()
    see_table_yield: tuple[float, ...] = ()
    see_projectile_species: str = "Ar+"
    self_see_yield_ratio: float | None = None
    self_see_note: str = ""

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
        model = str(self.sputter_model).strip()
        if model not in {"threshold_power", "power_law_fit"}:
            raise ValueError("sputter_model must be 'threshold_power' or 'power_law_fit'")
        object.__setattr__(self, "sputter_model", model)
        if model == "power_law_fit":
            if self.sputter_fit_a is None or self.sputter_fit_b is None:
                raise ValueError("power_law_fit requires sputter_fit_a and sputter_fit_b")
            fit_a = float(self.sputter_fit_a)
            fit_b = float(self.sputter_fit_b)
            if not math.isfinite(fit_a) or fit_a <= 0.0 or not math.isfinite(fit_b) or fit_b <= 0.0:
                raise ValueError("sputter_fit_a and sputter_fit_b must be finite and > 0")
            object.__setattr__(self, "sputter_fit_a", fit_a)
            object.__setattr__(self, "sputter_fit_b", fit_b)
        else:
            object.__setattr__(self, "sputter_fit_a", None if self.sputter_fit_a is None else float(self.sputter_fit_a))
            object.__setattr__(self, "sputter_fit_b", None if self.sputter_fit_b is None else float(self.sputter_fit_b))
        for name in ("sputter_fit_min_energy_eV", "sputter_fit_max_energy_eV"):
            value = float(getattr(self, name))
            if not math.isfinite(value) or value <= 0.0:
                raise ValueError(f"{name} must be finite and > 0")
            object.__setattr__(self, name, value)
        if self.sputter_fit_max_energy_eV <= self.sputter_fit_min_energy_eV:
            raise ValueError("sputter_fit_max_energy_eV must exceed sputter_fit_min_energy_eV")
        for name in ("self_sputter_fit_a", "self_sputter_fit_b"):
            value = getattr(self, name)
            if value is None:
                continue
            value_f = float(value)
            if not math.isfinite(value_f) or value_f <= 0.0:
                raise ValueError(f"{name} must be finite and > 0 when set")
            object.__setattr__(self, name, value_f)
        if (self.self_sputter_fit_a is None) != (self.self_sputter_fit_b is None):
            raise ValueError("self_sputter_fit_a and self_sputter_fit_b must be provided together")
        object.__setattr__(self, "self_sputter_ion", None if self.self_sputter_ion is None else str(self.self_sputter_ion))
        object.__setattr__(self, "see_fit_note", str(self.see_fit_note))
        if self.excitation_process_id is not None:
            excitation_id = str(self.excitation_process_id).strip()
            if not excitation_id:
                raise ValueError("excitation_process_id must be None or a non-empty string")
            object.__setattr__(self, "excitation_process_id", excitation_id)
        see_model = str(self.see_model).strip()
        if see_model not in {"linear", "table"}:
            raise ValueError("see_model must be 'linear' or 'table'")
        object.__setattr__(self, "see_model", see_model)
        table_e = tuple(float(v) for v in self.see_table_energy_eV)
        table_y = tuple(float(v) for v in self.see_table_yield)
        if see_model == "table":
            if len(table_e) < 2 or len(table_e) != len(table_y):
                raise ValueError("see_model='table' requires equal-length see_table_energy_eV/see_table_yield with >=2 points")
            if any((not math.isfinite(v) or v < 0.0) for v in table_e) or any(
                b <= a for a, b in zip(table_e, table_e[1:])
            ):
                raise ValueError("see_table_energy_eV must be finite, non-negative and strictly increasing")
            if any((not math.isfinite(v) or v < 0.0 or v > float(self.gamma_see_max)) for v in table_y):
                raise ValueError("see_table_yield must be finite and lie in [0, gamma_see_max]")
        elif table_e or table_y:
            raise ValueError("see_table_* fields require see_model='table'")
        object.__setattr__(self, "see_table_energy_eV", table_e)
        object.__setattr__(self, "see_table_yield", table_y)
        see_projectile = canonical_species_id(str(self.see_projectile_species))
        object.__setattr__(self, "see_projectile_species", see_projectile)
        if self.self_see_yield_ratio is not None:
            ratio = float(self.self_see_yield_ratio)
            if not math.isfinite(ratio) or ratio < 0.0:
                raise ValueError("self_see_yield_ratio must be finite and >= 0 when set")
            object.__setattr__(self, "self_see_yield_ratio", ratio)
        if not isinstance(self.self_see_note, str):
            raise ValueError("self_see_note must be a string")

    def sputter_yield(self, ion_impact_energy_eV: float) -> float:
        """Effective metal atoms sputtered per incident ion.

        threshold_power: Y = 0 below threshold; above threshold
        Y = Y_ref * ((E - E_th)/(E_ref - E_th))^p (synthetic/model closure).
        power_law_fit: literature fit Y = a * E^b for E >= threshold
        (e.g. Anders 2010 TRIM fits via Gudmundsson 2020 Table 1); zero below threshold.
        """
        energy = float(ion_impact_energy_eV)
        if not math.isfinite(energy) or energy < 0.0:
            raise ValueError("ion_impact_energy_eV must be finite and >= 0")
        if energy <= self.sputter_threshold_eV:
            return 0.0
        if self.sputter_model == "power_law_fit":
            assert self.sputter_fit_a is not None and self.sputter_fit_b is not None
            fit_at_ref = self.sputter_fit_a * self.sputter_reference_energy_eV ** self.sputter_fit_b
            scale = self.sputter_yield_ref / fit_at_ref if fit_at_ref > 0.0 else 1.0
            return float(scale * self.sputter_fit_a * energy ** self.sputter_fit_b)
        scaled = (energy - self.sputter_threshold_eV) / (
            self.sputter_reference_energy_eV - self.sputter_threshold_eV
        )
        return float(self.sputter_yield_ref * scaled**self.sputter_exponent)

    def self_sputter_yield(self, ion_impact_energy_eV: float) -> float | None:
        """Optional literature self-sputter yield (e.g. Al+-Al / Cu+-Cu fit)."""
        if self.self_sputter_fit_a is None or self.self_sputter_fit_b is None:
            return None
        energy = float(ion_impact_energy_eV)
        if not math.isfinite(energy) or energy < 0.0:
            raise ValueError("ion_impact_energy_eV must be finite and >= 0")
        if energy <= self.sputter_threshold_eV:
            return 0.0
        return float(self.self_sputter_fit_a * energy ** self.self_sputter_fit_b)

    def self_sputter_yield_ratio(self, ion_impact_energy_eV: float) -> float | None:
        """Ratio of self-sputter fit to Ar+ sputter fit at the same energy."""
        self_yield = self.self_sputter_yield(ion_impact_energy_eV)
        if self_yield is None:
            return None
        base = self.sputter_yield(ion_impact_energy_eV)
        if base <= 0.0:
            return None
        return float(self_yield / base)

    def _base_secondary_electron_yield(self, energy: float) -> float:
        if self.see_model == "table":
            # Anchor-point table: linear interpolation inside the reported range;
            # outside it, clamp to the nearest reported endpoint (documented
            # limited-domain approximation, not extrapolation to new data).
            value = float(
                np.interp(energy, np.asarray(self.see_table_energy_eV), np.asarray(self.see_table_yield), left=self.see_table_yield[0], right=self.see_table_yield[-1])
            )
            return float(np.clip(value, 0.0, self.gamma_see_max))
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

    def secondary_electron_yield(
        self, ion_impact_energy_eV: float, projectile_species: str | None = None
    ) -> float:
        """Effective secondary-electron yield for Ar+ (base) or the target self-ion.

        ``see_model``/``see_table_*`` are anchored to ``see_projectile_species``
        (Ar+ for the available experiments).  A separate self-ion yield is only
        used when ``self_see_yield_ratio`` is explicitly provided; otherwise the
        model returns the Ar+ value and exposes the equal-yield assumption via
        ``effective_secondary_electron_yield`` metadata.
        """
        energy = float(ion_impact_energy_eV)
        if not math.isfinite(energy) or energy < 0.0:
            raise ValueError("ion_impact_energy_eV must be finite and >= 0")
        base = self._base_secondary_electron_yield(energy)
        if projectile_species is None:
            return base
        projectile = canonical_species_id(str(projectile_species))
        if projectile == self.see_projectile_species:
            return base
        if projectile == self.ion_species_id:
            return float(np.clip(base * (1.0 if self.self_see_yield_ratio is None else self.self_see_yield_ratio), 0.0, self.gamma_see_max))
        raise ValueError(
            f"no SEE yield parameterization for projectile {projectile!r} on target {self.element!r} "
            f"(measured/anchored projectile: {self.see_projectile_species!r})"
        )

    def effective_secondary_electron_yield(
        self, ion_impact_energy_eV: float, metal_ion_fraction: float = 0.0
    ) -> tuple[float, dict[str, Any]]:
        """Composition-weighted SEE yield and explicit assumption metadata."""
        f_m = float(metal_ion_fraction)
        if not math.isfinite(f_m) or not 0.0 <= f_m <= 1.0:
            raise ValueError("metal_ion_fraction must lie in [0, 1]")
        gamma_ar = self.secondary_electron_yield(ion_impact_energy_eV, "Ar+")
        gamma_self = self.secondary_electron_yield(ion_impact_energy_eV, self.ion_species_id)
        gamma = (1.0 - f_m) * gamma_ar + f_m * gamma_self
        assumption = (
            "explicit_self_ion_see_ratio"
            if self.self_see_yield_ratio is not None
            else "self_ion_see_assumed_equal_to_Ar_plus_unverified"
        )
        return float(gamma), {
            "argon_ion_yield": float(gamma_ar),
            "self_ion_yield": float(gamma_self),
            "metal_ion_fraction": f_m,
            "self_ion_see_assumption": assumption,
            "see_projectile_species": self.see_projectile_species,
            "self_see_note": self.self_see_note,
        }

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
            "sputter_model": self.sputter_model,
            "sputter_fit_a": self.sputter_fit_a,
            "sputter_fit_b": self.sputter_fit_b,
            "sputter_fit_min_energy_eV": self.sputter_fit_min_energy_eV,
            "sputter_fit_max_energy_eV": self.sputter_fit_max_energy_eV,
            "self_sputter_fit_a": self.self_sputter_fit_a,
            "self_sputter_fit_b": self.self_sputter_fit_b,
            "self_sputter_ion": self.self_sputter_ion,
            "see_fit_note": self.see_fit_note,
            "excitation_process_id": self.excitation_process_id,
            "see_model": self.see_model,
            "see_table_energy_eV": list(self.see_table_energy_eV),
            "see_table_yield": list(self.see_table_yield),
            "see_projectile_species": self.see_projectile_species,
            "self_see_yield_ratio": self.self_see_yield_ratio,
            "self_see_note": self.self_see_note,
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
        raw_origin = str(payload.get("origin", origin)).strip()
        if raw_origin != origin:
            raise ValueError(
                f"target entry {key!r} origin {raw_origin!r} is inconsistent with manifest origin {origin!r}"
            )
        payload["origin"] = origin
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


BUNDLED_LITERATURE_TARGETS_MANIFEST = "ar_al_cu_literature_targets_v0.1.json"


def bundled_literature_targets_manifest_path() -> Path:
    resource = importlib.resources.files("pvdplasmatwin.data").joinpath(
        "manifests", BUNDLED_LITERATURE_TARGETS_MANIFEST
    )
    return Path(str(resource))


def load_bundled_literature_targets() -> dict[str, MetalTarget]:
    """Load literature fit target closure parameters (Anders 2010 via Gudmundsson 2020)."""
    path = bundled_literature_targets_manifest_path()
    return load_target_manifest(path)
