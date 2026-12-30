"""Versioned PlasmaState v0.1 contract: validation and in-memory objects."""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Any, Mapping, Sequence

import numpy as np

from pvdplasmatwin.state.eedf import EEDF
from pvdplasmatwin.state.species import (
    ELECTRON_SPECIES_ID,
    canonical_species_id,
    get_species_spec,
)

SCHEMA_VERSION = "0.1.0"
VALID_MODES = ("A", "B", "C", "unspecified")


@dataclass(frozen=True)
class Zone:
    id: str
    volume_m3: float
    target_area_m2: float | None = None
    wall_loss_area_m2: float | None = None
    description: str = ""

    def __post_init__(self) -> None:
        zone_id = str(self.id).strip()
        if not zone_id:
            raise ValueError("zone id must not be empty")
        volume = float(self.volume_m3)
        if not math.isfinite(volume) or volume <= 0.0:
            raise ValueError(f"zone {zone_id!r}: volume_m3 must be finite and > 0")
        for name in ("target_area_m2", "wall_loss_area_m2"):
            value = getattr(self, name)
            if value is not None:
                value = float(value)
                if not math.isfinite(value) or value <= 0.0:
                    raise ValueError(f"zone {zone_id!r}: {name} must be finite and > 0 when set")
                object.__setattr__(self, name, value)
        object.__setattr__(self, "id", zone_id)
        object.__setattr__(self, "volume_m3", volume)
        object.__setattr__(self, "description", str(self.description))


def _validate_array(
    name: str,
    value: np.ndarray,
    n_times: int,
    n_zones: int,
    *,
    nonnegative: bool = False,
    positive: bool = False,
) -> np.ndarray:
    arr = np.asarray(value, dtype=float)
    if arr.shape != (n_times, n_zones):
        raise ValueError(f"{name} must have shape (n_times, n_zones)=({n_times}, {n_zones}); got {arr.shape}")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must contain only finite values")
    if nonnegative and np.any(arr < 0.0):
        raise ValueError(f"{name} must be non-negative")
    if positive and np.any(arr <= 0.0):
        raise ValueError(f"{name} must be strictly positive")
    return arr


def _as_2d(
    name: str,
    value,
    n_times: int,
    n_zones: int,
    *,
    nonnegative: bool = False,
    positive: bool = False,
) -> np.ndarray:
    """Normalise scalar / length-1-broadcastable input to shape (n_times, n_zones)."""
    arr = np.asarray(value, dtype=float)
    if arr.ndim == 0:
        arr = np.full((n_times, n_zones), float(arr), dtype=float)
    elif arr.ndim == 1:
        if n_times == 1 and arr.size == n_zones:
            arr = arr.reshape(1, n_zones)
        elif n_zones == 1 and arr.size == n_times:
            arr = arr.reshape(n_times, 1)
        else:
            raise ValueError(
                f"{name} 1-D input must be broadcastable to (n_times, n_zones)=({n_times}, {n_zones}); "
                "pass a 2-D array when both dimensions are > 1"
            )
    arr = _validate_array(name, arr, n_times, n_zones, nonnegative=nonnegative, positive=positive)
    return arr.copy()


def _normalize_mode(mode: str) -> str:
    text = str(mode).strip()
    if text.upper() in {"A", "B", "C"}:
        return text.upper()
    if text.lower() == "unspecified":
        return "unspecified"
    raise ValueError("mode must be one of 'A', 'B', 'C' or 'unspecified'")


@dataclass(frozen=True)
class PlasmaState:
    """A validated, self-describing plasma state (steady or time/zone resolved).

    Per-zone/per-time quantities have shape (n_times, n_zones).  A scalar is
    broadcast to that shape; a 1-D input is accepted only when one of the
    dimensions equals 1.  All dimensional quantities are in SI units except
    temperatures/energies explicitly in eV (electron_temperature_eV,
    mean_electron_energy_eV, EEDF energy) and gas temperature in K.
    """

    state_id: str
    mode: str
    time_s: np.ndarray
    zones: Sequence[Zone]
    species_densities_m3: Mapping[str, np.ndarray]
    electron_density_m3: np.ndarray
    electron_temperature_eV: np.ndarray
    gas_pressure_Pa: np.ndarray
    gas_temperature_K: np.ndarray
    mean_electron_energy_eV: np.ndarray | None = None
    eedf: EEDF | None = None
    voltage_V: np.ndarray | None = None
    current_A: np.ndarray | None = None
    absorbed_power_W: np.ndarray | None = None
    uncertainty: Mapping[str, np.ndarray] = field(default_factory=dict)
    applicability: Mapping[str, Any] = field(default_factory=dict)
    provenance: Mapping[str, Any] = field(default_factory=dict)
    schema_version: str = SCHEMA_VERSION

    def __post_init__(self) -> None:
        if str(self.schema_version) != SCHEMA_VERSION:
            raise ValueError(
                f"unsupported PlasmaState schema_version {self.schema_version!r}; "
                f"this package implements {SCHEMA_VERSION!r}"
            )
        state_id = str(self.state_id).strip()
        if not state_id:
            raise ValueError("state_id must not be empty")
        object.__setattr__(self, "state_id", state_id)
        object.__setattr__(self, "mode", _normalize_mode(self.mode))

        time = np.atleast_1d(np.asarray(self.time_s, dtype=float))
        if time.ndim != 1 or time.size == 0:
            raise ValueError("time_s must be a non-empty 1-D array")
        if not np.all(np.isfinite(time)):
            raise ValueError("time_s must be finite")
        if np.any(time < 0.0):
            raise ValueError("time_s must be non-negative")
        if time.size > 1 and np.any(np.diff(time) <= 0.0):
            raise ValueError("time_s must be strictly increasing for transient states")
        time = time.copy()
        zones_raw = list(self.zones) if self.zones is not None else []
        n_t, n_z = int(time.size), len(zones_raw)
        if n_z == 0:
            raise ValueError("at least one Zone is required")

        zones: list[Zone] = []
        for zone in zones_raw:
            if isinstance(zone, Zone):
                zone_obj = zone
            elif isinstance(zone, Mapping):
                zone_obj = Zone(**dict(zone))
            else:
                raise ValueError(f"zones entries must be Zone or mapping, got {type(zone).__name__}")
            zones.append(zone_obj)
        zone_ids = [zone.id for zone in zones]
        if len(set(zone_ids)) != len(zone_ids):
            raise ValueError(f"zone ids must be unique; got {zone_ids}")
        zones_tuple = tuple(zones)

        if not isinstance(self.species_densities_m3, Mapping) or len(self.species_densities_m3) == 0:
            raise ValueError("species_densities_m3 must be a non-empty mapping of canonical species id -> array")
        species_clean: dict[str, np.ndarray] = {}
        for raw_id, values in self.species_densities_m3.items():
            canonical = canonical_species_id(raw_id)
            if canonical == ELECTRON_SPECIES_ID:
                raise ValueError("do not put electrons in species_densities_m3; use electron_density_m3")
            if canonical in species_clean:
                raise ValueError(f"species {canonical!r} provided more than once (possibly via alias)")
            species_clean[canonical] = _as_2d(
                f"species_densities_m3[{canonical!r}]", values, n_t, n_z, nonnegative=True
            )

        electron_density = _as_2d("electron_density_m3", self.electron_density_m3, n_t, n_z, nonnegative=True)
        electron_temperature = _as_2d(
            "electron_temperature_eV", self.electron_temperature_eV, n_t, n_z, positive=True
        )
        gas_pressure = _as_2d("gas_pressure_Pa", self.gas_pressure_Pa, n_t, n_z, positive=True)
        gas_temperature = _as_2d("gas_temperature_K", self.gas_temperature_K, n_t, n_z, positive=True)

        def optional_2d(name: str, value, **kwargs):
            if value is None:
                return None
            return _as_2d(name, value, n_t, n_z, **kwargs)

        mean_energy = optional_2d(
            "mean_electron_energy_eV", self.mean_electron_energy_eV, nonnegative=True
        )
        voltage = optional_2d("voltage_V", self.voltage_V)
        current = optional_2d("current_A", self.current_A)
        absorbed = optional_2d("absorbed_power_W", self.absorbed_power_W, nonnegative=True)

        uncertainty_clean: dict[str, np.ndarray] = {}
        for name, values in dict(self.uncertainty).items():
            uncertainty_clean[str(name)] = _as_2d(
                f"uncertainty[{name!r}]", values, n_t, n_z, nonnegative=True
            )

        if self.eedf is not None and not isinstance(self.eedf, EEDF):
            raise ValueError("eedf must be an EEDF instance or None")

        object.__setattr__(self, "time_s", time)
        object.__setattr__(self, "zones", zones_tuple)
        object.__setattr__(self, "species_densities_m3", species_clean)
        object.__setattr__(self, "electron_density_m3", electron_density)
        object.__setattr__(self, "electron_temperature_eV", electron_temperature)
        object.__setattr__(self, "gas_pressure_Pa", gas_pressure)
        object.__setattr__(self, "gas_temperature_K", gas_temperature)
        object.__setattr__(self, "mean_electron_energy_eV", mean_energy)
        object.__setattr__(self, "voltage_V", voltage)
        object.__setattr__(self, "current_A", current)
        object.__setattr__(self, "absorbed_power_W", absorbed)
        object.__setattr__(self, "uncertainty", uncertainty_clean)
        object.__setattr__(self, "applicability", dict(self.applicability))
        object.__setattr__(self, "provenance", dict(self.provenance))

    @property
    def n_times(self) -> int:
        return int(self.time_s.size)

    @property
    def n_zones(self) -> int:
        return len(self.zones)

    @property
    def is_steady(self) -> bool:
        return self.n_times == 1

    @property
    def zone_ids(self) -> tuple[str, ...]:
        return tuple(zone.id for zone in self.zones)

    @property
    def species_ids(self) -> tuple[str, ...]:
        return tuple(self.species_densities_m3.keys())

    def validate(self) -> None:
        """Re-check invariants (e.g. before writing to disk)."""
        n_t, n_z = self.n_times, self.n_zones
        time = np.asarray(self.time_s, dtype=float)
        if time.shape != (n_t,) or np.any(time < 0.0) or np.any(~np.isfinite(time)):
            raise ValueError("invalid time_s")
        if n_t > 1 and np.any(np.diff(time) <= 0.0):
            raise ValueError("time_s must be strictly increasing")
        _validate_array("electron_density_m3", self.electron_density_m3, n_t, n_z, nonnegative=True)
        _validate_array("electron_temperature_eV", self.electron_temperature_eV, n_t, n_z, positive=True)
        _validate_array("gas_pressure_Pa", self.gas_pressure_Pa, n_t, n_z, positive=True)
        _validate_array("gas_temperature_K", self.gas_temperature_K, n_t, n_z, positive=True)
        for sid, arr in self.species_densities_m3.items():
            canonical = canonical_species_id(sid)
            if canonical != sid or canonical == ELECTRON_SPECIES_ID:
                raise ValueError(f"invalid stored species id {sid!r}")
            _validate_array(f"species_densities_m3[{sid!r}]", arr, n_t, n_z, nonnegative=True)
        for name, arr in self.uncertainty.items():
            _validate_array(f"uncertainty[{name!r}]", arr, n_t, n_z, nonnegative=True)
        if self.mean_electron_energy_eV is not None:
            _validate_array("mean_electron_energy_eV", self.mean_electron_energy_eV, n_t, n_z, nonnegative=True)
        if self.voltage_V is not None:
            _validate_array("voltage_V", self.voltage_V, n_t, n_z)
        if self.current_A is not None:
            _validate_array("current_A", self.current_A, n_t, n_z)
        if self.absorbed_power_W is not None:
            _validate_array("absorbed_power_W", self.absorbed_power_W, n_t, n_z, nonnegative=True)
        if self.eedf is not None:
            self.eedf.validate()

    def total_element_density_m3(self, element: str) -> np.ndarray:
        """Sum densities of all registered species of an element (e.g. 'Ar', 'Al', 'Cu')."""
        element_clean = str(element).strip()
        selected = [
            arr
            for sid, arr in self.species_densities_m3.items()
            if get_species_spec(sid).symbol == element_clean
        ]
        if not selected:
            raise ValueError(f"no species of element {element_clean!r} present in this state")
        total = np.zeros((self.n_times, self.n_zones), dtype=float)
        for arr in selected:
            total = total + arr
        return total

    def total_argon_density_m3(self) -> np.ndarray:
        """Total argon nuclei density n_Ar + n_Ar* + n_Ar+."""
        return self.total_element_density_m3("Ar")

    def summary(self) -> dict[str, Any]:
        def rng(arr: np.ndarray | None) -> list[float] | None:
            if arr is None:
                return None
            return [float(np.min(arr)), float(np.max(arr))]

        argon_range = None
        if any(get_species_spec(sid).symbol == "Ar" for sid in self.species_ids):
            argon_range = rng(self.total_argon_density_m3())
        return {
            "state_id": self.state_id,
            "schema_version": self.schema_version,
            "mode": self.mode,
            "n_times": self.n_times,
            "n_zones": self.n_zones,
            "zone_ids": list(self.zone_ids),
            "time_s_range": rng(self.time_s),
            "species_ids": list(self.species_ids),
            "electron_density_m3_range": rng(self.electron_density_m3),
            "electron_temperature_eV_range": rng(self.electron_temperature_eV),
            "gas_pressure_Pa_range": rng(self.gas_pressure_Pa),
            "gas_temperature_K_range": rng(self.gas_temperature_K),
            "total_argon_density_m3_range": argon_range,
            "has_eedf": self.eedf is not None,
            "eedf_source": self.eedf.source if self.eedf is not None else None,
            "uncertainty_keys": sorted(self.uncertainty.keys()),
            "applicability": dict(self.applicability),
        }
