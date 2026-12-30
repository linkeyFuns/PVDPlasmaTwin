"""JSON manifest + NPZ serialization for PlasmaState v0.1."""

from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
from typing import Any, Mapping

import numpy as np

from pvdplasmatwin.state.eedf import EEDF
from pvdplasmatwin.state.plasma_state import SCHEMA_VERSION, PlasmaState, Zone

STATE_KIND = "PlasmaState"
DEFAULT_MANIFEST_NAME = "plasma_state.json"


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def to_jsonable(value: Any) -> Any:
    if value is None or isinstance(value, (str, bool, int)):
        return value
    if isinstance(value, float):
        return value if np.isfinite(value) else None
    if isinstance(value, np.floating):
        number = float(value)
        return number if np.isfinite(number) else None
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.bool_):
        return bool(value)
    if isinstance(value, np.ndarray):
        return [to_jsonable(item) for item in value.tolist()]
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, Mapping):
        return {str(key): to_jsonable(item) for key, item in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [to_jsonable(item) for item in value]
    if hasattr(value, "item"):
        try:
            return to_jsonable(value.item())
        except Exception:  # noqa: BLE001
            pass
    return str(value)


def _manifest_path(path: str | Path) -> Path:
    manifest = Path(path)
    if manifest.exists() and manifest.is_dir():
        manifest = manifest / DEFAULT_MANIFEST_NAME
    elif manifest.suffix == "":
        manifest = manifest.with_suffix(".json")
    if manifest.suffix.lower() != ".json":
        raise ValueError(f"PlasmaState manifest path must end with .json (or be a directory): {manifest}")
    return manifest


def save_plasma_state(state: PlasmaState, path: str | Path) -> Path:
    """Write a PlasmaState as ``<stem>.json`` manifest plus ``<stem>.npz`` arrays."""
    state.validate()
    manifest_path = _manifest_path(path)
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    arrays_path = manifest_path.with_suffix(".npz")

    arrays: dict[str, np.ndarray] = {"time_s": np.asarray(state.time_s, dtype=float)}
    fields: dict[str, dict[str, Any]] = {
        "time_s": {"npz_key": "time_s", "shape": list(arrays["time_s"].shape), "unit": "s"}
    }

    def add_field(name: str, arr: np.ndarray, unit: str) -> None:
        key = name
        arrays[key] = np.asarray(arr, dtype=float)
        fields[name] = {"npz_key": key, "shape": list(arrays[key].shape), "unit": unit}

    add_field("electron_density_m3", state.electron_density_m3, "m^-3")
    add_field("electron_temperature_eV", state.electron_temperature_eV, "eV")
    add_field("gas_pressure_Pa", state.gas_pressure_Pa, "Pa")
    add_field("gas_temperature_K", state.gas_temperature_K, "K")
    optional_units = {
        "mean_electron_energy_eV": "eV",
        "voltage_V": "V",
        "current_A": "A",
        "absorbed_power_W": "W",
    }
    for name, unit in optional_units.items():
        arr = getattr(state, name)
        if arr is not None:
            add_field(name, arr, unit)

    species_meta: list[dict[str, Any]] = []
    for sid, arr in state.species_densities_m3.items():
        key = f"species/{sid}"
        arrays[key] = np.asarray(arr, dtype=float)
        species_meta.append({"id": sid, "npz_key": key, "shape": list(arrays[key].shape), "unit": "m^-3"})

    uncertainty_meta: list[dict[str, Any]] = []
    for name, arr in state.uncertainty.items():
        key = f"uncertainty/{name}"
        arrays[key] = np.asarray(arr, dtype=float)
        uncertainty_meta.append({"name": name, "npz_key": key, "shape": list(arrays[key].shape)})

    eedf_meta: dict[str, Any] | None = None
    if state.eedf is not None:
        arrays["eedf/energy_eV"] = np.asarray(state.eedf.energy_eV, dtype=float)
        arrays["eedf/probability_per_eV"] = np.asarray(state.eedf.probability_per_eV, dtype=float)
        eedf_meta = {
            "npz_key_energy_eV": "eedf/energy_eV",
            "npz_key_probability_per_eV": "eedf/probability_per_eV",
            "n_points": int(state.eedf.energy_eV.size),
            "source": state.eedf.source,
            "description": state.eedf.description,
            "normalization": "integral probability_per_eV d(energy_eV) = 1",
        }

    manifest: dict[str, Any] = {
        "kind": STATE_KIND,
        "schema_version": SCHEMA_VERSION,
        "written_utc": _utc_now(),
        "state_id": state.state_id,
        "mode": state.mode,
        "arrays_file": arrays_path.name,
        "zones": [
            {
                "id": zone.id,
                "volume_m3": zone.volume_m3,
                "target_area_m2": zone.target_area_m2,
                "wall_loss_area_m2": zone.wall_loss_area_m2,
                "description": zone.description,
            }
            for zone in state.zones
        ],
        "fields": fields,
        "species": species_meta,
        "uncertainty": uncertainty_meta,
        "eedf": eedf_meta,
        "applicability": to_jsonable(state.applicability),
        "provenance": to_jsonable(state.provenance),
    }
    np.savez_compressed(arrays_path, **arrays)
    manifest_path.write_text(
        json.dumps(to_jsonable(manifest), ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    return manifest_path


def load_plasma_state(path: str | Path) -> PlasmaState:
    """Load and validate a PlasmaState from its JSON manifest."""
    manifest_path = _manifest_path(path)
    if not manifest_path.exists():
        raise FileNotFoundError(f"PlasmaState manifest not found: {manifest_path}")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("kind") != STATE_KIND:
        raise ValueError(f"not a PlasmaState manifest: kind={manifest.get('kind')!r}")
    if manifest.get("schema_version") != SCHEMA_VERSION:
        raise ValueError(
            f"unsupported PlasmaState schema_version {manifest.get('schema_version')!r}; "
            f"this package reads {SCHEMA_VERSION!r}"
        )
    arrays_path = manifest_path.parent / str(manifest["arrays_file"])
    if not arrays_path.exists():
        raise FileNotFoundError(f"PlasmaState arrays file not found: {arrays_path}")

    def get_array(key: str, shape: list[int] | None = None) -> np.ndarray:
        if key not in npz.files:
            raise ValueError(f"missing array key {key!r} in {arrays_path.name}")
        arr = np.asarray(npz[key], dtype=float)
        if shape is not None and list(arr.shape) != list(shape):
            raise ValueError(f"array {key!r} shape {arr.shape} does not match manifest shape {shape}")
        return arr

    with np.load(arrays_path, allow_pickle=False) as npz:
        time_s = get_array(manifest["fields"]["time_s"]["npz_key"], manifest["fields"]["time_s"]["shape"])
        fields = manifest["fields"]
        electron_density = get_array(
            fields["electron_density_m3"]["npz_key"], fields["electron_density_m3"]["shape"]
        )
        electron_temperature = get_array(
            fields["electron_temperature_eV"]["npz_key"], fields["electron_temperature_eV"]["shape"]
        )
        gas_pressure = get_array(fields["gas_pressure_Pa"]["npz_key"], fields["gas_pressure_Pa"]["shape"])
        gas_temperature = get_array(
            fields["gas_temperature_K"]["npz_key"], fields["gas_temperature_K"]["shape"]
        )
        optional: dict[str, np.ndarray | None] = {}
        for name in ("mean_electron_energy_eV", "voltage_V", "current_A", "absorbed_power_W"):
            optional[name] = get_array(fields[name]["npz_key"], fields[name]["shape"]) if name in fields else None
        species = {
            entry["id"]: get_array(entry["npz_key"], entry["shape"]) for entry in manifest.get("species", [])
        }
        uncertainty = {
            entry["name"]: get_array(entry["npz_key"], entry["shape"])
            for entry in manifest.get("uncertainty", [])
        }
        eedf_meta = manifest.get("eedf")
        eedf: EEDF | None = None
        if eedf_meta is not None:
            eedf = EEDF(
                energy_eV=get_array(eedf_meta["npz_key_energy_eV"]),
                probability_per_eV=get_array(eedf_meta["npz_key_probability_per_eV"]),
                source=str(eedf_meta.get("source", "unspecified")),
                description=str(eedf_meta.get("description", "")),
            )

    zones = tuple(Zone(**zone) for zone in manifest.get("zones", []))
    return PlasmaState(
        state_id=str(manifest["state_id"]),
        mode=str(manifest["mode"]),
        time_s=time_s,
        zones=zones,
        species_densities_m3=species,
        electron_density_m3=electron_density,
        electron_temperature_eV=electron_temperature,
        gas_pressure_Pa=gas_pressure,
        gas_temperature_K=gas_temperature,
        mean_electron_energy_eV=optional["mean_electron_energy_eV"],
        eedf=eedf,
        voltage_V=optional["voltage_V"],
        current_A=optional["current_A"],
        absorbed_power_W=optional["absorbed_power_W"],
        uncertainty=uncertainty,
        applicability=manifest.get("applicability", {}),
        provenance=manifest.get("provenance", {}),
        schema_version=str(manifest["schema_version"]),
    )
