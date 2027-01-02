"""Standardized device/condition configuration files and reproducible case runner (Phase 6 W6.3)."""

from __future__ import annotations

from dataclasses import asdict, dataclass, fields, replace
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
from typing import Any, Mapping

import numpy as np
import pandas as pd

from pvdplasmatwin import __version__
from pvdplasmatwin.capabilities import capability_reference
from pvdplasmatwin.data import (
    get_bundled_synthetic_target,
    load_bundled_synthetic_dataset,
    load_bundled_synthetic_metal_dataset,
    load_rate_dataset,
    load_target_manifest,
)
from pvdplasmatwin.data.credibility import (
    assemble_model_credibility,
    rate_dataset_credential,
    surface_credential,
    target_credential,
)
from pvdplasmatwin.discharge import (
    ArGlobalModel,
    ArGlobalParameters,
    ArMetalGlobalModel,
    ArMetalParameters,
    HipimsIrmModel,
    IrmParameters,
    absorbed_power_from_electrical,
    build_mode_b_model,
    build_trapezoidal_pulse_waveform,
    run_metal_voltage_scan,
    run_steady_scan,
    simulate_metal_transient,
    simulate_transient,
    solve_periodic_hipims,
    solve_steady,
    solve_steady_metal,
)
from pvdplasmatwin.discharge.waveform_io import WaveformImportSpec, import_waveform_csv
from pvdplasmatwin.export import (
    hipims_periodic_to_plasma_state,
    metal_steady_to_plasma_state,
    metal_transient_to_plasma_state,
    steady_to_plasma_state,
    transient_to_plasma_state,
)
from pvdplasmatwin.state import save_plasma_state
from pvdplasmatwin.state.io import to_jsonable
from pvdplasmatwin.surface import (
    CASE_INFO,
    compute_steady_branch,
    find_steady_states,
    get_case,
    solve_coupled_plasma_surface,
)

DEVICE_CONFIG_VERSION = "0.1.0"
CONDITION_CONFIG_VERSION = "0.1.0"
SUPPORTED_MODELS = (
    "pure_ar_global",
    "ar_metal_dcms",
    "hipims_irm_periodic",
    "berg_branch",
    "berg_coupled",
)
SUPPORTED_TASKS = ("steady", "transient", "scan", "periodic", "branch", "coupled")
MODEL_CAPABILITY_IDS = {
    "pure_ar_global": "pure_ar_0d_global_model",
    "ar_metal_dcms": "ar_metal_0d_global_model",
    "hipims_irm_periodic": "ar_metal_hipims_irm_0d_two_zone",
    "berg_branch": "berg_reactive_sputtering_surface",
    "berg_coupled": "plasma_surface_two_way_coupling",
}


class ConfigError(ValueError):
    """Invalid device/condition configuration or unsupported workflow."""


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def _sha256(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _write_json_lf(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(json.dumps(to_jsonable(payload), ensure_ascii=False, indent=2) + "\n")


@dataclass(frozen=True)
class DeviceConfig:
    config_id: str = "standard_device"
    description: str = ""
    volume_m3: float = 0.01
    effective_wall_loss_area_m2: float = 0.05
    target_area_m2: float = 0.005
    gas_temperature_K: float = 300.0
    pressure_Pa: float = 0.5
    gas_exchange_frequency_per_s: float = 50.0
    metal_loss_frequency_per_s: float = 200.0
    edge_to_center_ratio: float = 0.5
    target_edge_to_center_ratio: float = 0.92
    wall_kinetic_energy_factor: float = 2.0
    wall_sheath_energy_eV: float = 0.0
    plasma_potential_V: float = 0.0
    volume_ir_m3: float = 0.001
    volume_bulk_m3: float = 0.009
    effective_wall_loss_area_ir_m2: float = 0.0
    effective_wall_loss_area_bulk_m2: float | None = None
    ir_bulk_exchange_frequency_per_s: float = 1000.0
    electron_energy_exchange_frequency_per_s: float = 5000.0
    rarefaction_coupling: float = 10.0
    see_heating_efficiency: float = 0.7
    other_heating_efficiency: float = 0.1
    other_heating_ir_fraction: float = 0.5
    power_deposition_model: str = "simplified"
    fast_secondary_recapture_fraction: float = 0.0
    fast_secondary_bulk_fraction: float = 0.0
    current_closure: str = "imposed"
    metal_level_model: str = "lumped"
    include_theoretical_metal_elastic: bool = False
    low_te_collision_model: str = "published_only"
    low_te_extension_floor_eV: float = 0.01
    control_mode: str = "auto"
    circuit_model: str = "ideal_waveform"
    series_resistance_ohm: float = 0.0
    self_sputter_yield_ratio: float = 1.2
    notes: str = ""

    def __post_init__(self) -> None:
        config_id = str(self.config_id).strip()
        if not config_id:
            raise ConfigError("device config_id must not be empty")
        object.__setattr__(self, "config_id", config_id)
        positive = (
            "volume_m3",
            "effective_wall_loss_area_m2",
            "target_area_m2",
            "gas_temperature_K",
            "pressure_Pa",
            "volume_ir_m3",
            "volume_bulk_m3",
            "ir_bulk_exchange_frequency_per_s",
            "electron_energy_exchange_frequency_per_s",
            "self_sputter_yield_ratio",
        )
        for name in positive:
            value = float(getattr(self, name))
            if not math.isfinite(value) or value <= 0.0:
                raise ConfigError(f"{name} must be finite and > 0")
            object.__setattr__(self, name, value)
        nonnegative = (
            "gas_exchange_frequency_per_s",
            "metal_loss_frequency_per_s",
            "wall_kinetic_energy_factor",
            "wall_sheath_energy_eV",
            "plasma_potential_V",
            "effective_wall_loss_area_ir_m2",
            "rarefaction_coupling",
            "see_heating_efficiency",
            "other_heating_efficiency",
            "other_heating_ir_fraction",
            "fast_secondary_recapture_fraction",
            "fast_secondary_bulk_fraction",
        )
        for name in nonnegative:
            value = float(getattr(self, name))
            if not math.isfinite(value) or value < 0.0:
                raise ConfigError(f"{name} must be finite and >= 0")
            object.__setattr__(self, name, value)
        for name in ("edge_to_center_ratio", "target_edge_to_center_ratio"):
            value = float(getattr(self, name))
            if not math.isfinite(value) or not 0.0 < value <= 1.0:
                raise ConfigError(f"{name} must lie in (0, 1]")
            object.__setattr__(self, name, value)
        for name in (
            "see_heating_efficiency",
            "other_heating_efficiency",
            "other_heating_ir_fraction",
            "fast_secondary_recapture_fraction",
            "fast_secondary_bulk_fraction",
        ):
            if float(getattr(self, name)) > 1.0:
                raise ConfigError(f"{name} must lie in [0, 1]")
        deposition_model = str(self.power_deposition_model).strip()
        if deposition_model not in ("simplified", "two_channel"):
            raise ConfigError("power_deposition_model must be 'simplified' or 'two_channel'")
        if deposition_model == "simplified" and (
            float(self.fast_secondary_recapture_fraction) != 0.0
            or float(self.fast_secondary_bulk_fraction) != 0.0
        ):
            raise ConfigError(
                "fast_secondary_recapture_fraction/fast_secondary_bulk_fraction require "
                "power_deposition_model='two_channel'"
            )
        object.__setattr__(self, "power_deposition_model", deposition_model)
        closure = str(self.current_closure).strip()
        if closure not in ("imposed", "bohm_limited", "predicted"):
            raise ConfigError("current_closure must be 'imposed', 'bohm_limited' or 'predicted'")
        object.__setattr__(self, "current_closure", closure)
        level_model = str(self.metal_level_model).strip()
        if level_model not in ("lumped", "resolved_cu"):
            raise ConfigError("metal_level_model must be 'lumped' or 'resolved_cu'")
        object.__setattr__(self, "metal_level_model", level_model)
        object.__setattr__(self, "include_theoretical_metal_elastic", bool(self.include_theoretical_metal_elastic))
        low_te_model = str(self.low_te_collision_model).strip()
        if low_te_model not in ("published_only", "cross_section_extension"):
            raise ConfigError("low_te_collision_model must be 'published_only' or 'cross_section_extension'")
        object.__setattr__(self, "low_te_collision_model", low_te_model)
        low_te_floor = float(self.low_te_extension_floor_eV)
        if not math.isfinite(low_te_floor) or not 0.0 < low_te_floor < 1.0:
            raise ConfigError("low_te_extension_floor_eV must lie in (0, 1)")
        object.__setattr__(self, "low_te_extension_floor_eV", low_te_floor)
        if low_te_model == "cross_section_extension" and level_model != "resolved_cu":
            raise ConfigError("low_te_collision_model='cross_section_extension' requires metal_level_model='resolved_cu'")
        control = str(self.control_mode).strip()
        if control not in ("auto", "current", "voltage"):
            raise ConfigError("control_mode must be 'auto', 'current' or 'voltage'")
        if control == "voltage" and closure != "predicted":
            raise ConfigError("control_mode='voltage' requires current_closure='predicted'")
        if control == "current" and closure == "predicted":
            raise ConfigError("control_mode='current' cannot be combined with current_closure='predicted'")
        object.__setattr__(self, "control_mode", control)
        circuit = str(self.circuit_model).strip()
        if circuit not in ("ideal_waveform", "series_resistance"):
            raise ConfigError("circuit_model must be 'ideal_waveform' or 'series_resistance'")
        if circuit == "series_resistance":
            if closure != "predicted":
                raise ConfigError("circuit_model='series_resistance' requires current_closure='predicted'")
            if control == "current":
                raise ConfigError("circuit_model='series_resistance' cannot use control_mode='current'")
        object.__setattr__(self, "circuit_model", circuit)
        resistance = float(self.series_resistance_ohm)
        if not math.isfinite(resistance) or resistance < 0.0:
            raise ConfigError("series_resistance_ohm must be finite and >= 0")
        if circuit == "series_resistance" and resistance <= 0.0:
            raise ConfigError("series_resistance_ohm must be > 0 for circuit_model='series_resistance'")
        object.__setattr__(self, "series_resistance_ohm", resistance)
        if self.effective_wall_loss_area_bulk_m2 is not None:
            value = float(self.effective_wall_loss_area_bulk_m2)
            if not math.isfinite(value) or value <= 0.0:
                raise ConfigError("effective_wall_loss_area_bulk_m2 must be finite and > 0 when set")
            object.__setattr__(self, "effective_wall_loss_area_bulk_m2", value)
        object.__setattr__(self, "description", str(self.description))
        object.__setattr__(self, "notes", str(self.notes))

    @property
    def bulk_wall_area_m2(self) -> float:
        return (
            float(self.effective_wall_loss_area_bulk_m2)
            if self.effective_wall_loss_area_bulk_m2 is not None
            else float(self.effective_wall_loss_area_m2)
        )

    def to_dict(self) -> dict[str, Any]:
        return {"device_config_version": DEVICE_CONFIG_VERSION, **asdict(self)}

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "DeviceConfig":
        payload = dict(data)
        version = str(payload.pop("device_config_version", DEVICE_CONFIG_VERSION))
        if version != DEVICE_CONFIG_VERSION:
            raise ConfigError(
                f"unsupported device_config_version {version!r}; expected {DEVICE_CONFIG_VERSION!r}"
            )
        valid = {field.name for field in fields(cls)}
        unknown = set(payload) - valid
        if unknown:
            raise ConfigError(f"unknown device config field(s): {sorted(unknown)}")
        try:
            return cls(**payload)
        except (TypeError, ValueError) as exc:
            if isinstance(exc, ConfigError):
                raise
            raise ConfigError(f"invalid device config: {exc}") from exc


@dataclass(frozen=True)
class ConditionConfig:
    condition_id: str
    model: str
    device_config: str
    task: str = "steady"
    description: str = ""
    data: Mapping[str, Any] = None  # type: ignore[assignment]
    parameters: Mapping[str, Any] = None  # type: ignore[assignment]
    export: Mapping[str, Any] = None  # type: ignore[assignment]
    surface_case: str = "al_n2_synthetic"
    notes: str = ""

    def __post_init__(self) -> None:
        condition_id = str(self.condition_id).strip()
        if not condition_id:
            raise ConfigError("condition_id must not be empty")
        object.__setattr__(self, "condition_id", condition_id)
        model = str(self.model).strip()
        if model not in SUPPORTED_MODELS:
            raise ConfigError(f"model must be one of {SUPPORTED_MODELS}, got {model!r}")
        object.__setattr__(self, "model", model)
        task = str(self.task).strip()
        if task not in SUPPORTED_TASKS:
            raise ConfigError(f"task must be one of {SUPPORTED_TASKS}, got {task!r}")
        allowed_tasks = {
            "pure_ar_global": {"steady", "transient", "scan"},
            "ar_metal_dcms": {"steady", "transient", "scan"},
            "hipims_irm_periodic": {"periodic"},
            "berg_branch": {"branch"},
            "berg_coupled": {"coupled"},
        }
        if task not in allowed_tasks[model]:
            raise ConfigError(
                f"task {task!r} is not supported for model {model!r}; allowed: {sorted(allowed_tasks[model])}"
            )
        object.__setattr__(self, "task", task)
        device_ref = str(self.device_config).strip()
        if not device_ref:
            raise ConfigError("device_config path must not be empty")
        object.__setattr__(self, "device_config", device_ref)
        for name in ("data", "parameters", "export"):
            value = getattr(self, name)
            if value is None:
                value = {}
            if not isinstance(value, Mapping):
                raise ConfigError(f"{name} must be a JSON object")
            object.__setattr__(self, name, dict(value))
        object.__setattr__(self, "surface_case", str(self.surface_case).strip() or "al_n2_synthetic")
        object.__setattr__(self, "description", str(self.description))
        object.__setattr__(self, "notes", str(self.notes))

    def to_dict(self) -> dict[str, Any]:
        return {
            "condition_config_version": CONDITION_CONFIG_VERSION,
            "condition_id": self.condition_id,
            "description": self.description,
            "model": self.model,
            "task": self.task,
            "device_config": self.device_config,
            "surface_case": self.surface_case,
            "data": dict(self.data),
            "parameters": dict(self.parameters),
            "export": dict(self.export),
            "notes": self.notes,
        }

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "ConditionConfig":
        payload = dict(data)
        version = str(payload.pop("condition_config_version", CONDITION_CONFIG_VERSION))
        if version != CONDITION_CONFIG_VERSION:
            raise ConfigError(
                f"unsupported condition_config_version {version!r}; expected {CONDITION_CONFIG_VERSION!r}"
            )
        valid = {field.name for field in fields(cls)}
        unknown = set(payload) - valid
        if unknown:
            raise ConfigError(f"unknown condition config field(s): {sorted(unknown)}")
        try:
            return cls(**payload)
        except (TypeError, ValueError) as exc:
            if isinstance(exc, ConfigError):
                raise
            raise ConfigError(f"invalid condition config: {exc}") from exc


def save_device_config(config: DeviceConfig, path: str | Path) -> Path:
    target_path = Path(path)
    if target_path.suffix.lower() != ".json":
        raise ConfigError("device config path must end with .json")
    _write_json_lf(target_path, config.to_dict())
    return target_path


def load_device_config(path: str | Path) -> DeviceConfig:
    source = Path(path)
    if not source.is_file():
        raise FileNotFoundError(f"device config not found: {source}")
    try:
        payload = json.loads(source.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise ConfigError(f"invalid JSON in device config {source}: {exc}") from exc
    if not isinstance(payload, Mapping):
        raise ConfigError("device config root must be a JSON object")
    return DeviceConfig.from_dict(payload)


def save_condition_config(config: ConditionConfig, path: str | Path) -> Path:
    target_path = Path(path)
    if target_path.suffix.lower() != ".json":
        raise ConfigError("condition config path must end with .json")
    _write_json_lf(target_path, config.to_dict())
    return target_path


def load_condition_config(path: str | Path) -> ConditionConfig:
    source = Path(path)
    if not source.is_file():
        raise FileNotFoundError(f"condition config not found: {source}")
    try:
        payload = json.loads(source.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise ConfigError(f"invalid JSON in condition config {source}: {exc}") from exc
    if not isinstance(payload, Mapping):
        raise ConfigError("condition config root must be a JSON object")
    return ConditionConfig.from_dict(payload)


def _resolve_ref(value: Any, base_dir: Path) -> str | Path | None:
    if value is None or str(value).strip() == "":
        return None
    candidate = Path(str(value))
    if not candidate.is_absolute():
        candidate = (base_dir / candidate).resolve()
    return candidate


def _portable_ref(path: Any, base_dir: Path) -> str:
    try:
        relative = os.path.relpath(str(path), str(base_dir))
    except ValueError:
        return Path(str(path)).name
    return Path(relative).as_posix()


def _load_condition_assets(
    config: ConditionConfig,
    base_dir: Path,
) -> dict[str, Any]:
    data_cfg = dict(config.data)
    allow_restricted = bool(data_cfg.get("allow_restricted_local", False))
    ar_ref = _resolve_ref(data_cfg.get("ar_rate_manifest"), base_dir)
    metal_ref = _resolve_ref(data_cfg.get("metal_rate_manifest"), base_dir)
    target_ref = _resolve_ref(data_cfg.get("target_manifest"), base_dir)
    ar_rates = (
        load_rate_dataset(ar_ref, allow_restricted_local=allow_restricted)
        if ar_ref is not None
        else load_bundled_synthetic_dataset()
    )
    metal_rates = None
    target = None
    target_element = str(data_cfg.get("target_element", "Al")).strip()
    if config.model in {"ar_metal_dcms", "hipims_irm_periodic", "berg_coupled"}:
        metal_rates = (
            load_rate_dataset(metal_ref, allow_restricted_local=allow_restricted)
            if metal_ref is not None
            else load_bundled_synthetic_metal_dataset()
        )
        if target_ref is not None:
            targets = load_target_manifest(target_ref, allow_restricted_local=allow_restricted)
            if target_element not in targets:
                raise ConfigError(
                    f"target_manifest {Path(str(target_ref)).name} lacks target {target_element!r}; "
                    f"available: {sorted(targets)}"
                )
            target = targets[target_element]
        else:
            try:
                target = get_bundled_synthetic_target(target_element)
            except KeyError as exc:
                raise ConfigError(f"unknown bundled target {target_element!r}") from exc
    components = [rate_dataset_credential(ar_rates)]
    if metal_rates is not None:
        components.append(rate_dataset_credential(metal_rates))
    if target is not None:
        components.append(target_credential(target))
    surface_component = None
    if config.model in {"berg_branch", "berg_coupled"}:
        info = CASE_INFO.get(config.surface_case)
        if info is None:
            raise ConfigError(f"unknown surface_case {config.surface_case!r}; available: {sorted(CASE_INFO)}")
        surface_component = surface_credential(
            get_case(config.surface_case),
            case_info={**info, "case_id": config.surface_case},
        )
        components.append(surface_component)
    credibility = assemble_model_credibility(
        ar_rates=ar_rates,
        metal_rates=metal_rates,
        target=target,
        surface_component=surface_component,
        closure_parameters={"model": config.model, "task": config.task},
        model_id=MODEL_CAPABILITY_IDS[config.model],
    )
    return {
        "ar_rates": ar_rates,
        "metal_rates": metal_rates,
        "target": target,
        "target_element": target_element,
        "components": components,
        "surface_component": surface_component,
        "credibility": credibility,
        "selection": {
            "ar_rate_manifest": None if ar_ref is None else _portable_ref(ar_ref, base_dir),
            "metal_rate_manifest": None if metal_ref is None else _portable_ref(metal_ref, base_dir),
            "target_manifest": None if target_ref is None else _portable_ref(target_ref, base_dir),
            "target_element": target_element,
            "allow_restricted_local": allow_restricted,
            "ar_dataset_id": ar_rates.dataset_id,
            "metal_dataset_id": None if metal_rates is None else metal_rates.dataset_id,
            "target_dataset_id": None if target is None else target.dataset_id,
        },
    }


def _device_ar_parameters(device: DeviceConfig, parameters: Mapping[str, Any]) -> ArGlobalParameters:
    mode = str(parameters.get("mode", "A")).upper()
    if mode == "B":
        if parameters.get("voltage_V") is None or parameters.get("current_A") is None:
            raise ConfigError("pure_ar_global mode B requires parameters.voltage_V and parameters.current_A")
        absorbed = absorbed_power_from_electrical(
            float(parameters["voltage_V"]),
            float(parameters["current_A"]),
            float(parameters.get("efficiency", 1.0)),
        )
    elif mode == "A":
        if parameters.get("power_W") is None:
            raise ConfigError("pure_ar_global mode A requires parameters.power_W")
        absorbed = float(parameters["power_W"])
    else:
        raise ConfigError("pure_ar_global mode must be A or B")
    include_pool = bool(parameters.get("include_excited_pool", False))
    try:
        return ArGlobalParameters(
            volume_m3=device.volume_m3,
            effective_wall_loss_area_m2=device.effective_wall_loss_area_m2,
            absorbed_power_W=absorbed,
            gas_pressure_Pa=device.pressure_Pa,
            gas_temperature_K=device.gas_temperature_K,
            gas_exchange_frequency_per_s=device.gas_exchange_frequency_per_s,
            edge_to_center_ratio=device.edge_to_center_ratio,
            wall_kinetic_energy_factor=device.wall_kinetic_energy_factor,
            wall_sheath_energy_eV=device.wall_sheath_energy_eV,
            include_excited_pool=include_pool,
            star_quench_frequency_per_s=float(parameters.get("star_quench_frequency_per_s", 1.0e6))
            if include_pool
            else 0.0,
            stepwise_ionization_process_id=parameters.get("stepwise_ionization_process_id")
            if include_pool
            else None,
            elastic_process_id=str(parameters.get("elastic_process_id", "ar_elastic_momentum_transfer")),
            ionization_process_id=str(parameters.get("ionization_process_id", "ar_ionization")),
            excitation_process_id=str(parameters.get("excitation_process_id", "ar_excitation_lumped")),
        )
    except (TypeError, ValueError) as exc:
        raise ConfigError(f"invalid pure Ar parameters: {exc}") from exc


def _device_irm_parameters(device: DeviceConfig, parameters: Mapping[str, Any]) -> IrmParameters:
    extension_kwargs: dict[str, Any] = {
        "couple_neutral_gas_dynamic": bool(parameters.get("couple_neutral_gas_dynamic", False)),
        "couple_ar_star_penning": bool(parameters.get("couple_ar_star_penning", False)),
        "couple_two_group_electrons": bool(parameters.get("couple_two_group_electrons", False)),
    }
    extension_float_keys = (
        "neutral_gas_refill_frequency_per_s",
        "neutral_gas_pressure_exchange_volume_flow_m3_s",
        "neutral_gas_sputter_wind_thermalization_efficiency",
        "neutral_gas_sputter_wind_speed_m_s",
        "neutral_gas_wall_energy_loss_frequency_per_s",
        "ar_star_initial_density_m3",
        "ar_star_quenching_frequency_per_s",
        "ar_star_wall_loss_frequency_per_s",
        "ar_star_stepwise_rate_m3_s",
        "ar_star_penning_rate_m3_s",
        "ar_star_excitation_energy_eV",
        "two_group_hot_fraction",
        "two_group_input_hot_fraction",
        "two_group_intergroup_exchange_frequency_per_s",
        "two_group_cold_ionization_rate_m3_s",
        "two_group_hot_ionization_rate_m3_s",
        "two_group_cold_excitation_rate_m3_s",
        "two_group_hot_excitation_rate_m3_s",
    )
    for key in extension_float_keys:
        if key in parameters:
            extension_kwargs[key] = float(parameters[key])
    try:
        return IrmParameters(
            volume_ir_m3=device.volume_ir_m3,
            volume_bulk_m3=device.volume_bulk_m3,
            target_area_m2=device.target_area_m2,
            effective_wall_loss_area_bulk_m2=device.bulk_wall_area_m2,
            effective_wall_loss_area_ir_m2=device.effective_wall_loss_area_ir_m2,
            gas_pressure_Pa=device.pressure_Pa,
            gas_temperature_K=device.gas_temperature_K,
            gas_exchange_frequency_per_s=device.gas_exchange_frequency_per_s,
            metal_loss_frequency_per_s=device.metal_loss_frequency_per_s,
            ir_bulk_exchange_frequency_per_s=device.ir_bulk_exchange_frequency_per_s,
            electron_energy_exchange_frequency_per_s=device.electron_energy_exchange_frequency_per_s,
            rarefaction_coupling=device.rarefaction_coupling,
            see_heating_efficiency=device.see_heating_efficiency,
            other_heating_efficiency=device.other_heating_efficiency,
            other_heating_ir_fraction=device.other_heating_ir_fraction,
            power_deposition_model=device.power_deposition_model,
            fast_secondary_recapture_fraction=device.fast_secondary_recapture_fraction,
            fast_secondary_bulk_fraction=device.fast_secondary_bulk_fraction,
            current_closure=device.current_closure,
            metal_level_model=device.metal_level_model,
            include_theoretical_metal_elastic=device.include_theoretical_metal_elastic,
            low_te_collision_model=device.low_te_collision_model,
            low_te_extension_floor_eV=device.low_te_extension_floor_eV,
            control_mode=device.control_mode,
            circuit_model=device.circuit_model,
            series_resistance_ohm=device.series_resistance_ohm,
            self_sputter_yield_ratio=device.self_sputter_yield_ratio,
            plasma_potential_V=device.plasma_potential_V,
            edge_to_center_ratio=device.edge_to_center_ratio,
            target_edge_to_center_ratio=device.target_edge_to_center_ratio,
            wall_kinetic_energy_factor=device.wall_kinetic_energy_factor,
            wall_sheath_energy_eV=device.wall_sheath_energy_eV,
            elastic_process_id=str(parameters.get("elastic_process_id", "ar_elastic_momentum_transfer")),
            ionization_process_id=str(parameters.get("ionization_process_id", "ar_ionization")),
            excitation_process_id=str(parameters.get("excitation_process_id", "ar_excitation_lumped")),
            **extension_kwargs,
        )
    except (TypeError, ValueError) as exc:
        raise ConfigError(f"invalid IRM parameters: {exc}") from exc


def _build_waveform(parameters: Mapping[str, Any], base_dir: Path) -> tuple[Any, dict[str, Any]]:
    waveform_cfg = parameters.get("waveform", {"kind": "trapezoidal"})
    if not isinstance(waveform_cfg, Mapping):
        raise ConfigError("parameters.waveform must be a mapping")
    kind = str(waveform_cfg.get("kind", "trapezoidal"))
    if kind == "trapezoidal":
        allowed = {
            "period_s",
            "on_voltage_V",
            "on_current_A",
            "pulse_duration_s",
            "rise_s",
            "fall_s",
            "pulse_start_s",
            "current_delay_s",
            "n_uniform",
        }
        unknown = set(waveform_cfg) - allowed - {"kind"}
        if unknown:
            raise ConfigError(f"unknown trapezoidal waveform field(s): {sorted(unknown)}")
        kwargs = {key: float(value) for key, value in waveform_cfg.items() if key != "kind" and key != "n_uniform"}
        if "n_uniform" in waveform_cfg:
            kwargs["n_uniform"] = int(waveform_cfg["n_uniform"])
        try:
            waveform = build_trapezoidal_pulse_waveform(**kwargs)
        except (TypeError, ValueError) as exc:
            raise ConfigError(f"invalid trapezoidal waveform config: {exc}") from exc
        return waveform, {
            "kind": "trapezoidal",
            "source_class": "synthetic",
            "parameters": {key: value for key, value in waveform_cfg.items() if key != "kind"},
        }
    if kind == "csv":
        csv_ref = _resolve_ref(waveform_cfg.get("path"), base_dir)
        if csv_ref is None:
            raise ConfigError("parameters.waveform.kind='csv' requires waveform.path")
        import_cfg = waveform_cfg.get("import", {})
        if not isinstance(import_cfg, Mapping):
            raise ConfigError("parameters.waveform.import must be a mapping")
        inner_source_class = import_cfg.get("source_class")
        outer_source_class = waveform_cfg.get("source_class")
        if (
            inner_source_class is not None
            and outer_source_class is not None
            and str(inner_source_class).strip() != str(outer_source_class).strip()
        ):
            raise ConfigError(
                "conflicting waveform source_class declarations: parameters.waveform.source_class="
                f"{outer_source_class!r} vs parameters.waveform.import.source_class={inner_source_class!r}"
            )
        explicit_source_class = inner_source_class if inner_source_class is not None else outer_source_class
        resolved_source_class = str(
            explicit_source_class
            if explicit_source_class is not None
            else ("synthetic" if waveform_cfg.get("synthetic_example") else "unclassified_external")
        )
        try:
            import_payload = dict(import_cfg)
            import_payload["source_class"] = resolved_source_class
            spec = WaveformImportSpec.from_dict(import_payload)
            result = import_waveform_csv(csv_ref, spec)
        except (TypeError, ValueError, FileNotFoundError) as exc:
            raise ConfigError(f"invalid CSV waveform import: {exc}") from exc
        metadata = {
            "kind": "csv",
            "source_class": resolved_source_class,
            "source_file": Path(str(csv_ref)).name,
            "source_sha256": result.source_sha256,
            "import_metadata": result.metadata,
        }
        return result.waveform, metadata
    raise ConfigError(f"unsupported waveform kind {kind!r}; expected trapezoidal or csv")


def run_condition_config(
    config_path: str | Path,
    *,
    output_dir: str | Path | None = None,
    state_out: str | Path | None = None,
    run_record_out: str | Path | None = None,
    extra_csv_out: str | Path | None = None,
) -> dict[str, Any]:
    """Run a standardized condition config end-to-end with reproducible provenance."""
    config_file = Path(config_path).resolve()
    base_dir = config_file.parent
    condition = load_condition_config(config_file)
    device_ref = _resolve_ref(condition.device_config, base_dir)
    assert device_ref is not None
    device_file = Path(str(device_ref))
    device = load_device_config(device_file)
    assets = _load_condition_assets(condition, base_dir)
    params = dict(condition.parameters)
    capability = capability_reference(MODEL_CAPABILITY_IDS[condition.model])

    out_dir = Path(output_dir).resolve() if output_dir is not None else None
    if out_dir is not None:
        out_dir.mkdir(parents=True, exist_ok=True)
    state_path = Path(state_out).resolve() if state_out is not None else None
    if state_path is None and out_dir is not None:
        state_path = out_dir / "plasma_state.json"
    record_path = Path(run_record_out).resolve() if run_record_out is not None else None
    if record_path is None and out_dir is not None:
        record_path = out_dir / "run_record.json"
    csv_path = Path(extra_csv_out).resolve() if extra_csv_out is not None else None
    if csv_path is None and out_dir is not None:
        csv_path = out_dir / "extra_table.csv"

    state = None
    extra_table: pd.DataFrame | None = None
    solver_summary: dict[str, Any] = {}
    waveform_info: dict[str, Any] | None = None
    model_meta: dict[str, Any] = {}

    if condition.model == "pure_ar_global":
        ar_rates = assets["ar_rates"]
        ar_params = _device_ar_parameters(device, params)
        model = ArGlobalModel(ar_rates, ar_params)
        export_kwargs: dict[str, Any] = {"mode": str(params.get("mode", "A")).upper()}
        if export_kwargs["mode"] == "B":
            export_kwargs.update(
                {
                    "voltage_V": float(params["voltage_V"]),
                    "current_A": float(params["current_A"]),
                    "power_coupling_efficiency": float(params.get("efficiency", 1.0)),
                }
            )
        if condition.task == "steady":
            steady = solve_steady(model, te_guesses=params.get("te_guesses"))
            state = steady_to_plasma_state(
                model,
                steady,
                state_id=params.get("state_id"),
                provenance_extra={"condition_config": condition.to_dict(), "device_config": device.to_dict()},
                **export_kwargs,
            )
            solver_summary = steady.to_row()
        elif condition.task == "transient":
            initial = solve_steady(model, te_guesses=params.get("te_guesses"))
            step_power = params.get("step_to_power_W")
            run_model = model
            run_kwargs = dict(export_kwargs)
            if step_power is not None:
                if export_kwargs["mode"] == "B":
                    raise ConfigError("power step is only supported for mode A")
                run_model = ArGlobalModel(ar_rates, replace(ar_params, absorbed_power_W=float(step_power)))
                run_kwargs = {"mode": "A"}
            times = np.linspace(0.0, float(params.get("duration_s", 0.5)), int(params.get("n_times", 21)))
            transient = simulate_transient(
                run_model,
                initial.state,
                times,
                method=str(params.get("method", "Radau")),
                rtol=float(params.get("rtol", 1.0e-7)),
                track_conservation=bool(params.get("track_conservation", True)),
            )
            state = transient_to_plasma_state(
                run_model,
                transient,
                state_id=params.get("state_id"),
                provenance_extra={"condition_config": condition.to_dict(), "device_config": device.to_dict()},
                **run_kwargs,
            )
            solver_summary = {
                "success": bool(transient.success),
                "nfev": int(transient.nfev),
                "final_electron_temperature_eV": float(transient.final_electron_temperature_eV),
                "max_particle_closure_relative": (
                    None
                    if transient.particle_closure_relative is None
                    else float(np.max(transient.particle_closure_relative))
                ),
                "max_energy_closure_relative": (
                    None
                    if transient.energy_closure_relative is None
                    else float(np.max(transient.energy_closure_relative))
                ),
            }
        elif condition.task == "scan":
            scan_parameter = str(params.get("scan_parameter", "absorbed_power_W"))
            values = params.get("scan_values")
            if not isinstance(values, list) or not values:
                raise ConfigError("pure_ar_global scan requires parameters.scan_values list")
            if export_kwargs["mode"] == "B" and scan_parameter == "absorbed_power_W":
                raise ConfigError("mode B fixes absorbed power; choose another scan_parameter")
            extra_table = run_steady_scan(ar_rates, ar_params, scan_parameter, [float(v) for v in values])
            solver_summary = {
                "n_rows": int(len(extra_table)),
                "all_success": bool(extra_table["success"].all()),
                "scan_parameter": scan_parameter,
            }
        model_meta = {
            "model": "pure_ar_0d_global_model",
            "dataset_id": ar_rates.dataset_id,
            "dataset_origin": ar_rates.origin,
            "dataset_source_class": ar_rates.source_class,
        }

    elif condition.model == "ar_metal_dcms":
        ar_rates = assets["ar_rates"]
        metal_rates = assets["metal_rates"]
        target = assets["target"]
        common = {
            "volume_m3": device.volume_m3,
            "effective_wall_loss_area_m2": device.effective_wall_loss_area_m2,
            "target_area_m2": device.target_area_m2,
            "gas_pressure_Pa": device.pressure_Pa,
            "gas_temperature_K": device.gas_temperature_K,
            "gas_exchange_frequency_per_s": device.gas_exchange_frequency_per_s,
            "metal_loss_frequency_per_s": device.metal_loss_frequency_per_s,
            "edge_to_center_ratio": device.edge_to_center_ratio,
            "target_edge_to_center_ratio": device.target_edge_to_center_ratio,
            "wall_kinetic_energy_factor": device.wall_kinetic_energy_factor,
            "wall_sheath_energy_eV": device.wall_sheath_energy_eV,
        }
        mode = str(params.get("mode", "B")).upper()
        operating_point = None
        if mode == "B":
            model, _, operating_point = build_mode_b_model(
                ar_rates,
                metal_rates,
                target,
                voltage_V=float(params.get("voltage_V", -350.0)),
                current_A=float(params.get("current_A", 2.0)),
                power_coupling_efficiency=float(params.get("efficiency", 0.7)),
                plasma_potential_V=device.plasma_potential_V,
                **common,
            )
            export_kwargs = {
                "mode": "B",
                "voltage_V": float(params.get("voltage_V", -350.0)),
                "current_A": float(params.get("current_A", 2.0)),
                "power_coupling_efficiency": float(params.get("efficiency", 0.7)),
            }
        elif mode == "A":
            if params.get("power_W") is None or params.get("target_ion_flux_m2_s") is None or params.get("ion_impact_energy_eV") is None:
                raise ConfigError("ar_metal_dcms mode A requires power_W, target_ion_flux_m2_s, ion_impact_energy_eV")
            model = ArMetalGlobalModel(
                ar_rates,
                metal_rates,
                target,
                ArMetalParameters(
                    absorbed_power_W=float(params["power_W"]),
                    target_ion_flux_m2_s=float(params["target_ion_flux_m2_s"]),
                    ion_impact_energy_eV=float(params["ion_impact_energy_eV"]),
                    **common,
                ),
            )
            export_kwargs = {"mode": "A"}
        else:
            raise ConfigError("ar_metal_dcms mode must be A or B")
        if condition.task == "steady":
            steady = solve_steady_metal(model, te_guesses=params.get("te_guesses"))
            state = metal_steady_to_plasma_state(
                model,
                steady,
                state_id=params.get("state_id"),
                provenance_extra={
                    "condition_config": condition.to_dict(),
                    "device_config": device.to_dict(),
                    "electrical_operating_point": operating_point,
                },
                **export_kwargs,
            )
            solver_summary = steady.to_row()
            solver_summary["operating_point"] = operating_point
        elif condition.task == "transient":
            initial = solve_steady_metal(model, te_guesses=params.get("te_guesses"))
            times = np.linspace(0.0, float(params.get("duration_s", 5.0e-3)), int(params.get("n_times", 11)))
            transient = simulate_metal_transient(
                model,
                initial.state,
                times,
                method=str(params.get("method", "BDF")),
                rtol=float(params.get("rtol", 1.0e-7)),
                track_conservation=bool(params.get("track_conservation", True)),
            )
            state = metal_transient_to_plasma_state(
                model,
                transient,
                state_id=params.get("state_id"),
                provenance_extra={
                    "condition_config": condition.to_dict(),
                    "device_config": device.to_dict(),
                    "electrical_operating_point": operating_point,
                },
                **export_kwargs,
            )
            solver_summary = {
                "success": bool(transient.success),
                "nfev": int(transient.nfev),
                "final_electron_temperature_eV": float(transient.final_electron_temperature_eV),
                "max_energy_closure_relative": (
                    None
                    if transient.energy_closure_relative is None
                    else float(np.max(transient.energy_closure_relative))
                ),
            }
        elif condition.task == "scan":
            if mode != "B":
                raise ConfigError("ar_metal_dcms scan supports mode B voltage scans only")
            voltages = params.get("voltages_V")
            if not isinstance(voltages, list) or not voltages:
                raise ConfigError("ar_metal_dcms scan requires parameters.voltages_V list")
            extra_table = run_metal_voltage_scan(
                ar_rates,
                metal_rates,
                target,
                [float(v) for v in voltages],
                current_A=float(params.get("current_A", 2.0)),
                target_area_m2=device.target_area_m2,
                volume_m3=device.volume_m3,
                effective_wall_loss_area_m2=device.effective_wall_loss_area_m2,
                gas_pressure_Pa=device.pressure_Pa,
                gas_temperature_K=device.gas_temperature_K,
                gas_exchange_frequency_per_s=device.gas_exchange_frequency_per_s,
                metal_loss_frequency_per_s=device.metal_loss_frequency_per_s,
                power_coupling_efficiency=float(params.get("efficiency", 0.7)),
                plasma_potential_V=device.plasma_potential_V,
                edge_to_center_ratio=device.edge_to_center_ratio,
                target_edge_to_center_ratio=device.target_edge_to_center_ratio,
                wall_kinetic_energy_factor=device.wall_kinetic_energy_factor,
                wall_sheath_energy_eV=device.wall_sheath_energy_eV,
            )
            solver_summary = {
                "n_rows": int(len(extra_table)),
                "all_success": bool(extra_table["success"].all()),
                "voltage_range_V": [min(float(v) for v in voltages), max(float(v) for v in voltages)],
            }
        model_meta = {
            "model": "ar_metal_0d_global_model",
            "target": target.to_dict(),
            "operating_point": operating_point,
        }

    elif condition.model == "hipims_irm_periodic":
        ar_rates = assets["ar_rates"]
        metal_rates = assets["metal_rates"]
        target = assets["target"]
        irm_params = _device_irm_parameters(device, params)
        waveform, waveform_info = _build_waveform(params, base_dir)
        model = HipimsIrmModel(ar_rates, metal_rates, target, irm_params, waveform)
        solution = solve_periodic_hipims(
            model,
            periodic_tolerance=float(params.get("periodic_tolerance", 1.0e-4)),
            closure_tolerance=float(params.get("closure_tolerance", 1.0e-5)),
            max_periods=int(params.get("max_periods", 40)),
            rtol=float(params.get("rtol", 1.0e-6)),
            final_rtol=float(params.get("final_rtol", 1.0e-7)),
            outputs_per_period=int(params.get("outputs_per_period", 201)),
            method=str(params.get("method", "BDF")),
        )
        extra_table = solution.period_summaries
        state = hipims_periodic_to_plasma_state(
            model,
            solution,
            mode="B",
            state_id=params.get("state_id"),
            provenance_extra={
                "condition_config": condition.to_dict(),
                "device_config": device.to_dict(),
                "waveform_import": waveform_info,
            },
        )
        solver_summary = {
            "converged": bool(solution.converged),
            "n_periods": int(solution.n_periods),
            "period_s": float(solution.period_s),
            "period_metrics": solution.period_metrics,
            "summary": solution.summary,
        }
        model_meta = {
            "model": "ar_metal_hipims_irm_0d_two_zone",
            "target": target.to_dict(),
            "waveform": waveform_info,
        }

    elif condition.model == "berg_branch":
        gas_params = get_case(condition.surface_case)
        branch = compute_steady_branch(gas_params)
        extra_table = pd.DataFrame(
            {
                "p_Pa": branch.p_Pa,
                "q_sccm": branch.q_sccm,
                "theta_target": branch.theta_target,
                "theta_collector": branch.theta_collector,
                "relative_deposition_flux": branch.relative_deposition_flux,
                "max_real_eigenvalue": branch.max_real_eigenvalue,
                "stable": branch.stable,
            }
        )
        flow = params.get("flow_sccm")
        roots = [root.to_row() for root in find_steady_states(gas_params, float(flow))] if flow is not None else []
        solver_summary = {
            "case": condition.surface_case,
            "metrics": branch.metrics,
            "folds": branch.folds,
            "roots": roots,
        }
        model_meta = {
            "model": "berg_reactive_sputtering_surface",
            "surface_case": condition.surface_case,
            "case_info": CASE_INFO.get(condition.surface_case, {}),
            "parameters": gas_params.to_dict(),
        }

    elif condition.model == "berg_coupled":
        ar_rates = assets["ar_rates"]
        metal_rates = assets["metal_rates"]
        target = assets["target"]
        gas_params = get_case(condition.surface_case)
        if not math.isclose(device.target_area_m2, gas_params.target_area_m2, rel_tol=1.0e-9, abs_tol=1.0e-12):
            gas_params = gas_params.with_updates(target_area_m2=device.target_area_m2)
        discharge_config = {
            "voltage_V": float(params.get("voltage_V", -350.0)),
            "current_A": float(params.get("current_A", 0.32)),
            "target_area_m2": device.target_area_m2,
            "volume_m3": device.volume_m3,
            "effective_wall_loss_area_m2": device.effective_wall_loss_area_m2,
            "gas_pressure_Pa": device.pressure_Pa,
            "gas_temperature_K": device.gas_temperature_K,
            "gas_exchange_frequency_per_s": device.gas_exchange_frequency_per_s,
            "metal_loss_frequency_per_s": device.metal_loss_frequency_per_s,
            "power_coupling_efficiency": float(params.get("efficiency", 0.7)),
            "plasma_potential_V": device.plasma_potential_V,
            "edge_to_center_ratio": device.edge_to_center_ratio,
            "target_edge_to_center_ratio": device.target_edge_to_center_ratio,
            "wall_kinetic_energy_factor": device.wall_kinetic_energy_factor,
            "wall_sheath_energy_eV": device.wall_sheath_energy_eV,
        }
        result = solve_coupled_plasma_surface(
            ar_rates,
            metal_rates,
            target,
            discharge_config,
            gas_params,
            float(params.get("flow_sccm", 0.80)),
            branch=str(params.get("branch", "low_p")),
            compound_to_metal_see_ratio=float(params.get("compound_to_metal_see_ratio", 0.7)),
            reference_ion_energy_eV=float(params.get("reference_ion_energy_eV", 300.0)),
            scale_surface_yields_by_ion_energy=bool(params.get("scale_surface_yields_by_ion_energy", True)),
            max_iterations=int(params.get("max_iterations", 25)),
            tolerance=float(params.get("tolerance", 1.0e-5)),
            state_id=params.get("state_id"),
            surface_case=condition.surface_case,
        )
        state = result.plasma_state
        extra_table = result.iterations
        solver_summary = result.summary()
        model_meta = {
            "model": "berg_reactive_sputtering_surface_two_way_coupling",
            "target": target.to_dict(),
            "surface_case": condition.surface_case,
        }
    else:  # pragma: no cover - guarded by ConditionConfig validation
        raise ConfigError(f"unsupported model {condition.model!r}")

    outputs: dict[str, Any] = {}
    if state is not None and state_path is not None:
        manifest = save_plasma_state(state, state_path)
        cache_root = out_dir if out_dir is not None else manifest.parent
        try:
            manifest_ref = manifest.resolve().relative_to(cache_root.resolve()).as_posix()
        except ValueError:
            manifest_ref = manifest.name
        outputs["state_manifest"] = manifest_ref
        outputs["state_arrays"] = manifest.with_suffix(".npz").name
        outputs["state_manifest_sha256"] = _sha256(manifest)
        outputs["state_arrays_sha256"] = _sha256(manifest.with_suffix(".npz"))
        outputs["state_id"] = state.state_id
        outputs["state_summary"] = state.summary()
    if extra_table is not None and csv_path is not None:
        csv_path.parent.mkdir(parents=True, exist_ok=True)
        extra_table.to_csv(csv_path, index=False, encoding="utf-8-sig")
        cache_root = out_dir if out_dir is not None else csv_path.parent
        try:
            csv_ref = csv_path.resolve().relative_to(cache_root.resolve()).as_posix()
        except ValueError:
            csv_ref = csv_path.name
        outputs["extra_csv"] = csv_ref

    record = {
        "run_record_version": "0.1.0",
        "created_utc": _utc_now(),
        "producer": "pvdplasmatwin",
        "producer_version": __version__,
        "condition_id": condition.condition_id,
        "condition_config": condition.to_dict(),
        "condition_config_file": config_file.name,
        "condition_config_sha256": _sha256(config_file),
        "device_config": device.to_dict(),
        "device_config_file": device_file.name,
        "device_config_sha256": _sha256(device_file),
        "model": condition.model,
        "task": condition.task,
        "model_capability": capability,
        "data_selection": assets["selection"],
        "data_credibility": assets["credibility"],
        "model_meta": model_meta,
        "solver_summary": solver_summary,
        "outputs": outputs,
        "reproduce": {
            "command": f"python -m pvdplasmatwin.cli run-case --config {config_file.name}"
            + (" --output-dir <out>" if out_dir is not None else ""),
            "note": "Use the same config files and explicit local data paths for bit-reproducible inputs; solver floating-point timing may vary.",
        },
        "boundary": {
            "synthetic_components_present": bool(assets["credibility"]["contains_synthetic"]),
            "physical_validation": "not_validated (see capability manifest and literature benchmark registry)",
            "scope": "numerical/workflow reproducibility; not real-device validation",
        },
    }
    final_credibility = assets["credibility"]
    if waveform_info is not None:
        final_credibility = assemble_model_credibility(
            ar_rates=assets["ar_rates"],
            metal_rates=assets["metal_rates"],
            target=assets["target"],
            surface_component=assets.get("surface_component"),
            waveform=waveform_info,
            closure_parameters={"model": condition.model, "task": condition.task},
            model_id=MODEL_CAPABILITY_IDS[condition.model],
        )
        record["data_credibility"] = final_credibility
    result_payload = {
        "model": condition.model,
        "task": condition.task,
        "condition_id": condition.condition_id,
        "data_selection": assets["selection"],
        "data_credibility": final_credibility,
        "solver_summary": solver_summary,
        "outputs": outputs,
        "run_record": record,
    }
    if record_path is not None:
        _write_json_lf(record_path, record)
        result_payload["run_record_path"] = str(record_path)
    return result_payload
