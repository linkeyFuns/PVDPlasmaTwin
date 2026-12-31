"""CSV import for measured/real-format periodic HiPIMS voltage/current waveforms.

Explicit policies cover time units, polarity, sampling, period, periodic
endpoint handling, resampling and outlier handling.  No real experimental
waveform is bundled in the public repository; tests/examples use synthetic
CSV data with an explicit synthesis label.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass, field
import hashlib
import math
from pathlib import Path
from typing import Any, Mapping

import numpy as np

from pvdplasmatwin.data.credibility import resolve_source_class
from pvdplasmatwin.discharge.irm import HipimsWaveform

WAVEFORM_IMPORT_SPEC_VERSION = "0.1.0"
TIME_UNIT_FACTORS = {"s": 1.0, "ms": 1.0e-3, "us": 1.0e-6, "ns": 1.0e-9}
POLARITY_FACTORS = {"as_recorded": 1.0, "invert": -1.0}
ENDPOINT_POLICIES = ("require", "average")
OUTLIER_POLICIES = ("error", "clip")
INTERPOLATIONS = ("linear",)


class WaveformImportError(ValueError):
    """Invalid waveform CSV or import policy."""


@dataclass(frozen=True)
class WaveformImportSpec:
    time_column: str = "time"
    voltage_column: str = "voltage"
    current_column: str = "current"
    time_unit: str = "s"
    voltage_polarity: str = "as_recorded"
    current_polarity: str = "as_recorded"
    period_s: float | None = None
    resample_n: int | None = None
    endpoint_policy: str = "require"
    outlier_policy: str = "error"
    max_abs_voltage_V: float | None = None
    max_abs_current_A: float | None = None
    interpolation: str = "linear"
    source_class: str = "unclassified_external"
    notes: str = ""

    def validate(self) -> None:
        for name in ("time_column", "voltage_column", "current_column"):
            if not str(getattr(self, name)).strip():
                raise WaveformImportError(f"{name} must not be empty")
        if str(self.time_unit) not in TIME_UNIT_FACTORS:
            raise WaveformImportError(
                f"time_unit must be one of {sorted(TIME_UNIT_FACTORS)}, got {self.time_unit!r}"
            )
        if str(self.voltage_polarity) not in POLARITY_FACTORS:
            raise WaveformImportError(
                f"voltage_polarity must be one of {sorted(POLARITY_FACTORS)}, got {self.voltage_polarity!r}"
            )
        if str(self.current_polarity) not in POLARITY_FACTORS:
            raise WaveformImportError(
                f"current_polarity must be one of {sorted(POLARITY_FACTORS)}, got {self.current_polarity!r}"
            )
        if self.period_s is not None:
            period = float(self.period_s)
            if not math.isfinite(period) or period <= 0.0:
                raise WaveformImportError("period_s must be finite and > 0 when provided")
        if self.resample_n is not None:
            if int(self.resample_n) < 3:
                raise WaveformImportError("resample_n must be >= 3 when provided")
        if str(self.endpoint_policy) not in ENDPOINT_POLICIES:
            raise WaveformImportError(f"endpoint_policy must be one of {ENDPOINT_POLICIES}")
        if str(self.outlier_policy) not in OUTLIER_POLICIES:
            raise WaveformImportError(f"outlier_policy must be one of {OUTLIER_POLICIES}")
        if str(self.interpolation) not in INTERPOLATIONS:
            raise WaveformImportError(f"interpolation must be one of {INTERPOLATIONS}")
        try:
            origin = "synthetic" if str(self.source_class) == "synthetic" else "external"
            resolve_source_class(self.source_class, origin=origin)
        except ValueError as exc:
            raise WaveformImportError(str(exc)) from exc
        for name in ("max_abs_voltage_V", "max_abs_current_A"):
            value = getattr(self, name)
            if value is not None:
                value_f = float(value)
                if not math.isfinite(value_f) or value_f <= 0.0:
                    raise WaveformImportError(f"{name} must be finite and > 0 when provided")
        if self.max_abs_current_A is None and False:
            pass

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "WaveformImportSpec":
        valid = {name for name in cls.__dataclass_fields__}  # type: ignore[attr-defined]
        unknown = set(data) - valid
        if unknown:
            raise WaveformImportError(f"unknown waveform import spec field(s): {sorted(unknown)}")
        core_fields = {name for name in valid if name != "notes"}
        payload = {key: value for key, value in data.items() if key in core_fields or key == "notes"}
        return cls(**payload)

    def to_dict(self) -> dict[str, Any]:
        return {
            "spec_version": WAVEFORM_IMPORT_SPEC_VERSION,
            "time_column": self.time_column,
            "voltage_column": self.voltage_column,
            "current_column": self.current_column,
            "time_unit": self.time_unit,
            "voltage_polarity": self.voltage_polarity,
            "current_polarity": self.current_polarity,
            "period_s": None if self.period_s is None else float(self.period_s),
            "resample_n": None if self.resample_n is None else int(self.resample_n),
            "endpoint_policy": self.endpoint_policy,
            "outlier_policy": self.outlier_policy,
            "max_abs_voltage_V": None if self.max_abs_voltage_V is None else float(self.max_abs_voltage_V),
            "max_abs_current_A": None if self.max_abs_current_A is None else float(self.max_abs_current_A),
            "interpolation": self.interpolation,
            "source_class": self.source_class,
            "notes": self.notes,
        }


@dataclass(frozen=True)
class WaveformImportResult:
    waveform: HipimsWaveform
    source_path: str
    source_sha256: str
    spec: WaveformImportSpec
    metadata: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            **self.metadata,
            "waveform": self.waveform.to_dict(),
            "spec": self.spec.to_dict(),
        }


def _file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _read_columns(path: Path, spec: WaveformImportSpec) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if not path.is_file():
        raise FileNotFoundError(f"waveform CSV not found: {path}")
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            raise WaveformImportError(f"empty waveform CSV: {path.name}")
        required = (spec.time_column, spec.voltage_column, spec.current_column)
        missing = [column for column in required if column not in reader.fieldnames]
        if missing:
            raise WaveformImportError(
                f"waveform CSV {path.name} missing columns {missing}; available: {reader.fieldnames}"
            )
        times: list[float] = []
        voltages: list[float] = []
        currents: list[float] = []
        for row_number, row in enumerate(reader, start=2):
            try:
                t = float(row[spec.time_column])
                v = float(row[spec.voltage_column])
                i = float(row[spec.current_column])
            except (TypeError, ValueError) as exc:
                raise WaveformImportError(
                    f"waveform CSV {path.name} row {row_number}: non-numeric time/voltage/current"
                ) from exc
            if not (math.isfinite(t) and math.isfinite(v) and math.isfinite(i)):
                raise WaveformImportError(
                    f"waveform CSV {path.name} row {row_number}: non-finite time/voltage/current"
                )
            times.append(t)
            voltages.append(v)
            currents.append(i)
    if len(times) < 3:
        raise WaveformImportError("waveform CSV must contain at least 3 samples (including periodic endpoint)")
    return np.asarray(times), np.asarray(voltages), np.asarray(currents)


def import_waveform_csv(path: str | Path, spec: WaveformImportSpec) -> WaveformImportResult:
    """Import a one-period periodic waveform CSV with explicit unit/polarity policies."""
    if not isinstance(spec, WaveformImportSpec):
        raise TypeError("spec must be a WaveformImportSpec")
    spec.validate()
    source_path = Path(path).resolve()
    raw_time, raw_voltage, raw_current = _read_columns(source_path, spec)
    time_seconds = raw_time * TIME_UNIT_FACTORS[spec.time_unit]
    start_time = float(time_seconds[0])
    time_seconds = time_seconds - start_time
    if np.any(np.diff(time_seconds) <= 0.0):
        raise WaveformImportError("waveform CSV time must be strictly increasing (duplicate/non-monotonic samples)")
    if time_seconds[-1] <= 0.0:
        raise WaveformImportError("waveform CSV must span a positive period")
    span = float(time_seconds[-1])
    if spec.period_s is not None:
        period = float(spec.period_s)
        if not math.isclose(span, period, rel_tol=1.0e-6, abs_tol=1.0e-12):
            raise WaveformImportError(
                f"waveform CSV span after time-unit conversion ({span:g} s) does not match period_s={period:g} s"
            )
    else:
        period = span

    voltage = raw_voltage * POLARITY_FACTORS[spec.voltage_polarity]
    current = raw_current * POLARITY_FACTORS[spec.current_polarity]
    if np.any(current < 0.0):
        raise WaveformImportError(
            "current_A must be >= 0 after polarity conversion; use current_polarity='invert' for negative-magnitude logs"
        )
    clipping = {"voltage": 0, "current": 0}
    outlier_indices: list[int] = []
    if spec.max_abs_voltage_V is not None:
        limit = float(spec.max_abs_voltage_V)
        bad = np.abs(voltage) > limit
        if np.any(bad):
            if spec.outlier_policy == "error":
                raise WaveformImportError(
                    f"voltage samples exceed max_abs_voltage_V={limit:g}: {np.flatnonzero(bad).tolist()}"
                )
            clipping["voltage"] = int(np.sum(bad))
            outlier_indices.extend(int(idx) for idx in np.flatnonzero(bad))
            voltage = np.clip(voltage, -limit, limit)
    if spec.max_abs_current_A is not None:
        limit = float(spec.max_abs_current_A)
        bad = current > limit
        if np.any(bad):
            if spec.outlier_policy == "error":
                raise WaveformImportError(
                    f"current samples exceed max_abs_current_A={limit:g}: {np.flatnonzero(bad).tolist()}"
                )
            clipping["current"] = int(np.sum(bad))
            outlier_indices.extend(int(idx) for idx in np.flatnonzero(bad))
            current = np.clip(current, 0.0, limit)

    scale_v = max(float(np.max(np.abs(voltage))), 1.0)
    scale_i = max(float(np.max(current)), 1.0)
    tol_v = max(1.0e-6 * scale_v, 1.0e-9)
    tol_i = max(1.0e-6 * scale_i, 1.0e-12)
    endpoint_adjusted = False
    if abs(voltage[0] - voltage[-1]) > tol_v or abs(current[0] - current[-1]) > tol_i:
        if spec.endpoint_policy == "require":
            raise WaveformImportError(
                "waveform endpoints are not periodic; set endpoint_policy='average' to average endpoints explicitly"
            )
        voltage[0] = voltage[-1] = 0.5 * (voltage[0] + voltage[-1])
        current[0] = current[-1] = 0.5 * (current[0] + current[-1])
        endpoint_adjusted = True
    else:
        voltage[-1] = voltage[0]
        current[-1] = current[0]

    original_n = int(time_seconds.size)
    intervals = np.diff(time_seconds)
    sampling = {
        "n_samples_input": original_n,
        "dt_min_s": float(np.min(intervals)),
        "dt_max_s": float(np.max(intervals)),
        "dt_mean_s": float(np.mean(intervals)),
        "uniform_input": bool(np.allclose(intervals, intervals[0], rtol=1.0e-6, atol=1.0e-12)),
    }
    time_out = time_seconds.copy()
    voltage_out = voltage.copy()
    current_out = current.copy()
    if spec.resample_n is not None:
        n_out = int(spec.resample_n)
        time_out = np.linspace(0.0, period, n_out)
        voltage_out = np.interp(time_out, time_seconds, voltage)
        current_out = np.interp(time_out, time_seconds, current)
        voltage_out[-1] = voltage_out[0]
        current_out[-1] = current_out[0]
        sampling["resampled_n"] = n_out
        sampling["resampled_dt_s"] = float(period / (n_out - 1))
    metadata: dict[str, Any] = {
        "source_file": source_path.name,
        "source_sha256": _file_sha256(source_path),
        "time_column": spec.time_column,
        "voltage_column": spec.voltage_column,
        "current_column": spec.current_column,
        "time_unit": spec.time_unit,
        "time_unit_factor_s": TIME_UNIT_FACTORS[spec.time_unit],
        "original_start_time_s": start_time,
        "voltage_polarity": spec.voltage_polarity,
        "current_polarity": spec.current_polarity,
        "period_s": float(period),
        "interpolation": spec.interpolation,
        "source_class": spec.source_class,
        "endpoint_policy": spec.endpoint_policy,
        "endpoint_adjusted": endpoint_adjusted,
        "outlier_policy": spec.outlier_policy,
        "outlier_limits": {
            "max_abs_voltage_V": spec.max_abs_voltage_V,
            "max_abs_current_A": spec.max_abs_current_A,
        },
        "outlier_clipped_counts": clipping,
        "outlier_clipped_indices": sorted(set(outlier_indices)),
        "sampling": sampling,
        "raw_voltage_range_V": [float(np.min(raw_voltage)), float(np.max(raw_voltage))],
        "converted_voltage_range_V": [float(np.min(voltage_out)), float(np.max(voltage_out))],
        "raw_current_range_A": [float(np.min(raw_current)), float(np.max(raw_current))],
        "converted_current_range_A": [float(np.min(current_out)), float(np.max(current_out))],
        "notes": spec.notes,
    }
    waveform = HipimsWaveform(
        time_s=time_out,
        voltage_V=voltage_out,
        current_A=current_out,
        metadata=metadata,
    )
    return WaveformImportResult(
        waveform=waveform,
        source_path=str(source_path),
        source_sha256=metadata["source_sha256"],
        spec=spec,
        metadata=metadata,
    )
