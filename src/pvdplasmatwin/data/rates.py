"""Electron-impact rate data contracts, manifest/hash validation and Maxwellian integration.

Phase 1 (W1) scope
------------------
- Manifest + rate-table JSON with provenance, license/redistribution flags and sha256.
- Built-in synthetic Ar benchmark dataset (not evaluated physical data).
- Local ingestion of external tables into data_local/ (never commit restricted raw data).
- Maxwellian EEDF rate coefficient integration:

      k(T_e) = integral_0^inf sigma(E) v(E) f_E(E) dE,   v(E) = sqrt(2 e E / m_e)

  with E in eV, v in m/s, sigma in m^2, f_E(E) in 1/eV normalised to 1 and
  k in m^3/s.  Units are documented again in docs/rate_data.md.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import hashlib
import importlib.resources
import json
import math
from pathlib import Path
from typing import Any, Mapping, Sequence
import warnings

import numpy as np

from pvdplasmatwin.constants import ELECTRON_MASS_KG, ELEMENTARY_CHARGE_C
from pvdplasmatwin.data.credibility import (
    resolve_source_class,
)
from pvdplasmatwin.state import EEDF, canonical_species_id, maxwellian_eedf

RATE_MANIFEST_VERSION = "0.1.0"
RATE_DATA_VERSION = "0.1.0"
BUNDLED_SYNTHETIC_MANIFEST = "ar_synthetic_rate_benchmark_v0.1.manifest.json"
BUNDLED_SYNTHETIC_METAL_MANIFEST = "ar_metal_synthetic_rate_benchmark_v0.1.manifest.json"

ALLOWED_PROCESS_KINDS = (
    "elastic_momentum_transfer",
    "ionization",
    "excitation_lumped",
    "stepwise_ionization",
    "custom",
)
ALLOWED_ENERGY_LOSS_RULES = ("elastic_mass_ratio", "constant", "none", "temperature_table")
ALLOWED_INTERPOLATIONS = ("log_log", "linear")
ALLOWED_RATE_MODELS = ("cross_section", "maxwellian_table")
INELASTIC_KINDS = {"ionization", "excitation_lumped", "stepwise_ionization"}


class RateDataError(ValueError):
    """Invalid or inconsistent rate dataset/manifest."""


class RateDataLicenseError(RateDataError):
    """Dataset is marked non-redistributable but was loaded without local-only permission."""


class RateDataHashError(RateDataError):
    """Rate data file failed sha256 verification against the manifest."""


class RateIntegrationWarning(UserWarning):
    """EEDF has non-negligible probability above the cross-section table range."""


def _trapezoid(y: np.ndarray, x: np.ndarray) -> float:
    trapezoid = getattr(np, "trapezoid", None)
    if trapezoid is None:  # numpy < 2.0
        return float(np.trapz(y, x))
    return float(trapezoid(y, x))


def sha256_file(path: str | Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _validate_interpolation_settings(
    energy_eV: np.ndarray, cross_section_m2: np.ndarray, interpolation: str
) -> None:
    if interpolation not in ALLOWED_INTERPOLATIONS:
        raise RateDataError(f"interpolation must be one of {ALLOWED_INTERPOLATIONS}, got {interpolation!r}")
    if np.any(cross_section_m2 < 0.0):
        raise RateDataError("cross_section_m2 must be non-negative")
    if not np.any(cross_section_m2 > 0.0):
        raise RateDataError("cross_section_m2 must contain at least one strictly positive value")


@dataclass(frozen=True)
class RateProcess:
    """A single electron-impact process with cross-section table and energy-loss metadata."""

    process_id: str
    kind: str
    reaction: str
    threshold_eV: float
    energy_loss_eV: float
    energy_loss_rule: str
    energy_eV: np.ndarray
    cross_section_m2: np.ndarray
    interpolation: str = "log_log"
    rate_model: str = "cross_section"
    maxwellian_temperature_eV: np.ndarray | None = None
    maxwellian_rate_m3_s: np.ndarray | None = None
    maxwellian_energy_loss_eV: np.ndarray | None = None

    def __post_init__(self) -> None:
        process_id = str(self.process_id).strip()
        if not process_id:
            raise RateDataError("process_id must not be empty")
        object.__setattr__(self, "process_id", process_id)

        kind = str(self.kind).strip()
        if kind not in ALLOWED_PROCESS_KINDS:
            raise RateDataError(f"process {process_id!r}: kind must be one of {ALLOWED_PROCESS_KINDS}, got {kind!r}")
        object.__setattr__(self, "kind", kind)

        reaction = str(self.reaction).strip()
        if not reaction:
            raise RateDataError(f"process {process_id!r}: reaction must not be empty")
        object.__setattr__(self, "reaction", reaction)

        threshold = float(self.threshold_eV)
        energy_loss = float(self.energy_loss_eV)
        if not math.isfinite(threshold) or threshold < 0.0:
            raise RateDataError(f"process {process_id!r}: threshold_eV must be finite and >= 0")
        if not math.isfinite(energy_loss) or energy_loss < 0.0:
            raise RateDataError(f"process {process_id!r}: energy_loss_eV must be finite and >= 0")
        object.__setattr__(self, "threshold_eV", threshold)
        object.__setattr__(self, "energy_loss_eV", energy_loss)

        rule = str(self.energy_loss_rule).strip()
        if rule not in ALLOWED_ENERGY_LOSS_RULES:
            raise RateDataError(
                f"process {process_id!r}: energy_loss_rule must be one of {ALLOWED_ENERGY_LOSS_RULES}, got {rule!r}"
            )
        rate_model = str(self.rate_model).strip()
        if rate_model not in ALLOWED_RATE_MODELS:
            raise RateDataError(f"process {process_id!r}: rate_model must be one of {ALLOWED_RATE_MODELS}, got {rate_model!r}")
        object.__setattr__(self, "rate_model", rate_model)

        if rate_model == "maxwellian_table":
            if kind not in INELASTIC_KINDS:
                raise RateDataError(
                    f"process {process_id!r}: maxwellian_table rate model is only for inelastic processes, got {kind!r}"
                )
            if rule != "temperature_table":
                raise RateDataError(
                    f"process {process_id!r}: maxwellian_table requires energy_loss_rule='temperature_table'"
                )
            if energy_loss <= 0.0:
                raise RateDataError(f"process {process_id!r}: nominal energy_loss_eV must be > 0")
            temps = np.asarray(self.maxwellian_temperature_eV, dtype=float)
            rates = np.asarray(self.maxwellian_rate_m3_s, dtype=float)
            losses = np.asarray(self.maxwellian_energy_loss_eV, dtype=float)
            if temps.ndim != 1 or rates.ndim != 1 or losses.ndim != 1 or temps.size != rates.size or temps.size != losses.size:
                raise RateDataError(
                    f"process {process_id!r}: maxwellian temperature, rate and energy-loss tables must be 1-D equal-length arrays"
                )
            if temps.size < 2:
                raise RateDataError(f"process {process_id!r}: at least two Maxwellian temperature points are required")
            if not (np.all(np.isfinite(temps)) and np.all(np.isfinite(rates)) and np.all(np.isfinite(losses))):
                raise RateDataError(f"process {process_id!r}: Maxwellian rate table values must be finite")
            if np.any(temps <= 0.0) or np.any(np.diff(temps) <= 0.0):
                raise RateDataError(f"process {process_id!r}: maxwellian_temperature_eV must be positive and strictly increasing")
            if np.any(rates < 0.0) or not np.any(rates > 0.0):
                raise RateDataError(f"process {process_id!r}: maxwellian_rate_m3_s must be non-negative with at least one positive value")
            if np.any(losses < 0.0) or not np.any(losses > 0.0):
                raise RateDataError(f"process {process_id!r}: maxwellian_energy_loss_eV must be non-negative with at least one positive value")
            object.__setattr__(self, "maxwellian_temperature_eV", temps.copy())
            object.__setattr__(self, "maxwellian_rate_m3_s", rates.copy())
            object.__setattr__(self, "maxwellian_energy_loss_eV", losses.copy())
            object.__setattr__(self, "energy_loss_rule", rule)
            object.__setattr__(self, "interpolation", str(self.interpolation).strip() or "log_log")
            object.__setattr__(self, "energy_eV", np.asarray([], dtype=float))
            object.__setattr__(self, "cross_section_m2", np.asarray([], dtype=float))
        else:
            if self.maxwellian_temperature_eV is not None or self.maxwellian_rate_m3_s is not None or self.maxwellian_energy_loss_eV is not None:
                raise RateDataError(f"process {process_id!r}: Maxwellian rate tables require rate_model='maxwellian_table'")
            if kind == "elastic_momentum_transfer":
                if rule != "elastic_mass_ratio" or energy_loss != 0.0:
                    raise RateDataError(
                        f"process {process_id!r}: elastic_momentum_transfer requires "
                        "energy_loss_rule='elastic_mass_ratio' and energy_loss_eV=0"
                    )
            elif kind in INELASTIC_KINDS:
                if rule != "constant" or energy_loss <= 0.0:
                    raise RateDataError(
                        f"process {process_id!r}: {kind} requires energy_loss_rule='constant' and energy_loss_eV > 0"
                    )
            object.__setattr__(self, "energy_loss_rule", rule)

            energy = np.asarray(self.energy_eV, dtype=float)
            sigma = np.asarray(self.cross_section_m2, dtype=float)
            if energy.ndim != 1 or sigma.ndim != 1 or energy.size != sigma.size:
                raise RateDataError(f"process {process_id!r}: energy_eV and cross_section_m2 must be 1-D arrays of equal length")
            if energy.size < 2:
                raise RateDataError(f"process {process_id!r}: at least two table points are required")
            if not np.all(np.isfinite(energy)) or not np.all(np.isfinite(sigma)):
                raise RateDataError(f"process {process_id!r}: table values must be finite")
            if np.any(energy < 0.0):
                raise RateDataError(f"process {process_id!r}: table energy_eV must be non-negative")
            if np.any(np.diff(energy) <= 0.0):
                raise RateDataError(f"process {process_id!r}: table energy_eV must be strictly increasing")
            if energy[-1] <= threshold:
                raise RateDataError(f"process {process_id!r}: table must extend above threshold_eV={threshold}")
            above = energy >= threshold
            if not np.any(sigma[above] > 0.0):
                raise RateDataError(f"process {process_id!r}: no positive cross section above threshold_eV")
            interpolation = str(self.interpolation).strip()
            _validate_interpolation_settings(energy, sigma, interpolation)
            object.__setattr__(self, "energy_eV", energy.copy())
            object.__setattr__(self, "cross_section_m2", sigma.copy())
            object.__setattr__(self, "interpolation", interpolation)

    def cross_section_on_grid(self, energy_grid) -> np.ndarray:
        """Evaluate sigma(E) [m^2] on a query energy grid [eV]; zero below threshold/outside table."""
        if self.rate_model != "cross_section":
            raise RateDataError(
                f"process {self.process_id!r} stores direct Maxwellian rates and has no energy-resolved cross section"
            )
        query = np.asarray(energy_grid, dtype=float)
        if query.ndim != 1:
            raise RateDataError("energy query must be a 1-D array")
        if not np.all(np.isfinite(query)):
            raise RateDataError("energy query must be finite")
        e_tab = self.energy_eV
        s_tab = self.cross_section_m2
        sigma = np.interp(query, e_tab, s_tab, left=0.0, right=0.0)
        if self.interpolation == "log_log" and query.size:
            in_range = (query > 0.0) & (query >= e_tab[0]) & (query <= e_tab[-1])
            if np.any(in_range):
                indices = np.searchsorted(e_tab, query, side="right") - 1
                indices = np.clip(indices, 0, e_tab.size - 2)
                e0, e1 = e_tab[indices], e_tab[indices + 1]
                s0, s1 = s_tab[indices], s_tab[indices + 1]
                valid = in_range & (s0 > 0.0) & (s1 > 0.0) & (e0 > 0.0) & (e1 > 0.0)
                if np.any(valid):
                    log_s = np.log(s0[valid]) + (
                        (np.log(query[valid]) - np.log(e0[valid]))
                        / (np.log(e1[valid]) - np.log(e0[valid]))
                        * (np.log(s1[valid]) - np.log(s0[valid]))
                    )
                    sigma = sigma.copy()
                    sigma[valid] = np.exp(log_s)
        sigma = np.where(query < self.threshold_eV, 0.0, sigma)
        return sigma

    def rate_at_temperature_m3_s(self, electron_temperature_eV: float) -> float:
        """Interpolate a direct Maxwellian rate coefficient table [m^3/s]."""
        if self.rate_model != "maxwellian_table":
            raise RateDataError(f"process {self.process_id!r} is not a Maxwellian-table process")
        te = float(electron_temperature_eV)
        if not math.isfinite(te) or te <= 0.0:
            raise RateDataError("electron_temperature_eV must be finite and > 0")
        temps = self.maxwellian_temperature_eV
        rates = self.maxwellian_rate_m3_s
        assert temps is not None and rates is not None
        log_t = np.log(temps)
        positive = rates > 0.0
        if not np.any(positive):
            return 0.0
        log_r = np.log(np.maximum(rates, 1.0e-300))
        log_tq = min(max(math.log(te), float(log_t[0])), float(log_t[-1]))
        value = math.exp(float(np.interp(log_tq, log_t, log_r)))
        return float(max(value, 0.0))

    def energy_loss_at_temperature_eV(self, electron_temperature_eV: float) -> float:
        """Energy loss per event [eV]; temperature table if present, else constant."""
        if self.rate_model != "maxwellian_table":
            return float(self.energy_loss_eV)
        te = float(electron_temperature_eV)
        if not math.isfinite(te) or te <= 0.0:
            raise RateDataError("electron_temperature_eV must be finite and > 0")
        temps = self.maxwellian_temperature_eV
        losses = self.maxwellian_energy_loss_eV
        assert temps is not None and losses is not None
        return float(max(np.interp(min(max(te, temps[0]), temps[-1]), temps, losses), 0.0))

    def to_dict(self) -> dict[str, Any]:
        payload = {
            "process_id": self.process_id,
            "kind": self.kind,
            "reaction": self.reaction,
            "threshold_eV": self.threshold_eV,
            "energy_loss_eV": self.energy_loss_eV,
            "energy_loss_rule": self.energy_loss_rule,
            "interpolation": self.interpolation,
            "rate_model": self.rate_model,
            "energy_eV": [float(v) for v in self.energy_eV],
            "cross_section_m2": [float(v) for v in self.cross_section_m2],
        }
        if self.rate_model == "maxwellian_table":
            assert self.maxwellian_temperature_eV is not None
            assert self.maxwellian_rate_m3_s is not None
            assert self.maxwellian_energy_loss_eV is not None
            payload["maxwellian_temperature_eV"] = [float(v) for v in self.maxwellian_temperature_eV]
            payload["maxwellian_rate_m3_s"] = [float(v) for v in self.maxwellian_rate_m3_s]
            payload["maxwellian_energy_loss_eV"] = [float(v) for v in self.maxwellian_energy_loss_eV]
        return payload


@dataclass(frozen=True)
class RateDataset:
    dataset_id: str
    description: str
    origin: str
    redistributable: bool
    license: Mapping[str, Any]
    species_ids: tuple[str, ...]
    processes: Mapping[str, RateProcess]
    validity: Mapping[str, Any]
    sources: tuple[Mapping[str, Any], ...] = ()
    manifest_path: Path | None = None
    files: tuple[Mapping[str, Any], ...] = ()
    manifest_version: str = RATE_MANIFEST_VERSION
    source_class: str = ""
    metadata: Mapping[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        try:
            resolved = resolve_source_class(self.source_class, origin=self.origin)
        except ValueError as exc:
            raise RateDataError(str(exc)) from exc
        object.__setattr__(self, "source_class", resolved)

    def process(self, process_id: str) -> RateProcess:
        try:
            return self.processes[process_id]
        except KeyError as exc:
            raise KeyError(f"unknown process {process_id!r}; available: {sorted(self.processes)}") from exc

    def rate_coefficient(self, process_id: str, eedf: EEDF) -> float:
        return rate_coefficient_from_eedf(self.process(process_id), eedf)

    def maxwellian_rate_coefficients(
        self, electron_temperature_eV: float, *, n_points: int = 600, e_max_eV: float | None = None
    ) -> dict[str, float]:
        if any(proc.rate_model == "maxwellian_table" for proc in self.processes.values()):
            return {
                pid: maxwellian_rate_coefficient(proc, electron_temperature_eV, n_points=n_points, e_max_eV=e_max_eV)
                for pid, proc in self.processes.items()
            }
        eedf = maxwellian_eedf(electron_temperature_eV, n_points=n_points, e_max_eV=e_max_eV)
        return {pid: rate_coefficient_from_eedf(proc, eedf) for pid, proc in self.processes.items()}

    def maxwellian_rate_curves(
        self, electron_temperatures_eV: Sequence[float], *, n_points: int = 600, e_max_eV: float | None = None
    ) -> dict[str, np.ndarray]:
        te_values = np.asarray(electron_temperatures_eV, dtype=float)
        if te_values.ndim != 1 or te_values.size == 0:
            raise RateDataError("electron_temperatures_eV must be a non-empty 1-D sequence")
        curves = {pid: np.empty(te_values.size, dtype=float) for pid in self.processes}
        for index, te in enumerate(te_values):
            rates = self.maxwellian_rate_coefficients(float(te), n_points=n_points, e_max_eV=e_max_eV)
            for pid, value in rates.items():
                curves[pid][index] = value
        return curves


def rate_coefficient_from_eedf(process: RateProcess, eedf: EEDF) -> float:
    """Integrate k = ∫ sigma(E) v(E) f_E(E) dE for an arbitrary normalised EEDF."""
    if not isinstance(process, RateProcess):
        raise TypeError("process must be a RateProcess")
    if not isinstance(eedf, EEDF):
        raise TypeError("eedf must be an EEDF")
    if process.rate_model != "cross_section":
        raise RateDataError(
            f"process {process.process_id!r} has a direct Maxwellian rate table and cannot be integrated over an arbitrary EEDF"
        )
    eedf_energy = eedf.energy_eV
    eedf_probability = eedf.probability_per_eV
    e_max = float(eedf_energy[-1])
    threshold = float(process.threshold_eV)
    if threshold >= e_max:
        return 0.0

    # Integrate only above the threshold.  Including sub-threshold intervals in the
    # same trapezoidal rule would smear the step at threshold and bias the tail rate.
    eedf_above = eedf_energy[(eedf_energy >= threshold) & (eedf_energy <= e_max)]
    table_above = process.energy_eV[(process.energy_eV >= threshold) & (process.energy_eV <= e_max)]
    grid = np.unique(np.concatenate([eedf_above, table_above, np.array([threshold], dtype=float)]))
    grid = grid[(grid >= threshold) & (grid <= e_max)]

    probability = np.interp(grid, eedf_energy, eedf_probability, left=0.0, right=0.0)
    sigma = process.cross_section_on_grid(grid)
    energy_joule = grid * ELEMENTARY_CHARGE_C
    speed = np.sqrt(2.0 * energy_joule / ELECTRON_MASS_KG)
    coefficient = _trapezoid(sigma * speed * probability, grid)
    if not math.isfinite(coefficient) or coefficient < -1.0e-30:
        raise RateDataError(f"non-physical rate coefficient for {process.process_id!r}: {coefficient}")

    table_max = float(process.energy_eV[-1])
    if table_max < e_max:
        full_grid = np.unique(np.concatenate([eedf_energy, np.array([table_max], dtype=float)]))
        full_grid = full_grid[(full_grid >= 0.0) & (full_grid <= e_max)]
        full_probability = np.interp(full_grid, eedf_energy, eedf_probability, left=0.0, right=0.0)
        tail_mass = _trapezoid(np.where(full_grid >= table_max, full_probability, 0.0), full_grid)
        if tail_mass > 1.0e-3:
            warnings.warn(
                f"process {process.process_id!r}: cross-section table ends at {table_max:g} eV but "
                f"{tail_mass:.3%} of the EEDF probability lies above it; rate may be underestimated",
                RateIntegrationWarning,
                stacklevel=2,
            )
    return float(max(coefficient, 0.0))


def maxwellian_rate_coefficient(
    process: RateProcess,
    electron_temperature_eV: float,
    *,
    n_points: int = 600,
    e_max_eV: float | None = None,
) -> float:
    """Maxwellian rate coefficient k(Te) [m^3/s] for one process."""
    if process.rate_model == "maxwellian_table":
        return process.rate_at_temperature_m3_s(electron_temperature_eV)
    eedf = maxwellian_eedf(electron_temperature_eV, n_points=n_points, e_max_eV=e_max_eV)
    return rate_coefficient_from_eedf(process, eedf)


def maxwell_rate_analytic_step(te_eV: float, threshold_eV: float, sigma_constant_m2: float) -> float:
    """Closed-form Maxwellian rate for sigma(E)=sigma0 for E>=Eth and 0 below (test/reference helper).

    k = sigma0 * sqrt(8 kT/(pi m_e)) * (1 + Eth/kT) * exp(-Eth/kT), with energies in J.
    """
    te = float(te_eV)
    eth = float(threshold_eV)
    sigma0 = float(sigma_constant_m2)
    if not (math.isfinite(te) and te > 0.0 and math.isfinite(eth) and eth >= 0.0 and math.isfinite(sigma0) and sigma0 >= 0.0):
        raise RateDataError("invalid inputs to maxwell_rate_analytic_step")
    kbt = te * ELEMENTARY_CHARGE_C
    eth_j = eth * ELEMENTARY_CHARGE_C
    thermal_speed = math.sqrt(8.0 * kbt / (math.pi * ELECTRON_MASS_KG))
    return sigma0 * thermal_speed * (1.0 + eth_j / kbt) * math.exp(-eth_j / kbt)


def _get(process: Mapping[str, Any], key: str, *, where: str, required: bool = True, default: Any = None) -> Any:
    if key not in process:
        if required:
            raise RateDataError(f"{where}: missing required field {key!r}")
        return default
    return process[key]


def _parse_process(raw: Mapping[str, Any], *, where: str) -> RateProcess:
    if not isinstance(raw, Mapping):
        raise RateDataError(f"{where}: each process must be a mapping")
    process_id = _get(raw, "process_id", where=where)
    kind = _get(raw, "kind", where=where)
    reaction = _get(raw, "reaction", where=where)
    rate_model = str(_get(raw, "rate_model", where=where, required=False, default="cross_section"))
    try:
        if rate_model == "maxwellian_table":
            energy = np.asarray(_get(raw, "energy_eV", where=where, required=False, default=[]), dtype=float)
            sigma = np.asarray(_get(raw, "cross_section_m2", where=where, required=False, default=[]), dtype=float)
            return RateProcess(
                process_id=str(process_id),
                kind=str(kind),
                reaction=str(reaction),
                threshold_eV=float(_get(raw, "threshold_eV", where=where)),
                energy_loss_eV=float(_get(raw, "energy_loss_eV", where=where)),
                energy_loss_rule=str(_get(raw, "energy_loss_rule", where=where)),
                interpolation=str(_get(raw, "interpolation", where=where, required=False, default="log_log")),
                energy_eV=energy,
                cross_section_m2=sigma,
                rate_model=rate_model,
                maxwellian_temperature_eV=np.asarray(_get(raw, "maxwellian_temperature_eV", where=where), dtype=float),
                maxwellian_rate_m3_s=np.asarray(_get(raw, "maxwellian_rate_m3_s", where=where), dtype=float),
                maxwellian_energy_loss_eV=np.asarray(_get(raw, "maxwellian_energy_loss_eV", where=where), dtype=float),
            )
        return RateProcess(
            process_id=str(process_id),
            kind=str(kind),
            reaction=str(reaction),
            threshold_eV=float(_get(raw, "threshold_eV", where=where)),
            energy_loss_eV=float(_get(raw, "energy_loss_eV", where=where)),
            energy_loss_rule=str(_get(raw, "energy_loss_rule", where=where)),
            interpolation=str(_get(raw, "interpolation", where=where, required=False, default="log_log")),
            energy_eV=np.asarray(_get(raw, "energy_eV", where=where), dtype=float),
            cross_section_m2=np.asarray(_get(raw, "cross_section_m2", where=where), dtype=float),
            rate_model=rate_model,
        )
    except (TypeError, ValueError) as exc:
        if isinstance(exc, RateDataError):
            raise
        raise RateDataError(f"{where}: invalid process fields: {exc}") from exc


def load_rate_dataset(
    manifest_path: str | Path,
    *,
    verify_hash: bool = True,
    allow_restricted_local: bool = False,
) -> RateDataset:
    """Load and validate a rate dataset from its manifest JSON."""
    manifest_path = Path(manifest_path).resolve()
    if not manifest_path.is_file():
        raise RateDataError(f"rate manifest not found: {manifest_path}")
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise RateDataError(f"invalid JSON in rate manifest {manifest_path}: {exc}") from exc
    if not isinstance(manifest, Mapping):
        raise RateDataError("rate manifest root must be a JSON object")
    manifest_version = str(manifest.get("manifest_version", ""))
    if manifest_version != RATE_MANIFEST_VERSION:
        raise RateDataError(
            f"unsupported rate manifest_version {manifest_version!r}; expected {RATE_MANIFEST_VERSION!r}"
        )
    for required in ("dataset_id", "description", "origin", "redistributable", "license", "species_ids", "files"):
        if required not in manifest:
            raise RateDataError(f"rate manifest missing required field {required!r}")
    dataset_id = str(manifest["dataset_id"]).strip()
    if not dataset_id:
        raise RateDataError("dataset_id must not be empty")
    origin = str(manifest["origin"]).strip()
    if origin not in {"synthetic", "external", "published_fit"}:
        raise RateDataError(f"origin must be synthetic/external/published_fit, got {origin!r}")
    try:
        source_class = resolve_source_class(manifest.get("source_class"), origin=origin)
    except ValueError as exc:
        raise RateDataError(str(exc)) from exc
    redistributable = manifest["redistributable"]
    if not isinstance(redistributable, bool):
        raise RateDataError("redistributable must be a JSON boolean")
    if not isinstance(manifest["license"], Mapping):
        raise RateDataError("license must be a JSON object")
    species_ids = tuple(canonical_species_id(str(sid)) for sid in manifest["species_ids"])
    if not species_ids:
        raise RateDataError("species_ids must not be empty")
    files = manifest["files"]
    if not isinstance(files, list) or not files:
        raise RateDataError("files must be a non-empty list")
    for index, entry in enumerate(files):
        if not isinstance(entry, Mapping):
            raise RateDataError(f"files[{index}] must be a JSON object")
        flag = entry.get("redistributable", redistributable)
        if not isinstance(flag, bool):
            raise RateDataError(f"files[{index}].redistributable must be boolean")
    if (
        not redistributable or any(not bool(entry.get("redistributable", redistributable)) for entry in files)
    ) and not allow_restricted_local:
        raise RateDataLicenseError(
            f"dataset {dataset_id!r} is marked non-redistributable; load it from a local data_local/ path "
            "with allow_restricted_local=True and do not commit the raw data"
        )

    processes: dict[str, RateProcess] = {}
    verified_files: list[Mapping[str, Any]] = []
    for index, entry in enumerate(files):
        if not isinstance(entry, Mapping):
            raise RateDataError(f"files[{index}] must be a JSON object")
        if "path" not in entry or "sha256" not in entry:
            raise RateDataError(f"files[{index}] requires 'path' and 'sha256'")
        rel_path = Path(str(entry["path"]))
        if rel_path.is_absolute():
            raise RateDataError(f"files[{index}].path must be relative to the manifest, got absolute path")
        data_path = (manifest_path.parent / rel_path).resolve()
        if not data_path.is_file():
            raise RateDataError(f"rate data file not found: {data_path}")
        file_redistributable = entry.get("redistributable", redistributable)
        if not isinstance(file_redistributable, bool):
            raise RateDataError(f"files[{index}].redistributable must be boolean")
        if not file_redistributable and not allow_restricted_local:
            raise RateDataLicenseError(
                f"file {rel_path} in dataset {dataset_id!r} is marked non-redistributable; "
                "use allow_restricted_local=True for local data_local/ datasets"
            )
        expected_hash = str(entry["sha256"]).lower()
        if len(expected_hash) != 64 or any(ch not in "0123456789abcdef" for ch in expected_hash):
            raise RateDataError(f"files[{index}].sha256 must be a 64-character hex digest")
        actual_hash = sha256_file(data_path)
        if verify_hash and actual_hash != expected_hash:
            raise RateDataHashError(
                f"sha256 mismatch for {data_path.name}: manifest={expected_hash[:12]}... actual={actual_hash[:12]}..."
            )
        try:
            payload = json.loads(data_path.read_text(encoding="utf-8"))
        except json.JSONDecodeError as exc:
            raise RateDataError(f"invalid JSON in rate data file {data_path}: {exc}") from exc
        if not isinstance(payload, Mapping):
            raise RateDataError(f"rate data file {data_path.name} root must be a JSON object")
        data_version = str(payload.get("data_version", ""))
        if data_version != RATE_DATA_VERSION:
            raise RateDataError(
                f"rate data file {data_path.name}: unsupported data_version {data_version!r}; expected {RATE_DATA_VERSION!r}"
            )
        if "dataset_id" in payload and str(payload["dataset_id"]) != dataset_id:
            raise RateDataError(
                f"rate data file {data_path.name}: dataset_id {payload['dataset_id']!r} does not match manifest {dataset_id!r}"
            )
        raw_processes = payload.get("processes")
        if not isinstance(raw_processes, list) or not raw_processes:
            raise RateDataError(f"rate data file {data_path.name}: processes must be a non-empty list")
        for p_index, raw_process in enumerate(raw_processes):
            process = _parse_process(raw_process, where=f"{data_path.name}:processes[{p_index}]")
            if process.process_id in processes:
                raise RateDataError(f"duplicate process_id {process.process_id!r}")
            processes[process.process_id] = process
        verified_files.append({"path": str(rel_path), "sha256": actual_hash, "redistributable": file_redistributable})

    return RateDataset(
        dataset_id=dataset_id,
        description=str(manifest["description"]),
        origin=origin,
        redistributable=redistributable,
        license=dict(manifest["license"]),
        species_ids=species_ids,
        processes=processes,
        validity=dict(manifest.get("validity", {})),
        sources=tuple(dict(source) for source in manifest.get("sources", [])),
        manifest_path=manifest_path,
        files=tuple(verified_files),
        manifest_version=manifest_version,
        source_class=source_class,
        metadata=dict(manifest.get("source_metadata", {})),
    )


def bundled_manifest_path() -> Path:
    """Filesystem path of the built-in synthetic Ar benchmark manifest."""
    resource = importlib.resources.files("pvdplasmatwin.data").joinpath(
        "manifests", BUNDLED_SYNTHETIC_MANIFEST
    )
    return Path(str(resource))


def load_bundled_synthetic_dataset() -> RateDataset:
    """Load the in-repo synthetic Ar benchmark dataset (not evaluated physical data)."""
    return load_rate_dataset(bundled_manifest_path(), verify_hash=True, allow_restricted_local=False)


def bundled_metal_manifest_path() -> Path:
    """Filesystem path of the built-in synthetic Al/Cu ionization benchmark manifest."""
    resource = importlib.resources.files("pvdplasmatwin.data").joinpath(
        "manifests", BUNDLED_SYNTHETIC_METAL_MANIFEST
    )
    return Path(str(resource))


def load_bundled_synthetic_metal_dataset() -> RateDataset:
    """Load the in-repo synthetic Al/Cu ionization dataset (not evaluated physical data)."""
    return load_rate_dataset(
        bundled_metal_manifest_path(), verify_hash=True, allow_restricted_local=False
    )
