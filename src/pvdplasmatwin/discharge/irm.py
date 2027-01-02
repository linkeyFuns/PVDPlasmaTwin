"""HiPIMS ionization-region model (IRM) reduced two-zone core (Phase 3).

Zones
-----
- ``IR``   : ionization region adjacent to the target (volume V_ir, target area A_t)
- ``bulk`` : drift/bulk region (volume V_b)

State (10 components, SI):
    IR   : [n_g, n_iA, n_m, n_iM, w_e]   indices 0..4
    bulk : [n_g, n_iA, n_m, n_iM, w_e]   indices 5..9

with ``n_e,z = n_iA,z + n_iM,z`` (quasineutrality per zone) and
``T_e,z = 2 w_e,z / (3 n_e,z e)``.

Waveform and electrical closure
-------------------------------
A periodic target voltage/current waveform V(t), I(t) drives the model through
the same DC-style target closure used in Phase 2:

    V(t) is the signed target potential relative to grounded walls (negative
    during the sputtering pulse); V_plasma >= 0 uses the same ground reference.

    E_i(t)  = max(0, V_plasma - V(t))             (|V(t)| + V_plasma for V<0)
    gamma   = gamma_see(E_i)
    Gamma_t = I(t) / [e A_t (1 + gamma)]
    R_t     = (A_t / V_ir) Gamma_t                [m^-3 s^-1]

Power partition (explicit secondary-electron channel, no double counting):

    P_elec         = |V(t)| I(t)                    (external target supply)
    P_plasma_pot   = V_plasma I(t)                  (internal potential exchange, not an external source)
    P_sheath_total = I(t) E_i = P_elec + P_plasma_pot
    P_ion_target   = P_sheath_total / (1 + gamma)
    P_see_sheath   = P_sheath_total * gamma / (1 + gamma)
    P_ion_target_ext = |V(t)| I(t) / (1 + gamma)
    P_see_sheath_ext = |V(t)| I(t) * gamma / (1 + gamma)
    P_elec         = P_ion_target_ext + P_see_sheath_ext
    P_see_e        = eta_see * P_see_sheath_ext
    P_other_e      = eta_other * (P_elec - P_see_sheath_ext)
    P_abs          = P_see_e + P_other_e <= P_elec

Phase 10 optional closures:
    current_closure = "imposed" (default) | "bohm_limited"
        bohm_limited clips the actual target current to I_supply = e A_t (1+gamma_eff) h_t (n_iA u_bA + n_iM u_bM)
        and records current_limited/current_maintenance_ratio instead of draining plasma at imposed flux.
    power_deposition_model = "simplified" (default) | "two_channel"
        two_channel routes fast secondary electrons with explicit recapture and IR/bulk fractions separately
        from the other thermal heating channel while preserving 0 <= P_abs <= P_elec.

``P_see_e`` heats the IR electrons (secondary electrons accelerated across the
target sheath); ``P_other_e`` is split between IR and bulk by
``other_heating_ir_fraction``.  The available power is partitioned into the SEE
sheath channel ``P_see_sheath`` and the remaining channel
``P_elec - P_see_sheath`` (ion-target power plus plasma-potential power and
other effective coupling), each multiplied by its effective efficiency.
Setting eta_see = eta_other = eta_abs reduces the electron heating exactly to
eta_abs * |V| * I, matching the Phase 2 power convention.

Sputtering and self-sputtering
------------------------------
Target ion loss is split between IR Ar+ and M+ by their local ion fractions.
The effective sputter yield is a composition-weighted closure:

    Y_eff = (1 - f_M) Y_M(E_i) + f_M * (self_sputter_yield_ratio * Y_M(E_i))

Gas rarefaction (reduced effective closure)
-------------------------------------------
Each sputtered metal atom/ion drives an effective IR -> bulk expulsion of
background Ar with a frequency

    nu_rarefy(t) = rarefaction_coupling * S_M(t) / n_res

and the same particle flux is added to the bulk zone, conserving argon nuclei.
This is a reduced effective rarefaction closure, not a first-principles gas
heating/expansion model.

Transport and losses
--------------------
Heavy species exchange between IR and bulk with frequency nu_ex while
conserving total particles; electron energy exchanges between zones with
frequency nu_ee while conserving total electron thermal energy.  Bulk ions
have Bohm wall losses; IR ions have target losses and optional IR wall losses.
Bulk ground Ar exchanges with a reservoir at gas_pressure / (kB gas_temperature);
metal neutrals are removed in the bulk with ``metal_loss_frequency_per_s``.
"""

from __future__ import annotations

from dataclasses import dataclass, field
import math
from typing import Any, Mapping, Sequence

import numpy as np
from scipy.optimize import brentq
from scipy.interpolate import PchipInterpolator

from pvdplasmatwin.constants import (
    ARGON_MOLAR_MASS_KG_MOL,
    AVOGADRO_PER_MOL,
    ELECTRON_MASS_KG,
    ELEMENTARY_CHARGE_C,
    KB_J_PER_K,
)
from pvdplasmatwin.data.metal_targets import MetalTarget
from pvdplasmatwin.discharge.power import ion_impact_energy_eV
from pvdplasmatwin.data.rates import (
    RateDataset,
    RateProcess,
    RateIntegrationWarning,
    maxwellian_rate_coefficient,
)
from pvdplasmatwin.state import canonical_species_id, get_species_spec

_TE_FROM_W_FACTOR = 2.0 / (3.0 * ELEMENTARY_CHARGE_C)

IRM_STATE_NAMES = (
    "ir_ground_ar_density_m3",
    "ir_ar_ion_density_m3",
    "ir_metal_neutral_density_m3",
    "ir_metal_ion_density_m3",
    "ir_electron_energy_density_J_m3",
    "bulk_ground_ar_density_m3",
    "bulk_ar_ion_density_m3",
    "bulk_metal_neutral_density_m3",
    "bulk_metal_ion_density_m3",
    "bulk_electron_energy_density_J_m3",
)
RESOLVED_CU_STATE_NAMES = IRM_STATE_NAMES + (
    "ir_cu_2d5_density_m3",
    "ir_cu_2d3_density_m3",
    "bulk_cu_2d5_density_m3",
    "bulk_cu_2d3_density_m3",
)
RESOLVED_CU_PROCESS_IDS = {
    "exc_2d5": "cu_excitation_2d5_2",
    "exc_2d3": "cu_excitation_2d3_2",
    "exc_2p": "cu_excitation_2p",
    "mix_2d5_2d3": "cu_mixing_2d5_to_2d3",
    "step_2d5": "cu_stepwise_ionization_2d5",
    "step_2d3": "cu_stepwise_ionization_2d3",
    "step_2p": "cu_stepwise_ionization_2p",
}
IRM_ZONE_IDS = ("IR", "bulk")
IRM_CUMULATIVE_NAMES = (
    "cumulative_electron_source",
    "cumulative_electron_loss",
    "cumulative_argon_exchange",
    "cumulative_metal_source",
    "cumulative_metal_loss",
    "cumulative_energy_in_J",
    "cumulative_energy_loss_J",
)

# Module-level cache of rate tables keyed by dataset/process/parameters.
_RATE_TABLE_CACHE: dict[tuple, tuple[np.ndarray, np.ndarray, PchipInterpolator]] = {}


def warnings_ctx():
    import warnings

    class _Ctx:
        def __enter__(self):
            self._w = warnings.catch_warnings()
            self._w.__enter__()
            warnings.simplefilter("ignore", RateIntegrationWarning)
            return self

        def __exit__(self, exc_type, exc, tb):
            return self._w.__exit__(exc_type, exc, tb)

    return _Ctx()


def _rate_table(
    dataset_id: str,
    process: RateProcess,
    *,
    n_points: int,
    te_min: float,
    te_max: float,
) -> tuple[np.ndarray, np.ndarray, PchipInterpolator]:
    key = (
        dataset_id,
        process.process_id,
        process.kind,
        float(process.threshold_eV),
        float(process.energy_loss_eV),
        int(process.energy_eV.size),
        float(process.energy_eV[-1]) if process.energy_eV.size else -1.0,
        process.rate_model,
        int(process.maxwellian_temperature_eV.size) if process.maxwellian_temperature_eV is not None else 0,
        float(np.sum(process.maxwellian_rate_m3_s)) if process.maxwellian_rate_m3_s is not None else 0.0,
        float(np.sum(process.maxwellian_energy_loss_eV)) if process.maxwellian_energy_loss_eV is not None else 0.0,
        n_points,
        te_min,
        te_max,
        process.interpolation,
    )
    cached = _RATE_TABLE_CACHE.get(key)
    if cached is not None:
        return cached
    grid = np.geomspace(te_min, te_max, n_points)
    values = np.empty(n_points, dtype=float)
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RateIntegrationWarning)
        for index, te in enumerate(grid):
            values[index] = maxwellian_rate_coefficient(process, float(te), n_points=n_points)
    values = np.maximum(values, 0.0)
    interpolator = PchipInterpolator(grid, values, extrapolate=False)
    result = (grid, values, interpolator)
    _RATE_TABLE_CACHE[key] = result
    return result


@dataclass(frozen=True)
class HipimsWaveform:
    """Periodic target voltage/current waveform sampled over one period.

    ``time_s`` must start at 0 and strictly increase to the period T; endpoint
    values must equal the start values (periodic).  Interpolation is linear
    between samples and periodic outside ``[0, T)``.
    """

    time_s: np.ndarray
    voltage_V: np.ndarray
    current_A: np.ndarray
    metadata: Mapping[str, Any] = field(default_factory=dict)

    def __post_init__(self) -> None:
        time = np.asarray(self.time_s, dtype=float).reshape(-1)
        voltage = np.asarray(self.voltage_V, dtype=float).reshape(-1)
        current = np.asarray(self.current_A, dtype=float).reshape(-1)
        if time.size < 2:
            raise ValueError("waveform time_s must have at least two samples")
        if voltage.size != time.size or current.size != time.size:
            raise ValueError("waveform voltage_V, current_A and time_s must have the same length")
        if not (np.all(np.isfinite(time)) and np.all(np.isfinite(voltage)) and np.all(np.isfinite(current))):
            raise ValueError("waveform arrays must be finite")
        if time[0] != 0.0:
            raise ValueError("waveform time_s must start at 0.0")
        if time[-1] <= 0.0:
            raise ValueError("waveform period must be > 0")
        if np.any(np.diff(time) <= 0.0):
            raise ValueError("waveform time_s must be strictly increasing")
        if np.any(current < 0.0):
            raise ValueError("waveform current_A must be >= 0 (current magnitude)")
        period = float(time[-1])
        if not math.isclose(float(voltage[0]), float(voltage[-1]), rel_tol=1.0e-9, abs_tol=1.0e-9):
            raise ValueError("waveform voltage_V must be periodic: voltage_V[0] == voltage_V[-1]")
        if not math.isclose(float(current[0]), float(current[-1]), rel_tol=1.0e-9, abs_tol=1.0e-9):
            raise ValueError("waveform current_A must be periodic: current_A[0] == current_A[-1]")
        if not math.isfinite(period) or period <= 0.0:
            raise ValueError("waveform period must be finite and > 0")
        if not isinstance(self.metadata, Mapping):
            raise ValueError("waveform metadata must be a mapping")
        object.__setattr__(self, "time_s", time.copy())
        object.__setattr__(self, "voltage_V", voltage.copy())
        object.__setattr__(self, "current_A", current.copy())
        object.__setattr__(self, "metadata", dict(self.metadata))

    @property
    def period_s(self) -> float:
        return float(self.time_s[-1])

    @property
    def n_samples(self) -> int:
        return int(self.time_s.size)

    def sample(self, t: float) -> tuple[float, float]:
        """Return (voltage_V, current_A) at time t using periodic linear interpolation."""
        time_value = float(t)
        if not math.isfinite(time_value):
            raise ValueError("t must be finite")
        period = self.period_s
        phase = time_value % period
        voltage = float(np.interp(phase, self.time_s, self.voltage_V))
        current = float(np.interp(phase, self.time_s, self.current_A))
        return voltage, current

    def sampled(self, times_s: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        times = np.asarray(times_s, dtype=float)
        period = self.period_s
        phases = np.mod(times, period)
        voltage = np.interp(phases, self.time_s, self.voltage_V)
        current = np.interp(phases, self.time_s, self.current_A)
        return voltage, current

    def to_dict(self) -> dict[str, Any]:
        v = self.voltage_V
        i = self.current_A
        power = np.abs(v) * i
        payload = {
            "period_s": self.period_s,
            "n_samples": self.n_samples,
            "peak_abs_voltage_V": float(np.max(np.abs(v))),
            "peak_current_A": float(np.max(i)),
            "peak_electrical_power_W": float(np.max(power)),
            "time_averaged_electrical_power_W": float(
                np.trapezoid(power, self.time_s) / self.period_s
            ),
            "on_time_fraction_current": float(
                np.trapezoid((i > 0.0).astype(float), self.time_s) / self.period_s
            ),
        }
        if self.metadata:
            payload["import_metadata"] = dict(self.metadata)
        return payload


def build_trapezoidal_pulse_waveform(
    *,
    period_s: float,
    on_voltage_V: float = -600.0,
    on_current_A: float = 10.0,
    pulse_duration_s: float = 1.0e-4,
    rise_s: float = 1.0e-5,
    fall_s: float = 1.0e-5,
    pulse_start_s: float = 0.0,
    current_delay_s: float = 0.0,
    n_uniform: int = 101,
) -> HipimsWaveform:
    """Build a smooth trapezoidal periodic HiPIMS pulse (voltage & current)."""
    period = float(period_s)
    duration = float(pulse_duration_s)
    rise = float(rise_s)
    fall = float(fall_s)
    start = float(pulse_start_s)
    delay = float(current_delay_s)
    if not all(math.isfinite(x) for x in (period, duration, rise, fall, start, delay)):
        raise ValueError("waveform timing parameters must be finite")
    if period <= 0.0 or duration <= 0.0 or duration > period:
        raise ValueError("require 0 < pulse_duration_s <= period_s")
    if rise < 0.0 or fall < 0.0 or rise + fall > duration:
        raise ValueError("require rise_s, fall_s >= 0 and rise_s + fall_s <= pulse_duration_s")
    if delay < 0.0 or delay + rise + fall > duration:
        raise ValueError("require current_delay_s >= 0 and current_delay_s + rise_s + fall_s <= pulse_duration_s")
    if not math.isfinite(on_voltage_V) or on_voltage_V >= 0.0:
        raise ValueError("on_voltage_V must be finite and < 0 (ground-referenced target bias)")
    if not math.isfinite(on_current_A) or on_current_A <= 0.0:
        raise ValueError("on_current_A must be finite and > 0")
    if int(n_uniform) < 10:
        raise ValueError("n_uniform must be >= 10")

    current_duration = duration - delay

    def shape_scalar(phase: float, shift: float, active_duration: float) -> float:
        local = (phase - shift) % period
        if local >= active_duration:
            return 0.0
        if rise > 0.0 and local < rise:
            return float(np.clip(local / rise, 0.0, 1.0))
        if fall > 0.0 and local > active_duration - fall:
            return float(np.clip((active_duration - local) / fall, 0.0, 1.0))
        return 1.0

    breakpoints = {0.0, period}
    for shift, active_duration in ((start, duration), (start + delay, current_duration)):
        for offset in (0.0, rise, active_duration - fall, active_duration):
            value = (shift + offset) % period
            breakpoints.add(value)
            if value == 0.0:
                breakpoints.add(period)
    uniform = np.linspace(0.0, period, int(n_uniform))
    times = np.unique(np.concatenate([np.array(sorted(breakpoints)), uniform]))
    times = times[(times >= 0.0) & (times <= period)]
    if times[0] != 0.0:
        times = np.insert(times, 0, 0.0)
    if times[-1] != period:
        times = np.append(times, period)
    phases = np.mod(times, period)
    v_shape = np.array([shape_scalar(float(p), start, duration) for p in phases], dtype=float)
    i_shape = np.array([shape_scalar(float(p), start + delay, current_duration) for p in phases], dtype=float)
    voltage = float(on_voltage_V) * v_shape
    current = float(on_current_A) * i_shape
    # Guarantee exact periodic endpoints against floating-point phase wrap.
    voltage[-1] = voltage[0]
    current[-1] = current[0]
    return HipimsWaveform(
        time_s=times,
        voltage_V=voltage,
        current_A=current,
        metadata={"kind": "trapezoidal", "source_class": "synthetic", "synthetic_example": True},
    )


@dataclass(frozen=True)
class IrmParameters:
    """Parameters and effective closures for the two-zone HiPIMS IRM."""

    volume_ir_m3: float
    volume_bulk_m3: float
    target_area_m2: float
    effective_wall_loss_area_bulk_m2: float
    effective_wall_loss_area_ir_m2: float = 0.0
    gas_pressure_Pa: float = 0.5
    gas_temperature_K: float = 300.0
    gas_exchange_frequency_per_s: float = 1000.0
    metal_loss_frequency_per_s: float = 200.0
    ir_bulk_exchange_frequency_per_s: float = 1000.0
    electron_energy_exchange_frequency_per_s: float = 5000.0
    rarefaction_coupling: float = 10.0
    see_heating_efficiency: float = 0.7
    other_heating_efficiency: float = 0.1
    other_heating_ir_fraction: float = 0.5
    power_deposition_model: str = "simplified"
    fast_secondary_bulk_fraction: float = 0.0
    fast_secondary_recapture_fraction: float = 0.0
    self_sputter_yield_ratio: float = 1.2
    plasma_potential_V: float = 0.0
    current_closure: str = "imposed"
    edge_to_center_ratio: float = 0.5
    target_edge_to_center_ratio: float = 1.0
    wall_kinetic_energy_factor: float = 2.0
    wall_sheath_energy_eV: float = 0.0
    elastic_process_id: str = "ar_elastic_momentum_transfer"
    ionization_process_id: str = "ar_ionization"
    excitation_process_id: str = "ar_excitation_lumped"
    neutral_molar_mass_kg_mol: float = ARGON_MOLAR_MASS_KG_MOL
    eedf_n_points: int = 600
    rate_table_points: int = 300
    rate_table_te_min_eV: float = 0.03
    rate_table_te_max_eV: float = 15.0
    metal_level_model: str = "lumped"
    include_theoretical_metal_elastic: bool = False
    low_te_collision_model: str = "published_only"
    low_te_extension_floor_eV: float = 0.01
    control_mode: str = "auto"
    circuit_model: str = "ideal_waveform"
    series_resistance_ohm: float = 0.0
    # Phase 15 optional main-model couplings.  Defaults keep the legacy 10/14
    # state layout and RHS unchanged; enabling a flag appends explicit states.
    couple_neutral_gas_dynamic: bool = False
    neutral_gas_refill_frequency_per_s: float = 1000.0
    neutral_gas_pressure_exchange_volume_flow_m3_s: float = 1.0e-4
    neutral_gas_sputter_wind_thermalization_efficiency: float = 0.05
    neutral_gas_sputter_wind_speed_m_s: float = 1.0e4
    neutral_gas_wall_energy_loss_frequency_per_s: float = 0.0
    couple_ar_star_penning: bool = False
    ar_star_quenching_frequency_per_s: float = 1.0e5
    ar_star_wall_loss_frequency_per_s: float = 2.0e4
    ar_star_stepwise_rate_m3_s: float = 0.0
    ar_star_penning_rate_m3_s: float = 4.2e-15
    ar_star_excitation_energy_eV: float = 11.55
    ar_star_initial_density_m3: float = 1.0e12
    ar_star_stepwise_extra_energy_eV: float = 0.0
    couple_two_group_electrons: bool = False
    two_group_hot_fraction: float = 0.05
    two_group_input_hot_fraction: float = 0.5
    two_group_intergroup_exchange_frequency_per_s: float = 1.0e3
    two_group_cold_ionization_rate_m3_s: float = 1.0e-16
    two_group_hot_ionization_rate_m3_s: float = 1.0e-15
    two_group_cold_excitation_rate_m3_s: float = 0.0
    two_group_hot_excitation_rate_m3_s: float = 0.0

    def __post_init__(self) -> None:
        positive = (
            "volume_ir_m3",
            "volume_bulk_m3",
            "target_area_m2",
            "effective_wall_loss_area_bulk_m2",
            "gas_pressure_Pa",
            "gas_temperature_K",
            "metal_loss_frequency_per_s",
            "ir_bulk_exchange_frequency_per_s",
            "electron_energy_exchange_frequency_per_s",
            "self_sputter_yield_ratio",
            "neutral_molar_mass_kg_mol",
            "rate_table_te_min_eV",
            "rate_table_te_max_eV",
        )
        for name in positive:
            value = float(getattr(self, name))
            if not math.isfinite(value) or value <= 0.0:
                raise ValueError(f"{name} must be finite and > 0")
            object.__setattr__(self, name, value)
        nonnegative = (
            "effective_wall_loss_area_ir_m2",
            "gas_exchange_frequency_per_s",
            "rarefaction_coupling",
            "plasma_potential_V",
            "wall_kinetic_energy_factor",
            "wall_sheath_energy_eV",
            "other_heating_ir_fraction",
            "other_heating_efficiency",
            "see_heating_efficiency",
            "fast_secondary_bulk_fraction",
            "fast_secondary_recapture_fraction",
        )
        for name in nonnegative:
            value = float(getattr(self, name))
            if not math.isfinite(value) or value < 0.0:
                raise ValueError(f"{name} must be finite and >= 0")
            object.__setattr__(self, name, value)
        for name in (
            "see_heating_efficiency",
            "other_heating_efficiency",
            "other_heating_ir_fraction",
            "fast_secondary_bulk_fraction",
            "fast_secondary_recapture_fraction",
        ):
            if getattr(self, name) > 1.0:
                raise ValueError(f"{name} must lie in [0, 1]")
        deposition_model = str(self.power_deposition_model).strip()
        if deposition_model not in ("simplified", "two_channel"):
            raise ValueError("power_deposition_model must be 'simplified' or 'two_channel'")
        if deposition_model == "simplified" and (
            self.fast_secondary_bulk_fraction != 0.0 or self.fast_secondary_recapture_fraction != 0.0
        ):
            raise ValueError(
                "fast_secondary_bulk_fraction/recapture_fraction are only active with power_deposition_model='two_channel'"
            )
        object.__setattr__(self, "power_deposition_model", deposition_model)
        closure = str(self.current_closure).strip()
        if closure not in ("imposed", "bohm_limited", "predicted"):
            raise ValueError("current_closure must be 'imposed', 'bohm_limited' or 'predicted'")
        object.__setattr__(self, "current_closure", closure)
        level_model = str(self.metal_level_model).strip()
        if level_model not in ("lumped", "resolved_cu"):
            raise ValueError("metal_level_model must be 'lumped' or 'resolved_cu'")
        object.__setattr__(self, "metal_level_model", level_model)
        object.__setattr__(self, "include_theoretical_metal_elastic", bool(self.include_theoretical_metal_elastic))
        low_te_model = str(self.low_te_collision_model).strip()
        if low_te_model not in ("published_only", "cross_section_extension"):
            raise ValueError("low_te_collision_model must be 'published_only' or 'cross_section_extension'")
        object.__setattr__(self, "low_te_collision_model", low_te_model)
        floor = float(self.low_te_extension_floor_eV)
        if not math.isfinite(floor) or floor <= 0.0 or floor >= 1.0:
            raise ValueError("low_te_extension_floor_eV must lie in (0, 1)")
        object.__setattr__(self, "low_te_extension_floor_eV", floor)
        if low_te_model == "cross_section_extension" and level_model != "resolved_cu":
            raise ValueError("low_te_collision_model='cross_section_extension' requires metal_level_model='resolved_cu'")
        control = str(self.control_mode).strip()
        if control not in ("auto", "current", "voltage"):
            raise ValueError("control_mode must be 'auto', 'current' or 'voltage'")
        if control == "voltage" and closure != "predicted":
            raise ValueError("control_mode='voltage' requires current_closure='predicted'")
        if control == "current" and closure == "predicted":
            raise ValueError("control_mode='current' cannot be combined with current_closure='predicted'")
        object.__setattr__(self, "control_mode", control)
        circuit = str(self.circuit_model).strip()
        if circuit not in ("ideal_waveform", "series_resistance"):
            raise ValueError("circuit_model must be 'ideal_waveform' or 'series_resistance'")
        if circuit == "series_resistance":
            if closure != "predicted":
                raise ValueError("circuit_model='series_resistance' requires current_closure='predicted'")
            if control == "current":
                raise ValueError("circuit_model='series_resistance' cannot use control_mode='current'")
        object.__setattr__(self, "circuit_model", circuit)
        resistance = float(self.series_resistance_ohm)
        if not math.isfinite(resistance) or resistance < 0.0:
            raise ValueError("series_resistance_ohm must be finite and >= 0")
        if circuit == "series_resistance" and resistance <= 0.0:
            raise ValueError("series_resistance_ohm must be > 0 for circuit_model='series_resistance'")
        object.__setattr__(self, "series_resistance_ohm", resistance)
        h_l = float(self.edge_to_center_ratio)
        if not math.isfinite(h_l) or not 0.0 < h_l <= 1.0:
            raise ValueError("edge_to_center_ratio must lie in (0, 1]")
        object.__setattr__(self, "edge_to_center_ratio", h_l)
        h_t = float(self.target_edge_to_center_ratio)
        if not math.isfinite(h_t) or not 0.0 < h_t <= 1.0:
            raise ValueError("target_edge_to_center_ratio must lie in (0, 1]")
        object.__setattr__(self, "target_edge_to_center_ratio", h_t)
        for key in ("elastic_process_id", "ionization_process_id", "excitation_process_id"):
            value = str(getattr(self, key)).strip()
            if not value:
                raise ValueError(f"{key} must not be empty")
            object.__setattr__(self, key, value)
        if int(self.eedf_n_points) < 200:
            raise ValueError("eedf_n_points must be >= 200")
        object.__setattr__(self, "eedf_n_points", int(self.eedf_n_points))
        if int(self.rate_table_points) < 40:
            raise ValueError("rate_table_points must be >= 40")
        object.__setattr__(self, "rate_table_points", int(self.rate_table_points))
        if self.rate_table_te_max_eV <= self.rate_table_te_min_eV:
            raise ValueError("rate_table_te_max_eV must exceed rate_table_te_min_eV")
        for name in (
            "couple_neutral_gas_dynamic",
            "couple_ar_star_penning",
            "couple_two_group_electrons",
        ):
            object.__setattr__(self, name, bool(getattr(self, name)))
        coupling_nonnegative = (
            "neutral_gas_refill_frequency_per_s",
            "neutral_gas_pressure_exchange_volume_flow_m3_s",
            "neutral_gas_sputter_wind_thermalization_efficiency",
            "neutral_gas_sputter_wind_speed_m_s",
            "neutral_gas_wall_energy_loss_frequency_per_s",
            "ar_star_quenching_frequency_per_s",
            "ar_star_wall_loss_frequency_per_s",
            "ar_star_stepwise_rate_m3_s",
            "ar_star_penning_rate_m3_s",
            "ar_star_initial_density_m3",
            "ar_star_stepwise_extra_energy_eV",
            "two_group_intergroup_exchange_frequency_per_s",
            "two_group_cold_ionization_rate_m3_s",
            "two_group_hot_ionization_rate_m3_s",
            "two_group_cold_excitation_rate_m3_s",
            "two_group_hot_excitation_rate_m3_s",
        )
        for name in coupling_nonnegative:
            value = float(getattr(self, name))
            if not math.isfinite(value) or value < 0.0:
                raise ValueError(f"{name} must be finite and >= 0")
            object.__setattr__(self, name, value)
        for name in (
            "neutral_gas_sputter_wind_thermalization_efficiency",
            "two_group_hot_fraction",
            "two_group_input_hot_fraction",
        ):
            value = float(getattr(self, name))
            if name == "neutral_gas_sputter_wind_thermalization_efficiency":
                if not 0.0 <= value <= 1.0:
                    raise ValueError(f"{name} must lie in [0, 1]")
            elif not 0.0 < value < 1.0:
                raise ValueError(f"{name} must lie in (0, 1)")
            object.__setattr__(self, name, value)
        if float(self.ar_star_excitation_energy_eV) <= 0.0 or not math.isfinite(float(self.ar_star_excitation_energy_eV)):
            raise ValueError("ar_star_excitation_energy_eV must be finite and > 0")
        object.__setattr__(self, "ar_star_excitation_energy_eV", float(self.ar_star_excitation_energy_eV))

    @property
    def volume_total_m3(self) -> float:
        return self.volume_ir_m3 + self.volume_bulk_m3

    @property
    def reservoir_density_m3(self) -> float:
        return self.gas_pressure_Pa / (KB_J_PER_K * self.gas_temperature_K)

    @property
    def neutral_mass_kg(self) -> float:
        return self.neutral_molar_mass_kg_mol / AVOGADRO_PER_MOL


@dataclass
class IrmDiagnostics:
    """Pointwise two-zone diagnostics for one IRM state/time."""

    time_s: float
    voltage_V: float
    current_A: float
    n_e_ir: float
    n_e_bulk: float
    Te_ir_eV: float
    Te_bulk_eV: float
    n_g_ir: float
    n_g_bulk: float
    n_iA_ir: float
    n_iA_bulk: float
    n_m_ir: float
    n_m_bulk: float
    n_iM_ir: float
    n_iM_bulk: float
    metal_ion_fraction_ir: float
    metal_ion_fraction_bulk: float
    ir_argon_depletion_fraction: float
    ion_impact_energy_eV: float
    sputter_yield_ar: float
    sputter_yield_effective: float
    secondary_electron_yield: float
    target_ion_flux_m2_s: float
    target_bohm_current_A: float
    target_bohm_to_input_current_ratio: float
    target_ion_loss_per_volume_m3_s: float
    sputtered_metal_source_ir_m3_s: float
    self_sputter_source_ir_m3_s: float
    self_sputter_fraction: float
    electrical_power_W: float
    input_current_A: float
    effective_current_A: float
    bohm_supply_current_A: float
    current_maintenance_ratio: float
    current_limited: bool
    ion_target_power_W: float
    see_sheath_power_W: float
    power_deposition_model: str
    fast_secondary_recapture_power_W: float
    fast_secondary_ir_power_W: float
    fast_secondary_bulk_power_W: float
    bulk_thermal_heating_power_W: float
    ir_thermal_heating_power_W: float
    see_heating_power_W: float
    other_heating_power_W: float
    plasma_potential_power_W: float
    absorbed_heating_power_W: float
    heating_ir_power_W: float
    heating_bulk_power_W: float
    see_heating_fraction_of_absorbed: float
    rarefaction_frequency_per_s: float
    rarefaction_ar_flux_ir_m3_s: float
    wall_loss_ir_ar_ion_m3_s: float
    wall_loss_ir_metal_ion_m3_s: float
    wall_loss_bulk_ar_ion_m3_s: float
    wall_loss_bulk_metal_ion_m3_s: float
    target_loss_ar_ion_ir_m3_s: float
    target_loss_metal_ion_ir_m3_s: float
    energy_loss_ir_W_m3: float
    energy_loss_bulk_W_m3: float
    energy_exchange_ir_W_m3: float
    metal_loss_bulk_neutral_m3_s: float
    metal_loss_bulk_ion_m3_s: float
    electron_particle_balance_residual_global_s: float
    argon_nuclei_balance_residual_global_s: float
    metal_nuclei_balance_residual_global_s: float
    electron_energy_balance_residual_global_W: float
    ionization_source_ir_m3_s: float
    ionization_source_bulk_m3_s: float
    electron_loss_ir_m3_s: float
    electron_loss_bulk_m3_s: float
    within_rates_validity: bool
    rate_coefficients_ir_m3_s: dict[str, float]
    rate_coefficients_bulk_m3_s: dict[str, float]
    cu_2d5_density_ir_m3: float = 0.0
    cu_2d3_density_ir_m3: float = 0.0
    cu_2p_density_ir_m3: float = 0.0
    cu_2d5_density_bulk_m3: float = 0.0
    cu_2d3_density_bulk_m3: float = 0.0
    cu_2p_density_bulk_m3: float = 0.0
    target_metal_ion_flux_fraction: float = 0.0
    metal_elastic_loss_ir_W_m3: float = 0.0
    metal_elastic_loss_bulk_W_m3: float = 0.0
    metal_energy_loss_ir_W_m3: float = 0.0
    metal_energy_loss_bulk_W_m3: float = 0.0
    wall_energy_loss_ir_W_m3: float = 0.0
    wall_energy_loss_bulk_W_m3: float = 0.0
    inelastic_energy_loss_ir_W_m3: float = 0.0
    inelastic_energy_loss_bulk_W_m3: float = 0.0
    elastic_energy_loss_ir_W_m3: float = 0.0
    elastic_energy_loss_bulk_W_m3: float = 0.0
    argon_refill_density_m3_s: float = 0.0
    argon_rarefaction_density_ir_m3_s: float = 0.0
    supply_voltage_V: float = 0.0
    series_resistor_loss_W: float = 0.0
    electrical_power_from_supply_W: float = 0.0
    circuit_kcl_relative_residual: float = 0.0
    circuit_voltage_residual_V: float = 0.0
    circuit_voltage_limited: bool = False
    gas_temperature_ir_K: float = 0.0
    gas_temperature_bulk_K: float = 0.0
    gas_internal_energy_density_ir_J_m3: float = 0.0
    gas_internal_energy_density_bulk_J_m3: float = 0.0
    gas_elastic_heating_ir_W_m3: float = 0.0
    gas_elastic_heating_bulk_W_m3: float = 0.0
    gas_wind_heating_ir_W_m3: float = 0.0
    gas_wall_loss_ir_W_m3: float = 0.0
    gas_wall_loss_bulk_W_m3: float = 0.0
    gas_energy_balance_residual_ir_W_m3: float = 0.0
    gas_energy_balance_residual_bulk_W_m3: float = 0.0
    ar_star_density_ir_m3: float = 0.0
    ar_star_density_bulk_m3: float = 0.0
    ar_star_ionization_source_ir_m3_s: float = 0.0
    ar_star_ionization_source_bulk_m3_s: float = 0.0
    ar_star_stepwise_source_ir_m3_s: float = 0.0
    ar_star_stepwise_source_bulk_m3_s: float = 0.0
    penning_source_ir_m3_s: float = 0.0
    penning_source_bulk_m3_s: float = 0.0
    hot_electron_energy_fraction_ir: float = 0.0
    hot_electron_energy_fraction_bulk: float = 0.0
    hot_electron_temperature_ir_eV: float = 0.0
    hot_electron_temperature_bulk_eV: float = 0.0
    cold_electron_temperature_ir_eV: float = 0.0
    cold_electron_temperature_bulk_eV: float = 0.0
    hot_electron_loss_fraction_ir: float = 0.0
    hot_electron_loss_fraction_bulk: float = 0.0

    def to_dict(self) -> dict[str, Any]:
        return dict(self.__dict__)


class HipimsIrmModel:
    """Reduced two-zone HiPIMS ionization-region model with periodic waveform."""

    def __init__(
        self,
        ar_rates: RateDataset,
        metal_rates: RateDataset,
        target: MetalTarget,
        params: IrmParameters,
        waveform: HipimsWaveform,
        *,
        low_te_metal_rates: RateDataset | None = None,
    ):
        if not isinstance(ar_rates, RateDataset):
            raise TypeError("ar_rates must be a RateDataset")
        if not isinstance(metal_rates, RateDataset):
            raise TypeError("metal_rates must be a RateDataset")
        if not isinstance(target, MetalTarget):
            raise TypeError("target must be a MetalTarget")
        if not isinstance(params, IrmParameters):
            raise TypeError("params must be IrmParameters")
        if not isinstance(waveform, HipimsWaveform):
            raise TypeError("waveform must be a HipimsWaveform")
        self.ar_rates = ar_rates
        self.metal_rates = metal_rates
        self.target = target
        self.params = params
        self.waveform = waveform

        self._neutral_species = canonical_species_id(target.neutral_species_id)
        self._ion_species = canonical_species_id(target.ion_species_id)
        if get_species_spec(self._neutral_species).charge != 0:
            raise ValueError("target neutral species must have zero charge")
        if get_species_spec(self._ion_species).charge != 1:
            raise ValueError("target ion species must have charge +1")

        self._ar_processes: dict[str, RateProcess] = {
            "elastic": self._require_process(ar_rates, params.elastic_process_id, "elastic_momentum_transfer"),
            "ionization": self._require_process(ar_rates, params.ionization_process_id, "ionization"),
            "excitation": self._require_process(ar_rates, params.excitation_process_id, "excitation_lumped"),
        }
        self._metal_ionization = self._require_process(
            metal_rates, target.ionization_process_id, "ionization"
        )
        self._metal_excitation: RateProcess | None = None
        excitation_id = target.excitation_process_id or f"{target.element.lower()}_excitation_lumped"
        if excitation_id in metal_rates.processes:
            self._metal_excitation = self._require_process(
                metal_rates, excitation_id, "excitation_lumped"
            )
        elif target.excitation_process_id is not None:
            raise ValueError(
                f"rate dataset {metal_rates.dataset_id!r} lacks explicitly requested metal excitation process "
                f"{target.excitation_process_id!r}"
            )
        self._metal_level_model = str(params.metal_level_model)
        base_names = (
            RESOLVED_CU_STATE_NAMES if self._metal_level_model == "resolved_cu" else IRM_STATE_NAMES
        )
        self._base_state_size = len(base_names)
        self._extension_slices: dict[str, slice] = {}
        extension_names: list[str] = []
        offset = self._base_state_size
        if params.couple_neutral_gas_dynamic:
            self._extension_slices["neutral_gas_energy"] = slice(offset, offset + 2)
            extension_names.extend(
                [
                    "ir_gas_internal_energy_density_J_m3",
                    "bulk_gas_internal_energy_density_J_m3",
                ]
            )
            offset += 2
        if params.couple_ar_star_penning:
            self._extension_slices["ar_star"] = slice(offset, offset + 2)
            extension_names.extend(
                [
                    "ir_ar_star_density_m3",
                    "bulk_ar_star_density_m3",
                ]
            )
            offset += 2
        if params.couple_two_group_electrons:
            self._extension_slices["two_group_hot"] = slice(offset, offset + 2)
            extension_names.extend(
                [
                    "ir_hot_electron_energy_density_J_m3",
                    "bulk_hot_electron_energy_density_J_m3",
                ]
            )
            offset += 2
        self._state_names = tuple(base_names) + tuple(extension_names)
        self._metal_level_processes: dict[str, RateProcess] = {}
        self._cu_radiative_decays_per_s: dict[str, float] = {}
        self._cu_deexcitation_fits: dict[str, Mapping[str, Any]] = {}
        self._cu_heavy_rates: dict[str, float] = {}
        self._cu_ar_star_penning_active = False
        self._low_te_tables: dict[str, Any] = {}
        self._low_te_extension_ready = False
        self._low_te_ionization_process = None
        self._cu_excitation_formulas: Mapping[str, Any] = {}
        self._low_te_mixing_anchor_m3_s = 0.0
        self._low_te_metal_rates = low_te_metal_rates
        if self._metal_level_model == "resolved_cu":
            if target.element != "Cu":
                raise ValueError("metal_level_model='resolved_cu' requires a Cu target")
            for key, pid in RESOLVED_CU_PROCESS_IDS.items():
                expected_kind = "stepwise_ionization" if key.startswith("step_") else "excitation_lumped"
                self._metal_level_processes[key] = self._require_process(metal_rates, pid, expected_kind)
            metadata = getattr(metal_rates, "metadata", {}) or {}
            radiative = metadata.get("radiative_decay_rates_per_s", {})
            if not isinstance(radiative, Mapping):
                raise ValueError("resolved Cu kinetics requires metal_rates.metadata['radiative_decay_rates_per_s']")
            required_radiative = (
                "cu_deexcitation_2p_to_ground_rad",
                "cu_deexcitation_2p_to_2d5",
                "cu_deexcitation_2p_to_2d3",
            )
            for key in required_radiative:
                value = radiative.get(key)
                if not isinstance(value, (int, float)) or not math.isfinite(float(value)) or float(value) <= 0.0:
                    raise ValueError(
                        f"resolved Cu kinetics requires positive radiative decay rate {key!r} in metal_rates.metadata"
                    )
                self._cu_radiative_decays_per_s[key] = float(value)
            deexcitation = metadata.get("deexcitation_cold_fits", {})
            if isinstance(deexcitation, Mapping):
                for key in ("cu_deexcitation_2d5_ground", "cu_deexcitation_2d3_ground", "cu_deexcitation_2p_ground"):
                    fit = deexcitation.get(key)
                    if isinstance(fit, Mapping):
                        self._cu_deexcitation_fits[key] = dict(fit)
            heavy_entries = metadata.get("heavy_particle_processes", [])
            if isinstance(heavy_entries, list):
                for entry in heavy_entries:
                    if isinstance(entry, Mapping) and "process_id" in entry and "rate_coefficient_m3_s" in entry:
                        self._cu_heavy_rates[str(entry["process_id"])] = float(entry["rate_coefficient_m3_s"])
            # The 10/16-state IRM has no Ar* population, so Ar* Penning cannot
            # be applied in-model without fabricating an Ar* density; record it
            # for audit while Ar+ charge transfer is applied explicitly.
            self._cu_ar_star_penning_active = False

        if params.low_te_collision_model == "cross_section_extension":
            if target.element != "Cu":
                raise ValueError("low_te_collision_model='cross_section_extension' currently supports Cu resolved kinetics only")
            if low_te_metal_rates is None:
                raise ValueError(
                    "low_te_collision_model='cross_section_extension' requires low_te_metal_rates with an ALADDIN Cu I cross-section ionization table"
                )
            try:
                ion_proc = low_te_metal_rates.process(target.ionization_process_id)
            except KeyError as exc:
                raise ValueError(
                    f"low_te_metal_rates lacks ionization process {target.ionization_process_id!r}"
                ) from exc
            if ion_proc.kind != "ionization" or ion_proc.rate_model != "cross_section":
                raise ValueError("low_te_metal_rates ionization process must be a cross-section ionization table")
            self._low_te_ionization_process = ion_proc
            formulas = (getattr(metal_rates, "metadata", {}) or {}).get("cross_section_formulas", {})
            if not isinstance(formulas, Mapping) or "eq3_metastable" not in formulas or "eq4_2p" not in formulas:
                raise ValueError("resolved Cu low-Te extension requires cross_section_formulas metadata (Eq.3/Eq.4)")
            self._cu_excitation_formulas = formulas
            self._low_te_mixing_anchor_m3_s = float(
                self._metal_level_processes["mix_2d5_2d3"].rate_at_temperature_m3_s(1.0)
            )

        self._energy_loss_eV = {
            "ar_ionization": self._ar_processes["ionization"].energy_loss_eV,
            "ar_excitation": self._ar_processes["excitation"].energy_loss_eV,
            "metal_ionization": self._metal_ionization.energy_loss_eV,
            "metal_excitation": (
                self._metal_excitation.energy_loss_eV if self._metal_excitation is not None else 0.0
            ),
        }
        self._metal_mass_kg = target.molar_mass_kg_mol / AVOGADRO_PER_MOL
        self._mass_ar = params.neutral_mass_kg
        self._alpha_elastic_ar = 2.0 * ELECTRON_MASS_KG / self._mass_ar
        self._bohm_ar = math.sqrt(ELEMENTARY_CHARGE_C / self._mass_ar)
        self._bohm_metal = math.sqrt(ELEMENTARY_CHARGE_C / self._metal_mass_kg)
        self._wall_prefactor_ir = (
            params.edge_to_center_ratio * params.effective_wall_loss_area_ir_m2 / params.volume_ir_m3
        )
        self._wall_prefactor_bulk = (
            params.edge_to_center_ratio
            * params.effective_wall_loss_area_bulk_m2
            / params.volume_bulk_m3
        )
        self._volume_ratio_ir_to_bulk = params.volume_ir_m3 / params.volume_bulk_m3
        self._ar_validity = _validity_bounds(ar_rates)
        self._metal_validity = _validity_bounds(metal_rates)
        # Build/caches rate tables lazily on first RHS evaluation.
        self._rate_tables: dict[str, tuple[np.ndarray, np.ndarray, PchipInterpolator]] = {}
        self.check_waveform(waveform)

    @staticmethod
    def _require_process(rates: RateDataset, process_id: str, expected_kind: str) -> RateProcess:
        try:
            process = rates.process(process_id)
        except KeyError as exc:
            raise ValueError(f"rate dataset {rates.dataset_id!r} lacks process {process_id!r}") from exc
        if process.kind != expected_kind:
            raise ValueError(
                f"process {process_id!r} has kind {process.kind!r}, expected {expected_kind!r}"
            )
        return process

    @property
    def state_size(self) -> int:
        return len(self._state_names)

    @property
    def state_names(self) -> tuple[str, ...]:
        return self._state_names

    # Solver coordinate transform: strictly positive base/phase-energy states
    # are log-transformed; the non-negative Ar* pool uses a shifted log with a
    # tiny floor; the hot-electron energy is integrated as a logistic energy
    # fraction of the total electron energy so 0 < w_hot < w is preserved by
    # construction instead of being clipped after the fact.
    AR_STAR_SOLVER_OFFSET_M3 = 1.0e-6
    TWO_GROUP_FRACTION_EPS = 1.0e-12

    @staticmethod
    def _sigmoid_clamped(value: float) -> float:
        x = float(value)
        if x >= 0.0:
            ratio = math.exp(-x) if x < 700.0 else 0.0
            return min(1.0 / (1.0 + ratio), 1.0 - HipimsIrmModel.TWO_GROUP_FRACTION_EPS)
        ratio = math.exp(x) if x > -700.0 else 0.0
        return max(ratio / (1.0 + ratio), HipimsIrmModel.TWO_GROUP_FRACTION_EPS)

    def encode_solver_state(self, y) -> np.ndarray:
        arr = np.asarray(y, dtype=float).reshape(-1)
        if arr.size != self.state_size:
            raise ValueError(f"state must have length {self.state_size}; got {arr.size}")
        z = np.log(np.maximum(arr, 1.0e-300))
        star_slice = self._extension_slices.get("ar_star")
        if star_slice is not None:
            z[star_slice] = np.log(
                np.maximum(arr[star_slice], 0.0) + self.AR_STAR_SOLVER_OFFSET_M3
            )
        hot_slice = self._extension_slices.get("two_group_hot")
        if hot_slice is not None:
            for offset, parent in zip(range(hot_slice.start, hot_slice.stop), (4, 9)):
                w = max(float(arr[parent]), 1.0e-300)
                frac = min(
                    max(float(arr[offset]) / w, self.TWO_GROUP_FRACTION_EPS),
                    1.0 - self.TWO_GROUP_FRACTION_EPS,
                )
                z[offset] = math.log(frac / (1.0 - frac))
        return z

    def decode_solver_state(self, z) -> np.ndarray:
        zarr = np.asarray(z, dtype=float).reshape(-1)
        if zarr.size != self.state_size:
            raise ValueError(f"solver state must have length {self.state_size}; got {zarr.size}")
        zc = np.clip(zarr, -700.0, 700.0)
        y = np.exp(zc)
        star_slice = self._extension_slices.get("ar_star")
        if star_slice is not None:
            y[star_slice] = np.maximum(
                np.exp(zc[star_slice]) - self.AR_STAR_SOLVER_OFFSET_M3, 0.0
            )
        hot_slice = self._extension_slices.get("two_group_hot")
        if hot_slice is not None:
            for offset, parent in zip(range(hot_slice.start, hot_slice.stop), (4, 9)):
                frac = self._sigmoid_clamped(float(zc[offset]))
                y[offset] = frac * max(float(y[parent]), 1.0e-300)
        return y

    def decode_solver_state_matrix(self, z_states) -> np.ndarray:
        arr = np.asarray(z_states, dtype=float)
        if arr.ndim == 1:
            return self.decode_solver_state(arr).reshape(-1, 1)
        if arr.ndim != 2 or arr.shape[0] != self.state_size:
            raise ValueError("z_states must have shape (state_size, n_points)")
        return np.vstack([self.decode_solver_state(arr[:, i]) for i in range(arr.shape[1])])

    def solver_state_derivative(self, z_state, y, f) -> np.ndarray:
        y_arr = np.asarray(y, dtype=float).reshape(-1)
        f_arr = np.asarray(f, dtype=float).reshape(-1)
        safe_y = np.maximum(y_arr, 1.0e-300)
        star_slice = self._extension_slices.get("ar_star")
        if star_slice is not None:
            # Ar* may be exactly zero in the physical state; avoid evaluating
            # the unused logarithmic derivative before overriding the slice.
            safe_y[star_slice] = 1.0
        hot_slice = self._extension_slices.get("two_group_hot")
        if hot_slice is not None:
            safe_y[hot_slice] = 1.0
        dz = f_arr / safe_y
        if star_slice is not None:
            dz[star_slice] = f_arr[star_slice] / (
                y_arr[star_slice] + self.AR_STAR_SOLVER_OFFSET_M3
            )
        if hot_slice is not None:
            for offset, parent in zip(range(hot_slice.start, hot_slice.stop), (4, 9)):
                w = max(float(y_arr[parent]), 1.0e-300)
                frac = min(
                    max(float(y_arr[offset]) / w, self.TWO_GROUP_FRACTION_EPS),
                    1.0 - self.TWO_GROUP_FRACTION_EPS,
                )
                dz[offset] = (f_arr[offset] - frac * f_arr[parent]) / (
                    w * frac * (1.0 - frac)
                )
        return dz

    def solver_transform_signature(self) -> dict[str, object]:
        """Versioned description of the solver-state transform used by the period solver."""
        star_slice = self._extension_slices.get("ar_star")
        hot_slice = self._extension_slices.get("two_group_hot")
        return {
            "name": "phase16a_hybrid_solver_state_transform",
            "version": "1.0.0",
            "ar_star_shifted_log": star_slice is not None,
            "ar_star_offset_m3": float(self.AR_STAR_SOLVER_OFFSET_M3) if star_slice is not None else None,
            "two_group_logistic_fraction": hot_slice is not None,
            "two_group_fraction_eps": (
                float(self.TWO_GROUP_FRACTION_EPS) if hot_slice is not None else None
            ),
            "two_group_group_resolved_collision_rates": hot_slice is not None,
        }

    def log_state_change(self, y_start, y_end) -> float:
        """Max log-state change for periodic convergence checks.

        Trace extensions (resolved Cu excited levels, Ar* and hot-electron
        energy partition) decay far below their parent inventory; they use a
        negligible relative floor (1e-12 of the local parent) so log convergence
        is governed by the main discharge states.  Legacy 10-state mode is
        unchanged.
        """
        a = np.asarray(y_start, dtype=float)
        b = np.asarray(y_end, dtype=float)
        diff = np.zeros_like(a)
        positive = (a > 0.0) & (b > 0.0)
        diff[positive] = np.abs(np.log(b[positive] / a[positive]))
        if self._metal_level_model == "resolved_cu":
            floor_ir = 1.0e-12 * max(float(a[2] + a[3] + a[10] + a[11]), 1.0)
            floor_b = 1.0e-12 * max(float(a[7] + a[8] + a[12] + a[13]), 1.0)
            floors = np.array([floor_ir, floor_ir, floor_b, floor_b], dtype=float)
            extra_start = np.maximum(a[10:14], 0.0) + floors
            extra_end = np.maximum(b[10:14], 0.0) + floors
            diff[10:14] = np.abs(np.log(extra_end / extra_start))
        star_slice = self._extension_slices.get("ar_star")
        if star_slice is not None:
            floor_ir = 1.0e-12 * max(float(a[1] + a[3]), 1.0)
            floor_b = 1.0e-12 * max(float(a[6] + a[8]), 1.0)
            floors = np.array([floor_ir, floor_b], dtype=float)
            star_start = np.maximum(a[star_slice], 0.0) + floors
            star_end = np.maximum(b[star_slice], 0.0) + floors
            diff[star_slice] = np.abs(np.log(star_end / star_start))
        hot_slice = self._extension_slices.get("two_group_hot")
        if hot_slice is not None:
            floor_ir = 1.0e-12 * max(float(a[4]), 1.0)
            floor_b = 1.0e-12 * max(float(a[9]), 1.0)
            floors = np.array([floor_ir, floor_b], dtype=float)
            hot_start = np.maximum(a[hot_slice], 1.0e-300) + floors
            hot_end = np.maximum(b[hot_slice], 1.0e-300) + floors
            diff[hot_slice] = np.abs(np.log(hot_end / hot_start))
        return float(np.max(diff))

    def global_totals(self, y) -> np.ndarray:
        """Volume-weighted global conserved inventories [electrons, Ar, metal, energy]."""
        values = np.asarray(self._unpack(y), dtype=float)
        p = self.params
        v_ir, v_b = p.volume_ir_m3, p.volume_bulk_m3
        if self._metal_level_model == "resolved_cu":
            n1_ir, n2_ir, n1_b, n2_b = values[10:14]
        else:
            n1_ir = n2_ir = n1_b = n2_b = 0.0
        star_slice = self._extension_slices.get("ar_star")
        if star_slice is not None:
            star_ir, star_b = values[star_slice]
        else:
            star_ir = star_b = 0.0
        return np.array(
            [
                v_ir * (values[1] + values[3]) + v_b * (values[6] + values[8]),
                v_ir * (values[0] + values[1] + star_ir) + v_b * (values[5] + values[6] + star_b),
                v_ir * (values[2] + n1_ir + n2_ir + values[3])
                + v_b * (values[7] + n1_b + n2_b + values[8]),
                v_ir * values[4] + v_b * values[9],
            ],
            dtype=float,
        )

    @property
    def zone_ids(self) -> tuple[str, str]:
        return IRM_ZONE_IDS

    @property
    def published_rates_validity_electron_temperature_eV(self) -> tuple[float, float] | None:
        bounds = [b for b in (self._ar_validity, self._metal_validity) if b is not None]
        if not bounds:
            return None
        return max(b[0] for b in bounds), min(b[1] for b in bounds)

    @property
    def rates_validity_electron_temperature_eV(self) -> tuple[float, float] | None:
        bounds = [b for b in (self._ar_validity, self._metal_validity) if b is not None]
        if not bounds:
            return None
        upper = min(b[1] for b in bounds)
        if self.params.low_te_collision_model == "cross_section_extension":
            return min(float(self.params.low_te_extension_floor_eV), upper), upper
        return max(b[0] for b in bounds), upper

    @staticmethod
    def _safe_detailed_balance(k_up: float, factor: float, delta_eV: float, te: float) -> float:
        if k_up <= 0.0:
            return 0.0
        try:
            log_rate = math.log(k_up) + math.log(factor) + delta_eV / te
        except ValueError:
            return 0.0
        if log_rate > 700.0:
            return math.exp(700.0)
        return float(math.exp(log_rate))

    def _ensure_low_te_tables(self) -> None:
        if self._low_te_extension_ready:
            return
        from scipy.interpolate import PchipInterpolator
        from pvdplasmatwin.data.cu_kinetics import (
            cu_excitation_formula_rates,
            low_te_mixing_rate_from_step_model,
            threshold_scaled_ionization_rate,
        )
        from pvdplasmatwin.data.rates import maxwellian_rate_coefficient

        floor = float(self.params.low_te_extension_floor_eV)
        tables: dict[str, Any] = {}
        # Ar cross-section integration below the 0.03 eV tabulated floor
        ar_lo = max(floor, 1.0e-4)
        ar_hi = max(ar_lo * 1.0001, float(self._ar_validity[0]) if self._ar_validity else 0.03)
        ar_grid = np.geomspace(ar_lo, ar_hi, 36)
        if ar_hi > ar_lo:
            for key, name in (("ar_elastic", "elastic"), ("ar_ionization", "ionization"), ("ar_excitation", "excitation")):
                vals = []
                with warnings_ctx():
                    for te in ar_grid:
                        vals.append(max(maxwellian_rate_coefficient(self._ar_processes[name], float(te), n_points=self.params.eedf_n_points), 0.0))
                tables[f"{key}_low"] = PchipInterpolator(ar_grid, np.asarray(vals, dtype=float), extrapolate=False)
            tables["ar_low_grid_bounds"] = (float(ar_grid[0]), float(ar_grid[-1]))
        # Cu cross-section / formula integration below the Table 1 validity edge (1 eV)
        cu_grid = np.geomspace(floor, 1.0, 60)
        k01, k02, k03, k_lump = [], [], [], []
        ion, step5, step3, step_p, mix12 = [], [], [], [], []
        with warnings_ctx():
            for te in cu_grid:
                fr = cu_excitation_formula_rates(self._cu_excitation_formulas, float(te))
                k01.append(fr["k01"])
                k02.append(fr["k02"])
                k03.append(fr["k03"])
                k_lump.append(fr["k_excitation_lumped"])
                ion.append(max(maxwellian_rate_coefficient(
                    self._low_te_ionization_process, float(te), n_points=self.params.eedf_n_points,
                    e_max_eV=max(60.0, 40.0 * float(te)),
                ), 0.0))
                step5.append(threshold_scaled_ionization_rate(self._low_te_ionization_process, float(te), 6.34))
                step3.append(threshold_scaled_ionization_rate(self._low_te_ionization_process, float(te), 6.04))
                step_p.append(threshold_scaled_ionization_rate(self._low_te_ionization_process, float(te), 3.94))
                mix12.append(low_te_mixing_rate_from_step_model(self._low_te_mixing_anchor_m3_s, float(te)))
        for key, vals in (
            ("cu_k01", k01), ("cu_k02", k02), ("cu_k03", k03), ("cu_k_lumped", k_lump),
            ("cu_ionization", ion), ("cu_step_2d5", step5), ("cu_step_2d3", step3),
            ("cu_step_2p", step_p), ("cu_mix12", mix12),
        ):
            tables[f"{key}_low"] = PchipInterpolator(cu_grid, np.maximum(np.asarray(vals, dtype=float), 0.0), extrapolate=False)
        tables["cu_low_grid_bounds"] = (float(cu_grid[0]), float(cu_grid[-1]))
        self._low_te_tables = tables
        self._low_te_extension_ready = True

    def _low_te_value(self, key: str, te: float) -> float:
        self._ensure_low_te_tables()
        table = self._low_te_tables.get(f"{key}_low")
        if table is None:
            return 0.0
        grid_bounds = self._low_te_tables.get("cu_low_grid_bounds" if key.startswith("cu_") else "ar_low_grid_bounds")
        if grid_bounds is None:
            return 0.0
        lo, hi = grid_bounds
        if te < lo:
            return max(float(table(lo)), 0.0)
        if te > hi:
            return max(float(table(hi)), 0.0)
        return max(float(table(te)), 0.0)

    def check_waveform(self, waveform: HipimsWaveform | None = None) -> None:
        wf = self.waveform if waveform is None else waveform
        if not isinstance(wf, HipimsWaveform):
            raise TypeError("waveform must be a HipimsWaveform")
        v = wf.voltage_V
        i = wf.current_A
        p = self.params
        e_i = np.where(v < 0.0, p.plasma_potential_V - v, 0.0)
        active = i > 0.0
        if np.any(active & (v >= 0.0)):
            raise ValueError(
                "waveform current_A > 0 requires negative target voltage relative to ground "
                "(voltage_V < 0) at every active sample"
            )
        if np.any(active & (e_i <= 0.0)):
            raise ValueError(
                "waveform current_A > 0 requires finite positive ion impact energy "
                "E_i = plasma_potential_V - voltage_V"
            )
        if np.any(active & (~np.isfinite(e_i))):
            raise ValueError("waveform ion impact energy must be finite")

    def _tables(self) -> dict[str, tuple[np.ndarray, np.ndarray, PchipInterpolator]]:
        if not self._rate_tables:
            p = self.params
            self._rate_tables = {
                "ar_elastic": _rate_table(
                    self.ar_rates.dataset_id,
                    self._ar_processes["elastic"],
                    n_points=p.rate_table_points,
                    te_min=p.rate_table_te_min_eV,
                    te_max=p.rate_table_te_max_eV,
                ),
                "ar_ionization": _rate_table(
                    self.ar_rates.dataset_id,
                    self._ar_processes["ionization"],
                    n_points=p.rate_table_points,
                    te_min=p.rate_table_te_min_eV,
                    te_max=p.rate_table_te_max_eV,
                ),
                "ar_excitation": _rate_table(
                    self.ar_rates.dataset_id,
                    self._ar_processes["excitation"],
                    n_points=p.rate_table_points,
                    te_min=p.rate_table_te_min_eV,
                    te_max=p.rate_table_te_max_eV,
                ),
                "metal_ionization": _rate_table(
                    self.metal_rates.dataset_id,
                    self._metal_ionization,
                    n_points=p.rate_table_points,
                    te_min=p.rate_table_te_min_eV,
                    te_max=p.rate_table_te_max_eV,
                ),
            }
            if self._metal_excitation is not None:
                self._rate_tables["metal_excitation"] = _rate_table(
                    self.metal_rates.dataset_id,
                    self._metal_excitation,
                    n_points=p.rate_table_points,
                    te_min=p.rate_table_te_min_eV,
                    te_max=p.rate_table_te_max_eV,
                )
            if self._metal_level_model == "resolved_cu":
                for key, process in self._metal_level_processes.items():
                    self._rate_tables[f"metal_cu_{key}"] = _rate_table(
                        self.metal_rates.dataset_id,
                        process,
                        n_points=p.rate_table_points,
                        te_min=p.rate_table_te_min_eV,
                        te_max=p.rate_table_te_max_eV,
                    )
        return self._rate_tables

    def _rate_value(self, name: str, te: float) -> float:
        if self.params.low_te_collision_model == "cross_section_extension":
            if name in ("ar_elastic", "ar_ionization", "ar_excitation"):
                ar_lo = float(self._ar_validity[0]) if self._ar_validity is not None else 0.03
                if te < ar_lo:
                    return self._low_te_value(name, te)
            if self.target.element == "Cu" and te < 1.0:
                mapping = {
                    "metal_ionization": "cu_ionization",
                    "metal_cu_exc_2d5": "cu_k01",
                    "metal_cu_exc_2d3": "cu_k02",
                    "metal_cu_exc_2p": "cu_k03",
                    "metal_cu_step_2d5": "cu_step_2d5",
                    "metal_cu_step_2d3": "cu_step_2d3",
                    "metal_cu_step_2p": "cu_step_2p",
                    "metal_cu_mix_2d5_2d3": "cu_mix12",
                    "metal_excitation": "cu_k_lumped",
                }
                if name in mapping:
                    return self._low_te_value(mapping[name], te)
        table = self._tables()[name]
        grid, _, interp = table
        if grid[0] <= te <= grid[-1]:
            value = float(interp(te))
            return max(value, 0.0)
        if te < grid[0]:
            # Cold limit: electron-neutral rates are negligible below the table floor.
            return 0.0
        process = {
            "ar_elastic": self._ar_processes["elastic"],
            "ar_ionization": self._ar_processes["ionization"],
            "ar_excitation": self._ar_processes["excitation"],
            "metal_ionization": self._metal_ionization,
            "metal_excitation": self._metal_excitation,
        }.get(name)
        if process is None and name.startswith("metal_cu_"):
            process = self._metal_level_processes.get(name[len("metal_cu_"):])
        if process is None:
            return 0.0
        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RateIntegrationWarning)
            return max(
                maxwellian_rate_coefficient(process, te, n_points=self.params.eedf_n_points),
                0.0,
            )

    def rate_coefficients(self, electron_temperature_eV: float) -> dict[str, float]:
        te = float(electron_temperature_eV)
        if not math.isfinite(te) or te <= 0.0:
            raise ValueError("electron_temperature_eV must be finite and > 0")
        names = ["ar_elastic", "ar_ionization", "ar_excitation", "metal_ionization"]
        if self._metal_excitation is not None:
            names.append("metal_excitation")
        if self._metal_level_model == "resolved_cu":
            names.extend(f"metal_cu_{key}" for key in self._metal_level_processes)
        return {name: self._rate_value(name, te) for name in names}

    def _rates_direct(self, te: float) -> dict[str, float]:
        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RateIntegrationWarning)
            n_points = self.params.eedf_n_points
            values = {
                "ar_elastic": maxwellian_rate_coefficient(self._ar_processes["elastic"], te, n_points=n_points),
                "ar_ionization": maxwellian_rate_coefficient(self._ar_processes["ionization"], te, n_points=n_points),
                "ar_excitation": maxwellian_rate_coefficient(self._ar_processes["excitation"], te, n_points=n_points),
                "metal_ionization": maxwellian_rate_coefficient(self._metal_ionization, te, n_points=n_points),
            }
            if self._metal_excitation is not None:
                values["metal_excitation"] = maxwellian_rate_coefficient(
                    self._metal_excitation, te, n_points=n_points
                )
            return values

    def electrical_terms(
        self, voltage_V: float, current_A: float, *, metal_ion_fraction: float = 0.0
    ) -> dict[str, float]:
        """Mode-B waveform electrical partition at one time.

        ``metal_ion_fraction`` is the target-incident metal-ion fraction used for
        the composition-weighted SEE yield; the Ar+anchored yield is not silently
        applied unchanged to a metal-ion-dominated flux.
        """
        p = self.params
        target = self.target
        v = float(voltage_V)
        i = float(current_A)
        if not (math.isfinite(v) and math.isfinite(i)):
            raise ValueError("voltage_V and current_A must be finite")
        if i < 0.0:
            raise ValueError("current_A must be >= 0")
        if i > 0.0:
            if v >= 0.0:
                raise ValueError(
                    "current_A > 0 requires negative target voltage relative to ground (voltage_V < 0)"
                )
            impact = ion_impact_energy_eV(v, p.plasma_potential_V)
            if impact <= 0.0:
                raise ValueError("current_A > 0 requires positive ion impact energy plasma_potential_V - voltage_V")
        else:
            impact = max(0.0, -v) + p.plasma_potential_V if v < 0.0 else 0.0
        if impact > 0.0:
            gamma, gamma_info = target.effective_secondary_electron_yield(impact, metal_ion_fraction)
        else:
            gamma, gamma_info = 0.0, {
                "argon_ion_yield": 0.0,
                "self_ion_yield": 0.0,
                "metal_ion_fraction": float(metal_ion_fraction),
                "self_ion_see_assumption": (
                    "explicit_self_ion_see_ratio"
                    if target.self_see_yield_ratio is not None
                    else "self_ion_see_assumed_equal_to_Ar_plus_unverified"
                ),
                "see_projectile_species": target.see_projectile_species,
                "self_see_note": target.self_see_note,
            }
        y_ar = target.sputter_yield(impact) if impact > 0.0 else 0.0
        gamma = float(min(max(gamma, 0.0), 1.0e6))
        target_flux = i / (ELEMENTARY_CHARGE_C * p.target_area_m2 * (1.0 + gamma)) if i > 0.0 else 0.0
        r_t = (p.target_area_m2 / p.volume_ir_m3) * target_flux
        p_elec = abs(v) * i
        p_plasma_pot = p.plasma_potential_V * i
        p_sheath_total = i * impact
        ion_current_fraction = 1.0 / (1.0 + gamma)
        see_current_fraction = gamma / (1.0 + gamma)
        p_ion_target = p_sheath_total * ion_current_fraction
        p_see_sheath = p_sheath_total * see_current_fraction
        # Only the target-voltage part of the sheath energy is supplied by the
        # external electrical source; the V_plasma part is an internal potential
        # exchange.  Using the external SEE channel prevents P_abs > P_elec at
        # low target voltage/high plasma potential while reducing exactly to the
        # old formula when V_plasma = 0.
        p_ion_target_ext = p_elec * ion_current_fraction
        p_see_sheath_ext = p_elec * see_current_fraction
        p_plasma_pot_ion = p.plasma_potential_V * i * ion_current_fraction
        p_plasma_pot_see = p.plasma_potential_V * i * see_current_fraction
        two_channel = p.power_deposition_model == "two_channel"
        recapture_fraction = p.fast_secondary_recapture_fraction if two_channel else 0.0
        fast_bulk_fraction = p.fast_secondary_bulk_fraction if two_channel else 0.0
        p_see_available = (1.0 - recapture_fraction) * p.see_heating_efficiency * p_see_sheath_ext
        p_see_recapture = recapture_fraction * p_see_sheath_ext
        p_other_e = p.other_heating_efficiency * (p_elec - p_see_sheath_ext)
        p_see_e = p_see_available
        p_abs = p_see_e + p_other_e
        p_fast_ir = (1.0 - fast_bulk_fraction) * p_see_e
        p_fast_bulk = fast_bulk_fraction * p_see_e
        p_other_ir = p.other_heating_ir_fraction * p_other_e
        p_other_bulk = (1.0 - p.other_heating_ir_fraction) * p_other_e
        p_in_ir = p_fast_ir + p_other_ir
        p_in_bulk = p_fast_bulk + p_other_bulk
        # Small negative from round-off is clamped only for diagnostics; identities are exact below.
        return {
            "voltage_V": v,
            "current_A": i,
            "ion_impact_energy_eV": impact,
            "secondary_electron_yield": gamma,
            "see_metadata": gamma_info,
            "see_self_ion_assumption": gamma_info["self_ion_see_assumption"],
            "sputter_yield_ar": y_ar,
            "target_ion_flux_m2_s": target_flux,
            "target_ion_loss_per_volume_ir_m3_s": r_t,
            "electrical_power_W": p_elec,
            "ion_target_power_W": p_ion_target,
            "see_sheath_power_W": p_see_sheath,
            "ion_target_external_power_W": p_ion_target_ext,
            "see_sheath_external_power_W": p_see_sheath_ext,
            "plasma_potential_power_W": p_plasma_pot,
            "plasma_potential_ion_power_W": p_plasma_pot_ion,
            "plasma_potential_see_power_W": p_plasma_pot_see,
            "power_deposition_model": p.power_deposition_model,
            "fast_secondary_recapture_fraction": recapture_fraction,
            "fast_secondary_bulk_fraction": fast_bulk_fraction,
            "fast_secondary_recapture_power_W": p_see_recapture,
            "fast_secondary_ir_power_W": p_fast_ir,
            "fast_secondary_bulk_power_W": p_fast_bulk,
            "bulk_thermal_heating_power_W": p_other_bulk,
            "ir_thermal_heating_power_W": p_other_ir,
            "see_heating_power_W": p_see_e,
            "other_heating_power_W": p_other_e,
            "absorbed_heating_power_W": p_abs,
            "heating_ir_power_W": p_in_ir,
            "heating_bulk_power_W": p_in_bulk,
            "see_heating_fraction_of_absorbed": (p_see_e / p_abs) if p_abs > 0.0 else 0.0,
        }

    def _unpack(self, y) -> tuple[float, ...]:
        arr = np.asarray(y, dtype=float)
        if arr.ndim != 1 or arr.size != self.state_size:
            raise ValueError(f"state must be a 1-D vector of length {self.state_size}; got shape {arr.shape}")
        if not np.all(np.isfinite(arr)):
            names = self.state_names
            bad = [
                f"{names[i] if i < len(names) else f'component_{i}'}={arr[i]}"
                for i in range(arr.size) if not np.isfinite(arr[i])
            ]
            raise ValueError("state must contain only finite values: " + ", ".join(bad))
        values = tuple(float(v) for v in arr)
        n_g_ir, n_iA_ir, n_m_ir, n_iM_ir, w_ir = values[:5]
        n_g_b, n_iA_b, n_m_b, n_iM_b, w_b = values[5:10]
        if n_g_ir <= 0.0 or w_ir <= 0.0 or n_g_b <= 0.0 or w_b <= 0.0:
            raise ValueError(
                "state outside physical domain: ground Ar densities and electron energy "
                "densities must be strictly positive in both zones"
            )
        if n_iA_ir < 0.0 or n_m_ir < 0.0 or n_iM_ir < 0.0:
            raise ValueError("IR ion and metal neutral densities must be non-negative")
        if n_iA_b < 0.0 or n_m_b < 0.0 or n_iM_b < 0.0:
            raise ValueError("bulk ion and metal neutral densities must be non-negative")
        if n_iA_ir + n_iM_ir <= 0.0 or n_iA_b + n_iM_b <= 0.0:
            raise ValueError("electron density must be strictly positive in both zones")
        if self._metal_level_model == "resolved_cu":
            if any(v < 0.0 for v in values[10:14]):
                raise ValueError("resolved Cu excited-state densities must be non-negative")
        gas_slice = self._extension_slices.get("neutral_gas_energy")
        if gas_slice is not None:
            if any(v <= 0.0 for v in values[gas_slice]):
                raise ValueError("dynamic neutral-gas internal energy densities must be positive")
        star_slice = self._extension_slices.get("ar_star")
        if star_slice is not None:
            if any(v < 0.0 for v in values[star_slice]):
                raise ValueError("dynamic Ar* densities must be non-negative")
        hot_slice = self._extension_slices.get("two_group_hot")
        if hot_slice is not None:
            hot_ir, hot_b = values[hot_slice]
            if hot_ir <= 0.0 or hot_b <= 0.0:
                raise ValueError("two-group hot electron energy densities must be strictly positive")
            if hot_ir >= w_ir or hot_b >= w_b:
                raise ValueError(
                    "two-group hot electron energy density must lie strictly between 0 and "
                    "the total electron energy density (cold group energy must stay positive)"
                )
        return values

    def state_quantities(self, y) -> dict[str, Any]:
        values = self._unpack(y)
        n_g_ir, n_iA_ir, n_m_ir, n_iM_ir, w_ir, n_g_b, n_iA_b, n_m_b, n_iM_b, w_b = values[:10]
        if self._metal_level_model == "resolved_cu":
            n1_ir, n2_ir, n1_b, n2_b = values[10:14]
        else:
            n1_ir = n2_ir = n1_b = n2_b = 0.0
        n3_ir = n3_b = 0.0
        n_e_ir = n_iA_ir + n_iM_ir
        n_e_b = n_iA_b + n_iM_b
        te_ir = _TE_FROM_W_FACTOR * w_ir / n_e_ir
        te_b = _TE_FROM_W_FACTOR * w_b / n_e_b
        total_metal_ir = n_m_ir + n1_ir + n2_ir + n3_ir + n_iM_ir
        total_metal_b = n_m_b + n1_b + n2_b + n3_b + n_iM_b
        gas_slice = self._extension_slices.get("neutral_gas_energy")
        star_slice = self._extension_slices.get("ar_star")
        hot_slice = self._extension_slices.get("two_group_hot")
        star_ir, star_b = values[star_slice] if star_slice is not None else (0.0, 0.0)
        quantities: dict[str, Any] = {
            "n_e_ir": n_e_ir,
            "n_e_bulk": n_e_b,
            "electron_density_m3": np.array([n_e_ir, n_e_b], dtype=float),
            "Te_ir_eV": te_ir,
            "Te_bulk_eV": te_b,
            "electron_temperature_eV": np.array([te_ir, te_b], dtype=float),
            "mean_electron_energy_eV": np.array([1.5 * te_ir, 1.5 * te_b], dtype=float),
            "ground_ar_density_m3": np.array([n_g_ir, n_g_b], dtype=float),
            "ar_ion_density_m3": np.array([n_iA_ir, n_iA_b], dtype=float),
            "ar_star_density_m3": np.array([star_ir, star_b], dtype=float),
            "metal_neutral_density_m3": np.array([n_m_ir, n_m_b], dtype=float),
            "metal_ion_density_m3": np.array([n_iM_ir, n_iM_b], dtype=float),
            "cu_2d5_density_m3": np.array([n1_ir, n1_b], dtype=float),
            "cu_2d3_density_m3": np.array([n2_ir, n2_b], dtype=float),
            "cu_2p_density_m3": np.array([n3_ir, n3_b], dtype=float),
            "electron_energy_density_J_m3": np.array([w_ir, w_b], dtype=float),
            "total_ar_density_m3": np.array(
                [n_g_ir + n_iA_ir + star_ir, n_g_b + n_iA_b + star_b], dtype=float
            ),
            "total_metal_density_m3": np.array([total_metal_ir, total_metal_b], dtype=float),
            "metal_ion_fraction": np.array([n_iM_ir / n_e_ir, n_iM_b / n_e_b], dtype=float),
            "total_metal_neutral_density_m3": np.array(
                [n_m_ir + n1_ir + n2_ir + n3_ir, n_m_b + n1_b + n2_b + n3_b], dtype=float
            ),
        }
        if gas_slice is not None:
            e_g_ir, e_g_b = values[gas_slice]
            t_g_ir = 2.0 * e_g_ir / (3.0 * n_g_ir * KB_J_PER_K)
            t_g_b = 2.0 * e_g_b / (3.0 * n_g_b * KB_J_PER_K)
            quantities.update(
                {
                    "gas_internal_energy_density_J_m3": np.array([e_g_ir, e_g_b], dtype=float),
                    "gas_temperature_K": np.array([t_g_ir, t_g_b], dtype=float),
                }
            )
        if hot_slice is not None:
            hot_ir, hot_b = values[hot_slice]
            f_hot = self.params.two_group_hot_fraction
            n_hot_ir = f_hot * n_e_ir
            n_hot_b = f_hot * n_e_b
            n_cold_ir = n_e_ir - n_hot_ir
            n_cold_b = n_e_b - n_hot_b
            w_cold_ir = max(w_ir - hot_ir, 0.0)
            w_cold_b = max(w_b - hot_b, 0.0)
            te_hot_ir = _TE_FROM_W_FACTOR * hot_ir / n_hot_ir
            te_hot_b = _TE_FROM_W_FACTOR * hot_b / n_hot_b
            te_cold_ir = _TE_FROM_W_FACTOR * w_cold_ir / n_cold_ir
            te_cold_b = _TE_FROM_W_FACTOR * w_cold_b / n_cold_b
            quantities.update(
                {
                    "hot_electron_energy_density_J_m3": np.array([hot_ir, hot_b], dtype=float),
                    "hot_electron_temperature_eV": np.array([te_hot_ir, te_hot_b], dtype=float),
                    "cold_electron_temperature_eV": np.array([te_cold_ir, te_cold_b], dtype=float),
                    "hot_electron_density_m3": np.array([n_hot_ir, n_hot_b], dtype=float),
                }
            )
        return quantities

    def effective_target_current(
        self,
        voltage_V: float,
        current_A: float,
        *,
        n_iA_ir: float,
        n_iM_ir: float,
        te_ir: float,
        metal_ion_fraction: float | None = None,
    ) -> tuple[float, float, float]:
        """Return (effective target current, Bohm supply current, gamma_eff).

        In ``imposed`` mode the waveform current is used unchanged (legacy
        regression behavior).  In ``bohm_limited`` mode the target particle
        loss cannot exceed the Bohm ion flux that the plasma state can deliver
        to the target; current above that supply is clipped and flagged by the
        caller as current-limited rather than draining the plasma unphysically.
        """
        current = float(current_A)
        if metal_ion_fraction is None:
            total = float(n_iA_ir) + float(n_iM_ir)
            frac_m = float(n_iM_ir) / total if total > 0.0 else 0.0
        else:
            frac_m = float(metal_ion_fraction)
        p = self.params
        v = float(voltage_V)
        if p.current_closure == "predicted":
            # Voltage-controlled prediction is active whenever the applied
            # voltage is negative (not gated on the reference current waveform).
            if v >= 0.0:
                return 0.0, 0.0, 0.0
            probe_current = current if current > 0.0 else 1.0e-9
            probe = self.electrical_terms(v, probe_current, metal_ion_fraction=frac_m)
            gamma = float(probe["secondary_electron_yield"])
            u_b = math.sqrt(max(float(te_ir), 0.0))
            bohm_flux = p.target_edge_to_center_ratio * u_b * (
                float(n_iA_ir) * self._bohm_ar + float(n_iM_ir) * self._bohm_metal
            )
            supply = ELEMENTARY_CHARGE_C * p.target_area_m2 * (1.0 + gamma) * bohm_flux
            return float(max(supply, 0.0)), float(supply), gamma
        if current <= 0.0:
            # No active waveform sample: no target current in any closure.
            return 0.0, 0.0, 0.0
        probe = self.electrical_terms(v, current, metal_ion_fraction=frac_m)
        gamma = float(probe["secondary_electron_yield"])
        u_b = math.sqrt(max(float(te_ir), 0.0))
        bohm_flux = p.target_edge_to_center_ratio * u_b * (
            float(n_iA_ir) * self._bohm_ar + float(n_iM_ir) * self._bohm_metal
        )
        supply = ELEMENTARY_CHARGE_C * p.target_area_m2 * (1.0 + gamma) * bohm_flux
        if p.current_closure == "bohm_limited":
            effective = min(current, max(supply, 0.0))
        else:
            effective = current
        return float(effective), float(supply), gamma

    def _evaluate(self, t: float, *args) -> dict[str, Any]:
        p = self.params
        e = ELEMENTARY_CHARGE_C
        values = tuple(float(v) for v in args)
        if len(values) != self.state_size:
            raise ValueError(f"IRM expects {self.state_size} state values; got {len(values)}")
        n_g_ir, n_iA_ir, n_m_ir, n_iM_ir, w_ir, n_g_b, n_iA_b, n_m_b, n_iM_b, w_b = values[:10]
        if self._metal_level_model == "resolved_cu":
            n1_ir, n2_ir, n1_b, n2_b = values[10:14]
        else:
            n1_ir = n2_ir = n1_b = n2_b = 0.0
        n3_ir = n3_b = 0.0
        gas_slice = self._extension_slices.get("neutral_gas_energy")
        star_slice = self._extension_slices.get("ar_star")
        hot_slice = self._extension_slices.get("two_group_hot")
        e_g_ir = e_g_b = 0.0
        if gas_slice is not None:
            e_g_ir, e_g_b = values[gas_slice]
        star_ir = star_b = 0.0
        if star_slice is not None:
            star_ir, star_b = values[star_slice]
        hot_ir = hot_b = 0.0
        if hot_slice is not None:
            hot_ir, hot_b = values[hot_slice]
        n_e_ir = n_iA_ir + n_iM_ir
        n_e_b = n_iA_b + n_iM_b
        te_ir = _TE_FROM_W_FACTOR * w_ir / n_e_ir
        te_b = _TE_FROM_W_FACTOR * w_b / n_e_b
        names = ["ar_elastic", "ar_ionization", "ar_excitation", "metal_ionization"]
        if self._metal_excitation is not None:
            names.append("metal_excitation")
        if self._metal_level_model == "resolved_cu":
            names.extend(f"metal_cu_{key}" for key in self._metal_level_processes)
        two_group_active = hot_slice is not None
        group_ir = None
        group_b = None
        rates_ir = None
        rates_b = None
        if two_group_active:
            f_hot_density = p.two_group_hot_fraction
            n_hot_ir = f_hot_density * n_e_ir
            n_hot_b = f_hot_density * n_e_b
            n_cold_ir = n_e_ir - n_hot_ir
            n_cold_b = n_e_b - n_hot_b
            hot_ir_local = min(max(hot_ir, 0.0), w_ir)
            hot_b_local = min(max(hot_b, 0.0), w_b)
            w_cold_ir = w_ir - hot_ir_local
            w_cold_b = w_b - hot_b_local
            te_hot_ir = _TE_FROM_W_FACTOR * hot_ir_local / max(n_hot_ir, 1.0e-300)
            te_hot_b = _TE_FROM_W_FACTOR * hot_b_local / max(n_hot_b, 1.0e-300)
            te_cold_ir = _TE_FROM_W_FACTOR * w_cold_ir / max(n_cold_ir, 1.0e-300)
            te_cold_b = _TE_FROM_W_FACTOR * w_cold_b / max(n_cold_b, 1.0e-300)
            rates_cold_ir = {name: self._rate_value(name, te_cold_ir) for name in names}
            rates_hot_ir = {name: self._rate_value(name, te_hot_ir) for name in names}
            rates_cold_b = {name: self._rate_value(name, te_cold_b) for name in names}
            rates_hot_b = {name: self._rate_value(name, te_hot_b) for name in names}
            rates_ir = {
                name: (n_cold_ir * rates_cold_ir[name] + n_hot_ir * rates_hot_ir[name]) / n_e_ir
                for name in names
            }
            rates_b = {
                name: (n_cold_b * rates_cold_b[name] + n_hot_b * rates_hot_b[name]) / n_e_b
                for name in names
            }
            group_ir = {
                "n_cold": n_cold_ir, "n_hot": n_hot_ir,
                "w_cold": w_cold_ir, "w_hot": hot_ir_local,
                "te_cold": te_cold_ir, "te_hot": te_hot_ir,
                "rates_cold": rates_cold_ir, "rates_hot": rates_hot_ir,
            }
            group_b = {
                "n_cold": n_cold_b, "n_hot": n_hot_b,
                "w_cold": w_cold_b, "w_hot": hot_b_local,
                "te_cold": te_cold_b, "te_hot": te_hot_b,
                "rates_cold": rates_cold_b, "rates_hot": rates_hot_b,
            }
        else:
            rates_ir = {name: self._rate_value(name, te_ir) for name in names}
            rates_b = {name: self._rate_value(name, te_b) for name in names}

        frac_ar_ir = n_iA_ir / n_e_ir
        frac_m_ir = n_iM_ir / n_e_ir
        u_b_ar_ir = self._bohm_ar * math.sqrt(te_ir)
        u_b_m_ir = self._bohm_metal * math.sqrt(te_ir)
        u_b_ar_b = self._bohm_ar * math.sqrt(te_b)
        u_b_m_b = self._bohm_metal * math.sqrt(te_b)
        # Target loss and sputter/SEE composition use Bohm particle fluxes,
        # not a simple density ratio.
        flux_ar_ir = n_iA_ir * u_b_ar_ir
        flux_m_ir = n_iM_ir * u_b_m_ir
        total_target_flux_ir = flux_ar_ir + flux_m_ir
        frac_m_flux = flux_m_ir / total_target_flux_ir if total_target_flux_ir > 0.0 else 0.0
        frac_ar_flux = flux_ar_ir / total_target_flux_ir if total_target_flux_ir > 0.0 else 0.0

        voltage_wave, current_wave = self.waveform.sample(t)
        voltage = voltage_wave
        current = current_wave
        series_resistance_loss_W = 0.0
        electrical_power_from_supply_W = 0.0
        circuit_kcl_relative_residual = 0.0
        circuit_voltage_residual_V = 0.0
        circuit_voltage_limited = False
        if p.circuit_model == "series_resistance" and p.current_closure == "predicted":
            if voltage_wave < 0.0:
                r_series = float(p.series_resistance_ohm)
                u_b = math.sqrt(max(te_ir, 0.0))
                bohm_flux_base = p.target_edge_to_center_ratio * u_b * (
                    n_iA_ir * self._bohm_ar + n_iM_ir * self._bohm_metal
                )
                prefactor = ELEMENTARY_CHARGE_C * p.target_area_m2 * bohm_flux_base

                def _supply_at(voltage_target: float) -> tuple[float, float]:
                    if voltage_target >= 0.0:
                        return 0.0, 0.0
                    probe = self.electrical_terms(
                        voltage_target, 1.0, metal_ion_fraction=frac_m_flux
                    )
                    gamma_probe = float(probe["secondary_electron_yield"])
                    return max(prefactor * (1.0 + gamma_probe), 0.0), gamma_probe

                current_upper = max(-voltage_wave / r_series, 0.0)
                supply_zero, gamma_latest = _supply_at(voltage_wave)
                circuit_voltage_limited = False
                if supply_zero <= 0.0 or current_upper <= 0.0:
                    effective_current = 0.0
                    voltage_target = voltage_wave
                    bohm_supply = 0.0
                else:
                    def _kcl_residual(current_trial: float) -> float:
                        supply_trial, _ = _supply_at(voltage_wave + current_trial * r_series)
                        return supply_trial - current_trial

                    f_low = _kcl_residual(0.0)
                    f_high = _kcl_residual(current_upper)
                    if f_low < 0.0:
                        raise ValueError(
                            "series-resistance circuit KCL has negative supply margin at zero current "
                            f"(f_low={f_low:.3e} A, V_wave={voltage_wave:.3f} V)"
                        )
                    if f_high >= 0.0:
                        # The series circuit cannot drive the plasma-supplied current:
                        # -V_wave/R_s is below the Bohm supply even at zero target bias.
                        # Keep zero current with the undropped supply voltage V_wave
                        # (KVL exact), and flag the circuit-limited sample.
                        effective_current = 0.0
                        voltage_target = voltage_wave
                        circuit_voltage_limited = True
                    else:
                        effective_current = float(
                            brentq(_kcl_residual, 0.0, current_upper, xtol=1e-13, rtol=1e-12, maxiter=100)
                        )
                        voltage_target = voltage_wave + effective_current * r_series
                        if voltage_target >= 0.0:
                            effective_current = 0.0
                            voltage_target = voltage_wave
                            circuit_voltage_limited = True
                    bohm_supply = 0.0
                voltage = voltage_target
                elec = self.electrical_terms(voltage, effective_current, metal_ion_fraction=frac_m_flux)
                if supply_zero > 0.0 and current_upper > 0.0:
                    bohm_supply = max(
                        prefactor * (1.0 + float(elec["secondary_electron_yield"])), 0.0
                    )
                series_resistance_loss_W = effective_current * effective_current * r_series
                electrical_power_from_supply_W = abs(voltage_wave) * effective_current
                circuit_voltage_residual_V = abs(
                    voltage - (voltage_wave + effective_current * r_series)
                )
                if circuit_voltage_limited:
                    # Complementarity: circuit-limited current must not exceed plasma supply.
                    circuit_kcl_relative_residual = max(effective_current - bohm_supply, 0.0) / max(
                        abs(effective_current), abs(bohm_supply), 1.0e-30
                    )
                else:
                    circuit_kcl_relative_residual = abs(effective_current - bohm_supply) / max(
                        abs(effective_current), abs(bohm_supply), 1.0e-30
                    )
            else:
                effective_current = 0.0
                bohm_supply = 0.0
                voltage = 0.0
                elec = self.electrical_terms(0.0, 0.0, metal_ion_fraction=frac_m_flux)
        else:
            effective_current, bohm_supply, _ = self.effective_target_current(
                voltage_wave, current_wave, n_iA_ir=n_iA_ir, n_iM_ir=n_iM_ir, te_ir=te_ir,
                metal_ion_fraction=frac_m_flux,
            )
            elec = self.electrical_terms(voltage_wave, effective_current, metal_ion_fraction=frac_m_flux)
            electrical_power_from_supply_W = elec["electrical_power_W"]
        elec["supply_voltage_V"] = float(voltage_wave)
        elec["series_resistor_loss_W"] = float(series_resistance_loss_W)
        elec["electrical_power_from_supply_W"] = float(electrical_power_from_supply_W)
        elec["circuit_kcl_relative_residual"] = float(circuit_kcl_relative_residual)
        elec["circuit_voltage_residual_V"] = float(circuit_voltage_residual_V)
        elec["circuit_voltage_limited"] = bool(circuit_voltage_limited)
        elec["input_current_A"] = float(current_wave)
        elec["effective_current_A"] = float(effective_current)
        elec["bohm_supply_current_A"] = float(bohm_supply)
        predicted_mode = p.current_closure == "predicted"
        elec["current_limited"] = bool(
            (not predicted_mode) and current > 0.0
            and effective_current < current - 1.0e-12 * max(current, 1.0)
        )
        elec["current_maintenance_ratio"] = float(bohm_supply / current) if current > 0.0 else float("nan")
        elec["predicted_current_mode"] = predicted_mode
        r_t = elec["target_ion_loss_per_volume_ir_m3_s"]
        y_ar = elec["sputter_yield_ar"]
        self_ratio = p.self_sputter_yield_ratio
        y_self = self_ratio * y_ar
        y_eff = (1.0 - frac_m_flux) * y_ar + frac_m_flux * y_self
        s_m = r_t * y_eff
        self_sputter_source = r_t * frac_m_flux * y_self
        self_sputter_fraction = (self_sputter_source / s_m) if s_m > 0.0 else 0.0
        target_loss_ar = r_t * frac_ar_flux
        target_loss_m = r_t * frac_m_flux

        nu_wall_ir_ar = self._wall_prefactor_ir * u_b_ar_ir
        nu_wall_ir_m = self._wall_prefactor_ir * u_b_m_ir
        nu_wall_b_ar = self._wall_prefactor_bulk * u_b_ar_b
        nu_wall_b_m = self._wall_prefactor_bulk * u_b_m_b
        wall_ir_ar = nu_wall_ir_ar * n_iA_ir
        wall_ir_m = nu_wall_ir_m * n_iM_ir
        wall_b_ar = nu_wall_b_ar * n_iA_b
        wall_b_m = nu_wall_b_m * n_iM_b

        src_ar_ir = rates_ir["ar_ionization"] * n_e_ir * n_g_ir
        src_ar_b = rates_b["ar_ionization"] * n_e_b * n_g_b
        if self._metal_level_model == "resolved_cu":
            metal_ir = self._resolved_cu_zone(
                te=te_ir, ne=n_e_ir, n_iA=n_iA_ir,
                n0=n_m_ir, n1=n1_ir, n2=n2_ir, rates=rates_ir,
                electron_groups=(
                    None if group_ir is None else [
                        (group_ir["n_cold"], group_ir["te_cold"], group_ir["rates_cold"]),
                        (group_ir["n_hot"], group_ir["te_hot"], group_ir["rates_hot"]),
                    ]
                ),
            )
            metal_b = self._resolved_cu_zone(
                te=te_b, ne=n_e_b, n_iA=n_iA_b,
                n0=n_m_b, n1=n1_b, n2=n2_b, rates=rates_b,
                electron_groups=(
                    None if group_b is None else [
                        (group_b["n_cold"], group_b["te_cold"], group_b["rates_cold"]),
                        (group_b["n_hot"], group_b["te_hot"], group_b["rates_hot"]),
                    ]
                ),
            )
            n3_ir = metal_ir["n_2p_m3"]
            n3_b = metal_b["n_2p_m3"]
            src_m_ir = metal_ir["electron_ionization_source_m3_s"]
            src_m_b = metal_b["electron_ionization_source_m3_s"]
            ct_ir = metal_ir["charge_transfer_source_m3_s"]
            ct_b = metal_b["charge_transfer_source_m3_s"]
            # Charge transfer Ar+ + Cu -> Ar + Cu+ conserves electrons.
        else:
            metal_ir = metal_b = None
            src_m_ir = rates_ir["metal_ionization"] * n_e_ir * n_m_ir
            src_m_b = rates_b["metal_ionization"] * n_e_b * n_m_b
            ct_ir = ct_b = 0.0

        n_res = p.reservoir_density_m3
        nu_gas = p.gas_exchange_frequency_per_s
        refill = nu_gas * (n_res - n_g_b)
        nu_m_loss = p.metal_loss_frequency_per_s
        if self._metal_level_model == "resolved_cu":
            # 2P is a QSS intermediate (no stored state/inventory), so its
            # neutral-loss diagnostic must not create an unbookkept sink.
            metal_loss_neutral_b = nu_m_loss * (n_m_b + n1_b + n2_b)
        else:
            metal_loss_neutral_b = nu_m_loss * n_m_b

        nu_ex = p.ir_bulk_exchange_frequency_per_s
        r_v = self._volume_ratio_ir_to_bulk
        ex_g_ir = -nu_ex * (n_g_ir - n_g_b)
        ex_iA_ir = -nu_ex * (n_iA_ir - n_iA_b)
        ex_m_ir = -nu_ex * (n_m_ir - n_m_b)
        ex_iM_ir = -nu_ex * (n_iM_ir - n_iM_b)
        ex_g_b = -r_v * ex_g_ir
        ex_iA_b = -r_v * ex_iA_ir
        ex_m_b = -r_v * ex_m_ir
        ex_iM_b = -r_v * ex_iM_ir
        if self._metal_level_model == "resolved_cu":
            ex_n1_ir = -nu_ex * (n1_ir - n1_b)
            ex_n2_ir = -nu_ex * (n2_ir - n2_b)
            ex_n1_b = -r_v * ex_n1_ir
            ex_n2_b = -r_v * ex_n2_ir
        else:
            ex_n1_ir = ex_n2_ir = ex_n1_b = ex_n2_b = 0.0

        nu_rarefy = p.rarefaction_coupling * s_m / n_res
        rarefy_ar_ir = nu_rarefy * n_g_ir
        rarefy_ar_bulk_gain_density = r_v * rarefy_ar_ir

        if self._metal_level_model == "resolved_cu":
            f0_m_ir, f1_m_ir, f2_m_ir = metal_ir["level_terms_m3_s"]
            f0_m_b, f1_m_b, f2_m_b = metal_b["level_terms_m3_s"]
            f_g_ir = -src_ar_ir + target_loss_ar + wall_ir_ar + ex_g_ir - rarefy_ar_ir + ct_ir
            f_iA_ir = src_ar_ir - target_loss_ar - wall_ir_ar + ex_iA_ir - ct_ir
            # ground Cu gets sputter source and loses charge-transfer/ionization/excitation
            f_m_ir = s_m + f0_m_ir + ex_m_ir
            f_iM_ir = (
                src_m_ir + ct_ir
                - target_loss_m - wall_ir_m + ex_iM_ir
            )
            f_g_b = refill - src_ar_b + wall_b_ar + ex_g_b + rarefy_ar_bulk_gain_density + ct_b
            f_iA_b = src_ar_b - wall_b_ar + ex_iA_b - ct_b
            f_m_b = f0_m_b + ex_m_b - nu_m_loss * n_m_b
            f_iM_b = src_m_b + ct_b - wall_b_m + ex_iM_b
            extra_ir = [f1_m_ir + ex_n1_ir, f2_m_ir + ex_n2_ir]
            extra_b = [
                f1_m_b + ex_n1_b - nu_m_loss * n1_b,
                f2_m_b + ex_n2_b - nu_m_loss * n2_b,
            ]
        else:
            f_g_ir = -src_ar_ir + target_loss_ar + wall_ir_ar + ex_g_ir - rarefy_ar_ir
            f_iA_ir = src_ar_ir - target_loss_ar - wall_ir_ar + ex_iA_ir
            f_m_ir = s_m - src_m_ir + ex_m_ir
            f_iM_ir = src_m_ir - target_loss_m - wall_ir_m + ex_iM_ir
            f_g_b = refill - src_ar_b + wall_b_ar + ex_g_b + rarefy_ar_bulk_gain_density
            f_iA_b = src_ar_b - wall_b_ar + ex_iA_b
            f_m_b = -src_m_b - metal_loss_neutral_b + ex_m_b
            f_iM_b = src_m_b - wall_b_m + ex_iM_b
            extra_ir = []
            extra_b = []

        eps_wall_ir = p.wall_kinetic_energy_factor * te_ir + p.wall_sheath_energy_eV
        eps_wall_b = p.wall_kinetic_energy_factor * te_b + p.wall_sheath_energy_eV
        from pvdplasmatwin.data.collision_models import theoretical_elastic_energy_loss_rate_W_m3

        def _ar_inelastic(e_g: Mapping[str, Any], n_g: float) -> float:
            return e * n_g * (
                e_g["n_cold"] * (
                    e_g["rates_cold"]["ar_ionization"] * self._energy_loss_eV["ar_ionization"]
                    + e_g["rates_cold"]["ar_excitation"] * self._energy_loss_eV["ar_excitation"]
                )
                + e_g["n_hot"] * (
                    e_g["rates_hot"]["ar_ionization"] * self._energy_loss_eV["ar_ionization"]
                    + e_g["rates_hot"]["ar_excitation"] * self._energy_loss_eV["ar_excitation"]
                )
            )

        def _lumped_metal_energy(e_g: Mapping[str, Any], n_m: float) -> tuple[float, float]:
            ion_loss_c = self._metal_ionization.energy_loss_at_temperature_eV(e_g["te_cold"])
            ion_loss_h = self._metal_ionization.energy_loss_at_temperature_eV(e_g["te_hot"])
            exc_loss_c = (
                self._metal_excitation.energy_loss_at_temperature_eV(e_g["te_cold"])
                if self._metal_excitation is not None else 0.0
            )
            exc_loss_h = (
                self._metal_excitation.energy_loss_at_temperature_eV(e_g["te_hot"])
                if self._metal_excitation is not None else 0.0
            )
            cold = e * n_m * e_g["n_cold"] * (
                e_g["rates_cold"]["metal_ionization"] * ion_loss_c
                + e_g["rates_cold"].get("metal_excitation", 0.0) * exc_loss_c
            )
            hot = e * n_m * e_g["n_hot"] * (
                e_g["rates_hot"]["metal_ionization"] * ion_loss_h
                + e_g["rates_hot"].get("metal_excitation", 0.0) * exc_loss_h
            )
            return cold, hot

        if self._metal_level_model == "resolved_cu":
            metal_energy_loss_ir = metal_ir["electron_energy_loss_W_m3"]
            metal_energy_loss_b = metal_b["electron_energy_loss_W_m3"]
            metal_hot_ir = float(metal_ir.get("electron_energy_loss_hot_W_m3", metal_energy_loss_ir))
            metal_hot_b = float(metal_b.get("electron_energy_loss_hot_W_m3", metal_energy_loss_b))
            metal_exc_loss_ir = 0.0
            metal_exc_loss_b = 0.0
        else:
            metal_ion_loss_ir = self._metal_ionization.energy_loss_at_temperature_eV(te_ir)
            metal_exc_loss_ir = (
                self._metal_excitation.energy_loss_at_temperature_eV(te_ir)
                if self._metal_excitation is not None else 0.0
            )
            metal_ion_loss_b = self._metal_ionization.energy_loss_at_temperature_eV(te_b)
            metal_exc_loss_b = (
                self._metal_excitation.energy_loss_at_temperature_eV(te_b)
                if self._metal_excitation is not None else 0.0
            )
            metal_energy_loss_ir = e * n_e_ir * n_m_ir * (
                rates_ir["metal_ionization"] * metal_ion_loss_ir
                + rates_ir.get("metal_excitation", 0.0) * metal_exc_loss_ir
            )
            metal_energy_loss_b = e * n_e_b * n_m_b * (
                rates_b["metal_ionization"] * metal_ion_loss_b
                + rates_b.get("metal_excitation", 0.0) * metal_exc_loss_b
            )
            if group_ir is not None:
                metal_cold_ir, metal_hot_ir = _lumped_metal_energy(group_ir, n_m_ir)
                metal_energy_loss_ir = metal_cold_ir + metal_hot_ir
            else:
                metal_hot_ir = metal_energy_loss_ir
            if group_b is not None:
                metal_cold_b, metal_hot_b = _lumped_metal_energy(group_b, n_m_b)
                metal_energy_loss_b = metal_cold_b + metal_hot_b
            else:
                metal_hot_b = metal_energy_loss_b

        if group_ir is not None:
            ar_inelastic_ir = _ar_inelastic(group_ir, n_g_ir)
            ar_inelastic_hot_ir = e * group_ir["n_hot"] * n_g_ir * (
                group_ir["rates_hot"]["ar_ionization"] * self._energy_loss_eV["ar_ionization"]
                + group_ir["rates_hot"]["ar_excitation"] * self._energy_loss_eV["ar_excitation"]
            )
            p_elastic_ir = self._alpha_elastic_ar * n_g_ir * (
                group_ir["rates_cold"]["ar_elastic"] * group_ir["w_cold"]
                + group_ir["rates_hot"]["ar_elastic"] * group_ir["w_hot"]
            )
            elastic_hot_ir = self._alpha_elastic_ar * group_ir["rates_hot"]["ar_elastic"] * n_g_ir * group_ir["w_hot"]
        else:
            ar_inelastic_ir = e * n_e_ir * n_g_ir * (
                rates_ir["ar_ionization"] * self._energy_loss_eV["ar_ionization"]
                + rates_ir["ar_excitation"] * self._energy_loss_eV["ar_excitation"]
            )
            ar_inelastic_hot_ir = ar_inelastic_ir
            p_elastic_ir = self._alpha_elastic_ar * rates_ir["ar_elastic"] * n_g_ir * w_ir
            elastic_hot_ir = p_elastic_ir
        p_inelastic_ir = ar_inelastic_ir + metal_energy_loss_ir
        metal_elastic_loss_ir = 0.0
        metal_elastic_hot_ir = 0.0
        if p.include_theoretical_metal_elastic:
            if self.target.element in ("Al", "Cu"):
                if group_ir is not None:
                    metal_elastic_loss_ir = (
                        theoretical_elastic_energy_loss_rate_W_m3(
                            self.target.element,
                            electron_temperature_eV=group_ir["te_cold"],
                            electron_density_m3=group_ir["n_cold"],
                            neutral_density_m3=n_m_ir + n1_ir + n2_ir + n3_ir,
                        )
                        + theoretical_elastic_energy_loss_rate_W_m3(
                            self.target.element,
                            electron_temperature_eV=group_ir["te_hot"],
                            electron_density_m3=group_ir["n_hot"],
                            neutral_density_m3=n_m_ir + n1_ir + n2_ir + n3_ir,
                        )
                    )
                    metal_elastic_hot_ir = theoretical_elastic_energy_loss_rate_W_m3(
                        self.target.element,
                        electron_temperature_eV=group_ir["te_hot"],
                        electron_density_m3=group_ir["n_hot"],
                        neutral_density_m3=n_m_ir + n1_ir + n2_ir + n3_ir,
                    )
                else:
                    metal_elastic_loss_ir = theoretical_elastic_energy_loss_rate_W_m3(
                        self.target.element,
                        electron_temperature_eV=te_ir,
                        electron_density_m3=n_e_ir,
                        neutral_density_m3=n_m_ir + n1_ir + n2_ir + n3_ir,
                    )
                    metal_elastic_hot_ir = metal_elastic_loss_ir
                p_elastic_ir += metal_elastic_loss_ir
        if group_ir is not None:
            particle_loss_ir = r_t + wall_ir_ar + wall_ir_m
            eps_cold = p.wall_kinetic_energy_factor * group_ir["te_cold"] + p.wall_sheath_energy_eV
            eps_hot = p.wall_kinetic_energy_factor * group_ir["te_hot"] + p.wall_sheath_energy_eV
            f_hot_loss = group_ir["n_hot"] / n_e_ir
            wall_loss_hot_ir = e * eps_hot * f_hot_loss * particle_loss_ir
            wall_loss_cold_ir = e * eps_cold * (1.0 - f_hot_loss) * particle_loss_ir
            p_wall_ir = wall_loss_hot_ir + wall_loss_cold_ir
            loss_hot_ir = (
                ar_inelastic_hot_ir + metal_hot_ir + elastic_hot_ir
                + metal_elastic_hot_ir + wall_loss_hot_ir
            )
        else:
            p_wall_ir = e * eps_wall_ir * (r_t + wall_ir_ar + wall_ir_m)
            loss_hot_ir = 0.0
        loss_ir = p_inelastic_ir + p_elastic_ir + p_wall_ir

        if group_b is not None:
            ar_inelastic_b = _ar_inelastic(group_b, n_g_b)
            ar_inelastic_hot_b = e * group_b["n_hot"] * n_g_b * (
                group_b["rates_hot"]["ar_ionization"] * self._energy_loss_eV["ar_ionization"]
                + group_b["rates_hot"]["ar_excitation"] * self._energy_loss_eV["ar_excitation"]
            )
            p_elastic_b = self._alpha_elastic_ar * n_g_b * (
                group_b["rates_cold"]["ar_elastic"] * group_b["w_cold"]
                + group_b["rates_hot"]["ar_elastic"] * group_b["w_hot"]
            )
            elastic_hot_b = self._alpha_elastic_ar * group_b["rates_hot"]["ar_elastic"] * n_g_b * group_b["w_hot"]
        else:
            ar_inelastic_b = e * n_e_b * n_g_b * (
                rates_b["ar_ionization"] * self._energy_loss_eV["ar_ionization"]
                + rates_b["ar_excitation"] * self._energy_loss_eV["ar_excitation"]
            )
            ar_inelastic_hot_b = ar_inelastic_b
            p_elastic_b = self._alpha_elastic_ar * rates_b["ar_elastic"] * n_g_b * w_b
            elastic_hot_b = p_elastic_b
        p_inelastic_b = ar_inelastic_b + metal_energy_loss_b
        metal_elastic_loss_b = 0.0
        metal_elastic_hot_b = 0.0
        if p.include_theoretical_metal_elastic:
            if self.target.element in ("Al", "Cu"):
                if group_b is not None:
                    metal_elastic_loss_b = (
                        theoretical_elastic_energy_loss_rate_W_m3(
                            self.target.element,
                            electron_temperature_eV=group_b["te_cold"],
                            electron_density_m3=group_b["n_cold"],
                            neutral_density_m3=n_m_b + n1_b + n2_b + n3_b,
                        )
                        + theoretical_elastic_energy_loss_rate_W_m3(
                            self.target.element,
                            electron_temperature_eV=group_b["te_hot"],
                            electron_density_m3=group_b["n_hot"],
                            neutral_density_m3=n_m_b + n1_b + n2_b + n3_b,
                        )
                    )
                    metal_elastic_hot_b = theoretical_elastic_energy_loss_rate_W_m3(
                        self.target.element,
                        electron_temperature_eV=group_b["te_hot"],
                        electron_density_m3=group_b["n_hot"],
                        neutral_density_m3=n_m_b + n1_b + n2_b + n3_b,
                    )
                else:
                    metal_elastic_loss_b = theoretical_elastic_energy_loss_rate_W_m3(
                        self.target.element,
                        electron_temperature_eV=te_b,
                        electron_density_m3=n_e_b,
                        neutral_density_m3=n_m_b + n1_b + n2_b + n3_b,
                    )
                    metal_elastic_hot_b = metal_elastic_loss_b
                p_elastic_b += metal_elastic_loss_b
        if group_b is not None:
            particle_loss_b = wall_b_ar + wall_b_m
            eps_cold_b = p.wall_kinetic_energy_factor * group_b["te_cold"] + p.wall_sheath_energy_eV
            eps_hot_b = p.wall_kinetic_energy_factor * group_b["te_hot"] + p.wall_sheath_energy_eV
            f_hot_loss_b = group_b["n_hot"] / n_e_b
            wall_loss_hot_b = e * eps_hot_b * f_hot_loss_b * particle_loss_b
            wall_loss_cold_b = e * eps_cold_b * (1.0 - f_hot_loss_b) * particle_loss_b
            p_wall_b = wall_loss_hot_b + wall_loss_cold_b
            loss_hot_b = (
                ar_inelastic_hot_b + metal_hot_b + elastic_hot_b
                + metal_elastic_hot_b + wall_loss_hot_b
            )
        else:
            p_wall_b = e * eps_wall_b * (wall_b_ar + wall_b_m)
            loss_hot_b = 0.0
        loss_b = p_inelastic_b + p_elastic_b + p_wall_b

        nu_ee = p.electron_energy_exchange_frequency_per_s
        p_ex_ir = nu_ee * (w_ir - w_b)
        p_ex_b = r_v * p_ex_ir

        p_in_ir_density = elec["heating_ir_power_W"] / p.volume_ir_m3
        p_in_b_density = elec["heating_bulk_power_W"] / p.volume_bulk_m3
        f_w_ir = p_in_ir_density - loss_ir - p_ex_ir
        f_w_b = p_in_b_density - loss_b + p_ex_b

        v_ir = p.volume_ir_m3
        v_b = p.volume_bulk_m3
        electron_source_global = v_ir * (src_ar_ir + src_m_ir) + v_b * (src_ar_b + src_m_b)
        electron_loss_global = (
            v_ir * (r_t + wall_ir_ar + wall_ir_m)
            + v_b * (wall_b_ar + wall_b_m)
        )
        argon_exchange_global = v_b * refill
        metal_source_global = v_ir * s_m
        metal_loss_global = (
            v_ir * (target_loss_m + wall_ir_m)
            + v_b * (wall_b_m + metal_loss_neutral_b)
        )
        energy_in_global = elec["heating_ir_power_W"] + elec["heating_bulk_power_W"]
        energy_loss_global = v_ir * loss_ir + v_b * loss_b
        i_bohm = (
            e * p.target_area_m2 * (1.0 + elec["secondary_electron_yield"])
            * p.target_edge_to_center_ratio
            * (n_iA_ir * u_b_ar_ir + n_iM_ir * u_b_m_ir)
        )
        if elec["current_A"] > 0.0:
            bohm_ratio = float(i_bohm / elec["current_A"])
        else:
            bohm_ratio = float("nan")

        f = [f_g_ir, f_iA_ir, f_m_ir, f_iM_ir, f_w_ir, f_g_b, f_iA_b, f_m_b, f_iM_b, f_w_b]
        if self._metal_level_model == "resolved_cu":
            f.extend(extra_ir)
            f.extend(extra_b)
        f_base = np.array(f, dtype=float)
        extension_f_by_key: dict[str, list[float]] = {}
        coupling_terms: dict[str, float] = {}

        # --- Phase 15 WP3: dynamic neutral-gas particle/energy coupling ---
        neutral_gas_active = gas_slice is not None
        new_ex_g_ir = ex_g_ir
        new_ex_g_b = ex_g_b
        new_refill_ir = 0.0
        new_refill_b = refill
        q_exchange = 0.0
        q_refill_ir = 0.0
        q_refill_b = 0.0
        if neutral_gas_active:
            t_res = p.gas_temperature_K
            t_g_ir = 2.0 * e_g_ir / (3.0 * n_g_ir * KB_J_PER_K)
            t_g_b = 2.0 * e_g_b / (3.0 * n_g_b * KB_J_PER_K)
            p_g_ir = n_g_ir * KB_J_PER_K * t_g_ir
            p_g_b = n_g_b * KB_J_PER_K * t_g_b
            n_diff_equiv = (p_g_ir - p_g_b) / (KB_J_PER_K * t_res)
            q_exchange = p.neutral_gas_pressure_exchange_volume_flow_m3_s * n_diff_equiv
            q_refill_ir = (
                v_ir * p.neutral_gas_refill_frequency_per_s * (n_res - n_g_ir)
            )
            q_refill_b = (
                v_b * p.neutral_gas_refill_frequency_per_s * (n_res - n_g_b)
            )
            new_ex_g_ir = -q_exchange / v_ir
            new_ex_g_b = q_exchange / v_b
            new_refill_ir = q_refill_ir / v_ir
            new_refill_b = q_refill_b / v_b
            f_base[0] += (new_ex_g_ir - ex_g_ir) + new_refill_ir
            f_base[5] += (new_ex_g_b - ex_g_b) + (new_refill_b - refill)
            ex_g_ir = new_ex_g_ir
            ex_g_b = new_ex_g_b
            refill = new_refill_b
            argon_exchange_global = v_ir * new_refill_ir + v_b * new_refill_b
            coupling_terms.update(
                {
                    "q_exchange_particles_s": float(q_exchange),
                    "q_refill_ir_particles_s": float(q_refill_ir),
                    "q_refill_b_particles_s": float(q_refill_b),
                    "refill_ir_density_m3_s": float(new_refill_ir),
                    "gas_temperature_ir_K": float(t_g_ir),
                    "gas_temperature_bulk_K": float(t_g_b),
                    "gas_internal_energy_density_ir_J_m3": float(e_g_ir),
                    "gas_internal_energy_density_bulk_J_m3": float(e_g_b),
                    "gas_elastic_heating_ir_W_m3": float(p_elastic_ir),
                    "gas_elastic_heating_bulk_W_m3": float(p_elastic_b),
                }
            )

        # --- Phase 15 WP3: dynamic Ar* pool with optional Penning ionization ---
        ar_star_active = star_slice is not None
        f_star_ir = f_star_b = 0.0
        if ar_star_active:
            src_star_ir = rates_ir["ar_excitation"] * n_e_ir * n_g_ir
            src_star_b = rates_b["ar_excitation"] * n_e_b * n_g_b
            quench_ir = p.ar_star_quenching_frequency_per_s * star_ir
            quench_b = p.ar_star_quenching_frequency_per_s * star_b
            wall_star_ir = p.ar_star_wall_loss_frequency_per_s * star_ir
            wall_star_b = p.ar_star_wall_loss_frequency_per_s * star_b
            step_ir = p.ar_star_stepwise_rate_m3_s * n_e_ir * star_ir
            step_b = p.ar_star_stepwise_rate_m3_s * n_e_b * star_b
            pen_ir = p.ar_star_penning_rate_m3_s * star_ir * n_m_ir
            pen_b = p.ar_star_penning_rate_m3_s * star_b * n_m_b
            loss_star_ir = quench_ir + wall_star_ir + step_ir + pen_ir
            loss_star_b = quench_b + wall_star_b + step_b + pen_b
            f_star_ir = src_star_ir - loss_star_ir
            f_star_b = src_star_b - loss_star_b
            # Ground Ar <-> Ar* excitation/quenching/wall/Penning; stepwise
            # ionization feeds Ar+ and an extra electron; Penning converts
            # neutral metal to metal ion and releases one electron.
            f_base[0] += -src_star_ir + quench_ir + wall_star_ir + pen_ir
            f_base[1] += step_ir
            f_base[2] -= pen_ir
            f_base[3] += pen_ir
            f_base[5] += -src_star_b + quench_b + wall_star_b + pen_b
            f_base[6] += step_b
            f_base[7] -= pen_b
            f_base[8] += pen_b
            electron_source_global += v_ir * (step_ir + pen_ir) + v_b * (step_b + pen_b)
            extra_step_ir = e * step_ir * p.ar_star_stepwise_extra_energy_eV
            extra_step_b = e * step_b * p.ar_star_stepwise_extra_energy_eV
            if extra_step_ir > 0.0 or extra_step_b > 0.0:
                f_base[4] -= extra_step_ir
                f_base[9] -= extra_step_b
                p_inelastic_ir += extra_step_ir
                p_inelastic_b += extra_step_b
                loss_ir += extra_step_ir
                loss_b += extra_step_b
                energy_loss_global += v_ir * extra_step_ir + v_b * extra_step_b
            coupling_terms.update(
                {
                    "ar_star_source_ir_m3_s": float(src_star_ir),
                    "ar_star_source_bulk_m3_s": float(src_star_b),
                    "ar_star_loss_ir_m3_s": float(loss_star_ir),
                    "ar_star_loss_bulk_m3_s": float(loss_star_b),
                    "ar_star_stepwise_source_ir_m3_s": float(step_ir),
                    "ar_star_stepwise_source_bulk_m3_s": float(step_b),
                    "penning_source_ir_m3_s": float(pen_ir),
                    "penning_source_bulk_m3_s": float(pen_b),
                    "ar_star_extra_energy_loss_ir_W_m3": float(extra_step_ir),
                    "ar_star_extra_energy_loss_bulk_W_m3": float(extra_step_b),
                }
            )

        # --- Phase 16A: group-resolved two-group electron energy feedback ---
        f_hot_ir = f_hot_b = 0.0
        p_ex_hot_ir = 0.0
        if two_group_active:
            input_hot = p.two_group_input_hot_fraction
            n_hot_ir = group_ir["n_hot"]
            n_hot_b = group_b["n_hot"]
            n_cold_ir = group_ir["n_cold"]
            n_cold_b = group_b["n_cold"]
            te_hot_ir = group_ir["te_hot"]
            te_hot_b = group_b["te_hot"]
            te_cold_ir = group_ir["te_cold"]
            te_cold_b = group_b["te_cold"]
            share_ir = loss_hot_ir / loss_ir if loss_ir > 0.0 else p.two_group_hot_fraction
            share_b = loss_hot_b / loss_b if loss_b > 0.0 else p.two_group_hot_fraction
            q_hc_ir = (
                p.two_group_intergroup_exchange_frequency_per_s
                * (n_hot_ir * n_cold_ir / n_e_ir)
                * 1.5
                * (te_hot_ir - te_cold_ir)
                * e
            )
            q_hc_b = (
                p.two_group_intergroup_exchange_frequency_per_s
                * (n_hot_b * n_cold_b / n_e_b)
                * 1.5
                * (te_hot_b - te_cold_b)
                * e
            )
            p_ex_hot_ir = nu_ee * (group_ir["w_hot"] - group_b["w_hot"])
            p_ex_hot_b = r_v * p_ex_hot_ir
            f_hot_ir = input_hot * p_in_ir_density - loss_hot_ir - q_hc_ir - p_ex_hot_ir
            f_hot_b = input_hot * p_in_b_density - loss_hot_b - q_hc_b + p_ex_hot_b
            coupling_terms.update(
                {
                    "hot_electron_temperature_ir_eV": float(te_hot_ir),
                    "hot_electron_temperature_bulk_eV": float(te_hot_b),
                    "cold_electron_temperature_ir_eV": float(te_cold_ir),
                    "cold_electron_temperature_bulk_eV": float(te_cold_b),
                    "hot_electron_loss_fraction_ir": float(share_ir),
                    "hot_electron_loss_fraction_bulk": float(share_b),
                    "hot_electron_loss_ir_W_m3": float(loss_hot_ir),
                    "hot_electron_loss_bulk_W_m3": float(loss_hot_b),
                    "hot_cold_exchange_ir_W_m3": float(q_hc_ir),
                    "hot_cold_exchange_bulk_W_m3": float(q_hc_b),
                    "hot_cold_interzone_exchange_ir_W_m3": float(p_ex_hot_ir),
                    "hot_cold_interzone_exchange_bulk_W_m3": float(p_ex_hot_b),
                    "group_averaged_rate_ratio_ir": float(
                        rates_ir["ar_ionization"]
                        / max(rates_cold_ir.get("ar_ionization", 0.0), 1.0e-300)
                    ),
                    "group_averaged_rate_ratio_bulk": float(
                        rates_b["ar_ionization"]
                        / max(rates_cold_b.get("ar_ionization", 0.0), 1.0e-300)
                    ),
                    "group_averaged_to_hot_rate_ratio_ir": float(
                        rates_ir["ar_ionization"]
                        / max(rates_hot_ir.get("ar_ionization", 0.0), 1.0e-300)
                    ),
                    "two_group_input_hot_fraction_used": float(input_hot),
                }
            )

        if neutral_gas_active:
            # Ground-Ar density changes not carried by refill/exchange/rarefaction
            # (ionization, target/wall recycling, charge transfer, Ar* transfers)
            # exchange thermal energy at the local gas specific internal energy;
            # rarefaction carries IR donor energy into the bulk zone.  The gas
            # energy ledger is kept explicit so closure can be verified.
            u_g_ir = e_g_ir / n_g_ir
            u_g_b = e_g_b / n_g_b
            u_res = 1.5 * KB_J_PER_K * t_res
            u_exchange = u_g_ir if q_exchange >= 0.0 else u_g_b
            u_refill_ir = u_res if q_refill_ir >= 0.0 else u_g_ir
            u_refill_b = u_res if q_refill_b >= 0.0 else u_g_b
            flow_ir = new_ex_g_ir + new_refill_ir
            flow_b = new_ex_g_b + new_refill_b
            rarefy_rate_ir = -rarefy_ar_ir
            rarefy_rate_b = r_v * rarefy_ar_ir
            other_rate_ir = f_base[0] - flow_ir - rarefy_rate_ir
            other_rate_b = f_base[5] - flow_b - rarefy_rate_b
            gas_flow_refill_ir = new_refill_ir * u_refill_ir
            gas_flow_exchange_ir = new_ex_g_ir * u_exchange
            gas_flow_refill_b = new_refill_b * u_refill_b
            gas_flow_exchange_b = new_ex_g_b * u_exchange
            gas_rarefaction_ir = rarefy_rate_ir * u_g_ir
            gas_rarefaction_b = rarefy_rate_b * u_g_ir
            gas_conversion_ir = other_rate_ir * u_g_ir
            gas_conversion_b = other_rate_b * u_g_b
            wall_gas_ir = -p.neutral_gas_wall_energy_loss_frequency_per_s * (
                e_g_ir - 1.5 * n_g_ir * KB_J_PER_K * t_res
            )
            wall_gas_b = -p.neutral_gas_wall_energy_loss_frequency_per_s * (
                e_g_b - 1.5 * n_g_b * KB_J_PER_K * t_res
            )
            sputter_flux = max(float(elec["target_ion_flux_m2_s"]) * y_eff, 0.0)
            wind_heat_ir = (
                p.neutral_gas_sputter_wind_thermalization_efficiency
                * 0.5
                * sputter_flux
                * self._metal_mass_kg
                * (p.neutral_gas_sputter_wind_speed_m_s ** 2)
                * p.target_area_m2
                / v_ir
            )
            components_ir = (
                p_elastic_ir
                + wind_heat_ir
                + gas_flow_refill_ir
                + gas_flow_exchange_ir
                + gas_rarefaction_ir
                + gas_conversion_ir
                + wall_gas_ir
            )
            components_b = (
                p_elastic_b
                + gas_flow_refill_b
                + gas_flow_exchange_b
                + gas_rarefaction_b
                + gas_conversion_b
                + wall_gas_b
            )
            de_g_ir = components_ir
            de_g_b = components_b
            extension_f_by_key["neutral_gas_energy"] = [de_g_ir, de_g_b]
            coupling_terms.update(
                {
                    "gas_wind_heating_ir_W_m3": float(wind_heat_ir),
                    "gas_wall_loss_ir_W_m3": float(wall_gas_ir),
                    "gas_wall_loss_bulk_W_m3": float(wall_gas_b),
                    "gas_flow_refill_ir_W_m3": float(gas_flow_refill_ir),
                    "gas_flow_refill_bulk_W_m3": float(gas_flow_refill_b),
                    "gas_flow_exchange_ir_W_m3": float(gas_flow_exchange_ir),
                    "gas_flow_exchange_bulk_W_m3": float(gas_flow_exchange_b),
                    "gas_rarefaction_ir_W_m3": float(gas_rarefaction_ir),
                    "gas_rarefaction_bulk_W_m3": float(gas_rarefaction_b),
                    "gas_conversion_ir_W_m3": float(gas_conversion_ir),
                    "gas_conversion_bulk_W_m3": float(gas_conversion_b),
                    "gas_energy_balance_residual_ir_W_m3": float(de_g_ir - components_ir),
                    "gas_energy_balance_residual_bulk_W_m3": float(de_g_b - components_b),
                }
            )

        if ar_star_active:
            extension_f_by_key["ar_star"] = [f_star_ir, f_star_b]
        if two_group_active:
            extension_f_by_key["two_group_hot"] = [f_hot_ir, f_hot_b]
        extension_f: list[float] = []
        if neutral_gas_active:
            extension_f.extend(extension_f_by_key["neutral_gas_energy"])
        if ar_star_active:
            extension_f.extend(extension_f_by_key["ar_star"])
        if two_group_active:
            extension_f.extend(extension_f_by_key["two_group_hot"])
        f = list(f_base) + extension_f
        return {
            "f": np.array(f, dtype=float),
            **coupling_terms,
            "te_ir": te_ir,
            "te_bulk": te_b,
            "n_e_ir": n_e_ir,
            "n_e_bulk": n_e_b,
            "rates_ir": rates_ir,
            "rates_bulk": rates_b,
            "electrical": elec,
            "current_closure": str(p.current_closure),
            "input_current_A": float(current),
            "effective_current_A": float(effective_current),
            "bohm_supply_current_A": float(bohm_supply),
            "current_limited": bool(elec["current_limited"]),
            "current_maintenance_ratio": float(elec["current_maintenance_ratio"]),
            "target_ion_loss_per_volume_ir": r_t,
            "target_loss_ar": target_loss_ar,
            "target_loss_m": target_loss_m,
            "target_flux": elec["target_ion_flux_m2_s"],
            "target_metal_ion_flux_fraction": float(frac_m_flux),
            "target_bohm_current_A": float(i_bohm),
            "target_bohm_to_input_current_ratio": bohm_ratio,
            "s_m": s_m,
            "self_sputter_source": self_sputter_source,
            "self_sputter_fraction": self_sputter_fraction,
            "sputter_yield_effective": y_eff,
            "y_ar": y_ar,
            "y_self": y_self,
            "f_m_ir": frac_m_ir,
            "f_ar_ir": frac_ar_ir,
            "f_m_b": n_iM_b / n_e_b,
            "src_ar_ir": src_ar_ir,
            "src_m_ir": src_m_ir,
            "src_ar_b": src_ar_b,
            "src_m_b": src_m_b,
            "wall_ir_ar": wall_ir_ar,
            "wall_ir_m": wall_ir_m,
            "wall_b_ar": wall_b_ar,
            "wall_b_m": wall_b_m,
            "refill": refill,
            "metal_loss_neutral_b": metal_loss_neutral_b,
            "ex_g_ir": ex_g_ir,
            "ex_iA_ir": ex_iA_ir,
            "ex_m_ir": ex_m_ir,
            "ex_iM_ir": ex_iM_ir,
            "ex_g_b": ex_g_b,
            "ex_iA_b": ex_iA_b,
            "ex_m_b": ex_m_b,
            "ex_iM_b": ex_iM_b,
            "nu_rarefy": nu_rarefy,
            "rarefy_ar_ir": rarefy_ar_ir,
            "rarefy_ar_bulk_gain_density": rarefy_ar_bulk_gain_density,
            "loss_ir": loss_ir,
            "loss_b": loss_b,
            "p_inelastic_ir": p_inelastic_ir,
            "p_elastic_ir": p_elastic_ir,
            "p_wall_ir": p_wall_ir,
            "p_inelastic_b": p_inelastic_b,
            "p_elastic_b": p_elastic_b,
            "p_wall_b": p_wall_b,
            "p_ex_ir": p_ex_ir,
            "p_ex_b": p_ex_b,
            "p_in_ir_density": p_in_ir_density,
            "p_in_b_density": p_in_b_density,
            "electron_source_global": electron_source_global,
            "electron_loss_global": electron_loss_global,
            "ionization_source_ir_m3_s": src_ar_ir + src_m_ir,
            "ionization_source_bulk_m3_s": src_ar_b + src_m_b,
            "electron_loss_ir_m3_s": r_t + wall_ir_ar + wall_ir_m,
            "electron_loss_bulk_m3_s": wall_b_ar + wall_b_m,
            "argon_exchange_global": argon_exchange_global,
            "metal_source_global": metal_source_global,
            "metal_loss_global": metal_loss_global,
            "energy_in_global": energy_in_global,
            "energy_loss_global": energy_loss_global,
            "metal_energy_loss_ir_W_m3": metal_energy_loss_ir,
            "metal_energy_loss_bulk_W_m3": metal_energy_loss_b,
            "metal_elastic_loss_ir_W_m3": metal_elastic_loss_ir,
            "metal_elastic_loss_bulk_W_m3": metal_elastic_loss_b,
            "cu_excited_ir": (n1_ir, n2_ir, n3_ir),
            "cu_excited_bulk": (n1_b, n2_b, n3_b),
            "n_2p_ir_m3": float(n3_ir),
            "n_2p_bulk_m3": float(n3_b),
            "global_source_vector": np.array(
                [
                    electron_source_global,
                    electron_loss_global,
                    argon_exchange_global,
                    metal_source_global,
                    metal_loss_global,
                    energy_in_global,
                    energy_loss_global,
                ],
                dtype=float,
            ),
        }

    def _cu_rate_coeffs(self, te: float, rates: Mapping[str, float]) -> dict[str, float]:
        k01 = rates["metal_cu_exc_2d5"]
        k02 = rates["metal_cu_exc_2d3"]
        k03 = rates["metal_cu_exc_2p"]
        k12 = rates["metal_cu_mix_2d5_2d3"]
        kiz0 = rates["metal_ionization"]
        kiz1 = rates["metal_cu_step_2d5"]
        kiz2 = rates["metal_cu_step_2d3"]
        kiz3 = rates["metal_cu_step_2p"]
        if self.params.low_te_collision_model == "cross_section_extension" and te < 1.0:
            k10 = self._safe_detailed_balance(k01, 2.0 / 6.0, 1.39, te)
            k20 = self._safe_detailed_balance(k02, 2.0 / 4.0, 1.64, te)
            k30 = self._safe_detailed_balance(k03, 2.0 / 6.0, 3.8033, te)
            k21 = self._safe_detailed_balance(k12, 6.0 / 4.0, 0.25, te)
        elif self._cu_deexcitation_fits:
            from pvdplasmatwin.data.cu_network import evaluate_rate_fit
            k10 = max(float(evaluate_rate_fit(self._cu_deexcitation_fits["cu_deexcitation_2d5_ground"], te)), 0.0)
            k20 = max(float(evaluate_rate_fit(self._cu_deexcitation_fits["cu_deexcitation_2d3_ground"], te)), 0.0)
            k30 = max(float(evaluate_rate_fit(self._cu_deexcitation_fits["cu_deexcitation_2p_ground"], te)), 0.0)
            k21 = (6.0 / 4.0) * math.exp(min(0.25 / te, 700.0)) * k12
        else:
            k10 = (2.0 / 6.0) * math.exp(min(1.39 / te, 700.0)) * k01
            k20 = (2.0 / 4.0) * math.exp(min(1.64 / te, 700.0)) * k02
            k30 = (2.0 / 6.0) * math.exp(min(3.8033 / te, 700.0)) * k03
            k21 = (6.0 / 4.0) * math.exp(min(0.25 / te, 700.0)) * k12
        return {
            "k01": k01, "k02": k02, "k03": k03, "k12": k12,
            "kiz0": kiz0, "kiz1": kiz1, "kiz2": kiz2, "kiz3": kiz3,
            "k10": k10, "k20": k20, "k30": k30, "k21": k21,
        }

    def _resolved_cu_zone(
        self,
        *,
        te: float,
        ne: float,
        n_iA: float,
        n0: float,
        n1: float,
        n2: float,
        rates: Mapping[str, float],
        electron_groups: Sequence[tuple[float, float, Mapping[str, float]]] | None = None,
    ) -> dict[str, Any]:
        """Resolved Cu level terms for one zone (ground dynamic, no double counting).

        The 2P resonance state is evaluated in quasi-steady state because its
        radiative lifetime (~7 ns) is many orders shorter than the IRM period;
        its population and radiative/ionizing flows are still coupled into the
        ground, metastable and Cu+ balances and into the electron energy loss.
        With two-group electrons, each group evaluates its own rate coefficients
        while sharing one QSS 2P population; hot-group electron energy loss is
        returned separately for the hot energy balance.
        """
        if electron_groups is None:
            groups = [(float(ne), float(te), rates)]
        else:
            groups = [(float(n_g), float(t_g), r_g) for n_g, t_g, r_g in electron_groups]
            if len(groups) != 2:
                raise ValueError("electron_groups must contain exactly cold and hot groups")
        coeffs = [self._cu_rate_coeffs(t_g, r_g) for _, t_g, r_g in groups]
        a30 = self._cu_radiative_decays_per_s["cu_deexcitation_2p_to_ground_rad"]
        a31 = self._cu_radiative_decays_per_s["cu_deexcitation_2p_to_2d5"]
        a32 = self._cu_radiative_decays_per_s["cu_deexcitation_2p_to_2d3"]
        k_ct = self._cu_heavy_rates.get("cu_charge_transfer_ar_plus", 0.0)
        # Ar* Penning requires an explicit Ar* population; the 10-state IRM
        # does not carry one, so it is not invented here (audited in Phase 11/12).
        ct_rate = k_ct * n_iA * n0

        def _group_sum(key: str, target_n: float) -> float:
            return sum(n_g * c[key] * target_n for (n_g, _, _), c in zip(groups, coeffs))

        r_ex01 = _group_sum("k01", n0)
        r_ex02 = _group_sum("k02", n0)
        r_ex03 = _group_sum("k03", n0)
        r_de10 = _group_sum("k10", n1)
        r_de20 = _group_sum("k20", n2)
        r_mix12 = _group_sum("k12", n1)
        r_mix21 = _group_sum("k21", n2)
        # 2P resonance QSS across both electron groups: production is the sum
        # over groups; losses include group-resolved electron channels plus
        # radiative decay counted once.
        qss_loss = sum(n_g * (c["k30"] + c["kiz3"]) for (n_g, _, _), c in zip(groups, coeffs)) + a30 + a31 + a32
        n3 = r_ex03 / max(qss_loss, 1.0e-300)
        r_de30 = _group_sum("k30", n3)
        r_rad30 = a30 * n3
        r_rad31 = a31 * n3
        r_rad32 = a32 * n3
        r_iz0 = _group_sum("kiz0", n0)
        r_iz1 = _group_sum("kiz1", n1)
        r_iz2 = _group_sum("kiz2", n2)
        r_iz3 = _group_sum("kiz3", n3)
        f0 = (
            -r_ex01 - r_ex02 - r_ex03 + r_de10 + r_de20 + r_de30
            + r_rad30 - r_iz0 - ct_rate
        )
        f1 = r_ex01 - r_de10 - r_mix12 + r_mix21 + r_rad31 - r_iz1
        f2 = r_ex02 - r_de20 + r_mix12 - r_mix21 + r_rad32 - r_iz2
        ionization_source = r_iz0 + r_iz1 + r_iz2 + r_iz3
        # Build loss per group with its own coefficients.
        loss_eV_groups: list[float] = []
        for (n_g, _, _), c in zip(groups, coeffs):
            loss_eV_groups.append(
                n_g * (
                    c["k01"] * n0 * 1.39 + c["k02"] * n0 * 1.64 + c["k03"] * n0 * 3.8033
                    - c["k10"] * n1 * 1.39 - c["k20"] * n2 * 1.64 - c["k30"] * n3 * 3.8033
                    + c["k12"] * n1 * 0.25 - c["k21"] * n2 * 0.25
                    + c["kiz0"] * n0 * 7.726 + c["kiz1"] * n1 * 6.34
                    + c["kiz2"] * n2 * 6.04 + c["kiz3"] * n3 * 3.94
                )
            )
        loss_eV_rate = sum(loss_eV_groups)
        result = {
            "level_terms_m3_s": (f0, f1, f2),
            "n_2p_m3": float(n3),
            "electron_ionization_source_m3_s": ionization_source,
            "charge_transfer_source_m3_s": ct_rate,
            "electron_energy_loss_W_m3": ELEMENTARY_CHARGE_C * loss_eV_rate,
            "k_deexcitation": {
                "k10": coeffs[0]["k10"], "k20": coeffs[0]["k20"],
                "k30": coeffs[0]["k30"], "k21": coeffs[0]["k21"],
            },
        }
        if electron_groups is not None and len(loss_eV_groups) == 2:
            result["electron_energy_loss_cold_W_m3"] = ELEMENTARY_CHARGE_C * loss_eV_groups[0]
            result["electron_energy_loss_hot_W_m3"] = ELEMENTARY_CHARGE_C * loss_eV_groups[1]
        return result

    def rhs_and_balance(self, t: float, y) -> tuple[np.ndarray, dict[str, Any]]:
        values = self._unpack(y)
        terms = self._evaluate(t, *values)
        return terms["f"], terms

    def rhs(self, t: float, y) -> np.ndarray:
        return self.rhs_and_balance(t, y)[0]

    def diagnostics(self, t: float, y) -> IrmDiagnostics:
        values = self._unpack(y)
        terms = self._evaluate(t, *values)
        n_g_ir, n_iA_ir, n_m_ir, n_iM_ir, w_ir, n_g_b, n_iA_b, n_m_b, n_iM_b, w_b = values[:10]
        if self._metal_level_model == "resolved_cu":
            n1_ir, n2_ir, n1_b, n2_b = values[10:14]
            n3_ir = float(terms.get("n_2p_ir_m3", 0.0))
            n3_b = float(terms.get("n_2p_bulk_m3", 0.0))
        else:
            n1_ir = n2_ir = n3_ir = n1_b = n2_b = n3_b = 0.0
        p = self.params
        elec = terms["electrical"]
        v_ir = p.volume_ir_m3
        v_b = p.volume_bulk_m3
        f = terms["f"]
        electron_particle_global = v_ir * (f[1] + f[3]) + v_b * (f[6] + f[8])
        argon_global = v_ir * (f[0] + f[1]) + v_b * (f[5] + f[6])
        star_slice = self._extension_slices.get("ar_star")
        if star_slice is not None:
            argon_global += v_ir * f[star_slice][0] + v_b * f[star_slice][1]
        metal_global = v_ir * (f[2] + f[3]) + v_b * (f[7] + f[8])
        if self._metal_level_model == "resolved_cu" and f.size >= 14:
            metal_global += v_ir * (f[10] + f[11]) + v_b * (f[12] + f[13])
        energy_global = v_ir * f[4] + v_b * f[9]
        star_densities = values[star_slice] if star_slice is not None else (0.0, 0.0)
        hot_slice = self._extension_slices.get("two_group_hot")
        if hot_slice is not None:
            hot_frac_ir = float(values[hot_slice][0] / max(values[4], 1.0e-300))
            hot_frac_b = float(values[hot_slice][1] / max(values[9], 1.0e-300))
        else:
            hot_frac_ir = hot_frac_b = 0.0
        e_res = electron_particle_global - (
            terms["electron_source_global"] - terms["electron_loss_global"]
        )
        ar_res = argon_global - terms["argon_exchange_global"]
        m_res = metal_global - (terms["metal_source_global"] - terms["metal_loss_global"])
        en_res = energy_global - (terms["energy_in_global"] - terms["energy_loss_global"])
        validity = self.rates_validity_electron_temperature_eV
        within = True
        if validity is not None:
            temperatures = [terms["te_ir"], terms["te_bulk"]]
            if hot_slice is not None:
                temperatures.extend(
                    terms[key]
                    for key in (
                        "cold_electron_temperature_ir_eV",
                        "hot_electron_temperature_ir_eV",
                        "cold_electron_temperature_bulk_eV",
                        "hot_electron_temperature_bulk_eV",
                    )
                )
            within = bool(all(validity[0] <= float(value) <= validity[1] for value in temperatures))
        n_res = p.reservoir_density_m3
        return IrmDiagnostics(
            time_s=float(t),
            voltage_V=elec["voltage_V"],
            current_A=elec["current_A"],
            n_e_ir=terms["n_e_ir"],
            n_e_bulk=terms["n_e_bulk"],
            Te_ir_eV=terms["te_ir"],
            Te_bulk_eV=terms["te_bulk"],
            n_g_ir=n_g_ir,
            n_g_bulk=n_g_b,
            n_iA_ir=n_iA_ir,
            n_iA_bulk=n_iA_b,
            n_m_ir=n_m_ir,
            n_m_bulk=n_m_b,
            n_iM_ir=n_iM_ir,
            n_iM_bulk=n_iM_b,
            metal_ion_fraction_ir=terms["f_m_ir"],
            metal_ion_fraction_bulk=terms["f_m_b"],
            ir_argon_depletion_fraction=1.0 - n_g_ir / n_res,
            ion_impact_energy_eV=elec["ion_impact_energy_eV"],
            sputter_yield_ar=terms["y_ar"],
            sputter_yield_effective=terms["sputter_yield_effective"],
            secondary_electron_yield=elec["secondary_electron_yield"],
            target_ion_flux_m2_s=terms["target_flux"],
            target_bohm_current_A=terms["target_bohm_current_A"],
            target_bohm_to_input_current_ratio=terms["target_bohm_to_input_current_ratio"],
            target_ion_loss_per_volume_m3_s=terms["target_ion_loss_per_volume_ir"],
            sputtered_metal_source_ir_m3_s=terms["s_m"],
            self_sputter_source_ir_m3_s=terms["self_sputter_source"],
            self_sputter_fraction=terms["self_sputter_fraction"],
            electrical_power_W=elec["electrical_power_W"],
            input_current_A=terms["input_current_A"],
            effective_current_A=terms["effective_current_A"],
            bohm_supply_current_A=terms["bohm_supply_current_A"],
            current_maintenance_ratio=terms["current_maintenance_ratio"],
            current_limited=terms["current_limited"],
            ion_target_power_W=elec["ion_target_power_W"],
            see_sheath_power_W=elec["see_sheath_power_W"],
            power_deposition_model=elec["power_deposition_model"],
            fast_secondary_recapture_power_W=elec["fast_secondary_recapture_power_W"],
            fast_secondary_ir_power_W=elec["fast_secondary_ir_power_W"],
            fast_secondary_bulk_power_W=elec["fast_secondary_bulk_power_W"],
            bulk_thermal_heating_power_W=elec["bulk_thermal_heating_power_W"],
            ir_thermal_heating_power_W=elec["ir_thermal_heating_power_W"],
            see_heating_power_W=elec["see_heating_power_W"],
            other_heating_power_W=elec["other_heating_power_W"],
            plasma_potential_power_W=elec["plasma_potential_power_W"],
            absorbed_heating_power_W=elec["absorbed_heating_power_W"],
            heating_ir_power_W=elec["heating_ir_power_W"],
            heating_bulk_power_W=elec["heating_bulk_power_W"],
            see_heating_fraction_of_absorbed=elec["see_heating_fraction_of_absorbed"],
            rarefaction_frequency_per_s=terms["nu_rarefy"],
            rarefaction_ar_flux_ir_m3_s=terms["rarefy_ar_ir"],
            wall_loss_ir_ar_ion_m3_s=terms["wall_ir_ar"],
            wall_loss_ir_metal_ion_m3_s=terms["wall_ir_m"],
            wall_loss_bulk_ar_ion_m3_s=terms["wall_b_ar"],
            wall_loss_bulk_metal_ion_m3_s=terms["wall_b_m"],
            target_loss_ar_ion_ir_m3_s=terms["target_loss_ar"],
            target_loss_metal_ion_ir_m3_s=terms["target_loss_m"],
            energy_loss_ir_W_m3=terms["loss_ir"],
            energy_loss_bulk_W_m3=terms["loss_b"],
            energy_exchange_ir_W_m3=terms["p_ex_ir"],
            metal_loss_bulk_neutral_m3_s=terms["metal_loss_neutral_b"],
            metal_loss_bulk_ion_m3_s=terms["wall_b_m"],
            electron_particle_balance_residual_global_s=e_res,
            argon_nuclei_balance_residual_global_s=ar_res,
            metal_nuclei_balance_residual_global_s=m_res,
            electron_energy_balance_residual_global_W=en_res,
            ionization_source_ir_m3_s=terms["ionization_source_ir_m3_s"],
            ionization_source_bulk_m3_s=terms["ionization_source_bulk_m3_s"],
            electron_loss_ir_m3_s=terms["electron_loss_ir_m3_s"],
            electron_loss_bulk_m3_s=terms["electron_loss_bulk_m3_s"],
            within_rates_validity=within,
            rate_coefficients_ir_m3_s=dict(terms["rates_ir"]),
            rate_coefficients_bulk_m3_s=dict(terms["rates_bulk"]),
            cu_2d5_density_ir_m3=float(n1_ir),
            cu_2d3_density_ir_m3=float(n2_ir),
            cu_2p_density_ir_m3=float(n3_ir),
            cu_2d5_density_bulk_m3=float(n1_b),
            cu_2d3_density_bulk_m3=float(n2_b),
            cu_2p_density_bulk_m3=float(n3_b),
            target_metal_ion_flux_fraction=float(terms.get("target_metal_ion_flux_fraction", terms["f_m_ir"])),
            metal_elastic_loss_ir_W_m3=float(terms.get("metal_elastic_loss_ir_W_m3", 0.0)),
            metal_elastic_loss_bulk_W_m3=float(terms.get("metal_elastic_loss_bulk_W_m3", 0.0)),
            metal_energy_loss_ir_W_m3=float(terms.get("metal_energy_loss_ir_W_m3", 0.0)),
            metal_energy_loss_bulk_W_m3=float(terms.get("metal_energy_loss_bulk_W_m3", 0.0)),
            wall_energy_loss_ir_W_m3=float(terms.get("p_wall_ir", 0.0)),
            wall_energy_loss_bulk_W_m3=float(terms.get("p_wall_b", 0.0)),
            inelastic_energy_loss_ir_W_m3=float(terms.get("p_inelastic_ir", 0.0)),
            inelastic_energy_loss_bulk_W_m3=float(terms.get("p_inelastic_b", 0.0)),
            elastic_energy_loss_ir_W_m3=float(terms.get("p_elastic_ir", 0.0)),
            elastic_energy_loss_bulk_W_m3=float(terms.get("p_elastic_b", 0.0)),
            argon_refill_density_m3_s=float(terms.get("refill", 0.0)),
            argon_rarefaction_density_ir_m3_s=float(terms.get("rarefy_ar_ir", 0.0)),
            supply_voltage_V=float(elec.get("supply_voltage_V", elec.get("voltage_V", 0.0))),
            series_resistor_loss_W=float(elec.get("series_resistor_loss_W", 0.0)),
            electrical_power_from_supply_W=float(elec.get("electrical_power_from_supply_W", elec.get("electrical_power_W", 0.0))),
            circuit_kcl_relative_residual=float(elec.get("circuit_kcl_relative_residual", 0.0)),
            circuit_voltage_residual_V=float(elec.get("circuit_voltage_residual_V", 0.0)),
            circuit_voltage_limited=bool(elec.get("circuit_voltage_limited", False)),
            gas_temperature_ir_K=float(terms.get("gas_temperature_ir_K", 0.0)),
            gas_temperature_bulk_K=float(terms.get("gas_temperature_bulk_K", 0.0)),
            gas_internal_energy_density_ir_J_m3=float(terms.get("gas_internal_energy_density_ir_J_m3", 0.0)),
            gas_internal_energy_density_bulk_J_m3=float(terms.get("gas_internal_energy_density_bulk_J_m3", 0.0)),
            gas_elastic_heating_ir_W_m3=float(terms.get("gas_elastic_heating_ir_W_m3", 0.0)),
            gas_elastic_heating_bulk_W_m3=float(terms.get("gas_elastic_heating_bulk_W_m3", 0.0)),
            gas_wind_heating_ir_W_m3=float(terms.get("gas_wind_heating_ir_W_m3", 0.0)),
            gas_wall_loss_ir_W_m3=float(terms.get("gas_wall_loss_ir_W_m3", 0.0)),
            gas_wall_loss_bulk_W_m3=float(terms.get("gas_wall_loss_bulk_W_m3", 0.0)),
            gas_energy_balance_residual_ir_W_m3=float(terms.get("gas_energy_balance_residual_ir_W_m3", 0.0)),
            gas_energy_balance_residual_bulk_W_m3=float(terms.get("gas_energy_balance_residual_bulk_W_m3", 0.0)),
            ar_star_density_ir_m3=float(star_densities[0]),
            ar_star_density_bulk_m3=float(star_densities[1]),
            ar_star_ionization_source_ir_m3_s=float(terms.get("ar_star_source_ir_m3_s", 0.0)),
            ar_star_ionization_source_bulk_m3_s=float(terms.get("ar_star_source_bulk_m3_s", 0.0)),
            ar_star_stepwise_source_ir_m3_s=float(terms.get("ar_star_stepwise_source_ir_m3_s", 0.0)),
            ar_star_stepwise_source_bulk_m3_s=float(terms.get("ar_star_stepwise_source_bulk_m3_s", 0.0)),
            penning_source_ir_m3_s=float(terms.get("penning_source_ir_m3_s", 0.0)),
            penning_source_bulk_m3_s=float(terms.get("penning_source_bulk_m3_s", 0.0)),
            hot_electron_energy_fraction_ir=hot_frac_ir,
            hot_electron_energy_fraction_bulk=hot_frac_b,
            hot_electron_temperature_ir_eV=float(terms.get("hot_electron_temperature_ir_eV", 0.0)),
            hot_electron_temperature_bulk_eV=float(terms.get("hot_electron_temperature_bulk_eV", 0.0)),
            cold_electron_temperature_ir_eV=float(terms.get("cold_electron_temperature_ir_eV", 0.0)),
            cold_electron_temperature_bulk_eV=float(terms.get("cold_electron_temperature_bulk_eV", 0.0)),
            hot_electron_loss_fraction_ir=float(terms.get("hot_electron_loss_fraction_ir", 0.0)),
            hot_electron_loss_fraction_bulk=float(terms.get("hot_electron_loss_fraction_bulk", 0.0)),
        )

    def initial_state_guess(
        self,
        *,
        electron_density_m3: float = 1.0e15,
        electron_temperature_eV: float = 2.0,
        metal_ion_fraction: float = 0.1,
        metal_neutral_density_m3: float = 1.0e13,
        bulk_scale: float = 1.0,
    ) -> np.ndarray:
        """Return a positive, physically plausible initial state for periodic iteration."""
        n_e = float(electron_density_m3)
        te = float(electron_temperature_eV)
        mf = float(metal_ion_fraction)
        if not (n_e > 0.0 and te > 0.0 and 0.0 <= mf < 1.0 and metal_neutral_density_m3 > 0.0 and bulk_scale > 0.0):
            raise ValueError("invalid initial-state parameters")
        n_res = self.params.reservoir_density_m3
        n_iM = n_e * mf
        n_iA = n_e * (1.0 - mf)
        w = 1.5 * n_e * ELEMENTARY_CHARGE_C * te
        n_m = float(metal_neutral_density_m3)
        ir = [n_res, n_iA, n_m, n_iM, w]
        bulk = [n_res, n_iA * bulk_scale, n_m * bulk_scale, n_iM * bulk_scale, w * bulk_scale]
        state = np.array(ir + bulk, dtype=float)
        if self._metal_level_model == "resolved_cu":
            # Log-state periodic integration requires strictly positive
            # components; seed excited Cu levels at a negligible positive floor.
            seed = 1.0e-12 * n_e
            state = np.concatenate([state, np.full(4, seed, dtype=float)])
        extensions: list[float] = []
        if "neutral_gas_energy" in self._extension_slices:
            e_g = 1.5 * n_res * KB_J_PER_K * self.params.gas_temperature_K
            extensions.extend([e_g, e_g])
        if "ar_star" in self._extension_slices:
            star_seed = max(float(self.params.ar_star_initial_density_m3), 1.0e-12 * n_e)
            extensions.extend([star_seed, star_seed * bulk_scale])
        if "two_group_hot" in self._extension_slices:
            f_hot = self.params.two_group_hot_fraction
            extensions.extend([f_hot * w, f_hot * w * bulk_scale])
        if extensions:
            state = np.concatenate([state, np.array(extensions, dtype=float)])
        return state


def _validity_bounds(dataset: RateDataset) -> tuple[float, float] | None:
    validity = dataset.validity.get("electron_temperature_eV")
    if (
        isinstance(validity, (list, tuple))
        and len(validity) == 2
        and all(isinstance(v, (int, float)) for v in validity)
    ):
        return float(validity[0]), float(validity[1])
    return None
