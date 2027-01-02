"""Independent single-zone 0D HiPIMS ionization-region model (Phase 13).

Unlike the fast-mixing single-zone surrogate based on collapsing the two-zone
model, this module solves a true 5-state single-zone IRM:

    [n_Ar_ground, n_Ar+, n_M_neutral, n_M+, w_e]

with direct target loss, direct wall/diffusion loss, direct reservoir refill
and metal neutral loss.  It intentionally keeps the same electrical target
closure, waveform and rate datasets as the two-zone model so geometry and
transport-mapping differences can be separated from resolved-level dynamics.
It supports the lumped metal excitation/ionization network (the published
Raadu/Gudmundsson single-zone comparison basis); resolved Cu uses the
two-zone model.
"""

from __future__ import annotations

import math
import time
import warnings
from dataclasses import dataclass
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

from pvdplasmatwin.constants import ELEMENTARY_CHARGE_C
from pvdplasmatwin.data.metal_targets import MetalTarget
from pvdplasmatwin.data.rates import RateDataset, RateIntegrationWarning
from pvdplasmatwin.discharge.irm import (
    HipimsIrmModel,
    HipimsWaveform,
    IrmParameters,
)

SINGLE_ZONE_STATE_NAMES = (
    "ir_ground_ar_density_m3",
    "ir_ar_ion_density_m3",
    "ir_metal_neutral_density_m3",
    "ir_metal_ion_density_m3",
    "ir_electron_energy_density_J_m3",
)
_TE_FACTOR = 2.0 / (3.0 * ELEMENTARY_CHARGE_C)


class SingleZoneIrmModel(HipimsIrmModel):
    """True 5-state single-zone IRM sharing rate/electrical helpers with the two-zone model."""

    def __init__(
        self,
        ar_rates: RateDataset,
        metal_rates: RateDataset,
        target: MetalTarget,
        params: IrmParameters,
        waveform: HipimsWaveform,
    ):
        if params.metal_level_model != "lumped":
            raise ValueError("SingleZoneIrmModel currently supports metal_level_model='lumped' only")
        if params.low_te_collision_model != "published_only":
            raise ValueError("SingleZoneIrmModel currently supports published_only rates only")
        if params.current_closure == "predicted" or params.circuit_model != "ideal_waveform":
            raise ValueError(
                "SingleZoneIrmModel supports imposed/bohm_limited current closure with ideal_waveform circuit only"
            )
        # Parent initializes rate tables, electrical terms, target closure and
        # waveform validation; only the balance/state layout is overridden.
        super().__init__(ar_rates, metal_rates, target, params, waveform)
        # In a single-zone model there is no separate bulk volume; the
        # diffusion/outflow boundary area defaults to the target/IR boundary
        # area unless an explicit effective IR wall area is supplied.
        single_wall_area = (
            params.effective_wall_loss_area_ir_m2
            if params.effective_wall_loss_area_ir_m2 > 0.0
            else params.target_area_m2
        )
        self._single_wall_prefactor = (
            params.edge_to_center_ratio * single_wall_area / params.volume_ir_m3
        )

    @property
    def state_size(self) -> int:
        return 5

    @property
    def state_names(self) -> tuple[str, ...]:
        return SINGLE_ZONE_STATE_NAMES

    def initial_state_guess(
        self,
        *,
        electron_density_m3: float = 1.0e15,
        electron_temperature_eV: float = 2.0,
        metal_ion_fraction: float = 0.1,
        metal_neutral_density_m3: float = 1.0e13,
        bulk_scale: float = 1.0,
    ) -> np.ndarray:
        n_e = float(electron_density_m3)
        te = float(electron_temperature_eV)
        mf = float(metal_ion_fraction)
        if not (n_e > 0.0 and te > 0.0 and 0.0 <= mf < 1.0 and metal_neutral_density_m3 > 0.0):
            raise ValueError("invalid initial-state parameters")
        w = 1.5 * n_e * ELEMENTARY_CHARGE_C * te
        return np.array(
            [
                self.params.reservoir_density_m3,
                n_e * (1.0 - mf),
                float(metal_neutral_density_m3),
                n_e * mf,
                w,
            ],
            dtype=float,
        )

    def global_totals(self, y) -> np.ndarray:
        raise NotImplementedError("SingleZoneIrmModel has a 5-state single-zone state; use evaluate()/simulate_single_zone_pulse()")

    def state_quantities(self, y) -> dict[str, Any]:
        raise NotImplementedError("SingleZoneIrmModel has a 5-state single-zone state; use evaluate()/simulate_single_zone_pulse()")

    def diagnostics(self, t: float, y) -> Any:
        raise NotImplementedError("SingleZoneIrmModel has a 5-state single-zone state; use evaluate()/simulate_single_zone_pulse()")

    def _unpack(self, y) -> tuple[float, float, float, float, float]:
        arr = np.asarray(y, dtype=float)
        if arr.ndim != 1 or arr.size != 5:
            raise ValueError(f"single-zone state must have length 5; got shape {arr.shape}")
        if not np.all(np.isfinite(arr)):
            raise ValueError("state must contain only finite values")
        n_g, n_iA, n_m, n_iM, w = (float(v) for v in arr)
        if n_g <= 0.0 or w <= 0.0 or n_iA < 0.0 or n_m < 0.0 or n_iM < 0.0 or n_iA + n_iM <= 0.0:
            raise ValueError("single-zone state outside physical domain")
        return n_g, n_iA, n_m, n_iM, w

    def evaluate(self, t: float, y) -> dict[str, Any]:
        p = self.params
        e = ELEMENTARY_CHARGE_C
        n_g, n_iA, n_m, n_iM, w = self._unpack(y)
        ne = n_iA + n_iM
        te = _TE_FACTOR * w / ne
        rates = self.rate_coefficients(te)
        frac_m_density = n_iM / ne
        u_ar = self._bohm_ar * math.sqrt(te)
        u_m = self._bohm_metal * math.sqrt(te)
        flux_ar = n_iA * u_ar
        flux_m = n_iM * u_m
        total_flux = flux_ar + flux_m
        frac_m_flux = flux_m / total_flux if total_flux > 0.0 else 0.0
        frac_ar_flux = flux_ar / total_flux if total_flux > 0.0 else 0.0
        voltage, current = self.waveform.sample(t)
        effective_current, bohm_supply, _ = self.effective_target_current(
            voltage, current, n_iA_ir=n_iA, n_iM_ir=n_iM, te_ir=te,
            metal_ion_fraction=frac_m_flux,
        )
        elec = self.electrical_terms(voltage, effective_current, metal_ion_fraction=frac_m_flux)
        elec["input_current_A"] = float(current)
        elec["effective_current_A"] = float(effective_current)
        elec["bohm_supply_current_A"] = float(bohm_supply)
        predicted_mode = p.current_closure == "predicted"
        elec["current_limited"] = bool(
            (not predicted_mode) and current > 0.0
            and effective_current < current - 1.0e-12 * max(current, 1.0)
        )
        elec["current_maintenance_ratio"] = float(bohm_supply / current) if current > 0.0 else float("nan")

        r_t = elec["target_ion_loss_per_volume_ir_m3_s"]
        y_ar = elec["sputter_yield_ar"]
        y_eff = (1.0 - frac_m_flux) * y_ar + frac_m_flux * p.self_sputter_yield_ratio * y_ar
        s_m = r_t * y_eff
        target_loss_ar = r_t * frac_ar_flux
        target_loss_m = r_t * frac_m_flux

        wall_pref = self._single_wall_prefactor
        wall_ar = wall_pref * u_ar * n_iA
        wall_m = wall_pref * u_m * n_iM

        src_ar = rates["ar_ionization"] * ne * n_g
        src_m = rates["metal_ionization"] * ne * n_m
        n_res = p.reservoir_density_m3
        refill = p.gas_exchange_frequency_per_s * (n_res - n_g)
        metal_loss = p.metal_loss_frequency_per_s * n_m
        nu_rarefy = p.rarefaction_coupling * s_m / n_res
        rarefy_ar = nu_rarefy * n_g

        f_g = refill - src_ar + target_loss_ar + wall_ar - rarefy_ar
        f_iA = src_ar - target_loss_ar - wall_ar
        f_m = s_m - src_m - metal_loss
        f_iM = src_m - target_loss_m - wall_m

        eps_wall = p.wall_kinetic_energy_factor * te + p.wall_sheath_energy_eV
        p_ar_inelastic = e * ne * n_g * (
            rates["ar_ionization"] * self._energy_loss_eV["ar_ionization"]
            + rates["ar_excitation"] * self._energy_loss_eV["ar_excitation"]
        )
        metal_ion_loss = self._metal_ionization.energy_loss_at_temperature_eV(te)
        metal_exc_loss = (
            self._metal_excitation.energy_loss_at_temperature_eV(te)
            if self._metal_excitation is not None else 0.0
        )
        p_metal_inelastic = e * ne * n_m * (
            rates["metal_ionization"] * metal_ion_loss
            + rates.get("metal_excitation", 0.0) * metal_exc_loss
        )
        p_elastic = self._alpha_elastic_ar * rates["ar_elastic"] * n_g * w
        metal_elastic = 0.0
        if p.include_theoretical_metal_elastic and self.target.element in ("Al", "Cu"):
            from pvdplasmatwin.data.collision_models import theoretical_elastic_energy_loss_rate_W_m3
            metal_elastic = theoretical_elastic_energy_loss_rate_W_m3(
                self.target.element,
                electron_temperature_eV=te,
                electron_density_m3=ne,
                neutral_density_m3=n_m,
            )
            p_elastic += metal_elastic
        p_wall = e * eps_wall * (r_t + wall_ar + wall_m)
        loss = p_ar_inelastic + p_metal_inelastic + p_elastic + p_wall
        p_in = elec["absorbed_heating_power_W"] / p.volume_ir_m3
        f_w = p_in - loss

        electron_source = src_ar + src_m
        electron_loss = r_t + wall_ar + wall_m
        energy_loss = p.volume_ir_m3 * loss
        energy_in = elec["absorbed_heating_power_W"]
        return {
            "f": np.array([f_g, f_iA, f_m, f_iM, f_w], dtype=float),
            "n_e": ne,
            "Te_eV": te,
            "electron_particle_balance_residual": p.volume_ir_m3 * (f_iA + f_iM) - p.volume_ir_m3 * (electron_source - electron_loss),
            "metal_nuclei_balance_residual": p.volume_ir_m3 * (f_m + f_iM) - p.volume_ir_m3 * (s_m - target_loss_m - wall_m - metal_loss),
            "argon_nuclei_balance_residual": p.volume_ir_m3 * (f_g + f_iA) - p.volume_ir_m3 * (refill - rarefy_ar),
            "electron_energy_balance_residual": p.volume_ir_m3 * f_w - (energy_in - energy_loss),
            "terms": {
                "f": np.array([f_g, f_iA, f_m, f_iM, f_w], dtype=float),
                "n_g": n_g, "n_iA": n_iA, "n_m": n_m, "n_iM": n_iM, "w": w,
                "Te_eV": te, "n_e": ne,
                "metal_ion_fraction": frac_m_density,
                "target_metal_ion_flux_fraction": frac_m_flux,
                "argon_depletion_fraction": 1.0 - n_g / n_res,
                "electrical": elec,
                "input_current_A": float(current),
                "effective_current_A": float(effective_current),
                "bohm_supply_current_A": float(bohm_supply),
                "current_limited": bool(elec["current_limited"]),
                "current_maintenance_ratio": float(elec["current_maintenance_ratio"]),
                "target_ion_loss_per_volume_ir": r_t,
                "target_loss_ar": target_loss_ar,
                "target_loss_m": target_loss_m,
                "s_m": s_m,
                "wall_ar": wall_ar,
                "wall_m": wall_m,
                "refill": refill,
                "rarefy_ar": rarefy_ar,
                "nu_rarefy": nu_rarefy,
                "src_ar": src_ar,
                "src_m": src_m,
                "p_ar_inelastic": p_ar_inelastic,
                "p_metal_inelastic": p_metal_inelastic,
                "p_elastic": p_elastic,
                "p_wall": p_wall,
                "metal_elastic_loss_W_m3": metal_elastic,
                "electron_source_global": p.volume_ir_m3 * electron_source,
                "electron_loss_global": p.volume_ir_m3 * electron_loss,
                "argon_exchange_global": p.volume_ir_m3 * refill,
                "metal_source_global": p.volume_ir_m3 * s_m,
                "metal_loss_global": p.volume_ir_m3 * (target_loss_m + wall_m + metal_loss),
                "energy_in_global": energy_in,
                "energy_loss_global": energy_loss,
                "global_source_vector": np.array(
                    [p.volume_ir_m3 * electron_source, p.volume_ir_m3 * electron_loss,
                     p.volume_ir_m3 * refill, p.volume_ir_m3 * s_m,
                     p.volume_ir_m3 * (target_loss_m + wall_m + metal_loss), energy_in, energy_loss],
                    dtype=float,
                ),
                "rates": rates,
            },
        }

    def rhs_and_balance(self, t: float, y) -> tuple[np.ndarray, dict[str, Any]]:
        res = self.evaluate(t, y)
        return res["f"], res["terms"]

    def rhs(self, t: float, y) -> np.ndarray:
        return self.rhs_and_balance(t, y)[0]

    def observables(self, t: float, y) -> dict[str, float]:
        terms = self.evaluate(t, y)["terms"]
        return {
            "time_s": float(t),
            "electron_temperature_eV": float(terms["Te_eV"]),
            "electron_density_m3": float(terms["n_e"]),
            "metal_ion_fraction": float(terms["metal_ion_fraction"]),
            "argon_depletion_fraction": float(terms["argon_depletion_fraction"]),
            "target_metal_ion_flux_fraction": float(terms["target_metal_ion_flux_fraction"]),
            "effective_current_A": float(terms["effective_current_A"]),
            "bohm_supply_current_A": float(terms["bohm_supply_current_A"]),
            "current_maintenance_ratio": float(terms["current_maintenance_ratio"]),
            "series_resistor_loss_W": float(terms["electrical"].get("series_resistor_loss_W", 0.0)),
        }


@dataclass
class SinglePulseResult:
    times_s: np.ndarray
    states: np.ndarray
    sample: dict[str, float]
    peak_Te_eV: float
    peak_Te_time_s: float
    peak_ne_m3: float
    peak_metal_ion_fraction: float
    max_argon_depletion_fraction: float
    nfev: int
    elapsed_s: float


def simulate_single_zone_pulse(
    model: SingleZoneIrmModel,
    y0: np.ndarray,
    *,
    window_s: float,
    target_time_s: float,
    n_output: int = 201,
    rtol: float = 1.0e-6,
    method: str = "BDF",
) -> SinglePulseResult:
    """Integrate a single pulse/period window and evaluate observables at target_time_s."""
    started = time.perf_counter()
    times = np.unique(np.concatenate([np.linspace(0.0, float(window_s), int(n_output)), [float(target_time_s)]]))
    period = float(window_s)
    y_init = np.asarray(y0, dtype=float)
    model.rhs(0.0, y_init)

    def fun(t: float, z: np.ndarray) -> np.ndarray:
        y = np.exp(z)
        rhs = model.rhs(t, y)
        return rhs / y

    def density_event(t, z):
        y = np.exp(z)
        return float(y[1] + y[3] - 1.0e8)

    def te_event(t, z):
        y = np.exp(z)
        ne = y[1] + y[3]
        return float(_TE_FACTOR * y[4] / max(ne, 1e-300) - 5.0e-3)

    density_event.terminal = True  # type: ignore[attr-defined]
    density_event.direction = -1.0  # type: ignore[attr-defined]
    te_event.terminal = True  # type: ignore[attr-defined]
    te_event.direction = -1.0  # type: ignore[attr-defined]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RateIntegrationWarning)
        sol = solve_ivp(
            fun, (0.0, period), np.log(y_init), method=method, t_eval=times,
            rtol=float(rtol), atol=1.0e-9, events=[density_event, te_event],
        )
    if not sol.success or sol.y.shape[1] != times.size:
        raise RuntimeError(f"single-zone pulse integration failed: {sol.message}")
    states = np.exp(sol.y.T)
    idx = int(np.argmin(np.abs(times - float(target_time_s))))
    observables = [model.observables(float(t), y) for t, y in zip(times, states)]
    te_arr = np.array([o["electron_temperature_eV"] for o in observables])
    ne_arr = np.array([o["electron_density_m3"] for o in observables])
    mf_arr = np.array([o["metal_ion_fraction"] for o in observables])
    dep_arr = np.array([o["argon_depletion_fraction"] for o in observables])
    return SinglePulseResult(
        times_s=times,
        states=states,
        sample=observables[idx],
        peak_Te_eV=float(np.max(te_arr)),
        peak_Te_time_s=float(times[int(np.argmax(te_arr))]),
        peak_ne_m3=float(np.max(ne_arr)),
        peak_metal_ion_fraction=float(np.max(mf_arr)),
        max_argon_depletion_fraction=float(np.max(dep_arr)),
        nfev=int(sol.nfev),
        elapsed_s=time.perf_counter() - started,
    )
