"""Conservative reduced Cu multi-level kinetics and Fig.1 energy-loss audit.

This module implements the Phase 12 resolved Cu subsystem:

- populations cover Cu(3d10 4s 2S1/2), Cu(3d9 4s2 2D5/2), Cu(3d9 4s2 2D3/2),
  Cu(3d10 4p 2P1/2,3/2), and Cu+;
- all populations are fractions of total Cu nuclei and sum to unity, so absolute
  populations are conserved even when the ground-state fraction changes;
- electron-impact excitation, mixing, superelastic de-excitation, radiative
  decay of 2P, ground and stepwise ionization, plus optional Ar+ charge transfer
  and Ar* Penning ionization from the local Gudmundsson 2022 Table 1 metadata;
- electron energy loss counts excitation/de-excitation/mixing and ionization
  thresholds once (no duplicate lumped excitation channel).

The underlying rate coefficients are evaluated from the local Gudmundsson
Table 1 cold-electron fits; this module contains no redistributed raw tables.
"""

from __future__ import annotations

import math
from typing import Any, Mapping, Sequence

import numpy as np

from pvdplasmatwin.constants import AVOGADRO_PER_MOL, ELECTRON_MASS_KG, ELEMENTARY_CHARGE_C
from pvdplasmatwin.data.collision_models import (
    theoretical_elastic_maxwellian_rate,
    theoretical_elastic_model_metadata,
)

CU_LEVEL_ORDER = ("2S1/2", "2D5/2", "2D3/2", "2P", "Cu+")
CU_LEVEL_ENERGIES_EV = {"ground": 0.0, "2D5/2": 1.39, "2D3/2": 1.64, "2P": 3.8033, "ionization": 7.726}
CU_ATOMIC_MASS_KG = 0.063546 / AVOGADRO_PER_MOL
CU_GROUND_IONIZATION_ENERGY_EV = 7.726


def _fit_array(fit: Mapping[str, Any], te: np.ndarray) -> np.ndarray:
    form = str(fit.get("form", "")).strip()
    if form == "power_exp":
        return float(fit["prefactor"]) * te ** float(fit["power"]) * np.exp(-float(fit["exp_coeff"]) / te)
    if form == "linear":
        return float(fit["a"]) + float(fit["b"]) * te
    if form == "linear_exp":
        return (float(fit["a"]) + float(fit["b"]) * te) * np.exp(float(fit["exp_coeff"]) / te)
    if form == "quadratic":
        return float(fit["c"]) * te**2 + float(fit["b"]) * te + float(fit["a"])
    if form == "constant":
        return np.full_like(te, float(fit["value"]))
    if form == "einstein_A":
        return np.full_like(te, float(fit["value"]))
    raise ValueError(f"unsupported rate fit form {form!r}")


def _einstein_A(table_payload: Mapping[str, Any], process_id: str) -> float:
    by_id = {reaction["process_id"]: reaction for reaction in table_payload["reactions"]}
    fit = by_id.get(process_id, {}).get("cold_electron_fit", {})
    if str(fit.get("form", "")).strip() != "einstein_A":
        raise ValueError(f"missing Einstein A radiative decay fit for {process_id!r}")
    return float(fit["value"])


def _heavy_rates(table_payload: Mapping[str, Any]) -> tuple[float, float]:
    heavy = {
        entry["process_id"]: float(entry["rate_coefficient_m3_s"])
        for entry in table_payload.get("heavy_particle_processes", [])
        if "process_id" in entry and "rate_coefficient_m3_s" in entry
    }
    return (
        float(heavy.get("cu_charge_transfer_ar_plus", 0.0)),
        float(heavy.get("cu_penning_ar_metastable", 0.0)),
    )


def cu_level_rate_arrays(table_payload: Mapping[str, Any], te: np.ndarray) -> dict[str, np.ndarray]:
    """Evaluate all required Gudmundsson 2022 Table 1 fits on a Te grid [eV]."""
    temps = np.asarray(te, dtype=float)
    if temps.ndim != 1 or temps.size == 0 or np.any(~np.isfinite(temps)) or np.any(temps <= 0.0):
        raise ValueError("Te must be a finite positive 1-D array")
    by_id = {reaction["process_id"]: reaction for reaction in table_payload["reactions"]}

    def fit(pid: str) -> np.ndarray:
        if pid not in by_id:
            raise ValueError(f"Cu kinetics table lacks process {pid!r}")
        return np.maximum(_fit_array(by_id[pid]["cold_electron_fit"], temps), 0.0)

    k12 = fit("cu_mixing_2d5_to_2d3")
    # Detailed balance: g(2D5)/g(2D3) = 6/4, delta E = 0.25 eV.
    k21 = (6.0 / 4.0) * np.exp(0.25 / temps) * k12
    return {
        "k01": fit("cu_excitation_2d5_2"),
        "k02": fit("cu_excitation_2d3_2"),
        "k03": fit("cu_excitation_2p"),
        "k10": fit("cu_deexcitation_2d5_ground"),
        "k20": fit("cu_deexcitation_2d3_ground"),
        "k30": fit("cu_deexcitation_2p_ground"),
        "k12": k12,
        "k21": k21,
        "k_iz0": fit("cu_ionization"),
        "k_iz1": fit("cu_stepwise_ionization_2d5"),
        "k_iz2": fit("cu_stepwise_ionization_2d3"),
        "k_iz3": fit("cu_stepwise_ionization_2p"),
    }


def simulate_resolved_cu_kinetics_periodic(
    table_payload: Mapping[str, Any],
    *,
    times_s: Sequence[float],
    electron_temperature_eV: Sequence[float],
    electron_density_m3: Sequence[float],
    total_cu_density_m3: float | Sequence[float] | None = None,
    ar_plus_density_m3: Sequence[float] | None = None,
    ar_star_density_m3: Sequence[float] | None = None,
    initial_fractions: Sequence[float] | None = None,
    max_periods: int = 30,
    relative_tolerance: float = 1.0e-6,
) -> dict[str, Any]:
    """Solve periodic conservative Cu(2S,2D5,2D3,2P,Cu+) fractions.

    ``total_cu_density_m3`` is the total Cu nuclei density (ground+excited+Cu+)
    supplied by the IRM/transport trajectory.  Absolute level densities are
    ``fraction * total_cu_density_m3`` and therefore conserve the total Cu
    population exactly by construction.  The fractions obey ``sum(f)=1`` at
    every time; the ground-state fraction is dynamic and is not held fixed.
    """
    from scipy.integrate import solve_ivp

    t = np.asarray(times_s, dtype=float)
    te = np.asarray(electron_temperature_eV, dtype=float)
    ne = np.asarray(electron_density_m3, dtype=float)
    if t.ndim != 1 or te.shape != t.shape or ne.shape != t.shape:
        raise ValueError("times_s, electron_temperature_eV and electron_density_m3 must be 1-D with equal length")
    if t.size < 2 or not np.all(np.diff(t) > 0.0) or abs(t[0]) > 1.0e-15:
        raise ValueError("times_s must be strictly increasing and start at 0")
    if np.any(~np.isfinite(te)) or np.any(te <= 0.0) or np.any(~np.isfinite(ne)) or np.any(ne < 0.0):
        raise ValueError("Te must be finite and > 0; ne must be finite and >= 0")
    period_s = float(t[-1])
    if not (math.isfinite(period_s) and period_s > 0.0):
        raise ValueError("period must be positive")
    if int(max_periods) < 1:
        raise ValueError("max_periods must be >= 1")

    if total_cu_density_m3 is None:
        n_total_cu = np.ones_like(t)
        total_cu_source = "unit_normalization_not_physical_density"
    else:
        n_total_cu = np.asarray(total_cu_density_m3, dtype=float)
        if n_total_cu.ndim == 0:
            n_total_cu = np.full_like(t, float(n_total_cu))
        if n_total_cu.shape != t.shape or np.any(~np.isfinite(n_total_cu)) or np.any(n_total_cu < 0.0):
            raise ValueError("total_cu_density_m3 must be finite, non-negative and broadcastable to times_s")
        total_cu_source = "prescribed_total_cu_nuclei_trajectory"

    def optional_series(values: Sequence[float] | None) -> np.ndarray:
        if values is None:
            return np.zeros_like(t)
        arr = np.asarray(values, dtype=float)
        if arr.shape != t.shape or np.any(~np.isfinite(arr)) or np.any(arr < 0.0):
            raise ValueError("optional density arrays must be finite, non-negative and match times_s")
        return arr

    n_ar_plus = optional_series(ar_plus_density_m3)
    n_ar_star = optional_series(ar_star_density_m3)

    if initial_fractions is None:
        f_start = np.array([1.0, 0.0, 0.0, 0.0, 0.0], dtype=float)
    else:
        f_start = np.asarray(initial_fractions, dtype=float)
        if f_start.shape != (5,) or np.any(~np.isfinite(f_start)) or np.any(f_start < 0.0):
            raise ValueError("initial_fractions must be five finite non-negative values")
        if not math.isclose(float(np.sum(f_start)), 1.0, rel_tol=0.0, abs_tol=1.0e-9):
            raise ValueError("initial_fractions must sum to 1")
        f_start = f_start.copy()

    rates = cu_level_rate_arrays(table_payload, te)
    a32 = _einstein_A(table_payload, "cu_deexcitation_2p_to_2d3")
    a31 = _einstein_A(table_payload, "cu_deexcitation_2p_to_2d5")
    a30 = _einstein_A(table_payload, "cu_deexcitation_2p_to_ground_rad")
    k_ct, k_pen = _heavy_rates(table_payload)
    ct_grid = k_ct * n_ar_plus
    pen_grid = k_pen * n_ar_star

    def at(arr: np.ndarray, time_s: float) -> float:
        return float(np.interp(time_s, t, arr))

    def rhs(time_s: float, f: np.ndarray) -> np.ndarray:
        # f = [2S, 2D5/2, 2D3/2, 2P, Cu+]
        fg, f1, f2, f3, _fi = (float(v) for v in f)
        ne_t = at(ne, time_s)
        k01 = at(rates["k01"], time_s)
        k02 = at(rates["k02"], time_s)
        k03 = at(rates["k03"], time_s)
        k10 = at(rates["k10"], time_s)
        k20 = at(rates["k20"], time_s)
        k30 = at(rates["k30"], time_s)
        k12 = at(rates["k12"], time_s)
        k21 = at(rates["k21"], time_s)
        kiz0 = at(rates["k_iz0"], time_s)
        kiz1 = at(rates["k_iz1"], time_s)
        kiz2 = at(rates["k_iz2"], time_s)
        kiz3 = at(rates["k_iz3"], time_s)
        ct = at(ct_grid, time_s)
        pen = at(pen_grid, time_s)

        # Electron-impact transitions
        r01 = ne_t * k01 * fg
        r02 = ne_t * k02 * fg
        r03 = ne_t * k03 * fg
        r10 = ne_t * k10 * f1
        r20 = ne_t * k20 * f2
        r30 = ne_t * k30 * f3
        r12 = ne_t * k12 * f1
        r21 = ne_t * k21 * f2
        # Radiative decay of 2P
        rad_g = a30 * f3
        rad_1 = a31 * f3
        rad_2 = a32 * f3
        # Heavy-particle ionization: Ar+ charge transfer from Cu ground;
        # Ar* Penning from Cu ground and 2D5/2, 2D3/2 (reaction metadata scope).
        ion_ct = ct * fg
        ion_pen_g = pen * fg
        ion_pen_1 = pen * f1
        ion_pen_2 = pen * f2
        # Electron-impact ionization
        ion_e0 = ne_t * kiz0 * fg
        ion_e1 = ne_t * kiz1 * f1
        ion_e2 = ne_t * kiz2 * f2
        ion_e3 = ne_t * kiz3 * f3

        df0 = -(r01 + r02 + r03) + (r10 + r20 + r30) + rad_g - ion_ct - ion_pen_g - ion_e0
        df1 = r01 - r10 - r12 + r21 + rad_1 - ion_pen_1 - ion_e1
        df2 = r02 - r20 + r12 - r21 + rad_2 - ion_pen_2 - ion_e2
        df3 = r03 - r30 - rad_g - rad_1 - rad_2 - ion_e3
        dfi = ion_ct + ion_pen_g + ion_pen_1 + ion_pen_2 + ion_e0 + ion_e1 + ion_e2 + ion_e3
        return np.array([df0, df1, df2, df3, dfi], dtype=float)

    history: list[float] = []
    converged = False
    message = ""
    f_iter = f_start.copy()
    for period_index in range(1, int(max_periods) + 1):
        sol = solve_ivp(
            rhs,
            (0.0, period_s),
            f_iter,
            method="RK45",
            t_eval=t,
            rtol=float(relative_tolerance),
            atol=1.0e-13,
            max_step=period_s / 200.0,
        )
        if not sol.success or sol.y.shape[1] != t.size:
            return {
                "method": "periodic_conservative_resolved_cu_kinetics",
                "scope_note": "Conservative Cu multi-level fractions coupled to prescribed Te/ne trajectory.",
                "converged": False,
                "periods_run": period_index,
                "message": f"period integration failed: {sol.message}",
                "period_change_history": history,
                "times_s": t,
                "fractions": None,
            }
        f_end = np.asarray(sol.y[:, -1], dtype=float)
        # Normalize only round-off; large conservation drift is reported below.
        f_end = np.maximum(f_end, 0.0)
        f_end /= float(np.sum(f_end))
        change = float(np.max(np.abs(f_end - f_iter)))
        history.append(change)
        f_iter = f_end.copy()
        if change <= float(relative_tolerance) * max(1.0, float(np.max(np.abs(f_end)))):
            converged = True
            message = "periodic steady state reached"
            break
    else:
        message = "periodic steady state not reached within max_periods"

    sol = solve_ivp(
        rhs,
        (0.0, period_s),
        f_iter,
        method="RK45",
        t_eval=t,
        rtol=float(relative_tolerance),
        atol=1.0e-13,
        max_step=period_s / 200.0,
    )
    if not sol.success or sol.y.shape[1] != t.size:
        raise RuntimeError(f"final periodic trajectory integration failed: {sol.message}")
    raw_f = np.asarray(sol.y.T, dtype=float)
    min_fraction_raw = float(np.min(raw_f))
    max_conservation_error_raw = float(np.max(np.abs(np.sum(raw_f, axis=1) - 1.0)))
    # Sanitize only after recording the raw conservation diagnostics.
    f = np.maximum(raw_f, 0.0)
    f /= np.sum(f, axis=1, keepdims=True)
    f0, f1, f2, f3, fi = (f[:, i] for i in range(5))

    # Electron-impact ionization rate density [m^-3 s^-1]
    electron_ion_factor = (
        rates["k_iz0"] * f0 + rates["k_iz1"] * f1 + rates["k_iz2"] * f2 + rates["k_iz3"] * f3
    )
    electron_ionization_per_vol = ne * n_total_cu * electron_ion_factor
    heavy_ion_factor = (
        ct_grid * f0
        + pen_grid * (f0 + f1 + f2)
    )
    heavy_ionization_per_vol = n_total_cu * heavy_ion_factor

    # Net electron energy loss per Cu nucleus [eV/s]; positive = electron loss.
    loss_per_cu_eV_s = ne * (
        rates["k01"] * f0 * 1.39
        + rates["k02"] * f0 * 1.64
        + rates["k03"] * f0 * 3.8033
        - rates["k10"] * f1 * 1.39
        - rates["k20"] * f2 * 1.64
        - rates["k30"] * f3 * 3.8033
        + rates["k12"] * f1 * 0.25
        - rates["k21"] * f2 * 0.25
        + rates["k_iz0"] * f0 * CU_GROUND_IONIZATION_ENERGY_EV
        + rates["k_iz1"] * f1 * 6.34
        + rates["k_iz2"] * f2 * 6.04
        + rates["k_iz3"] * f3 * 3.94
    )
    energy_loss_rate_W_m3 = ELEMENTARY_CHARGE_C * n_total_cu * loss_per_cu_eV_s
    denominator = ne * electron_ion_factor
    energy_per_ionization = np.where(
        denominator > 0.0, loss_per_cu_eV_s / np.where(denominator > 0.0, denominator, 1.0), np.inf
    )
    ground_safe = np.maximum(f0, 1.0e-300)
    return {
        "method": "periodic_conservative_resolved_cu_kinetics",
        "scope_note": (
            "Conservative Cu(2S,2D5/2,2D3/2,2P,Cu+) fractions driven by prescribed Te/ne and total Cu "
            "nuclei density; ground state is dynamic and sum(f)=1. Rates from Gudmundsson 2022 Table 1 "
            "cold-electron fits; validity Te=1-7 eV, outside flagged by caller."
        ),
        "converged": converged,
        "periods_run": len(history),
        "message": message,
        "max_period_change": history[-1] if history else None,
        "period_change_history": history,
        "relative_tolerance": float(relative_tolerance),
        "period_s": period_s,
        "times_s": t,
        "total_cu_source": total_cu_source,
        "total_cu_density_m3": n_total_cu,
        "fraction_2S_ground": f0,
        "fraction_2D5_2": f1,
        "fraction_2D3_2": f2,
        "fraction_2P": f3,
        "fraction_Cu_plus": fi,
        "fraction_sum": np.sum(f, axis=1),
        "max_population_conservation_error": max_conservation_error_raw,
        "min_raw_fraction": min_fraction_raw,
        "fractions_physical_bounds": bool(min_fraction_raw >= -1.0e-9),
        "n_ground_2S_m3": f0 * n_total_cu,
        "n_2D5_2_m3": f1 * n_total_cu,
        "n_2D3_2_m3": f2 * n_total_cu,
        "n_2P_m3": f3 * n_total_cu,
        "n_Cu_plus_m3": fi * n_total_cu,
        "x_2D5_2_over_ground": f1 / ground_safe,
        "x_2D3_2_over_ground": f2 / ground_safe,
        "x_2P_over_ground": f3 / ground_safe,
        "metastable_total_over_ground": (f1 + f2 + f3) / ground_safe,
        "peak_metastable_total_over_ground": float(np.max((f1 + f2 + f3) / ground_safe)),
        "final_metastable_total_over_ground": float((f1 + f2 + f3)[-1] / ground_safe[-1]),
        "electron_ionization_rate_per_vol_m3_s": electron_ionization_per_vol,
        "heavy_particle_ionization_rate_per_vol_m3_s": heavy_ionization_per_vol,
        # Per ground-state Cu density for compatibility with Phase 11 diagnostics.
        "electron_ionization_rate_per_ground_s": ne * electron_ion_factor / ground_safe,
        "heavy_particle_ionization_rate_per_ground_s": heavy_ion_factor / ground_safe,
        "electron_energy_loss_rate_W_m3": energy_loss_rate_W_m3,
        "electron_energy_loss_rate_per_ground_W": (
            ELEMENTARY_CHARGE_C * loss_per_cu_eV_s / ground_safe
        ),
        "electron_energy_loss_per_ionization_eV": energy_per_ionization,
        "electron_energy_loss_per_ionization_definition": (
            "net electron kinetic energy transferred to Cu levels (excitation - superelastic + mixing + "
            "all electron-impact ionization thresholds) divided by total electron-impact Cu ionization "
            "(ground + 2D5/2 + 2D3/2 + 2P); heavy-particle ionization excluded from denominator"
        ),
        "elastic_channel_included": False,
        "two_way_coupling_to_irm": False,
        "heavy_particle_channels": {
            "ar_plus_charge_transfer_rate_coefficient_m3_s": k_ct,
            "ar_star_penning_rate_coefficient_m3_s": k_pen,
        },
        "radiative_decay_rates_per_s": {"2P_to_ground": a30, "2P_to_2D5": a31, "2P_to_2D3": a32},
        "rates_validity_note": "Gudmundsson 2022 Table 1 cold-electron fits are valid for Te=1-7 eV; outside values are extrapolation.",
    }


def audit_cu_energy_loss_fig1(
    table_payload: Mapping[str, Any],
    *,
    temperatures_eV: Sequence[float] = (1.0, 2.0, 3.0, 5.0),
    reference_eV: Sequence[float] = (670.0, 87.0, 48.0, 30.0),
) -> dict[str, Any]:
    """Compare reduced Cu ground-state Maxwellian energy loss with Fig.1 anchors.

    Definition (Gudmundsson 2022 Fig.1 / Lieberman-Lichtenberg formulation):
      epsilon_c = E_iz + [sum_j k_exc,j E_exc,j + k_el E_el_loss] / k_iz,ground
    where all rates are Maxwellian averages for ground-state Cu and the
    denominator is the ground-state electron-impact ionization rate k_iz0.
    The reference numbers are approximate readings of Fig.1 quoted in the
    Phase 12 task statement; they are *not* fitted or used to tune rates.
    """
    te_values = np.asarray(temperatures_eV, dtype=float)
    refs = np.asarray(reference_eV, dtype=float)
    if te_values.shape != refs.shape:
        raise ValueError("temperatures_eV and reference_eV must have equal length")
    rates = cu_level_rate_arrays(table_payload, te_values)
    by_id = {reaction["process_id"]: reaction for reaction in table_payload["reactions"]}

    def constant_loss(pid: str, default: float) -> float:
        entry = by_id.get(pid, {})
        for key in ("energy_loss_eV", "threshold_eV"):
            if isinstance(entry.get(key), (int, float)):
                return float(entry[key])
        return default

    loss_2d5 = constant_loss("cu_excitation_2d5_2", 1.39)
    loss_2d3 = constant_loss("cu_excitation_2d3_2", 1.64)
    loss_2p = constant_loss("cu_excitation_2p", 3.8033)
    loss_iz = constant_loss("cu_ionization", 7.726)
    alpha_elastic = 2.0 * ELECTRON_MASS_KG / CU_ATOMIC_MASS_KG
    rows: list[dict[str, Any]] = []
    for index, te in enumerate(te_values):
        k_iz = float(rates["k_iz0"][index])
        k_exc_low = float(
            rates["k01"][index] * loss_2d5
            + rates["k02"][index] * loss_2d3
            + rates["k03"][index] * loss_2p
        )
        k_el = float(theoretical_elastic_maxwellian_rate("Cu", float(te)))
        elastic_eV = alpha_elastic * 1.5 * float(te) * k_el / k_iz if k_iz > 0.0 else float("inf")
        low_exc_eV = k_exc_low / k_iz if k_iz > 0.0 else float("inf")
        epsilon = loss_iz + low_exc_eV + elastic_eV
        ref = float(refs[index])
        rows.append(
            {
                "Te_eV": float(te),
                "k_ground_ionization_m3_s": k_iz,
                "k_low_level_excitation_m3_s": float(
                    rates["k01"][index] + rates["k02"][index] + rates["k03"][index]
                ),
                "k_theoretical_elastic_m3_s": k_el,
                "ionization_threshold_eV": loss_iz,
                "low_level_excitation_loss_per_ionization_eV": low_exc_eV,
                "theoretical_elastic_loss_per_ionization_eV": elastic_eV,
                "computed_epsilon_c_eV": epsilon,
                "fig1_reference_approx_eV": ref,
                "residual_eV": epsilon - ref,
                "relative_residual": (epsilon - ref) / ref,
            }
        )
    return {
        "definition": (
            "epsilon_c = E_iz + (sum_low k_exc*E_exc + k_el*(2 me/M)*(3/2)Te) / k_iz_ground; "
            "Maxwellian EEDF; denominator is ground-state electron-impact ionization rate from Gudmundsson Table 1 R20"
        ),
        "data_identity": {
            "rates": "Gudmundsson 2022 Table 1 cold-electron fits R10-R12 (2D5/2,2D3/2,2P) and R20 (ground ionization)",
            "elastic": "theoretical screened-Coulomb Born estimate (see collision_models); NOT the Shorifuddoza evaluated table used in Fig.1",
            "reference_curve": "approximate Fig.1 anchors supplied in Phase 12 task (670,87,48,30 eV at 1,2,3,5 eV)",
        },
        "error_sources": [
            "Missing Cu higher excited levels (3d9 4s 4p 4P/4D/4F at 5.20 eV, 5s at 5.35 eV, 5p/4d at 6.17 eV) whose cross sections in Gudmundsson Fig.1 come from Bogaerts 1998 Fig.2 and are not in Table 1.",
            "Elastic channel uses an explicit theoretical screened-Coulomb Born estimate; Fig.1 uses the Shorifuddoza et al. evaluated Cu elastic cross section (not locally available).",
            "Reference curve values are approximate readings, not tabulated data; no rate or coefficient is fitted to them.",
        ],
        "no_fitting_performed": True,
        "rows": rows,
        "elastic_model": theoretical_elastic_model_metadata("Cu"),
    }


def cu_excitation_formula_rates(
    formulas: Mapping[str, Any], electron_temperature_eV: float, *, n_energy: int = 4000
) -> dict[str, float]:
    """Low-temperature Cu excitation rates from published Eq.(3)/(4) cross sections.

    Used only for the explicit ``cross_section_extension`` model below the
    Table 1 cold-fit validity edge (Te < 1 eV).  It evaluates the published
    cross-section formulas directly by Maxwellian integration instead of
    extrapolating the Maxwellian-fit functions.
    """
    from pvdplasmatwin.data.cu_network import (
        cu_excitation_cross_section_2d,
        cu_excitation_cross_section_2p,
        maxwellian_rate_from_cross_section,
    )

    te = float(electron_temperature_eV)
    if not (math.isfinite(te) and te > 0.0):
        raise ValueError("electron_temperature_eV must be finite and > 0")
    eq3 = formulas["eq3_metastable"]
    if "eq4_2p" not in formulas:
        raise ValueError("missing eq4_2p cross-section formula metadata")
    emax = max(20.0, 35.0 * te)
    energy = np.linspace(0.01, emax, int(n_energy))
    lv5 = eq3["levels"]["2D5/2"]
    lv3 = eq3["levels"]["2D3/2"]
    k01 = maxwellian_rate_from_cross_section(
        energy,
        cu_excitation_cross_section_2d(
            energy,
            threshold_eV=float(lv5["threshold_eV"]),
            beta=float(lv5["beta"]),
            gamma=float(lv5["gamma"]),
            b_j=float(lv5["b_j"]),
        ),
        te,
    )
    k02 = maxwellian_rate_from_cross_section(
        energy,
        cu_excitation_cross_section_2d(
            energy,
            threshold_eV=float(lv3["threshold_eV"]),
            beta=float(lv3["beta"]),
            gamma=float(lv3["gamma"]),
            b_j=float(lv3["b_j"]),
        ),
        te,
    )
    k03 = maxwellian_rate_from_cross_section(energy, cu_excitation_cross_section_2p(energy), te)
    k_exc = k01 + k02 + k03
    loss = (
        k01 * float(lv5["threshold_eV"])
        + k02 * float(lv3["threshold_eV"])
        + k03 * CU_LEVEL_ENERGIES_EV["2P"]
    )
    return {
        "k01": max(k01, 0.0),
        "k02": max(k02, 0.0),
        "k03": max(k03, 0.0),
        "k_excitation_lumped": max(k_exc, 0.0),
        "effective_loss_eV": loss / k_exc if k_exc > 0.0 else CU_LEVEL_ENERGIES_EV["2P"],
    }


def threshold_scaled_ionization_rate(
    ground_cross_section_process: Any, electron_temperature_eV: float, threshold_eV: float, *, n_energy: int = 1600
) -> float:
    """Low-Te excited-level ionization cross section by threshold scaling.

    Bogaerts et al. (1998) Eq.(24)/text prescription for Cu* ionization: remove
    the outer electron with threshold-reduced energy scaling and peak scaling
    ``(Eth_ground/Eth_excited)^2`` applied to the ground-state cross section.
    Used only inside the explicit low-temperature cross-section extension.
    """
    from pvdplasmatwin.data.cu_network import maxwellian_rate_from_cross_section

    te = float(electron_temperature_eV)
    th_g = float(ground_cross_section_process.threshold_eV)
    th = float(threshold_eV)
    if not (math.isfinite(te) and te > 0.0 and 0.0 < th <= th_g):
        raise ValueError("invalid temperature/threshold for threshold-scaled ionization")
    if ground_cross_section_process.rate_model != "cross_section":
        raise ValueError("ground ionization process must carry a cross-section table")
    emax = max(60.0, 40.0 * te, th + 20.0)
    energy = np.linspace(th, emax, int(n_energy))
    e_table = np.asarray(ground_cross_section_process.energy_eV, dtype=float)
    s_table = np.asarray(ground_cross_section_process.cross_section_m2, dtype=float)
    shifted = energy * (th_g / th)
    sigma_g = np.interp(shifted, e_table, s_table, left=0.0, right=0.0)
    sigma_exc = sigma_g * (th_g / th) ** 2
    return float(max(maxwellian_rate_from_cross_section(energy, sigma_exc, te), 0.0))


def low_te_mixing_rate_from_step_model(
    mixing_rate_at_1eV_m3_s: float, electron_temperature_eV: float, *, threshold_eV: float = 0.25
) -> float:
    """Threshold step cross-section low-Te approximation for 2D5/2 <-> 2D3/2.

    The fine-structure mixing cross section is not published as a table in the
    local source.  Below the Table 1 validity edge we adopt a constant
    cross-section step threshold model anchored at the valid Te=1 eV rate; the
    reverse rate is obtained by detailed balance in the caller.
    """
    from pvdplasmatwin.data.rates import maxwell_rate_analytic_step

    anchor_k = float(mixing_rate_at_1eV_m3_s)
    if not (math.isfinite(anchor_k) and anchor_k >= 0.0):
        raise ValueError("invalid mixing anchor rate")
    unit_rate = maxwell_rate_analytic_step(1.0, threshold_eV, 1.0)
    if unit_rate <= 0.0:
        raise ValueError("degenerate mixing anchor rate")
    sigma0 = anchor_k / unit_rate
    return float(max(maxwell_rate_analytic_step(float(electron_temperature_eV), threshold_eV, sigma0), 0.0))
