"""Reduced reactive-gas Berg surface chemistry core (migrated from legacy PVDStateLab)."""

from __future__ import annotations

from typing import Callable

import numpy as np

from pvdplasmatwin.surface.parameters import (
    ELECTRON_CHARGE,
    KB,
    SCCM_TO_PA_M3_S,
    BergParameters,
)

STATE_NAMES = ("p_Pa", "theta_target", "theta_collector")
OBSERVATION_CHANNELS = ("p_Pa", "rel_flux", "oes")
EXTENDED_STATE_NAMES = (
    "p_Pa",
    "theta_target",
    "theta_collector",
    "buried_molecules",
    "overgrowth_molecules",
    "net_source_molecules",
)


def sccm_to_pa_m3_s(q_sccm):
    return np.asarray(q_sccm, dtype=float) * SCCM_TO_PA_M3_S


def pa_m3_s_to_sccm(q_pa_m3_s):
    return np.asarray(q_pa_m3_s, dtype=float) / SCCM_TO_PA_M3_S


def theta_target_steady_at_pressure(params: BergParameters, p_pa):
    """Steady target compound coverage theta_t(p) under the local balance.

    Uses the same Hertz-Knudsen flux convention as the legacy Berg model,
    including the effective surface rarefaction factor (default 1.0).
    """
    p = np.asarray(p_pa, dtype=float)
    chem = (
        (2.0 / params.stoichiometry_z)
        * params.alpha_target
        * params.effective_flux_coefficient_m2_s_pa
        * p
    )
    loss = params.ion_flux_m2_s * params.yield_compound
    return chem / (chem + loss)


def derived_outputs(params: BergParameters, p_pa, theta_t, theta_s) -> dict[str, np.ndarray]:
    """Compute fluxes, relative deposition flux, feedback descriptors and diagnostics."""
    p = np.asarray(p_pa, dtype=float)
    tt = np.asarray(theta_t, dtype=float)
    ts = np.asarray(theta_s, dtype=float)
    kappa_eff = params.effective_flux_coefficient_m2_s_pa
    gamma = kappa_eff * p
    phi = params.ion_flux_m2_s
    r_area = params.target_area_m2 / params.collector_area_m2
    z = params.stoichiometry_z

    target_chem = params.alpha_target * gamma * params.target_area_m2 * (1.0 - tt)
    collector_chem = params.alpha_collector * gamma * params.collector_area_m2 * (1.0 - ts)
    pump_molecules_s = params.pumping_speed_m3_s * p / (KB * params.gas_temperature_K)

    metal_sputter = phi * params.yield_metal * (1.0 - tt)
    compound_sputter = phi * params.yield_compound * tt
    total_sputter_metal = metal_sputter + compound_sputter

    collector_metal = r_area * metal_sputter
    collector_compound = r_area * compound_sputter
    collector_total_metal = collector_metal + collector_compound

    reference_flux = r_area * phi * params.yield_metal
    relative_flux = collector_total_metal / reference_flux

    denom = collector_total_metal
    compound_fraction = np.where(
        denom > 0.0,
        collector_compound / np.where(denom > 0.0, denom, 1.0),
        0.0,
    )
    metal_yield_factor = (1.0 - tt) + (params.yield_compound / params.yield_metal) * tt
    return {
        "gamma_reactive_m2_s": gamma,
        "gamma_reactive_ideal_m2_s": params.flux_coefficient_m2_s_pa * p,
        "ion_flux_m2_s": phi,
        "target_chemisorption_molecules_s": target_chem,
        "collector_chemisorption_molecules_s": collector_chem,
        "total_chemisorption_molecules_s": target_chem + collector_chem,
        "pump_molecules_s": pump_molecules_s,
        "target_metal_sputter_flux_m2_s": metal_sputter,
        "target_compound_sputter_flux_m2_s": compound_sputter,
        "target_total_metal_sputter_flux_m2_s": total_sputter_metal,
        "collector_metal_deposition_flux_m2_s": collector_metal,
        "collector_compound_deposition_flux_m2_s": collector_compound,
        "collector_total_metal_deposition_flux_m2_s": collector_total_metal,
        "relative_deposition_flux": relative_flux,
        "target_effective_metal_yield_factor": metal_yield_factor,
        "film_compound_fraction_proxy": compound_fraction,
        "target_reactive_release_equiv_molecules_s": (
            (z / 2.0) * params.yield_compound * phi * tt * params.target_area_m2
        ),
    }


def berg_rhs(t: float, y, params: BergParameters, q_sccm: float) -> np.ndarray:
    """Right-hand side of the three-state Berg model.

    State y = [p_RG (Pa), theta_t (1), theta_s (1)]; all SI internally.
    """
    p, theta_t, theta_s = float(y[0]), float(y[1]), float(y[2])
    q_pa = float(q_sccm) * SCCM_TO_PA_M3_S
    kappa_eff = params.effective_flux_coefficient_m2_s_pa
    gamma = kappa_eff * p
    phi = params.ion_flux_m2_s
    r_area = params.target_area_m2 / params.collector_area_m2
    z = params.stoichiometry_z
    kbt = KB * params.gas_temperature_K

    consumption = kbt * gamma * (
        params.alpha_target * params.target_area_m2 * (1.0 - theta_t)
        + params.alpha_collector * params.collector_area_m2 * (1.0 - theta_s)
    )
    dp_dt = (q_pa - params.pumping_speed_m3_s * p - consumption) / params.chamber_volume_m3
    dtheta_t_dt = (
        (2.0 / z) * params.alpha_target * gamma * (1.0 - theta_t)
        - phi * params.yield_compound * theta_t
    ) / params.site_density_target_m2
    dtheta_s_dt = (
        (2.0 / z) * params.alpha_collector * gamma * (1.0 - theta_s)
        - r_area * phi * params.yield_metal * (1.0 - theta_t) * theta_s
        + r_area * phi * params.yield_compound * theta_t * (1.0 - theta_s)
    ) / params.site_density_collector_m2
    return np.array([dp_dt, dtheta_t_dt, dtheta_s_dt], dtype=float)


def berg_jacobian(t: float, y, params: BergParameters, q_sccm: float = 0.0) -> np.ndarray:
    """Analytic Jacobian of the three-state ODE (Q independent of state)."""
    p, theta_t, theta_s = float(y[0]), float(y[1]), float(y[2])
    kappa_eff = params.effective_flux_coefficient_m2_s_pa
    phi = params.ion_flux_m2_s
    r_area = params.target_area_m2 / params.collector_area_m2
    z = params.stoichiometry_z
    kbt = KB * params.gas_temperature_K
    c_t = (2.0 / z) * params.alpha_target * kappa_eff
    c_s = (2.0 / z) * params.alpha_collector * kappa_eff
    loss_t = phi * params.yield_compound
    m_metal = r_area * phi * params.yield_metal
    n_comp = r_area * phi * params.yield_compound

    j = np.zeros((3, 3), dtype=float)
    j[0, 0] = -(
        params.pumping_speed_m3_s
        + kbt * kappa_eff * (
            params.alpha_target * params.target_area_m2 * (1.0 - theta_t)
            + params.alpha_collector * params.collector_area_m2 * (1.0 - theta_s)
        )
    ) / params.chamber_volume_m3
    j[0, 1] = kbt * kappa_eff * p * params.alpha_target * params.target_area_m2 / params.chamber_volume_m3
    j[0, 2] = kbt * kappa_eff * p * params.alpha_collector * params.collector_area_m2 / params.chamber_volume_m3

    j[1, 0] = c_t * (1.0 - theta_t) / params.site_density_target_m2
    j[1, 1] = -(c_t * p + loss_t) / params.site_density_target_m2

    j[2, 0] = c_s * (1.0 - theta_s) / params.site_density_collector_m2
    j[2, 1] = (n_comp * (1.0 - theta_s) + m_metal * theta_s) / params.site_density_collector_m2
    j[2, 2] = (
        -(c_s * p + n_comp * theta_t) - m_metal * (1.0 - theta_t)
    ) / params.site_density_collector_m2
    return j


def make_rhs(params: BergParameters, q_of_t: Callable[[float], float]):
    def rhs(t: float, y) -> np.ndarray:
        return berg_rhs(t, y, params, float(q_of_t(t)))

    return rhs


def make_jacobian(params: BergParameters):
    def jac(t: float, y) -> np.ndarray:
        return berg_jacobian(t, y, params)

    return jac


def extended_berg_rhs(t: float, y, params: BergParameters, q_sccm: float) -> np.ndarray:
    """Six-state system appending exact cumulative film reservoirs and net source."""
    base = berg_rhs(t, y[:3], params, q_sccm)
    p, theta_t, theta_s = float(y[0]), float(y[1]), float(y[2])
    q_pa = float(q_sccm) * SCCM_TO_PA_M3_S
    phi = params.ion_flux_m2_s
    r_area = params.target_area_m2 / params.collector_area_m2
    z = params.stoichiometry_z
    kbt = KB * params.gas_temperature_K

    f_metal = r_area * phi * params.yield_metal * (1.0 - theta_t)
    f_comp = r_area * phi * params.yield_compound * theta_t
    buried_rate = (z / 2.0) * params.collector_area_m2 * f_metal * theta_s
    overgrowth_rate = (z / 2.0) * params.collector_area_m2 * f_comp * theta_s
    source_rate = (q_pa - params.pumping_speed_m3_s * p) / kbt
    return np.concatenate([base, [buried_rate, overgrowth_rate, source_rate]])


def extended_berg_jacobian(t: float, y, params: BergParameters, q_sccm: float = 0.0) -> np.ndarray:
    jac = np.zeros((6, 6), dtype=float)
    y3 = np.asarray(y[:3], dtype=float)
    jac[:3, :3] = berg_jacobian(t, y3, params, q_sccm)
    theta_t, theta_s = float(y[1]), float(y[2])
    phi = params.ion_flux_m2_s
    z = params.stoichiometry_z
    kbt = KB * params.gas_temperature_K
    c_buried = (z / 2.0) * params.target_area_m2 * phi * params.yield_metal
    c_over = (z / 2.0) * params.target_area_m2 * phi * params.yield_compound
    jac[3, 1] = -c_buried * theta_s
    jac[3, 2] = c_buried * (1.0 - theta_t)
    jac[4, 1] = c_over * theta_s
    jac[4, 2] = c_over * theta_t
    jac[5, 0] = -params.pumping_speed_m3_s / kbt
    return jac


def make_extended_rhs(params: BergParameters, q_of_t: Callable[[float], float]):
    def rhs(t: float, y) -> np.ndarray:
        return extended_berg_rhs(t, y, params, float(q_of_t(t)))

    return rhs


def make_extended_jacobian(params: BergParameters):
    def jac(t: float, y) -> np.ndarray:
        return extended_berg_jacobian(t, y, params)

    return jac


def reactive_budget_from_extended(params: BergParameters, time_s, states_ext, q_sccm) -> dict[str, np.ndarray]:
    """Closed reactive-gas budget from the six-state diagnostic trajectory."""
    t = np.asarray(time_s, dtype=float)
    s = np.asarray(states_ext, dtype=float)
    p, tt, ts = s[:, 0], s[:, 1], s[:, 2]
    buried = s[:, 3]
    overgrowth = s[:, 4]
    net_source = s[:, 5]
    z = params.stoichiometry_z
    kbt = KB * params.gas_temperature_K
    gas = p * params.chamber_volume_m3 / kbt
    target_top = (z / 2.0) * params.site_density_target_m2 * params.target_area_m2 * tt
    collector_top = (z / 2.0) * params.site_density_collector_m2 * params.collector_area_m2 * ts
    total = gas + target_top + collector_top + buried + overgrowth
    closure_error = (total - total[0]) - net_source
    scale = np.maximum(np.abs(gas) + np.abs(target_top) + np.abs(collector_top), 1.0)
    return {
        "time_s": t,
        "gas_molecules": gas,
        "target_top_layer_molecules": target_top,
        "collector_top_layer_molecules": collector_top,
        "buried_molecules": buried,
        "overgrowth_molecules": overgrowth,
        "total_bound_and_gas_molecules": total,
        "net_source_integral_molecules": net_source,
        "closure_error_molecules": closure_error,
        "relative_closure_error": np.abs(closure_error) / scale,
    }


def classify_mode(theta_t, metal_threshold: float = 0.1, compound_threshold: float = 0.9):
    """Operational state labels from target compound coverage (not phase boundaries)."""
    tt = np.asarray(theta_t, dtype=float)
    labels = np.where(
        tt <= metal_threshold,
        "metal",
        np.where(tt >= compound_threshold, "compound", "transition"),
    )
    if labels.ndim == 0:
        return str(labels.item())
    return labels


MODE_LABELS_ZH = {"metal": "金属态", "transition": "过渡态", "compound": "化合物态"}


def surface_feedback_descriptors(
    params: BergParameters,
    p_pa: float,
    theta_t: float,
    theta_s: float,
    *,
    compound_to_metal_see_ratio: float = 0.7,
) -> dict[str, float]:
    """Descriptors passed from the Berg surface back to the discharge model.

    metal_yield_factor : total sputtered metal-atom flux relative to bare metal
                         Y_m phi (equals relative deposition flux):
                         (1 - theta_t) + (Y_c / Y_m) theta_t
    see_yield_factor   : effective ion-induced secondary-electron yield relative
                         to bare metal: (1 - theta_t) + ratio_see * theta_t
    """
    ratio_see = float(compound_to_metal_see_ratio)
    if not np.isfinite(ratio_see) or not 0.0 <= ratio_see <= 1.0:
        raise ValueError("compound_to_metal_see_ratio must lie in [0, 1]")
    out = derived_outputs(params, p_pa, theta_t, theta_s)
    tt = float(theta_t)
    ts = float(theta_s)
    metal_factor = (1.0 - tt) + (params.yield_compound / params.yield_metal) * tt
    see_factor = (1.0 - tt) + ratio_see * tt
    return {
        "theta_target": tt,
        "theta_collector": ts,
        "reactive_partial_pressure_Pa": float(p_pa),
        "metal_yield_factor": float(metal_factor),
        "relative_deposition_flux": float(out["relative_deposition_flux"]),
        "compound_fraction_proxy": float(out["film_compound_fraction_proxy"]),
        "see_yield_factor": float(see_factor),
        "effective_metal_sputter_yield": float(params.yield_metal * metal_factor),
        "effective_compound_sputter_yield": float(params.yield_compound * tt),
        "target_compound_metal_sputter_flux_m2_s": float(out["target_compound_sputter_flux_m2_s"]),
        "collector_total_metal_deposition_flux_m2_s": float(
            out["collector_total_metal_deposition_flux_m2_s"]
        ),
        "target_reactive_release_equiv_molecules_s": float(
            out["target_reactive_release_equiv_molecules_s"]
        ),
    }
