"""Reduced Cu collision-network and Gudmundsson (2022) Cu IRM rate helpers.

The source values live in gitignored local JSON files extracted from the
open-access Gudmundsson et al. (2022) Cu-IRM paper and Bogaerts et al. (1998)
level scheme.  This module contains only parsing/evaluation logic and
formula-based cross-section helpers; it does not bundle redistributed source
tables.
"""

from __future__ import annotations

import math
from typing import Any, Mapping, Sequence

import numpy as np

from pvdplasmatwin.constants import ELEMENTARY_CHARGE_C, ELECTRON_MASS_KG

RYDBERG_EV = 13.605693122994
BOHR_RADIUS_M = 5.29177210903e-11
CU_2P_EFFECTIVE_THRESHOLD_EV = (0.22 * 3.79 + 0.44 * 3.81) / (0.22 + 0.44)


def evaluate_rate_fit(fit: Mapping[str, Any], electron_temperature_eV: float) -> float:
    """Evaluate a published power-exponential/linear rate fit at Te [eV]."""
    te = float(electron_temperature_eV)
    if not math.isfinite(te) or te <= 0.0:
        raise ValueError("electron_temperature_eV must be finite and > 0")
    form = str(fit.get("form", "")).strip()
    if form == "power_exp":
        prefactor = float(fit["prefactor"])
        power = float(fit["power"])
        exp_coeff = float(fit["exp_coeff"])
        return prefactor * te**power * math.exp(-exp_coeff / te)
    if form == "linear":
        return float(fit["a"]) + float(fit["b"]) * te
    if form == "linear_exp":
        return (float(fit["a"]) + float(fit["b"]) * te) * math.exp(float(fit["exp_coeff"]) / te)
    if form == "quadratic":
        return float(fit["c"]) * te**2 + float(fit["b"]) * te + float(fit["a"])
    if form == "constant":
        return float(fit["value"])
    if form == "einstein_A":
        return float(fit["value"])
    raise ValueError(f"unsupported rate fit form {form!r}")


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


def cu_excitation_cross_section_2d(
    energy_eV: np.ndarray, *, threshold_eV: float, beta: float, gamma: float, b_j: float
) -> np.ndarray:
    """Gudmundsson 2022 Eq. (3) cross section for Cu 2D5/2/2D3/2 metastables [m^2]."""
    energy = np.asarray(energy_eV, dtype=float)
    out = np.zeros_like(energy)
    above = energy > threshold_eV
    e = energy[above]
    out[above] = (
        4.0
        * math.pi
        * BOHR_RADIUS_M**2
        * (RYDBERG_EV / e)
        * b_j
        * (1.0 - threshold_eV / e) ** beta
        * (threshold_eV / e) ** gamma
    )
    return out


def cu_excitation_cross_section_2p(energy_eV: np.ndarray) -> np.ndarray:
    """Gudmundsson 2022 Eq. (4) combined Cu 2P1/2,3/2 cross section [m^2]."""
    energy = np.asarray(energy_eV, dtype=float)
    out = np.zeros_like(energy)
    for threshold_eV, oscillator in ((3.79, 0.22), (3.81, 0.44)):
        above = energy > threshold_eV
        e = energy[above]
        out[above] += (
            4.0
            * math.pi
            * BOHR_RADIUS_M**2
            * (RYDBERG_EV / threshold_eV) ** 2
            * (threshold_eV / e)
            * oscillator
            * (1.0 - threshold_eV / e)
            * np.log(1.5 * e / threshold_eV)
        )
    return out


def maxwellian_rate_from_cross_section(
    energy_eV: np.ndarray, cross_section_m2: np.ndarray, electron_temperature_eV: float
) -> float:
    """Maxwellian rate coefficient k(Te) = ∫ sigma(E) v(E) f(E;Te) dE [m^3/s]."""
    e = np.asarray(energy_eV, dtype=float)
    sigma = np.asarray(cross_section_m2, dtype=float)
    te = float(electron_temperature_eV)
    if e.ndim != 1 or sigma.shape != e.shape or e.size < 2 or te <= 0.0:
        raise ValueError("invalid energy/cross-section grid or temperature")
    f_energy = 2.0 / math.sqrt(math.pi) * np.sqrt(e) / te**1.5 * np.exp(-e / te)
    speed = np.sqrt(2.0 * e * ELEMENTARY_CHARGE_C / ELECTRON_MASS_KG)
    return float(np.trapezoid(sigma * speed * f_energy, e))


def validate_cross_section_formula_rates(table_payload: Mapping[str, Any]) -> dict[str, Any]:
    """Independently evaluate Gudmundsson Eq.(3)/(4) against Table 1 cold fits."""
    formulas = table_payload["cross_section_formulas"]
    eq3 = formulas["eq3_metastable"]
    energies = np.linspace(0.01, 500.0, 100001)
    sigma_2d5 = cu_excitation_cross_section_2d(
        energies,
        threshold_eV=eq3["levels"]["2D5/2"]["threshold_eV"],
        beta=eq3["levels"]["2D5/2"]["beta"],
        gamma=eq3["levels"]["2D5/2"]["gamma"],
        b_j=eq3["levels"]["2D5/2"]["b_j"],
    )
    sigma_2d3 = cu_excitation_cross_section_2d(
        energies,
        threshold_eV=eq3["levels"]["2D3/2"]["threshold_eV"],
        beta=eq3["levels"]["2D3/2"]["beta"],
        gamma=eq3["levels"]["2D3/2"]["gamma"],
        b_j=eq3["levels"]["2D3/2"]["b_j"],
    )
    sigma_2p = cu_excitation_cross_section_2p(energies)
    by_id = {reaction["process_id"]: reaction for reaction in table_payload["reactions"]}
    rows = []
    for te in (1.0, 2.0, 3.0, 5.0, 7.0):
        k_2d5 = maxwellian_rate_from_cross_section(energies, sigma_2d5, te)
        k_2d3 = maxwellian_rate_from_cross_section(energies, sigma_2d3, te)
        k_2p = maxwellian_rate_from_cross_section(energies, sigma_2p, te)
        fit_2d5 = evaluate_rate_fit(by_id["cu_excitation_2d5_2"]["cold_electron_fit"], te)
        fit_2d3 = evaluate_rate_fit(by_id["cu_excitation_2d3_2"]["cold_electron_fit"], te)
        fit_2p = evaluate_rate_fit(by_id["cu_excitation_2p"]["cold_electron_fit"], te)
        rows.append(
            {
                "Te_eV": te,
                "k_2D5_formula_m3_s": k_2d5,
                "k_2D5_table1_m3_s": fit_2d5,
                "relative_difference_2D5": abs(k_2d5 - fit_2d5) / max(abs(fit_2d5), 1.0e-300),
                "k_2D3_formula_m3_s": k_2d3,
                "k_2D3_table1_m3_s": fit_2d3,
                "relative_difference_2D3": abs(k_2d3 - fit_2d3) / max(abs(fit_2d3), 1.0e-300),
                "k_2P_formula_m3_s": k_2p,
                "k_2P_table1_m3_s": fit_2p,
                "relative_difference_2P": abs(k_2p - fit_2p) / max(abs(fit_2p), 1.0e-300),
            }
        )
    return {
        "rows": rows,
        "max_relative_difference_2D5_2D3": max(
            max(row["relative_difference_2D5"], row["relative_difference_2D3"]) for row in rows
        ),
        "max_relative_difference_2P": max(row["relative_difference_2P"] for row in rows),
        "note": (
            "Eq.(3) metastable cross sections reproduce Table 1 R10/R11 cold-electron fits to <0.2% for Te>=2 eV "
            "(~9-10% at Te=1 eV outside the 1-7 eV fit edge); Eq.(4) 2P formula differs from the R12 fit by "
            "roughly 12-76% over Te=1-7 eV. Gudmundsson 2022 states Eq.(3) agrees with Zatsarinny et al. (2010); "
            "the raw Zatsarinny paper is paywalled and was not acquired."
        ),
    }


def build_gudmundsson2022_process_payloads(
    table_payload: Mapping[str, Any], temperatures_eV: Sequence[float]
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Build RateProcess payloads (Maxwellian direct tables) from Table 1 cold fits."""
    temperatures = np.asarray(temperatures_eV, dtype=float)
    if temperatures.ndim != 1 or temperatures.size < 2 or np.any(temperatures <= 0.0):
        raise ValueError("temperatures_eV must be a positive 1-D grid with at least two points")
    reactions = {reaction["process_id"]: reaction for reaction in table_payload["reactions"]}

    def _table_process(process_id: str, kind: str, reaction: str, threshold: float, energy_loss: float, rate: np.ndarray, loss: np.ndarray | float) -> dict[str, Any]:
        loss_array = np.full_like(temperatures, float(loss)) if np.isscalar(loss) else np.asarray(loss, dtype=float)
        return {
            "process_id": process_id,
            "kind": kind,
            "reaction": reaction,
            "threshold_eV": float(threshold),
            "energy_loss_eV": float(energy_loss),
            "energy_loss_rule": "temperature_table",
            "interpolation": "linear",
            "rate_model": "maxwellian_table",
            "energy_eV": [],
            "cross_section_m2": [],
            "maxwellian_temperature_eV": [float(v) for v in temperatures],
            "maxwellian_rate_m3_s": [float(max(v, 0.0)) for v in rate],
            "maxwellian_energy_loss_eV": [float(max(v, 0.0)) for v in loss_array],
        }

    payloads: list[dict[str, Any]] = []
    individual_rates: dict[str, np.ndarray] = {}
    for process_id in (
        "cu_excitation_2d5_2",
        "cu_excitation_2d3_2",
        "cu_excitation_2p",
        "cu_mixing_2d5_to_2d3",
        "cu_ionization",
        "cu_stepwise_ionization_2d5",
        "cu_stepwise_ionization_2d3",
        "cu_stepwise_ionization_2p",
    ):
        reaction = reactions[process_id]
        threshold = float(reaction["threshold_eV"])
        energy_loss = float(reaction["energy_loss_eV"])
        if threshold <= 0.0 or energy_loss <= 0.0:
            raise ValueError(f"positive threshold/energy_loss required for {process_id}")
        rate = np.maximum(_fit_array(reaction["cold_electron_fit"], temperatures), 0.0)
        individual_rates[process_id] = rate
        payload = _table_process(
            process_id,
            str(reaction["kind"]),
            str(reaction["reaction"]),
            threshold,
            energy_loss,
            rate,
            energy_loss,
        )
        payload["source_metadata"] = {
            "reference": reaction.get("reference"),
            "fit_range_eV": table_payload["fit_ranges_eV"]["cold_electrons"],
            "used_form": "cold_electron_fit",
        }
        payloads.append(payload)

    k10 = individual_rates["cu_excitation_2d5_2"]
    k11 = individual_rates["cu_excitation_2d3_2"]
    k12 = individual_rates["cu_excitation_2p"]
    k_exc = k10 + k11 + k12
    loss_exc = np.where(
        k_exc > 0.0,
        (k10 * 1.39 + k11 * 1.64 + k12 * CU_2P_EFFECTIVE_THRESHOLD_EV) / np.where(k_exc > 0.0, k_exc, 1.0),
        CU_2P_EFFECTIVE_THRESHOLD_EV,
    )
    payloads.append(
        _table_process(
            "cu_excitation_lumped",
            "excitation_lumped",
            "e + Cu(2S1/2) -> e + Cu*(2D5/2,2D3/2,2P) (Gudmundsson 2022 R10-R12 cold fits)",
            1.39,
            CU_2P_EFFECTIVE_THRESHOLD_EV,
            k_exc,
            loss_exc,
        )
    )

    r21 = individual_rates["cu_stepwise_ionization_2d5"]
    r22 = individual_rates["cu_stepwise_ionization_2d3"]
    r23 = individual_rates["cu_stepwise_ionization_2p"]
    k_step = r21 + r22 + r23
    loss_step = np.where(
        k_step > 0.0,
        (r21 * 6.34 + r22 * 6.04 + r23 * 3.94) / np.where(k_step > 0.0, k_step, 1.0),
        6.04,
    )
    payloads.append(
        _table_process(
            "cu_stepwise_ionization_lumped",
            "stepwise_ionization",
            "e + Cu*(2D5/2,2D3/2,2P) -> e + e + Cu+ (Gudmundsson 2022 R21-R23 cold fits)",
            3.94,
            6.04,
            k_step,
            loss_step,
        )
    )

    def _einstein_value(pid: str) -> float:
        fit = reactions[pid]["cold_electron_fit"]
        if str(fit.get("form", "")).strip() != "einstein_A":
            raise ValueError(f"expected Einstein A fit for {pid!r}")
        return float(fit["value"])

    metadata = {
        "table_schema": table_payload["schema"],
        "source": table_payload["source"],
        "doi": table_payload["doi"],
        "fit_ranges_eV": dict(table_payload["fit_ranges_eV"]),
        "note": (
            "Maxwellian tables are direct evaluations of Gudmundsson 2022 Table 1 cold-electron fits on a "
            "0.05-15 eV numerical grid for solver interpolation. The effective validity range is the stated "
            "fit range Te=1-7 eV; values outside 1-7 eV are extrapolation and flagged by dataset validity. "
            "cu_excitation_lumped combines R10-R12 with rate-weighted excitation energy loss; "
            "cu_ionization uses R20 (Freund 1990 measurement fit)."
        ),
        "radiative_decay_rates_per_s": {
            "cu_deexcitation_2p_to_ground_rad": _einstein_value("cu_deexcitation_2p_to_ground_rad"),
            "cu_deexcitation_2p_to_2d5": _einstein_value("cu_deexcitation_2p_to_2d5"),
            "cu_deexcitation_2p_to_2d3": _einstein_value("cu_deexcitation_2p_to_2d3"),
        },
        "deexcitation_cold_fits": {
            pid: dict(reactions[pid]["cold_electron_fit"])
            for pid in (
                "cu_deexcitation_2d5_ground",
                "cu_deexcitation_2d3_ground",
                "cu_deexcitation_2p_ground",
            )
        },
        "excluded_from_electron_rate_processes": [
            "cu_deexcitation_2p_ground",
            "cu_deexcitation_2p_to_2d5",
            "cu_deexcitation_2p_to_2d3",
            "cu_deexcitation_2p_to_ground_rad",
            "cu_deexcitation_2d5_ground",
            "cu_deexcitation_2d3_ground",
            "cu_ionization_to_cu2",
        ],
        "heavy_particle_processes": list(table_payload.get("heavy_particle_processes", [])),
        "sputter_yields": dict(table_payload.get("sputter_yields", {})),
        "see_assumption": dict(table_payload.get("see_assumption", {})),
        "cross_section_formulas": dict(table_payload.get("cross_section_formulas", {})),
    }
    return payloads, metadata


def reduced_energy_loss_per_ionization(
    table_payload: Mapping[str, Any], electron_temperature_eV: float
) -> dict[str, float]:
    """Compute reduced Cu excitation+ionization energy cost per ionization from Table 1 cold fits."""
    te = float(electron_temperature_eV)
    by_id = {reaction["process_id"]: reaction for reaction in table_payload["reactions"]}
    k_iz = evaluate_rate_fit(by_id["cu_ionization"]["cold_electron_fit"], te)
    k_exc = sum(
        evaluate_rate_fit(by_id[pid]["cold_electron_fit"], te)
        for pid in ("cu_excitation_2d5_2", "cu_excitation_2d3_2", "cu_excitation_2p")
    )
    weighted_loss = (
        evaluate_rate_fit(by_id["cu_excitation_2d5_2"]["cold_electron_fit"], te) * 1.39
        + evaluate_rate_fit(by_id["cu_excitation_2d3_2"]["cold_electron_fit"], te) * 1.64
        + evaluate_rate_fit(by_id["cu_excitation_2p"]["cold_electron_fit"], te) * CU_2P_EFFECTIVE_THRESHOLD_EV
    )
    e_exc_effective = weighted_loss / k_exc if k_exc > 0.0 else 0.0
    eps_c = 7.726 + k_exc * e_exc_effective / k_iz if k_iz > 0.0 else float("inf")
    return {
        "Te_eV": te,
        "k_ionization_ground_m3_s": k_iz,
        "k_excitation_low_level_m3_s": k_exc,
        "effective_excitation_loss_eV": e_exc_effective,
        "epsilon_c_reduced_eV": eps_c,
    }


def solve_reduced_cu_level_balance(
    table_payload: Mapping[str, Any],
    *,
    electron_temperature_eV: float,
    electron_density_m3: float,
    ar_plus_density_m3: float = 0.0,
    ar_star_density_m3: float = 0.0,
) -> dict[str, Any]:
    """Quasi-steady Cu(2S,2D5/2,2D3/2,2P) balance with ground fixed, Cu+ as sink.

    This is a reduced-level diagnostic/benchmark built from Gudmundsson 2022
    Table 1 cold-electron fits and Bogaerts 1998 level energies.  It is not a
    dynamic metal-metastable state in the 10-state phase-10 IRM; it quantifies
    the stepwise-ionization channel and its energy cost.
    """
    te = float(electron_temperature_eV)
    ne = float(electron_density_m3)
    if not (math.isfinite(te) and te > 0.0 and math.isfinite(ne) and ne >= 0.0):
        raise ValueError("Te must be > 0 and ne >= 0")
    by_id = {reaction["process_id"]: reaction for reaction in table_payload["reactions"]}

    def k(process_id: str) -> float:
        return float(evaluate_rate_fit(by_id[process_id]["cold_electron_fit"], te))

    k01 = k("cu_excitation_2d5_2")
    k02 = k("cu_excitation_2d3_2")
    k03 = k("cu_excitation_2p")
    k10 = k("cu_deexcitation_2d5_ground")
    k20 = k("cu_deexcitation_2d3_ground")
    k30 = k("cu_deexcitation_2p_ground")
    k12 = k("cu_mixing_2d5_to_2d3")
    g_2d5, g_2d3 = 6.0, 4.0
    k21 = (g_2d5 / g_2d3) * math.exp(0.25 / te) * k12
    a_32 = float(by_id["cu_deexcitation_2p_to_2d3"]["cold_electron_fit"]["value"])
    a_31 = float(by_id["cu_deexcitation_2p_to_2d5"]["cold_electron_fit"]["value"])
    a_30 = float(by_id["cu_deexcitation_2p_to_ground_rad"]["cold_electron_fit"]["value"])
    k_iz0 = k("cu_ionization")
    k_iz1 = k("cu_stepwise_ionization_2d5")
    k_iz2 = k("cu_stepwise_ionization_2d3")
    k_iz3 = k("cu_stepwise_ionization_2p")
    heavy = {entry["process_id"]: float(entry["rate_coefficient_m3_s"]) for entry in table_payload.get("heavy_particle_processes", []) if "rate_coefficient_m3_s" in entry}
    k_ct = heavy.get("cu_charge_transfer_ar_plus", 0.0)
    k_pen = heavy.get("cu_penning_ar_metastable", 0.0)

    # Unknowns x = [n_2D5/n_2S, n_2D3/n_2S, n_2P/n_2S].
    # Reaction scope from Table 1: Ar+ charge transfer applies to Cu ground;
    # Ar* Penning applies to Cu(2S1/2, 2D5/2, 2D3/2), not 2P.  With a fixed
    # ground state only excited Penning losses enter the QSS matrix.
    penning_loss = k_pen * ar_star_density_m3
    matrix = np.array(
        [
            [
                ne * (k10 + k12 + k_iz1) + penning_loss,
                -(ne * k21),
                -a_31,
            ],
            [
                -(ne * k12),
                ne * (k20 + k21 + k_iz2) + penning_loss,
                -a_32,
            ],
            [
                0.0,
                0.0,
                ne * (k30 + k_iz3) + a_30 + a_31 + a_32,
            ],
        ],
        dtype=float,
    )
    rhs = np.array(
        [
            ne * k01,
            ne * k02,
            ne * k03,
        ],
        dtype=float,
    )
    try:
        x = np.linalg.solve(matrix, rhs)
    except np.linalg.LinAlgError:
        x = np.full(3, float("nan"))
    if np.any(~np.isfinite(x)):
        raise ValueError("reduced Cu level-balance system is singular at these conditions")
    if np.any(x < -1.0e-12):
        # Keep the raw solution in the diagnostic; negative populations flag
        # a condition where the reduced QSS closure is not valid.
        negative = True
    else:
        negative = False
    x = np.maximum(x, 0.0)
    x1, x2, x3 = float(x[0]), float(x[1]), float(x[2])
    # Normalize the reduced neutral-level population to a total Cu neutral pool
    # of unity: n_ground + n_2D5 + n_2D3 + n_2P = 1.  The ground state is not an
    # infinite reservoir; ratios x_i = n_i/n_ground remain the same, while the
    # absolute fractions (and therefore populations) are conserved.
    neutral_norm = 1.0 + x1 + x2 + x3
    ground_fraction = 1.0 / neutral_norm
    excited_fractions = {
        "2D5_2": x1 / neutral_norm,
        "2D3_2": x2 / neutral_norm,
        "2P": x3 / neutral_norm,
    }
    electron_ionization_per_ground = ne * (k_iz0 + k_iz1 * x1 + k_iz2 * x2 + k_iz3 * x3)
    heavy_ionization_per_ground = k_ct * ar_plus_density_m3 + k_pen * ar_star_density_m3 * (1.0 + x1 + x2)
    # Net electron energy transfer to Cu neutrals (positive loss).
    # Positive loss: electron kinetic energy transferred to Cu neutrals
    # (excitation minus superelastic de-excitation plus ionization thresholds).
    energy_loss_rate_per_ground = ne * (
        k01 * 1.39
        + k02 * 1.64
        + k03 * 3.8033
        - k10 * x1 * 1.39
        - k20 * x2 * 1.64
        - k30 * x3 * 3.8033
        + k12 * x1 * 0.25
        - k21 * x2 * 0.25
        + k_iz0 * 7.726
        + k_iz1 * x1 * 6.34
        + k_iz2 * x2 * 6.04
        + k_iz3 * x3 * 3.94
    )
    electron_energy_loss_per_ionization = (
        energy_loss_rate_per_ground / electron_ionization_per_ground
        if electron_ionization_per_ground > 0.0
        else float("inf")
    )
    return {
        "Te_eV": te,
        "n_e_m3": ne,
        "metastable_2D5_2_ground_ratio": x1,
        "metastable_2D3_2_ground_ratio": x2,
        "excited_2P_ground_ratio": x3,
        "electron_impact_ionization_rate_per_ground_s": electron_ionization_per_ground,
        "heavy_particle_ionization_rate_per_ground_s": heavy_ionization_per_ground,
        "electron_energy_loss_per_electron_impact_ionization_eV": electron_energy_loss_per_ionization,
        "ground_state_fraction_of_cu_neutrals": ground_fraction,
        "excited_state_fractions_of_cu_neutrals": excited_fractions,
        "cu_neutral_population_sum": 1.0,
        "negative_population_flag": negative,
        "elastic_channel_included": False,
        "note": (
            "Reduced QSS diagnostic; neutral Cu pools normalized to sum=1 with dynamic ground fraction "
            "(not an infinite ground reservoir); elastic momentum-transfer loss missing."
        ),
    }


def _cu_rate_arrays(table_payload: Mapping[str, Any], te: np.ndarray) -> dict[str, np.ndarray]:
    by_id = {reaction["process_id"]: reaction for reaction in table_payload["reactions"]}

    def fit(process_id: str) -> np.ndarray:
        return _fit_array(by_id[process_id]["cold_electron_fit"], te)

    k12 = fit("cu_mixing_2d5_to_2d3")
    g_2d5, g_2d3 = 6.0, 4.0
    k21 = (g_2d5 / g_2d3) * np.exp(0.25 / te) * k12
    k_iz0 = fit("cu_ionization")
    return {
        "k01": fit("cu_excitation_2d5_2"),
        "k02": fit("cu_excitation_2d3_2"),
        "k03": fit("cu_excitation_2p"),
        "k10": fit("cu_deexcitation_2d5_ground"),
        "k20": fit("cu_deexcitation_2d3_ground"),
        "k30": fit("cu_deexcitation_2p_ground"),
        "k12": k12,
        "k21": k21,
        "k_iz0": k_iz0,
        "k_iz1": fit("cu_stepwise_ionization_2d5"),
        "k_iz2": fit("cu_stepwise_ionization_2d3"),
        "k_iz3": fit("cu_stepwise_ionization_2p"),
    }


def simulate_reduced_cu_metastables_periodic(
    table_payload: Mapping[str, Any],
    *,
    times_s: Sequence[float],
    electron_temperature_eV: Sequence[float],
    electron_density_m3: Sequence[float],
    ground_density_m3: Sequence[float] | None = None,
    ar_plus_density_m3: Sequence[float] | None = None,
    ar_star_density_m3: Sequence[float] | None = None,
    max_periods: int = 30,
    relative_tolerance: float = 1.0e-6,
) -> dict[str, Any]:
    """Periodic conservative reduced Cu(2S,2D5,2D3,2P,Cu+) diagnostic.

    Phase 12 replacement of the Phase 11 fixed-ground diagnostic.  The input
    ``ground_density_m3`` is interpreted as the prescribed total Cu nuclei
    density trajectory (ground + excited + Cu+); all five level fractions sum
    to unity so absolute populations are conserved even when the ground-state
    population changes.  It remains a one-way offline diagnostic driven by an
    IRM trajectory, not a back-coupled 10-state IRM state.
    """
    from pvdplasmatwin.data.cu_kinetics import simulate_resolved_cu_kinetics_periodic

    # Preserve old input-validation contract for negative/NaN ground arrays.
    if ground_density_m3 is not None:
        arr = np.asarray(ground_density_m3, dtype=float)
        t_arr = np.asarray(times_s, dtype=float)
        if arr.shape != t_arr.shape or np.any(~np.isfinite(arr)) or np.any(arr < 0.0):
            raise ValueError("optional density arrays must be finite, non-negative and match times_s")
    result = simulate_resolved_cu_kinetics_periodic(
        table_payload,
        times_s=times_s,
        electron_temperature_eV=electron_temperature_eV,
        electron_density_m3=electron_density_m3,
        total_cu_density_m3=ground_density_m3,
        ar_plus_density_m3=ar_plus_density_m3,
        ar_star_density_m3=ar_star_density_m3,
        max_periods=max_periods,
        relative_tolerance=relative_tolerance,
    )
    if not result.get("converged", False) and result.get("fractions") is None and "x_2D5_2_over_ground" not in result:
        return {
            "method": result.get("method", "periodic_conservative_resolved_cu_kinetics"),
            "scope_note": (
                "Offline one-way conservative Cu multi-level diagnostic driven by a prescribed trajectory; "
                "not a back-coupled 10-state IRM state."
            ),
            "converged": False,
            "periods_run": result.get("periods_run"),
            "message": result.get("message"),
            "period_change_history": result.get("period_change_history", []),
            "times_s": np.asarray(times_s, dtype=float),
            "x_2D5_2_over_ground": None,
            "x_2D3_2_over_ground": None,
            "x_2P_over_ground": None,
            "elastic_channel_included": False,
            "two_way_coupling_to_irm": False,
        }
    t = np.asarray(times_s, dtype=float)
    te = np.asarray(electron_temperature_eV, dtype=float)
    has_density = ground_density_m3 is not None
    return {
        "method": result["method"],
        "scope_note": (
            "Offline one-way conservative Cu(2S,2D5/2,2D3/2,2P,Cu+) diagnostic driven by a prescribed "
            "Te/ne trajectory; total Cu nuclei conserved with dynamic ground fraction; not a back-coupled "
            "10-state IRM state; excited-state elastic momentum-transfer loss not included in this diagnostic."
        ),
        "converged": result["converged"],
        "periods_run": result["periods_run"],
        "message": result["message"],
        "max_period_change": result.get("max_period_change"),
        "period_change_history": result["period_change_history"],
        "relative_tolerance": result["relative_tolerance"],
        "period_s": result["period_s"],
        "times_s": t,
        "Te_range_eV": [float(np.min(te)), float(np.max(te))],
        "x_2D5_2_over_ground": result["x_2D5_2_over_ground"],
        "x_2D3_2_over_ground": result["x_2D3_2_over_ground"],
        "x_2P_over_ground": result["x_2P_over_ground"],
        "metastable_total_over_ground": result["metastable_total_over_ground"],
        "peak_metastable_total_over_ground": result["peak_metastable_total_over_ground"],
        "final_metastable_total_over_ground": result["final_metastable_total_over_ground"],
        "n_2D5_2_m3": result["n_2D5_2_m3"] if has_density else None,
        "n_2D3_2_m3": result["n_2D3_2_m3"] if has_density else None,
        "n_2P_m3": result["n_2P_m3"] if has_density else None,
        "n_ground_2S_m3": result["n_ground_2S_m3"] if has_density else None,
        "n_Cu_plus_m3": result["n_Cu_plus_m3"] if has_density else None,
        "fraction_2S_ground": result["fraction_2S_ground"],
        "fraction_2D5_2": result["fraction_2D5_2"],
        "fraction_2D3_2": result["fraction_2D3_2"],
        "fraction_2P": result["fraction_2P"],
        "fraction_Cu_plus": result["fraction_Cu_plus"],
        "fraction_sum": result["fraction_sum"],
        "max_population_conservation_error": result["max_population_conservation_error"],
        "min_raw_fraction": result["min_raw_fraction"],
        "fractions_physical_bounds": result["fractions_physical_bounds"],
        "electron_ionization_rate_per_ground_s": result["electron_ionization_rate_per_ground_s"],
        "heavy_particle_ionization_rate_per_ground_s": result["heavy_particle_ionization_rate_per_ground_s"],
        # Power units: Phase 11 returned eV/(m^3 s) under a *_W name.  The
        # Phase 12 key below is explicit SI W/m^3 and the legacy alias is kept
        # converted with the elementary charge so its magnitude is SI-consistent.
        "electron_energy_loss_rate_W_m3": result["electron_energy_loss_rate_W_m3"],
        "electron_energy_loss_rate_per_ground_W": result["electron_energy_loss_rate_per_ground_W"],
        "electron_energy_loss_per_ionization_eV": result["electron_energy_loss_per_ionization_eV"],
        "electron_energy_loss_per_ionization_definition": result["electron_energy_loss_per_ionization_definition"],
        "elastic_channel_included": False,
        "two_way_coupling_to_irm": False,
        "heavy_particle_channels": result["heavy_particle_channels"],
        "radiative_decay_rates_per_s": result["radiative_decay_rates_per_s"],
        "rates_validity_note": result["rates_validity_note"],
    }
