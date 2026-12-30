"""Minimal electrical-to-absorbed power coupling for Phase 1 (DC mean values)."""

from __future__ import annotations

import math


def absorbed_power_from_electrical(
    voltage_V: float,
    current_A: float,
    power_coupling_efficiency: float = 1.0,
) -> float:
    """Return P_abs = eta * |V| * I for DC mean voltage/current magnitudes.

    Parameters
    ----------
    voltage_V:
        Target/discharge voltage.  Negative target bias is accepted; its
        magnitude is used.
    current_A:
        Discharge current magnitude, must be >= 0.
    power_coupling_efficiency:
        Effective fraction eta_abs in [0, 1] of electrical power absorbed by the
        plasma.  This is an effective closure parameter, not a universal constant.

    Notes
    -----
    Phase 1 only supports DC average values.  Waveforms and ion/electron current
    decomposition are planned for later phases; this helper does not claim to
    resolve time-dependent or phase-shifted waveforms.
    """
    v = float(voltage_V)
    i = float(current_A)
    eta = float(power_coupling_efficiency)
    if not (math.isfinite(v) and math.isfinite(i) and math.isfinite(eta)):
        raise ValueError("voltage_V, current_A and power_coupling_efficiency must be finite")
    if i < 0.0:
        raise ValueError("current_A must be >= 0 (pass the discharge current magnitude)")
    if not 0.0 <= eta <= 1.0:
        raise ValueError("power_coupling_efficiency must lie in [0, 1]")
    return float(eta * abs(v) * i)


def ion_impact_energy_eV(target_voltage_V: float, plasma_potential_V: float = 0.0) -> float:
    """Ion impact energy on a negatively biased target referenced to grounded walls.

    Both potentials use the same reference (ground/chamber wall):
    ``V_target`` is the signed target potential (negative for a sputtering
    cathode) and ``V_plasma >= 0`` is the positive plasma potential.  A singly
    charged ion falls through ``V_plasma - V_target``; for ``V_target = -350 V``
    and ``V_plasma = +20 V`` this is 370 eV, not 330 eV.

    Active sputtering requires a negative target bias and a positive sheath
    drop.  ``V_target == 0`` with zero current is retained as an off-state
    boundary and returns ``V_plasma`` (unused because the ion flux is zero).
    """
    v_target = float(target_voltage_V)
    v_plasma = float(plasma_potential_V)
    if not (math.isfinite(v_target) and math.isfinite(v_plasma)):
        raise ValueError("target_voltage_V and plasma_potential_V must be finite")
    if v_plasma < 0.0:
        raise ValueError("plasma_potential_V must be >= 0 (plasma potential relative to grounded wall)")
    drop = v_plasma - v_target
    if drop < 0.0:
        drop = 0.0
    return float(drop)
