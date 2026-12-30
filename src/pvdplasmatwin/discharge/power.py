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
