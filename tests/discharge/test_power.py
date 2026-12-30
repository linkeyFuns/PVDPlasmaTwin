"""Tests for the minimal DC electrical-to-absorbed power helper."""

from __future__ import annotations

import math

import pytest

from pvdplasmatwin.discharge import absorbed_power_from_electrical


def test_absorbed_power_dc_uses_voltage_magnitude_and_efficiency():
    assert absorbed_power_from_electrical(-300.0, 1.0) == pytest.approx(300.0)
    assert absorbed_power_from_electrical(-300.0, 1.0, power_coupling_efficiency=0.8) == pytest.approx(240.0)
    assert absorbed_power_from_electrical(300.0, 0.0, 0.9) == 0.0


@pytest.mark.parametrize(
    ("voltage", "current", "eta"),
    [
        (float("nan"), 1.0, 1.0),
        (300.0, math.inf, 1.0),
        (300.0, -1.0, 1.0),
        (300.0, 1.0, -0.1),
        (300.0, 1.0, 1.1),
        (300.0, 1.0, float("nan")),
    ],
)
def test_absorbed_power_rejects_invalid_inputs(voltage, current, eta):
    with pytest.raises(ValueError):
        absorbed_power_from_electrical(voltage, current, eta)
