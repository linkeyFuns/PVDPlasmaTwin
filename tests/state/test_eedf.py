"""Tests for EEDF validation and Maxwellian construction."""

from __future__ import annotations

import numpy as np
import pytest

from pvdplasmatwin.state import EEDF, EEDF_NORMALIZATION_TOLERANCE, maxwellian_eedf


def test_maxwellian_eedf_is_normalised_with_correct_mean_energy():
    te = 3.0
    eedf = maxwellian_eedf(te)
    assert eedf.integral == pytest.approx(1.0, abs=1e-12)
    assert eedf.mean_energy_eV == pytest.approx(1.5 * te, rel=2e-3)
    assert eedf.source == "maxwellian"
    assert np.all(eedf.probability_per_eV >= 0.0)
    assert eedf.energy_eV[0] == 0.0
    assert np.all(np.diff(eedf.energy_eV) > 0.0)
    assert abs(eedf.integral - 1.0) <= EEDF_NORMALIZATION_TOLERANCE


@pytest.mark.parametrize("bad_te", [0.0, -1.0, np.nan, np.inf])
def test_maxwellian_eedf_rejects_invalid_temperature(bad_te):
    with pytest.raises(ValueError):
        maxwellian_eedf(bad_te)


def test_eedf_rejects_non_normalised_or_malformed_arrays():
    energy = np.linspace(0.0, 10.0, 21)
    probability = np.ones_like(energy) / 10.0  # integrates to 1
    good = EEDF(energy, probability)
    assert good.integral == pytest.approx(1.0)

    with pytest.raises(ValueError, match="integrate to 1"):
        EEDF(energy, probability * 1.01)
    with pytest.raises(ValueError, match="strictly increasing"):
        EEDF(energy[::-1], probability)
    with pytest.raises(ValueError, match="non-negative"):
        bad_energy = energy.copy()
        bad_energy[0] = -1.0
        EEDF(bad_energy, probability)
    with pytest.raises(ValueError, match="non-negative"):
        EEDF(energy, -probability)
    with pytest.raises(ValueError, match="equal length"):
        EEDF(energy, probability[:-1])
    with pytest.raises(ValueError, match="1-D"):
        EEDF(energy.reshape(3, 7), probability.reshape(3, 7))
    with pytest.raises(ValueError, match="at least two"):
        EEDF([0.0], [1.0])
    with pytest.raises(ValueError, match="finite"):
        p = probability.copy()
        p[3] = np.nan
        EEDF(energy, p)
