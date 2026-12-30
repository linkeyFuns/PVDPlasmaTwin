"""Electron energy distribution function (EEDF) contract for PlasmaState v0.1.

Convention
----------
``energy_eV`` is a strictly increasing non-negative grid in eV.
``probability_per_eV`` is the energy probability density f(E) normalised so that
the trapezoidal integral over ``energy_eV`` equals 1 within 1e-6.  For a
Maxwellian distribution at temperature Te [eV], f(E) = 2/sqrt(pi) * sqrt(E) /
Te^(3/2) * exp(-E/Te).  No silent renormalisation is performed on user data.
"""

from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np

EEDF_NORMALIZATION_TOLERANCE = 1.0e-6


def _trapezoid(y: np.ndarray, x: np.ndarray) -> float:
    trapezoid = getattr(np, "trapezoid", None)
    if trapezoid is None:  # numpy < 2.0
        return float(np.trapz(y, x))
    return float(trapezoid(y, x))


@dataclass(frozen=True)
class EEDF:
    energy_eV: np.ndarray
    probability_per_eV: np.ndarray
    source: str = "unspecified"
    description: str = ""

    def __post_init__(self) -> None:
        energy = np.asarray(self.energy_eV, dtype=float)
        probability = np.asarray(self.probability_per_eV, dtype=float)
        if energy.ndim != 1 or probability.ndim != 1:
            raise ValueError("EEDF energy_eV and probability_per_eV must be 1-D arrays")
        if energy.size != probability.size:
            raise ValueError("EEDF energy_eV and probability_per_eV must have equal length")
        if energy.size < 2:
            raise ValueError("EEDF must contain at least two energy points")
        if not np.all(np.isfinite(energy)) or not np.all(np.isfinite(probability)):
            raise ValueError("EEDF arrays must be finite")
        if np.any(energy < 0.0):
            raise ValueError("EEDF energy grid must be non-negative")
        if np.any(np.diff(energy) <= 0.0):
            raise ValueError("EEDF energy grid must be strictly increasing")
        if np.any(probability < 0.0):
            raise ValueError("EEDF probability density must be non-negative")
        integral = _trapezoid(probability, energy)
        if not math.isfinite(integral) or abs(integral - 1.0) > EEDF_NORMALIZATION_TOLERANCE:
            raise ValueError(
                "EEDF probability_per_eV must integrate to 1 over energy_eV "
                f"within {EEDF_NORMALIZATION_TOLERANCE:g}; got {integral:.9g}"
            )
        object.__setattr__(self, "energy_eV", energy.copy())
        object.__setattr__(self, "probability_per_eV", probability.copy())
        object.__setattr__(self, "source", str(self.source).strip() or "unspecified")
        object.__setattr__(self, "description", str(self.description))

    @property
    def integral(self) -> float:
        return _trapezoid(self.probability_per_eV, self.energy_eV)

    @property
    def mean_energy_eV(self) -> float:
        return _trapezoid(self.energy_eV * self.probability_per_eV, self.energy_eV)

    def validate(self) -> None:
        # Re-run the same invariants in case the frozen dataclass holds mutated arrays.
        EEDF(
            energy_eV=self.energy_eV,
            probability_per_eV=self.probability_per_eV,
            source=self.source,
            description=self.description,
        )


def maxwellian_eedf(
    electron_temperature_eV: float,
    *,
    n_points: int = 600,
    e_max_eV: float | None = None,
    source: str = "maxwellian",
) -> EEDF:
    """Construct a normalised Maxwellian EEDF on a uniform energy grid."""
    te = float(electron_temperature_eV)
    if not math.isfinite(te) or te <= 0.0:
        raise ValueError("electron_temperature_eV must be finite and > 0")
    n = int(n_points)
    if n < 50:
        raise ValueError("n_points must be >= 50 for a resolved Maxwellian EEDF")
    e_max = float(30.0 * te if e_max_eV is None else e_max_eV)
    if not math.isfinite(e_max) or e_max <= 0.0:
        raise ValueError("e_max_eV must be finite and > 0")
    # Quadratic mapping clusters points near E=0, where f(E) ~ sqrt(E); this keeps
    # the trapezoidal mean-energy integral accurate without huge uniform grids.
    u = np.linspace(0.0, 1.0, n)
    energy = e_max * u**2
    raw = (2.0 / math.sqrt(math.pi)) * np.sqrt(energy) / (te**1.5) * np.exp(-energy / te)
    norm = _trapezoid(raw, energy)
    probability = raw / norm
    return EEDF(
        energy_eV=energy,
        probability_per_eV=probability,
        source=source,
        description=f"Maxwellian EEDF, Te={te:g} eV, constructed by pvdplasmatwin",
    )
