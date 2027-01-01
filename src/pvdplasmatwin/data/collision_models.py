"""Verifiable theoretical collision models for missing evaluated metal channels.

These models are explicitly ``source_class=theoretical``.  They are *not*
evaluated cross sections and must not be presented as literature data.  They
are used where a channel is known to matter physically but no traceable
evaluated/measured table is available locally:

- electron elastic momentum transfer from Cu/Al: first Born approximation for
  a screened Coulomb potential ``V(r) = -(Z e^2 / (4 pi eps0 r)) exp(-r/a_s)``
  with the Thomas-Fermi screening length ``a_s = 0.8853 a0 Z^(-1/3)``.

The Born/screened-Coulomb model is a controlled high/intermediate-energy
estimate.  At very low electron energies (<~1 eV) it neglects polarization,
exchange and shape resonances, so it is provided with an explicit scope note
and is intended for transport/energy-loss sensitivity checks rather than for
claiming evaluated elastic data.  The analytical momentum-transfer integral is
implemented directly so the result can be checked independently.
"""

from __future__ import annotations

import math
from functools import lru_cache
from typing import Any

import numpy as np

from pvdplasmatwin.constants import (
    BOHR_RADIUS_M,
    ELECTRON_MASS_KG,
    ELEMENTARY_CHARGE_C,
    RYDBERG_EV,
)

THOMAS_FERMI_SCREENING_FACTOR = 0.8853
ATOMIC_NUMBER_BY_ELEMENT = {"Al": 13, "Cu": 29}


def theoretical_elastic_model_metadata(element: str) -> dict[str, Any]:
    """Return identity/scope metadata for the screened-Coulomb Born model."""
    symbol = str(element).strip()
    if symbol not in ATOMIC_NUMBER_BY_ELEMENT:
        raise ValueError(f"unsupported element {element!r}; expected one of {sorted(ATOMIC_NUMBER_BY_ELEMENT)}")
    z = ATOMIC_NUMBER_BY_ELEMENT[symbol]
    return {
        "model_id": "screened_coulomb_born_elastic_v0.1",
        "element": symbol,
        "atomic_number": z,
        "source_class": "theoretical",
        "origin": "first_born_screened_coulomb_thomas_fermi",
        "formula": (
            "sigma_m(E) = 4*pi*Z^2*a0^2/K^4 * integral_0^(2K) "
            "x^3/(x^2+c^2)^2 dx; K=sqrt(E/Ry); c=Z^(1/3)/0.8853"
        ),
        "screening_length_m": THOMAS_FERMI_SCREENING_FACTOR * BOHR_RADIUS_M * z ** (-1.0 / 3.0),
        "scope_note": (
            "First Born screened-Coulomb estimate, not evaluated data. Reliable as an order-of-magnitude "
            "transport/energy-loss estimate at intermediate energies; low-energy (<~1 eV) polarization, "
            "exchange and resonances are omitted. Use only with this explicit theoretical label."
        ),
        "not_for": "literature benchmark acceptance or evaluated elastic cross-section claim",
    }


def theoretical_elastic_momentum_transfer_cross_section(
    element: str, energy_eV
) -> np.ndarray:
    """Screened-Coulomb Born momentum-transfer cross section [m^2] for e-Cu/Al.

    In atomic units the Fourier transform of ``V(r)=-Z exp(-r/a_s)/r`` is
    ``V(q)=-4*pi*Z/(q^2+kappa^2)``; the first Born amplitude is
    ``f(q)=-2*Z/(q^2+kappa^2)``.  With ``x=q*a0``, ``K=k*a0=sqrt(E/Ry)`` and
    ``c=kappa*a0=Z^(1/3)/0.8853`` the momentum-transfer integral reduces to

        sigma_m = 4*pi*Z^2*a0^2/K^4 * integral_0^(2K) x^3/(x^2+c^2)^2 dx.

    The integral is evaluated analytically as
    ``0.5*[ln(u/c^2) + c^2/u - 1]`` with ``u=max((2K)^2+c^2, c^2)``.
    """
    symbol = str(element).strip()
    if symbol not in ATOMIC_NUMBER_BY_ELEMENT:
        raise ValueError(f"unsupported element {element!r}; expected one of {sorted(ATOMIC_NUMBER_BY_ELEMENT)}")
    energies = np.asarray(energy_eV, dtype=float)
    if energies.ndim == 0:
        energies = energies.reshape(1)
    if energies.ndim != 1 or np.any(~np.isfinite(energies)) or np.any(energies < 0.0):
        raise ValueError("energy_eV must be a finite non-negative 1-D array")
    z = float(ATOMIC_NUMBER_BY_ELEMENT[symbol])
    c = z ** (1.0 / 3.0) / THOMAS_FERMI_SCREENING_FACTOR
    # At E=0 the Born cross section is regularized to the low-energy limit by
    # taking K -> 0 consistently: sigma(0) = 16*pi*Z^2*a0^2/c^4.
    k = np.sqrt(np.maximum(energies, 0.0) / RYDBERG_EV)
    x_max = 2.0 * k
    u = np.maximum(x_max * x_max + c * c, c * c)
    integral = 0.5 * (np.log(u / (c * c)) + (c * c) / u - 1.0)
    low_limit = 16.0 * math.pi * z * z * BOHR_RADIUS_M**2 / c**4
    out = np.where(k > 0.0, 4.0 * math.pi * z * z * BOHR_RADIUS_M**2 * integral / np.maximum(k**4, 1.0e-300), low_limit)
    out = np.where(energies <= 0.0, low_limit, out)
    return np.asarray(np.maximum(out, 0.0), dtype=float)


def theoretical_elastic_maxwellian_rate(element: str, electron_temperature_eV, *, n_energy: int = 1200) -> np.ndarray:
    """Maxwellian-averaged elastic momentum-transfer rate k_el(Te) [m^3/s]."""
    temperatures = np.asarray(electron_temperature_eV, dtype=float)
    scalar = temperatures.ndim == 0
    te = temperatures.reshape(-1) if scalar else temperatures
    if te.ndim != 1 or np.any(~np.isfinite(te)) or np.any(te <= 0.0):
        raise ValueError("electron_temperature_eV must be finite and > 0")
    if int(n_energy) < 200:
        raise ValueError("n_energy must be >= 200")
    out = np.empty_like(te)
    for index, temp in enumerate(te):
        out[index] = _theoretical_elastic_rate_scalar(element, float(temp), int(n_energy))
    return out[0] if scalar else out


@lru_cache(maxsize=512)
def _theoretical_elastic_rate_scalar(element: str, te: float, n_energy: int) -> float:
    # Integrate on a dimensionless theta=E/Te grid; upper tail is negligible for
    # smooth elastic cross sections over the transport temperatures of interest.
    theta = np.linspace(0.0, 30.0, n_energy)
    energy = theta * te
    sigma = theoretical_elastic_momentum_transfer_cross_section(element, energy)
    speed = np.sqrt(2.0 * energy * ELEMENTARY_CHARGE_C / ELECTRON_MASS_KG)
    f_energy = 2.0 / math.sqrt(math.pi) * np.sqrt(np.maximum(theta, 0.0)) * np.exp(-theta) / te
    integrand = sigma * speed * f_energy * te
    return float(max(np.trapezoid(integrand, theta), 0.0))


def theoretical_elastic_energy_loss_rate_W_m3(
    element: str,
    *,
    electron_temperature_eV: float,
    electron_density_m3: float,
    neutral_density_m3: float,
) -> float:
    """Electron-to-metal elastic energy-loss power density [W/m^3].

    Uses the standard heavy-target energy-loss factor
    ``2*m_e/M`` applied to the electron thermal energy ``(3/2) k_B T_e`` per
    collision: ``P_el = (2 m_e/M) * k_el * n_e * n_metal * (3/2) e T_e``.
    """
    te = float(electron_temperature_eV)
    ne = float(electron_density_m3)
    nm = float(neutral_density_m3)
    if not (math.isfinite(te) and te > 0.0 and math.isfinite(ne) and ne >= 0.0 and math.isfinite(nm) and nm >= 0.0):
        raise ValueError("invalid densities/temperature")
    masses = {"Al": 0.0269815, "Cu": 0.063546}
    if element not in masses:
        raise ValueError(f"unsupported element {element!r}")
    from pvdplasmatwin.constants import AVOGADRO_PER_MOL

    metal_mass = masses[element] / AVOGADRO_PER_MOL
    alpha = 2.0 * ELECTRON_MASS_KG / metal_mass
    rate = float(theoretical_elastic_maxwellian_rate(element, te))
    thermal_energy_J = 1.5 * ELEMENTARY_CHARGE_C * te
    return float(alpha * rate * ne * nm * thermal_energy_J)
