"""Physical constants used by PVDPlasmaTwin (SI unless noted).

Sources: SI exact constants (kB, e, N_A); electron mass CODATA 2018; argon molar
mass is the standard atomic weight treated as a model default (override via
model parameters when a specific isotopic composition is needed).
"""

from __future__ import annotations

KB_J_PER_K = 1.380649e-23
ELEMENTARY_CHARGE_C = 1.602176634e-19
AVOGADRO_PER_MOL = 6.02214076e23
ELECTRON_MASS_KG = 9.1093837015e-31
ARGON_MOLAR_MASS_KG_MOL = 0.039948
BOHR_RADIUS_M = 5.29177210903e-11
RYDBERG_EV = 13.605693122994

__all__ = [
    "KB_J_PER_K",
    "ELEMENTARY_CHARGE_C",
    "AVOGADRO_PER_MOL",
    "ELECTRON_MASS_KG",
    "ARGON_MOLAR_MASS_KG_MOL",
    "BOHR_RADIUS_M",
    "RYDBERG_EV",
]
