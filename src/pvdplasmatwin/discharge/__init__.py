"""Phase 1 pure-Ar 0D global-model core (W2) and electrical power helper.

This package implements the model balances, semi-analytic Jacobian and pointwise
conservation diagnostics.  Steady-state and transient numerical solvers belong to
W3; scan/CLI/UI and PlasmaState export belong to W4.
"""

from pvdplasmatwin.discharge.global_ar import (
    ArGlobalModel,
    ArGlobalParameters,
    GlobalModelDiagnostics,
)
from pvdplasmatwin.discharge.power import absorbed_power_from_electrical

__all__ = [
    "ArGlobalModel",
    "ArGlobalParameters",
    "GlobalModelDiagnostics",
    "absorbed_power_from_electrical",
]
