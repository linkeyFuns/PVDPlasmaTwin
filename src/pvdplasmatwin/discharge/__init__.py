"""Phase 1 pure-Ar 0D global-model core (W2), solvers (W3) and DC power helper."""

from pvdplasmatwin.discharge.global_ar import (
    ArGlobalModel,
    ArGlobalParameters,
    GlobalModelDiagnostics,
)
from pvdplasmatwin.discharge.power import absorbed_power_from_electrical
from pvdplasmatwin.discharge.solver import (
    DEFAULT_STEADY_LOG_SPAN,
    DEFAULT_STEADY_MAX_NFEV,
    DEFAULT_STEADY_RESIDUAL_TOLERANCE,
    DEFAULT_TRANSIENT_MAX_STEP,
    DEFAULT_TRANSIENT_RTOL,
    STEADY_SCAN_PARAMETERS,
    SteadySolution,
    SteadySolveError,
    TransientSolution,
    TransientSolveError,
    run_steady_scan,
    simulate_transient,
    solve_steady,
    steady_transient_consistency,
)

__all__ = [
    "ArGlobalModel",
    "ArGlobalParameters",
    "GlobalModelDiagnostics",
    "absorbed_power_from_electrical",
    "SteadySolution",
    "SteadySolveError",
    "TransientSolution",
    "TransientSolveError",
    "solve_steady",
    "run_steady_scan",
    "simulate_transient",
    "steady_transient_consistency",
    "STEADY_SCAN_PARAMETERS",
    "DEFAULT_STEADY_RESIDUAL_TOLERANCE",
    "DEFAULT_STEADY_LOG_SPAN",
    "DEFAULT_STEADY_MAX_NFEV",
    "DEFAULT_TRANSIENT_RTOL",
    "DEFAULT_TRANSIENT_MAX_STEP",
]
