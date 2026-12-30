"""0D global-model cores, solvers and DC power helpers (Phase 1 Ar, Phase 2 Ar-metal)."""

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

from pvdplasmatwin.discharge.global_ar_metal import (
    ArMetalDiagnostics,
    ArMetalGlobalModel,
    ArMetalParameters,
    dcms_electrical_operating_point,
)
from pvdplasmatwin.discharge.metal_solver import (
    ArMetalSteadySolution,
    ArMetalTransientSolution,
    MetalSteadySolveError,
    MetalTransientSolveError,
    build_mode_b_model,
    run_metal_voltage_scan,
    simulate_metal_transient,
    solve_steady_metal,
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
    "ArMetalParameters",
    "ArMetalGlobalModel",
    "ArMetalDiagnostics",
    "dcms_electrical_operating_point",
    "ArMetalSteadySolution",
    "ArMetalTransientSolution",
    "MetalSteadySolveError",
    "MetalTransientSolveError",
    "build_mode_b_model",
    "solve_steady_metal",
    "run_metal_voltage_scan",
    "simulate_metal_transient",
]
