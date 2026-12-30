"""Simulation-only process-window optimisation on the Berg surface model (Phase 5)."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from pvdplasmatwin.surface.berg import derived_outputs
from pvdplasmatwin.surface.parameters import BergParameters
from pvdplasmatwin.surface.solver import find_steady_states


def optimize_nitride_process_window(
    params: BergParameters,
    *,
    q_min_sccm: float = 0.50,
    q_max_sccm: float = 1.20,
    n_scan: int = 161,
    max_target_coverage: float = 0.50,
    baseline_q_sccm: float = 0.80,
) -> dict[str, Any]:
    """Scan steady N2 process window, maximise compound deposition flux under a target-coverage cap.

    This is a simulation-layer optimisation demonstration (no real device and no
    closed-loop control): objective = compound deposition flux to the collector;
    constraint = target compound coverage theta_target <= max_target_coverage
    (avoid target poisoning); only stable steady states are eligible.
    """
    if q_min_sccm < 0.0 or q_max_sccm <= q_min_sccm:
        raise ValueError("require 0 <= q_min_sccm < q_max_sccm")
    if not 0.0 < float(max_target_coverage) <= 1.0:
        raise ValueError("max_target_coverage must lie in (0, 1]")
    if int(n_scan) < 10:
        raise ValueError("n_scan must be >= 10")
    rows: list[dict[str, Any]] = []
    for q in np.linspace(float(q_min_sccm), float(q_max_sccm), int(n_scan)):
        try:
            states = find_steady_states(params, float(q))
        except ValueError:
            continue
        stable_states = [s for s in states if s.stable]
        for root_index, state in enumerate(states, start=1):
            if not state.stable:
                continue
            out = derived_outputs(params, state.p_Pa, state.theta_target, state.theta_collector)
            compound_fraction = float(out["film_compound_fraction_proxy"])
            compound_flux = float(out["collector_compound_deposition_flux_m2_s"])
            objective = compound_flux
            branch = "low_p" if stable_states and state.p_Pa == min(s.p_Pa for s in stable_states) else "high_p"
            feasible = bool(state.theta_target <= float(max_target_coverage))
            rows.append(
                {
                    "flow_sccm": float(q),
                    "root_index": int(root_index),
                    "n_roots": int(len(states)),
                    "branch": branch,
                    "p_Pa": float(state.p_Pa),
                    "theta_target": float(state.theta_target),
                    "theta_collector": float(state.theta_collector),
                    "relative_deposition_flux": float(state.relative_deposition_flux),
                    "collector_total_metal_deposition_flux_m2_s": float(out["collector_total_metal_deposition_flux_m2_s"]),
                    "compound_deposition_flux_m2_s": compound_flux,
                    "metal_deposition_flux_m2_s": float(out["collector_metal_deposition_flux_m2_s"]),
                    "film_compound_fraction_proxy": compound_fraction,
                    "feasible": feasible,
                    "mode": str(state.mode),
                }
            )
    if not rows:
        raise ValueError("no stable steady states found in scan window")
    frame = pd.DataFrame(rows)
    feasible_frame = frame[frame["feasible"]]
    if feasible_frame.empty:
        raise ValueError("no stable steady state satisfies the target-coverage constraint")
    best = feasible_frame.loc[feasible_frame["compound_deposition_flux_m2_s"].idxmax()].to_dict()
    # Baseline state at baseline_q_sccm on the stable low-pressure branch (for comparison).
    try:
        base_states = [s for s in find_steady_states(params, float(baseline_q_sccm)) if s.stable]
        base_state = min(base_states, key=lambda s: s.p_Pa)
        base_out = derived_outputs(params, base_state.p_Pa, base_state.theta_target, base_state.theta_collector)
        baseline = {
            "flow_sccm": float(baseline_q_sccm),
            "p_Pa": float(base_state.p_Pa),
            "theta_target": float(base_state.theta_target),
            "theta_collector": float(base_state.theta_collector),
            "collector_total_metal_deposition_flux_m2_s": float(
                base_out["collector_total_metal_deposition_flux_m2_s"]
            ),
            "compound_deposition_flux_m2_s": float(base_out["collector_compound_deposition_flux_m2_s"]),
            "film_compound_fraction_proxy": float(base_out["film_compound_fraction_proxy"]),
            "feasible": bool(base_state.theta_target <= float(max_target_coverage)),
            "mode": str(base_state.mode),
        }
    except Exception:
        baseline = None
    improvement = None
    if baseline is not None:
        base_obj = float(baseline["compound_deposition_flux_m2_s"])
        if base_obj > 0.0:
            improvement = (float(best["compound_deposition_flux_m2_s"]) - base_obj) / base_obj
    return {
        "scan": frame,
        "best": best,
        "baseline": baseline,
        "objective_improvement_fraction_vs_baseline": improvement,
        "constraints": {
            "flow_bounds_sccm": [float(q_min_sccm), float(q_max_sccm)],
            "max_target_coverage": float(max_target_coverage),
            "stable_states_only": True,
            "objective": "maximize collector_compound_deposition_flux_m2_s",
        },
        "scope": "simulation-only optimization on synthetic Berg steady states; no real device or closed-loop control",
    }
