"""Dynamic integration of the three-state Berg model."""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

from pvdstatelab.data.protocols import Protocol
from pvdstatelab.physics.berg import (
    classify_mode,
    derived_outputs,
    make_extended_jacobian,
    make_extended_rhs,
    make_jacobian,
    make_rhs,
    reactive_budget_from_extended,
)
from pvdstatelab.physics.parameters import BergParameters
from pvdstatelab.solver.steady import find_steady_states, select_steady_state

DEFAULT_ATOL = (1.0e-11, 1.0e-12, 1.0e-12)


@dataclass
class SimulationResult:
    protocol_name: str
    dataset: str
    time_s: np.ndarray
    q_sccm: np.ndarray
    states: np.ndarray
    derived: dict[str, np.ndarray]
    observations: dict[str, np.ndarray]
    initial_state: np.ndarray
    success: bool
    message: str
    nfev: int
    method: str
    rtol: float
    atol: np.ndarray
    max_step: float
    budget: dict[str, np.ndarray] | None = field(default=None)

    @property
    def p_Pa(self) -> np.ndarray:
        return self.states[:, 0]

    @property
    def theta_target(self) -> np.ndarray:
        return self.states[:, 1]

    @property
    def theta_collector(self) -> np.ndarray:
        return self.states[:, 2]

    @property
    def mode(self) -> np.ndarray:
        return classify_mode(self.theta_target)

    def to_frame(self) -> pd.DataFrame:
        out = self.derived
        return pd.DataFrame(
            {
                "protocol_id": self.protocol_name,
                "dataset": self.dataset,
                "time_s": self.time_s,
                "q_sccm": self.q_sccm,
                "p_Pa": self.p_Pa,
                "theta_target": self.theta_target,
                "theta_collector": self.theta_collector,
                "relative_deposition_flux": out["relative_deposition_flux"],
                "film_compound_fraction_proxy": out["film_compound_fraction_proxy"],
                "target_metal_sputter_flux_m2_s": out["target_metal_sputter_flux_m2_s"],
                "target_compound_sputter_flux_m2_s": out["target_compound_sputter_flux_m2_s"],
                "collector_metal_deposition_flux_m2_s": out["collector_metal_deposition_flux_m2_s"],
                "collector_compound_deposition_flux_m2_s": out["collector_compound_deposition_flux_m2_s"],
                "target_chemisorption_molecules_s": out["target_chemisorption_molecules_s"],
                "collector_chemisorption_molecules_s": out["collector_chemisorption_molecules_s"],
                "pump_molecules_s": out["pump_molecules_s"],
                "mode": self.mode,
            }
        )

    def summary(self) -> dict[str, float | str | bool | int]:
        return {
            "protocol_name": self.protocol_name,
            "dataset": self.dataset,
            "success": bool(self.success),
            "method": self.method,
            "nfev": int(self.nfev),
            "p_final_Pa": float(self.p_Pa[-1]),
            "theta_target_final": float(self.theta_target[-1]),
            "theta_collector_final": float(self.theta_collector[-1]),
            "relative_flux_final": float(self.derived["relative_deposition_flux"][-1]),
            "mode_final": str(self.mode[-1]),
            "min_p_Pa": float(np.min(self.p_Pa)),
            "max_p_Pa": float(np.max(self.p_Pa)),
            "min_theta_target": float(np.min(self.theta_target)),
            "max_theta_target": float(np.max(self.theta_target)),
        }


def _atol_vector(atol) -> np.ndarray:
    arr = np.asarray(atol, dtype=float)
    if arr.ndim == 0:
        return np.full(3, float(arr))
    if arr.shape != (3,):
        raise ValueError("atol must be a scalar or length-3 sequence for [p, theta_t, theta_s]")
    return arr


def simulate_protocol(
    params: BergParameters,
    protocol: Protocol,
    *,
    method: str = "LSODA",
    rtol: float = 1.0e-8,
    atol=DEFAULT_ATOL,
    max_step: float = np.inf,
    compute_budget: bool = False,
) -> SimulationResult:
    """Equilibrate at protocol.initial_q_sccm, then integrate q(t)."""
    states = find_steady_states(params, protocol.initial_q_sccm)
    initial = select_steady_state(states, protocol.initial_branch)
    y0 = np.array([initial.p_Pa, initial.theta_target, initial.theta_collector], dtype=float)

    eval_times = protocol.time_s
    t_end = float(eval_times[-1])
    atol_vec = _atol_vector(atol)

    if compute_budget:
        rhs = make_extended_rhs(params, protocol.q_of_t)
        jac = make_extended_jacobian(params)
        y0_solve = np.concatenate([y0, np.zeros(3)])
        atol_solve = np.concatenate([atol_vec, np.full(3, 1.0e-6)])
    else:
        rhs = make_rhs(params, protocol.q_of_t)
        jac = make_jacobian(params)
        y0_solve = y0
        atol_solve = atol_vec

    if t_end <= 0.0:
        ext_arr = y0_solve[None, :]
        sol_y = y0[:, None]
        success, message, nfev = True, "initial state only (t_end=0)", 0
    else:
        sol = solve_ivp(
            rhs,
            (0.0, t_end),
            y0_solve,
            method=method,
            t_eval=eval_times,
            jac=jac,
            rtol=float(rtol),
            atol=atol_solve,
            max_step=float(max_step),
        )
        if not sol.success:
            raise RuntimeError(f"Dynamic integration failed for {protocol.name}: {sol.message}")
        if compute_budget:
            ext_arr = np.asarray(sol.y, dtype=float).T
            sol_y = np.asarray(sol.y[:3], dtype=float)
        else:
            ext_arr = None
            sol_y = sol.y
        success, message, nfev = bool(sol.success), str(sol.message), int(sol.nfev)

    state_arr = np.asarray(sol_y, dtype=float).T.reshape(-1, 3)
    p = state_arr[:, 0]
    tt = state_arr[:, 1]
    ts = state_arr[:, 2]
    derived = derived_outputs(params, p, tt, ts)
    observations = {
        "p_Pa": p.copy(),
        "rel_flux": derived["relative_deposition_flux"].copy(),
        "oes": (1.0 - tt).copy(),
    }
    q_eval = np.asarray(protocol.q_of_t(eval_times), dtype=float)

    budget = None
    if compute_budget:
        budget = reactive_budget_from_extended(params, eval_times, ext_arr, q_eval)

    return SimulationResult(
        protocol_name=protocol.name,
        dataset=protocol.dataset,
        time_s=np.asarray(eval_times, dtype=float).copy(),
        q_sccm=q_eval,
        states=state_arr,
        derived=derived,
        observations=observations,
        initial_state=y0,
        success=success,
        message=message,
        nfev=nfev,
        method=method,
        rtol=float(rtol),
        atol=atol_vec,
        max_step=float(max_step),
        budget=budget,
    )
