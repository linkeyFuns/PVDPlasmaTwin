"""Export W2/W3 pure-Ar global-model results to PlasmaState v0.1.

Mapping summary
---------------
- Single zone ``chamber`` with model volume and effective wall-loss area.
- ``electron_density_m3`` = n_e; ``species/Ar`` = ground Ar; ``species/Ar+`` = n_e
  (quasineutrality n_i = n_e); ``species/Ar*`` only when the effective lumped
  excited pool is enabled.
- ``electron_temperature_eV`` and ``mean_electron_energy_eV = 1.5 Te``.
- Steady states carry a Maxwellian EEDF at Te.  Transient states leave ``eedf``
  empty because PlasmaState v0.1 stores only one EEDF (per-time EEDF requires a
  future schema version).
- Mode A: direct absorbed power.  Mode B: minimal DC electrical input
  ``P_abs = eta_abs * |V| * I`` which must match the model's absorbed power.
- ``uncertainty`` is an optional caller-supplied mapping; no calibrated
  uncertainty model exists yet in Phase 1 (solver residual is stored in
  provenance, not disguised as an uncertainty).
"""

from __future__ import annotations

from dataclasses import asdict
from datetime import datetime, timezone
import math
from typing import Any, Mapping

import numpy as np

from pvdplasmatwin import __version__
from pvdplasmatwin.discharge.global_ar import ArGlobalModel
from pvdplasmatwin.discharge.power import absorbed_power_from_electrical
from pvdplasmatwin.discharge.solver import SteadySolution, TransientSolution
from pvdplasmatwin.state import PlasmaState, Zone, maxwellian_eedf

EXPORT_MODES = ("A", "B")


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def _normalize_mode(mode: str) -> str:
    text = str(mode).strip().upper()
    if text not in EXPORT_MODES:
        raise ValueError(f"mode must be one of {EXPORT_MODES}, got {mode!r}")
    return text


def _timeseries_2d(value, name: str, n_times: int, *, nonnegative: bool = False) -> np.ndarray:
    arr = np.asarray(value, dtype=float)
    if arr.ndim == 0:
        arr = np.full((n_times, 1), float(arr), dtype=float)
    elif arr.ndim == 1:
        if arr.size != n_times:
            raise ValueError(f"{name} 1-D input must have length {n_times}; got {arr.size}")
        arr = arr.reshape(n_times, 1)
    elif arr.shape != (n_times, 1):
        raise ValueError(f"{name} must be a scalar, length-{n_times} vector or ({n_times}, 1) array")
    if not np.all(np.isfinite(arr)):
        raise ValueError(f"{name} must be finite")
    if nonnegative and np.any(arr < 0.0):
        raise ValueError(f"{name} must be non-negative")
    return arr


def _rates_provenance(model: ArGlobalModel) -> dict[str, Any]:
    rates = model.rates
    return {
        "dataset_id": rates.dataset_id,
        "origin": rates.origin,
        "redistributable": bool(rates.redistributable),
        "manifest_path": str(rates.manifest_path) if rates.manifest_path is not None else None,
        "files": [
            {"path": entry["path"], "sha256": entry["sha256"]} for entry in rates.files
        ],
        "validity": dict(rates.validity),
    }


def _within_validity(model: ArGlobalModel, te_values: np.ndarray) -> bool | None:
    validity = model.rates_validity_electron_temperature_eV
    if validity is None:
        return None
    return bool(np.all((te_values >= validity[0]) & (te_values <= validity[1])))


def _build_state(
    model: ArGlobalModel,
    *,
    kind: str,
    states: np.ndarray,
    time_s: np.ndarray,
    te_values: np.ndarray,
    mean_energy_values: np.ndarray,
    eedf,
    mode: str,
    state_id: str | None,
    voltage_V,
    current_A,
    power_coupling_efficiency: float,
    uncertainty: Mapping[str, Any] | None,
    applicability: Mapping[str, Any] | None,
    provenance_extra: Mapping[str, Any] | None,
    solution_provenance: Mapping[str, Any],
) -> PlasmaState:
    if not isinstance(model, ArGlobalModel):
        raise TypeError("model must be an ArGlobalModel")
    mode_norm = _normalize_mode(mode)
    n_times = int(time_s.size)
    if states.ndim != 2 or states.shape[0] != n_times or states.shape[1] != model.state_size:
        raise ValueError(f"states shape {states.shape} is incompatible with time grid and model")

    params = model.params
    params_dict = asdict(params)
    eedf_source = eedf is not None
    eta = float(power_coupling_efficiency)
    if mode_norm == "B":
        if voltage_V is None or current_A is None:
            raise ValueError("mode 'B' requires both voltage_V and current_A (DC mean values)")
        v_arr = _timeseries_2d(voltage_V, "voltage_V", n_times)
        i_arr = _timeseries_2d(current_A, "current_A", n_times, nonnegative=True)
        p_elec = np.array(
            [absorbed_power_from_electrical(v_arr[t, 0], i_arr[t, 0], eta) for t in range(n_times)],
            dtype=float,
        )
        if not math.isclose(
            float(params.absorbed_power_W),
            float(np.mean(p_elec)),
            rel_tol=1.0e-9,
            abs_tol=1.0e-12,
        ) or np.max(np.abs(p_elec - params.absorbed_power_W)) > 1.0e-9 * max(params.absorbed_power_W, 1.0):
            raise ValueError(
                "mode 'B' electrical input does not match model absorbed_power_W: "
                f"η|V|I={float(np.mean(p_elec)):.12g} vs model {params.absorbed_power_W:.12g}"
            )
    else:
        if (voltage_V is None) != (current_A is None):
            raise ValueError("voltage_V and current_A must be provided together (or both omitted)")
        if voltage_V is not None:
            v_arr = _timeseries_2d(voltage_V, "voltage_V", n_times)
            i_arr = _timeseries_2d(current_A, "current_A", n_times, nonnegative=True)
        else:
            v_arr = None
            i_arr = None
        p_elec = None

    absorbed_power = np.full((n_times, 1), float(params.absorbed_power_W), dtype=float)
    if p_elec is not None:
        absorbed_power[:, 0] = p_elec

    species: dict[str, np.ndarray] = {
        "Ar": states[:, 1:2].copy(),
        "Ar+": states[:, 0:1].copy(),
    }
    if model.include_excited_pool:
        species["Ar*"] = states[:, 2:3].copy()

    te_arr = np.asarray(te_values, dtype=float).reshape(n_times, 1)
    mean_arr = np.asarray(mean_energy_values, dtype=float).reshape(n_times, 1)
    gas_pressure = np.full((n_times, 1), float(params.gas_pressure_Pa), dtype=float)
    gas_temperature = np.full((n_times, 1), float(params.gas_temperature_K), dtype=float)

    zone = Zone(
        id="chamber",
        volume_m3=float(params.volume_m3),
        target_area_m2=None,
        wall_loss_area_m2=float(params.effective_wall_loss_area_m2),
        description=(
            "0D global-model zone; wall_loss_area_m2 is the effective loss area "
            f"(edge_to_center_ratio={params.edge_to_center_ratio:g})"
        ),
    )

    within = _within_validity(model, te_arr[:, 0])
    base_applicability: dict[str, Any] = {
        "status": "synthetic_benchmark" if model.rates.origin == "synthetic" else "model_output",
        "model": "pure_ar_0d_global_model",
        "chemistry": "Ar/Ar+/e + effective_lumped_Ar*" if model.include_excited_pool else "Ar/Ar+/e",
        "eedf": "maxwellian",
        "rates_origin": model.rates.origin,
        "rates_dataset_id": model.rates.dataset_id,
        "within_rates_validity": within,
        "rates_validity_electron_temperature_eV": (
            list(model.rates_validity_electron_temperature_eV)
            if model.rates_validity_electron_temperature_eV is not None
            else None
        ),
        "electron_temperature_eV_range": [float(np.min(te_arr)), float(np.max(te_arr))],
        "validated_domain": None,
        "notes": (
            "Phase 1 pure-Ar 0D global-model output. No real-device quantitative validation; "
            "synthetic/collisional data are not evaluated experimental data."
        ),
    }
    if applicability:
        base_applicability.update(dict(applicability))

    created = _utc_now()
    if state_id is None:
        stamp = created.replace("-", "").replace(":", "")
        state_id = f"ar-global-{kind}-{stamp}"
    provenance: dict[str, Any] = {
        "producer": "pvdplasmatwin",
        "producer_version": __version__,
        "created_utc": created,
        "model": "pure_ar_0d_global_model",
        "model_kind": kind,
        "mode": mode_norm,
        "chemistry": base_applicability["chemistry"],
        "eedf": "maxwellian" if eedf_source else "not_stored_for_transient",
        "wall_loss_closure": "bohm_flux_with_explicit_effective_area_and_edge_to_center_ratio",
        "neutral_gas_closure": "linear_reservoir_exchange",
        "power_input": "mode_B_dc_eta_abs_V_I" if mode_norm == "B" else "mode_A_direct_absorbed_power",
        "power_coupling_efficiency": eta if mode_norm == "B" else None,
        "parameters": params_dict,
        "rates": _rates_provenance(model),
        "solution": dict(solution_provenance),
        "assumptions": [
            "0D well-mixed plasma; quasineutrality n_i = n_e (Ar+ density equals electron density)",
            "Maxwellian EEDF; rate coefficients from the referenced W1 dataset",
            "Ions lost to walls recombine into ground-state Ar; electrons carry the effective wall energy",
            "Ground Ar exchanges linearly with a reservoir at gas_pressure_Pa / (kB gas_temperature_K)",
            "Absorbed power is deposited in the electron system; secondary electron/ohmic heating are not resolved separately",
            "Ar* (if present) is an effective lumped pool, not a spectroscopic level density",
        ],
        "data_sources": list(model.rates.sources),
    }
    if provenance_extra:
        provenance.update(dict(provenance_extra))

    return PlasmaState(
        state_id=state_id,
        mode=mode_norm,
        time_s=np.asarray(time_s, dtype=float),
        zones=[zone],
        species_densities_m3=species,
        electron_density_m3=states[:, 0:1].copy(),
        electron_temperature_eV=te_arr,
        mean_electron_energy_eV=mean_arr,
        eedf=eedf,
        gas_pressure_Pa=gas_pressure,
        gas_temperature_K=gas_temperature,
        voltage_V=v_arr,
        current_A=i_arr,
        absorbed_power_W=absorbed_power,
        uncertainty={} if uncertainty is None else dict(uncertainty),
        applicability=base_applicability,
        provenance=provenance,
    )


def steady_to_plasma_state(
    model: ArGlobalModel,
    steady: SteadySolution,
    *,
    mode: str = "A",
    state_id: str | None = None,
    voltage_V: float | None = None,
    current_A: float | None = None,
    power_coupling_efficiency: float = 1.0,
    uncertainty: Mapping[str, Any] | None = None,
    applicability: Mapping[str, Any] | None = None,
    provenance_extra: Mapping[str, Any] | None = None,
) -> PlasmaState:
    """Export a ``SteadySolution`` (mode A or minimal DC mode B) to PlasmaState v0.1."""
    if not isinstance(model, ArGlobalModel):
        raise TypeError("model must be an ArGlobalModel")
    if not isinstance(steady, SteadySolution):
        raise TypeError("steady must be a SteadySolution")
    te = float(steady.electron_temperature_eV)
    eedf = maxwellian_eedf(te, n_points=model.params.eedf_n_points)
    solution_provenance = {
        "solver_kind": "steady",
        "relative_residual": float(steady.relative_residual),
        "residual_tolerance": float(steady.residual_tolerance),
        "nfev": int(steady.nfev),
        "stable": bool(steady.stable),
        "max_real_eigenvalue_per_s": float(steady.max_real_eigenvalue),
        "message": steady.message,
    }
    return _build_state(
        model,
        kind="steady",
        states=steady.state.reshape(1, -1),
        time_s=np.array([0.0], dtype=float),
        te_values=np.array([te], dtype=float),
        mean_energy_values=np.array([float(steady.mean_electron_energy_eV)], dtype=float),
        eedf=eedf,
        mode=mode,
        state_id=state_id,
        voltage_V=voltage_V,
        current_A=current_A,
        power_coupling_efficiency=power_coupling_efficiency,
        uncertainty=uncertainty,
        applicability=applicability,
        provenance_extra=provenance_extra,
        solution_provenance=solution_provenance,
    )


def transient_to_plasma_state(
    model: ArGlobalModel,
    transient: TransientSolution,
    *,
    mode: str = "A",
    state_id: str | None = None,
    voltage_V: float | np.ndarray | None = None,
    current_A: float | np.ndarray | None = None,
    power_coupling_efficiency: float = 1.0,
    uncertainty: Mapping[str, Any] | None = None,
    applicability: Mapping[str, Any] | None = None,
    provenance_extra: Mapping[str, Any] | None = None,
) -> PlasmaState:
    """Export a ``TransientSolution`` (mode A or minimal DC mode B) to PlasmaState v0.1."""
    if not isinstance(model, ArGlobalModel):
        raise TypeError("model must be an ArGlobalModel")
    if not isinstance(transient, TransientSolution):
        raise TypeError("transient must be a TransientSolution")
    solution_provenance: dict[str, Any] = {
        "solver_kind": "transient",
        "nfev": int(transient.nfev),
        "method": transient.method,
        "rtol": float(transient.rtol),
        "max_step": float(transient.max_step),
        "used_log_state": bool(transient.used_log_state),
        "message": transient.message,
    }
    if transient.particle_closure_relative is not None:
        solution_provenance["max_particle_closure_relative"] = float(
            np.max(transient.particle_closure_relative)
        )
        solution_provenance["max_energy_closure_relative"] = float(
            np.max(transient.energy_closure_relative)
        )
    return _build_state(
        model,
        kind="transient",
        states=transient.states,
        time_s=transient.time_s,
        te_values=transient.electron_temperature_eV,
        mean_energy_values=transient.mean_electron_energy_eV,
        eedf=None,
        mode=mode,
        state_id=state_id,
        voltage_V=voltage_V,
        current_A=current_A,
        power_coupling_efficiency=power_coupling_efficiency,
        uncertainty=uncertainty,
        applicability=applicability,
        provenance_extra=provenance_extra,
        solution_provenance=solution_provenance,
    )
