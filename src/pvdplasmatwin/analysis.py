"""Read-only analysis helpers for time-resolved and species-evolution views."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

from pvdplasmatwin.state import PlasmaState, get_species_spec


def analyze_state_species_evolution(state: PlasmaState) -> dict[str, Any]:
    """Build a backend table/summary of species evolution from a PlasmaState."""
    if not isinstance(state, PlasmaState):
        raise TypeError("state must be a PlasmaState")
    rows: list[dict[str, Any]] = []
    for t_index in range(state.n_times):
        for z_index, zone in enumerate(state.zones):
            ne = float(state.electron_density_m3[t_index, z_index])
            row: dict[str, Any] = {
                "time_s": float(state.time_s[t_index]),
                "zone_id": zone.id,
                "electron_density_m3": ne,
                "electron_temperature_eV": float(state.electron_temperature_eV[t_index, z_index]),
                "gas_pressure_Pa": float(state.gas_pressure_Pa[t_index, z_index]),
                "gas_temperature_K": float(state.gas_temperature_K[t_index, z_index]),
            }
            if state.absorbed_power_W is not None:
                row["absorbed_power_W"] = float(state.absorbed_power_W[t_index, z_index])
            total_argon = 0.0
            total_metal = 0.0
            for sid, values in state.species_densities_m3.items():
                density = float(values[t_index, z_index])
                row[f"species/{sid}_m3"] = density
                row[f"fraction_of_ne/species/{sid}"] = density / ne if ne > 0.0 else 0.0
                spec = get_species_spec(sid)
                if spec.symbol == "Ar":
                    total_argon += density
                elif spec.symbol in {"Al", "Cu"}:
                    total_metal += density
            row["total_argon_density_m3"] = total_argon
            row["total_metal_density_m3"] = total_metal
            rows.append(row)
    frame = pd.DataFrame(rows)
    summary: dict[str, Any] = {
        "state_id": state.state_id,
        "mode": state.mode,
        "n_times": state.n_times,
        "n_zones": state.n_zones,
        "zone_ids": list(state.zone_ids),
        "species_ids": list(state.species_ids),
        "peak_electron_density_m3": float(np.max(state.electron_density_m3)),
        "peak_electron_temperature_eV": float(np.max(state.electron_temperature_eV)),
    }
    for zone_id in state.zone_ids:
        zone_rows = frame[frame["zone_id"] == zone_id]
        if zone_rows.empty:
            continue
        summary[f"{zone_id}_peak_electron_density_m3"] = float(zone_rows["electron_density_m3"].max())
        summary[f"{zone_id}_peak_electron_temperature_eV"] = float(zone_rows["electron_temperature_eV"].max())
        summary[f"{zone_id}_final_electron_temperature_eV"] = float(zone_rows["electron_temperature_eV"].iloc[-1])
    return {"frame": frame, "summary": summary}
