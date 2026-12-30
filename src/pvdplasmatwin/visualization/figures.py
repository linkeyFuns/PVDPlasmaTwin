"""Minimal Plotly figures for the Phase 1 pure-Ar global-model workspace."""

from __future__ import annotations

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from pvdplasmatwin.discharge import TransientSolution

SCAN_AXIS_LABELS = {
    "absorbed_power_W": "Absorbed power (W)",
    "gas_pressure_Pa": "Gas pressure (Pa)",
    "gas_exchange_frequency_per_s": "Gas exchange frequency (1/s)",
    "effective_wall_loss_area_m2": "Effective wall-loss area (m^2)",
    "volume_m3": "Volume (m^3)",
    "edge_to_center_ratio": "Edge-to-center ratio h_l",
    "wall_kinetic_energy_factor": "Wall kinetic energy factor",
    "wall_sheath_energy_eV": "Wall sheath energy (eV)",
    "star_quench_frequency_per_s": "Ar* quench frequency (1/s)",
}


def transient_figure(transient: TransientSolution, *, title: str | None = None) -> go.Figure:
    """Electron density, temperature, excited pool and closure diagnostics versus time."""
    frame = transient.to_frame()
    t = frame["time_s"].to_numpy()
    fig = make_subplots(
        rows=2,
        cols=2,
        vertical_spacing=0.14,
        horizontal_spacing=0.12,
        subplot_titles=(
            "Electron density n_e (m^-3)",
            "Electron temperature T_e (eV)",
            "Ground / excited Ar density (m^-3)",
            "Relative closure error",
        ),
    )
    fig.add_trace(
        go.Scatter(x=t, y=frame["electron_density_m3"], mode="lines", name="n_e", line=dict(color="#1f77b4", width=2.4)),
        row=1,
        col=1,
    )
    fig.add_trace(
        go.Scatter(
            x=t,
            y=frame["electron_temperature_eV"],
            mode="lines",
            name="T_e",
            line=dict(color="#d35400", width=2.4),
        ),
        row=1,
        col=2,
    )
    fig.add_trace(
        go.Scatter(
            x=t,
            y=frame["ground_ar_density_m3"],
            mode="lines",
            name="Ar ground",
            line=dict(color="#16a085", width=2.2),
        ),
        row=2,
        col=1,
    )
    if "excited_ar_density_m3" in frame.columns:
        fig.add_trace(
            go.Scatter(
                x=t,
                y=frame["excited_ar_density_m3"],
                mode="lines",
                name="Ar* effective",
                line=dict(color="#7d3c98", width=2.0, dash="dash"),
            ),
            row=2,
            col=1,
        )
    if "energy_closure_relative" in frame.columns:
        fig.add_trace(
            go.Scatter(
                x=t,
                y=np.maximum(frame["energy_closure_relative"], 1.0e-30),
                mode="lines",
                name="energy closure",
                line=dict(color="#c0392b", width=2.0, dash="dash"),
            ),
            row=2,
            col=2,
        )
        fig.add_trace(
            go.Scatter(
                x=t,
                y=np.maximum(frame["particle_closure_relative"], 1.0e-30),
                mode="lines",
                name="particle closure",
                line=dict(color="#2e86c1", width=2.0, dash="dot"),
            ),
            row=2,
            col=2,
        )
        fig.update_yaxes(type="log", row=2, col=2)
    else:
        fig.add_annotation(
            x=0.5,
            y=0.5,
            xref="x4 domain",
            yref="y4 domain",
            text="Conservation tracking disabled",
            showarrow=False,
        )
    fig.update_xaxes(title_text="Time (s)", row=1, col=1)
    fig.update_xaxes(title_text="Time (s)", row=1, col=2)
    fig.update_xaxes(title_text="Time (s)", row=2, col=1)
    fig.update_xaxes(title_text="Time (s)", row=2, col=2)
    fig.update_layout(
        height=650,
        title=title or "Pure-Ar 0D global-model transient",
        template="plotly_white",
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="right", x=1.0),
        margin=dict(l=70, r=30, t=80, b=55),
    )
    return fig


def scan_figure(scan: pd.DataFrame, parameter: str, *, title: str | None = None) -> go.Figure:
    """Steady electron density and temperature versus one scanned parameter."""
    if scan is None or len(scan) == 0:
        return go.Figure()
    label = SCAN_AXIS_LABELS.get(parameter, parameter)
    frame = scan[scan["success"] == True].copy() if "success" in scan.columns else scan.copy()  # noqa: E712
    frame = frame.sort_values("value")
    fig = make_subplots(
        rows=2,
        cols=1,
        shared_xaxes=True,
        vertical_spacing=0.12,
        subplot_titles=("Electron temperature T_e (eV)", "Electron density n_e (m^-3)"),
    )
    if len(frame):
        fig.add_trace(
            go.Scatter(
                x=frame["value"],
                y=frame["electron_temperature_eV"],
                mode="lines+markers",
                name="T_e",
                line=dict(color="#d35400", width=2.4),
                marker=dict(size=6),
            ),
            row=1,
            col=1,
        )
        fig.add_trace(
            go.Scatter(
                x=frame["value"],
                y=frame["electron_density_m3"],
                mode="lines+markers",
                name="n_e",
                line=dict(color="#1f77b4", width=2.4),
                marker=dict(size=6),
            ),
            row=2,
            col=1,
        )
    n_failed = int(len(scan) - len(frame))
    fig.update_xaxes(title_text=label, row=2, col=1)
    fig.update_layout(
        height=560,
        title=title or f"Steady scan versus {parameter}" + (f" ({n_failed} failed point(s))" if n_failed else ""),
        template="plotly_white",
        showlegend=False,
        margin=dict(l=80, r=30, t=80, b=55),
    )
    return fig
