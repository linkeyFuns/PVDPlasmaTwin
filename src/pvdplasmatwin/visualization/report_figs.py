"""Static Matplotlib figures for the Phase 1 validation report (W5)."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "legend.fontsize": 8,
    }
)


def _save(fig, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.tight_layout()
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)
    return path


def plot_steady_scans(power_scan: pd.DataFrame, pressure_scan: pd.DataFrame, path: str | Path) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 6.8))
    p = power_scan[power_scan["success"] == True].sort_values("value")  # noqa: E712
    g = pressure_scan[pressure_scan["success"] == True].sort_values("value")  # noqa: E712
    axes[0, 0].plot(p["value"], p["electron_temperature_eV"], "o-", color="#d35400", lw=2.0)
    axes[0, 0].set_xlabel("Absorbed power $P_{abs}$ (W)")
    axes[0, 0].set_ylabel("$T_e$ (eV)")
    axes[0, 0].set_title("(a) $T_e$ vs power (reduced synthetic benchmark)")
    axes[0, 1].plot(p["value"], p["electron_density_m3"], "o-", color="#1f77b4", lw=2.0)
    axes[0, 1].set_xlabel("Absorbed power $P_{abs}$ (W)")
    axes[0, 1].set_ylabel("$n_e$ (m$^{-3}$)")
    axes[0, 1].set_title("(b) $n_e$ vs power")
    axes[1, 0].plot(g["value"], g["electron_temperature_eV"], "s-", color="#d35400", lw=2.0)
    axes[1, 0].set_xlabel("Gas pressure $p$ (Pa)")
    axes[1, 0].set_ylabel("$T_e$ (eV)")
    axes[1, 0].set_title("(c) $T_e$ vs pressure")
    axes[1, 1].plot(g["value"], g["electron_density_m3"], "s-", color="#1f77b4", lw=2.0)
    axes[1, 1].set_xlabel("Gas pressure $p$ (Pa)")
    axes[1, 1].set_ylabel("$n_e$ (m$^{-3}$)")
    axes[1, 1].set_title("(d) $n_e$ vs pressure")
    fig.suptitle("Pure-Ar 0D global model: steady-state scans (synthetic rate benchmark)", y=1.01)
    return _save(fig, path)


def plot_transient_step(
    transient,
    steady_high,
    low_state: np.ndarray,
    path: str | Path,
    *,
    title: str = "Power-step transient: 100 W steady -> 400 W model (synthetic benchmark)",
) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(10.8, 6.8))
    t = transient.time_s
    axes[0, 0].plot(t, transient.states[:, 0], "-", color="#1f77b4", lw=2.2, label="$n_e(t)$")
    axes[0, 0].axhline(low_state[0], color="#7f8c8d", ls=":", lw=1.2, label="initial 100 W steady")
    axes[0, 0].axhline(steady_high.state[0], color="#c0392b", ls="--", lw=1.2, label="target 400 W steady")
    axes[0, 0].set_xlabel("Time (s)")
    axes[0, 0].set_ylabel("$n_e$ (m$^{-3}$)")
    axes[0, 0].set_title("(a) Electron density")
    axes[0, 0].legend(loc="best")

    axes[0, 1].plot(t, transient.electron_temperature_eV, "-", color="#d35400", lw=2.2)
    axes[0, 1].set_xlabel("Time (s)")
    axes[0, 1].set_ylabel("$T_e$ (eV)")
    axes[0, 1].set_title("(b) Electron temperature")

    if transient.particle_closure_relative is not None:
        axes[1, 0].semilogy(t, np.maximum(transient.particle_closure_relative, 1e-30), "-", color="#2e86c1", lw=2.0, label="particle")
        axes[1, 0].semilogy(t, np.maximum(transient.energy_closure_relative, 1e-30), "--", color="#c0392b", lw=2.0, label="energy")
        axes[1, 0].set_xlabel("Time (s)")
        axes[1, 0].set_ylabel("Relative closure error")
        axes[1, 0].set_title("(c) Cumulative particle/energy closure")
        axes[1, 0].legend(loc="best")
        axes[1, 1].plot(t, transient.cumulative_energy_in_J_m3, "-", color="#16a085", lw=2.0, label="energy input")
        axes[1, 1].plot(t, transient.cumulative_energy_loss_J_m3, "--", color="#7d3c98", lw=2.0, label="energy loss")
        axes[1, 1].set_xlabel("Time (s)")
        axes[1, 1].set_ylabel("Cumulative energy density (J/m$^3$)")
        axes[1, 1].set_title("(d) Cumulative energy budget")
        axes[1, 1].legend(loc="best")
    fig.suptitle(title, y=1.01)
    return _save(fig, path)


def plot_solver_sensitivity(sensitivity: pd.DataFrame, path: str | Path) -> Path:
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    df = sensitivity.copy()
    x = np.arange(len(df))
    width = 0.36
    axes[0].bar(x - width / 2, df["max_rel_ne_error"].to_numpy(float), width, label="$n_e$", color="#1f77b4")
    axes[0].bar(x + width / 2, df["max_rel_Te_error"].to_numpy(float), width, label="$T_e$", color="#d35400")
    axes[0].set_yscale("log")
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(df["variant"].tolist(), rotation=18, ha="right", fontsize=7.5)
    axes[0].set_ylabel("Max relative error vs tight reference")
    axes[0].set_title("(a) State error vs LSODA rtol=1e-10 reference")
    axes[0].legend(loc="best")

    axes[1].bar(x - width / 2, np.maximum(df["max_particle_closure"].to_numpy(float), 1e-30), width, label="particle", color="#2e86c1")
    axes[1].bar(x + width / 2, np.maximum(df["max_energy_closure"].to_numpy(float), 1e-30), width, label="energy", color="#c0392b")
    axes[1].set_yscale("log")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(df["variant"].tolist(), rotation=18, ha="right", fontsize=7.5)
    axes[1].set_ylabel("Max relative closure error")
    axes[1].set_title("(b) Cumulative conservation closure")
    axes[1].legend(loc="best")
    fig.suptitle("Solver tolerance / max-step sensitivity (power-step transient, t in [0, 0.5] s)", y=1.02)
    return _save(fig, path)


def plot_rate_validation(rate_curves: pd.DataFrame, analytic: pd.DataFrame, path: str | Path) -> Path:
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    for process_id, group in rate_curves.groupby("process_id"):
        axes[0].semilogy(group["electron_temperature_eV"], group["rate_coefficient_m3_s"], "-", lw=2.0, label=process_id)
    axes[0].set_xlabel("$T_e$ (eV)")
    axes[0].set_ylabel("Maxwellian rate coefficient (m$^3$/s)")
    axes[0].set_title("(a) Built-in synthetic Ar rate benchmark (not real data)")
    axes[0].legend(loc="best", fontsize=7.5)

    axes[1].bar(analytic["electron_temperature_eV"].astype(str), np.abs(analytic["relative_error"]), color="#7d3c98")
    axes[1].set_xlabel("$T_e$ (eV)")
    axes[1].set_ylabel("|relative error| vs closed form")
    axes[1].set_title("(b) Constant-step cross-section analytic check (n=2000)")
    axes[1].ticklabel_format(axis="y", style="sci", scilimits=(0, 0))
    fig.suptitle("Maxwell EEDF rate integration validation", y=1.02)
    return _save(fig, path)
