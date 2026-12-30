"""Matplotlib report figures for Phase 2 Ar-metal DCMS validation."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_metal_voltage_scan(al_scan: pd.DataFrame, cu_scan: pd.DataFrame, path: Path) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.0))
    for frame, label, color in ((al_scan, "Al", "#1f77b4"), (cu_scan, "Cu", "#d62728")):
        v = np.abs(frame["voltage_V"].to_numpy(dtype=float))
        axes[0, 0].plot(v, frame["electron_temperature_eV"], marker="o", label=label, color=color)
        axes[0, 1].semilogy(v, frame["electron_density_m3"], marker="o", label=label, color=color)
        axes[1, 0].plot(v, frame["metal_ion_fraction"], marker="o", label=label, color=color)
        axes[1, 1].plot(v, frame["sputter_yield"], marker="o", label=f"{label} sputter yield", color=color)
    axes[0, 0].set_xlabel("|Target voltage| (V)")
    axes[0, 0].set_ylabel("Electron temperature Te (eV)")
    axes[0, 0].set_title("Electron temperature (Mode B, fixed DC current)")
    axes[0, 1].set_xlabel("|Target voltage| (V)")
    axes[0, 1].set_ylabel("Electron density ne (m^-3)")
    axes[0, 1].set_title("Electron density")
    axes[1, 0].set_xlabel("|Target voltage| (V)")
    axes[1, 0].set_ylabel("Metal ion fraction n_M+ / n_e")
    axes[1, 0].set_title("Metal ion fraction")
    axes[1, 1].set_xlabel("|Target voltage| (V)")
    axes[1, 1].set_ylabel("Effective sputter yield (atoms/ion)")
    axes[1, 1].set_title("Synthetic sputter-yield closure")
    for ax in axes.ravel():
        ax.grid(True, alpha=0.3)
        ax.legend(fontsize=8)
    fig.suptitle("Phase 2 synthetic Ar-Al/Cu DCMS voltage scans (not real-material validation)", fontsize=11)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_metal_transient_closure(transient, steady, path: Path) -> Path:
    time = transient.time_s
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.4))
    floor = 1.0e-18
    for values, label, color in (
        (transient.electron_particle_closure_relative, "electron particle", "#1f77b4"),
        (transient.argon_nuclei_closure_relative, "Ar nuclei", "#2ca02c"),
        (transient.metal_nuclei_closure_relative, "metal nuclei", "#ff7f0e"),
        (transient.energy_closure_relative, "electron energy", "#d62728"),
    ):
        axes[0].semilogy(time, np.maximum(np.abs(values), floor), marker="o", markersize=3, label=label, color=color)
    axes[0].set_xlabel("Time (s)")
    axes[0].set_ylabel("Relative cumulative closure error")
    axes[0].set_title("Transient closure diagnostics")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(fontsize=8)

    te_ss = float(steady.electron_temperature_eV)
    ne_ss = float(steady.electron_density_m3)
    nm_ss = float(steady.state[2])
    nmi_ss = float(steady.state[3])
    for values, label, color in (
        (np.abs(transient.electron_temperature_eV - te_ss) / te_ss, "Te", "#1f77b4"),
        (np.abs(transient.electron_density_m3 - ne_ss) / ne_ss, "ne", "#2ca02c"),
        (np.abs(transient.states[:, 2] - nm_ss) / nm_ss, "n_M", "#ff7f0e"),
        (np.abs(transient.states[:, 3] - nmi_ss) / nmi_ss, "n_M+", "#d62728"),
    ):
        axes[1].semilogy(time, np.maximum(values, floor), marker="o", markersize=3, label=label, color=color)
    axes[1].set_xlabel("Time (s)")
    axes[1].set_ylabel("Relative deviation from steady state")
    axes[1].set_title("Relaxation to steady state")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(fontsize=8)
    fig.suptitle("Phase 2 Ar-Al transient relaxation and closure (synthetic benchmark)", fontsize=11)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_metal_uq_sensitivity(sensitivity: pd.DataFrame, path: Path) -> Path:
    data = sensitivity.to_numpy(dtype=float)
    fig, ax = plt.subplots(figsize=(10.0, 4.8))
    limit = float(np.nanmax(np.abs(data))) if data.size else 1.0
    image = ax.imshow(data, cmap="coolwarm", aspect="auto", vmin=-limit, vmax=limit)
    ax.set_xticks(np.arange(sensitivity.shape[1]))
    ax.set_xticklabels(sensitivity.columns, rotation=30, ha="right", fontsize=8)
    ax.set_yticks(np.arange(sensitivity.shape[0]))
    ax.set_yticklabels(sensitivity.index, fontsize=8)
    for i in range(data.shape[0]):
        for j in range(data.shape[1]):
            ax.text(j, i, f"{data[i, j]:.2f}", ha="center", va="center", fontsize=7)
    fig.colorbar(image, ax=ax, label="Dimensionless elasticity (x_j / y_i) dy_i/dx_j")
    ax.set_title("Phase 2 Mode B local sensitivity at the synthetic truth point")
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_identifiability_profiles(
    profile_electrical: pd.DataFrame,
    profile_electrical_plus_te: pd.DataFrame,
    path: Path,
    *,
    truth_eta: float = 0.70,
    degenerate_etas: tuple[float, ...] = (0.40, 0.90),
) -> Path:
    fig, ax = plt.subplots(figsize=(8.8, 5.0))
    ax.plot(
        profile_electrical["value"],
        profile_electrical["delta_cost"],
        marker="o",
        color="#1f77b4",
        label="electrical-only (1 observable, rank 1: flat profile)",
    )
    ax.plot(
        profile_electrical_plus_te["value"],
        profile_electrical_plus_te["delta_cost"],
        marker="s",
        color="#d62728",
        label="electrical + Te (2 observables, rank 2)",
    )
    ax.axhline(1.0, color="k", linestyle="--", linewidth=1.0, label="delta cost = 1 (1-sigma threshold)")
    ax.axvline(truth_eta, color="0.5", linestyle=":", linewidth=1.0, label=f"truth eta_abs = {truth_eta:g}")
    for eta in degenerate_etas:
        ax.axvline(eta, color="#1f77b4", linestyle=":", alpha=0.5, linewidth=0.8)
    ax.set_xlabel("Power coupling efficiency eta_abs")
    ax.set_ylabel("Profile delta cost (whitened residuals)")
    ax.set_title("Single electrical operating point: structural non-identifiability and Te breaking it")
    ax.set_ylim(-0.05, max(1.25, float(profile_electrical_plus_te["delta_cost"].max()) + 0.15))
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=8, loc="upper center")
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path
