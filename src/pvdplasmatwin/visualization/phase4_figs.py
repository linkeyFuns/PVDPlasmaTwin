"""Matplotlib report figures for Phase 4 Berg reactive-sputtering validation."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_n2_hysteresis(branch, roots_at_flow, flow_sccm: float, path: Path) -> Path:
    p = np.asarray(branch.p_Pa, dtype=float)
    q = np.asarray(branch.q_sccm, dtype=float)
    stable = np.asarray(branch.stable, dtype=bool)
    fig, ax = plt.subplots(figsize=(8.8, 5.2))
    ax.plot(q[stable], p[stable], ".", markersize=3, color="#1f77b4", label="stable steady branch")
    ax.plot(q[~stable], p[~stable], ".", markersize=3, color="#d62728", label="unstable branch")
    for fold_name, fold in branch.folds.items():
        ax.plot([fold["q_sccm"]], [fold["p_Pa"]], marker="D", color="black", markersize=6)
        ax.annotate(
            f"{fold_name}: Q={fold['q_sccm']:.3f} sccm",
            (fold["q_sccm"], fold["p_Pa"]),
            textcoords="offset points",
            xytext=(8, 8 if fold_name.startswith("upper") else -14),
            fontsize=7,
        )
    for root in roots_at_flow:
        ax.plot([flow_sccm], [root.p_Pa], marker="o", markersize=6, markerfacecolor="none", color="#2ca02c")
    ax.axvline(flow_sccm, color="0.5", linestyle="--", linewidth=0.9)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("N2 reactive-gas flow Q (sccm)")
    ax.set_ylabel("Reactive-gas partial pressure p (Pa)")
    ax.set_title(
        f"Synthetic Ar-N2-Al (AlN) Berg hysteresis branch (Q_window={branch.metrics['hysteresis_width_sccm']:.3f} sccm)"
    )
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_coupling_convergence(iterations: pd.DataFrame, path: Path) -> Path:
    it = iterations["iteration"].to_numpy(dtype=float)
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.4))
    ax = axes[0]
    ax.plot(it, iterations["metal_yield_factor_used"], marker="o", label="metal yield factor used")
    ax.plot(it, iterations["metal_yield_factor_feedback"], marker="x", linestyle="--", label="metal yield factor feedback")
    ax.plot(it, iterations["see_yield_factor_used"], marker="s", label="SEE factor used")
    ax.plot(it, iterations["see_yield_factor_feedback"], marker="+", linestyle="--", label="SEE factor feedback")
    ax.set_xlabel("Coupling iteration")
    ax.set_ylabel("Surface feedback multiplier")
    ax.set_title("Surface -> discharge feedback convergence")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7)
    ax = axes[1]
    ax.plot(it, iterations["theta_target"], marker="o", color="#1f77b4", label="theta_target")
    ax.plot(it, iterations["theta_collector"], marker="s", color="#2ca02c", label="theta_collector")
    ax.set_xlabel("Coupling iteration")
    ax.set_ylabel("Compound coverage")
    ax.set_title("Surface coverage convergence")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7)
    ax2 = ax.twinx()
    ax2.semilogy(it, np.maximum(iterations["feedback_change"].to_numpy(dtype=float), 1e-16), marker="^", color="#d62728", label="feedback change")
    ax2.set_ylabel("Feedback change (log scale)", color="#d62728")
    ax2.tick_params(axis="y", labelcolor="#d62728")
    fig.suptitle("Phase 4 two-way PlasmaState <-> Berg coupling (synthetic Ar-N2-Al)", fontsize=11)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_boundary_inputs(boundary, path: Path) -> Path:
    t_ms = boundary.time_s * 1.0e3
    fig, axes = plt.subplots(3, 1, figsize=(9.5, 8.0), sharex=True)
    axes[0].semilogy(t_ms, np.maximum(boundary.ion_flux_m2_s, 1.0), color="#1f77b4", label="target ion flux")
    axes[0].axhline(boundary.effective_ion_flux_m2_s, color="#d62728", linestyle="--", label="flux-weighted time average")
    axes[0].set_ylabel("Ion flux (m^-2 s^-1)")
    axes[0].set_title("PlasmaState boundary inputs extracted from a periodic HiPIMS state (synthetic)")
    axes[0].legend(fontsize=7)
    axes[0].grid(True, which="both", alpha=0.3)
    axes[1].plot(t_ms, boundary.ion_impact_energy_eV, color="#2ca02c", label="ion impact energy")
    axes[1].axhline(boundary.effective_ion_impact_energy_eV, color="#d62728", linestyle="--", label="flux-weighted effective energy")
    axes[1].set_ylabel("Ion impact energy (eV)")
    axes[1].legend(fontsize=7)
    axes[1].grid(True, alpha=0.3)
    axes[2].plot(t_ms, boundary.rarefaction_factor, color="#ff7f0e", label="rarefaction factor n_Ar(IR)/n_Ar(bulk)")
    axes[2].axhline(boundary.effective_rarefaction_factor, color="#d62728", linestyle="--", label="flux-weighted effective factor")
    axes[2].set_ylabel("Rarefaction factor")
    axes[2].set_xlabel("Time within period (ms)")
    axes[2].set_ylim(0.0, 1.05)
    axes[2].legend(fontsize=7)
    axes[2].grid(True, alpha=0.3)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path
