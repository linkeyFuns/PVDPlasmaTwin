"""Matplotlib report figures for Phase 3 HiPIMS IRM validation."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_hipims_period_baseline(solution, path: Path) -> Path:
    diag = solution.diagnostics
    t_ms = solution.time_s * 1.0e3
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))

    ax = axes[0, 0]
    ax.plot(t_ms, diag["voltage_V"], color="#1f77b4", label="Target voltage V(t) [V]")
    ax.set_xlabel("Time within period (ms)")
    ax.set_ylabel("Voltage (V)", color="#1f77b4")
    ax.tick_params(axis="y", labelcolor="#1f77b4")
    ax2 = ax.twinx()
    ax2.plot(t_ms, diag["current_A"], color="#d62728", label="Target current I(t) [A]")
    ax2.set_ylabel("Current (A)", color="#d62728")
    ax2.tick_params(axis="y", labelcolor="#d62728")
    ax.set_title("Periodic pulse waveform")
    ax.grid(True, alpha=0.3)
    lines = ax.get_lines() + ax2.get_lines()
    ax.legend(lines, [line.get_label() for line in lines], fontsize=7, loc="upper right")

    ax = axes[0, 1]
    ax.plot(t_ms, diag["Te_ir_eV"], color="#1f77b4", label="IR Te")
    ax.plot(t_ms, diag["Te_bulk_eV"], color="#d62728", label="bulk Te")
    ax.axhline(1.0, color="0.5", linestyle=":", linewidth=1.0, label="synthetic validity marker 1 eV")
    ax.axhline(5.0, color="0.5", linestyle="--", linewidth=1.0, label="synthetic validity marker 5 eV")
    ax.set_xlabel("Time within period (ms)")
    ax.set_ylabel("Electron temperature Te (eV)")
    ax.set_title("Zone electron temperatures")
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7)

    ax = axes[1, 0]
    ax.semilogy(t_ms, diag["n_e_ir"], color="#1f77b4", label="IR ne")
    ax.semilogy(t_ms, diag["n_e_bulk"], color="#d62728", label="bulk ne")
    ax.set_xlabel("Time within period (ms)")
    ax.set_ylabel("Electron density ne (m^-3)")
    ax.set_title("Zone electron densities")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=8)

    ax = axes[1, 1]
    ax.plot(t_ms, diag["metal_ion_fraction_ir"], color="#1f77b4", label="IR metal ion fraction")
    ax.plot(t_ms, diag["metal_ion_fraction_bulk"], color="#2ca02c", label="bulk metal ion fraction")
    ax.plot(t_ms, diag["ir_argon_depletion_fraction"], color="#ff7f0e", label="IR Ar depletion")
    ax.set_xlabel("Time within period (ms)")
    ax.set_ylabel("Fraction")
    ax.set_title("Metal ionization and gas rarefaction")
    ax.set_ylim(-0.02, 1.02)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7)

    fig.suptitle("Phase 3 synthetic two-zone HiPIMS IRM periodic solution", fontsize=11)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_phase3_convergence_and_energy(solution, path: Path) -> Path:
    periods = solution.period_summaries
    summary = solution.summary
    metrics = solution.period_metrics
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.5))

    ax = axes[0]
    x = periods["period_index"].to_numpy(dtype=float)
    ax.semilogy(x, periods["max_log_state_change"], marker="o", markersize=3, label="max log state change", color="#1f77b4")
    ax.semilogy(x, periods["max_closure_relative"], marker="s", markersize=3, label="max closure residual", color="#2ca02c")
    ax.semilogy(x, periods["pulse_energy_imbalance_relative"], marker="^", markersize=3, label="pulse energy imbalance", color="#d62728")
    ax.axhline(solution.periodic_tolerance, color="#1f77b4", linestyle="--", linewidth=1.0, label="periodic tolerance")
    ax.axhline(solution.closure_tolerance, color="0.4", linestyle=":", linewidth=1.0, label="closure tolerance")
    ax.set_xlabel("Period index")
    ax.set_ylabel("Relative metric")
    ax.set_title(f"Periodic convergence ({solution.n_periods} periods)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend(fontsize=7)

    ax = axes[1]
    ion_target = summary["ion_target_energy_per_pulse_J"]
    see_sheath = summary["see_sheath_energy_per_pulse_J"]
    plasma_pot = summary["plasma_potential_energy_per_pulse_J"]
    see_heat = summary["see_heating_energy_per_pulse_J"]
    other_heat = summary["absorbed_heating_energy_per_pulse_J"] - see_heat
    ax.bar(["Electrical input"], [ion_target], color="#1f77b4", label="Ion target sheath")
    ax.bar(["Electrical input"], [see_sheath], bottom=[ion_target], color="#ff7f0e", label="SEE sheath")
    ax.bar(["Electrical input"], [plasma_pot], bottom=[ion_target + see_sheath], color="0.7", label="Plasma potential")
    ax.bar(["Plasma absorbed"], [see_heat], color="#ff7f0e", label="SEE heating")
    ax.bar(["Plasma absorbed"], [other_heat], bottom=[see_heat], color="#2ca02c", label="Other heating")
    ax.set_ylabel("Energy per pulse (J)")
    ax.set_title(
        "Energy partition per pulse\n"
        f"E_elec={summary['electrical_energy_per_pulse_J']:.4f} J, "
        f"E_abs={summary['absorbed_heating_energy_per_pulse_J']:.4f} J"
    )
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(fontsize=7, loc="upper right")
    ax.text(
        0.02,
        0.02,
        "closure residual="
        f"{metrics['pulse_energy_closure_relative']:.2e}; "
        "imbalance="
        f"{metrics['pulse_energy_imbalance_relative']:.2e}",
        transform=ax.transAxes,
        fontsize=7,
    )

    fig.suptitle("Phase 3 periodic convergence and pulse energy accounting (synthetic)", fontsize=11)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_phase3_trends(trends: pd.DataFrame, path: Path, *, dcms_metal_fraction: float | None = None) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(10.5, 8.0))
    labels = trends["case"].astype(str).to_list()
    x = np.arange(len(labels))

    ax = axes[0, 0]
    ax.bar(x, trends["peak_ne_ir_m3"], color="#1f77b4")
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Peak IR ne (m^-3)")
    ax.set_title("Peak IR electron density")
    ax.grid(True, axis="y", which="both", alpha=0.3)

    ax = axes[0, 1]
    ax.bar(x, trends["max_ir_argon_depletion_fraction"], color="#ff7f0e")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Max IR Ar depletion fraction")
    ax.set_title("Gas rarefaction (IR Ar depletion)")
    ax.set_ylim(0.0, 1.0)
    ax.grid(True, axis="y", alpha=0.3)

    ax = axes[1, 0]
    ax.bar(x, trends["peak_metal_ion_fraction_ir"], color="#2ca02c")
    if dcms_metal_fraction is not None:
        ax.axhline(dcms_metal_fraction, color="0.4", linestyle="--", linewidth=1.0, label=f"Phase 2 DCMS Al reference {dcms_metal_fraction:.3f}")
        ax.legend(fontsize=7)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Peak IR metal ion fraction")
    ax.set_title("Metal ion fraction in IR")
    ax.grid(True, axis="y", alpha=0.3)

    ax = axes[1, 1]
    width = 0.36
    ax.bar(x - width / 2, trends["absorbed_heating_energy_per_pulse_J"], width=width, color="#9467bd", label="Plasma absorbed")
    ax.bar(x + width / 2, trends["see_heating_energy_per_pulse_J"], width=width, color="#ff7f0e", label="SEE heating")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("Energy per pulse (J)")
    ax.set_title("Absorbed and SEE heating energy per pulse")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(fontsize=7)

    fig.suptitle("Phase 3 synthetic HiPIMS benchmark trends (not real-device validation)", fontsize=11)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path
