"""Matplotlib report figures for Phase 5 Mode C assimilation, UQ and surrogate evidence."""

from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_fusion_identifiability(fusion_details: dict, fusion_table: pd.DataFrame, path: Path) -> Path:
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    ax = axes[0]
    full = fusion_details["full_fusion"]
    S = np.asarray(full["relative_sensitivity_matrix"], dtype=float)
    obs = [c.replace("_A", "").replace("_au", "").replace("_m3", "") for c in full["channels"]]
    params = ["eta_abs", "wall_scale", "yield_scale"]
    image = ax.imshow(S, cmap="coolwarm", aspect="auto", vmin=-1.5, vmax=1.5)
    ax.set_xticks(np.arange(len(params)))
    ax.set_xticklabels(params, rotation=20, ha="right")
    ax.set_yticks(np.arange(len(obs)))
    ax.set_yticklabels(obs)
    for i in range(S.shape[0]):
        for j in range(S.shape[1]):
            ax.text(j, i, f"{S[i, j]:.2f}", ha="center", va="center", fontsize=8)
    fig.colorbar(image, ax=ax, label="Relative sensitivity d ln y / d ln theta")
    ax.set_title("Full fusion sensitivity matrix (rank 3)")

    ax = axes[1]
    labels = fusion_table["subset"].to_list()
    singular = fusion_table["singular_values"].to_list()
    max_len = max(len(v) for v in singular)
    width = 0.25
    x = np.arange(max_len)
    for k, (label, vals) in enumerate(zip(labels, singular)):
        padded = list(vals) + [np.nan] * (max_len - len(vals))
        ax.bar(x + (k - (len(labels) - 1) / 2) * width, padded, width=width, label=label)
    ax.set_xticks(x)
    ax.set_xticklabels([f"sv{i + 1}" for i in range(max_len)])
    ax.set_ylabel("Weighted sensitivity singular value")
    ax.set_title("Observable fusion singular values")
    ax.grid(True, axis="y", alpha=0.3)
    ax.legend(fontsize=7)
    for idx, row in fusion_table.iterrows():
        ax.text(
            0.02,
            0.02 + 0.08 * idx,
            f"{row['subset']}: rank {int(row['rank'])}/{int(row['n_parameters'])}, cond={row['condition_number']:.2f}"
            if np.isfinite(float(row["condition_number"]))
            else f"{row['subset']}: rank {int(row['rank'])}/{int(row['n_parameters'])}, cond=inf",
            transform=ax.transAxes,
            fontsize=7,
        )
    fig.suptitle("Phase 5 progressive electrical + OES + metal-absorption fusion (synthetic)", fontsize=11)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_profile_likelihood(profiles: dict, intervals: dict, truth_eta: float, path: Path) -> Path:
    fig, ax = plt.subplots(figsize=(8.8, 4.8))
    colors = {
        "electrical_only": "#1f77b4",
        "electrical_plus_oes": "#ff7f0e",
        "full_fusion": "#d62728",
    }
    labels = {
        "electrical_only": "electrical only (rank 1/3, flat/unbounded)",
        "electrical_plus_oes": "electrical + OES (rank 2/3)",
        "full_fusion": "electrical + OES + metal absorption (rank 3/3)",
    }
    for key, frame in profiles.items():
        ax.plot(
            frame["value"],
            frame["delta_cost"],
            marker="o",
            markersize=3,
            color=colors.get(key, None),
            label=labels.get(key, key),
        )
    ax.axhline(3.841458820694124, color="k", linestyle="--", linewidth=1.0, label="95% profile threshold (3.84)")
    ax.axvline(truth_eta, color="0.5", linestyle=":", linewidth=1.0, label=f"synthetic truth eta_abs={truth_eta}")
    interval = intervals.get("full_fusion", {})
    if "lower" in interval:
        ax.axvspan(interval["lower"], interval["upper"], color="#d62728", alpha=0.08, label="full fusion 95% profile CI")
    ax.set_xlabel("Power coupling efficiency eta_abs")
    ax.set_ylabel("Profile delta chi-squared")
    ax.set_title("Mode C profile likelihood: single electrical observable is flat, fusion bounds eta_abs")
    ax.set_ylim(bottom=-0.05)
    ax.grid(True, alpha=0.3)
    ax.legend(fontsize=7)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path


def plot_surrogate_and_uq(
    surrogate_error_summary: pd.DataFrame,
    speed_report,
    uq_outputs: pd.DataFrame,
    heldout_frame: pd.DataFrame,
    path: Path,
) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))
    ax = axes[0, 0]
    y = np.arange(len(surrogate_error_summary))
    ax.barh(y - 0.18, surrogate_error_summary["max_relative_error"] * 100.0, height=0.36, label="max", color="#1f77b4")
    ax.barh(y + 0.18, surrogate_error_summary["mean_relative_error"] * 100.0, height=0.36, label="mean", color="#ff7f0e")
    ax.set_yticks(y)
    ax.set_yticklabels(surrogate_error_summary["output"], fontsize=7)
    ax.set_xlabel("Relative error vs physics (%)")
    ax.set_title("Chebyshev surrogate accuracy on held-out interior points")
    ax.legend(fontsize=7)
    ax.grid(True, axis="x", alpha=0.3)

    ax = axes[0, 1]
    ax.bar(["physics forward", "surrogate forward"], [speed_report.physics_per_eval_s * 1e3, speed_report.surrogate_per_eval_s * 1e3], color=["#d62728", "#2ca02c"])
    ax.set_yscale("log")
    ax.set_ylabel("Time per evaluation (ms)")
    ax.set_title(f"Forward evaluation speedup = {speed_report.speedup:.0f}x")
    ax.grid(True, axis="y", which="both", alpha=0.3)
    ax.text(
        0.02,
        0.92,
        f"physics: {speed_report.physics_per_eval_s * 1e3:.2f} ms\nsurrogate: {speed_report.surrogate_per_eval_s * 1e6:.1f} us",
        transform=ax.transAxes,
        fontsize=8,
    )

    ax = axes[1, 0]
    x = np.arange(len(uq_outputs))
    labels = [o.replace("_", " ").replace(" m3", "").replace("current A", "current") for o in uq_outputs["output"]]
    ax.bar(x - 0.18, uq_outputs["relative_sigma_linear"] * 100.0, width=0.36, label="linear propagation", color="#1f77b4")
    ax.bar(x + 0.18, uq_outputs["relative_sigma_mc_surrogate"] * 100.0, width=0.36, label="Monte Carlo (surrogate)", color="#2ca02c")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=30, ha="right", fontsize=7)
    ax.set_ylabel("Relative 1-sigma uncertainty (%)")
    ax.set_title("Output UQ: linear vs Monte Carlo")
    ax.legend(fontsize=7)
    ax.grid(True, axis="y", alpha=0.3)

    ax = axes[1, 1]
    if not heldout_frame.empty:
        for i, (cond, group) in enumerate(heldout_frame.groupby("condition_id", sort=False)):
            ax.scatter(group["time_s"] if "time_s" in group.columns else np.full(len(group), i), group["standardized_residual"], label=cond, s=30)
        ax.set_xticks(np.arange(heldout_frame["condition_id"].nunique()))
        ax.set_xticklabels(list(heldout_frame["condition_id"].drop_duplicates()), rotation=30, ha="right", fontsize=7)
    ax.axhline(0.0, color="k", linewidth=0.8)
    ax.axhline(1.0, color="0.5", linestyle="--", linewidth=0.8)
    ax.axhline(-1.0, color="0.5", linestyle="--", linewidth=0.8)
    ax.set_ylabel("Standardized residual")
    ax.set_title("Held-out operating conditions validation")
    ax.grid(True, axis="y", alpha=0.3)

    fig.suptitle("Phase 5 surrogate error/speed, UQ consistency and held-out validation (synthetic)", fontsize=11)
    fig.tight_layout()
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path
