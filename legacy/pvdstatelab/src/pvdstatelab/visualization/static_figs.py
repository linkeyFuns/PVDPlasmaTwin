"""Static Matplotlib figures for the validation report and docs."""

from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pvdstatelab.inference.identifiability import ProfileResult
from pvdstatelab.inference.least_squares import FitResult
from pvdstatelab.physics.berg import theta_target_steady_at_pressure
from pvdstatelab.physics.parameters import PARAMETER_METADATA
from pvdstatelab.solver.dynamic import SimulationResult
from pvdstatelab.solver.steady import SteadyBranch

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "axes.titlesize": 10,
        "axes.labelsize": 9,
        "legend.fontsize": 8,
        "figure.dpi": 110,
    }
)

C_STABLE = "#1f4e79"
C_UNSTABLE = "#c0392b"
C_FORWARD = "#0b8f6a"
C_REVERSE = "#7d3c98"
C_FOLD = "#7f8c8d"
C_ACCENT = "#d68910"

FIELD_LABELS_EN = {
    "pumping_speed_m3_s": "Pumping speed $S_p$",
    "target_area_m2": "Target area $A_t$",
    "collector_area_m2": "Collector area $A_s$",
    "ion_current_density_A_m2": "Ion current density $J_i$",
    "alpha_target": "Target sticking coeff. $\\alpha_t$",
    "alpha_collector": "Collector sticking coeff. $\\alpha_s$",
}
FIELD_UNITS_EN = {
    "pumping_speed_m3_s": "L/s",
    "target_area_m2": "cm$^2$",
    "collector_area_m2": "cm$^2$",
    "ion_current_density_A_m2": "mA/cm$^2$",
    "alpha_target": "1",
    "alpha_collector": "1",
}
CHANNEL_KEY_LABELS_EN = {
    "single_p": "p only",
    "single_flux": "rel. flux only",
    "multi_p_flux": "p + rel. flux",
    "multi_all": "p + rel. flux + OES",
}


def _save(fig: plt.Figure, path: str | Path) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)
    return path


def plot_hysteresis_report(
    branch: SteadyBranch,
    scan: Mapping[str, Any],
    analysis: Mapping[str, Any],
    path: str | Path,
) -> Path:
    fig, axes = plt.subplots(3, 1, figsize=(8.2, 9.0), sharex=True)
    q = branch.q_sccm
    upper = branch.metrics.get("q_flow_upper_fold_sccm")
    q_high_scan = float(scan.get("q_high_sccm", 0.0)) if scan else 0.0
    x_candidates = [q_high_scan * 1.08]
    if upper is not None:
        x_candidates.append(float(upper) * 1.25)
    xmax = min(float(np.max(q)), max(x_candidates))
    mask = (q >= 0.0) & (q <= xmax)
    panels = [
        ("p_Pa", branch.p_Pa, "Reactive-gas pressure p (Pa)", True),
        ("theta_target", branch.theta_target, "Target coverage $\\theta_t$", False),
        (
            "relative_deposition_flux",
            branch.relative_deposition_flux,
            "Relative deposition flux $\\Phi_{rel}$",
            False,
        ),
    ]
    for ax, (key, y, ylabel, logy) in zip(axes, panels):
        ax.plot(q[mask & branch.stable], y[mask & branch.stable], color=C_STABLE, lw=2.4, label="Steady branch (stable)")
        ax.plot(
            q[mask & ~branch.stable],
            y[mask & ~branch.stable],
            color=C_UNSTABLE,
            lw=2.0,
            ls="--",
            label="Steady branch (unstable)",
        )
        fwd = scan["forward"]
        rev = scan["reverse"]
        if key == "p_Pa":
            y_f, y_r = fwd.p_Pa, rev.p_Pa
        elif key == "theta_target":
            y_f, y_r = fwd.theta_target, rev.theta_target
        else:
            y_f = fwd.derived["relative_deposition_flux"]
            y_r = rev.derived["relative_deposition_flux"]
        ax.plot(fwd.q_sccm, y_f, color=C_FORWARD, lw=2.0, label="Forward scan (dynamic)")
        ax.plot(rev.q_sccm, y_r, color=C_REVERSE, lw=2.0, label="Reverse scan (dynamic)")
        for fold in branch.folds.values():
            ax.axvline(float(fold["q_sccm"]), color=C_FOLD, lw=1.0, ls=":", zorder=0)
        if logy:
            ax.set_yscale("log")
        ax.set_ylabel(ylabel)
        ax.legend(loc="best", frameon=True, framealpha=0.9)
    ax = axes[1]
    for key, color, marker in (("forward", C_FORWARD, "D"), ("reverse", C_REVERSE, "s")):
        info = analysis[key]
        if info.get("jump_flow_sccm") is not None:
            ax.scatter(
                [info["jump_flow_sccm"]],
                [info["theta_before"]],
                color=color,
                marker=marker,
                s=46,
                zorder=5,
                edgecolor="white",
                label=f"{key} jump Q={info['jump_flow_sccm']:.3g} sccm",
            )
    ax.legend(loc="best", frameon=True, framealpha=0.9)
    axes[-1].set_xlabel("Reactive-gas flow Q (sccm)")
    axes[-1].set_xlim(0.0, xmax)
    axes[0].set_title(
        "Dynamic Berg model: steady S-shaped branch vs finite-rate forward/reverse scans"
    )
    fig.tight_layout()
    return _save(fig, path)


def plot_dynamics_report(sims: Mapping[str, SimulationResult], path: str | Path) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 6.8), sharex=True)
    items = list(sims.items())
    colors = [C_STABLE, C_UNSTABLE]
    styles = ["-", "--"]
    for (label, sim), color, ls in zip(items, colors, styles):
        axes[0, 0].plot(sim.time_s, sim.p_Pa, color=color, ls=ls, lw=2.2, label=label)
        axes[0, 1].plot(sim.time_s, sim.theta_target, color=color, ls=ls, lw=2.2, label=f"{label} $\\theta_t$")
        axes[0, 1].plot(
            sim.time_s,
            sim.theta_collector,
            color=color,
            ls=":",
            lw=1.8,
            label=f"{label} $\\theta_s$",
        )
        axes[1, 0].plot(
            sim.time_s,
            sim.derived["relative_deposition_flux"],
            color=color,
            ls=ls,
            lw=2.2,
            label=label,
        )
        axes[1, 1].plot(sim.time_s, sim.q_sccm, color=color, ls=ls, lw=2.2, label=label)
    axes[0, 0].set_ylabel("p (Pa)")
    axes[0, 0].set_title("(a) Reactive-gas pressure")
    axes[0, 1].set_ylabel("Coverage")
    axes[0, 1].set_ylim(-0.02, 1.02)
    axes[0, 1].set_title("(b) Target and collector coverage")
    axes[1, 0].set_ylabel("Relative deposition flux")
    axes[1, 0].set_ylim(0, 1.05)
    axes[1, 0].set_title("(c) Relative deposition flux")
    axes[1, 0].set_xlabel("Time (s)")
    axes[1, 1].set_ylabel("Q (sccm)")
    axes[1, 1].set_title("(d) Flow input (step after equilibration)")
    axes[1, 1].set_xlabel("Time (s)")
    for ax in axes.flat:
        ax.legend(loc="best", frameon=True, framealpha=0.9)
    fig.suptitle("Dynamic response to flow steps across the hysteresis region", y=1.01)
    fig.tight_layout()
    return _save(fig, path)


def plot_parameter_effects_report(sweeps: Mapping[str, pd.DataFrame], path: str | Path) -> Path:
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 7.2))
    for ax, (field, df) in zip(axes.flat, sweeps.items()):
        x = df["ui_value"].to_numpy(float)
        upper = df["q_upper_fold_sccm"].to_numpy(float)
        lower = df["q_lower_fold_sccm"].to_numpy(float)
        width = df["hysteresis_width_sccm"].to_numpy(float)
        ax.plot(x, upper, color=C_STABLE, lw=2.0, marker="o", ms=3.5, label="Upper fold $Q_{max}$")
        ax.plot(x, lower, color="#5dade2", lw=2.0, ls="--", marker="s", ms=3.0, label="Lower fold $Q_{min}$")
        ax.fill_between(x, lower, upper, color=C_STABLE, alpha=0.12, label="Hysteresis window")
        field_label = FIELD_LABELS_EN.get(field, field)
        field_unit = FIELD_UNITS_EN.get(field, PARAMETER_METADATA[field]["ui_unit"])
        ax.set_xlabel(f"{field_label} ({field_unit})")
        ax.set_ylabel("Fold flow Q (sccm)")
        ax2 = ax.twinx()
        ax2.plot(x, width, color=C_UNSTABLE, lw=2.0, marker="^", ms=3.5, label="Width $Q_{max}-Q_{min}$")
        ax2.set_ylabel("Hysteresis width (sccm)", color=C_UNSTABLE)
        ax2.tick_params(axis="y", colors=C_UNSTABLE)
        ax2.grid(False)
        lines1, labels1 = ax.get_legend_handles_labels()
        lines2, labels2 = ax2.get_legend_handles_labels()
        ax.legend(lines1 + lines2, labels1 + labels2, loc="best", frameon=True, framealpha=0.88)
        ax.set_title(f"{field_label} influence")
    fig.suptitle("Fold flows and hysteresis width versus process parameters (synthetic case)", y=1.01)
    fig.tight_layout()
    return _save(fig, path)


def plot_solver_validation_report(
    sensitivity_df: pd.DataFrame,
    scan_rate_df: pd.DataFrame,
    path: str | Path,
) -> Path:
    fig, axes = plt.subplots(1, 2, figsize=(12.0, 4.8))
    ax = axes[0]
    df = sensitivity_df.copy()
    y = np.arange(len(df))
    errors = np.maximum(
        np.maximum(df["max_abs_theta_t_error"].to_numpy(float), df["max_abs_rel_flux_error"].to_numpy(float)),
        1e-16,
    )
    ax.barh(y, errors, color=C_STABLE, alpha=0.85)
    ax.set_yticks(y)
    ax.set_yticklabels(df["variant"].tolist(), fontsize=7.5)
    ax.set_xscale("log")
    ax.set_xlabel("Max abs. error vs tight Radau reference (coverage or relative flux)")
    ax.set_title("(a) Solver / tolerance / max-step sensitivity")
    ax.invert_yaxis()
    ax.axvline(1e-4, color=C_UNSTABLE, ls="--", lw=1.2, label="1e-4 acceptance guide")
    ax.legend(loc="lower right")

    ax = axes[1]
    d = scan_rate_df.sort_values("duration_s")
    ax.plot(d["duration_s"], d["forward_jump_sccm"], color=C_FORWARD, marker="o", lw=2.0, label="Forward scan jump Q")
    ax.plot(d["duration_s"], d["reverse_jump_sccm"], color=C_REVERSE, marker="s", lw=2.0, label="Reverse scan jump Q")
    ax.axhline(float(d["static_q_upper_fold_sccm"].iloc[0]), color=C_FOLD, ls=":", lw=1.4, label="Static upper fold")
    ax.axhline(float(d["static_q_lower_fold_sccm"].iloc[0]), color=C_FOLD, ls="--", lw=1.4, label="Static lower fold")
    ax.set_xscale("log")
    ax.set_xticks(d["duration_s"].tolist())
    ax.set_xticklabels([f"{v:g}" for v in d["duration_s"].tolist()])
    ax.minorticks_off()
    ax.set_xlabel("Ramp duration (s) (log scale)")
    ax.set_ylabel("Jump flow Q (sccm)")
    ax.set_title("(b) Finite-rate scan paths converge toward mathematical folds")
    ax.legend(loc="best")
    fig.tight_layout()
    return _save(fig, path)


def plot_validation_report(
    fit_predictions: pd.DataFrame,
    channels: Sequence[str],
    path: str | Path,
    *,
    truth_predictions: pd.DataFrame | None = None,
) -> Path:
    protocols = list(dict.fromkeys(fit_predictions["protocol_id"].tolist()))
    n_rows, n_cols = len(protocols), len(channels)
    fig, axes = plt.subplots(n_rows, n_cols, figsize=(5.6 * n_cols, 3.4 * n_rows), squeeze=False)
    channel_labels = {"p_Pa": "p (Pa)", "rel_flux": "$\\Phi_{rel}$", "oes": "OES proxy"}
    for i, protocol in enumerate(protocols):
        for j, channel in enumerate(channels):
            ax = axes[i, j]
            sub = fit_predictions[
                (fit_predictions["protocol_id"] == protocol) & (fit_predictions["channel"] == channel)
            ].sort_values("time_s")
            if len(sub) == 0:
                ax.set_visible(False)
                continue
            ax.scatter(sub["time_s"], sub["observed"], s=14, color="#34495e", alpha=0.75, label="Noisy observation", zorder=3)
            ax.plot(sub["time_s"], sub["predicted"], color=C_FORWARD, lw=2.1, label="Fitted params prediction")
            if truth_predictions is not None:
                tsub = truth_predictions[
                    (truth_predictions["protocol_id"] == protocol) & (truth_predictions["channel"] == channel)
                ].sort_values("time_s")
                if len(tsub):
                    ax.plot(tsub["time_s"], tsub["predicted"], color="#7f8c8d", lw=1.5, ls="--", label="True params")
            if channel == "p_Pa":
                ax.set_yscale("log")
            ax.set_xlabel("Time (s)")
            ax.set_ylabel(channel_labels.get(channel, channel))
            ax.set_title(f"{protocol} — {channel}")
            if i == 0 and j == 0:
                ax.legend(loc="best", fontsize=7.5)
    fig.suptitle("Held-out validation protocols: predictions from inverted parameters", y=1.01)
    fig.tight_layout()
    return _save(fig, path)


def plot_identifiability_report(
    fit: FitResult,
    profiles: Mapping[str, ProfileResult],
    channel_summary: pd.DataFrame | None,
    identifiability: Mapping[str, Any],
    path: str | Path,
) -> Path:
    fig = plt.figure(figsize=(15.5, 8.4))
    gs = fig.add_gridspec(2, 3, hspace=0.45, wspace=0.33)

    ax = fig.add_subplot(gs[0, 0])
    if channel_summary is not None and len(channel_summary):
        names = [c[: -len("_std_error")] for c in channel_summary.columns if c.endswith("_std_error")]
        if "key" in channel_summary.columns:
            labels = [CHANNEL_KEY_LABELS_EN.get(k, k) for k in channel_summary["key"].tolist()]
        else:
            labels = [str(i) for i in range(len(channel_summary))]
        x = np.arange(len(labels))
        width = 0.8 / max(len(names), 1)
        for k, name in enumerate(names):
            rel_se = channel_summary[f"{name}_std_error"].to_numpy(float) / np.maximum(
                np.abs(channel_summary[f"{name}_estimate"].to_numpy(float)), 1e-15
            )
            ax.bar(x + (k - (len(names) - 1) / 2) * width, rel_se, width, label=name)
        ax.set_yscale("log")
        ax.set_xticks(x)
        ax.set_xticklabels(labels, rotation=18, ha="right")
        ax.set_ylabel("Relative standard error")
        ax.set_title("(a) Single- vs multi-channel precision")
        ax.legend(fontsize=7)
    else:
        ax.set_visible(False)

    ax = fig.add_subplot(gs[0, 1])
    corr = np.asarray(fit.correlation, dtype=float)
    im = ax.imshow(corr, vmin=-1.0, vmax=1.0, cmap="RdBu_r")
    ax.set_xticks(range(len(fit.param_names)))
    ax.set_yticks(range(len(fit.param_names)))
    ax.set_xticklabels(fit.param_names, rotation=25, ha="right")
    ax.set_yticklabels(fit.param_names)
    for i in range(corr.shape[0]):
        for j in range(corr.shape[1]):
            txt = f"{corr[i, j]:.2f}" if np.isfinite(corr[i, j]) else "nan"
            ax.text(j, i, txt, ha="center", va="center", fontsize=8, color="black")
    ax.set_title("(b) Parameter correlation")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

    ax = fig.add_subplot(gs[0, 2])
    s_rel = np.asarray(fit.relative_singular_values, dtype=float)
    normalized = s_rel / s_rel[0] if s_rel.size and s_rel[0] > 0 else s_rel
    ax.bar(range(1, normalized.size + 1), normalized, color=C_STABLE, alpha=0.9)
    ax.set_yscale("log")
    ax.axhline(1e-6, color=C_UNSTABLE, ls="--", lw=1.2, label="Practical rank threshold 1e-6")
    ax.set_xticks(range(1, normalized.size + 1))
    ax.set_xlabel("Singular value index")
    ax.set_ylabel("Normalized relative singular value")
    ax.set_title(f"(c) Relative sensitivity spectrum\ncond={identifiability['condition_number']:.2f}, rank={identifiability['practical_rank']}/{len(fit.param_names)}")
    ax.legend(fontsize=7)

    for idx, (name, profile) in enumerate(list(profiles.items())[:3]):
        ax = fig.add_subplot(gs[1, idx])
        ax.plot(profile.fixed_values, profile.delta_chi2, color=C_STABLE, lw=2.0, marker="o", ms=4)
        ax.axhline(profile.threshold, color=C_UNSTABLE, ls="--", lw=1.3, label="95% threshold 3.84")
        pidx = list(fit.param_names).index(name)
        ax.axvline(float(fit.x[pidx]), color=C_FOLD, ls=":", lw=1.2)
        if np.isfinite(profile.ci_low) and np.isfinite(profile.ci_high):
            ax.axvspan(profile.ci_low, profile.ci_high, color="#2ecc71", alpha=0.18, label="95% profile CI")
        ymax = max(4.6, min(float(np.max(profile.delta_chi2)) * 1.05, 20.0))
        ax.set_ylim(0, ymax)
        ax.set_xlabel(name)
        ax.set_ylabel("$\\Delta\\chi^2$")
        ax.set_title(f"(d{idx + 1}) Profile likelihood: {name}")
        ax.legend(fontsize=7, loc="best")

    fig.suptitle("Identifiability diagnostics for the flow-controlled dynamic inversion", y=1.0)
    return _save(fig, path)


def plot_unidentifiable_report(bench: Mapping[str, Any], path: str | Path) -> Path:
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.5))
    p = np.asarray(bench["p_grid_Pa"], dtype=float)
    ax = axes[0]
    ax.scatter(p, bench["observed"], s=16, color="#34495e", label="Observed OES proxy", zorder=3)
    ax.plot(p, bench["oes_true"], color="#7f8c8d", lw=3.2, ls=":", label="Truth")
    ax.plot(p, bench["prediction_a"], color=C_STABLE, lw=2.0, label="Fit A")
    ax.plot(p, bench["prediction_b"], color=C_UNSTABLE, lw=2.0, ls="--", label="Fit B")
    ax.set_xscale("log")
    ax.set_xlabel("Reactive-gas pressure p (Pa)")
    ax.set_ylabel("Steady OES proxy $1-\\theta_t$")
    ax.set_title("(a) Two different parameter pairs fit identically")
    ax.legend(fontsize=7.5)

    profile: ProfileResult = bench["profile"]
    ax = axes[1]
    ax.plot(profile.fixed_values, profile.delta_chi2, color=C_UNSTABLE, lw=2.0, marker="o", ms=4)
    ax.axhline(profile.threshold, color=C_FOLD, ls="--", lw=1.3, label="95% threshold 3.84")
    ax.axvline(float(bench["true_values"]["alpha_target"]), color=C_STABLE, ls=":", lw=1.5, label="True $\\alpha_t$")
    ax.set_xlabel("Fixed $\\alpha_t$ (with $Y_c$ re-optimized)")
    ax.set_ylabel("$\\Delta\\chi^2$")
    ax.set_title("(b) Flat profile likelihood over full bounds")
    ax.legend(fontsize=7.5)

    ax = axes[2]
    true_params = bench.get("true_params")
    lo = float(profile.fixed_values.min())
    hi = float(profile.fixed_values.max())
    fit_a = bench["fit_a"]
    fit_b = bench["fit_b"]
    # Reconstruct the valley from the two fitted points: Y_c = slope * alpha_t.
    slope = float(fit_a.x[1] / fit_a.x[0])
    alpha_grid = np.linspace(lo, hi, 41)
    yc_grid = np.linspace(0.02, 0.30, 41)
    # Compute RMSE landscape if true_params were provided.
    if true_params is not None:
        rr, cc = np.meshgrid(alpha_grid, yc_grid, indexing="ij")
        rmse = np.empty_like(rr)
        for i in range(rr.shape[0]):
            for j in range(rr.shape[1]):
                cand = true_params.with_updates(alpha_target=float(rr[i, j]), yield_compound=float(cc[i, j]))
                pred = 1.0 - theta_target_steady_at_pressure(cand, p)
                rmse[i, j] = np.sqrt(np.mean((pred - bench["observed"]) ** 2))
        cs = ax.contourf(rr, cc, np.log10(rmse + 1e-12), levels=18, cmap="viridis_r")
        fig.colorbar(cs, ax=ax, label="$\\log_{10}$ RMSE")
        ax.plot(alpha_grid, slope * alpha_grid, color="white", lw=2.2, ls="--", label="Exact-fit valley")
    ax.scatter([bench["true_values"]["alpha_target"]], [bench["true_values"]["yield_compound"]], marker="*", s=120, color="#f1c40f", edgecolor="black", label="Truth", zorder=5)
    ax.scatter([fit_a.x[0]], [fit_a.x[1]], marker="o", s=60, color=C_STABLE, edgecolor="white", label="Fit A", zorder=5)
    ax.scatter([fit_b.x[0]], [fit_b.x[1]], marker="s", s=55, color=C_UNSTABLE, edgecolor="white", label="Fit B", zorder=5)
    ax.set_xlabel("$\\alpha_t$")
    ax.set_ylabel("$Y_c$")
    ax.set_title("(c) Cost valley $Y_c/\\alpha_t = const$")
    ax.legend(fontsize=7.5, loc="best")
    ax.grid(False)
    fig.suptitle("Non-identifiability counterexample: pressure-controlled steady target OES", y=1.02)
    fig.tight_layout()
    return _save(fig, path)
