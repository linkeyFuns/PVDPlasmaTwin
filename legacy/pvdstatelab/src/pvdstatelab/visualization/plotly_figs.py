"""Interactive Plotly figures used by the Streamlit workspaces."""

from __future__ import annotations

from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from pvdstatelab.data.cases import CHANNEL_INFO
from pvdstatelab.inference.identifiability import ProfileResult
from pvdstatelab.physics.parameters import PARAMETER_METADATA
from pvdstatelab.solver.steady import SteadyBranch, SteadyState

COLORS = {
    "stable": "#1f4e79",
    "unstable": "#c0392b",
    "forward": "#0b8f6a",
    "reverse": "#7d3c98",
    "fold": "#7f8c8d",
    "accent": "#d68910",
}


def _base_layout(fig: go.Figure, *, height: int = 600, title: str | None = None) -> go.Figure:
    fig.update_layout(
        height=height,
        title=title,
        template="plotly_white",
        margin=dict(l=60, r=30, t=70, b=55),
        legend=dict(orientation="h", yanchor="bottom", y=1.02, xanchor="right", x=1.0),
        hovermode="x unified",
    )
    return fig


def _visible_q_range(branch: SteadyBranch, scan=None, states=None) -> tuple[float, float]:
    candidates = [float(q) for q in branch.q_sccm if np.isfinite(q)]
    q_max = max(candidates) if candidates else 1.0
    upper = branch.metrics.get("q_flow_upper_fold_sccm")
    lower = branch.metrics.get("q_flow_lower_fold_sccm")
    xmin = 0.0
    x_candidates: list[float] = []
    if scan is not None:
        x_candidates.extend([float(scan["q_high_sccm"]) * 1.08, float(scan["q_low_sccm"])])
        if upper is not None:
            x_candidates.append(float(upper) * 1.25)
    if states:
        x_candidates.extend([s.q_sccm * 1.5 for s in states])
        if upper is not None:
            x_candidates.append(float(upper) * 1.35)
    if not x_candidates:
        x_candidates.append(float(upper) * 1.5 if upper is not None else q_max * 0.1)
    xmax = min(q_max, max(1.0e-9, max(x_candidates)))
    if lower is not None:
        xmin = max(0.0, min(xmin, float(lower) * 0.5))
    return xmin, xmax


def hysteresis_overview_figure(
    branch: SteadyBranch,
    scan: Mapping[str, Any] | None = None,
    analysis: Mapping[str, Any] | None = None,
    states: Sequence[SteadyState] | None = None,
) -> go.Figure:
    """Steady branch (stable/unstable) with optional forward/reverse dynamic paths."""
    xmin, xmax = _visible_q_range(branch, scan, states)
    fig = make_subplots(
        rows=3,
        cols=1,
        shared_xaxes=True,
        vertical_spacing=0.07,
        subplot_titles=(
            "反应气体分压 p (Pa，对数轴)",
            "靶面化合物覆盖率 θ_t",
            "相对沉积通量 Φ_rel（归一化金属原子通量）",
        ),
    )
    q = branch.q_sccm
    specs = [
        ("p_Pa", branch.p_Pa, True),
        ("theta_target", branch.theta_target, False),
        ("relative_deposition_flux", branch.relative_deposition_flux, False),
    ]
    for row, (key, y, log_y) in enumerate(specs, start=1):
        y_stable = np.where(branch.stable, y, np.nan)
        y_unstable = np.where(~branch.stable, y, np.nan)
        fig.add_trace(
            go.Scatter(
                x=q,
                y=y_stable,
                mode="lines",
                name="稳态分支（稳定）",
                line=dict(color=COLORS["stable"], width=3),
                showlegend=(row == 1),
                hovertemplate="Q=%{x:.4g} sccm<br>稳定分支=%{y:.4g}<extra></extra>",
            ),
            row=row,
            col=1,
        )
        fig.add_trace(
            go.Scatter(
                x=q,
                y=y_unstable,
                mode="lines",
                name="稳态分支（不稳定）",
                line=dict(color=COLORS["unstable"], width=2.5, dash="dash"),
                showlegend=(row == 1),
                hovertemplate="Q=%{x:.4g} sccm<br>不稳定分支=%{y:.4g}<extra></extra>",
            ),
            row=row,
            col=1,
        )
        if scan is not None:
            for direction, color, name in (
                ("forward", COLORS["forward"], "正向动态扫描"),
                ("reverse", COLORS["reverse"], "反向动态扫描"),
            ):
                dyn = scan[direction]
                if key == "p_Pa":
                    y_dyn = dyn.p_Pa
                elif key == "theta_target":
                    y_dyn = dyn.theta_target
                else:
                    y_dyn = dyn.derived["relative_deposition_flux"]
                fig.add_trace(
                    go.Scatter(
                        x=dyn.q_sccm,
                        y=y_dyn,
                        mode="lines",
                        name=name,
                        line=dict(color=color, width=2.2),
                        showlegend=(row == 1),
                        hovertemplate="Q=%{x:.4g} sccm<br>" + name + "=%{y:.4g}<extra></extra>",
                    ),
                    row=row,
                    col=1,
                )
        fig.update_yaxes(type="log" if log_y else "linear", row=row, col=1)

    for fold in branch.folds.values():
        qf = float(fold["q_sccm"])
        for row in range(1, 4):
            fig.add_vline(
                x=qf,
                line=dict(color=COLORS["fold"], width=1.2, dash="dot"),
                row=row,
                col=1,
            )
        fig.add_annotation(
            x=qf,
            y=1.0,
            xref="x",
            yref="y domain",
            showarrow=False,
            text=f"折叠 Q={qf:.3g}",
            font=dict(size=10, color=COLORS["fold"]),
        )

    if analysis is not None:
        for key, color, label in (
            ("forward", COLORS["forward"], "正向动态跃迁"),
            ("reverse", COLORS["reverse"], "反向动态跃迁"),
        ):
            info = analysis[key]
            if info.get("jump_flow_sccm") is not None:
                fig.add_trace(
                    go.Scatter(
                        x=[info["jump_flow_sccm"]],
                        y=[info["jump_p_Pa"]],
                        mode="markers",
                        marker=dict(color=color, size=11, symbol="diamond", line=dict(width=1, color="white")),
                        name=label,
                        showlegend=True,
                    ),
                    row=1,
                    col=1,
                )

    if states:
        for si, state in enumerate(states):
            values_by_row = (
                (state.p_Pa, state.theta_target, state.relative_deposition_flux)
            )
            for row, value in enumerate(values_by_row, start=1):
                fig.add_trace(
                    go.Scatter(
                        x=[state.q_sccm],
                        y=[value],
                        mode="markers",
                        marker=dict(
                            size=11,
                            color=COLORS["accent"],
                            symbol="circle",
                            line=dict(width=1, color="white"),
                        ),
                        name="当前稳态点",
                        showlegend=(si == 0 and row == 1),
                        hovertemplate=f"Q={state.q_sccm:.4g} sccm<br>值=%{{y:.4g}}<extra></extra>",
                    ),
                    row=row,
                    col=1,
                )

    fig.update_xaxes(title_text="反应气体流量 Q (sccm)", row=3, col=1)
    fig.update_xaxes(range=[xmin, xmax])
    return _base_layout(fig, height=820, title="稳态分支与动态路径")


def scan_rate_figure(rate_df: pd.DataFrame) -> go.Figure:
    """Dynamic jump flow versus ramp duration compared with steady folds."""
    if rate_df is None or len(rate_df) == 0:
        return go.Figure()
    d = rate_df.sort_values("duration_s")
    fig = go.Figure()
    fig.add_trace(
        go.Scatter(
            x=d["duration_s"],
            y=d["forward_jump_sccm"],
            mode="lines+markers",
            name="正向动态跃迁 Q",
            line=dict(color=COLORS["forward"], width=2.2),
        )
    )
    fig.add_trace(
        go.Scatter(
            x=d["duration_s"],
            y=d["reverse_jump_sccm"],
            mode="lines+markers",
            name="反向动态跃迁 Q",
            line=dict(color=COLORS["reverse"], width=2.2),
        )
    )
    fig.add_hline(
        y=float(d["static_q_upper_fold_sccm"].iloc[0]),
        line=dict(color=COLORS["fold"], dash="dot", width=1.4),
        annotation_text="静态上折叠",
    )
    fig.add_hline(
        y=float(d["static_q_lower_fold_sccm"].iloc[0]),
        line=dict(color=COLORS["fold"], dash="dash", width=1.4),
        annotation_text="静态下折叠",
    )
    fig.update_xaxes(title_text="扫描持续时间 (s，对数轴)", type="log")
    fig.update_yaxes(title_text="跃迁流量 Q (sccm)")
    return _base_layout(fig, height=420, title="有限速率扫描路径向数学折叠点收敛")


def dynamic_figure(sim, *, title: str | None = None) -> go.Figure:
    """Time response of a dynamic simulation."""
    fig = make_subplots(
        rows=2,
        cols=2,
        vertical_spacing=0.14,
        horizontal_spacing=0.1,
        subplot_titles=(
            "反应气体分压 p (Pa)",
            "表面化合物覆盖率 θ_t, θ_s",
            "相对沉积通量与膜层化合物占比（代理）",
            "输入反应气体流量 Q (sccm)",
        ),
    )
    t = sim.time_s
    fig.add_trace(
        go.Scatter(x=t, y=sim.p_Pa, mode="lines", name="p", line=dict(color="#1f77b4", width=2.4)),
        row=1,
        col=1,
    )
    fig.add_trace(
        go.Scatter(x=t, y=sim.theta_target, mode="lines", name="θ_t（靶）", line=dict(color="#d35400", width=2.4)),
        row=1,
        col=2,
    )
    fig.add_trace(
        go.Scatter(x=t, y=sim.theta_collector, mode="lines", name="θ_s（收集面）", line=dict(color="#16a085", width=2.4)),
        row=1,
        col=2,
    )
    fig.add_trace(
        go.Scatter(
            x=t,
            y=sim.derived["relative_deposition_flux"],
            mode="lines",
            name="Φ_rel",
            line=dict(color="#2e86c1", width=2.4),
        ),
        row=2,
        col=1,
    )
    fig.add_trace(
        go.Scatter(
            x=t,
            y=sim.derived["film_compound_fraction_proxy"],
            mode="lines",
            name="膜层化合物通量占比",
            line=dict(color="#af7ac5", width=2.0, dash="dash"),
        ),
        row=2,
        col=1,
    )
    fig.add_trace(
        go.Scatter(x=t, y=sim.q_sccm, mode="lines", name="Q", line=dict(color="#566573", width=2.2)),
        row=2,
        col=2,
    )
    fig.update_xaxes(title_text="时间 t (s)", row=1, col=1)
    fig.update_xaxes(title_text="时间 t (s)", row=1, col=2)
    fig.update_xaxes(title_text="时间 t (s)", row=2, col=1)
    fig.update_xaxes(title_text="时间 t (s)", row=2, col=2)
    fig.update_yaxes(range=[0, 1.02], row=1, col=2)
    fig.update_yaxes(range=[0, 1.05], row=2, col=1)
    return _base_layout(fig, height=680, title=title or f"动态响应：{sim.protocol_name}")


def parameter_effect_figure(sweeps: Mapping[str, pd.DataFrame]) -> go.Figure:
    """2x2 summary of fold flows and hysteresis width versus process parameters."""
    fig = make_subplots(
        rows=2,
        cols=2,
        specs=[[{"secondary_y": True}, {"secondary_y": True}], [{"secondary_y": True}, {"secondary_y": True}]],
        vertical_spacing=0.16,
        horizontal_spacing=0.12,
        subplot_titles=[
            f"{PARAMETER_METADATA[field]['label']} ({PARAMETER_METADATA[field]['ui_unit']})"
            for field in sweeps
        ],
    )
    positions = [(1, 1), (1, 2), (2, 1), (2, 2)]
    for (row, col), (field, df) in zip(positions, sweeps.items()):
        x = df["ui_value"]
        fig.add_trace(
            go.Scatter(
                x=x,
                y=df["q_upper_fold_sccm"],
                mode="lines+markers",
                name="Q 上折叠",
                line=dict(color="#1f4e79", width=2),
                marker=dict(size=4),
                legendgroup="folds",
                showlegend=(row == 1 and col == 1),
                hovertemplate="参数=%{x:.4g}<br>Q_上折叠=%{y:.4g} sccm<extra></extra>",
            ),
            row=row,
            col=col,
            secondary_y=False,
        )
        fig.add_trace(
            go.Scatter(
                x=x,
                y=df["q_lower_fold_sccm"],
                mode="lines+markers",
                name="Q 下折叠",
                line=dict(color="#5dade2", width=2, dash="dash"),
                marker=dict(size=4),
                legendgroup="folds",
                showlegend=False,
                hovertemplate="参数=%{x:.4g}<br>Q_下折叠=%{y:.4g} sccm<extra></extra>",
            ),
            row=row,
            col=col,
            secondary_y=False,
        )
        fig.add_trace(
            go.Scatter(
                x=x,
                y=df["hysteresis_width_sccm"],
                mode="lines+markers",
                name="迟滞宽度",
                line=dict(color="#c0392b", width=2),
                marker=dict(size=4, symbol="square"),
                legendgroup="width",
                showlegend=(row == 1 and col == 1),
                hovertemplate="参数=%{x:.4g}<br>宽度=%{y:.4g} sccm<extra></extra>",
            ),
            row=row,
            col=col,
            secondary_y=True,
        )
        fig.update_yaxes(title_text="Q (sccm)", row=row, col=col, secondary_y=False)
        fig.update_yaxes(title_text="迟滞宽度 (sccm)", row=row, col=col, secondary_y=True, showgrid=False)
    return _base_layout(fig, height=720, title="抽速、靶面积、离子电流密度与靶粘附系数对迟滞的影响")


def correlation_heatmap_figure(corr: np.ndarray, names: Sequence[str], *, title: str = "参数相关系数矩阵") -> go.Figure:
    corr = np.asarray(corr, dtype=float)
    fig = go.Figure(
        data=go.Heatmap(
            z=corr,
            x=list(names),
            y=list(names),
            zmin=-1.0,
            zmax=1.0,
            colorscale="RdBu_r",
            text=np.round(corr, 3),
            texttemplate="%{text}",
            colorbar=dict(title="r"),
        )
    )
    fig.update_layout(
        height=420,
        title=title,
        template="plotly_white",
        margin=dict(l=90, r=30, t=60, b=70),
        yaxis=dict(autorange="reversed"),
    )
    return fig


def profiles_figure(
    profiles: Mapping[str, ProfileResult],
    fit,
    *,
    title: str = "轮廓似然（Δχ²，95% 阈值 3.84）",
) -> go.Figure:
    if not profiles:
        return go.Figure()
    items = list(profiles.items())
    fig = make_subplots(
        rows=len(items),
        cols=1,
        vertical_spacing=0.12,
        subplot_titles=[f"参数 {name}" for name, _ in items],
    )
    for row, (name, profile) in enumerate(items, start=1):
        fig.add_trace(
            go.Scatter(
                x=profile.fixed_values,
                y=profile.delta_chi2,
                mode="lines+markers",
                name=f"{name} profile",
                line=dict(color="#1f4e79", width=2.2),
                marker=dict(size=5),
                showlegend=False,
                hovertemplate="固定值=%{x:.5g}<br>Δχ²=%{y:.4g}<extra></extra>",
            ),
            row=row,
            col=1,
        )
        fig.add_hline(
            y=profile.threshold,
            line=dict(color="#c0392b", width=1.4, dash="dash"),
            row=row,
            col=1,
        )
        idx = list(fit.param_names).index(name)
        fig.add_vline(
            x=float(fit.x[idx]),
            line=dict(color="#7f8c8d", width=1.2, dash="dot"),
            row=row,
            col=1,
        )
        if np.isfinite(profile.ci_low) and np.isfinite(profile.ci_high):
            fig.add_vrect(
                x0=profile.ci_low,
                x1=profile.ci_high,
                fillcolor="#2ecc71",
                opacity=0.12,
                line_width=0,
                row=row,
                col=1,
            )
        fig.update_xaxes(title_text=f"{name}", row=row, col=1)
        fig.update_yaxes(title_text="Δχ²", row=row, col=1)
    return _base_layout(fig, height=260 * len(items) + 80, title=title)


def channel_comparison_figure(summary: pd.DataFrame) -> go.Figure:
    """Relative standard errors and condition number for single vs multi channel fits."""
    if summary is None or len(summary) == 0:
        return go.Figure()
    names = [c[: -len("_std_error")] for c in summary.columns if c.endswith("_std_error")]
    fig = make_subplots(rows=1, cols=2, column_widths=[0.68, 0.32], horizontal_spacing=0.12)
    labels = summary["label"].tolist()
    for name in names:
        rel_se = summary[f"{name}_std_error"].to_numpy(float) / np.maximum(
            np.abs(summary[f"{name}_estimate"].to_numpy(float)), 1.0e-15
        )
        fig.add_trace(
            go.Bar(x=labels, y=rel_se, name=name, hovertemplate="%{x}<br>相对标准误=%{y:.4g}<extra></extra>"),
            row=1,
            col=1,
        )
    fig.add_trace(
        go.Bar(
            x=labels,
            y=summary["condition_number"].to_numpy(float),
            name="条件数",
            marker_color="#7f8c8d",
            showlegend=False,
            hovertemplate="%{x}<br>条件数=%{y:.4g}<extra></extra>",
        ),
        row=1,
        col=2,
    )
    fig.update_yaxes(title_text="相对标准误（对数轴）", type="log", row=1, col=1)
    fig.update_yaxes(title_text="相对灵敏度矩阵条件数（对数轴）", type="log", row=1, col=2)
    fig.update_xaxes(tickangle=-15, row=1, col=1)
    fig.update_xaxes(tickangle=-15, row=1, col=2)
    return _base_layout(fig, height=480, title="单观测量与多观测量反演对照")


def validation_predictions_figure(pred_df: pd.DataFrame, channel: str) -> go.Figure:
    if pred_df is None or len(pred_df) == 0:
        return go.Figure()
    sub = pred_df[pred_df["channel"] == channel]
    if len(sub) == 0:
        return go.Figure()
    protocols = list(dict.fromkeys(sub["protocol_id"].tolist()))
    label = CHANNEL_INFO.get(channel, {}).get("label", channel)
    unit = CHANNEL_INFO.get(channel, {}).get("unit", "")
    fig = make_subplots(
        rows=len(protocols),
        cols=1,
        vertical_spacing=0.14,
        subplot_titles=[f"{p} — {label} ({unit})" for p in protocols],
    )
    for row, pid in enumerate(protocols, start=1):
        group = sub[sub["protocol_id"] == pid].sort_values("time_s")
        fig.add_trace(
            go.Scatter(
                x=group["time_s"],
                y=group["observed"],
                mode="markers",
                name="合成观测（含噪声）",
                marker=dict(size=5, color="#34495e", opacity=0.75),
                showlegend=(row == 1),
            ),
            row=row,
            col=1,
        )
        fig.add_trace(
            go.Scatter(
                x=group["time_s"],
                y=group["predicted"],
                mode="lines",
                name="反演参数预测",
                line=dict(color="#0b8f6a", width=2.3),
                showlegend=(row == 1),
            ),
            row=row,
            col=1,
        )
        fig.update_xaxes(title_text="时间 t (s)", row=row, col=1)
        fig.update_yaxes(title_text=unit, row=row, col=1)
    return _base_layout(fig, height=290 * len(protocols) + 60, title="独立验证工况预测对比")


def unidentifiable_figure(bench: Mapping[str, Any]) -> go.Figure:
    fig = make_subplots(
        rows=1,
        cols=2,
        horizontal_spacing=0.12,
        subplot_titles=(
            "压力受控稳态实验：OES 代理 vs 分压 p",
            "轮廓似然：固定 α_t 并重优化 Y_c 的 Δχ²",
        ),
    )
    p = bench["p_grid_Pa"]
    fig.add_trace(
        go.Scatter(
            x=p,
            y=bench["observed"],
            mode="markers",
            name="观测 OES",
            marker=dict(color="#34495e", size=6),
        ),
        row=1,
        col=1,
    )
    fig.add_trace(
        go.Scatter(
            x=p,
            y=bench["oes_true"],
            mode="lines",
            name="真值曲线",
            line=dict(color="#7f8c8d", width=4, dash="dot"),
        ),
        row=1,
        col=1,
    )
    fig.add_trace(
        go.Scatter(
            x=p,
            y=bench["prediction_a"],
            mode="lines",
            name="解 A（起始点 A 收敛）",
            line=dict(color="#1f4e79", width=2),
        ),
        row=1,
        col=1,
    )
    fig.add_trace(
        go.Scatter(
            x=p,
            y=bench["prediction_b"],
            mode="lines",
            name="解 B（起始点 B 收敛）",
            line=dict(color="#c0392b", width=2, dash="dash"),
        ),
        row=1,
        col=1,
    )
    fig.update_xaxes(title_text="分压 p (Pa，对数轴)", type="log", row=1, col=1)
    fig.update_yaxes(title_text="OES 代理 1-θ_t", row=1, col=1)

    profile: ProfileResult = bench["profile"]
    fig.add_trace(
        go.Scatter(
            x=profile.fixed_values,
            y=profile.delta_chi2,
            mode="lines+markers",
            name="profile Δχ²",
            line=dict(color="#c0392b", width=2.2),
            marker=dict(size=5),
            showlegend=False,
        ),
        row=1,
        col=2,
    )
    fig.add_hline(
        y=profile.threshold,
        line=dict(color="#7f8c8d", width=1.4, dash="dash"),
        row=1,
        col=2,
    )
    fig.add_annotation(
        x=float(bench["true_values"]["alpha_target"]),
        y=float(np.max(profile.delta_chi2)) if len(profile.delta_chi2) else 1.0,
        text="真值 α_t",
        showarrow=True,
        arrowhead=2,
        row=1,
        col=2,
    )
    fig.update_xaxes(title_text="固定 α_t", row=1, col=2)
    fig.update_yaxes(title_text="Δχ²", row=1, col=2)
    return _base_layout(fig, height=470, title="不可辨识反例：α_t 与 Y_c 沿 Y_c/α_t = 常数严格简并")
