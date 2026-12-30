"""Command-line examples for PVDStateLab.

Examples
--------
    python -m pvdstatelab.cli demo --case synthetic_lab
    python -m pvdstatelab.cli scan --case synthetic_lab --duration 200
    python -m pvdstatelab.cli infer --case synthetic_lab --no-profiles
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

from pvdstatelab.data.cases import CASE_INFO, get_case
from pvdstatelab.inference.experiments import run_identification_experiment
from pvdstatelab.solver.analysis import analyze_scan, run_bidirectional_scan
from pvdstatelab.solver.steady import compute_steady_branch, find_steady_states


def cmd_demo(args: argparse.Namespace) -> int:
    params = get_case(args.case)
    branch = compute_steady_branch(params)
    print(f"Case: {args.case} ({CASE_INFO[args.case]['label']})")
    print("Steady branch metrics:")
    for key, value in branch.metrics.items():
        print(f"  {key}: {value}")
    if branch.metrics["has_hysteresis"]:
        q_mid = float(branch.metrics["q_mid_hysteresis_sccm"])
        states = find_steady_states(params, q_mid)
        print(f"\nSteady roots at Q = {q_mid:.4f} sccm (inside hysteresis window):")
        for i, state in enumerate(states, start=1):
            print(
                f"  root {i}: p={state.p_Pa:.6g} Pa, theta_t={state.theta_target:.4f}, "
                f"theta_s={state.theta_collector:.4f}, rel_flux={state.relative_deposition_flux:.4f}, "
                f"mode={state.mode}, stable={state.stable}, maxReEig={state.max_real_eigenvalue:.4g}"
            )
    return 0


def cmd_scan(args: argparse.Namespace) -> int:
    params = get_case(args.case)
    branch = compute_steady_branch(params)
    if not branch.metrics["has_hysteresis"]:
        print("This parameter case has no hysteresis folds.")
        return 1
    q_lower = float(branch.metrics["q_flow_lower_fold_sccm"])
    q_upper = float(branch.metrics["q_flow_upper_fold_sccm"])
    q_low = args.q_low if args.q_low is not None else 0.35 * q_lower
    q_high = args.q_high if args.q_high is not None else 1.7 * q_upper
    scan = run_bidirectional_scan(
        params, q_low, q_high, duration_s=args.duration, n_points=args.n_points
    )
    analysis = analyze_scan(scan, branch)
    print(f"Static folds: Q_lower={q_lower:.5g} sccm, Q_upper={q_upper:.5g} sccm, width={q_upper - q_lower:.5g} sccm")
    print(
        f"Dynamic scan ({args.duration:.1f} s): forward jump={analysis['forward']['jump_flow_sccm']:.5g} sccm, "
        f"reverse jump={analysis['reverse']['jump_flow_sccm']:.5g} sccm"
    )
    print(
        f"Finite-rate lags: forward={analysis['forward_finite_rate_lag_sccm']:.5g} sccm, "
        f"reverse={analysis['reverse_finite_rate_lag_sccm']:.5g} sccm"
    )
    print(
        f"Hysteresis width: static={analysis['static_hysteresis_width_sccm']:.5g} sccm, "
        f"dynamic={analysis['dynamic_hysteresis_width_sccm']:.5g} sccm"
    )
    return 0


def cmd_infer(args: argparse.Namespace) -> int:
    result = run_identification_experiment(
        args.case,
        seed=args.seed,
        run_profiles_flag=not args.no_profiles,
        run_channel_comparison=not args.no_channels,
        n_profile_points=args.profile_points,
    )
    fit = result["fit"]
    print("Fit estimates:")
    print(fit.to_frame(result["truth"]).to_string(index=False))
    ident = result["identifiability"]
    print(f"\nIdentifiability: {ident['identifiable']} | {ident['verdict']}")
    print(f"Validation standardized residual RMS: {result['validation_eval']['overall']['rmse_over_sigma']:.4f}")
    if result.get("channel_comparison"):
        cols = ["key", "condition_number", "max_abs_correlation", "identifiable_no_profile", "val_rmse_over_sigma"]
        print("\nSingle/multi-channel comparison:")
        print(result["channel_comparison"]["summary"][cols].to_string(index=False))
    return 0


def cmd_app(args: argparse.Namespace) -> int:
    root = Path(__file__).resolve().parents[2]
    return subprocess.call([sys.executable, "-m", "streamlit", "run", str(root / "app.py")])


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="pvdstatelab", description="PVDStateLab command-line entry points")
    sub = parser.add_subparsers(dest="command", required=True)

    p_demo = sub.add_parser("demo", help="Print steady branch metrics and bistable roots")
    p_demo.add_argument("--case", choices=list(CASE_INFO), default="synthetic_lab")
    p_demo.set_defaults(func=cmd_demo)

    p_scan = sub.add_parser("scan", help="Run forward/reverse flow scans")
    p_scan.add_argument("--case", choices=list(CASE_INFO), default="synthetic_lab")
    p_scan.add_argument("--q-low", type=float, default=None)
    p_scan.add_argument("--q-high", type=float, default=None)
    p_scan.add_argument("--duration", type=float, default=200.0)
    p_scan.add_argument("--n-points", type=int, default=401)
    p_scan.set_defaults(func=cmd_scan)

    p_infer = sub.add_parser("infer", help="Run synthetic-data parameter inversion")
    p_infer.add_argument("--case", choices=list(CASE_INFO), default="synthetic_lab")
    p_infer.add_argument("--seed", type=int, default=20261229)
    p_infer.add_argument("--no-profiles", action="store_true")
    p_infer.add_argument("--no-channels", action="store_true")
    p_infer.add_argument("--profile-points", type=int, default=11)
    p_infer.set_defaults(func=cmd_infer)

    p_app = sub.add_parser("app", help="Launch the Streamlit interface")
    p_app.set_defaults(func=cmd_app)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
