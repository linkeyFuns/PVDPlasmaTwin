"""Command-line entry points for repository and PlasmaState checks."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys

from pvdplasmatwin import __version__
from pvdplasmatwin.state import (
    PHASE1_OPTIONAL_SPECIES,
    PHASE1_REQUIRED_SPECIES,
    SCHEMA_VERSION,
    PlasmaState,
    Zone,
    load_plasma_state,
    maxwellian_eedf,
    save_plasma_state,
)


def make_demo_state() -> PlasmaState:
    """Return a clearly marked synthetic demo state (not a discharge solution)."""
    created = datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")
    te = 3.0
    return PlasmaState(
        state_id="demo-synthetic-ar-steady",
        mode="A",
        time_s=[0.0],
        zones=[Zone(id="chamber", volume_m3=0.01, target_area_m2=0.005, wall_loss_area_m2=0.05, description="demo zone")],
        species_densities_m3={"Ar": [[1.0e20]], "Ar+": [[1.0e16]], "Ar*": [[1.0e14]]},
        electron_density_m3=[[1.0e16]],
        electron_temperature_eV=[[te]],
        mean_electron_energy_eV=[[1.5 * te]],
        eedf=maxwellian_eedf(te),
        gas_pressure_Pa=[[0.5]],
        gas_temperature_K=[[300.0]],
        voltage_V=[[-300.0]],
        current_A=[[1.0]],
        absorbed_power_W=[[250.0]],
        uncertainty={"electron_density_m3": [[1.0e14]]},
        applicability={"status": "demo_only", "validated_domain": None},
        provenance={
            "producer": "pvdplasmatwin",
            "producer_version": __version__,
            "created_utc": created,
            "model": "demo_only_no_discharge_solver",
            "assumptions": [
                "Synthetic placeholder used to exercise the PlasmaState v0.1 contract; not a physical discharge calculation."
            ],
            "data_sources": [],
        },
    )


def cmd_info(args: argparse.Namespace) -> int:
    payload = {
        "package": "pvdplasmatwin",
        "version": __version__,
        "plasma_state_schema": SCHEMA_VERSION,
        "phase": "Phase 0 repository scaffold + contract; Phase 1 pure-Ar global model not yet implemented",
        "phase1_required_species": list(PHASE1_REQUIRED_SPECIES),
        "phase1_optional_species": list(PHASE1_OPTIONAL_SPECIES),
        "arspec_dependency": "none (Phase 1 develops independently)",
    }
    print(json.dumps(payload, ensure_ascii=False, indent=2))
    return 0


def cmd_demo_state(args: argparse.Namespace) -> int:
    state = make_demo_state()
    manifest = save_plasma_state(state, Path(args.output))
    print(json.dumps({"manifest": str(manifest), "summary": state.summary()}, ensure_ascii=False, indent=2))
    return 0


def cmd_validate_state(args: argparse.Namespace) -> int:
    state = load_plasma_state(Path(args.path))
    state.validate()
    print(json.dumps(state.summary(), ensure_ascii=False, indent=2))
    return 0


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="pvdplasmatwin", description="PVDPlasmaTwin CLI")
    sub = parser.add_subparsers(dest="command", required=True)

    p_info = sub.add_parser("info", help="Print package, schema and Phase 1 scope information")
    p_info.set_defaults(func=cmd_info)

    p_demo = sub.add_parser("demo-state", help="Write a synthetic PlasmaState v0.1 demo manifest + NPZ")
    p_demo.add_argument("--output", required=True, help="Manifest path, e.g. out/plasma_state.json")
    p_demo.set_defaults(func=cmd_demo_state)

    p_validate = sub.add_parser("validate-state", help="Load, validate and summarize a PlasmaState manifest")
    p_validate.add_argument("path", help="Path to plasma_state.json")
    p_validate.set_defaults(func=cmd_validate_state)
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        return int(args.func(args))
    except (ValueError, FileNotFoundError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
