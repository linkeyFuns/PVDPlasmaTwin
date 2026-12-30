"""Command-line entry points for repository and PlasmaState checks."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import sys

from pvdplasmatwin import __version__
from pvdplasmatwin.data import (
    RATE_DATA_VERSION,
    RATE_MANIFEST_VERSION,
    ingest_rate_dataset,
    load_bundled_synthetic_dataset,
    load_rate_dataset,
    sha256_file,
)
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
        "rate_manifest_version": RATE_MANIFEST_VERSION,
        "rate_data_version": RATE_DATA_VERSION,
        "phase": "Phase 1 W1-W3 complete (rate data, global-model core, steady/transient solvers); W4-W5 export/UI/validation pending",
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


def cmd_rates(args: argparse.Namespace) -> int:
    dataset = (
        load_rate_dataset(args.manifest, allow_restricted_local=args.allow_restricted_local)
        if args.manifest
        else load_bundled_synthetic_dataset()
    )
    te_values = [float(value) for value in args.te]
    payload = {
        "dataset_id": dataset.dataset_id,
        "origin": dataset.origin,
        "redistributable": dataset.redistributable,
        "manifest_path": str(dataset.manifest_path) if dataset.manifest_path else None,
        "species_ids": list(dataset.species_ids),
        "validity": dict(dataset.validity),
        "processes": [
            {
                "process_id": proc.process_id,
                "kind": proc.kind,
                "reaction": proc.reaction,
                "threshold_eV": proc.threshold_eV,
                "energy_loss_eV": proc.energy_loss_eV,
                "energy_loss_rule": proc.energy_loss_rule,
                "n_points": int(proc.energy_eV.size),
            }
            for proc in dataset.processes.values()
        ],
        "maxwellian_rate_coefficients_m3_s": {
            f"{te:g}": dataset.maxwellian_rate_coefficients(te, n_points=args.n_points)
            for te in te_values
        },
    }
    print(json.dumps(payload, ensure_ascii=False, indent=2))
    return 0


def cmd_ingest_rates(args: argparse.Namespace) -> int:
    manifest = ingest_rate_dataset(
        args.spec,
        args.output_dir,
        enforce_restricted_location=not args.allow_restricted_elsewhere,
    )
    dataset = load_rate_dataset(manifest, allow_restricted_local=True)
    print(
        json.dumps(
            {
                "manifest": str(manifest),
                "manifest_sha256": sha256_file(manifest),
                "dataset_id": dataset.dataset_id,
                "origin": dataset.origin,
                "redistributable": dataset.redistributable,
                "process_ids": list(dataset.processes),
            },
            ensure_ascii=False,
            indent=2,
        )
    )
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

    p_rates = sub.add_parser("rates", help="Inspect a rate dataset and compute Maxwellian rate coefficients")
    p_rates.add_argument("--manifest", default=None, help="Rate manifest JSON (default: built-in synthetic benchmark)")
    p_rates.add_argument("--te", nargs="+", type=float, default=[2.0, 3.0, 4.0], help="Electron temperatures in eV")
    p_rates.add_argument("--n-points", type=int, default=600, help="Number of EEDF grid points")
    p_rates.add_argument(
        "--allow-restricted-local",
        action="store_true",
        help="Allow loading a non-redistributable manifest from data_local/",
    )
    p_rates.set_defaults(func=cmd_rates)

    p_ingest = sub.add_parser("ingest-rates", help="Build a local rate dataset manifest from an ingest spec + CSVs")
    p_ingest.add_argument("--spec", required=True, help="Path to local ingest spec JSON")
    p_ingest.add_argument("--output-dir", required=True, help="Output directory (use data_local/ for restricted data)")
    p_ingest.add_argument(
        "--allow-restricted-elsewhere",
        action="store_true",
        help="Explicitly allow non-redistributable output outside a data_local/ directory",
    )
    p_ingest.set_defaults(func=cmd_ingest_rates)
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
