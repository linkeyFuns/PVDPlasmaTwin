"""Regenerate the built-in synthetic Ar rate benchmark dataset.

The bundled dataset is intentionally synthetic (simple analytic cross-section
shapes) and exists only to exercise the W1 rate-data pipeline and integrator in
public CI.  It is NOT evaluated Ar collision data and must not be used for
physical predictions.  Replace it with a local data_local/ ingest of properly
licensed tables for physics work.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import sys

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
PYTHON_SRC = ROOT / "src"
if str(PYTHON_SRC) not in sys.path:
    sys.path.insert(0, str(PYTHON_SRC))

from pvdplasmatwin.data.rates import RATE_DATA_VERSION, RATE_MANIFEST_VERSION  # noqa: E402

DATASET_ID = "ar_synthetic_rate_benchmark_v0.1"
MANIFEST_NAME = f"{DATASET_ID}.manifest.json"
DATA_NAME = f"{DATASET_ID}.data.json"


def _write_json_lf(path: Path, payload: dict) -> None:
    """Write deterministic LF JSON so sha256 matches repository-normalised bytes."""
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(json.dumps(payload, ensure_ascii=False, indent=2) + "\n")


def _sig(values: np.ndarray, digits: int = 12) -> list[float]:
    return [float(f"{float(v):.{digits}g}") for v in values]


def build_payload() -> dict:
    e_elastic = np.geomspace(1.0e-2, 200.0, 160)
    sigma_elastic = 1.0e-19 / (1.0 + e_elastic / 10.0)

    e_exc = np.linspace(11.55, 200.0, 160)
    sigma_exc = 1.2e-20 * (1.0 - 11.55 / e_exc)

    e_ion = np.linspace(15.76, 200.0, 160)
    sigma_ion = 3.0e-20 * (1.0 - 15.76 / e_ion)

    processes = [
        {
            "process_id": "ar_elastic_momentum_transfer",
            "kind": "elastic_momentum_transfer",
            "reaction": "e + Ar -> e + Ar (momentum transfer; synthetic benchmark)",
            "threshold_eV": 0.0,
            "energy_loss_eV": 0.0,
            "energy_loss_rule": "elastic_mass_ratio",
            "interpolation": "log_log",
            "energy_eV": _sig(e_elastic),
            "cross_section_m2": _sig(sigma_elastic),
        },
        {
            "process_id": "ar_excitation_lumped",
            "kind": "excitation_lumped",
            "reaction": "e + Ar -> e + Ar* (lumped excitation; synthetic benchmark)",
            "threshold_eV": 11.55,
            "energy_loss_eV": 11.55,
            "energy_loss_rule": "constant",
            "interpolation": "log_log",
            "energy_eV": _sig(e_exc),
            "cross_section_m2": _sig(sigma_exc),
        },
        {
            "process_id": "ar_ionization",
            "kind": "ionization",
            "reaction": "e + Ar -> Ar+ + 2e (synthetic benchmark)",
            "threshold_eV": 15.76,
            "energy_loss_eV": 15.76,
            "energy_loss_rule": "constant",
            "interpolation": "log_log",
            "energy_eV": _sig(e_ion),
            "cross_section_m2": _sig(sigma_ion),
        },
    ]
    return {
        "data_version": RATE_DATA_VERSION,
        "dataset_id": DATASET_ID,
        "processes": processes,
    }


def main() -> int:
    manifests_dir = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests"
    rates_dir = ROOT / "src" / "pvdplasmatwin" / "data" / "rates"
    manifests_dir.mkdir(parents=True, exist_ok=True)
    rates_dir.mkdir(parents=True, exist_ok=True)

    data_path = rates_dir / DATA_NAME
    data_payload = build_payload()
    _write_json_lf(data_path, data_payload)
    digest = hashlib.sha256(data_path.read_bytes()).hexdigest()

    manifest = {
        "manifest_version": RATE_MANIFEST_VERSION,
        "dataset_id": DATASET_ID,
        "description": (
            "Synthetic Ar electron-impact benchmark dataset with simple analytic cross-section shapes. "
            "For contract/numerical tests only; not evaluated Ar collision data."
        ),
        "origin": "synthetic",
        "redistributable": True,
        "license": {
            "name": "synthetic-internal",
            "redistributable": True,
            "notes": "Generated in-repository by scripts/build_synthetic_rate_dataset.py; not physical data.",
        },
        "species_ids": ["Ar", "Ar+"],
        "validity": {
            "electron_temperature_eV": [1.0, 5.0],
            "notes": "Synthetic demonstration domain only; outside this range any evaluation is numerical extrapolation.",
        },
        "sources": [
            {
                "source_id": "pvdplasmatwin-builtin-synthetic",
                "version": "0.1",
                "access_date": "2026-12-30",
                "notes": "Synthetic analytic shapes; see docs/rate_data.md. No external atomic data are bundled.",
            }
        ],
        "files": [
            {
                "path": f"../rates/{DATA_NAME}",
                "sha256": digest,
                "kind": "rate_data",
                "redistributable": True,
            }
        ],
    }
    manifest_path = manifests_dir / MANIFEST_NAME
    _write_json_lf(manifest_path, manifest)
    print(f"wrote {data_path.relative_to(ROOT)} sha256={digest}")
    print(f"wrote {manifest_path.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
