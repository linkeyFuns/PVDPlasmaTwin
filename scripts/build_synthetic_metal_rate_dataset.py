"""Regenerate the built-in synthetic Al/Cu ionization rate benchmark dataset.

Synthetic analytic cross-section shapes exercise the Phase 2 Ar-metal global
model and data pipeline.  They are NOT evaluated Al/Cu collision data and must
not be used for physical predictions; real metal cross sections must be
ingested locally under data_local/ with provenance.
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

DATASET_ID = "ar_metal_synthetic_rate_benchmark_v0.1"
MANIFEST_NAME = f"{DATASET_ID}.manifest.json"
DATA_NAME = f"{DATASET_ID}.data.json"


def _write_json_lf(path: Path, payload: dict) -> None:
    with path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(json.dumps(payload, ensure_ascii=False, indent=2) + "\n")


def _sig(values: np.ndarray, digits: int = 12) -> list[float]:
    return [float(f"{float(v):.{digits}g}") for v in values]


def build_payload() -> dict:
    processes = []
    for process_id, element, threshold, scale in (
        ("al_ionization", "Al", 5.99, 2.0e-20),
        ("cu_ionization", "Cu", 7.73, 2.5e-20),
    ):
        energy = np.linspace(threshold, 200.0, 160)
        sigma = scale * (1.0 - threshold / energy)
        processes.append(
            {
                "process_id": process_id,
                "kind": "ionization",
                "reaction": f"e + {element} -> {element}+ + 2e (synthetic benchmark)",
                "threshold_eV": threshold,
                "energy_loss_eV": threshold,
                "energy_loss_rule": "constant",
                "interpolation": "log_log",
                "energy_eV": _sig(energy),
                "cross_section_m2": _sig(sigma),
            }
        )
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
    _write_json_lf(data_path, build_payload())
    digest = hashlib.sha256(data_path.read_bytes()).hexdigest()

    manifest = {
        "manifest_version": RATE_MANIFEST_VERSION,
        "dataset_id": DATASET_ID,
        "description": (
            "Synthetic Al/Cu electron-impact ionization benchmark dataset with simple analytic "
            "cross-section shapes. For Phase 2 numerical tests only; not evaluated metal collision data."
        ),
        "origin": "synthetic",
        "redistributable": True,
        "license": {
            "name": "synthetic-internal",
            "redistributable": True,
            "notes": "Generated in-repository by scripts/build_synthetic_metal_rate_dataset.py; not physical data.",
        },
        "species_ids": ["Al", "Al+", "Cu", "Cu+"],
        "validity": {
            "electron_temperature_eV": [1.0, 5.0],
            "notes": "Synthetic demonstration domain only; outside this range any evaluation is numerical extrapolation.",
        },
        "sources": [
            {
                "source_id": "pvdplasmatwin-builtin-synthetic-metal",
                "version": "0.1",
                "access_date": "2026-12-30",
                "notes": "Synthetic analytic shapes with physically motivated first-ionization thresholds; no external atomic data are bundled.",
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
