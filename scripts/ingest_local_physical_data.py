"""Ingest local-only real physical datasets into standard RateDataset manifests.

Usage:
    python scripts/ingest_local_physical_data.py [--output-dir data_local/rates]

Raw source files live under data_local/sources/ (gitignored) and are verified
against src/pvdplasmatwin/data/manifests/local_physical_sources_v0.1.json
hashes.  Output manifests are also local-only (redistributable=false) and can
be loaded with allow_restricted_local=True.
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SRC = ROOT / "src"
if str(SRC) not in sys.path:
    sys.path.insert(0, str(SRC))

from pvdplasmatwin.data.cu_network import (  # noqa: E402
    build_gudmundsson2022_process_payloads,
    reduced_energy_loss_per_ionization,
    validate_cross_section_formula_rates,
)
from pvdplasmatwin.data import (  # noqa: E402
    build_lumped_excitation_process,
    load_rate_dataset,
    parse_adf04_maxwellian_excitation,
    parse_aladdin_ionization_html,
    parse_ieej_ar_file,
    parse_lxcat_cross_sections,
    processed_payload,
    write_local_rate_dataset,
)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _load_source_manifest() -> dict[str, Any]:
    path = ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "local_physical_sources_v0.1.json"
    return json.loads(path.read_text(encoding="utf-8"))


def _verify_source(source: dict[str, Any]) -> Path:
    path = ROOT / source["local_path"]
    if not path.is_file():
        raise FileNotFoundError(
            f"local physical source {source['source_id']!r} not found at {path}. "
            "Place the licensed raw file there (do not commit); see docs/phase7_physical_data.md."
        )
    actual = _sha256(path)
    if actual != source["sha256"]:
        raise ValueError(
            f"local physical source {source['source_id']!r} sha256 mismatch: "
            f"expected {source['sha256']}, actual {actual}"
        )
    return path


def _source_entry(source: dict[str, Any]) -> dict[str, Any]:
    return {
        "source_id": source["source_id"],
        "version": source.get("access_date", ""),
        "access_date": source.get("access_date"),
        "url": source.get("url"),
        "reference": source.get("reference"),
        "sha256": source["sha256"],
        "notes": source["description"],
    }


def _validity(notes: str) -> dict[str, Any]:
    return {
        "electron_temperature_eV": [0.03, 5.0],
        "notes": notes,
    }


def build_assets(source_root: dict[str, dict[str, Any]], output_dir: Path) -> dict[str, Any]:
    puech_path = _verify_source(source_root["lxcat_puech_ar_complete_20260911"])
    ieej_path = _verify_source(source_root["nifs_ieej_ar_20261224"])
    aladdin_ar1_path = _verify_source(source_root["nifs_aladdin_ar1_ionization_20261224"])
    aladdin_ar2_path = _verify_source(source_root["nifs_aladdin_ar2_ionization_20261224"])
    aladdin_al_path = _verify_source(source_root["nifs_aladdin_al1_ionization_20261230"])
    aladdin_cu_path = _verify_source(source_root["nifs_aladdin_cu1_ionization_20261230"])

    report: dict[str, Any] = {"datasets": {}, "sources": {}}
    for key in (
        "lxcat_puech_ar_complete_20260911",
        "nifs_ieej_ar_20261224",
        "nifs_aladdin_ar1_ionization_20261224",
        "nifs_aladdin_ar2_ionization_20261224",
        "nifs_aladdin_al1_ionization_20261230",
        "nifs_aladdin_cu1_ionization_20261230",
    ):
        src = source_root[key]
        report["sources"][key] = {
            "sha256": src["sha256"],
            "local_path": src["local_path"],
            "url": src.get("url"),
            "reference": src.get("reference"),
            "redistributable": False,
        }

    # --- Puech Ar complete set (LXCat)
    database, puech_processes = parse_lxcat_cross_sections(puech_path.read_text(encoding="utf-8", errors="ignore"))
    puech_elastic = [p for p in puech_processes if p.kind == "elastic_momentum_transfer"]
    puech_ion = [p for p in puech_processes if p.kind == "ionization"]
    puech_exc = [p for p in puech_processes if p.kind == "excitation_lumped"]
    if len(puech_elastic) != 1 or len(puech_ion) != 1 or not puech_exc:
        raise ValueError("unexpected Puech process composition")
    puech_lumped = build_lumped_excitation_process(puech_exc, reference_temperature_eV=3.0)
    puech_payloads = [
        processed_payload(
            puech_elastic[0],
            process_id="ar_elastic_momentum_transfer",
            reaction="e + Ar -> e + Ar (elastic momentum transfer)",
        ),
        dict(puech_lumped),
        processed_payload(
            puech_ion[0],
            process_id="ar_ionization",
            reaction="e + Ar -> Ar+ + 2e",
        ),
    ]
    puech_meta = {
        "source_parser": "pvdplasmatwin.data.external.parse_lxcat_cross_sections",
        "database_header": database,
        "n_parsed_processes": len(puech_processes),
        "n_excitation_group_processes": len(puech_exc),
        "excitation_lumping": puech_lumped["lumping_metadata"],
        "units": {"energy": "eV", "cross_section": "m^2"},
        "local_only": True,
        "raw_source_sha256": source_root["lxcat_puech_ar_complete_20260911"]["sha256"],
    }
    puech_manifest = write_local_rate_dataset(
        output_dir,
        dataset_id="ar_lxcat_puech_20260911",
        description=(
            "LXCat Puech complete Ar cross-section set mapped to solver processes (elastic, lumped excitation, "
            "ionization). Raw Puech data are restricted/local-only; effective lumped excitation energy loss is "
            "rate-weighted at Te=3 eV. Not redistributable."
        ),
        origin="external",
        source_class="literature",
        processes=puech_payloads,
        license_info=source_root["lxcat_puech_ar_complete_20260911"]["license"],
        sources=[_source_entry(source_root["lxcat_puech_ar_complete_20260911"])],
        validity=_validity(
            "Maxwellian rate integration over Puech cross sections (elastic 0-150 eV; excitation/ionization "
            "tables extend to 200 eV). Low-Te floor 0.03 eV is the solver table floor; Maxwell EEDF is an "
            "assumption; lumped excitation uses one effective energy loss (see source_metadata)."
        ),
        species_ids=["Ar", "Ar+"],
        redistributable=False,
        metadata=puech_meta,
    )

    # --- NIFS/IEEJ recommended Ar set
    ieej_processes = parse_ieej_ar_file(ieej_path.read_text(encoding="utf-8", errors="ignore"))
    ieej_elastic = [p for p in ieej_processes if p.kind == "elastic_momentum_transfer"]
    ieej_ion = [p for p in ieej_processes if p.kind == "ionization"]
    ieej_exc = [p for p in ieej_processes if p.kind == "excitation_lumped"]
    if len(ieej_elastic) != 1 or len(ieej_ion) != 1 or not ieej_exc:
        raise ValueError("unexpected IEEJ process composition")
    ieej_lumped = build_lumped_excitation_process(ieej_exc, reference_temperature_eV=3.0)
    ieej_payloads = [
        processed_payload(
            ieej_elastic[0],
            process_id="ar_elastic_momentum_transfer",
            reaction="e + Ar -> e + Ar (elastic momentum transfer)",
        ),
        dict(ieej_lumped),
        processed_payload(
            ieej_ion[0],
            process_id="ar_ionization",
            reaction="e + Ar -> Ar+ + 2e",
        ),
    ]
    ieej_meta = {
        "source_parser": "pvdplasmatwin.data.external.parse_ieej_ar_file",
        "n_parsed_processes": len(ieej_processes),
        "n_excitation_group_processes": len(ieej_exc),
        "excitation_lumping": ieej_lumped["lumping_metadata"],
        "units": {"energy": "eV", "cross_section": "m^2 (converted from 10^-16 cm^2)"},
        "local_only": True,
        "raw_source_sha256": source_root["nifs_ieej_ar_20261224"]["sha256"],
    }
    ieej_manifest = write_local_rate_dataset(
        output_dir,
        dataset_id="ar_nifs_ieej_20261224",
        description=(
            "NIFS/IEEJ recommended Ar electron collision cross-section set (elastic, 6 excitation groups lumped, "
            "ionization). Real evaluated/public dataset kept local-only pending redistribution review; effective "
            "lumped excitation energy loss rate-weighted at Te=3 eV."
        ),
        origin="external",
        source_class="evaluated",
        processes=ieej_payloads,
        license_info=source_root["nifs_ieej_ar_20261224"]["license"],
        sources=[_source_entry(source_root["nifs_ieej_ar_20261224"])],
        validity=_validity(
            "Maxwellian rate integration over IEEJ cross sections tabulated on 0-120 eV (elastic to 100 eV); "
            "tail above table is negligible at Te<=5 eV (EEDF grid extends to 30 Te). Low-Te floor 0.03 eV is "
            "the solver table floor; Maxwell EEDF and lumped excitation effective loss are model assumptions."
        ),
        species_ids=["Ar", "Ar+"],
        redistributable=False,
        metadata=ieej_meta,
    )

    # --- ALADDIN Ar I and Ar II ionization benchmarks
    ar1 = parse_aladdin_ionization_html(aladdin_ar1_path.read_text(encoding="utf-8", errors="ignore"))
    ar2 = parse_aladdin_ionization_html(aladdin_ar2_path.read_text(encoding="utf-8", errors="ignore"))
    ar1_manifest = write_local_rate_dataset(
        output_dir,
        dataset_id="ar_ionization_nifs_aladdin_20261224",
        description=(
            "NIFS ALADDIN evaluated Ar I ground-state electron-impact ionization cross section (BELFAST). "
            "Local-only dataset used as an independent ionization-rate benchmark."
        ),
        origin="external",
        source_class="evaluated",
        processes=[
            processed_payload(
                ar1,
                process_id="ar_ionization",
                reaction="e + Ar -> Ar+ + 2e (ALADDIN BELFAST evaluation)",
            )
        ],
        license_info=source_root["nifs_aladdin_ar1_ionization_20261224"]["license"],
        sources=[_source_entry(source_root["nifs_aladdin_ar1_ionization_20261224"])],
        validity=_validity(
            "Maxwellian rate integration over ALADDIN Ar I ionization table (15.8 eV to 1 MeV; duplicate "
            "threshold rows averaged on parse). Local-only benchmark; not used as default solver asset."
        ),
        species_ids=["Ar", "Ar+"],
        redistributable=False,
        metadata={"source_parser": "parse_aladdin_ionization_html", "process_metadata": ar1.metadata, "local_only": True},
    )
    ar2_manifest = write_local_rate_dataset(
        output_dir,
        dataset_id="ar_plus_ionization_nifs_aladdin_20261224",
        description=(
            "NIFS ALADDIN evaluated Ar II ground-state electron-impact ionization cross section (BELFAST). "
            "Local-only dataset used as an independent ionization-rate benchmark."
        ),
        origin="external",
        source_class="evaluated",
        processes=[
            processed_payload(
                ar2,
                process_id="ar_plus_ionization",
                reaction="e + Ar+ -> Ar2+ + 2e (ALADDIN BELFAST evaluation)",
            )
        ],
        license_info=source_root["nifs_aladdin_ar2_ionization_20261224"]["license"],
        sources=[_source_entry(source_root["nifs_aladdin_ar2_ionization_20261224"])],
        validity=_validity(
            "Maxwellian rate integration over ALADDIN Ar II ionization table (27.40 eV to 1 MeV). "
            "Local-only benchmark; Ar II species is not tracked by the current solver."
        ),
        species_ids=["Ar+"],
        redistributable=False,
        metadata={"source_parser": "parse_aladdin_ionization_html", "process_metadata": ar2.metadata, "local_only": True},
    )

    # --- ALADDIN Al I and Cu I ionization for Ar-Al/Cu model
    al1 = parse_aladdin_ionization_html(aladdin_al_path.read_text(encoding="utf-8", errors="ignore"))
    cu1 = parse_aladdin_ionization_html(aladdin_cu_path.read_text(encoding="utf-8", errors="ignore"))
    metal_payloads = [
        processed_payload(
            al1,
            process_id="al_ionization",
            reaction="e + Al -> Al+ + 2e (ALADDIN BELFAST evaluation)",
        ),
        processed_payload(
            cu1,
            process_id="cu_ionization",
            reaction="e + Cu -> Cu+ + 2e (ALADDIN LOTZ evaluation)",
        ),
    ]
    metal_meta = {
        "source_parser": "parse_aladdin_ionization_html",
        "process_metadata": {"al_ionization": al1.metadata, "cu_ionization": cu1.metadata},
        "units": {"energy": "eV", "cross_section": "m^2 (converted from cm^2)"},
        "local_only": True,
        "raw_source_sha256": {
            "al": source_root["nifs_aladdin_al1_ionization_20261230"]["sha256"],
            "cu": source_root["nifs_aladdin_cu1_ionization_20261230"]["sha256"],
        },
        "threshold_note": (
            "ALADDIN table thresholds (Al 6.0 eV, Cu 7.73 eV) are used directly; NIST ASD ionization energies "
            "are 5.9858 and 7.7264 eV respectively (difference <0.03%)."
        ),
    }
    metal_manifest = write_local_rate_dataset(
        output_dir,
        dataset_id="ar_metal_nifs_aladdin_20261230",
        description=(
            "NIFS ALADDIN evaluated Al I (BELFAST) and Cu I (LOTZ) electron-impact ionization cross sections. "
            "Local-only real dataset for Ar-Al/Cu DCMS and HiPIMS calculations; target sputter/SEE closures remain "
            "separate effective parameters."
        ),
        origin="external",
        source_class="evaluated",
        processes=metal_payloads,
        license_info=source_root["nifs_aladdin_al1_ionization_20261230"]["license"],
        sources=[
            _source_entry(source_root["nifs_aladdin_al1_ionization_20261230"]),
            _source_entry(source_root["nifs_aladdin_cu1_ionization_20261230"]),
        ],
        validity=_validity(
            "Maxwellian rate integration over ALADDIN Al/Cu ionization tables (6.0/7.73 eV to 1 MeV; "
            "duplicate threshold rows averaged on parse). Local-only; no redistribution."
        ),
        species_ids=["Al", "Al+", "Cu", "Cu+"],
        redistributable=False,
        metadata=metal_meta,
    )

    manifests = {
        "ar_lxcat_puech_20260911": puech_manifest,
        "ar_nifs_ieej_20261224": ieej_manifest,
        "ar_ionization_nifs_aladdin_20261224": ar1_manifest,
        "ar_plus_ionization_nifs_aladdin_20261224": ar2_manifest,
        "ar_metal_nifs_aladdin_20261230": metal_manifest,
    }
    extension_manifests: dict[str, Path] = {}
    al_adas = source_root.get("open_adas_al1_ic_dw_20261231")
    cu_adas = source_root.get("open_adas_cu1_ls_copmm_20261231")
    if al_adas is not None and cu_adas is not None:
        al_adas_path = ROOT / al_adas["local_path"]
        cu_adas_path = ROOT / cu_adas["local_path"]
        if al_adas_path.is_file() and cu_adas_path.is_file():
            if _sha256(al_adas_path) != al_adas["sha256"] or _sha256(cu_adas_path) != cu_adas["sha256"]:
                raise ValueError("OPEN-ADAS raw file sha256 mismatch")
            report["sources"][al_adas["source_id"]] = {
                "sha256": al_adas["sha256"],
                "local_path": al_adas["local_path"],
                "url": al_adas.get("url"),
                "reference": al_adas.get("reference"),
                "redistributable": False,
            }
            report["sources"][cu_adas["source_id"]] = {
                "sha256": cu_adas["sha256"],
                "local_path": cu_adas["local_path"],
                "url": cu_adas.get("url"),
                "reference": cu_adas.get("reference"),
                "redistributable": False,
            }
            al_exc = parse_adf04_maxwellian_excitation(
                al_adas_path.read_text(encoding="latin-1"),
                process_id="al_excitation_lumped",
                reaction="e + Al -> e + Al* (ADF04 ground-term lumped excitation; direct Maxwellian rate table)",
            )
            cu_exc = parse_adf04_maxwellian_excitation(
                cu_adas_path.read_text(encoding="latin-1"),
                process_id="cu_excitation_lumped",
                reaction="e + Cu -> e + Cu* (ADF04 ground-term lumped excitation; direct Maxwellian rate table)",
            )
            for element, exc, ion_payload, adas_src, adas_path in (
                ("Al", al_exc, metal_payloads[0], al_adas, al_adas_path),
                ("Cu", cu_exc, metal_payloads[1], cu_adas, cu_adas_path),
            ):
                dataset_id = f"ar_metal_{element.lower()}_real_20261231"
                combined_license = {
                    "name": (
                        f"Local-only combination of NIFS ALADDIN {element} I ionization and OPEN-ADAS "
                        "ADF04 excitation data (personal research use; no redistribution)"
                    ),
                    "redistributable": False,
                    "sources": [
                        source_root["nifs_aladdin_al1_ionization_20261230" if element == "Al" else "nifs_aladdin_cu1_ionization_20261230"]["license"],
                        adas_src["license"],
                    ],
                }
                ext_manifest = write_local_rate_dataset(
                    output_dir,
                    dataset_id=dataset_id,
                    description=(
                        f"{element} real local-only dataset: NIFS ALADDIN {element} I electron-impact ionization cross section "
                        f"(BELFAST/LOTZ) plus OPEN-ADAS ADF04 ground-term electron-impact excitation converted to a direct "
                        f"Maxwellian rate table. Ionization uses energy-resolved EEDF integration; excitation uses the independent "
                        f"ADF04 effective-collision-strength path. Not redistributable."
                    ),
                    origin="external",
                    source_class="evaluated",
                    processes=[
                        ion_payload,
                        {
                            "process_id": exc["process_id"],
                            "kind": exc["kind"],
                            "reaction": exc["reaction"],
                            "threshold_eV": exc["threshold_eV"],
                            "energy_loss_eV": exc["energy_loss_eV"],
                            "energy_loss_rule": exc["energy_loss_rule"],
                            "interpolation": exc["interpolation"],
                            "rate_model": exc["rate_model"],
                            "energy_eV": exc["energy_eV"],
                            "cross_section_m2": exc["cross_section_m2"],
                            "maxwellian_temperature_eV": exc["maxwellian_temperature_eV"],
                            "maxwellian_rate_m3_s": exc["maxwellian_rate_m3_s"],
                            "maxwellian_energy_loss_eV": exc["maxwellian_energy_loss_eV"],
                            "source_metadata": exc["adf04_metadata"],
                        },
                    ],
                    license_info=combined_license,
                    sources=[
                        _source_entry(source_root["nifs_aladdin_al1_ionization_20261230" if element == "Al" else "nifs_aladdin_cu1_ionization_20261230"]),
                        _source_entry(adas_src),
                    ],
                    validity={
                        "electron_temperature_eV": [0.05, 5.0],
                        "notes": (
                            "Ionization from ALADDIN cross section (6.0/7.73 eV to 1 MeV, EEDF integration); "
                            "ADF04 excitation rate table spans 0.05-15 eV (source Upsilon temperature grid 100 K-2e6 K for Al, "
                            "500 K-5e5 K for Cu). Maxwell EEDF and ground-term lumped excitation are model assumptions."
                        ),
                    },
                    species_ids=[f"{element}", f"{element}+"],
                    redistributable=False,
                    metadata={
                        "source_parser": "parse_adf04_maxwellian_excitation + parse_aladdin_ionization_html",
                        "ionization_parser": "parse_aladdin_ionization_html",
                        "excitation_parser": "parse_adf04_maxwellian_excitation",
                        "excitation_adf04": exc["adf04_metadata"],
                        "ionization_process_id": ion_payload["process_id"],
                        "excitation_process_id": exc["process_id"],
                        "local_only": True,
                        "raw_source_sha256": {
                            "aladdin": source_root["nifs_aladdin_al1_ionization_20261230" if element == "Al" else "nifs_aladdin_cu1_ionization_20261230"]["sha256"],
                            "open_adas": adas_src["sha256"],
                        },
                    },
                )
                extension_manifests[dataset_id] = ext_manifest

    gud_src = source_root.get("gudmundsson2022_cu_irm")
    bog_src = source_root.get("bogaerts1998_cu_cr")
    if gud_src is not None and bog_src is not None:
        gud_pdf = ROOT / gud_src["local_path"]
        gud_table_path = ROOT / gud_src["table_json_path"]
        bog_pdf = ROOT / bog_src["local_path"]
        bog_levels_path = ROOT / bog_src["levels_json_path"]
        if gud_pdf.is_file() and gud_table_path.is_file() and bog_pdf.is_file() and bog_levels_path.is_file():
            if _sha256(gud_pdf) != gud_src["sha256"] or _sha256(bog_pdf) != bog_src["sha256"]:
                raise ValueError("Gudmundsson/Bogaerts local PDF sha256 mismatch")
            if _sha256(gud_table_path) != gud_src["table_json_sha256"] or _sha256(bog_levels_path) != bog_src["levels_json_sha256"]:
                raise ValueError("Gudmundsson/Bogaerts local extracted JSON sha256 mismatch")
            table_payload = json.loads(gud_table_path.read_text(encoding="utf-8"))
            levels_payload = json.loads(bog_levels_path.read_text(encoding="utf-8"))
            temperatures = np.geomspace(0.05, 15.0, 301)
            process_payloads, network_meta = build_gudmundsson2022_process_payloads(table_payload, temperatures)
            cross_check = validate_cross_section_formula_rates(table_payload)
            network_meta["level_scheme"] = levels_payload
            network_meta["cross_section_formula_check"] = cross_check
            network_meta["raw_source_sha256"] = {
                "gudmundsson2022_pdf": gud_src["sha256"],
                "gudmundsson2022_table1_json": gud_src["table_json_sha256"],
                "bogaerts1998_pdf": bog_src["sha256"],
                "bogaerts1998_levels_json": bog_src["levels_json_sha256"],
            }
            combined_license = {
                "name": (
                    "Local-only reduced Cu collision network derived from open-access Gudmundsson et al. 2022 "
                    "(CC BY-NC-ND) Table 1 and Bogaerts et al. 1998 level scheme (local PDF); not redistributable"
                ),
                "redistributable": False,
                "sources": [
                    {
                        "name": "Gudmundsson et al. 2022, Surf. Coat. Technol. 442, 128189 (CC BY-NC-ND 4.0)",
                        "doi": "10.1016/j.surfcoat.2022.128189",
                        "redistributable": False,
                    },
                    {
                        "name": "Bogaerts, Gijbels & Carman 1998, Spectrochim. Acta B 53, 1679-1703 (local PDF)",
                        "doi": "10.1016/S0584-8547(98)00201-8",
                        "redistributable": False,
                    },
                ],
            }
            gud_manifest = write_local_rate_dataset(
                output_dir,
                dataset_id="ar_metal_cu_gudmundsson2022_reduced",
                description=(
                    "Cu local-only reduced collision dataset from Gudmundsson 2022 Table 1 cold-electron fits: "
                    "low-level excitations (2D5/2 1.39 eV, 2D3/2 1.64 eV, 2P 3.79/3.81 eV combined), ground "
                    "ionization (fit to Freund 1990 measurements), metastable stepwise-ionization channels, and "
                    "lumped excitation/stepwise tables for the 10-state IRM. Not redistributable."
                ),
                origin="external",
                source_class="literature",
                processes=process_payloads,
                license_info=combined_license,
                sources=[
                    _source_entry(gud_src),
                    _source_entry(bog_src),
                ],
                validity={
                    "electron_temperature_eV": [1.0, 7.0],
                    "published_fit_range_eV": [1.0, 7.0],
                    "table_grid_eV": [0.05, 15.0],
                    "extrapolation_grid_eV": [0.05, 15.0],
                    "notes": (
                        "Table 1 cold-electron fits are stated for Te=1-7 eV and that is the effective validity "
                        "range. Tables are evaluated on a 0.05-15 eV numerical grid only so the solver can "
                        "interpolate smoothly; values outside 1-7 eV are extrapolation and are explicitly "
                        "flagged as outside validity, not as evaluated data. Maxwellian EEDF is assumed. "
                        "Individual metastable stepwise-ionization processes are stored for network/benchmark "
                        "use; the 10-state IRM consumes the lumped excitation table and ground ionization."
                    ),
                },
                species_ids=["Cu", "Cu+"],
                redistributable=False,
                metadata=network_meta,
            )
            extension_manifests["ar_metal_cu_gudmundsson2022_reduced"] = gud_manifest
            report["cu_network_validation"] = {
                "cross_section_formula_check": cross_check,
                "energy_loss_per_ionization": [
                    reduced_energy_loss_per_ionization(table_payload, te) for te in (1.0, 2.0, 3.0, 5.0, 7.0)
                ],
                "process_ids": [payload["process_id"] for payload in process_payloads],
                "raw_source_sha256": network_meta["raw_source_sha256"],
            }
            report["sources"][gud_src["source_id"]] = {
                "sha256": gud_src["sha256"],
                "local_path": gud_src["local_path"],
                "url": gud_src.get("url"),
                "reference": gud_src.get("reference"),
                "redistributable": False,
            }
            report["sources"][bog_src["source_id"]] = {
                "sha256": bog_src["sha256"],
                "local_path": bog_src["local_path"],
                "url": bog_src.get("url"),
                "reference": bog_src.get("reference"),
                "redistributable": False,
            }
    if extension_manifests:
        report["extension_datasets"] = {}
        for dataset_id, path in extension_manifests.items():
            dataset = load_rate_dataset(path, allow_restricted_local=True)
            rates = dataset.maxwellian_rate_coefficients(3.0, n_points=500)
            report["extension_datasets"][dataset_id] = {
                "manifest_path": str(path.relative_to(ROOT).as_posix()),
                "dataset_id": dataset.dataset_id,
                "origin": dataset.origin,
                "source_class": dataset.source_class,
                "redistributable": dataset.redistributable,
                "license": dict(dataset.license),
                "process_ids": sorted(dataset.processes),
                "process_rate_models": {pid: proc.rate_model for pid, proc in dataset.processes.items()},
                "process_thresholds_eV": {pid: proc.threshold_eV for pid, proc in dataset.processes.items()},
                "process_energy_loss_eV": {pid: proc.energy_loss_eV for pid, proc in dataset.processes.items()},
                "rates_at_Te_3eV_m3_s": {pid: float(value) for pid, value in rates.items()},
                "manifest_sha256": _sha256(path),
                "validity": dict(dataset.validity),
            }
    # Optional local-only Al SEE target from digitized Marcak 2015 anchors.
    mar = source_root.get("marcak2015_al_see_pdf")
    if mar is not None and mar.get("digitized_path"):
        dig_path = ROOT / mar["digitized_path"]
        pdf_path = ROOT / mar["local_path"]
        if dig_path.is_file() and pdf_path.is_file():
            if _sha256(dig_path) != mar.get("digitized_sha256") or _sha256(pdf_path) != mar["sha256"]:
                raise ValueError("Marcak 2015 local PDF or digitized JSON sha256 mismatch")
            digitized = json.loads(dig_path.read_text(encoding="utf-8"))
            lit = json.loads(
                (ROOT / "src" / "pvdplasmatwin" / "data" / "manifests" / "ar_al_cu_literature_targets_v0.1.json").read_text(encoding="utf-8")
            )
            target = dict(lit["targets"]["Al"])
            points = digitized["points"]
            target.update(
                {
                    "see_model": "table",
                    "see_table_energy_eV": [float(p["energy_eV"]) for p in points],
                    "see_table_yield": [float(p["gamma"]) for p in points],
                    "gamma_see_threshold_eV": 0.0,
                    "gamma_see_reference_energy_eV": float(points[0]["energy_eV"]),
                    "gamma_see_ref": float(points[0]["gamma"]),
                    "gamma_see_max": 0.3,
                    "see_projectile_species": "Ar+",
                    "self_see_yield_ratio": None,
                    "self_see_note": "Al+->Al SEE not measured in Marcak 2015 (Ar+ beam only); equal-yield assumption is flagged unless explicit self_see_yield_ratio is supplied.",
                    "see_fit_note": (
                        "Local-only coarse digitization of Marcak et al. 2015 Fig.2(c) clean Al (400-1800 eV; ~25% stated error; "
                        "Ei<250 eV excluded due oscillations). Linear interpolation/clamped endpoints; not Al2O3 and not a full curve."
                    ),
                    "origin": "external",
                    "source_class": "experimental",
                    "notes": (
                        "Al target: literature sputter/self-sputter fits (CC BY 4.0) + local-only experimental Ar+ SEE anchors "
                        "digitized from Marcak 2015 (AIP archive PDF; no redistribution)."
                    ),
                }
            )
            target_manifest = {
                "manifest_version": "0.1.0",
                "dataset_id": "ar_al_marcak2015_see_target_v0.1",
                "description": (
                    "LOCAL-ONLY Al target closure with experimental Ar+ SEE anchor points digitized from Marcak et al. 2015 "
                    "Fig.2(c), plus literature sputter fits. PDF and digitization remain in gitignored data_local/."
                ),
                "origin": "external",
                "source_class": "experimental",
                "redistributable": False,
                "license": {
                    "name": "Local research digitization of AIP-archived paper figure; not redistributable",
                    "redistributable": False,
                    "notes": "Marcak et al. 2015, Rev. Sci. Instrum. 86, 106102, DOI 10.1063/1.4932309; AIP copyright; local-only.",
                },
                "sources": [
                    {"source_id": "literature-target-fits", "doi": "10.1088/1361-6595/abb7bd", "notes": "Al sputter fits, CC BY 4.0"},
                    {
                        "source_id": "marcak2015-al-see-digitized",
                        "doi": "10.1063/1.4932309",
                        "url": mar.get("url"),
                        "pdf_sha256": mar["sha256"],
                        "digitized_sha256": mar["digitized_sha256"],
                        "notes": "Local-only Fig.2(c) digitization; ~25% error; 400-1800 eV used.",
                    },
                ],
                "targets": {"Al": target},
            }
            target_out = output_dir / "ar_al_marcak2015_see_target_v0.1.manifest.json"
            target_out.write_text(json.dumps(target_manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
            report["extension_targets"] = {
                "ar_al_marcak2015_see_target_v0.1": {
                    "manifest_path": str(target_out.relative_to(ROOT).as_posix()),
                    "manifest_sha256": _sha256(target_out),
                    "license": target_manifest["license"],
                }
            }

    for dataset_id, path in manifests.items():
        dataset = load_rate_dataset(path, allow_restricted_local=True)
        rates = dataset.maxwellian_rate_coefficients(3.0, n_points=500)
        report["datasets"][dataset_id] = {
            "manifest_path": str(path.relative_to(ROOT).as_posix()),
            "dataset_id": dataset.dataset_id,
            "origin": dataset.origin,
            "source_class": dataset.source_class,
            "redistributable": dataset.redistributable,
            "license": dict(dataset.license),
            "process_ids": sorted(dataset.processes),
            "process_thresholds_eV": {pid: proc.threshold_eV for pid, proc in dataset.processes.items()},
            "process_energy_loss_eV": {pid: proc.energy_loss_eV for pid, proc in dataset.processes.items()},
            "rates_at_Te_3eV_m3_s": {pid: float(value) for pid, value in rates.items()},
            "manifest_sha256": _sha256(path),
            "validity": dict(dataset.validity),
        }
    report["ingested"] = {
        "identity": "real_external_local_only",
        "status": "acquired_callable_local",
        "note": (
            "These datasets are real external physical datasets ingested locally from data_local/ with verified "
            "hashes. They are not redistributable and remain outside version control."
        ),
    }
    return report


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", default="data_local/rates")
    parser.add_argument("--report-out", default="data_local/ingest_report_phase7.json")
    args = parser.parse_args(argv)
    manifest = _load_source_manifest()
    sources = {entry["source_id"]: entry for entry in manifest["sources"]}
    output_dir = (ROOT / args.output_dir).resolve()
    report = build_assets(sources, output_dir)
    report_path = (ROOT / args.report_out).resolve()
    report_path.parent.mkdir(parents=True, exist_ok=True)
    with report_path.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(json.dumps(report, ensure_ascii=False, indent=2) + "\n")
    print(json.dumps({"output_dir": str(output_dir), "report": str(report_path), "datasets": sorted(report["datasets"])}, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
