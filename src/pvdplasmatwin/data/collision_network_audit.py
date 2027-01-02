"""Audit of collision-network coverage and explicit data gaps for HiPIMS IRM runs.

The audit never invents rates.  It classifies what is present in the loaded
rate datasets, what is available only through the offline reduced Cu network,
and what remains an explicit blocker for the 10-state IRM.
"""

from __future__ import annotations

from typing import Any, Mapping


def _kinds(dataset: Any) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    processes = getattr(dataset, "processes", {}) or {}
    items = processes.items() if isinstance(processes, Mapping) else ((p.process_id, p) for p in processes)
    for process_id, process in items:
        kind = str(getattr(process, "kind", ""))
        out.setdefault(kind, []).append(str(process_id))
    return {kind: sorted(ids) for kind, ids in sorted(out.items())}


def build_collision_network_audit(
    *,
    ar_dataset: Any,
    metal_dataset: Any,
    target_element: str,
    cu_network_table: Mapping[str, Any] | None = None,
    resolved_cu_back_coupled: bool = False,
    include_theoretical_metal_elastic: bool = False,
) -> dict[str, Any]:
    """Return included channels, offline channels, and blocked gaps for a target."""
    element = str(target_element).strip()
    if not element:
        raise ValueError("target_element must not be empty")
    ar_kinds = _kinds(ar_dataset)
    metal_kinds = _kinds(metal_dataset)
    theoretical_models: list[dict[str, Any]] = []
    if include_theoretical_metal_elastic and element in ("Al", "Cu"):
        from pvdplasmatwin.data.collision_models import theoretical_elastic_model_metadata
        theoretical_models.append(theoretical_elastic_model_metadata(element))
    metal_process_ids = sorted(str(pid) for pid in (getattr(metal_dataset, "processes", {}) or {}))
    ar_process_ids = sorted(str(pid) for pid in (getattr(ar_dataset, "processes", {}) or {}))

    included: list[dict[str, Any]] = []
    if "elastic_momentum_transfer" in ar_kinds:
        included.append(
            {
                "process": "Ar electron elastic momentum transfer",
                "status": "included_in_10_state_irm",
                "process_ids": ar_kinds["elastic_momentum_transfer"],
                "note": "Engine electron energy loss uses elastic_mass_ratio energy-loss rule.",
            }
        )
    for kind, label in (("excitation_lumped", "electron-impact excitation"), ("ionization", "electron-impact ionization")):
        if kind in ar_kinds:
            included.append(
                {
                    "process": f"Ar {label}",
                    "status": "included_in_10_state_irm",
                    "process_ids": ar_kinds[kind],
                }
            )
        if kind in metal_kinds:
            included.append(
                {
                    "process": f"{element} {label}",
                    "status": "included_in_10_state_irm",
                    "process_ids": metal_kinds[kind],
                    "dataset_id": str(getattr(metal_dataset, "dataset_id", "")),
                }
            )
    if "stepwise_ionization" in metal_kinds:
        if resolved_cu_back_coupled and element.lower() == "cu":
            included.append(
                {
                    "process": f"{element} stepwise ionization (resolved Cu metastable/2P levels)",
                    "status": "included_in_optional_resolved_cu_irm",
                    "process_ids": metal_kinds["stepwise_ionization"],
                    "note": (
                        "Resolved Cu stepwise ionization (2D5/2,2D3/2,2P) is used in metal_level_model='resolved_cu'; "
                        "the legacy lumped 10-state IRM does not use these processes."
                    ),
                }
            )
        else:
            included.append(
                {
                    "process": f"{element} stepwise ionization (lumped excited pool)",
                    "status": "available_not_used_in_legacy_10_state_irm",
                    "process_ids": metal_kinds["stepwise_ionization"],
                    "note": (
                        "Processes are stored in the dataset but the legacy 10-state lumped IRM only calls ground "
                        "metal ionization and lumped excitation; stepwise ionization is not used in the actual equations."
                    ),
                }
            )
    if "elastic_momentum_transfer" in metal_kinds:
        included.append(
            {
                "process": f"{element} electron elastic momentum transfer",
                "status": "included_in_10_state_irm",
                "process_ids": metal_kinds["elastic_momentum_transfer"],
            }
        )

    offline: list[dict[str, Any]] = []
    cu_heavy_ids: list[str] = []
    if cu_network_table is not None:
        cu_heavy_ids = sorted(
            str(entry.get("process_id"))
            for entry in cu_network_table.get("heavy_particle_processes", [])
            if "process_id" in entry
        )
        if element.lower() == "cu":
            if resolved_cu_back_coupled:
                resolved_ids = [
                    "cu_excitation_2d5_2",
                    "cu_excitation_2d3_2",
                    "cu_excitation_2p",
                    "cu_mixing_2d5_to_2d3",
                    "cu_stepwise_ionization_2d5",
                    "cu_stepwise_ionization_2d3",
                    "cu_stepwise_ionization_2p",
                ] + [
                    pid for pid in cu_heavy_ids if pid == "cu_charge_transfer_ar_plus"
                ]
                included.append(
                    {
                        "process": "Cu resolved-level IRM back-coupled metastables, stepwise ionization and Ar+ charge transfer",
                        "status": "included_in_optional_resolved_cu_irm",
                        "process_ids": resolved_ids,
                        "note": (
                            "Optional metal_level_model='resolved_cu' back-couples ground/2D5/2/2D3/2 dynamically "
                            "and 2P in QSS (ns radiative lifetime), with Ar+ charge transfer; legacy lumped 10-state "
                            "IRM does not use these processes. Ar* Penning still requires an Ar* population "
                            "(absent in 10/14-state IRM) and remains offline/blocked."
                        ),
                    }
                )
            else:
                offline.append(
                    {
                        "process": "Cu resolved metastable dynamics and stepwise ionization",
                        "status": "available_offline_diagnostic_not_10_state_irm",
                        "process_ids": [
                            "cu_excitation_2d5_2",
                            "cu_excitation_2d3_2",
                            "cu_excitation_2p",
                            "cu_mixing_2d5_to_2d3",
                            "cu_stepwise_ionization_2d5",
                            "cu_stepwise_ionization_2d3",
                            "cu_stepwise_ionization_2p",
                        ],
                        "note": (
                            "Periodic reduced Cu(2D5,2D3,2P) ODE is driven one-way by the IRM trajectory; "
                            "not back-coupled into the 10-state IRM and valid only in the published Cu Te window [1, 7] eV."
                        ),
                    }
                )
                if "cu_charge_transfer_ar_plus" in cu_heavy_ids:
                    offline.append(
                        {
                            "process": "Cu Ar+ charge transfer and Ar* Penning ionization",
                            "status": "available_offline_diagnostic_not_10_state_irm",
                            "process_ids": [pid for pid in cu_heavy_ids if pid in ("cu_charge_transfer_ar_plus", "cu_penning_ar_metastable")],
                        }
                    )
    offline.append(
        {
            "process": "Ar* stepwise ionization (BEB theoretical cross section / optional lumped pool)",
            "status": "optional_effective_pool_only",
            "requirement_id": "DATA-AR-STEPWISE-IONIZATION",
            "note": "No resolved spectroscopic Ar* state in the 10-state IRM; optional lumped pool uses an effective closure.",
        }
    )

    missing: list[dict[str, Any]] = []
    if "elastic_momentum_transfer" not in metal_kinds:
        missing.append(
            {
                "process": f"{element} electron elastic momentum transfer",
                "status": "blocked_missing_data",
                "requirement_id": "DATA-CU-EXCITATION-ELASTIC-CHARGE-EXCHANGE" if element.lower() == "cu" else "DATA-AL-EXCITATION-ELASTIC-CHARGE-EXCHANGE",
                "blocking_reason": (
                    "No traceable evaluated dataset acquired; explicit screened-Coulomb Born theoretical model "
                    "is available separately as source_class=theoretical (not evaluated data)."
                    if include_theoretical_metal_elastic
                    else "No traceable evaluated/theoretical dataset acquired; not fabricated."
                ),
                "theoretical_supplement": (
                    "screened_coulomb_born_elastic_v0.1" if include_theoretical_metal_elastic else None
                ),
                "effect": "Metal elastic electron cooling uses explicit theoretical model" if include_theoretical_metal_elastic else f"Metal elastic electron cooling omitted; {element} energy loss includes excitation/ionization only.",
            }
        )
    if element.lower() == "cu":
        if "cu_charge_transfer_ar_plus" not in cu_heavy_ids:
            missing.append(
                {
                    "process": "Cu Ar+ charge transfer / Ar* Penning ionization",
                    "status": "blocked_missing_data",
                    "requirement_id": "DATA-CU-EXCITATION-ELASTIC-CHARGE-EXCHANGE",
                    "blocking_reason": "No heavy-particle rate available in the loaded reduced table.",
                }
            )
        if resolved_cu_back_coupled and "cu_penning_ar_metastable" in cu_heavy_ids:
            missing.append(
                {
                    "process": "Cu Ar* Penning ionization (online Ar* pool absent)",
                    "status": "blocked_no_ar_star_state_in_online_irm",
                    "requirement_id": "DATA-CU-EXCITATION-ELASTIC-CHARGE-EXCHANGE",
                    "process_ids": ["cu_penning_ar_metastable"],
                    "blocking_reason": (
                        "Optional resolved_cu couples Ar+ charge transfer online, but no dynamic Ar* "
                        "population state exists in the online 10/14-state IRM; Penning remains offline/blocked."
                    ),
                }
            )
        if not resolved_cu_back_coupled:
            # Document the remaining IRM coupling gap for the legacy lumped mode.
            missing.append(
                {
                    "process": "Cu heavy-particle losses coupled into 10-state IRM",
                    "status": "blocked_not_coupled_in_10_state_irm",
                    "requirement_id": "DATA-CU-EXCITATION-ELASTIC-CHARGE-EXCHANGE",
                    "blocking_reason": (
                        "Table rates exist in the offline reduced-network diagnostic, but the legacy lumped "
                        "10-state IRM does not carry resolved Cu metastable or Ar* populations."
                    ),
                }
            )
    else:
        missing.append(
            {
                "process": f"{element} Ar+ charge transfer and Ar* Penning ionization",
                "status": "blocked_missing_data",
                "requirement_id": "DATA-AL-EXCITATION-ELASTIC-CHARGE-EXCHANGE",
                "blocking_reason": "No traceable Al heavy-particle rate dataset acquired; not fabricated.",
            }
        )
        missing.append(
            {
                "process": f"{element} metastable resolved dynamics / stepwise ionization",
                "status": "blocked_missing_data",
                "requirement_id": "DATA-AL-EXCITATION-ELASTIC-CHARGE-EXCHANGE",
                "blocking_reason": "Only lumped excitation and ground ionization are available; no resolved metastable scheme.",
            }
        )
    missing.append(
        {
            "process": "Ar* quenching (electron/atom/wall)",
            "status": "blocked_missing_data",
            "requirement_id": "DATA-AR-QUENCHING",
            "blocking_reason": "No reliable traceable quenching dataset; only explicit user/effective star_quench_frequency_per_s.",
        }
    )

    def _classify(entry: dict[str, Any], *, bucket: str) -> dict[str, Any]:
        status = str(entry.get("status", ""))
        has_theoretical = bool(entry.get("theoretical_supplement"))
        if bucket == "included":
            data_acquired = True
            code_wired = True
            equation_used = status in (
                "included_in_10_state_irm",
                "included_in_10_state_irm_lumped",
                "included_in_optional_resolved_cu_irm",
            ) and "not_used" not in status
        elif bucket == "offline":
            data_acquired = True
            code_wired = True
            equation_used = status == "included_in_optional_resolved_cu_irm"
        else:
            data_acquired = has_theoretical and bool(include_theoretical_metal_elastic)
            code_wired = has_theoretical
            equation_used = has_theoretical and bool(include_theoretical_metal_elastic)
        if "missing" in status or "blocked" in status:
            usage_level = (
                "theoretical_model_equation_used_not_evaluated_data"
                if equation_used else (
                    "code_wired_data_missing" if code_wired else "data_not_acquired"
                )
            )
        elif not equation_used and bucket == "included":
            usage_level = "data_acquired_and_loaded_not_equation_used"
        elif bucket == "offline" and not equation_used:
            usage_level = "data_acquired_code_wired_offline_not_irm_equation"
        else:
            usage_level = "data_acquired_code_wired_equation_used"
        out = dict(entry)
        out["data_acquired"] = bool(data_acquired)
        out["code_wired"] = bool(code_wired)
        out["equation_used"] = bool(equation_used)
        out["usage_level"] = usage_level
        return out

    included = [_classify(e, bucket="included") for e in included]
    offline = [_classify(e, bucket="offline") for e in offline]
    missing = [_classify(e, bucket="missing") for e in missing]
    usage_matrix = []
    for bucket_name, entries in (("included", included), ("offline_diagnostic", offline), ("missing_or_blocked", missing)):
        for e in entries:
            usage_matrix.append(
                {
                    "process": e.get("process"),
                    "bucket": bucket_name,
                    "status": e.get("status"),
                    "process_ids": e.get("process_ids", []),
                    "data_acquired": e["data_acquired"],
                    "code_wired": e["code_wired"],
                    "equation_used": e["equation_used"],
                    "usage_level": e["usage_level"],
                }
            )
    return {
        "target_element": element,
        "ar_dataset_id": str(getattr(ar_dataset, "dataset_id", "")),
        "metal_dataset_id": str(getattr(metal_dataset, "dataset_id", "")),
        "ar_process_ids": ar_process_ids,
        "ar_process_kinds": ar_kinds,
        "metal_process_ids": metal_process_ids,
        "metal_process_kinds": metal_kinds,
        "included_channels": included,
        "offline_diagnostic_channels": offline,
        "missing_or_blocked_channels": missing,
        "channel_usage_matrix": usage_matrix,
        "tri_level_status_legend": {
            "data_acquired": "dataset/process present in loaded dataset or theoretical metadata available",
            "code_wired": "code path exists in main IRM, offline diagnostic, or theoretical supplement",
            "equation_used": "channel is actually evaluated in the main solver equation for the selected model mode",
        },
        "theoretical_models": theoretical_models,
        "resolved_cu_back_coupled": bool(resolved_cu_back_coupled),
        "all_missing_explicit": True,
        "no_fabricated_rates": True,
        "counts": {
            "included": len(included),
            "offline_diagnostic": len(offline),
            "missing_or_blocked": len(missing),
        },
    }
