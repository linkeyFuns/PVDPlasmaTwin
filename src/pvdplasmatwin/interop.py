"""Versioned standalone PlasmaState -> ArSpecTwin CR request file adapter (Phase 6 W6.5).

This adapter is a pure file-format mapping; it never imports, calls or modifies
ArSpecTwin.  It intentionally does not invent spectroscopic populations: the
effective lumped Ar* pool is carried separately and explicitly excluded from
excited-level / spectral inputs.  Time/zone-resolved states produce one record
per (time, zone) without silent averaging; the downstream consumer must choose
any aggregation policy.  Spectral forward modelling and its calibration are
out of scope and marked unavailable.
"""

from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
from typing import Any, Mapping

import numpy as np

from pvdplasmatwin import __version__
from pvdplasmatwin.state import PlasmaState, canonical_species_id, get_species_spec

ARSPEC_CR_REQUEST_SCHEMA = "arspec_cr_request"
ARSPEC_CR_REQUEST_VERSION = "0.2.0"
ARSPEC_CR_REQUEST_SUPPORTED_VERSIONS = ("0.1.0", "0.2.0")
_CHARGE_NEUTRALITY_RTOL = 1.0e-6


class ArspecAdapterError(ValueError):
    """Invalid PlasmaState mapping or ArSpec CR request payload."""


def _reject_json_constant(token: str) -> Any:
    raise ArspecAdapterError(f"non-finite JSON numeric constant {token!r} is not allowed")


def _assert_finite_payload(value: Any, path: str = "payload") -> None:
    """Reject NaN/Infinity anywhere in a JSON-like payload (bool is not numeric)."""
    if isinstance(value, bool) or value is None or isinstance(value, str):
        return
    if isinstance(value, (int, float)):
        if not math.isfinite(float(value)):
            raise ArspecAdapterError(f"{path} must be finite, got {value!r}")
        return
    if isinstance(value, Mapping):
        for key, item in value.items():
            if not isinstance(key, str):
                raise ArspecAdapterError(f"{path} keys must be strings, got {type(key).__name__}")
            _assert_finite_payload(item, f"{path}.{key}")
        return
    if isinstance(value, (list, tuple)):
        for index, item in enumerate(value):
            _assert_finite_payload(item, f"{path}[{index}]")
        return
    raise ArspecAdapterError(f"{path} contains unsupported non-JSON value {type(value).__name__}")


def arspec_request_content_sha256(payload: Mapping[str, Any]) -> str:
    """Deterministic SHA-256 binding request identity/content for response checking."""
    body = {str(key): value for key, value in payload.items() if str(key) != "request_content_sha256"}
    canonical = json.dumps(
        body,
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
        allow_nan=False,
    )
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def _utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def _optional_uncertainty(
    state: PlasmaState, key: str, time_index: int, zone_index: int
) -> float | None:
    if key not in state.uncertainty:
        return None
    value = float(state.uncertainty[key][time_index, zone_index])
    return value if math.isfinite(value) else None


def build_arspec_cr_request(
    state: PlasmaState,
    *,
    request_id: str | None = None,
    created_utc: str | None = None,
    schema_version: str = ARSPEC_CR_REQUEST_VERSION,
) -> dict[str, Any]:
    """Map a PlasmaState v0.2 (or migrated v0.1) to an ArSpec CR request payload.

    ``created_utc`` may be supplied explicitly (ISO-8601 UTC seconds, e.g.
    ``2027-01-02T00:00:00Z``) to make the request file and its content hash
    reproducible for precomputed-response identity matching and batch caches.
    ``schema_version="0.1.0"`` emits the historical v0.1-compatible shape without
    v0.2 ledger/hash fields; the default emits the current v0.2 shape.
    """
    if schema_version not in ARSPEC_CR_REQUEST_SUPPORTED_VERSIONS:
        raise ArspecAdapterError(
            f"unsupported schema_version {schema_version!r}; "
            f"supported {list(ARSPEC_CR_REQUEST_SUPPORTED_VERSIONS)!r}"
        )
    is_v02 = schema_version == "0.2.0"
    if not isinstance(state, PlasmaState):
        raise TypeError("state must be a PlasmaState")
    state.validate()
    species = state.species_densities_m3
    if "Ar" not in species or "Ar+" not in species:
        raise ArspecAdapterError(
            "PlasmaState must contain both Ar ground and Ar+ ion species for an Ar CR request"
        )
    ar_star = species.get("Ar*")
    ar_species_ids = [
        sid for sid in species if get_species_spec(sid).symbol == "Ar"
    ]
    ion_ids = sorted(sid for sid in species if get_species_spec(sid).charge > 0)
    background_ion_ids = [sid for sid in ion_ids if sid != "Ar+"]
    background_neutral_ids = sorted(
        sid
        for sid in species
        if get_species_spec(sid).symbol != "Ar" and get_species_spec(sid).charge == 0
    )
    warnings: list[str] = []
    state_applicability = dict(state.applicability) if state.applicability else {}
    discharge_credibility = state_applicability.get("discharge_credibility")
    if not isinstance(discharge_credibility, Mapping):
        discharge_credibility = state.provenance.get("discharge_credibility")
    if isinstance(discharge_credibility, Mapping):
        for flag in discharge_credibility.get("status_flags") or []:
            warnings.append(f"Discharge credibility flag: {flag}")
        if not bool(discharge_credibility.get("credible_for_full_period_analysis", False)):
            warnings.append(
                "Source discharge state is not marked credible for full-period analysis; "
                "main/active/afterglow scoped flags and device-validation status must be respected."
            )
        if not bool(discharge_credibility.get("credible_for_main_current_phase_analysis", False)):
            warnings.append(
                "Source discharge state is not marked credible for main-current-phase analysis."
            )
    def _cred_field(key: str, default: Any = None) -> Any:
        value = state_applicability.get(key)
        if value is None and isinstance(discharge_credibility, Mapping):
            value = discharge_credibility.get(key)
        return default if value is None else value

    if ar_star is not None:
        warnings.append(
            "Ar* is an effective lumped pool (not a spectroscopic level). It is included only in "
            "total_ar_m3 and ar_star_effective_lumped_m3; it must NOT be mapped to any Ar excited "
            "level or used as a spectral level population."
        )
    if background_ion_ids:
        warnings.append(
            "Mixed background ions present ("
            + ", ".join(background_ion_ids)
            + "): true electron density and complete ion charge ledger are preserved; "
            "only Ar I / Ar II are solved by the fixed-charge-state Ar CR matrix, while "
            "background ions are inactive ledger species. Metal CR and metal spectra are not built here."
        )
    if state.n_times > 1 or state.n_zones > 1:
        warnings.append(
            "State is time/zone resolved: one CR input record is emitted per (time_s, zone_id) "
            "without silent averaging. Downstream must explicitly select or aggregate records."
        )
    eedf_payload: dict[str, Any]
    if state.eedf is not None:
        eedf_payload = {
            "available": True,
            "source": state.eedf.source,
            "description": state.eedf.description,
            "energy_unit": "eV",
            "probability_unit": "eV^-1",
            "normalization": "integral probability_per_eV d(energy_eV) = 1",
            "energy_eV": [float(v) for v in state.eedf.energy_eV],
            "probability_per_eV": [float(v) for v in state.eedf.probability_per_eV],
            "scope": (
                "single state-level reference EEDF; per-time/per-zone EEDF is not represented in PlasmaState v0.1"
                if (state.n_times > 1 or state.n_zones > 1)
                else "steady state EEDF"
            ),
        }
    else:
        eedf_payload = {
            "available": False,
            "source": None,
            "note": (
                "PlasmaState v0.1 stores at most one EEDF; time/zone-resolved or transient states have "
                "eedf=None. CR consumer must either assume Maxwellian at electron_temperature_eV with "
                "explicit justification or request a separately supplied EEDF."
            ),
        }
        warnings.append("No EEDF stored in source state; downstream CR must explicitly choose an EEDF assumption.")

    records: list[dict[str, Any]] = []
    for t_index in range(state.n_times):
        time_value = float(state.time_s[t_index])
        for z_index, zone in enumerate(state.zones):
            ar_ground = float(species["Ar"][t_index, z_index])
            ar_ion = float(species["Ar+"][t_index, z_index])
            ar_star_value = (
                float(ar_star[t_index, z_index]) if ar_star is not None else 0.0
            )
            total_ar = float(
                sum(float(species[sid][t_index, z_index]) for sid in ar_species_ids)
            )
            ne = float(state.electron_density_m3[t_index, z_index])
            te = float(state.electron_temperature_eV[t_index, z_index])
            ion_densities = {
                sid: float(species[sid][t_index, z_index]) for sid in ion_ids
            }
            ion_charge_densities = {
                sid: float(get_species_spec(sid).charge) * density
                for sid, density in ion_densities.items()
            }
            total_ion_charge = float(sum(ion_charge_densities.values()))
            charge_rel = abs(total_ion_charge - ne) / max(abs(ne), 1.0e-30)
            if charge_rel > _CHARGE_NEUTRALITY_RTOL:
                raise ArspecAdapterError(
                    f"record ({time_value}, {zone.id}): complete ion charge ledger "
                    f"{total_ion_charge:.6e} m^-3 does not match electron_density_m3 {ne:.6e} m^-3 "
                    f"(rel={charge_rel:.3e}); preserving true ne requires all ions in PlasmaState"
                )
            background_ion_densities = {
                sid: ion_densities[sid] for sid in background_ion_ids
            }
            background_ion_charge = float(
                sum(ion_charge_densities[sid] for sid in background_ion_ids)
            )
            background_neutral_densities = {
                sid: float(species[sid][t_index, z_index]) for sid in background_neutral_ids
            }
            record_warnings = []
            if ar_star is not None:
                record_warnings.append(
                    "Ar* effective lumped pool excluded from excited-level populations; not a spectroscopic level."
                )
            if not eedf_payload["available"]:
                record_warnings.append("EEDF unavailable in source state; choose EEDF assumption explicitly.")
            record = {
                "record_index": len(records),
                "time_s": time_value,
                "zone_id": zone.id,
                "zone_volume_m3": float(zone.volume_m3),
                "electron_temperature_eV": te,
                "electron_density_m3": ne,
                "total_ar_m3": total_ar,
                "ar_ground_m3": ar_ground,
                "ar_ion_m3": ar_ion,
                "ar_star_effective_lumped_m3": ar_star_value if ar_star is not None else None,
                "ar_star_present": ar_star is not None,
                "ar_star_effective_lumped": ar_star is not None,
                "ar_star_is_spectroscopic_level": False,
                "ar_excited_level_populations_m3": None,
                "gas_pressure_Pa": float(state.gas_pressure_Pa[t_index, z_index]),
                "gas_temperature_K": float(state.gas_temperature_K[t_index, z_index]),
                "voltage_V": (
                    None if state.voltage_V is None else float(state.voltage_V[t_index, z_index])
                ),
                "current_A": (
                    None if state.current_A is None else float(state.current_A[t_index, z_index])
                ),
                "absorbed_power_W": (
                    None
                    if state.absorbed_power_W is None
                    else float(state.absorbed_power_W[t_index, z_index])
                ),
                "charge_ledger_m3": {
                    "ion_densities_m3": ion_densities,
                    "ion_charge_densities_m3": ion_charge_densities,
                    "ion_charges": {
                        sid: int(get_species_spec(sid).charge) for sid in ion_ids
                    },
                    "total_ion_charge_density_m3": total_ion_charge,
                    "electron_density_m3": ne,
                    "charge_neutrality_relative_error": float(charge_rel),
                    "includes_all_state_ions": True,
                    "ar_star_in_charge_ledger": False,
                    "definition": (
                        "total_ion_charge_density_m3 = sum_species(charge * density) over all ions in "
                        "PlasmaState species_densities_m3; must match true electron_density_m3"
                    ),
                },
                "background_ion_densities_m3": background_ion_densities,
                "background_ion_charge_density_m3": background_ion_charge,
                "background_neutral_densities_m3": background_neutral_densities,
                "background_species": sorted(set(background_ion_ids) | set(background_neutral_ids)),
                "background_policy": "inactive_background_ions_preserved_not_solved_metal_cr_excluded",
                "metal_cr_included": False,
                "eedf": {
                    "available": eedf_payload["available"],
                    "source": eedf_payload.get("source"),
                    "note": eedf_payload.get("note")
                    or "See top-level eedf payload for the state-level reference distribution.",
                },
                "uncertainty_1sigma": {
                    "electron_temperature_eV": _optional_uncertainty(
                        state, "electron_temperature_eV", t_index, z_index
                    ),
                    "electron_density_m3": _optional_uncertainty(
                        state, "electron_density_m3", t_index, z_index
                    ),
                    "ar_ground_m3": _optional_uncertainty(state, "species/Ar", t_index, z_index),
                    "ar_ion_m3": _optional_uncertainty(state, "species/Ar+", t_index, z_index),
                    "ar_star_effective_lumped_m3": (
                        _optional_uncertainty(state, "species/Ar*", t_index, z_index)
                        if ar_star is not None
                        else None
                    ),
                    "total_ar_m3": None,
                    "semantics": "state-supplied direct 1-sigma values only; no spectral uncertainty propagation; missing entries are not fabricated",
                },
                "warnings": record_warnings,
            }
            records.append(record)

    if created_utc is None:
        created = _utc_now()
    else:
        created = str(created_utc).strip()
        try:
            parsed_created = datetime.strptime(created, "%Y-%m-%dT%H:%M:%SZ").replace(tzinfo=timezone.utc)
        except ValueError as exc:
            raise ArspecAdapterError(
                "created_utc must use UTC ISO-8601 seconds format YYYY-MM-DDTHH:MM:SSZ"
            ) from exc
        if parsed_created.strftime("%Y-%m-%dT%H:%M:%SZ") != created:
            raise ArspecAdapterError(
                "created_utc must use UTC ISO-8601 seconds format YYYY-MM-DDTHH:MM:SSZ"
            )
    state_summary = {
        "state_id": state.state_id,
        "schema_version": state.schema_version,
        "mode": state.mode,
        "n_times": state.n_times,
        "n_zones": state.n_zones,
        "zone_ids": list(state.zone_ids),
        "time_s_range": [float(np.min(state.time_s)), float(np.max(state.time_s))],
        "species_ids": list(state.species_ids),
    }
    applicability = dict(state.applicability)
    payload: dict[str, Any] = {
        "schema": ARSPEC_CR_REQUEST_SCHEMA,
        "schema_version": schema_version,
        "request_id": request_id
        or f"arspec-cr-{state.state_id}-{created.replace('-', '').replace(':', '')}",
        "created_utc": created,
        "producer": "pvdplasmatwin",
        "producer_version": __version__,
        "source_state": state_summary,
        "units": {
            "electron_temperature_eV": "eV",
            "gas_temperature_K": "K",
            "electron_density_m3": "m^-3",
            "heavy_density_m3": "m^-3",
            "gas_pressure_Pa": "Pa",
            "voltage_V": "V",
            "current_A": "A",
            "absorbed_power_W": "W",
            "time_s": "s",
            "uncertainty": "same unit as corresponding quantity (1-sigma)",
            "eedf_energy": "eV",
            "eedf_probability": "eV^-1",
        },
        "mapping": {
            "ar_ground_m3": "species_densities_m3['Ar']",
            "ar_ion_m3": "species_densities_m3['Ar+']",
            "total_ar_m3": "sum of all Ar-element species in PlasmaState (Ar + Ar+ + Ar* if present)",
            "ar_star_effective_lumped_m3": "species_densities_m3['Ar*'] if present; effective lumped pool only",
            "ar_star_is_spectroscopic_level": False,
            "ar_excited_level_populations_m3": None,
            "excluded_as_excited_levels": ["Ar*"],
            "charge_ledger_m3": "all ions in source PlasmaState with true electron_density_m3; no ion omitted",
            "background_ions_policy": "preserved in charge ledger; inactive for Ar-only fixed-charge-state CR matrix",
            "metal_cr_included": False,
        },
        "handling": {
            "time_zone_policy": "one_record_per_time_zone_no_silent_aggregation",
            "n_records": len(records),
            "zone_ids": list(state.zone_ids),
            "time_resolved": state.n_times > 1,
            "multi_zone": state.n_zones > 1,
            "eedf_policy": (
                "embedded_state_level_reference_eedf"
                if eedf_payload["available"]
                else "not_available_choose_explicit_assumption"
            ),
            "ar_star_policy": (
                "excluded_from_excited_levels_carried_separately"
                if ar_star is not None
                else "not_present"
            ),
            "charge_ledger_complete": True,
            "background_ions": background_ion_ids,
            "metal_cr_included": False,
            "fixed_state_active_spectral_species": ["ArI", "ArII"],
            "inactive_spectral_species": ["ArIII"],
        },
        "eedf": eedf_payload,
        "records": records,
        "spectral_forward": {
            "included": False,
            "status": "unavailable_in_adapter",
            "source": None,
            "calibration": None,
            "reason": (
                "Spectral forward modelling (Ar/Al/Cu line emission, calibration, instrument response and "
                "uncertainty transfer) belongs to a separate ArSpecTwin/CR task and is not implemented here."
            ),
            "required_inputs_for_future_spectral_forward": [
                "validated level-resolved CR model and atomic data with source/license",
                "calibrated instrument response and measurement geometry",
                "line excitation/transport model for time/zone-resolved states",
                "uncertainty propagation model from Te/ne/densities to spectral radiance",
            ],
            "uncertainty_propagation": "not_performed_to_spectra",
        },
        "source_provenance": {
            "model": state.provenance.get("model"),
            "model_capability": applicability.get("model_capability"),
            "data_credibility": applicability.get("data_credibility"),
            "discharge_credibility": discharge_credibility,
            "physical_validity_status": _cred_field("physical_validity_status"),
            "status_flags": _cred_field("status_flags"),
            "current_maintained_full_waveform": _cred_field("current_maintained_full_waveform"),
            "credible_for_main_current_phase_analysis": _cred_field(
                "credible_for_main_current_phase_analysis"
            ),
            "credible_for_active_phase_analysis": _cred_field(
                "credible_for_active_phase_analysis"
            ),
            "credible_for_full_period_analysis": _cred_field(
                "credible_for_full_period_analysis"
            ),
            "device_validation_eligible": bool(_cred_field("device_validation_eligible", False)),
            "physical_validation": applicability.get("physical_validation"),
            "uncertainty_status": applicability.get("uncertainty_status"),
            "provenance_keys": sorted(state.provenance.keys()),
        },
        "applicability": {
            "status": applicability.get("status"),
            "validated_domain": applicability.get("validated_domain"),
            "physical_validation": applicability.get("physical_validation"),
            "physical_validity_status": _cred_field("physical_validity_status"),
            "status_flags": _cred_field("status_flags"),
            "afterglow_extrapolation_flagged": _cred_field(
                "afterglow_extrapolation_flagged"
            ),
            "current_closure": _cred_field("current_closure"),
            "power_deposition_model": _cred_field("power_deposition_model"),
            "current_maintained_full_waveform": _cred_field("current_maintained_full_waveform"),
            "current_maintained_during_main_current_phase": _cred_field(
                "current_maintained_during_main_current_phase"
            ),
            "credible_for_main_current_phase_analysis": _cred_field(
                "credible_for_main_current_phase_analysis"
            ),
            "credible_for_active_phase_analysis": _cred_field(
                "credible_for_active_phase_analysis"
            ),
            "credible_for_full_period_analysis": _cred_field(
                "credible_for_full_period_analysis"
            ),
            "device_validation_eligible": bool(_cred_field("device_validation_eligible", False)),
            "notes": applicability.get("notes"),
        },
        "warnings": sorted(set(warnings)),
        "assumptions": [
            "Records map PlasmaState v0.2 fields directly without changing units or equilibrium assumptions.",
            "Ar* is an effective lumped pool and is never mapped to a real excited level population.",
            "Time/zone-resolved states are not averaged; downstream selects or aggregates explicitly.",
            "EEDF is embedded only when PlasmaState stores one; otherwise downstream must choose an explicit EEDF assumption.",
            "No ArSpecTwin runtime dependency or import is used by this adapter.",
        ],
        "limitations": [
            "No spectral forward model or calibration included.",
            "No direct uncertainty propagation to line intensities or CR outputs.",
            "One EEDF per state in PlasmaState v0.2; per-time/per-zone EEDF remains unavailable.",
            "Physical validity of the source state follows the source state's own data credibility and model limits.",
        ],
    }
    if not is_v02:
        payload["mapping"].pop("charge_ledger_m3", None)
        payload["mapping"].pop("background_ions_policy", None)
        payload["mapping"].pop("metal_cr_included", None)
        for key in (
            "charge_ledger_complete",
            "background_ions",
            "metal_cr_included",
            "fixed_state_active_spectral_species",
            "inactive_spectral_species",
        ):
            payload["handling"].pop(key, None)
        for record in payload["records"]:
            for key in (
                "charge_ledger_m3",
                "background_ion_densities_m3",
                "background_ion_charge_density_m3",
                "background_neutral_densities_m3",
                "background_species",
                "background_policy",
                "metal_cr_included",
            ):
                record.pop(key, None)
    else:
        payload["request_content_sha256"] = arspec_request_content_sha256(payload)
    validate_arspec_cr_request(payload)
    return payload


def validate_arspec_cr_request(payload: Mapping[str, Any]) -> None:
    """Validate the versioned ArSpec CR request file contract (v0.2 strict, v0.1 load-compatible)."""
    if not isinstance(payload, Mapping):
        raise ArspecAdapterError("ArSpec CR request root must be an object")
    _assert_finite_payload(payload)
    if payload.get("schema") != ARSPEC_CR_REQUEST_SCHEMA:
        raise ArspecAdapterError(
            f"schema must be {ARSPEC_CR_REQUEST_SCHEMA!r}, got {payload.get('schema')!r}"
        )
    version = str(payload.get("schema_version"))
    if version not in ARSPEC_CR_REQUEST_SUPPORTED_VERSIONS:
        raise ArspecAdapterError(
            f"unsupported schema_version {payload.get('schema_version')!r}; "
            f"supported {list(ARSPEC_CR_REQUEST_SUPPORTED_VERSIONS)!r}"
        )
    is_v02 = version == "0.2.0"
    units = payload.get("units")
    if not isinstance(units, Mapping):
        raise ArspecAdapterError("units must be a mapping")
    expected_units = {
        "electron_temperature_eV": "eV",
        "gas_temperature_K": "K",
        "electron_density_m3": "m^-3",
        "heavy_density_m3": "m^-3",
    }
    for key, expected in expected_units.items():
        if units.get(key) != expected:
            raise ArspecAdapterError(f"units[{key!r}] must be {expected!r}, got {units.get(key)!r}")
    if not isinstance(payload.get("source_state"), Mapping):
        raise ArspecAdapterError("source_state must be a mapping")
    if not isinstance(payload.get("mapping"), Mapping):
        raise ArspecAdapterError("mapping must be a mapping")
    if payload.get("mapping", {}).get("ar_star_is_spectroscopic_level") is not False:
        raise ArspecAdapterError("mapping.ar_star_is_spectroscopic_level must be false")
    if payload.get("mapping", {}).get("ar_excited_level_populations_m3") is not None:
        raise ArspecAdapterError("adapter must not invent excited-level populations")
    if is_v02 and payload.get("mapping", {}).get("metal_cr_included") is not False:
        raise ArspecAdapterError("mapping.metal_cr_included must be false")
    spectral = payload.get("spectral_forward")
    if not isinstance(spectral, Mapping) or spectral.get("included") is not False:
        raise ArspecAdapterError("spectral_forward must declare included=false in this adapter version")
    records = payload.get("records")
    if not isinstance(records, list) or not records:
        raise ArspecAdapterError("records must be a non-empty list")
    handling = payload.get("handling")
    if not isinstance(handling, Mapping):
        raise ArspecAdapterError("handling must be a mapping")
    if int(handling.get("n_records", -1)) != len(records):
        raise ArspecAdapterError("handling.n_records does not match len(records)")
    if is_v02:
        if handling.get("metal_cr_included") is not False:
            raise ArspecAdapterError("handling.metal_cr_included must be false")
        if handling.get("charge_ledger_complete") is not True:
            raise ArspecAdapterError("handling.charge_ledger_complete must be true")
        if not isinstance(handling.get("background_ions"), list):
            raise ArspecAdapterError("handling.background_ions must be a list")
        source_state = payload.get("source_state", {})
        try:
            expected_records = int(source_state["n_times"]) * int(source_state["n_zones"])
        except (KeyError, TypeError, ValueError):
            expected_records = None
        if expected_records is not None and expected_records != len(records):
            raise ArspecAdapterError(
                "source_state n_times*n_zones does not match len(records); no silent aggregation allowed"
            )
    seen_pairs: set[tuple[float, str]] = set()
    for index, record in enumerate(records):
        if not isinstance(record, Mapping):
            raise ArspecAdapterError(f"records[{index}] must be an object")
        required = (
            "time_s",
            "zone_id",
            "electron_temperature_eV",
            "electron_density_m3",
            "total_ar_m3",
            "ar_ground_m3",
            "ar_ion_m3",
            "ar_star_is_spectroscopic_level",
            "uncertainty_1sigma",
        )
        for key in required:
            if key not in record:
                raise ArspecAdapterError(f"records[{index}] missing field {key!r}")
        if record["ar_star_is_spectroscopic_level"] is not False:
            raise ArspecAdapterError(f"records[{index}]: Ar* must not be marked as a spectroscopic level")
        numeric_nonnegative = (
            "total_ar_m3",
            "ar_ground_m3",
            "ar_ion_m3",
            "electron_density_m3",
        )
        for key in numeric_nonnegative:
            value = float(record[key])
            if not math.isfinite(value) or value < 0.0:
                raise ArspecAdapterError(f"records[{index}].{key} must be finite and >= 0")
        for key in ("electron_temperature_eV", "gas_pressure_Pa", "gas_temperature_K"):
            if key in record:
                value = float(record[key])
                if not math.isfinite(value) or value <= 0.0:
                    raise ArspecAdapterError(f"records[{index}].{key} must be finite and > 0")
        ar_star = record.get("ar_star_effective_lumped_m3")
        ar_star_value = 0.0 if ar_star is None else float(ar_star)
        if ar_star_value < 0.0 or not math.isfinite(ar_star_value):
            raise ArspecAdapterError(f"records[{index}].ar_star_effective_lumped_m3 must be non-negative")
        expected_total = float(record["ar_ground_m3"]) + float(record["ar_ion_m3"]) + ar_star_value
        if not math.isclose(float(record["total_ar_m3"]), expected_total, rel_tol=1.0e-9, abs_tol=1.0e-6):
            raise ArspecAdapterError(
                f"records[{index}]: total_ar_m3 must equal Ar ground + Ar+ + Ar*(effective lumped)"
            )
        if is_v02:
            _validate_record_charge_ledger(record, index)
        uncertainty = record["uncertainty_1sigma"]
        if not isinstance(uncertainty, Mapping):
            raise ArspecAdapterError(f"records[{index}].uncertainty_1sigma must be a mapping")
        for key, value in uncertainty.items():
            if key == "semantics" or value is None:
                continue
            value_f = float(value)
            if not math.isfinite(value_f) or value_f < 0.0:
                raise ArspecAdapterError(f"records[{index}].uncertainty_1sigma[{key!r}] must be non-negative")
        pair = (float(record["time_s"]), str(record["zone_id"]))
        if pair in seen_pairs:
            raise ArspecAdapterError(f"duplicate record for time/zone {pair}")
        seen_pairs.add(pair)
    eedf = payload.get("eedf")
    if isinstance(eedf, Mapping) and eedf.get("available"):
        energies = eedf.get("energy_eV")
        probs = eedf.get("probability_per_eV")
        if not isinstance(energies, list) or not isinstance(probs, list) or len(energies) != len(probs) or len(energies) < 2:
            raise ArspecAdapterError("eedf.energy_eV and probability_per_eV must be equal-length arrays with >=2 points")
        if any(float(p) < 0.0 for p in probs):
            raise ArspecAdapterError("eedf.probability_per_eV must be non-negative")
    if is_v02:
        declared_hash = payload.get("request_content_sha256")
        if not isinstance(declared_hash, str) or len(declared_hash) != 64:
            raise ArspecAdapterError("request_content_sha256 must be a 64-character SHA-256 hex digest")
        try:
            int(declared_hash, 16)
        except ValueError as exc:
            raise ArspecAdapterError("request_content_sha256 must be hexadecimal") from exc
        expected_hash = arspec_request_content_sha256(payload)
        if declared_hash != expected_hash:
            raise ArspecAdapterError(
                "request_content_sha256 mismatch: request content was modified without re-issuing identity"
            )


def _validate_record_charge_ledger(record: Mapping[str, Any], index: int) -> None:
    if record.get("metal_cr_included") is not False:
        raise ArspecAdapterError(f"records[{index}].metal_cr_included must be false")
    if not isinstance(record.get("background_policy"), str) or not record.get("background_policy"):
        raise ArspecAdapterError(f"records[{index}].background_policy must be a non-empty string")
    ledger = record.get("charge_ledger_m3")
    if not isinstance(ledger, Mapping):
        raise ArspecAdapterError(f"records[{index}].charge_ledger_m3 must be a mapping")
    ion_densities = ledger.get("ion_densities_m3")
    ion_charges = ledger.get("ion_charges")
    ion_charge_densities = ledger.get("ion_charge_densities_m3")
    if not isinstance(ion_densities, Mapping) or "Ar+" not in ion_densities:
        raise ArspecAdapterError(f"records[{index}].charge_ledger_m3.ion_densities_m3 must include Ar+")
    if not isinstance(ion_charges, Mapping) or not isinstance(ion_charge_densities, Mapping):
        raise ArspecAdapterError(f"records[{index}].charge_ledger_m3 ion charge fields missing")
    if set(ion_densities.keys()) != set(ion_charges.keys()) or set(ion_densities.keys()) != set(ion_charge_densities.keys()):
        raise ArspecAdapterError(f"records[{index}].charge_ledger_m3 ion key sets inconsistent")
    recomputed_total = 0.0
    for sid, density_raw in ion_densities.items():
        try:
            canonical = canonical_species_id(str(sid))
            spec = get_species_spec(str(sid))
        except ValueError as exc:
            raise ArspecAdapterError(f"records[{index}].charge_ledger_m3 invalid ion species {sid!r}") from exc
        if canonical != str(sid) or spec.charge <= 0:
            raise ArspecAdapterError(f"records[{index}].charge_ledger_m3[{sid!r}] is not a canonical ion species")
        density = float(density_raw)
        if density < 0.0 or not math.isfinite(density):
            raise ArspecAdapterError(f"records[{index}].charge_ledger_m3[{sid!r}] density must be finite >= 0")
        if int(ion_charges[sid]) != int(spec.charge):
            raise ArspecAdapterError(f"records[{index}].charge_ledger_m3 ion charge mismatch for {sid!r}")
        declared_charge_density = float(ion_charge_densities[sid])
        expected_charge_density = float(spec.charge) * density
        if not math.isclose(
            declared_charge_density, expected_charge_density, rel_tol=1.0e-12, abs_tol=1.0e-9
        ):
            raise ArspecAdapterError(
                f"records[{index}].charge_ledger_m3 ion_charge_densities_m3[{sid!r}] inconsistent"
            )
        recomputed_total += expected_charge_density
    declared_total = float(ledger.get("total_ion_charge_density_m3"))
    if not math.isclose(declared_total, recomputed_total, rel_tol=1.0e-9, abs_tol=1.0e-6):
        raise ArspecAdapterError(
            f"records[{index}].charge_ledger_m3.total_ion_charge_density_m3 inconsistent with ion ledger"
        )
    ne = float(record["electron_density_m3"])
    ledger_ne = float(ledger.get("electron_density_m3"))
    if not math.isclose(ledger_ne, ne, rel_tol=1.0e-12, abs_tol=1.0e-6):
        raise ArspecAdapterError(
            f"records[{index}].charge_ledger_m3.electron_density_m3 must match record electron_density_m3"
        )
    charge_rel = abs(recomputed_total - ne) / max(abs(ne), 1.0e-30)
    if charge_rel > _CHARGE_NEUTRALITY_RTOL:
        raise ArspecAdapterError(
            f"records[{index}]: complete ion charge ledger {recomputed_total:.6e} does not match "
            f"electron_density_m3 {ne:.6e} (rel={charge_rel:.3e})"
        )
    declared_rel = float(ledger.get("charge_neutrality_relative_error"))
    if not math.isclose(declared_rel, charge_rel, rel_tol=1.0e-6, abs_tol=1.0e-12):
        raise ArspecAdapterError(
            f"records[{index}].charge_ledger_m3.charge_neutrality_relative_error inconsistent"
        )
    if ledger.get("includes_all_state_ions") is not True:
        raise ArspecAdapterError(f"records[{index}].charge_ledger_m3.includes_all_state_ions must be true")
    if ledger.get("ar_star_in_charge_ledger") is not False:
        raise ArspecAdapterError(f"records[{index}].charge_ledger_m3.ar_star_in_charge_ledger must be false")
    background = record.get("background_ion_densities_m3")
    background_neutrals = record.get("background_neutral_densities_m3")
    if not isinstance(background, Mapping) or not isinstance(background_neutrals, Mapping):
        raise ArspecAdapterError(f"records[{index}] background species mappings missing")
    expected_background = {
        sid: density for sid, density in ion_densities.items() if sid != "Ar+"
    }
    if set(background.keys()) != set(expected_background.keys()):
        raise ArspecAdapterError(f"records[{index}].background_ion_densities_m3 does not match non-Ar+ ions")
    for sid, density in expected_background.items():
        if not math.isclose(
            float(background[sid]), float(density), rel_tol=1.0e-12, abs_tol=1.0e-9
        ):
            raise ArspecAdapterError(f"records[{index}].background_ion_densities_m3[{sid!r}] inconsistent")
    recomputed_bg_charge = sum(
        float(get_species_spec(sid).charge) * float(density)
        for sid, density in expected_background.items()
    )
    if not math.isclose(
        float(record.get("background_ion_charge_density_m3")),
        recomputed_bg_charge,
        rel_tol=1.0e-9,
        abs_tol=1.0e-6,
    ):
        raise ArspecAdapterError(
            f"records[{index}].background_ion_charge_density_m3 inconsistent with background ion ledger"
        )


def write_arspec_cr_request(payload: Mapping[str, Any], path: str | Path) -> Path:
    validate_arspec_cr_request(payload)
    target = Path(path)
    if target.suffix.lower() != ".json":
        raise ArspecAdapterError("ArSpec CR request output path must end with .json")
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("w", encoding="utf-8", newline="\n") as handle:
        handle.write(json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    return target


def load_arspec_cr_request(path: str | Path) -> dict[str, Any]:
    source = Path(path)
    if not source.is_file():
        raise FileNotFoundError(f"ArSpec CR request not found: {source}")
    try:
        payload = json.loads(
            source.read_text(encoding="utf-8"), parse_constant=_reject_json_constant
        )
    except json.JSONDecodeError as exc:
        raise ArspecAdapterError(f"invalid JSON in ArSpec CR request {source}: {exc}") from exc
    validate_arspec_cr_request(payload)
    return payload
