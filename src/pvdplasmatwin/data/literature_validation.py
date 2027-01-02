"""Strict same-time literature benchmark scoring with explicit derived-ratio rules.

Phase 12 WP0 fixes the Cu+/Ar+ acceptance inconsistency found in the Phase 11
v0.4 manifest: the paper's derived Cu+/Ar+ density ratio was described in the
acceptance note as required, but it was omitted from the required observable
list and scored as informational only.  The v0.4 files are kept unchanged as
historical evidence; the Phase 12 protocol (v0.5) and this helper make the
derived ratio an explicitly scored observable with validated sample inputs.
"""

from __future__ import annotations

import math
from typing import Any, Mapping

VALID_WINDOW_KEYS = (
    "reported_range",
    "reported_range_m3",
    "acceptance_window_eV",
    "acceptance_window_m3",
    "acceptance_window",
    "target_range",
)


def _collect_window(spec: Mapping[str, Any], observable: str) -> list[float]:
    window = None
    for key in VALID_WINDOW_KEYS:
        if key in spec:
            raw = spec[key]
            if not isinstance(raw, (list, tuple)) or len(raw) != 2:
                raise ValueError(f"invalid acceptance window for {observable!r}: {key}={raw!r}")
            window = [float(raw[0]), float(raw[1])]
            break
    if window is None:
        raise ValueError(f"missing acceptance window for required observable {observable!r}")
    if any(not math.isfinite(value) for value in window) or window[0] > window[1]:
        raise ValueError(f"invalid acceptance window bounds for {observable!r}: {window}")
    return window


def derive_cu_plus_over_ar_plus_ratio(sample: Mapping[str, Any]) -> dict[str, Any]:
    """Compute Cu+/Ar+ density ratio from a same-time sample with validation.

    Definition used consistently by manifest, probe and scorer::

        n_Cu+ = metal_ion_fraction * electron_density_m3
        n_Ar+ = ar_plus_density_m3
        ratio = n_Cu+ / n_Ar+

    If the sample also carries explicit ``metal_ion_density_m3`` or
    ``cu_plus_density_m3`` fields, their consistency with the derived density
    is checked; conflicting inputs invalidate the derived ratio instead of
    silently mixing definitions.
    """
    required = ("metal_ion_fraction", "electron_density_m3", "ar_plus_density_m3")
    missing = [key for key in required if key not in sample]
    if missing:
        return {"valid": False, "reason": f"missing required density fields: {missing}", "ratio": None}
    try:
        mf = float(sample["metal_ion_fraction"])
        ne = float(sample["electron_density_m3"])
        ar_plus = float(sample["ar_plus_density_m3"])
    except (TypeError, ValueError):
        return {"valid": False, "reason": "non-numeric density/metal-fraction field", "ratio": None}
    if not all(math.isfinite(value) for value in (mf, ne, ar_plus)):
        return {"valid": False, "reason": "non-finite density/metal-fraction field", "ratio": None}
    if ne <= 0.0 or ar_plus <= 0.0 or not (0.0 <= mf <= 1.0):
        return {"valid": False, "reason": "non-physical ne/Ar+ density or metal_ion_fraction", "ratio": None}
    cu_plus = mf * ne
    for key in ("metal_ion_density_m3", "cu_plus_density_m3"):
        if key in sample:
            try:
                explicit = float(sample[key])
            except (TypeError, ValueError):
                return {"valid": False, "reason": f"non-numeric explicit {key}", "ratio": None}
            if not math.isfinite(explicit) or explicit < 0.0:
                return {"valid": False, "reason": f"invalid explicit {key}", "ratio": None}
            scale = max(cu_plus, explicit, 1.0)
            if abs(explicit - cu_plus) > 1.0e-6 * scale:
                return {
                    "valid": False,
                    "reason": (
                        f"inconsistent Cu+ density definitions: {key}={explicit:.6e} vs "
                        f"metal_ion_fraction*ne={cu_plus:.6e}"
                    ),
                    "ratio": None,
                    "n_Cu_plus_m3": cu_plus,
                    "n_Ar_plus_m3": ar_plus,
                    "explicit_value_m3": explicit,
                }
    return {
        "valid": True,
        "ratio": cu_plus / ar_plus,
        "n_Cu_plus_m3": cu_plus,
        "n_Ar_plus_m3": ar_plus,
        "definition": "n_Cu+/n_Ar+ = (metal_ion_fraction * electron_density_m3) / ar_plus_density_m3",
    }


def score_same_time(
    case: Mapping[str, Any],
    sample: Mapping[str, Any],
    protocol: Mapping[str, Any],
) -> dict[str, Any]:
    """Score one literature case at a fixed comparison time (no completion PASS).

    Requires every observable listed in ``protocol['required_observables_by_case']``
    to be present/valid and lie inside its explicit window.  Derived
    ``Cu_plus_over_Ar_plus_ratio`` is defined from densities and scored when it
    is required.  Malformed protocol/windows raise ``ValueError``; malformed or
    missing sample fields produce ``NOT_MATCHED`` with a failed-observable
    reason rather than a pass or crash.
    """
    case_id = str(case["case_id"])
    targets = case.get("same_time_targets", {})
    required_map = protocol.get("required_observables_by_case", {})
    if case_id not in required_map:
        raise ValueError(f"protocol has no required observable list for case {case_id!r}")
    required = list(required_map[case_id])
    if not required:
        raise ValueError(f"empty required observable list for case {case_id!r}")
    observations: dict[str, Any] = {}
    failed: list[str] = []
    failure_reasons: dict[str, str] = {}
    comparison_time_us = targets.get("comparison_time_us")
    target_time_s = None if comparison_time_us is None else float(comparison_time_us) * 1.0e-6
    time_match = True
    time_failure_reason = None
    if target_time_s is not None:
        time_tol = float(protocol.get("same_time_tolerance_s", max(1.0e-12, 1.0e-6 * abs(target_time_s))))
        if "time_s" not in sample:
            time_match = False
            time_failure_reason = "sample time_s is missing for same-time comparison"
        else:
            try:
                sample_time = float(sample["time_s"])
            except (TypeError, ValueError):
                sample_time = float("nan")
            if not math.isfinite(sample_time):
                time_match = False
                time_failure_reason = "sample time_s is non-finite"
            elif abs(sample_time - target_time_s) > time_tol:
                time_match = False
                time_failure_reason = (
                    f"sample time {sample_time:.6e} s differs from required comparison time "
                    f"{target_time_s:.6e} s by more than tolerance {time_tol:.3e} s"
                )
    for observable in required:
        spec = targets.get(observable)
        if not isinstance(spec, Mapping):
            raise ValueError(f"case {case_id!r} lacks target specification for required observable {observable!r}")
        window = _collect_window(spec, observable)
        if observable == "Cu_plus_over_Ar_plus_ratio":
            derived = derive_cu_plus_over_ar_plus_ratio(sample)
            if not derived.get("valid"):
                observations[observable] = {
                    "model_value": None,
                    "acceptance_window": window,
                    "target": spec.get("reported_value", spec.get("target")),
                    "inside_window": False,
                    "derived": True,
                    "invalid_reason": derived.get("reason"),
                }
                failed.append(observable)
                failure_reasons[observable] = str(derived.get("reason"))
                continue
            value = float(derived["ratio"])
            inside = bool(window[0] <= value <= window[1])
            observations[observable] = {
                "model_value": value,
                "acceptance_window": window,
                "target": spec.get("reported_value", spec.get("target")),
                "inside_window": inside,
                "derived": True,
                "definition": derived["definition"],
                "n_Cu_plus_m3": derived["n_Cu_plus_m3"],
                "n_Ar_plus_m3": derived["n_Ar_plus_m3"],
            }
            if not inside:
                failed.append(observable)
                failure_reasons[observable] = "ratio outside acceptance window"
            continue
        if observable not in sample:
            observations[observable] = {
                "model_value": None,
                "acceptance_window": window,
                "target": spec.get("target"),
                "inside_window": False,
                "invalid_reason": "observable missing from sample",
            }
            failed.append(observable)
            failure_reasons[observable] = "observable missing from sample"
            continue
        try:
            value = float(sample[observable])
        except (TypeError, ValueError):
            value = float("nan")
        inside = bool(math.isfinite(value) and window[0] <= value <= window[1])
        observations[observable] = {
            "model_value": value if math.isfinite(value) else None,
            "acceptance_window": window,
            "target": spec.get("target"),
            "inside_window": inside,
        }
        if not math.isfinite(value):
            observations[observable]["invalid_reason"] = "non-finite observable value"
            failure_reasons[observable] = "non-finite observable value"
        elif not inside:
            failure_reasons[observable] = "outside acceptance window"
        if not inside:
            failed.append(observable)
    if not time_match:
        failure_reasons["comparison_time"] = str(time_failure_reason)
    matched = len(failed) == 0 and len(observations) == len(required) and time_match
    return {
        "case_id": case_id,
        "comparison_time_us": targets.get("comparison_time_us"),
        "target_time_s": target_time_s,
        "actual_time_s": sample.get("time_s"),
        "time_match": bool(time_match),
        "time_failure_reason": time_failure_reason,
        "observables": observations,
        "required_observables": required,
        "failed_observables": failed,
        "failure_reasons": failure_reasons,
        "matched_within_literature_range": matched,
        "literature_status": "PASS" if matched else "NOT_MATCHED",
        "completion_alone_pass": False,
    }


def validate_protocol_consistency(protocol: Mapping[str, Any], cases: list[Mapping[str, Any]]) -> None:
    """Validate that every required observable has an explicit valid window."""
    required_map = protocol.get("required_observables_by_case", {})
    if not isinstance(required_map, Mapping) or not required_map:
        raise ValueError("protocol must define non-empty required_observables_by_case")
    by_id = {str(case["case_id"]): case for case in cases}
    for case_id, required in required_map.items():
        if case_id not in by_id:
            raise ValueError(f"protocol references unknown case {case_id!r}")
        targets = by_id[case_id].get("same_time_targets", {})
        for observable in required:
            if observable not in targets:
                raise ValueError(f"required observable {observable!r} missing for case {case_id!r}")
            _collect_window(targets[observable], observable)
