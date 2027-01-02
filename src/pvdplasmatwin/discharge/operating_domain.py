"""Operating-point classification separating numerical, validity and maintenance labels."""

from __future__ import annotations

from typing import Any, Mapping

OPERATING_CLASSIFICATION_LABELS = (
    "stable_maintained",
    "ignition_limited",
    "periodic_extinction",
    "out_of_validity_domain",
    "numerical_failure",
)

DEFAULT_DEPLETION_LIMIT = 0.98
DEFAULT_PEAK_NE_THRESHOLD_M3 = 1.0e16


def classify_periodic_operating_point(
    *,
    within_rates_validity_main_current_phase: bool,
    current_maintained_during_main_current_phase: bool,
    current_maintained_during_active_phase: bool,
    max_ir_argon_depletion_fraction: float,
    peak_ne_ir_m3: float,
    depletion_limit: float = DEFAULT_DEPLETION_LIMIT,
    peak_ne_threshold_m3: float = DEFAULT_PEAK_NE_THRESHOLD_M3,
) -> dict[str, Any]:
    """Classify a converged periodic solution with explicit criteria priority.

    Ignition limitation (fails full active-phase maintenance while holding in
    the main-current phase) is evaluated before stable maintenance, and stable
    maintenance requires maintenance across the complete active phase.
    """
    within_main = bool(within_rates_validity_main_current_phase)
    maintained_main = bool(current_maintained_during_main_current_phase)
    maintained_active = bool(current_maintained_during_active_phase)
    max_dep = float(max_ir_argon_depletion_fraction)
    peak_ne = float(peak_ne_ir_m3)

    if not within_main:
        classification = "out_of_validity_domain"
        maintenance = "not_assessed_out_of_validity_domain"
        validity = "outside_rates_validity_domain"
    elif not maintained_main:
        classification = "periodic_extinction"
        maintenance = "not_maintained_main_current_phase"
        validity = "within_rates_validity_main_current_phase"
    elif not maintained_active:
        classification = "ignition_limited"
        maintenance = "maintained_main_phase_only_not_full_active_phase"
        validity = "within_rates_validity_main_current_phase"
    elif max_dep >= depletion_limit or peak_ne <= peak_ne_threshold_m3:
        classification = "periodic_extinction"
        maintenance = (
            "depleted_or_low_density_after_active_phase"
            if maintained_active
            else "not_maintained_active_phase"
        )
        validity = "within_rates_validity_main_current_phase"
    else:
        classification = "stable_maintained"
        maintenance = "maintained_main_and_active_phase"
        validity = "within_rates_validity_main_current_phase"

    return {
        "classification": classification,
        "numerical_convergence": "converged_periodic_solution",
        "physical_validity": validity,
        "discharge_maintenance": maintenance,
        "criteria": {
            "within_rates_validity_main_current_phase": within_main,
            "current_maintained_during_main_current_phase": maintained_main,
            "current_maintained_during_active_phase": maintained_active,
            "max_ir_argon_depletion_fraction": max_dep,
            "depletion_limit": float(depletion_limit),
            "peak_ne_ir_m3": peak_ne,
            "peak_ne_threshold_m3": float(peak_ne_threshold_m3),
        },
    }


def classify_failed_periodic_attempt(
    error: BaseException | None = None,
    *,
    event: str | None = None,
    period_index: int | None = None,
) -> dict[str, Any]:
    """Explicit numerical-failure label; never reports physical validity."""
    event_label = event
    if event_label is None and error is not None:
        event_label = getattr(error, "event", None)
    if event_label is None and isinstance(error, BaseException):
        event_label = type(error).__name__
    return {
        "classification": "numerical_failure",
        "numerical_convergence": "not_converged",
        "physical_validity": "not_assessed_numerical_failure",
        "discharge_maintenance": "not_assessed_numerical_failure",
        "failure_event": event_label,
        "failure_period_index": period_index,
        "message": None if error is None else str(error),
    }


def summary_labels(row: Mapping[str, Any]) -> dict[str, Any]:
    """Normalize legacy scan rows into the three explicit assessment axes."""
    status = str(row.get("status", ""))
    if status != "completed" and row.get("classification") == "numerical_failure":
        return {
            "numerical_convergence": "not_converged",
            "physical_validity": "not_assessed_numerical_failure",
            "discharge_maintenance": "not_assessed_numerical_failure",
        }
    return {
        "numerical_convergence": row.get("numerical_convergence", "converged_periodic_solution"),
        "physical_validity": row.get("physical_validity", "unknown"),
        "discharge_maintenance": row.get("discharge_maintenance", "unknown"),
    }
