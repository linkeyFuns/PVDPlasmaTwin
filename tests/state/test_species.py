"""Tests for the canonical species registry and aliases."""

from __future__ import annotations

import pytest

from pvdplasmatwin.state import (
    ELECTRON_SPECIES_ID,
    canonical_species_id,
    get_species_spec,
    is_known_species,
    phase1_species_issues,
)


@pytest.mark.parametrize(
    ("raw", "expected"),
    [
        ("Ar", "Ar"),
        ("Ar I", "Ar"),
        ("ArI", "Ar"),
        ("Ar II", "Ar+"),
        ("ArII", "Ar+"),
        ("Ar+", "Ar+"),
        ("Ar*", "Ar*"),
        ("Ar*_eff", "Ar*"),
        ("Al II", "Al+"),
        ("CuI", "Cu"),
        (" e ", ELECTRON_SPECIES_ID),
    ],
)
def test_canonical_species_aliases(raw, expected):
    assert canonical_species_id(raw) == expected


def test_unknown_or_empty_species_is_rejected():
    with pytest.raises(ValueError, match="unknown species"):
        canonical_species_id("Xe++")
    with pytest.raises(ValueError, match="must not be empty"):
        canonical_species_id("   ")
    with pytest.raises(ValueError, match="must be a string"):
        canonical_species_id(3)  # type: ignore[arg-type]
    assert not is_known_species("Xe")
    assert is_known_species("Ar II")


def test_effective_lumped_flag_and_electron_rejection():
    spec = get_species_spec("Ar*")
    assert spec.effective_lumped is True
    assert spec.role == "effective_lumped"
    assert get_species_spec("Ar").allowed_in_phase1 is True
    with pytest.raises(ValueError, match="electron_density_m3"):
        get_species_spec("e")


def test_phase1_species_issues_cover_required_optional_and_reserved():
    assert phase1_species_issues(["Ar", "Ar+"]) == []
    assert phase1_species_issues(["Ar I", "Ar II", "Ar*"]) == []
    issues = phase1_species_issues(["Ar"])
    assert any("Ar+" in item for item in issues)
    issues = phase1_species_issues(["Ar", "Ar+", "Al"])
    assert any("Al" in item and "not enabled in Phase 1" in item for item in issues)
