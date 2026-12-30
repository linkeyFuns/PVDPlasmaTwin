"""Canonical species registry for PlasmaState v0.1.

Only canonical IDs are used inside PVDPlasmaTwin.  Aliases are accepted only at
explicit import/export boundaries (for example when mapping legacy or external
datasets).  ``Ar*`` is an effective lumped pool for global-model bookkeeping and
must never be interpreted as a spectroscopic level population.
"""

from __future__ import annotations

from dataclasses import dataclass

ELECTRON_SPECIES_ID = "e"


@dataclass(frozen=True)
class SpeciesSpec:
    id: str
    symbol: str
    charge: int
    role: str
    display_name: str
    effective_lumped: bool = False
    allowed_in_phase1: bool = False
    notes: str = ""


SPECIES_REGISTRY: dict[str, SpeciesSpec] = {
    "Ar": SpeciesSpec(
        id="Ar",
        symbol="Ar",
        charge=0,
        role="neutral_ground",
        display_name="Ar ground state",
        allowed_in_phase1=True,
        notes="Ground-state argon neutral.",
    ),
    "Ar+": SpeciesSpec(
        id="Ar+",
        symbol="Ar",
        charge=1,
        role="ion",
        display_name="Ar+ ion",
        allowed_in_phase1=True,
        notes="Singly charged argon ion; only ion species in Phase 1.",
    ),
    "Ar*": SpeciesSpec(
        id="Ar*",
        symbol="Ar",
        charge=0,
        role="effective_lumped",
        display_name="Lumped excited Ar effective pool",
        effective_lumped=True,
        allowed_in_phase1=True,
        notes=(
            "Optional effective excited-argon pool for global-model stepwise "
            "ionization and energy bookkeeping. Not a spectroscopic level; do "
            "not pass to a CR/spectral solver as a physical level density."
        ),
    ),
    "Al": SpeciesSpec(
        id="Al",
        symbol="Al",
        charge=0,
        role="neutral_ground",
        display_name="Al ground state",
        notes="Reserved for Phase 2 (Ar-metal DCMS); not enabled in Phase 1.",
    ),
    "Al+": SpeciesSpec(
        id="Al+",
        symbol="Al",
        charge=1,
        role="ion",
        display_name="Al+ ion",
        notes="Reserved for Phase 2 (Ar-metal DCMS); not enabled in Phase 1.",
    ),
    "Cu": SpeciesSpec(
        id="Cu",
        symbol="Cu",
        charge=0,
        role="neutral_ground",
        display_name="Cu ground state",
        notes="Reserved for Phase 2 (Ar-metal DCMS); not enabled in Phase 1.",
    ),
    "Cu+": SpeciesSpec(
        id="Cu+",
        symbol="Cu",
        charge=1,
        role="ion",
        display_name="Cu+ ion",
        notes="Reserved for Phase 2 (Ar-metal DCMS); not enabled in Phase 1.",
    ),
}

PHASE1_REQUIRED_SPECIES = ("Ar", "Ar+")
PHASE1_OPTIONAL_SPECIES = ("Ar*",)

# Aliases are for versioned import/export boundaries only.
SPECIES_ALIASES: dict[str, str] = {
    "Ar I": "Ar",
    "ArI": "Ar",
    "Ar(0)": "Ar",
    "Ar II": "Ar+",
    "ArII": "Ar+",
    "Ar+": "Ar+",
    "Ar II*": "Ar+",
    "Ar*": "Ar*",
    "Ar*_eff": "Ar*",
    "Al I": "Al",
    "AlI": "Al",
    "Al II": "Al+",
    "AlII": "Al+",
    "Cu I": "Cu",
    "CuI": "Cu",
    "Cu II": "Cu+",
    "CuII": "Cu+",
}


def canonical_species_id(name: str) -> str:
    """Return the canonical species ID or raise ValueError."""
    if not isinstance(name, str):
        raise ValueError(f"species name must be a string, got {type(name).__name__}")
    text = name.strip()
    if not text:
        raise ValueError("species name must not be empty")
    if text in SPECIES_REGISTRY:
        return text
    if text in SPECIES_ALIASES:
        return SPECIES_ALIASES[text]
    if text.lower() == ELECTRON_SPECIES_ID:
        return ELECTRON_SPECIES_ID
    allowed = ", ".join(sorted(SPECIES_REGISTRY))
    raise ValueError(f"unknown species {name!r}; canonical registry: {allowed}")


def get_species_spec(name: str) -> SpeciesSpec:
    canonical = canonical_species_id(name)
    if canonical == ELECTRON_SPECIES_ID:
        raise ValueError("electrons are represented by electron_density_m3, not the species registry")
    return SPECIES_REGISTRY[canonical]


def is_known_species(name: str) -> bool:
    try:
        canonical = canonical_species_id(name)
    except ValueError:
        return False
    return canonical in SPECIES_REGISTRY


def phase1_species_issues(species_ids) -> list[str]:
    """Return human-readable issues for Phase 1 species restrictions."""
    canonical = [canonical_species_id(s) for s in species_ids]
    issues: list[str] = []
    for required in PHASE1_REQUIRED_SPECIES:
        if required not in canonical:
            issues.append(f"Phase 1 requires species {required!r}")
    for sid in canonical:
        spec = SPECIES_REGISTRY[sid]
        if not spec.allowed_in_phase1:
            issues.append(
                f"species {sid!r} is not enabled in Phase 1; it is reserved for a later phase"
            )
    return issues
