"""Berg reactive-sputtering parameters, unit conversions and traceable cases.

Phase 4 migrates the legacy PVDStateLab Berg model into PVDPlasmaTwin's
``surface/`` layer.  The numerical equations are preserved (legacy regression
golden fixtures in ``results/phase4``), while the default case is an explicitly
synthetic Ar-N2-Al (AlN, z=1) closure.  Legacy O2 z=2 cases are retained only
for regression comparisons.

No material constants are invented: molar masses are standard physical
constants; alpha_t, alpha_s, yields and site densities are effective model
parameters and are explicitly marked synthetic unless a legacy literature
case is used (Berg & Nyberg 2005 / Gudmundsson 2020 O2 context).
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, fields, replace
import math
from typing import Any, Mapping

from pvdplasmatwin.constants import (
    AVOGADRO_PER_MOL,
    ELEMENTARY_CHARGE_C,
    KB_J_PER_K,
)

KB = KB_J_PER_K
ELECTRON_CHARGE = ELEMENTARY_CHARGE_C
AVOGADRO = AVOGADRO_PER_MOL

# 1 sccm = 1 cm^3/min at 101325 Pa and 273.15 K.
SCCM_TO_PA_M3_S = 101325.0 * 1.0e-6 / 60.0
L_S_TO_M3_S = 1.0e-3
L_TO_M3 = 1.0e-3
CM2_TO_M2 = 1.0e-4
MA_CM2_TO_A_M2 = 10.0

OXYGEN_MOLAR_MASS_KG_MOL = 0.031998  # O2 standard molar mass (physical constant)
NITROGEN_MOLAR_MASS_KG_MOL = 0.0280134  # N2 standard molar mass (physical constant)


@dataclass(frozen=True)
class BergParameters:
    """Parameters of the site-balanced dynamic Berg model (all SI).

    The equations are identical to the legacy Berg (2005) ODE for a diatomic
    reactive gas X2 forming a compound MX_z:

      - reactive gas molecule molar mass M [kg/mol]
      - z reactive atoms per metal atom in the compound (AlN: z=1; legacy O2
        demonstration: z=2)
      - alpha_target / alpha_collector: sticking coefficients on bare metal sites
      - yield_metal / yield_compound: effective sputtered metal atoms / compound
        formula units per incident ion at the reference ion energy
      - site_density_target_m2 / site_density_collector_m2: areal site densities
      - secondary_electron_yield: used to relate ion_current_density to ion flux
        Phi_i = J_i / (e (1 + gamma_see)); set zero when J_i is already an
        effective ion flux equivalent
      - surface_rarefaction_factor: effective factor in (0, 1] multiplying the
        Hertz-Knudsen reactive-gas flux at surfaces (Phase 4 effective gas
        rarefaction coupling from PlasmaState; default 1.0 reproduces legacy
        behaviour exactly)
    """

    pumping_speed_m3_s: float = 15.0e-3
    chamber_volume_m3: float = 40.0e-3
    target_area_m2: float = 80.0e-4
    collector_area_m2: float = 2000.0e-4
    ion_current_density_A_m2: float = 40.0
    gas_temperature_K: float = 300.0
    reactive_gas_molar_mass_kg_mol: float = NITROGEN_MOLAR_MASS_KG_MOL
    stoichiometry_z: float = 1.0
    alpha_target: float = 0.15
    alpha_collector: float = 0.08
    yield_metal: float = 0.9
    yield_compound: float = 0.10
    site_density_target_m2: float = 1.0e19
    site_density_collector_m2: float = 1.0e19
    secondary_electron_yield: float = 0.0
    surface_rarefaction_factor: float = 1.0

    def __post_init__(self) -> None:
        values = asdict(self)
        for name, value in values.items():
            if not math.isfinite(float(value)):
                raise ValueError(f"{name} must be finite, got {value!r}")
            object.__setattr__(self, name, float(value))
        strictly_positive = (
            "pumping_speed_m3_s",
            "chamber_volume_m3",
            "target_area_m2",
            "collector_area_m2",
            "ion_current_density_A_m2",
            "gas_temperature_K",
            "reactive_gas_molar_mass_kg_mol",
            "stoichiometry_z",
            "yield_metal",
            "site_density_target_m2",
            "site_density_collector_m2",
            "surface_rarefaction_factor",
        )
        for name in strictly_positive:
            if getattr(self, name) <= 0.0:
                raise ValueError(f"{name} must be > 0, got {getattr(self, name)!r}")
        if not 0.0 < self.alpha_target <= 1.0:
            raise ValueError("alpha_target must lie in (0, 1]")
        if not 0.0 < self.alpha_collector <= 1.0:
            raise ValueError("alpha_collector must lie in (0, 1]")
        if self.yield_compound < 0.0:
            raise ValueError("yield_compound must be >= 0")
        if self.secondary_electron_yield < 0.0:
            raise ValueError("secondary_electron_yield must be >= 0")

    @property
    def reactive_gas_mass_kg(self) -> float:
        return self.reactive_gas_molar_mass_kg_mol / AVOGADRO

    @property
    def flux_coefficient_m2_s_pa(self) -> float:
        """Hertz-Knudsen coefficient kappa (ideal) in Gamma = kappa p."""
        m = self.reactive_gas_mass_kg
        return 1.0 / math.sqrt(2.0 * math.pi * m * KB * self.gas_temperature_K)

    @property
    def effective_flux_coefficient_m2_s_pa(self) -> float:
        """Surface reactive-gas flux coefficient including rarefaction factor."""
        return self.surface_rarefaction_factor * self.flux_coefficient_m2_s_pa

    @property
    def ion_flux_m2_s(self) -> float:
        return self.ion_current_density_A_m2 / (
            ELECTRON_CHARGE * (1.0 + self.secondary_electron_yield)
        )

    @property
    def molecules_per_compound_site(self) -> float:
        return 0.5 * self.stoichiometry_z

    def to_dict(self) -> dict[str, float]:
        return {name: float(value) for name, value in asdict(self).items()}

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "BergParameters":
        valid = {f.name for f in fields(cls)}
        unknown = set(data) - valid
        if unknown:
            raise ValueError(f"Unknown parameter(s): {sorted(unknown)}")
        return cls(**{k: float(v) for k, v in data.items()})

    def with_updates(self, **changes: float) -> "BergParameters":
        return replace(self, **changes)


def al_n2_synthetic_case() -> BergParameters:
    """Explicitly synthetic Ar-N2-Al (AlN, z=1) parameter set for Phase 4."""
    return BergParameters(
        pumping_speed_m3_s=15.0e-3,
        chamber_volume_m3=40.0e-3,
        target_area_m2=80.0e-4,
        collector_area_m2=2000.0e-4,
        ion_current_density_A_m2=40.0,
        gas_temperature_K=300.0,
        reactive_gas_molar_mass_kg_mol=NITROGEN_MOLAR_MASS_KG_MOL,
        stoichiometry_z=1.0,
        alpha_target=0.15,
        alpha_collector=0.08,
        yield_metal=0.9,
        yield_compound=0.10,
        site_density_target_m2=1.0e19,
        site_density_collector_m2=1.0e19,
        secondary_electron_yield=0.0,
        surface_rarefaction_factor=1.0,
    )


def legacy_synthetic_o2_case() -> BergParameters:
    """Legacy PVDStateLab ``synthetic_lab`` O2 z=2 case (regression only)."""
    return BergParameters(
        pumping_speed_m3_s=15.0e-3,
        chamber_volume_m3=40.0e-3,
        target_area_m2=80.0e-4,
        collector_area_m2=2000.0e-4,
        ion_current_density_A_m2=40.0,
        gas_temperature_K=300.0,
        reactive_gas_molar_mass_kg_mol=OXYGEN_MOLAR_MASS_KG_MOL,
        stoichiometry_z=2.0,
        alpha_target=0.15,
        alpha_collector=0.08,
        yield_metal=0.9,
        yield_compound=0.10,
        site_density_target_m2=1.0e19,
        site_density_collector_m2=1.0e19,
        secondary_electron_yield=0.0,
        surface_rarefaction_factor=1.0,
    )


def legacy_literature_o2_case() -> BergParameters:
    """Legacy ``literature_berg2005`` O2 z=2 case (regression only)."""
    target_area_m2 = 150.0e-4
    return BergParameters(
        pumping_speed_m3_s=80.0e-3,
        chamber_volume_m3=50.0e-3,
        target_area_m2=target_area_m2,
        collector_area_m2=2500.0e-4,
        ion_current_density_A_m2=0.5 / target_area_m2,
        gas_temperature_K=300.0,
        reactive_gas_molar_mass_kg_mol=OXYGEN_MOLAR_MASS_KG_MOL,
        stoichiometry_z=2.0,
        alpha_target=1.0,
        alpha_collector=1.0,
        yield_metal=1.5,
        yield_compound=0.3,
        site_density_target_m2=1.0e19,
        site_density_collector_m2=1.0e19,
        secondary_electron_yield=0.0,
        surface_rarefaction_factor=1.0,
    )


CASE_INFO: dict[str, dict[str, str]] = {
    "al_n2_synthetic": {
        "label": "合成 Ar-N2-Al / AlN 案例（z=1，全部为合成有效参数）",
        "status": "synthetic",
        "gas": "N2",
        "film": "AlN",
        "provenance": "全部参数为合成有效设定，仅用于 Phase 4 迁移回归、迟滞/工艺窗口与双向耦合方法验证；不代表真实 Al-N2 表面参数或装置。N2 摩尔质量为标准物理常数 0.0280134 kg/mol，z=1 为 AlN 化学计量。",
    },
    "legacy_synthetic_o2": {
        "label": "旧版合成 O2 z=2 案例（迁移回归）",
        "status": "synthetic_legacy",
        "gas": "O2",
        "film": "MO2_generic",
        "provenance": "Legacy PVDStateLab synthetic_lab 原参数（S_p=15 L/s, V=40 L, A_t=80 cm2, A_s=2000 cm2, J_i=40 A/m2, alpha_t=0.15, alpha_s=0.08, Y_m=0.9, Y_c=0.10, z=2）；仅用于回归对比。",
    },
    "legacy_literature_o2": {
        "label": "旧版文献可追溯 O2 案例（迁移回归）",
        "status": "literature_traceable_with_synthetic_completion",
        "gas": "O2",
        "film": "MO2_generic",
        "provenance": "S_p=80 L/s, A_t=150 cm2, A_s=2500 cm2, I_D=0.5 A, Y_MM=1.5, Y_CC=0.3, S_RG=1 取自 Gudmundsson (2020) 图 12/13 转引 Berg & Nyberg (2005)；V=50 L、n=1e19 m^-2、z=2、T=300 K、O2 为补充设定；仅用于回归对比。",
    },
}


def get_case(name: str) -> BergParameters:
    if name == "al_n2_synthetic":
        return al_n2_synthetic_case()
    if name == "legacy_synthetic_o2":
        return legacy_synthetic_o2_case()
    if name == "legacy_literature_o2":
        return legacy_literature_o2_case()
    raise KeyError(f"Unknown Berg case {name!r}")
