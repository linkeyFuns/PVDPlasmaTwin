"""Physical constants, unit conversions and validated parameter containers.

All model equations use SI units internally.  UI-friendly units are converted
only at the boundary through the explicit constants below.
"""

from __future__ import annotations

from dataclasses import asdict, dataclass, fields, replace
import math
from typing import Any, Mapping

KB = 1.380649e-23  # J/K (exact SI)
ELECTRON_CHARGE = 1.602176634e-19  # C (exact SI)
AVOGADRO = 6.02214076e23  # 1/mol (exact SI)

# 1 sccm = 1 cm^3/min at 101325 Pa and 273.15 K.
SCCM_TO_PA_M3_S = 101325.0 * 1.0e-6 / 60.0
L_S_TO_M3_S = 1.0e-3
L_TO_M3 = 1.0e-3
CM2_TO_M2 = 1.0e-4
MA_CM2_TO_A_M2 = 10.0


@dataclass(frozen=True)
class BergParameters:
    """Parameters of the site-balanced dynamic Berg model (all SI).

    Parameters
    ----------
    pumping_speed_m3_s : float
        Effective pumping speed for the reactive gas, S_p [m^3/s].
    chamber_volume_m3 : float
        Well-mixed chamber volume, V [m^3].
    target_area_m2 : float
        Eroded target area, A_t [m^2].
    collector_area_m2 : float
        Total collecting area (substrate + walls treated as one surface), A_s [m^2].
    ion_current_density_A_m2 : float
        Effective ion current density to the target, J_i [A/m^2], defined after
        secondary-electron correction: Phi_i = J_i / (e (1 + gamma_see)).
    gas_temperature_K : float
        Gas temperature, T [K].
    reactive_gas_molar_mass_kg_mol : float
        Molar mass of the reactive gas molecule, M [kg/mol].
    stoichiometry_z : float
        Reactive atoms per metal atom in the compound MR_z (default 2, oxide-like).
    alpha_target : float
        Reactive-gas sticking/chemisorption probability on bare target metal, in (0, 1].
    alpha_collector : float
        Reactive-gas sticking/chemisorption probability on bare collector metal, in (0, 1].
    yield_metal : float
        Metal atoms sputtered per incident ion from a metallic target site, Y_m.
    yield_compound : float
        Compound formula units sputtered per incident ion from a compound site, Y_c.
    site_density_target_m2 : float
        Areal density of metal-atom sites on the target, n_t [sites/m^2].
    site_density_collector_m2 : float
        Areal density of metal-atom sites on the collector, n_s [sites/m^2].
    secondary_electron_yield : float
        Secondary-electron yield gamma_see used to convert current density to ion flux.
        Set to 0 when ion_current_density_A_m2 is already an effective ion current density.
    """

    pumping_speed_m3_s: float = 15.0e-3
    chamber_volume_m3: float = 40.0e-3
    target_area_m2: float = 80.0e-4
    collector_area_m2: float = 2000.0e-4
    ion_current_density_A_m2: float = 40.0
    gas_temperature_K: float = 300.0
    reactive_gas_molar_mass_kg_mol: float = 0.031998
    stoichiometry_z: float = 2.0
    alpha_target: float = 0.15
    alpha_collector: float = 0.08
    yield_metal: float = 0.9
    yield_compound: float = 0.10
    site_density_target_m2: float = 1.0e19
    site_density_collector_m2: float = 1.0e19
    secondary_electron_yield: float = 0.0

    def __post_init__(self) -> None:
        values = asdict(self)
        for name, value in values.items():
            if not math.isfinite(float(value)):
                raise ValueError(f"{name} must be finite, got {value!r}")
        strictly_positive = [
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
        ]
        for name in strictly_positive:
            if values[name] <= 0.0:
                raise ValueError(f"{name} must be > 0, got {values[name]!r}")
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
        """Hertz-Knudsen coefficient kappa in Gamma_RG = kappa * p [m^-2 s^-1 Pa^-1]."""
        m = self.reactive_gas_mass_kg
        return 1.0 / math.sqrt(2.0 * math.pi * m * KB * self.gas_temperature_K)

    @property
    def ion_flux_m2_s(self) -> float:
        """Ion flux Phi_i = J_i / (e (1 + gamma_see)) [ions m^-2 s^-1]."""
        return self.ion_current_density_A_m2 / (
            ELECTRON_CHARGE * (1.0 + self.secondary_electron_yield)
        )

    @property
    def molecules_per_compound_site(self) -> float:
        """Reactive-gas molecules bound per compound site: z/2 for a diatomic gas."""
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


PARAMETER_METADATA: dict[str, dict[str, str]] = {
    "pumping_speed_m3_s": {
        "label": "抽速 S_p",
        "ui_unit": "L/s",
        "si_unit": "m^3/s",
        "group": "腔室与气体",
        "meaning": "反应气体有效抽速",
    },
    "chamber_volume_m3": {
        "label": "腔室体积 V",
        "ui_unit": "L",
        "si_unit": "m^3",
        "group": "腔室与气体",
        "meaning": "充分混合的腔室体积",
    },
    "target_area_m2": {
        "label": "靶面积 A_t",
        "ui_unit": "cm^2",
        "si_unit": "m^2",
        "group": "靶与放电",
        "meaning": "受离子轰击的靶面积",
    },
    "collector_area_m2": {
        "label": "收集面积 A_s",
        "ui_unit": "cm^2",
        "si_unit": "m^2",
        "group": "收集面",
        "meaning": "基片与腔壁合并的收集面积",
    },
    "ion_current_density_A_m2": {
        "label": "离子电流密度 J_i",
        "ui_unit": "mA/cm^2",
        "si_unit": "A/m^2",
        "group": "靶与放电",
        "meaning": "有效离子电流密度",
    },
    "gas_temperature_K": {
        "label": "气体温度 T",
        "ui_unit": "K",
        "si_unit": "K",
        "group": "腔室与气体",
        "meaning": "理想气体温度",
    },
    "reactive_gas_molar_mass_kg_mol": {
        "label": "反应气体摩尔质量 M",
        "ui_unit": "g/mol",
        "si_unit": "kg/mol",
        "group": "腔室与气体",
        "meaning": "反应气体分子摩尔质量",
    },
    "stoichiometry_z": {
        "label": "化学计量数 z",
        "ui_unit": "1",
        "si_unit": "1",
        "group": "表面化学",
        "meaning": "化合物 MR_z 中每个金属原子的反应原子数",
    },
    "alpha_target": {
        "label": "靶粘附系数 α_t",
        "ui_unit": "1",
        "si_unit": "1",
        "group": "表面化学",
        "meaning": "裸金属靶位点上反应气体分子的化学吸附概率",
    },
    "alpha_collector": {
        "label": "收集面粘附系数 α_s",
        "ui_unit": "1",
        "si_unit": "1",
        "group": "表面化学",
        "meaning": "裸金属收集面上反应气体分子的化学吸附概率",
    },
    "yield_metal": {
        "label": "金属溅射产额 Y_m",
        "ui_unit": "atoms/ion",
        "si_unit": "atoms/ion",
        "group": "溅射",
        "meaning": "金属靶面每入射离子溅射的金属原子数",
    },
    "yield_compound": {
        "label": "化合物溅射产额 Y_c",
        "ui_unit": "formula units/ion",
        "si_unit": "formula units/ion",
        "group": "溅射",
        "meaning": "化合物靶面每入射离子溅射的化合物化学式单位数",
    },
    "site_density_target_m2": {
        "label": "靶位点密度 n_t",
        "ui_unit": "1e19 m^-2",
        "si_unit": "m^-2",
        "group": "表面化学",
        "meaning": "靶面金属原子位点面密度",
    },
    "site_density_collector_m2": {
        "label": "收集面位点密度 n_s",
        "ui_unit": "1e19 m^-2",
        "si_unit": "m^-2",
        "group": "表面化学",
        "meaning": "收集面金属原子位点面密度",
    },
    "secondary_electron_yield": {
        "label": "二次电子产额 γ_see",
        "ui_unit": "1",
        "si_unit": "1",
        "group": "靶与放电",
        "meaning": "将电流密度换算为离子通量时的二次电子修正；默认 0 表示 J_i 已是有效离子电流密度",
    },
}
