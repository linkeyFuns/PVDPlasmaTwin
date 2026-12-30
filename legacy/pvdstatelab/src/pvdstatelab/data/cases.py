"""Traceable parameter cases and observation metadata.

No material constants are invented here.  Values in the synthetic case are
explicitly marked as synthetic and are only intended for numerical and
inferential method validation.
"""

from __future__ import annotations

from pvdstatelab.physics.parameters import BergParameters

OXYGEN_MOLAR_MASS_KG_MOL = 0.031998  # O2, physical constant (NIST/CIAAW)

CASE_INFO: dict[str, dict[str, str]] = {
    "literature_berg2005": {
        "label": "文献可追溯案例（Berg & Nyberg 2005 / Gudmundsson 2020 图 12 参数）",
        "short_label": "文献案例 Berg2005",
        "provenance": (
            "S_p=80 L/s, A_t=150 cm^2, A_s=2500 cm^2, I_D=0.5 A, Y_MM=1.5, "
            "Y_CC=0.3, S_RG=1 取自 Gudmundsson (2020) 图 12/13 说明（转引 Berg & Nyberg 2005）。"
            "J_i=I_D/A_t。V=50 L、n=1e19 m^-2、z=2、T=300 K、O2 为补充设定；"
            "Y_CC=0.3 按 z=2 映射为每离子化合物化学式单位数。"
        ),
        "status": "literature_traceable_with_synthetic_completion",
    },
    "synthetic_lab": {
        "label": "合成实验室案例（全部为明确标注的合成参数）",
        "short_label": "合成案例 synthetic_lab",
        "provenance": (
            "全部数值为合成设定，仅用于展示迟滞、动态响应与反演方法，不代表任何真实材料或设备。"
            "y_m=0.9 与 y_c=0.10 的量级参考 Gudmundsson (2020) 第 5 节所述金属/氧化物溅射产额差异。"
        ),
        "status": "synthetic",
    },
}

DEFAULT_NOISE: dict[str, dict[str, float]] = {
    "p_Pa": {"relative": 0.02, "absolute": 1.0e-5},
    "rel_flux": {"relative": 0.015, "absolute": 1.0e-4},
    "oes": {"relative": 0.015, "absolute": 1.0e-4},
}

CHANNEL_INFO: dict[str, dict[str, str]] = {
    "p_Pa": {
        "label": "反应气体分压 p",
        "unit": "Pa",
        "virtual_sensor": "质谱/电容薄膜规等效的混合腔分压观测",
    },
    "rel_flux": {
        "label": "相对沉积通量 Φ_rel",
        "unit": "1",
        "virtual_sensor": "石英微天平/沉积速率等效的归一化金属原子通量",
    },
    "oes": {
        "label": "归一化金属发射强度（OES 代理）",
        "unit": "1",
        "virtual_sensor": "与靶面金属分数 (1-theta_t) 成正比的已校准虚拟光发射信号",
    },
}

FIT_PARAM_NAMES = ["alpha_target", "alpha_collector", "yield_compound"]


def literature_case() -> BergParameters:
    """Parameters traceable to the Berg & Nyberg case as tabulated by Gudmundsson."""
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
    )


def synthetic_case() -> BergParameters:
    """Explicitly synthetic parameter set used for inference validation."""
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
    )


def get_case(name: str) -> BergParameters:
    if name == "synthetic_lab":
        return synthetic_case()
    if name == "literature_berg2005":
        return literature_case()
    raise KeyError(f"Unknown case {name!r}")


def default_fit_setup(case_name: str = "synthetic_lab") -> dict:
    """Default parameter bounds and initial guesses for inversion."""
    if case_name == "literature_berg2005":
        return {
            "param_names": list(FIT_PARAM_NAMES),
            "initial": {"alpha_target": 0.75, "alpha_collector": 0.75, "yield_compound": 0.20},
            "lower": {"alpha_target": 0.05, "alpha_collector": 0.05, "yield_compound": 0.02},
            "upper": {"alpha_target": 1.0, "alpha_collector": 1.0, "yield_compound": 0.60},
        }
    return {
        "param_names": list(FIT_PARAM_NAMES),
        "initial": {"alpha_target": 0.24, "alpha_collector": 0.15, "yield_compound": 0.14},
        "lower": {"alpha_target": 0.02, "alpha_collector": 0.01, "yield_compound": 0.02},
        "upper": {"alpha_target": 0.50, "alpha_collector": 0.40, "yield_compound": 0.30},
    }
