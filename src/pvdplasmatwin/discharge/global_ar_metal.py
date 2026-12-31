"""Ar-Al / Ar-Cu 0D DCMS global model (Phase 2).

State vector (SI):
    [n_g (Ar), n_iA (Ar+), n_m (M), n_iM (M+), w_e (J/m^3)]

Quasineutrality is imposed algebraically: n_e = n_iA + n_iM.  Two positive ion
species are tracked separately, with species-specific Bohm speeds.  The metal
target is represented by an imposed total ion flux density Gamma_t [m^-2 s^-1]
(derived in Mode B from a measured DC current and secondary-electron yield).
Target ion loss per volume is R_t = (A_t / V) * Gamma_t; the sputtered metal
source is R_t * Y_M(E_i).  Target/wall ion losses neutralise Ar+ back to ground
Ar, while metal atoms/ions lost to walls/target/substrate leave the plasma.

This is an effective 0D closure with synthetic target and metal rate data in
the public benchmark; it is not a validated real-material or real-device model.
See docs/metal_model.md for equations, units and assumptions.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any

import numpy as np

from pvdplasmatwin.constants import (
    ARGON_MOLAR_MASS_KG_MOL,
    AVOGADRO_PER_MOL,
    ELECTRON_MASS_KG,
    ELEMENTARY_CHARGE_C,
    KB_J_PER_K,
)
from pvdplasmatwin.data.metal_targets import MetalTarget
from pvdplasmatwin.discharge.power import ion_impact_energy_eV
from pvdplasmatwin.data.rates import RateDataset, RateProcess, maxwellian_rate_coefficient
from pvdplasmatwin.state import canonical_species_id, get_species_spec

_TE_FROM_W_FACTOR = 2.0 / (3.0 * ELEMENTARY_CHARGE_C)


@dataclass(frozen=True)
class ArMetalParameters:
    """Parameters and closure choices for the Ar-metal 0D DCMS model."""

    volume_m3: float
    effective_wall_loss_area_m2: float
    target_area_m2: float
    absorbed_power_W: float
    target_ion_flux_m2_s: float
    ion_impact_energy_eV: float
    gas_pressure_Pa: float
    gas_temperature_K: float
    gas_exchange_frequency_per_s: float
    metal_loss_frequency_per_s: float
    edge_to_center_ratio: float = 1.0
    target_edge_to_center_ratio: float = 1.0
    wall_kinetic_energy_factor: float = 2.0
    wall_sheath_energy_eV: float = 0.0
    elastic_process_id: str = "ar_elastic_momentum_transfer"
    ionization_process_id: str = "ar_ionization"
    excitation_process_id: str = "ar_excitation_lumped"
    neutral_molar_mass_kg_mol: float = ARGON_MOLAR_MASS_KG_MOL
    eedf_n_points: int = 600
    jacobian_rel_step: float = 1.0e-6

    def __post_init__(self) -> None:
        positive = (
            "volume_m3",
            "effective_wall_loss_area_m2",
            "target_area_m2",
            "absorbed_power_W",
            "target_ion_flux_m2_s",
            "ion_impact_energy_eV",
            "gas_pressure_Pa",
            "gas_temperature_K",
            "metal_loss_frequency_per_s",
            "neutral_molar_mass_kg_mol",
            "target_edge_to_center_ratio",
        )
        for name in positive:
            value = float(getattr(self, name))
            if not math.isfinite(value) or value <= 0.0:
                raise ValueError(f"{name} must be finite and > 0")
            object.__setattr__(self, name, value)
        nonnegative = (
            "gas_exchange_frequency_per_s",
            "wall_kinetic_energy_factor",
            "wall_sheath_energy_eV",
        )
        for name in nonnegative:
            value = float(getattr(self, name))
            if not math.isfinite(value) or value < 0.0:
                raise ValueError(f"{name} must be finite and >= 0")
            object.__setattr__(self, name, value)
        for name in ("edge_to_center_ratio", "target_edge_to_center_ratio"):
            value = float(getattr(self, name))
            if not math.isfinite(value) or not 0.0 < value <= 1.0:
                raise ValueError(f"{name} must lie in (0, 1]")
            object.__setattr__(self, name, value)
        for key in ("elastic_process_id", "ionization_process_id", "excitation_process_id"):
            value = str(getattr(self, key)).strip()
            if not value:
                raise ValueError(f"{key} must not be empty")
            object.__setattr__(self, key, value)
        n_points = int(self.eedf_n_points)
        if n_points < 200:
            raise ValueError("eedf_n_points must be >= 200")
        object.__setattr__(self, "eedf_n_points", n_points)
        rel_step = float(self.jacobian_rel_step)
        if not math.isfinite(rel_step) or not 1.0e-9 <= rel_step <= 1.0e-2:
            raise ValueError("jacobian_rel_step must lie in [1e-9, 1e-2]")
        object.__setattr__(self, "jacobian_rel_step", rel_step)

    @property
    def reservoir_density_m3(self) -> float:
        return self.gas_pressure_Pa / (KB_J_PER_K * self.gas_temperature_K)

    @property
    def neutral_mass_kg(self) -> float:
        return self.neutral_molar_mass_kg_mol / AVOGADRO_PER_MOL


@dataclass
class ArMetalDiagnostics:
    """Pointwise closure diagnostics for one Ar-metal state."""

    n_e: float
    n_g: float
    n_iA: float
    n_m: float
    n_iM: float
    w_e: float
    Te: float
    mean_electron_energy_eV: float
    total_ar_density_m3: float
    total_metal_density_m3: float
    metal_ion_fraction: float
    metal_neutral_fraction_of_electrons: float
    u_b_ar: float
    u_b_metal: float
    nu_wall_ar: float
    nu_wall_metal: float
    eps_wall_eV: float
    target_ion_flux_m2_s: float
    target_ion_loss_per_volume_m3_s: float
    target_sputtered_metal_source_m3_s: float
    sputter_yield: float
    secondary_electron_yield: float
    ion_impact_energy_eV: float
    target_current_from_flux_A: float
    target_bohm_current_A: float
    target_current_ratio_bohm_to_measured: float
    wall_loss_ar_m3_s: float
    wall_loss_metal_m3_s: float
    target_loss_ar_m3_s: float
    target_loss_metal_m3_s: float
    ionization_source_ar_m3_s: float
    ionization_source_metal_m3_s: float
    electron_source_m3_s: float
    electron_loss_m3_s: float
    metal_neutral_loss_m3_s: float
    metal_total_loss_m3_s: float
    absorbed_power_density_W_m3: float
    p_inelastic_ar_W_m3: float
    p_inelastic_metal_W_m3: float
    p_elastic_ar_W_m3: float
    p_wall_W_m3: float
    total_loss_W_m3: float
    electron_particle_balance_residual_m3_s: float
    argon_nuclei_balance_residual_m3_s: float
    metal_nuclei_balance_residual_m3_s: float
    electron_energy_balance_residual_W_m3: float
    target_ion_sputter_consistency_residual_m3_s: float
    within_rates_validity: bool
    rate_coefficients_m3_s: dict[str, float]
    f_ground_ar: float
    f_ar_ion: float
    f_metal_neutral: float
    f_metal_ion: float
    f_electron_energy: float

    def to_dict(self) -> dict[str, Any]:
        return dict(self.__dict__)


class ArMetalGlobalModel:
    """Ar-Al / Ar-Cu 0D global model with two singly charged ion species."""

    _STATE_NAMES = (
        "ground_ar_density_m3",
        "ar_ion_density_m3",
        "metal_neutral_density_m3",
        "metal_ion_density_m3",
        "electron_energy_density_J_m3",
    )

    def __init__(
        self,
        ar_rates: RateDataset,
        metal_rates: RateDataset,
        target: MetalTarget,
        params: ArMetalParameters,
    ):
        if not isinstance(ar_rates, RateDataset):
            raise TypeError("ar_rates must be a RateDataset")
        if not isinstance(metal_rates, RateDataset):
            raise TypeError("metal_rates must be a RateDataset")
        if not isinstance(target, MetalTarget):
            raise TypeError("target must be a MetalTarget")
        if not isinstance(params, ArMetalParameters):
            raise TypeError("params must be ArMetalParameters")
        self.ar_rates = ar_rates
        self.metal_rates = metal_rates
        self.target = target
        self.params = params

        self._neutral_species = canonical_species_id(target.neutral_species_id)
        self._ion_species = canonical_species_id(target.ion_species_id)
        if get_species_spec(self._neutral_species).charge != 0:
            raise ValueError("target neutral species must have zero charge")
        if get_species_spec(self._ion_species).charge != 1:
            raise ValueError("target ion species must have charge +1")

        self._ar_processes: dict[str, RateProcess] = {
            "elastic": self._require_process(ar_rates, params.elastic_process_id, "elastic_momentum_transfer"),
            "ionization": self._require_process(ar_rates, params.ionization_process_id, "ionization"),
            "excitation": self._require_process(ar_rates, params.excitation_process_id, "excitation_lumped"),
        }
        self._metal_ionization = self._require_process(
            metal_rates, target.ionization_process_id, "ionization"
        )
        self._metal_excitation: RateProcess | None = None
        excitation_id = target.excitation_process_id or f"{target.element.lower()}_excitation_lumped"
        if excitation_id in metal_rates.processes:
            self._metal_excitation = self._require_process(
                metal_rates, excitation_id, "excitation_lumped"
            )
        elif target.excitation_process_id is not None:
            raise ValueError(
                f"rate dataset {metal_rates.dataset_id!r} lacks explicitly requested metal excitation process "
                f"{target.excitation_process_id!r}"
            )
        self._energy_loss_eV = {
            "ar_ionization": self._ar_processes["ionization"].energy_loss_eV,
            "ar_excitation": self._ar_processes["excitation"].energy_loss_eV,
            "metal_ionization": self._metal_ionization.energy_loss_eV,
            "metal_excitation": (
                self._metal_excitation.energy_loss_eV if self._metal_excitation is not None else 0.0
            ),
        }

        self._metal_mass_kg = target.molar_mass_kg_mol / AVOGADRO_PER_MOL
        self._mass_ar = params.neutral_mass_kg
        self._alpha_elastic_ar = 2.0 * ELECTRON_MASS_KG / self._mass_ar
        self._bohm_ar = math.sqrt(ELEMENTARY_CHARGE_C / self._mass_ar)
        self._bohm_metal = math.sqrt(ELEMENTARY_CHARGE_C / self._metal_mass_kg)
        self._wall_prefactor_ar = (
            params.edge_to_center_ratio * params.effective_wall_loss_area_m2 / params.volume_m3
        )
        self._wall_prefactor_metal = self._wall_prefactor_ar
        self._target_loss_per_volume = (
            params.target_area_m2 / params.volume_m3 * params.target_ion_flux_m2_s
        )
        self._sputter_yield = target.sputter_yield(params.ion_impact_energy_eV)
        self._secondary_electron_yield = target.secondary_electron_yield(
            params.ion_impact_energy_eV
        )
        self._metal_source_per_volume = self._target_loss_per_volume * self._sputter_yield
        self._target_current_from_flux_A = (
            ELEMENTARY_CHARGE_C
            * params.target_area_m2
            * (1.0 + self._secondary_electron_yield)
            * params.target_ion_flux_m2_s
        )
        self._rates_validity = _validity_bounds(ar_rates) or _validity_bounds(metal_rates)

    @staticmethod
    def _require_process(rates: RateDataset, process_id: str, expected_kind: str) -> RateProcess:
        try:
            process = rates.process(process_id)
        except KeyError as exc:
            raise ValueError(
                f"rate dataset {rates.dataset_id!r} lacks process {process_id!r}"
            ) from exc
        if process.kind != expected_kind:
            raise ValueError(
                f"process {process_id!r} has kind {process.kind!r}, expected {expected_kind!r}"
            )
        return process

    @property
    def state_size(self) -> int:
        return 5

    @property
    def energy_index(self) -> int:
        return 4

    @property
    def state_names(self) -> tuple[str, ...]:
        return self._STATE_NAMES

    @property
    def rates_validity_electron_temperature_eV(self) -> tuple[float, float] | None:
        return self._rates_validity

    @property
    def target_current_from_flux_A(self) -> float:
        return self._target_current_from_flux_A

    @property
    def sputter_yield(self) -> float:
        return self._sputter_yield

    @property
    def secondary_electron_yield(self) -> float:
        return self._secondary_electron_yield

    @property
    def target_loss_per_volume_m3_s(self) -> float:
        return self._target_loss_per_volume

    @property
    def metal_source_per_volume_m3_s(self) -> float:
        return self._metal_source_per_volume

    def _unpack(self, y) -> tuple[float, float, float, float, float]:
        arr = np.asarray(y, dtype=float)
        if arr.ndim != 1 or arr.size != 5:
            raise ValueError(f"state must be a 1-D vector of length 5; got shape {arr.shape}")
        if not np.all(np.isfinite(arr)):
            raise ValueError("state must contain only finite values")
        n_g, n_iA, n_m, n_iM, w = (float(v) for v in arr)
        if n_g <= 0.0 or w <= 0.0:
            raise ValueError(
                "state outside physical domain: ground Ar density and electron energy density "
                "must be strictly positive"
            )
        if n_iA < 0.0 or n_m < 0.0 or n_iM < 0.0:
            raise ValueError("ion and metal neutral densities must be non-negative")
        if n_iA + n_iM <= 0.0:
            raise ValueError("total ion density (electron density) must be strictly positive")
        return n_g, n_iA, n_m, n_iM, w

    @staticmethod
    def electron_temperature_from_state(y) -> float:
        arr = np.asarray(y, dtype=float)
        n_e = float(arr[1]) + float(arr[3])
        return _TE_FROM_W_FACTOR * float(arr[4]) / n_e

    def state_quantities(self, y) -> dict[str, float]:
        n_g, n_iA, n_m, n_iM, w = self._unpack(y)
        n_e = n_iA + n_iM
        te = _TE_FROM_W_FACTOR * w / n_e
        return {
            "ground_ar_density_m3": n_g,
            "ar_ion_density_m3": n_iA,
            "metal_neutral_density_m3": n_m,
            "metal_ion_density_m3": n_iM,
            "electron_density_m3": n_e,
            "electron_energy_density_J_m3": w,
            "electron_temperature_eV": te,
            "mean_electron_energy_eV": 1.5 * te,
            "total_ar_density_m3": n_g + n_iA,
            "total_metal_density_m3": n_m + n_iM,
            "metal_ion_fraction": n_iM / n_e,
        }

    def collisional_energy_loss_per_ionization(self, electron_temperature_eV: float) -> dict[str, float]:
        """Effective collisional energy loss per metal ionization [eV].

        epsilon_c = E_iz + (sum_j k_exc,j E_exc,j + k_el E_el) / k_iz.
        Current metal datasets provide ionization and lumped excitation; metal
        elastic momentum-transfer data are absent and recorded as missing.
        """
        te = float(electron_temperature_eV)
        if not math.isfinite(te) or te <= 0.0:
            raise ValueError("electron_temperature_eV must be finite and > 0")
        rates = self.rate_coefficients(te)
        k_iz = rates["metal_ionization"]
        if k_iz <= 0.0:
            return {"te_eV": te, "k_ionization_m3_s": k_iz, "epsilon_c_eV": float("nan"), "excitation_power_per_ionization_eV": 0.0, "excitation_rate_ratio": 0.0}
        e_iz = self._metal_ionization.energy_loss_at_temperature_eV(te)
        k_exc = rates.get("metal_excitation", 0.0)
        e_exc = self._metal_excitation.energy_loss_at_temperature_eV(te) if self._metal_excitation is not None else 0.0
        exc_per_iz = k_exc * e_exc / k_iz
        elastic_per_iz = 0.0
        return {
            "te_eV": te,
            "k_ionization_m3_s": k_iz,
            "k_excitation_m3_s": k_exc,
            "E_ionization_eV": e_iz,
            "E_excitation_eV": e_exc,
            "excitation_rate_ratio": k_exc / k_iz,
            "excitation_power_per_ionization_eV": exc_per_iz,
            "elastic_power_per_ionization_eV": elastic_per_iz,
            "metal_elastic_process_available": False,
            "epsilon_c_eV": e_iz + exc_per_iz + elastic_per_iz,
        }

    def rate_coefficients(self, electron_temperature_eV: float) -> dict[str, float]:
        te = float(electron_temperature_eV)
        if not math.isfinite(te) or te <= 0.0:
            raise ValueError("electron_temperature_eV must be finite and > 0")
        return self._rate_values(te)

    def _rate_values(self, te: float) -> dict[str, float]:
        n_points = self.params.eedf_n_points
        values = {
            "ar_elastic": maxwellian_rate_coefficient(
                self._ar_processes["elastic"], te, n_points=n_points
            ),
            "ar_ionization": maxwellian_rate_coefficient(
                self._ar_processes["ionization"], te, n_points=n_points
            ),
            "ar_excitation": maxwellian_rate_coefficient(
                self._ar_processes["excitation"], te, n_points=n_points
            ),
            "metal_ionization": maxwellian_rate_coefficient(
                self._metal_ionization, te, n_points=n_points
            ),
        }
        if self._metal_excitation is not None:
            values["metal_excitation"] = maxwellian_rate_coefficient(
                self._metal_excitation, te, n_points=n_points
            )
        return values

    def _evaluate_unpacked(
        self,
        n_g: float,
        n_iA: float,
        n_m: float,
        n_iM: float,
        w: float,
        rates: dict[str, float] | None = None,
    ) -> dict[str, float]:
        p = self.params
        e = ELEMENTARY_CHARGE_C
        n_e = n_iA + n_iM
        te = _TE_FROM_W_FACTOR * w / n_e
        if rates is None:
            rates = self._rate_values(te)
        k_el = rates["ar_elastic"]
        k_iz_ar = rates["ar_ionization"]
        k_exc = rates["ar_excitation"]
        k_iz_m = rates["metal_ionization"]
        k_exc_m = rates.get("metal_excitation", 0.0)

        u_b_ar = self._bohm_ar * math.sqrt(te)
        u_b_m = self._bohm_metal * math.sqrt(te)
        nu_wall_ar = self._wall_prefactor_ar * u_b_ar
        nu_wall_m = self._wall_prefactor_metal * u_b_m
        eps_wall = p.wall_kinetic_energy_factor * te + p.wall_sheath_energy_eV
        n_res = p.reservoir_density_m3
        nu_gas = p.gas_exchange_frequency_per_s
        nu_m_loss = p.metal_loss_frequency_per_s
        r_t = self._target_loss_per_volume
        s_m = self._metal_source_per_volume

        wall_loss_ar = nu_wall_ar * n_iA
        wall_loss_m = nu_wall_m * n_iM
        target_loss_ar = r_t * (n_iA / n_e)
        target_loss_m = r_t * (n_iM / n_e)
        total_ion_loss = wall_loss_ar + wall_loss_m + r_t

        source_ar = k_iz_ar * n_e * n_g
        source_m = k_iz_m * n_e * n_m
        refill = nu_gas * (n_res - n_g)
        metal_neutral_loss = nu_m_loss * n_m
        metal_total_loss = metal_neutral_loss + wall_loss_m + target_loss_m

        f_g = refill - source_ar + wall_loss_ar + target_loss_ar
        f_iA = source_ar - wall_loss_ar - target_loss_ar
        f_m = s_m - source_m - metal_neutral_loss
        f_iM = source_m - wall_loss_m - target_loss_m

        p_abs_density = p.absorbed_power_W / p.volume_m3
        p_inelastic_ar = e * n_e * n_g * (
            k_iz_ar * self._energy_loss_eV["ar_ionization"]
            + k_exc * self._energy_loss_eV["ar_excitation"]
        )
        metal_ion_loss = self._metal_ionization.energy_loss_at_temperature_eV(te)
        metal_exc_loss = (
            self._metal_excitation.energy_loss_at_temperature_eV(te)
            if self._metal_excitation is not None
            else 0.0
        )
        p_inelastic_m = e * n_e * n_m * (k_iz_m * metal_ion_loss + k_exc_m * metal_exc_loss)
        p_elastic_ar = self._alpha_elastic_ar * k_el * n_g * w
        p_wall = e * eps_wall * total_ion_loss
        total_loss = p_inelastic_ar + p_inelastic_m + p_elastic_ar + p_wall
        f_w = p_abs_density - total_loss

        electron_source = source_ar + source_m
        electron_loss = total_ion_loss
        i_target_flux = p.target_area_m2 * p.target_ion_flux_m2_s
        i_bohm = (
            e
            * p.target_area_m2
            * (1.0 + self._secondary_electron_yield)
            * p.target_edge_to_center_ratio
            * (n_iA * u_b_ar + n_iM * u_b_m)
        )
        return {
            "te": te,
            "n_e": n_e,
            "u_b_ar": u_b_ar,
            "u_b_metal": u_b_m,
            "nu_wall_ar": nu_wall_ar,
            "nu_wall_metal": nu_wall_m,
            "eps_wall": eps_wall,
            "n_res": n_res,
            "nu_gas": nu_gas,
            "nu_m_loss": nu_m_loss,
            "wall_loss_ar": wall_loss_ar,
            "wall_loss_metal": wall_loss_m,
            "target_loss_ar": target_loss_ar,
            "target_loss_metal": target_loss_m,
            "target_ion_loss_per_volume": r_t,
            "target_sputtered_metal_source": s_m,
            "ionization_source_ar": source_ar,
            "ionization_source_metal": source_m,
            "electron_source": electron_source,
            "electron_loss": electron_loss,
            "refill": refill,
            "metal_neutral_loss": metal_neutral_loss,
            "metal_total_loss": metal_total_loss,
            "f_ground_ar": f_g,
            "f_ar_ion": f_iA,
            "f_metal_neutral": f_m,
            "f_metal_ion": f_iM,
            "p_abs_density": p_abs_density,
            "p_inelastic_ar": p_inelastic_ar,
            "p_inelastic_metal": p_inelastic_m,
            "p_elastic_ar": p_elastic_ar,
            "p_wall": p_wall,
            "total_loss": total_loss,
            "f_electron_energy": f_w,
            "target_current_from_flux_A": self._target_current_from_flux_A,
            "target_bohm_current_A": i_bohm,
            "target_current_ratio_bohm_to_measured": (
                i_bohm / self._target_current_from_flux_A
                if self._target_current_from_flux_A > 0.0
                else float("nan")
            ),
            "rates": rates,
            "target_area_times_flux_m2_s": i_target_flux,
        }

    def rhs_and_balance(self, t: float, y) -> tuple[np.ndarray, dict[str, float]]:
        n_g, n_iA, n_m, n_iM, w = self._unpack(y)
        terms = self._evaluate_unpacked(n_g, n_iA, n_m, n_iM, w)
        rhs = np.array(
            [
                terms["f_ground_ar"],
                terms["f_ar_ion"],
                terms["f_metal_neutral"],
                terms["f_metal_ion"],
                terms["f_electron_energy"],
            ],
            dtype=float,
        )
        return rhs, terms

    def rhs(self, t: float, y) -> np.ndarray:
        return self.rhs_and_balance(t, y)[0]

    def steady_residual(self, y) -> np.ndarray:
        return self.rhs(0.0, y)

    def jacobian(self, t: float, y) -> np.ndarray:
        """Central finite-difference Jacobian of rhs with respect to the state."""
        arr = np.asarray(y, dtype=float)
        if arr.ndim != 1 or arr.size != 5:
            raise ValueError("state must be a 1-D vector of length 5")
        f0 = self.rhs(t, arr)
        jac = np.zeros((5, 5), dtype=float)
        floors = (1.0e10, 1.0e10, 1.0e10, 1.0e10, 1.0e-9)
        for j in range(5):
            h = self.params.jacobian_rel_step * max(abs(arr[j]), floors[j])
            plus = arr.copy()
            plus[j] += h
            fp = self.rhs(t, plus)
            minus = arr.copy()
            minus[j] -= h
            if minus[0] > 0.0 and minus[4] > 0.0 and minus[1] >= 0.0 and minus[2] >= 0.0 and minus[3] >= 0.0 and (minus[1] + minus[3]) > 0.0:
                fm = self.rhs(t, minus)
                jac[:, j] = (fp - fm) / (2.0 * h)
            else:
                jac[:, j] = (fp - f0) / h
        return jac

    def diagnostics(self, y) -> ArMetalDiagnostics:
        n_g, n_iA, n_m, n_iM, w = self._unpack(y)
        terms = self._evaluate_unpacked(n_g, n_iA, n_m, n_iM, w)
        te = terms["te"]
        n_e = terms["n_e"]
        f_g = terms["f_ground_ar"]
        f_iA = terms["f_ar_ion"]
        f_m = terms["f_metal_neutral"]
        f_iM = terms["f_metal_ion"]
        f_w = terms["f_electron_energy"]
        ar_nuclei_res = (f_g + f_iA) - terms["refill"]
        metal_nuclei_res = (f_m + f_iM) - (
            terms["target_sputtered_metal_source"] - terms["metal_total_loss"]
        )
        electron_particle_res = (f_iA + f_iM) - (
            terms["electron_source"] - terms["electron_loss"]
        )
        energy_res = f_w - (terms["p_abs_density"] - terms["total_loss"])
        sputter_source_check = (
            terms["target_ion_loss_per_volume"] * self._sputter_yield
            - terms["target_sputtered_metal_source"]
        )
        validity = self._rates_validity
        within = True if validity is None else (validity[0] <= te <= validity[1])
        return ArMetalDiagnostics(
            n_e=n_e,
            n_g=n_g,
            n_iA=n_iA,
            n_m=n_m,
            n_iM=n_iM,
            w_e=w,
            Te=te,
            mean_electron_energy_eV=1.5 * te,
            total_ar_density_m3=n_g + n_iA,
            total_metal_density_m3=n_m + n_iM,
            metal_ion_fraction=n_iM / n_e,
            metal_neutral_fraction_of_electrons=n_m / n_e,
            u_b_ar=terms["u_b_ar"],
            u_b_metal=terms["u_b_metal"],
            nu_wall_ar=terms["nu_wall_ar"],
            nu_wall_metal=terms["nu_wall_metal"],
            eps_wall_eV=terms["eps_wall"],
            target_ion_flux_m2_s=self.params.target_ion_flux_m2_s,
            target_ion_loss_per_volume_m3_s=terms["target_ion_loss_per_volume"],
            target_sputtered_metal_source_m3_s=terms["target_sputtered_metal_source"],
            sputter_yield=self._sputter_yield,
            secondary_electron_yield=self._secondary_electron_yield,
            ion_impact_energy_eV=self.params.ion_impact_energy_eV,
            target_current_from_flux_A=terms["target_current_from_flux_A"],
            target_bohm_current_A=terms["target_bohm_current_A"],
            target_current_ratio_bohm_to_measured=terms["target_current_ratio_bohm_to_measured"],
            wall_loss_ar_m3_s=terms["wall_loss_ar"],
            wall_loss_metal_m3_s=terms["wall_loss_metal"],
            target_loss_ar_m3_s=terms["target_loss_ar"],
            target_loss_metal_m3_s=terms["target_loss_metal"],
            ionization_source_ar_m3_s=terms["ionization_source_ar"],
            ionization_source_metal_m3_s=terms["ionization_source_metal"],
            electron_source_m3_s=terms["electron_source"],
            electron_loss_m3_s=terms["electron_loss"],
            metal_neutral_loss_m3_s=terms["metal_neutral_loss"],
            metal_total_loss_m3_s=terms["metal_total_loss"],
            absorbed_power_density_W_m3=terms["p_abs_density"],
            p_inelastic_ar_W_m3=terms["p_inelastic_ar"],
            p_inelastic_metal_W_m3=terms["p_inelastic_metal"],
            p_elastic_ar_W_m3=terms["p_elastic_ar"],
            p_wall_W_m3=terms["p_wall"],
            total_loss_W_m3=terms["total_loss"],
            electron_particle_balance_residual_m3_s=electron_particle_res,
            argon_nuclei_balance_residual_m3_s=ar_nuclei_res,
            metal_nuclei_balance_residual_m3_s=metal_nuclei_res,
            electron_energy_balance_residual_W_m3=energy_res,
            target_ion_sputter_consistency_residual_m3_s=sputter_source_check,
            within_rates_validity=within,
            rate_coefficients_m3_s=dict(terms["rates"]),
            f_ground_ar=f_g,
            f_ar_ion=f_iA,
            f_metal_neutral=f_m,
            f_metal_ion=f_iM,
            f_electron_energy=f_w,
        )


def dcms_electrical_operating_point(
    target: MetalTarget,
    voltage_V: float,
    current_A: float,
    target_area_m2: float,
    power_coupling_efficiency: float = 1.0,
    plasma_potential_V: float = 0.0,
    metal_ion_fraction_for_see: float = 0.0,
) -> dict[str, float]:
    """Map DCMS target voltage/current to effective plasma-boundary inputs (Mode B).

    Assumptions (effective DC closure, no waveform decomposition):
      V_target is the signed target potential relative to grounded walls
      (negative for a sputtering cathode); V_plasma >= 0 is the plasma
      potential on the same ground reference.
      E_i   = max(0, V_plasma - V_target) [eV]
      gamma = gamma_see(E_i)
      Gamma_t = I / (e * A_t * (1 + gamma))       [ions m^-2 s^-1]
      Y     = Y_sputter(E_i)
      P_abs = eta_abs * |V_target| * I            [W]

    Target current is treated as ion-dominated with secondary-electron
    multiplication (1 + gamma).  This is an explicit closure assumption, not a
    measured current decomposition.  The plasma-potential contribution to E_i
    is recorded explicitly; it is not silently folded into |V_target|.
    """
    if not isinstance(target, MetalTarget):
        raise TypeError("target must be a MetalTarget")
    v = float(voltage_V)
    i = float(current_A)
    area = float(target_area_m2)
    eta = float(power_coupling_efficiency)
    v_plasma = float(plasma_potential_V)
    if not all(math.isfinite(x) for x in (v, i, area, eta, v_plasma)):
        raise ValueError("voltage_V, current_A, target_area_m2 and coupling parameters must be finite")
    if area <= 0.0:
        raise ValueError("target_area_m2 must be > 0")
    if i <= 0.0:
        raise ValueError("current_A must be > 0 for a DCMS operating point")
    if not 0.0 <= eta <= 1.0:
        raise ValueError("power_coupling_efficiency must lie in [0, 1]")
    if v_plasma < 0.0:
        raise ValueError("plasma_potential_V must be >= 0")
    if v >= 0.0:
        raise ValueError("voltage_V must be < 0 for a negatively biased sputtering target")
    impact_energy = ion_impact_energy_eV(v, v_plasma)
    if impact_energy <= 0.0:
        raise ValueError("ion impact energy must be > 0 (plasma_potential_V must exceed voltage_V)")
    gamma, see_metadata = target.effective_secondary_electron_yield(impact_energy, metal_ion_fraction_for_see)
    sputter_yield = target.sputter_yield(impact_energy)
    target_flux = i / (ELEMENTARY_CHARGE_C * area * (1.0 + gamma))
    electrical_power = abs(v) * i
    absorbed_power = eta * electrical_power
    if absorbed_power <= 0.0:
        raise ValueError("absorbed power must be > 0 (check efficiency, voltage and current)")
    return {
        "voltage_V": v,
        "current_A": i,
        "target_area_m2": area,
        "power_coupling_efficiency": eta,
        "plasma_potential_V": v_plasma,
        "ion_impact_energy_eV": impact_energy,
        "sputter_yield": sputter_yield,
        "secondary_electron_yield": gamma,
        "see_metadata": see_metadata,
        "metal_ion_fraction_for_see": float(metal_ion_fraction_for_see),
        "target_ion_flux_m2_s": target_flux,
        "electrical_power_W": electrical_power,
        "absorbed_power_W": absorbed_power,
        "target_ion_current_A": ELEMENTARY_CHARGE_C * area * target_flux,
    }


def _validity_bounds(dataset: RateDataset) -> tuple[float, float] | None:
    validity = dataset.validity.get("electron_temperature_eV")
    if (
        isinstance(validity, (list, tuple))
        and len(validity) == 2
        and all(isinstance(v, (int, float)) for v in validity)
    ):
        return float(validity[0]), float(validity[1])
    return None
