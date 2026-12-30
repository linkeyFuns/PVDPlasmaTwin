"""Pure-Ar 0D global model core (Phase 1 / W2).

State vector
------------
Reduced (no explicit excited pool):
    [n_e (m^-3), n_g (m^-3), w_e (J/m^3)]

With optional effective lumped Ar* pool (``include_excited_pool=True``):
    [n_e (m^-3), n_g (m^-3), n_* (m^-3), w_e (J/m^3)]

where ``w_e = (3/2) n_e e T_e`` is the electron thermal energy density and
``T_e`` is in eV.  Quasineutrality is imposed as n_i = n_e; ions lost to the
walls recombine into ground-state Ar, while electrons carry wall energy.

Balances (see docs/global_model.md for full derivation and assumptions)
-----------------------------------------------------------------------
- Electron/ion particle balance: ground ionization + optional stepwise
  ionization from Ar* minus Bohm wall loss.
- Ground Ar balance: linear reservoir exchange + wall recombination + Ar*
  quenching return - ionization - (in pool mode) excitation.
- Ar* balance (pool mode only): excitation source - stepwise ionization -
  effective quench/wall return to ground Ar.
- Electron energy density: absorbed power density - ground inelastic losses
  (ionization + lumped excitation) - optional stepwise loss - elastic
  electron-neutral loss - wall energy loss.

Power input is the absorbed power [W] in ``ArGlobalParameters``; use
``absorbed_power_from_electrical`` for the minimal DC V/I coupling.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Any, Mapping

import numpy as np

from pvdplasmatwin.constants import (
    ARGON_MOLAR_MASS_KG_MOL,
    ELECTRON_MASS_KG,
    ELEMENTARY_CHARGE_C,
    KB_J_PER_K,
    AVOGADRO_PER_MOL,
)
from pvdplasmatwin.data.rates import (
    RateDataset,
    RateProcess,
    maxwellian_rate_coefficient,
)

# Te[eV] = (2 / (3 e)) * w[J/m^3] / n_e[m^-3]
_TE_FROM_W_FACTOR = 2.0 / (3.0 * ELEMENTARY_CHARGE_C)


@dataclass(frozen=True)
class ArGlobalParameters:
    """Parameters and closure choices for the pure-Ar 0D global model."""

    volume_m3: float
    effective_wall_loss_area_m2: float
    absorbed_power_W: float
    gas_pressure_Pa: float
    gas_temperature_K: float
    gas_exchange_frequency_per_s: float
    edge_to_center_ratio: float = 1.0
    wall_kinetic_energy_factor: float = 2.0
    wall_sheath_energy_eV: float = 0.0
    include_excited_pool: bool = False
    star_quench_frequency_per_s: float = 0.0
    stepwise_ionization_process_id: str | None = None
    elastic_process_id: str = "ar_elastic_momentum_transfer"
    ionization_process_id: str = "ar_ionization"
    excitation_process_id: str = "ar_excitation_lumped"
    neutral_molar_mass_kg_mol: float = ARGON_MOLAR_MASS_KG_MOL
    eedf_n_points: int = 600
    rate_derivative_rel_step: float = 1.0e-3

    def __post_init__(self) -> None:
        positive = (
            "volume_m3",
            "effective_wall_loss_area_m2",
            "gas_pressure_Pa",
            "gas_temperature_K",
            "neutral_molar_mass_kg_mol",
        )
        for name in positive:
            value = float(getattr(self, name))
            if not math.isfinite(value) or value <= 0.0:
                raise ValueError(f"{name} must be finite and > 0")
            object.__setattr__(self, name, value)
        nonnegative = (
            "absorbed_power_W",
            "gas_exchange_frequency_per_s",
            "wall_kinetic_energy_factor",
            "wall_sheath_energy_eV",
            "star_quench_frequency_per_s",
        )
        for name in nonnegative:
            value = float(getattr(self, name))
            if not math.isfinite(value) or value < 0.0:
                raise ValueError(f"{name} must be finite and >= 0")
            object.__setattr__(self, name, value)
        h_l = float(self.edge_to_center_ratio)
        if not math.isfinite(h_l) or not 0.0 < h_l <= 1.0:
            raise ValueError("edge_to_center_ratio must lie in (0, 1]")
        object.__setattr__(self, "edge_to_center_ratio", h_l)
        include_pool = bool(self.include_excited_pool)
        object.__setattr__(self, "include_excited_pool", include_pool)
        if include_pool and self.star_quench_frequency_per_s <= 0.0:
            raise ValueError(
                "star_quench_frequency_per_s must be > 0 when include_excited_pool=True "
                "(effective quench/wall return rate to ground Ar)"
            )
        if (not include_pool) and self.star_quench_frequency_per_s > 0.0:
            raise ValueError("star_quench_frequency_per_s requires include_excited_pool=True")
        for stepwise_key in ("stepwise_ionization_process_id",):
            value = getattr(self, stepwise_key)
            if value is not None and not str(value).strip():
                raise ValueError(f"{stepwise_key} must be None or a non-empty process id")
        if self.stepwise_ionization_process_id is not None and not include_pool:
            raise ValueError("stepwise_ionization_process_id requires include_excited_pool=True")
        for key in ("elastic_process_id", "ionization_process_id", "excitation_process_id"):
            value = str(getattr(self, key)).strip()
            if not value:
                raise ValueError(f"{key} must not be empty")
            object.__setattr__(self, key, value)
        if self.stepwise_ionization_process_id is not None:
            object.__setattr__(self, "stepwise_ionization_process_id", str(self.stepwise_ionization_process_id).strip())
        n_points = int(self.eedf_n_points)
        if n_points < 200:
            raise ValueError("eedf_n_points must be >= 200")
        object.__setattr__(self, "eedf_n_points", n_points)
        rel_step = float(self.rate_derivative_rel_step)
        if not math.isfinite(rel_step) or not 0.0 < rel_step < 0.1:
            raise ValueError("rate_derivative_rel_step must lie in (0, 0.1)")
        object.__setattr__(self, "rate_derivative_rel_step", rel_step)

    @property
    def reservoir_density_m3(self) -> float:
        """Ground-Ar reservoir density p/(k_B T_g) [m^-3]."""
        return self.gas_pressure_Pa / (KB_J_PER_K * self.gas_temperature_K)

    @property
    def neutral_mass_kg(self) -> float:
        return self.neutral_molar_mass_kg_mol / AVOGADRO_PER_MOL


@dataclass(frozen=True)
class GlobalModelDiagnostics:
    """Pointwise derived quantities and closure residuals for one state."""

    electron_density_m3: float
    ground_ar_density_m3: float
    excited_ar_density_m3: float
    electron_energy_density_J_m3: float
    electron_temperature_eV: float
    mean_electron_energy_eV: float
    total_argon_density_m3: float
    bohm_speed_m_s: float
    wall_loss_frequency_per_s: float
    wall_energy_per_electron_eV: float
    rate_coefficients_m3_s: Mapping[str, float]
    electron_particle_source_m3_s: float
    electron_wall_loss_m3_s: float
    electron_particle_rhs_m3_s: float
    electron_particle_residual_m3_s: float
    ground_refill_m3_s: float
    ground_ionization_loss_m3_s: float
    ground_excitation_loss_m3_s: float
    star_quench_return_m3_s: float
    argon_total_rhs_m3_s: float
    argon_external_rhs_m3_s: float
    argon_balance_residual_m3_s: float
    absorbed_power_density_W_m3: float
    inelastic_ground_power_W_m3: float
    stepwise_inelastic_power_W_m3: float
    elastic_power_W_m3: float
    wall_power_W_m3: float
    total_loss_power_W_m3: float
    electron_energy_rhs_W_m3: float
    electron_energy_residual_W_m3: float
    within_rates_validity: bool | None
    rates_validity_electron_temperature_eV: tuple[float, float] | None

    def to_dict(self) -> dict[str, Any]:
        return {
            "electron_density_m3": self.electron_density_m3,
            "ground_ar_density_m3": self.ground_ar_density_m3,
            "excited_ar_density_m3": self.excited_ar_density_m3,
            "electron_energy_density_J_m3": self.electron_energy_density_J_m3,
            "electron_temperature_eV": self.electron_temperature_eV,
            "mean_electron_energy_eV": self.mean_electron_energy_eV,
            "total_argon_density_m3": self.total_argon_density_m3,
            "bohm_speed_m_s": self.bohm_speed_m_s,
            "wall_loss_frequency_per_s": self.wall_loss_frequency_per_s,
            "wall_energy_per_electron_eV": self.wall_energy_per_electron_eV,
            "rate_coefficients_m3_s": dict(self.rate_coefficients_m3_s),
            "electron_particle_source_m3_s": self.electron_particle_source_m3_s,
            "electron_wall_loss_m3_s": self.electron_wall_loss_m3_s,
            "electron_particle_rhs_m3_s": self.electron_particle_rhs_m3_s,
            "electron_particle_residual_m3_s": self.electron_particle_residual_m3_s,
            "ground_refill_m3_s": self.ground_refill_m3_s,
            "ground_ionization_loss_m3_s": self.ground_ionization_loss_m3_s,
            "ground_excitation_loss_m3_s": self.ground_excitation_loss_m3_s,
            "star_quench_return_m3_s": self.star_quench_return_m3_s,
            "argon_total_rhs_m3_s": self.argon_total_rhs_m3_s,
            "argon_external_rhs_m3_s": self.argon_external_rhs_m3_s,
            "argon_balance_residual_m3_s": self.argon_balance_residual_m3_s,
            "absorbed_power_density_W_m3": self.absorbed_power_density_W_m3,
            "inelastic_ground_power_W_m3": self.inelastic_ground_power_W_m3,
            "stepwise_inelastic_power_W_m3": self.stepwise_inelastic_power_W_m3,
            "elastic_power_W_m3": self.elastic_power_W_m3,
            "wall_power_W_m3": self.wall_power_W_m3,
            "total_loss_power_W_m3": self.total_loss_power_W_m3,
            "electron_energy_rhs_W_m3": self.electron_energy_rhs_W_m3,
            "electron_energy_residual_W_m3": self.electron_energy_residual_W_m3,
            "within_rates_validity": self.within_rates_validity,
            "rates_validity_electron_temperature_eV": (
                list(self.rates_validity_electron_temperature_eV)
                if self.rates_validity_electron_temperature_eV is not None
                else None
            ),
        }


class ArGlobalModel:
    """Pure-Ar 0D global model core consuming a W1 ``RateDataset``."""

    def __init__(self, rates: RateDataset, params: ArGlobalParameters):
        if not isinstance(rates, RateDataset):
            raise TypeError("rates must be a RateDataset")
        if not isinstance(params, ArGlobalParameters):
            raise TypeError("params must be ArGlobalParameters")
        self.rates = rates
        self.params = params

        elastic = self._require_process(params.elastic_process_id, "elastic_momentum_transfer")
        ionization = self._require_process(params.ionization_process_id, "ionization")
        excitation = self._require_process(params.excitation_process_id, "excitation_lumped")
        stepwise: RateProcess | None = None
        if params.include_excited_pool and params.stepwise_ionization_process_id is not None:
            stepwise = self._require_process(
                params.stepwise_ionization_process_id, "stepwise_ionization"
            )
        self._processes: dict[str, RateProcess | None] = {
            "elastic": elastic,
            "ionization": ionization,
            "excitation": excitation,
            "stepwise": stepwise,
        }
        self._energy_loss_eV = {
            "elastic": 0.0,
            "ionization": ionization.energy_loss_eV,
            "excitation": excitation.energy_loss_eV,
            "stepwise": stepwise.energy_loss_eV if stepwise is not None else 0.0,
        }
        self._include_pool = params.include_excited_pool
        self._n_state = 4 if self._include_pool else 3
        self._energy_index = 3 if self._include_pool else 2
        self._process_ids = {
            "elastic": elastic.process_id,
            "ionization": ionization.process_id,
            "excitation": excitation.process_id,
            "stepwise": stepwise.process_id if stepwise is not None else None,
        }
        self._alpha_elastic = 2.0 * ELECTRON_MASS_KG / params.neutral_mass_kg
        self._bohm_factor = math.sqrt(ELEMENTARY_CHARGE_C / params.neutral_mass_kg)
        self._wall_loss_prefactor = (
            params.edge_to_center_ratio * params.effective_wall_loss_area_m2 / params.volume_m3
        )
        validity = rates.validity.get("electron_temperature_eV")
        if (
            isinstance(validity, (list, tuple))
            and len(validity) == 2
            and all(isinstance(v, (int, float)) for v in validity)
        ):
            self._rates_validity = (float(validity[0]), float(validity[1]))
        else:
            self._rates_validity = None

    def _require_process(self, process_id: str, expected_kind: str) -> RateProcess:
        try:
            process = self.rates.process(process_id)
        except KeyError as exc:
            raise ValueError(f"rate dataset {self.rates.dataset_id!r} lacks process {process_id!r}") from exc
        if process.kind != expected_kind:
            raise ValueError(
                f"process {process_id!r} has kind {process.kind!r}, expected kind {expected_kind!r}"
            )
        return process

    @property
    def state_size(self) -> int:
        return self._n_state

    @property
    def include_excited_pool(self) -> bool:
        return self._include_pool

    @property
    def energy_index(self) -> int:
        return self._energy_index

    @property
    def state_names(self) -> tuple[str, ...]:
        if self._include_pool:
            return (
                "electron_density_m3",
                "ground_ar_density_m3",
                "excited_ar_density_m3",
                "electron_energy_density_J_m3",
            )
        return (
            "electron_density_m3",
            "ground_ar_density_m3",
            "electron_energy_density_J_m3",
        )

    @property
    def rates_validity_electron_temperature_eV(self) -> tuple[float, float] | None:
        return self._rates_validity

    def _unpack(self, y) -> tuple[float, float, float, float]:
        arr = np.asarray(y, dtype=float)
        if arr.ndim != 1 or arr.size != self._n_state:
            raise ValueError(f"state must be a 1-D vector of length {self._n_state}; got shape {arr.shape}")
        if not np.all(np.isfinite(arr)):
            raise ValueError("state must contain only finite values")
        if self._include_pool:
            n, n_g, n_star, w = (float(arr[0]), float(arr[1]), float(arr[2]), float(arr[3]))
        else:
            n, n_g, w = float(arr[0]), float(arr[1]), float(arr[2])
            n_star = 0.0
        if n <= 0.0 or n_g <= 0.0 or w <= 0.0:
            raise ValueError(
                "state outside physical domain: electron density, ground Ar density and "
                "electron energy density must be strictly positive"
            )
        if n_star < 0.0:
            raise ValueError("excited Ar density must be non-negative")
        return n, n_g, n_star, w

    @staticmethod
    def electron_temperature_from_density(n_e: float, w_e: float) -> float:
        return _TE_FROM_W_FACTOR * float(w_e) / float(n_e)

    def state_quantities(self, y) -> dict[str, float]:
        n, n_g, n_star, w = self._unpack(y)
        te = _TE_FROM_W_FACTOR * w / n
        return {
            "electron_density_m3": n,
            "ground_ar_density_m3": n_g,
            "excited_ar_density_m3": n_star,
            "electron_energy_density_J_m3": w,
            "electron_temperature_eV": te,
            "mean_electron_energy_eV": 1.5 * te,
            "total_argon_density_m3": n + n_g + n_star,
        }

    def _rates(self, te: float, *, with_derivatives: bool) -> tuple[dict[str, float], dict[str, float]]:
        values: dict[str, float] = {}
        derivs: dict[str, float] = {}
        delta = self.params.rate_derivative_rel_step * te
        for name, process in self._processes.items():
            if process is None:
                values[name] = 0.0
                derivs[name] = 0.0
                continue
            k = maxwellian_rate_coefficient(process, te, n_points=self.params.eedf_n_points)
            values[name] = k
            if with_derivatives:
                k_plus = maxwellian_rate_coefficient(process, te + delta, n_points=self.params.eedf_n_points)
                k_minus = maxwellian_rate_coefficient(process, te - delta, n_points=self.params.eedf_n_points)
                derivs[name] = (k_plus - k_minus) / (2.0 * delta)
        return values, derivs

    def rate_coefficients(self, electron_temperature_eV: float) -> dict[str, float]:
        te = float(electron_temperature_eV)
        if not math.isfinite(te) or te <= 0.0:
            raise ValueError("electron_temperature_eV must be finite and > 0")
        values, _ = self._rates(te, with_derivatives=False)
        return values

    def _evaluate(
        self, n: float, n_g: float, n_star: float, w: float, rates: Mapping[str, float]
    ) -> dict[str, float]:
        """Compute balance terms for one physical state without derivatives."""
        p = self.params
        te = _TE_FROM_W_FACTOR * w / n
        e = ELEMENTARY_CHARGE_C
        k_el = rates["elastic"]
        k_iz = rates["ionization"]
        k_exc = rates["excitation"]
        k_sw = rates["stepwise"]

        u_b = self._bohm_factor * math.sqrt(te)
        nu_wall = self._wall_loss_prefactor * u_b
        eps_wall = p.wall_kinetic_energy_factor * te + p.wall_sheath_energy_eV
        n_res = p.reservoir_density_m3
        nu_gas = p.gas_exchange_frequency_per_s
        nu_q = p.star_quench_frequency_per_s

        source_e = k_iz * n * n_g + (k_sw * n * n_star if self._include_pool else 0.0)
        wall_loss = nu_wall * n
        f_n = source_e - wall_loss

        refill = nu_gas * (n_res - n_g)
        ground_ion_loss = k_iz * n * n_g
        ground_exc_loss = k_exc * n * n_g if self._include_pool else 0.0
        star_quench_return = nu_q * n_star if self._include_pool else 0.0
        f_g = refill - ground_ion_loss - ground_exc_loss + wall_loss + star_quench_return

        if self._include_pool:
            star_stepwise_loss = k_sw * n * n_star
            f_s = ground_exc_loss - star_stepwise_loss - nu_q * n_star
        else:
            star_stepwise_loss = 0.0
            f_s = 0.0

        p_abs_density = p.absorbed_power_W / p.volume_m3
        p_inelastic_ground = e * n * n_g * (
            k_iz * self._energy_loss_eV["ionization"]
            + k_exc * self._energy_loss_eV["excitation"]
        )
        p_stepwise = (
            e * star_stepwise_loss * self._energy_loss_eV["stepwise"]
            if self._include_pool and self._processes["stepwise"] is not None
            else 0.0
        )
        p_elastic = self._alpha_elastic * k_el * n_g * w
        p_wall = nu_wall * n * e * eps_wall
        total_loss = p_inelastic_ground + p_stepwise + p_elastic + p_wall
        f_w = p_abs_density - total_loss

        return {
            "te": te,
            "u_b": u_b,
            "nu_wall": nu_wall,
            "eps_wall": eps_wall,
            "n_res": n_res,
            "nu_gas": nu_gas,
            "nu_q": nu_q,
            "source_e": source_e,
            "wall_loss": wall_loss,
            "f_n": f_n,
            "refill": refill,
            "ground_ion_loss": ground_ion_loss,
            "ground_exc_loss": ground_exc_loss,
            "star_stepwise_loss": star_stepwise_loss,
            "star_quench_return": star_quench_return,
            "f_g": f_g,
            "f_s": f_s,
            "p_abs_density": p_abs_density,
            "p_inelastic_ground": p_inelastic_ground,
            "p_stepwise": p_stepwise,
            "p_elastic": p_elastic,
            "p_wall": p_wall,
            "total_loss": total_loss,
            "f_w": f_w,
        }

    def _rhs_from_terms(self, terms: Mapping[str, float]) -> np.ndarray:
        if self._include_pool:
            return np.array([terms["f_n"], terms["f_g"], terms["f_s"], terms["f_w"]], dtype=float)
        return np.array([terms["f_n"], terms["f_g"], terms["f_w"]], dtype=float)

    def rhs_and_balance(self, t: float, y) -> tuple[np.ndarray, dict[str, float]]:
        """Return ``(rhs, balance_terms)`` from a single rate evaluation (used by W3 solvers)."""
        n, n_g, n_star, w = self._unpack(y)
        te = _TE_FROM_W_FACTOR * w / n
        rates, _ = self._rates(te, with_derivatives=False)
        terms = self._evaluate(n, n_g, n_star, w, rates)
        return self._rhs_from_terms(terms), terms

    def rhs(self, t: float, y) -> np.ndarray:
        """Time derivative dy/dt for ODE solver signature ``rhs(t, y)``."""
        return self.rhs_and_balance(t, y)[0]

    def steady_residual(self, y) -> np.ndarray:
        """Steady-state residual, equal to rhs(0, y) (the model is autonomous)."""
        return self.rhs(0.0, y)

    def jacobian(self, t: float, y) -> np.ndarray:
        """Jacobian d(rhs)/dy with analytic state derivatives and finite-difference dk/dTe."""
        n, n_g, n_star, w = self._unpack(y)
        te = _TE_FROM_W_FACTOR * w / n
        rates, dk = self._rates(te, with_derivatives=True)
        terms = self._evaluate(n, n_g, n_star, w, rates)
        p = self.params
        e = ELEMENTARY_CHARGE_C
        alpha = self._alpha_elastic

        col_n, col_g, col_s, col_w = 0, 1, (2 if self._include_pool else None), self._energy_index
        dim = self._n_state
        jac = np.zeros((dim, dim), dtype=float)
        dte_dn = -te / n
        dte_dw = _TE_FROM_W_FACTOR / n
        nu_wall = terms["nu_wall"]
        dnu_dte = nu_wall / (2.0 * te)
        eps_wall = terms["eps_wall"]
        deps_dte = p.wall_kinetic_energy_factor
        k_el, k_iz, k_exc, k_sw = rates["elastic"], rates["ionization"], rates["excitation"], rates["stepwise"]
        dk_el, dk_iz, dk_exc, dk_sw = dk["elastic"], dk["ionization"], dk["excitation"], dk["stepwise"]

        # Row 0: electron particle balance (rates depend on Te(n, w), so d/dn includes dTe/dn)
        jac[0, col_n] = (
            k_iz * n_g
            + (k_sw * n_star if self._include_pool else 0.0)
            - nu_wall
            + n * (n_g * dk_iz + (n_star * dk_sw if self._include_pool else 0.0) - dnu_dte) * dte_dn
        )
        jac[0, col_g] = k_iz * n
        jac[0, col_w] = n * (
            n_g * dk_iz + (n_star * dk_sw if self._include_pool else 0.0) - dnu_dte
        ) * dte_dw
        if self._include_pool:
            jac[0, col_s] = k_sw * n

        # Row 1: ground Ar balance
        jac[1, col_n] = (
            -k_iz * n_g
            - (k_exc * n_g if self._include_pool else 0.0)
            + nu_wall
            + n * (-n_g * dk_iz - (n_g * dk_exc if self._include_pool else 0.0) + dnu_dte) * dte_dn
        )
        jac[1, col_g] = -p.gas_exchange_frequency_per_s - k_iz * n - (
            k_exc * n if self._include_pool else 0.0
        )
        jac[1, col_w] = n * (
            -n_g * dk_iz - (n_g * dk_exc if self._include_pool else 0.0) + dnu_dte
        ) * dte_dw
        if self._include_pool:
            jac[1, col_s] = p.star_quench_frequency_per_s

        # Row 2: excited Ar* balance (pool mode only)
        if self._include_pool:
            jac[2, col_n] = (
                k_exc * n_g
                - k_sw * n_star
                + n * (dk_exc * n_g - dk_sw * n_star) * dte_dn
            )
            jac[2, col_g] = k_exc * n
            jac[2, col_s] = -k_sw * n - p.star_quench_frequency_per_s
            jac[2, col_w] = n * (dk_exc * n_g - dk_sw * n_star) * dte_dw

        # Energy row: loss terms L = inelastic_ground + stepwise + elastic + wall
        e_iz = self._energy_loss_eV["ionization"]
        e_exc = self._energy_loss_eV["excitation"]
        e_sw = self._energy_loss_eV["stepwise"]
        g_loss = k_iz * e_iz + k_exc * e_exc
        dg_loss = dk_iz * e_iz + dk_exc * e_exc
        has_stepwise = self._include_pool and self._processes["stepwise"] is not None

        dl_dn = (
            # inelastic ground term: explicit n and Te(n, w) dependence
            e * n_g * g_loss
            + e * n * n_g * dg_loss * dte_dn
            # stepwise term
            + (
                e * n_star * k_sw * e_sw
                + e * n * n_star * dk_sw * e_sw * dte_dn
                if has_stepwise
                else 0.0
            )
            # elastic term: k_el(Te(n, w))
            + alpha * n_g * w * dk_el * dte_dn
            # wall term: nu(Te) * n * e * eps(Te)
            + e * (dnu_dte * dte_dn * n * eps_wall + nu_wall * eps_wall + nu_wall * n * deps_dte * dte_dn)
        )
        dl_dg = e * n * g_loss + alpha * k_el * w
        dl_dw = (
            e * n * n_g * dg_loss * dte_dw
            + (e * n * n_star * dk_sw * e_sw * dte_dw if has_stepwise else 0.0)
            + alpha * n_g * (dk_el * dte_dw * w + k_el)
            + e * n * dte_dw * (dnu_dte * eps_wall + nu_wall * deps_dte)
        )
        jac[col_w, col_n] = -dl_dn
        jac[col_w, col_g] = -dl_dg
        jac[col_w, col_w] = -dl_dw
        if self._include_pool:
            dl_ds = e * n * k_sw * e_sw if has_stepwise else 0.0
            jac[col_w, col_s] = -dl_ds
        return jac

    def diagnostics(self, y) -> GlobalModelDiagnostics:
        """Derived quantities, loss channels and conservation closure residuals."""
        n, n_g, n_star, w = self._unpack(y)
        te = _TE_FROM_W_FACTOR * w / n
        rates, _ = self._rates(te, with_derivatives=False)
        terms = self._evaluate(n, n_g, n_star, w, rates)
        rhs_vec = self._rhs_from_terms(terms)
        f_n_rhs = float(rhs_vec[0])
        f_w_rhs = float(rhs_vec[self._energy_index])

        electron_residual = f_n_rhs - (terms["source_e"] - terms["wall_loss"])
        if self._include_pool:
            argon_total_rhs = float(rhs_vec[0] + rhs_vec[1] + rhs_vec[2])
        else:
            argon_total_rhs = float(rhs_vec[0] + rhs_vec[1])
        argon_external = terms["nu_gas"] * (terms["n_res"] - n_g)
        argon_residual = argon_total_rhs - argon_external
        energy_residual = f_w_rhs - (terms["p_abs_density"] - terms["total_loss"])
        within = (
            None
            if self._rates_validity is None
            else bool(self._rates_validity[0] <= te <= self._rates_validity[1])
        )
        rate_dict = {
            "elastic": float(rates["elastic"]),
            "ionization": float(rates["ionization"]),
            "excitation": float(rates["excitation"]),
            "stepwise": float(rates["stepwise"]),
        }
        return GlobalModelDiagnostics(
            electron_density_m3=float(n),
            ground_ar_density_m3=float(n_g),
            excited_ar_density_m3=float(n_star) if self._include_pool else 0.0,
            electron_energy_density_J_m3=float(w),
            electron_temperature_eV=float(te),
            mean_electron_energy_eV=float(1.5 * te),
            total_argon_density_m3=float(n + n_g + n_star),
            bohm_speed_m_s=float(terms["u_b"]),
            wall_loss_frequency_per_s=float(terms["nu_wall"]),
            wall_energy_per_electron_eV=float(terms["eps_wall"]),
            rate_coefficients_m3_s=rate_dict,
            electron_particle_source_m3_s=float(terms["source_e"]),
            electron_wall_loss_m3_s=float(terms["wall_loss"]),
            electron_particle_rhs_m3_s=f_n_rhs,
            electron_particle_residual_m3_s=float(electron_residual),
            ground_refill_m3_s=float(terms["refill"]),
            ground_ionization_loss_m3_s=float(terms["ground_ion_loss"]),
            ground_excitation_loss_m3_s=float(terms["ground_exc_loss"]),
            star_quench_return_m3_s=float(terms["star_quench_return"]),
            argon_total_rhs_m3_s=argon_total_rhs,
            argon_external_rhs_m3_s=float(argon_external),
            argon_balance_residual_m3_s=float(argon_residual),
            absorbed_power_density_W_m3=float(terms["p_abs_density"]),
            inelastic_ground_power_W_m3=float(terms["p_inelastic_ground"]),
            stepwise_inelastic_power_W_m3=float(terms["p_stepwise"]),
            elastic_power_W_m3=float(terms["p_elastic"]),
            wall_power_W_m3=float(terms["p_wall"]),
            total_loss_power_W_m3=float(terms["total_loss"]),
            electron_energy_rhs_W_m3=f_w_rhs,
            electron_energy_residual_W_m3=float(energy_residual),
            within_rates_validity=within,
            rates_validity_electron_temperature_eV=self._rates_validity,
        )
