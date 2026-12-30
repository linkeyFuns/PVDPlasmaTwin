"""Versioned parameter manifests, rate-table ingestion and data governance.

Restricted raw atomic datasets (for example LXCat/McElroy/OPEN-ADAS sources with
redistribution limits) must not be committed to this public repository; ingest
them locally under ``data_local/``; see ``docs/data_provenance.md`` and
``docs/rate_data.md``.
"""

from pvdplasmatwin.data.ingest import INGEST_SPEC_VERSION, ingest_rate_dataset
from pvdplasmatwin.data.rates import (
    ALLOWED_ENERGY_LOSS_RULES,
    ALLOWED_INTERPOLATIONS,
    ALLOWED_PROCESS_KINDS,
    BUNDLED_SYNTHETIC_MANIFEST,
    ELECTRON_MASS_KG,
    ELEMENTARY_CHARGE_C,
    RATE_DATA_VERSION,
    RATE_MANIFEST_VERSION,
    RateDataError,
    RateDataHashError,
    RateDataLicenseError,
    RateDataset,
    RateIntegrationWarning,
    RateProcess,
    bundled_manifest_path,
    load_bundled_synthetic_dataset,
    load_rate_dataset,
    maxwell_rate_analytic_step,
    maxwellian_rate_coefficient,
    rate_coefficient_from_eedf,
    sha256_file,
)

__all__ = [
    "RATE_MANIFEST_VERSION",
    "RATE_DATA_VERSION",
    "INGEST_SPEC_VERSION",
    "BUNDLED_SYNTHETIC_MANIFEST",
    "ELECTRON_MASS_KG",
    "ELEMENTARY_CHARGE_C",
    "ALLOWED_PROCESS_KINDS",
    "ALLOWED_ENERGY_LOSS_RULES",
    "ALLOWED_INTERPOLATIONS",
    "RateDataError",
    "RateDataLicenseError",
    "RateDataHashError",
    "RateIntegrationWarning",
    "RateProcess",
    "RateDataset",
    "rate_coefficient_from_eedf",
    "maxwellian_rate_coefficient",
    "maxwell_rate_analytic_step",
    "sha256_file",
    "load_rate_dataset",
    "load_bundled_synthetic_dataset",
    "bundled_manifest_path",
    "ingest_rate_dataset",
]
