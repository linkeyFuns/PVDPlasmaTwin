# Phase 16B Validation Report

- Gate status: `PASS_FOR_SOFTWARE_AND_PROTOCOL_SCOPE_DEVICE_VALIDATION_BLOCKED`
- Core checks passed: `True`
- Failed checks: `[]`

## Headline

- `plasma_state_schema_version`: `"0.2.0"`
- `dynamic_gas_export_time_varying`: `true`
- `strict_protocol_mutations_rejected`: `"14/14"`
- `mixed_background_true_ne_ledger_ok`: `true`
- `pipeline_contract_records`: `6`
- `pipeline_aggregation`: `"trapezoidal"`
- `batch_example_success`: `2`
- `batch_example_cached`: `2`
- `workbench_six_modules`: `true`
- `cli_ui_request_identity_match`: `true`
- `local_real_periodic_evidence`: `true`
- `physical_validation_status`: `"BLOCKED_DEVICE_LEVEL_VALIDATION"`
- `arspec_repository_modified`: `false`

## Checks

- `P16B-WP1-STATE-V02-DYNAMIC-GAS-01` [PASS]: WP1: PlasmaState v0.2 additive contract, legacy v0.1 migration, Ar* effective-pool guard, and time-varying dynamic gas T/P export
- `P16B-WP2-STRICT-PROTOCOL-MIXED-BACKGROUND-01` [PASS]: WP2/WP3: fixed-charge-state v0.2 strict protocol validation (non-finite/identity/version/domain/constraint-vs-source-sink) and mixed Ar-Al-Cu background with true ne ledger
- `P16B-WP4-MULTI-TIME-DUAL-ZONE-PIPELINE-01` [PASS]: WP4: multi-timepoint dual-zone spectral pipeline with time-resolved, spatial-weighted and pulse-integrated outputs
- `P16B-WP5-BATCH-ORCHESTRATION-01` [PASS]: WP5: configurable batch orchestration with compatibility/prerequisite checks, deterministic cache, status tracking and failure/dependency recovery
- `P16B-WP6-CLI-WORKBENCH-CONSISTENCY-01` [PASS]: WP6/WP7: six-module Workbench connected to real backends and CLI/UI request identity + validation consistency
- `P16B-WP4-LOCAL-REAL-PERIODIC-PIPELINE-01` [PASS_LOCAL_ONLY]: WP4: local-only real-data periodic state -> external ArSpecTwin in-domain pipeline evidence
- `P16B-WP7-EVIDENCE-HYGIENE-01` [PASS]: WP7: generated Phase 16B public evidence contains no local absolute paths

## Bounded claim

Phase 16B delivers the PlasmaState v0.2 additive contract with dynamic gas/species-total/level-subset extensions, strict fixed-charge-state v0.2 protocol validation for mixed Ar-Al/Cu backgrounds, multi-time dual-zone spectral pipeline, cached batch orchestration, and a six-module Workbench/CLI sharing one request identity. contract_test spectral outputs are non-physical protocol tests; physical spectra require the local external ArSpecTwin consumer and remain simulation assumptions only. Device-level validation remains BLOCKED; no metal CR, no ArSpecTwin repository modification and no Ar* mapping to real spectroscopic levels were introduced.

## Local-only artifacts

- `data_local/phase16b/` (real restricted-derived states, full pipeline outputs and logs)
