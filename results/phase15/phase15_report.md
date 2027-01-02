# Phase 15 Validation Report

- Gate status: `PARTIAL_PASS_MODEL_SCOPE_WITH_EXPLICIT_BLOCKED_DATA_AND_MULTISPECIES_GAPS`
- Core checks passed: `True`
- Failed checks: `[]`
- Blocked checks: `['P15-WP3-EVALUATED-DATA-GAPS-01', 'P15-WP2-MULTISPECIES-SCOPE-01']`

## Headline

- `real_case_continuation_converged`: `true`
- `real_case_conservation_ok`: `true`
- `fixed_state_spectrum_ok`: `true`
- `fixed_state_neutrality_ok`: `true`
- `integrated_neutral_gas_ok`: `true`
- `integrated_ar_star_penning_ok`: `true`
- `integrated_two_group_ok`: `true`
- `reliable_anchors`: `["Al_p0.5_V600_I2", "Al_p0.5_V600_I5"]`
- `numerically_reliable_anchors`: `["Al_p0.5_V600_I2", "Al_p0.5_V600_I5", "Cu_p0.5_V600_I2", "Cu_p0.5_V600_I5"]`
- `operating_domain_completed`: `14`
- `operating_domain_cases`: `24`
- `operating_domain_classification_counts`: `{"numerical_failure": 10, "stable_maintained": 7, "out_of_validity_domain": 5, "periodic_extinction": 2}`
- `local_full_spectrum`: `"data_local/phase15/arspec/pvd_pure_ar_fixed_state_spectrum.json"`
- `physical_validation_status`: `"BLOCKED_DEVICE_LEVEL_VALIDATION"`

## Checks

- `P15-WP3-NEUTRAL-GAS-INTEGRATION-01` [PASS]: WP3: dynamic neutral gas coupled into main IRM state/RHS with flow-direction upstream temperature and energy ledger
- `P15-WP3-AR-STAR-PENNING-INTEGRATION-01` [PASS]: WP3: dynamic Ar* pool with online stepwise ionization and Penning pathway conserves Ar/e/M nuclei and energy
- `P15-WP3-TWO-GROUP-INTEGRATION-01` [PASS]: WP3: optional two-group hot/cold electron partition preserves total base electron energy RHS without double-counting losses
- `P15-WP3-EVALUATED-DATA-GAPS-01` [BLOCKED]: WP3: evaluated Ar*/Cu-high-level/Al-resolved data gaps remain explicitly blocked
- `P15-WP1-REAL-CASE-CONTINUATION-01` [PASS]: WP1: real Cu Case I 15%->100% current continuation with checkpointing and failure diagnostics
- `P15-WP1-REAL-CASE-CONSERVATION-01` [PASS]: WP1: full-period particle and energy conservation for the real Cu Case I resolved-Cu target solution
- `P15-WP1-CHECKPOINT-RECOVERY-01` [PASS]: WP1: versioned continuation checkpoint validation/resume is active and auditable
- `P15-WP2-FIXED-CHARGE-SPECIES-PRESERVATION-01` [PASS]: WP2: fixed-charge-state spectrum preserves exact Ar I and Ar II particle numbers and emits exact species lines
- `P15-WP2-CHARGE-NEUTRALITY-01` [PASS]: WP2: fixed-state spectrum charge neutrality and input quasi-neutrality are explicitly checked
- `P15-WP2-MULTISPECIES-SCOPE-01` [BLOCKED]: WP2: multi-species metal/Ar* fixed-state spectral consumer scope
- `P15-WP4-OPERATING-DOMAIN-ANCHORS-01` [PASS]: WP4: 2-4 reliable physically valid periodic anchors with adaptive continuation budget and checkpointed failure recovery
- `P15-WP5-DATA-WORKBENCH-SYNC-01` [PASS]: WP5: coupled models, continuation checkpoints and valid-domain results are synchronized into CLI/Workbench/capability manifest
- `P15-WP5-EVIDENCE-PATHS-01` [PASS]: WP5: generated Phase 15 public evidence contains no local absolute paths

## Bounded claim

Phase 15 closes review defects and delivers a resolved-Cu model-scope converged period -> state -> fixed-charge-state Ar I/Ar II spectrum chain; pure-Ar fixed-state line-preserving solve with local ArSpecTwin assets is demonstrated. Published-fit full-period credible solution, metal/Ar* fixed-state spectra, evaluated Ar*/Cu-high/Al-resolved data and device validation remain BLOCKED.

## Local-only artifacts

- `data_local/phase15/` (continuation checkpoints, WP4 checkpoints, full fixed-state spectrum, local run logs/summaries)
