# Phase 16A Validation Report

- Gate status: `PARTIAL_PASS_MODEL_SCOPE_WITH_EXPLICIT_BLOCKED_DATA_AND_DEVICE_GAPS`
- Core checks passed: `True`
- Failed checks: `[]`
- Blocked checks: `['P16A-WP2-PUBLISHED-FIT-DEVICE-BOUNDARY-01', 'P16A-WP6-EVALUATED-DATA-GAPS-01']`

## Headline

- `wp1_all_configs_converged`: `true`
- `wp1_gas_ar_star_converged`: `true`
- `wp1_all_extensions_converged`: `true`
- `wp1_gas_ledger_ok`: `true`
- `wp1_extension_activity`: `{"gas_temperature_non_isothermal": true, "ar_star_present": true, "penning_active": true, "two_group_hot_gt_cold": true}`
- `wp2_peak_ir_argon_depletion_fraction`: `0.9989817581820027`
- `wp2_cause`: `"99.898% local IR ground-Ar depletion is produced by the local IR rarefaction term (target-flux-driven, rarefaction_coupling=10) exceeding IR pressure-exchange replenishment during the main pulse; in the afterglow the pressure-exchange term restores IR Ar while net full-period Ar changes only by bulk reservoir refill. This is a model-scope local rarefaction/redistribution cycle, not a pump-out or timing/threshold artifact."`
- `wp3_two_group_boundary_feedback_ok`: `true`
- `wp4_scan_cases`: `36`
- `wp4_completed`: `33`
- `wp4_numerical_failures`: `3`
- `wp4_classification_counts`: `{"out_of_validity_domain": 17, "stable_maintained": 16}`
- `wp4_cu_valid_anchor_ids`: `[]`
- `wp4_cu_converged`: `17`
- `wp4_cu_classification_counts`: `{"out_of_validity_domain": 17}`
- `wp4_warm_start_used`: `34`
- `wp4_checkpoint_rejected`: `0`
- `wp5_checkpoint_fingerprint_ok`: `true`
- `wp6_ar_star_theoretical_rate_1eV_m3_s`: `1.364420323292406e-15`
- `wp6_cu_high_levels_6_8_count`: `3`
- `wp6_al_resolved_inventory_present`: `true`
- `wp7_handoff_ok`: `true`
- `wp7_handoff_path`: `"results/phase16a/interop/phase16a_periodic_state_handoff.json"`
- `wp7_handoff_sha256`: `"0eb372731c0d3fa1b570062734568f7ed0c0a8b54414879622aad7b0bd532ef6"`
- `total_elapsed_s`: `431.90798730000006`
- `package_version`: `"0.2.0"`
- `physical_validation_status`: `"BLOCKED_DEVICE_LEVEL_VALIDATION"`

## Checks

- `P16A-WP3-TWO-GROUP-BOUNDARY-NETWORK-FEEDBACK-01` [PASS]: WP3: strict hot/cold boundary transform and density-weighted group-resolved rates feed main network without double counting
- `P16A-WP1-INTEGRATED-PERIODIC-ABLATION-01` [PASS]: WP1: baseline and per-extension ablations of dynamic gas, Ar*/Penning and two-group electrons converge in full periodic solve with full closure
- `P16A-WP1-GAS-AR-STAR-CONVERGENCE-01` [PASS]: WP1: accepted coupled periodic states with dynamic neutral gas and Ar*/Penning confirmed with full conservation
- `P16A-WP1-GAS-ENERGY-LEDGER-01` [PASS]: WP1: dynamic neutral-gas energy ledger closes over the full period on the dense final-period grid
- `P16A-WP1-COUPLING-CONTRAST-01` [PASS]: WP1: coupling-before/after metrics and extension activity are recorded for gas, Ar*/Penning and two-group electrons
- `P16A-WP2-CU-CASE1-FULL-TARGET-BUDGET-01` [PASS]: WP2: full-target-current Cu Case I exact augmented-ODE budget identifies 99.898% IR Ar depletion as local rarefaction/exchange cycle
- `P16A-WP2-PUBLISHED-FIT-DEVICE-BOUNDARY-01` [BLOCKED]: WP2: Cu Case I analysis remains model-scope with published-fit and device validation eligibility explicitly false
- `P16A-WP4-EXTENDED-OPERATING-SCAN-01` [PASS]: WP4: 36-case pressure/voltage/current scan with same-target model-compatible warm starts and fingerprinted checkpoints
- `P16A-WP4-CU-ANCHOR-OR-FAILURE-EVIDENCE-01` [PASS]: WP4: Cu valid-domain stable anchor result or precise quantitative failure evidence with unchanged thresholds
- `P16A-WP5-CHECKPOINT-FINGERPRINT-AUDIT-01` [PASS]: WP5: deterministic full model/waveform/config/data/version fingerprint rejects legacy, tampered and stale checkpoints in audit and WP4 scan
- `P16A-WP6-DATA-SUPPLEMENT-LAYERS-01` [PASS]: WP6: theoretical Ar* BEB layer, local Cu high-level/Al-resolved inventory and explicit evaluated gaps are separated
- `P16A-WP6-EVALUATED-DATA-GAPS-01` [BLOCKED]: WP6: evaluated Ar* quenching/Penning, Cu high-lying transition rates and full resolved Al network gaps remain explicit
- `P16A-WP7-B-LINE-STATE-HANDOFF-01` [PASS]: WP7: validated real periodic state plus dynamic gas/Ar*/two-group variables exported as additive B-line handoff artifact
- `P16A-WP7-EVIDENCE-PATHS-01` [PASS]: WP7: generated Phase 16A public evidence contains no local absolute paths

## Bounded claim

Phase 16A delivers integrated periodic gas/Ar*/two-group ablations on a real-data Al anchor, exact Cu Case I full-target Ar budget evidence, strict two-group boundary and group-resolved network feedback, an extended scan with compatible warm starts and full-fingerprint checkpoints, layered data inventory, and a validated periodic-state handoff artifact. Device validation and published-fit Cu scope remain BLOCKED; no Cu stable valid-domain anchor was claimed without meeting unchanged criteria.

## Local-only artifacts

- `data_local/phase16a/` (WP4 checkpoints, WP2 budget accumulator archive, WP6 local data-supplement inventory)
