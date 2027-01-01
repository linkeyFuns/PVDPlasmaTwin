# Phase 10 验证报告（自洽放电闭合、Cu 碰撞网络、功率沉积与文献工况对照）

日期：2026-12-31。Gate：`PASS_FOR_PHASE10_SELF_CONSISTENT_CLOSURE_AND_LITERATURE_CONDITION_SCOPE_DEVICE_VALIDATION_BLOCKED`（local mode: `full_local_physical_data`）。

> 范围：电流维持闭合、Cu 约化碰撞网络、两通道功率沉积、求解器稳定性与文献工况对照；器件级物理验证仍 BLOCKED。

## 检查结果

| ID | 状态 | 类型 | 内容 | 判据/证据 |
|---|---|---|---|---|
| P10-CURRENT-01 | PASS | numerical_physics_consistency | Current maintenance closure: Bohm supply limit, current-limited diagnostics and non-physical event/state snapshot | bohm_limited clips I_eff=min(I_input,I_Bohm), flags current_limited; imposed regression unchanged; below-floor state raises an event-bearing exception with last_state snapshot |
| P10-CU-NETWORK-01 | PASS | independent_physical_data_and_network | Reduced Cu collision network: Gudmundsson 2022 Table 1 channels, Eq.(3)/(4) validation, stepwise QSS and ADF04 comparison | Gudmundsson Table 1 Cu rates ingested locally; Eq.(3) reproduces Table 1 R10/R11 <1% for Te>=2 eV; reduced excitation lowers Cu epsilon_c(3 eV) from ADF04 ~176 eV to ~34 eV; metastable stepwise QSS positive; missing/blocked raw channels explicit |
| P10-SOLVER-01 | PASS | numerical_solver_stability | Real parameter continuation (0->1 Cu excitation scale) with state carry-over, current-limited diagnostics and failure snapshots | Sequential continuation from scale 0 to 1 converges with every attempt recorded, state carried between steps, and event snapshot available; no state is lost on failure |
| P10-POWER-01 | PASS | numerical_physics_consistency | Two-channel vs simplified power deposition identities and Cu Case I single-pulse sensitivity | All power-channel identities hold (0<=P_abs<=P_elec), simplified regression retained; two-channel explicit fast/thermal IR/bulk routing; Cu single-pulse sensitivity recorded without fitting |
| P10-LIT-AL-01 | PASS | literature_condition_comparison | Al Raadu 2011 reference-discharge literature-condition comparison (digitized Fig.4a waveform, actual geometry, unresolved pressure/bulk assumptions) | Actual Raadu 2011 geometry/conditions and digitized waveform used; two closure scenarios run; comparison ratios recorded honestly, not tuned or called device validation |
| P10-LIT-CU-01 | PASS | literature_condition_comparison | Cu Gudmundsson 2022 Case I literature-condition comparison (digitized Fig.2a waveform, Table 4 geometry, reduced Cu network, Cu+ SEE~0 comparison, periodic starved-state diagnostic) | Actual Gudmundsson Case I geometry/conditions and digitized waveform used; single-pulse scenario matches reported Te/ne/self-ion dominance; Cu+ SEE~0 explicit comparison recorded; full periodic attempt logged honestly (starved/low-Te flagged) |
| P10-DATA-01 | PASS | data_governance | Unified requirement registry split (Ar* ionization vs quenching), Phase 10 status updates and public literature manifest | 28 requirements with valid unified current_status/status_history; Ar* split into theoretical ionization + missing quenching; Phase 7 acquired_callable count preserved at 9; public v0.3 literature manifest present |

## 局限

- Raw APS Freund 1990 (Al/Cu ionization), Zatsarinny 2010 (Cu metastable) and Shorifuddoza 2021 (Cu elastic) papers were not obtainable from this environment (HTTP 401/paywall/Cloudflare); no raw data fabricated. Cu ground ionization uses the Gudmundsson 2022 R20 fit to Freund measurements; Eq.(3) formula cross-check is used for low metastable states; Cu elastic momentum transfer remains missing.
- Gudmundsson 2022 is CC BY-NC-ND; extracted Table 1 JSON and PDF remain local-only, and the public repository stores metadata/hashes/code only. Bogaerts 1998 PDF/level JSON and Raadu 2011 PDF/waveforms are also local-only.
- Phase 10 Al Raadu 2011 pulse-phase transient overpredicts peak Te/ne relative to the paper's reported IRM values; gas pressure 0.5 Pa is an unresolved assumption and bulk-zone parameters are explicit mapping assumptions, not fitted.
- Phase 10 Cu Gudmundsson Case I single-pulse transient with simplified eta_other=0.10/bohm_limited matches reported peak Te~4.3-6.8 eV, ne~1e19 and Cu+ dominance, but the full 560 Hz periodic bohm-limited state converges to a current-starved/low-Te state (within_rates_validity false); it is explicitly flagged and not claimed as a maintained periodic discharge.
- Two-channel power deposition is implemented with explicit uncalibrated recapture/bulk-routing parameters; it is compared with the simplified model but not claimed as device-calibrated physics.
- Dynamic Cu metastable states are not added to the 10-state IRM; reduced QSS level-balance is a diagnostic/benchmark only. Ar* quenching remains missing and uses explicit effective input.
- Waveforms are digitized from open-access paper figures, not raw measured data; digitization uncertainty remains.
- Device-level physical validation remains BLOCKED; literature-condition comparisons are not experimental validation or parameter calibration targets.
