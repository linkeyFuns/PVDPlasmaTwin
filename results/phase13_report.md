# Phase 13 验证报告（多物理放电闭合与 OES 链路）

日期：2027-01-02。Gate：`PARTIAL_PASS_ARSPEC_CONSUMER_AND_RESOLVED_CASE1_BLOCKED_WP3_GAPS`。

## 检查结果

| ID | 状态 | 类型 | 内容 | 判据/证据 |
|---|---|---|---|---|
| P13-WP0-REVIEW-FIXES-01 | PASS | wp0_review_fixes | WP0: same-time actual-time check, tri-level channel audit, legacy stepwise usage corrected, Cu ground/current export semantics code checked in tests | wrong sample time -> NOT_MATCHED; tri-level fields complete; legacy stepwise not marked equation-used |
| P13-WP1-SINGLE-ZONE-01 | PASS | wp1_single_zone | WP1: independent 5-state single-zone IRM benchmark vs two-zone IRM at same geometry/waveform for Al and Cu | true single-zone 5-state balance finite at 50/40 us; geometry/waveform kept identical to two-zone comparison |
| P13-WP1-CIRCUIT-PREDICTED-01 | PASS | wp1_circuit_coupling | WP1: voltage-controlled predicted-current series-resistance circuit case with full circuit energy budget (no forced input current) | converges; predicted current positive and below waveform reference; E_supply=E_delivered+I^2R; closure<1e-5; energy imbalance<1e-4 |
| P13-WP1-REAL-CASE1-RESOLVED-01 | BLOCKED | wp1_real_case1_resolved | WP1: real Cu Case I 560 Hz resolved-Cu low-Te full-period attempt | if converged, report full-period particle/energy/current/validity; if not converged, record failure period/event and residual mechanism without forcing convergence |
| P13-WP2-RAREFACTION-ABLATION-01 | PASS | wp2_gas_transport | WP2: independent gas-rarefaction / exchange ablation on Cu Case I single pulse; quantitative attribution of Ar depletion | monotonic depletion vs rarefaction_coupling; rc=0 near zero depletion; quantitative attribution recorded |
| P13-WP3-COLLISION-USAGE-AUDIT-01 | PASS | wp3_collision_usage | WP3: tri-level collision-channel audit (data acquired / code wired / equation used) and explicit online-dynamics gaps | tri-level status complete; online Ar* pool/Penning, Cu high levels, Al resolved levels and hot-electron group remain explicitly blocked/not yet implemented (not fabricated) |
| P13-WP4-PARAMETER-SCAN-01 | PASS | wp4_parameter_scan | WP4: systematic Al/Cu parameter scan across pressure, voltage, pulse width, period/frequency/duty/target (>=100 cases), phase map and sensitivity ranking | >=100 completed single-pulse cases with phase map, non-maintainable region flags and parameter sensitivity ranking |
| P13-WP5-STATE-ARSPEC-REQUESTS-01 | PASS | wp5_state_contract | WP5: three PVD cases exported to PlasmaState and versioned ArSpec requests with WP0 Cu-ground/current semantics checks | pure Ar/Ar-Al DCMS public states + Ar-Cu HiPIMS restricted state in data_local/phase13; requests validate; canonical Cu=ground 2S; current_A=effective |
| P13-WP5-ARSPEC-CONSUMER-01 | BLOCKED | wp5_arspec_consumer | WP5: ArSpecTwin consumer boundary probe for fixed charge-state populations and end-to-end spectrum chain | requires consumer-side arspec_cr_request reader and fixed per-charge-state population constraint; if absent, mark BLOCKED and continue other WPs |
| P13-WP0-EVIDENCE-PATHS-01 | PASS | wp0_evidence_hygiene | WP0: generated Phase 13 public evidence contains no Windows/local absolute paths | no local absolute-path prefixes in results/phase13 |

## 关键结论

- 独立单区 IRM 对照：`True`；电压控制串阻预测电流电路算例：`True`。
- Ar 稀化消融：`True`；参数扫描：`True`（162 组）。
- ArSpecTwin 消费端：`BLOCKED_CONSUMER_SYNC_REQUIRED_NO_CR_REQUEST_READER_AND_NO_FIXED_CHARGE_STATE_CONSTRAINT`。

## 局限

- ArSpecTwin still lacks an arspec_cr_request reader and fixed per-charge-state population constraint; WP5 end-to-end spectrum output remains BLOCKED until synchronized consumer-side development in the ArSpecTwin repository.
- Real Case I with resolved-Cu low-Te extension did not converge to a full period (fails in early periods; see real_case1_resolved_attempt.json); the stable predicted-current circuit case is model-scope evidence, not a real-current full-period reproduction.
- Dynamic Ar* effective pool, online Penning coupling, Cu high-lying excited levels, resolved Al level network and an independent hot-electron group were not implemented in this round; collision audit records them as explicit data/model gaps (not fabricated).
- Rarefaction ablation shows the effective rarefaction coupling dominates Cu Ar depletion (rc=0 -> ~0.3% depletion; rc=10 -> ~99.9%), while gas-exchange refill is too slow; no calibrated physical coefficient was fabricated to match literature.
- The voltage-controlled series-resistance predicted-current case is model-scope evidence only; it does not validate device behavior or replace literature-condition parameter validation.
- Parameter scan uses the 10-state lumped single-pulse model (single pulse window per period), not full periodic memory; frequency/duty trends are therefore transient scan trends, not multi-period convergence maps.
- Device-level physical validation remains BLOCKED.
