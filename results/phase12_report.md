# Phase 12 验证报告（可用磁控溅射物理模型收敛）

日期：2027-01-02。Gate：`PARTIAL_PASS_LITERATURE_NOT_MATCHED`。

> 范围：WP0 审查整改、WP1 碰撞网络、WP2 关键物理闭合、WP3 文献/周期收敛、WP4 状态到 OES、WP5 科研验收；器件级验证仍 BLOCKED。

## 检查结果

| ID | 状态 | 类型 | 内容 | 判据/证据 |
|---|---|---|---|---|
| P12-WP0-CONSERVATION-POWER-RATIO-01 | PASS | wp0_units_conservation_protocol | WP0: Cu absolute-population conservation, SI power-unit conversion, and consistent derived Cu+/Ar+ ratio protocol | conservation <=1e-12; energy loss 7.726 eV; P=e*ne*n_Cu*k_iz*E_iz; ratio required/scored and malformed inputs NOT_MATCHED |
| P12-WP1-LOW-TE-CROSS-SECTION-01 | PASS | wp1_low_te_extension | WP1: explicit low-temperature Cu cross-section extension helpers (Eq.3/Eq.4 excitation, threshold-scaled ionization, fine-structure step mixing anchored at 1 eV) | positive finite cross-section-integrated low-Te rates; mixing step model anchored at Table1 Te=1 eV; not a direct published-fit extrapolation |
| P12-WP1-COLLISION-NETWORK-01 | PASS | wp1_collision_network | WP1: theoretical Cu/Al elastic model, conservative Cu(2S,2D5,2D3,2P,Cu+), Fig.1 energy-loss audit without fitting | explicit theoretical elastic label; same denominator ground k_iz; no fit to Fig.1; sum of fractions=1; residual attributed to missing higher levels/Shorifuddoza elastic |
| P12-WP2-CLOSURE-IDENTITIES-01 | PASS | wp2_closure | WP2: flux-weighted target species partition and predicted-current identity | predicted I_eff=I_Bohm_supply on active waveform; target species split = n_i*u_b flux share != density share; split sum = total target loss |
| P12-WP3-SINGLE-VS-TWO-ZONE-01 | PASS | wp3_single_vs_two_zone | WP3: same-geometry/waveform single-zone limit -> two-zone transport -> flux/elastic/resolved-level comparison | six finite same-time samples; stage deltas isolate transport mapping vs process/resolved-level changes; not a PASS claim for literature match |
| P12-WP3-LIT-AL-01 | NOT_MATCHED | wp3_literature_comparison | WP3: Al Raadu 2011 strict v0.5 same-time comparison at 50 us | all required observables inside explicit windows at 50 us; otherwise NOT_MATCHED |
| P12-WP3-LIT-CU-01 | NOT_MATCHED | wp3_literature_comparison | WP3: Cu Gudmundsson 2022 Case I strict v0.5 same-time comparison at 40 us (ratio scored) | Te/ne/metal fraction/Ar depletion/derived Cu+/Ar+ ratio all inside explicit windows at 40 us; otherwise NOT_MATCHED |
| P12-WP3-PERIODIC-CHECKS-01 | PASS | wp3_periodic_convergence | WP3: real Cu Case I 560 Hz full-period particle/energy/current/validity checks and 0.15x resolved-Cu model-scope runs (published-fit and explicit low-Te cross-section extension) | periodic closures <=1e-5, energy imbalance <=1e-4; published-fit and low-Te cross-section extension scopes reported separately; no floor/heating tuning |
| P12-WP3-FULL-PERIOD-CREDIBLE-TARGET | PASS | wp3_acceptance_target | WP3 target: at least one full-period credible model-scope cycle under explicit low-Te cross-section extension (strict published-fit scope and real Case I status reported separately) | full-period credible model-scope case requires explicit low-Te cross-section extension flag, extended all-sample validity, maintained current and closures <=1e-5; strict published-fit scope remains separately false for real Case I and scaled published run |
| P12-WP4-STATE-OES-DATA-01 | PASS | wp4_state_oes_data | WP4: three fixed PlasmaState cases (pure Ar, Ar-Al DCMS, Ar-Cu HiPIMS) with Te/ne/charge densities/applicability/uncertainty and ArSpec request files | 3 valid states; quasineutrality residual <1e-6; ArSpec files validate; no spectral forward fabricated |
| P12-WP4-STATE-OES-DATA-02 | PASS | wp4_oes_boundary | WP4: example OES input figure and ArSpecTwin consumer boundary probe (explicit blocker, no repo modification) | figure exists; boundary probe documents whether ArSpecTwin can consume arspec_cr_request and fixed charge-state populations; no forced closed-CR recomputation |
| P12-WP4-CLI-CONFIG-WORKBENCH-01 | PASS | wp4_software_closure | WP4: CLI/DeviceConfig/Workbench synchronization for predicted current, resolved Cu levels and theoretical elastic option | DeviceConfig roundtrip+mapping; CLI help exposes predicted/resolved/elastic options; Workbench source wires selectors |
| P12-WP5-NUMERICS-TWO-TOLERANCES-01 | PASS | wp5_numerics | WP5: independent numerical check across tolerances and output time grids (BDF 5e-6/1e-6/1e-7) and closure residuals | same periodic benchmark converges at three tolerances/output grids; peak Te difference <0.05 eV and peak ne relative difference <0.1%; closure<1e-5; energy imbalance<1e-4 |

## 关键结果

- 全周期可信算例（显式低温截面扩展模型范围）：`True`；严格 published-fit 全周期可信：`False`。
- Al 严格同时间：`NOT_MATCHED`（失败观测量：`['electron_density_m3', 'metal_ion_fraction', 'argon_depletion_fraction']`）。
- Cu 严格同时间（含派生 Cu+/Ar+ 计分）：`NOT_MATCHED`（失败观测量：`['electron_temperature_eV', 'electron_density_m3', 'argon_depletion_fraction', 'Cu_plus_over_Ar_plus_ratio']`）。
- 真实 Case I 周期：收敛=`True`，峰值输入/供给=`20.58616090407281`/`4.609407714221254` A，活性维持/全周期可信=`False`/`False`，余辉最低 Te=`0.012830609751339997` eV，最大 Ar 耗尽=`0.991588753702244`，状态=`current_supply_limited`。
- 0.15× 分辨 Cu 能级（published-fit）算例：收敛=`True`，主相位可信=`True`，全周期可信=`False`，余辉最低 Te=`0.0129192186380285` eV，峰值 2D5/2D3=`5.830737085291065e+18`/`3.1185715936054446e+18` m^-3。
- 0.15× 分辨 Cu 能级（显式低温截面扩展）算例：收敛=`True`，周期数=`29`，主相位可信=`True`，全周期可信=`True`（published-fit scope=`False`），余辉最低 Te=`0.016440889511511417` eV，模型速率有效域=`[0.01, 5]` eV。
- Fig.1 基态 Maxwellian 每次电离能损审计（未拟合参考曲线）：`[(1.0, 590.54, 670.0, -0.119), (2.0, 65.13, 87.0, -0.251), (3.0, 33.61, 48.0, -0.3), (5.0, 20.17, 30.0, -0.328)]`。
- 三案例 PlasmaState 导出与 ArSpec 请求：`True`；ArSpecTwin 消费端状态：`BLOCKED_CONSUMER_NO_CR_REQUEST_READER_AND_NO_FIXED_CHARGE_STATE_CONSTRAINT`。
- 数值双容差/双方法周期对照：`True`。

## 证据文件

- `results/phase12/tables/periodic_cases.csv`
- `results/phase12/tables/literature_same_time_stage_comparison.csv`
- `results/phase12/tables/afterglow_energy_and_rarefaction_budget.csv`
- `results/phase12/tables/low_temperature_cu_ionization_audit.csv`
- `results/phase12/tables/three_case_plasma_states.csv`
- `results/phase12/tables/arspec_boundary_probe.json`
- `results/phase12/tables/evidence_hashes.csv`

## 局限

- Strict published-fit full-period credibility remains false: real Case I is supply-limited and afterglow Te falls below the Cu 1-7 eV published fit range; the scaled published-fit resolved run also stays false. A full-period credible MODEL-SCOPE case is established only under the explicit low-temperature cross-section extension (0.15x resolved, min Te ~0.016 eV, flag low_temperature_cross_section_extension_active, floor 0.01 eV, published-fit scope flag still false).
- No density floor, Te floor or heating coefficient was tuned to force maintenance; below published ranges rates use explicit cross-section integration (Ar IEEJ, Cu ALADDIN ionization, Cu Eq.3/Eq.4 excitation, threshold-scaled Cu* ionization, step-threshold fine-structure mixing anchored at Te=1 eV, detailed-balance de-excitation) and are reported with a separate published-fit validity flag.
- The Cu resolved-level IRM couples 2S/2D5/2/2D3/2 dynamically and 2P in QSS (ns radiative lifetime); Ar* Penning is exercised in offline Cu kinetics but cannot be applied inside the IRM without an Ar* population; Ar* quenching remains data-blocked.
- Cu higher excited levels (4P/4D/4F, 5s, 5p/4d) from Gudmundsson Fig.1/Bogaerts Fig.2 and Shorifuddoza Cu elastic evaluated data are not available locally; Fig.1 energy-loss audit shows explicit negative residuals (-12% to -33%) rather than fitting the reference curve.
- The screened-Coulomb Born Cu/Al elastic model is explicitly theoretical, not evaluated data; low-energy (<~1 eV) polarization/exchange/resonance physics is missing.
- Predicted-current mode is implemented and identity-tested, but an ideal voltage+Bohm free-running periodic solve without external circuit impedance/current limiting is numerically unstable/runaway for Case I; this is reported as a model/circuit closure limitation, not hidden.
- ArSpecTwin public boundary currently has no arspec_cr_request reader and no fixed per-charge-state population constraint; state and request files are preserved and no forced closed-CR re-solution or modification of ArSpecTwin was performed.
- Literature v0.5 comparisons remain NOT_MATCHED; completion is never counted as PASS. Device-level validation remains BLOCKED.
