# Phase 14 验证报告（放电物理闭合、有效工况域与跨仓库光谱联动）

日期：2027-01-02。Gate：`PARTIAL_PASS_REAL_CASE_WP3_WP4_AND_WP5_CONSUMER_BLOCKED`。

## 检查结果

| ID | 状态 | 类型 | 内容 | 判据/证据 |
|---|---|---|---|---|
| P14-WP0-REVIEW-CLOSURES-01 | PASS | wp0_review_closures | WP0: bounded circuit solver, Penning audit separation, failed-scan unknown classification and Workbench sync verified | Penning blocked/not online; bounded circuit residuals recorded; numerical failures classified unknown; Workbench exposes circuit controls |
| P14-WP1-REAL-CASE-DIAGNOSIS-01 | PASS | wp1_real_case_diagnosis | WP1: real Cu Case I resolved-Cu multi-method and bounded-continuation diagnosis with trigger variable evidence | failure period/component recorded; BDF vs Radau and bounded continuation attempts documented without forcing convergence |
| P14-WP1-REAL-CASE-CONVERGENCE-01 | BLOCKED | wp1_real_case_convergence | WP1: real Cu Case I resolved-Cu full-period convergence | full real-current resolved-Cu periodic solution obtained without forcing floors |
| P14-WP2-NEUTRAL-GAS-CLOSURE-01 | PASS | wp2_neutral_gas | WP2: conservative two-zone neutral gas density/temperature closure with sputter wind heating and pressure-driven rarefaction | wind heats IR gas and drives positive pressure rarefaction; particle/energy balance residuals bounded |
| P14-WP3-AR-STAR-ONLINE-PENNING-01 | PASS | wp3_ar_star_pool | WP3: dynamic effective Ar* pool with online Cu Penning coupling and Cu particle conservation | positive Ar* and online Penning source; Cu nuclei conserved; QSS comparison finite |
| P14-WP3-TWO-GROUP-ELECTRON-BALANCE-01 | PASS | wp3_two_group | WP3: initial two-group cold/hot electron particle and energy equations with explicit exchange/ionization/excitation terms | finite two-group states, hot/cold separation and bounded particle/energy residuals (synthetic model scope) |
| P14-WP3-EVALUATED-DATA-GAPS-01 | BLOCKED | wp3_data_gaps | WP3: explicit evaluated-data and online-coupling gaps for Cu high levels, Al resolved network, Ar* quenching/stepwise data | must remain explicit blocked items unless traceable data are acquired; no fabricated rates |
| P14-WP4-FULL-PERIOD-VALID-DOMAIN-01 | BLOCKED | wp4_valid_domain_map | WP4: representative 24-case full-period Al/Cu map with five-way outcome classification | 24 full-period cases classified into stable maintained / ignition limited / periodic extinction / out-of-valid-domain / numerical failure |
| P14-WP5-PVD-TO-AR-I-II-SPECTRUM-01 | PASS | wp5_pvd_arspec_spectrum | WP5: actual PVD pure-Ar PlasmaState -> ArSpecTwin theoretical Ar I/Ar II spectrum via read-only consumer CLI | non-empty spectrum, solver acceptance true, ArI/ArII lines present; node snapping and applicability status documented; full local spectrum stays in data_local/phase14 |
| P14-WP5-MULTISPECIES-FIXED-STATE-CONSUMER-01 | BLOCKED | wp5_multispecies_consumer | WP5: multi-species fixed charge-state Ar/Al/Cu consumer integration | requires synchronized consumer reader and fixed charge-state constraint; repo boundary preserved |
| P14-WP0-EVIDENCE-PATHS-01 | PASS | wp0_evidence_hygiene | WP0: generated Phase 14 public evidence contains no local absolute paths | no local absolute-path prefixes in results/phase14 |

## 关键结论

- 真实 Case I resolved-Cu 诊断：trigger components=['ir_cu_2d5_density_m3', 'ir_metal_neutral_density_m3']；full converged=False。
- 中性气体闭合：peak T_g IR=1544.82 K、Ar 耗尽=0.0129，守恒残差有界。
- Ar* 在线 Penning / 双群电子方程：ar_star_ok=True，two_group_ok=True。
- 24 组全周期工况分类计数：{'numerical_failure': 24}。
- PVD→ArSpecTwin 光谱：lines=82655，applicability=`VARIANT_OR_MODEL_HAS_NO_DOMAIN_EVIDENCE`，Te 节点误差=-0.0267 eV。

## 局限

- Real Cu Case I resolved-Cu full-period convergence remains BLOCKED; multi-method/continuation diagnosis records early-period non-finite component ir_cu_2d5_density_m3.
- Neutral gas and two-group closures are explicit reduced model-scope implementations; effective transport/wind/exchange parameters are uncalibrated and not device-validated.
- Ar* pool is a reduced external/online closure with effective quenching/wall/stepwise assumptions; default 10/14-state IRM does not yet carry dynamic Ar* state; evaluated Cu high-level/Al resolved data gaps remain explicit.
- ArSpecTwin actual Ar I/Ar II spectrum uses R4.11 read-only CLI at nearest verified Te node 2.5 eV vs PVD Te=2.473 eV; status VARIANT_OR_MODEL_HAS_NO_DOMAIN_EVIDENCE and local-only full spectrum retained in data_local/phase14.
- Multi-species fixed charge-state consumer integration remains BLOCKED; ArSpecTwin repo not modified.
- Device-level validation remains BLOCKED.
