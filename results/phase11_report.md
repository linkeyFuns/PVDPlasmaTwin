# Phase 11 验证报告（HiPIMS 放电维持机制与完整周期物理闭合）

日期：2027-01-01。Gate：`PARTIAL_PASS_LITERATURE_NOT_MATCHED`（local mode: `full_local_physical_data`）。

> 范围：Phase 11.1 可信度整改、11.2 余辉/重燃、11.3 碰撞网络补齐与审计、11.4 严格同时间文献比较、11.5 CLI/配置/Workbench/PlasmaState/ArSpec 接口闭合；器件级物理验证仍 BLOCKED。

## 检查结果

| ID | 状态 | 类型 | 内容 | 判据/证据 |
|---|---|---|---|---|
| P11-UI-CLI-01 | PASS | interface_and_propagation | CLI flags, DeviceConfig validation/mapping, Workbench wiring and PlasmaState->ArSpec credibility propagation | CLI/DeviceConfig carry current_closure and power_deposition_model/fraction fields; invalid simplified+fast fractions rejected; Workbench source wires selectors/inputs/diagnostics; exported state and ArSpec request retain discharge_credibility, status_flags and device_validation_eligible=False |
| P11-CU-VALIDITY-01 | PASS | physical_data_validity | Cu reduced-network applicability corrected to published Te=1-7 eV (grid/extrapolation 0.05-15 eV kept numerical only) | Cu reduced manifest effective validity exactly [1.0,7.0] eV; table grid [0.05,15] eV not claimed as valid; combined Cu+Ar IRM validity is intersection [1.0,5.0] eV because Ar dataset caps at 5 eV |
| P11-CURRENT-MAINT-01 | PASS | numerical_and_physics_consistency | Discharge maintenance judgment: supply ratio criterion across imposed vs bohm_limited and main-current phase | Maintenance is judged from min(I_Bohm_supply/I_input) regardless of clipping: imposed starved Case I is flagged current_supply_limited + imposed_current_exceeds_bohm_supply_not_clipped; bohm_limited clips effective current to supply and still flags supply-limited; scaled 0.15 case is main-phase maintained/credible while full-period remains not credible due afterglow extrapolation |
| P11-SEE-SAMPLING-01 | PASS | numerical_diagnostic_alignment | SEE diagnostic sampling time/metal-ion-fraction alignment fix | Phase10 _single_pulse_metrics returns same-time 40 us metal fraction equal to independent aligned trajectory and peak SEE equals independently aligned range(0,n,10) evaluation |
| P11-AFTERGLOW-01 | PASS | afterglow_and_discharge_maintenance_physics | Afterglow electron loss, residual plasma, re-ignition and quantitative non-maintenance explanation (560 Hz Case I + 0.15x model-scope) | Both periodic cases converge without altering density floor or heating coefficient; Case I starved state flagged current-limited and outside Cu validity in afterglow; scaled 0.15 main phase 100% rate-valid/maintained/credible while full period remains false; afterglow metrics finite and wall/electron-loss balance recorded |
| P11-CU-META-01 | PASS | collision_network_dynamic_coupling | Dynamic periodic reduced Cu(2D5,2D3,2P) metastable coupling along converged IRM trajectory | Periodic reduced-level ODE converges from Table 1 fits on both converged trajectories; returns finite dynamic metastable ratios and energy-loss-per-ionization; explicitly one-way/offline, no elastic channel, with Te-validity fraction warning (afterglow below 1 eV) |
| P11-COLLISION-AUDIT-01 | PASS | collision_network_data_audit | Collision-network coverage audit: Ar elastic in IRM, Cu metastables offline, explicit Cu/Al elastic/charge-exchange and Ar* quenching gaps | Audit confirms Ar electron elastic is in 10-state IRM; Cu metastable/stepwise and heavy-particle channels are offline reduced-network diagnostics only; Cu elastic, Cu IRM heavy coupling, Al elastic/charge-exchange/metastables and Ar* quenching remain explicitly blocked/missing with no fabricated rates |
| P11-STRICT-PROTOCOL-01 | PASS | literature_comparison_protocol | v0.4 strict same-time literature scoring protocol integrity (no completion-only PASS) | Scorer returns PASS only if every required observable lies in explicit window; any failed observable returns NOT_MATCHED with failed list and completion_alone_pass=False |
| P11-LIT-AL-01 | NOT_MATCHED | literature_condition_comparison | Al Raadu 2011 strict same-time literature comparison at 50 us (v0.4 protocol) | PASS only when Te, ne, metal ion fraction and Ar depletion all lie inside explicit literature/tolerance windows at the 50 us current maximum; otherwise NOT_MATCHED |
| P11-LIT-CU-01 | NOT_MATCHED | literature_condition_comparison | Cu Gudmundsson 2022 Case I strict same-time literature comparison at 40 us (single-pulse and 560 Hz periodic, v0.4 protocol) | PASS only when required same-time observables satisfy explicit windows at 40 us; both single-pulse and periodic status recorded; completion alone is never PASS |
| P11-CRED-PROP-01 | PASS | interoperability_credibility_propagation | Credibility flags propagated through PlasmaState export and versioned ArSpec CR request for real periodic solutions | Real periodic solution export and ArSpec request retain discharge_credibility/status_flags and device_validation_eligible=False; warnings include discharge credibility flags; scaled 0.15 state retains main-phase credible flag while full-period remains false |

## 关键结论

- 接口检查：`interface_ok=True`；可信度接口传播：`credibility_propagation_ok=True`。
- Cu 速率有效范围修正：`True`；电流维持判断：`True`；SEE 采样对齐：`True`。
- Case I 560 Hz 周期收敛：`True`；全周期电流维持：`False`；0.15× 模型范围主阶段可信：`True`。
- 严格文献同时间比较：Al=`NOT_MATCHED`，Cu single-pulse=`NOT_MATCHED`，Cu periodic=`NOT_MATCHED`。
- 余辉/重燃：`True`；Cu 亚稳态离线动态耦合：`True`；碰撞网络审计：`True`。

## 为什么周期放电不能维持（定量）

- 实际文献电流 Case I（560 Hz，数字化波形峰值 20.58616090407281 A）：Bohm 供流峰值约 4.6327000242120935 A，活性阶段最小供流/输入比 0.18382855380874047，平均供流亏缺分数 0.5632149749245756；状态标记 `['outside_rates_validity_active_phase', 'outside_rates_validity_high_current_phase', 'outside_rates_validity_afterglow', 'current_supply_limited', 'current_supply_limited_main_current_phase']`。
- 余辉占周期 0.9777555611097226；脉冲末端 Te≈0.9800633375596022 eV，余辉最低 Te≈0.01303251320568607 eV，末端残留 Te≈0.013890198919677592 eV；密度保留分数 0.18344451285987295，电子损失分数 0.816555487140127；壁损失占电子损失 1.0；余辉积分电离源/电子损失比 0.03669241452230175（源远小于损失），净电子损失为脉冲末端总数的 0.49479432756713343；余辉内模型速率有效时间比例 0.0。
- 0.15× 缩放模型范围算例（显式只缩放电流，不改加热系数/密度下限）：峰值输入 3.0879241356109213 A，主电流阶段最小维持比 1.1915674872669335、平均 1.3863890870142144，主阶段速率有效比例 1.0，`credible_for_main_current_phase_analysis=True`；但全周期仍为 `False`（余辉内速率有效时间比例仅 0.000510986203372509，几乎全部低于 Cu 1 eV 下限），不声称全周期速率有效或器件验证。

## 局限

- Full-period rate validity cannot be claimed for the Cu Case I 560 Hz periodic cycle: afterglow Te falls below the Cu reduced-network lower bound 1 eV for essentially the entire afterglow (rate-valid afterglow fraction = 0 for Case I; 0.051% for the 0.15x case) and below the combined Ar/Cu 1-5 eV window, while literature-current Bohm supply is below imposed current. Flags are propagated rather than hidden.
- The 0.15x current-scaled Case I periodic solution is a model-scope main-current-phase credibility case, not a literature reproduction and not a device-validated discharge; its afterglow is still outside Cu validity.
- Dynamic reduced Cu metastable coupling is an offline one-way ODE driven by the 10-state IRM trajectory; it is not a back-coupled metastable state in the 10-state IRM, and Cu elastic momentum transfer is still missing.
- Al elastic/charge-exchange/metastable-resolved processes and Ar* quenching remain missing/blocked; no rates were fabricated. Al uses lumped excitation + ground ionization only.
- Strict v0.4 same-time literature comparisons are NOT_MATCHED for Al and Cu; completion of a solve is never counted as PASS. The reported mismatches are retained as evidence, not tuned away by adjusting heating coefficients or density floors.
- Workbench validation is static source-wiring plus interface behavior; the Streamlit UI was not interactively rendered in this script.
- Device-level physical validation remains BLOCKED; all model-scope and literature comparisons are not experimental validation.
