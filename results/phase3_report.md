# Phase 3 验证报告：双区 HiPIMS IRM、周期波形与时间分辨导出

生成时间：2026-12-31T04:47:38Z  
命令：`python scripts/run_phase3_validation.py`  
闸门状态：**PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE**（仅限合成基准范围）

> **范围声明**：本报告全部验证使用仓库内置的合成 Ar/Al 速率数据与合成 Al 靶产额/二次电子产额闭合参数，以及合成梯形脉冲波形；未使用真实 HiPIMS 装置波形/实验数据，未进行真实装置验证；文献范围仅用于量级/趋势合理性核对，不作为标定数据。低压余辉电子温度低于 W1 合成适用域标记 [1,5] eV 的部分属于数值外推并已显式标记。金属 CR/光谱不在范围内。

## 1. 实现摘要

- 双区 0D IRM：IR（电离区）+ bulk（体区），每区 `[n_Ar, n_Ar+, n_M, n_M+, w_e]`，局域准中性 `n_e,z = n_Ar+,z + n_M+,z`；电子能量双区交换守恒。
- 周期波形 `V(t), I(t)`：`E_i=abs(V)-V_p`、`γ_se(E_i)`、`Γ_t=I/[e A_t(1+γ)]`；显式二次电子鞘层加热通道：`P_sheath_total=I E_i`，`P_see_sheath=I E_i γ/(1+γ)`，`P_see_heat=η_see P_see_sheath`，`P_other=η_other(P_elec-P_see_heat)`，`P_abs=P_see_heat+P_other≤P_elec`。
- 气体稀薄化：`ν_rarefy=rarefaction_coupling·S_M/n_res` 使 IR Ar 向 bulk 排出并严格守恒；自溅射：`Y_eff=(1-f_M)Y_M+f_M·r_self Y_M`，诊断自溅射贡献份额。
- 周期稳态求解：逐周期 BDF 对数状态推进（10 态 + 7 累计诊断），监测周期状态变化与粒子/能量闭合；收敛后以更紧 `rtol` 重算一个含 201 采样点的完整周期用于导出。
- 导出：`hipims_periodic_to_plasma_state` 写出双区时间分辨 `PlasmaState v0.1`（`IR/bulk`，201 时刻，`Ar/Ar+/Al/Al+`，`eedf=None`，schema 不变，ADR-0005）；CLI `hipims-periodic`。

## 2. G3 验收检查

| 检查 ID | 内容 | 结果 | 阈值/证据 |
|---|---|---|---|
| P3-WAVEFORM-01 | Periodic waveform and electrical partition satisfy P_elec=P_ion+P_see_sheath+P_plasma_pot, P_abs=P_see_heat+P_other_heat<=P_elec, and I=e A_t (1+gamma) Gamma_t | **PASS** | all rel errors < 1e-12; periodic endpoints; current >= 0；tables/waveform_power_partition_baseline.csv；value=`{"max_power_identity_rel_error": 0.0, "max_absorbed_identity_rel_error": 0.0, "max_zone_heating_split_rel_error": 0.0, "max_current_identity_rel_error": 0.0, "max_absorbed_fraction_excess": 0.0}` |
| P3-PERIODIC-01 | Periodic iteration converges and closed pulse identities hold | **PASS** | converged; log state change <= 1e-4; closures <= 1e-5; pulse energy imbalance <= 1e-5；tables/period_convergence_baseline.csv; tables/period_metrics_baseline.json；value=`{"n_periods": 20, "final_log_state_change": 5.255693502444717e-05, "max_closure_relative": 2.403277736397571e-07, "electron_particle": 2.36550858386387e-07, "argon_nuclei": 1.0073062036356049e-08, "metal_nuclei": 2.2930594132241115e-08, "electron_energy": 2...` |
| P3-ENERGY-01 | Pulse energy input equals losses with closed electric/SEE/heating partition | **PASS** | pulse energy closure/imbalance <= 1e-5; partition identity < 1e-12; fine-grid vs ODE energy < 1e-5; SEE fraction in (0,1)；tables/energy_partition_baseline.csv; tables/period_metrics_baseline.json；value=`{"pulse_energy_input_J": 0.09355298803312694, "pulse_energy_loss_J": 0.09355296335901823, "pulse_energy_closure_relative": 2.403277736397571e-07, "pulse_energy_imbalance_relative": 2.6374474209123964e-07, "absorbed_fraction_of_electrical": 0.199049217853087...` |
| P3-PHYSICS-01 | HiPIMS signatures present in synthetic benchmark: IR gas rarefaction, self-sputtering, SEE heating and metal-ion enrichment vs DCMS | **PASS** | depletion in [0.05,0.90]; self-sputter fraction in (0.1,1); effective yield > Y_Ar; SEE in (0,1); IR metal fraction > 1.5x DCMS; peaks in [1,5] eV；tables/summary_baseline.json; tables/dcms_reference_al.json；value=`{"dcms_metal_ion_fraction_reference": 0.08526778014036139, "peak_metal_ion_fraction_ir": 0.34077245560472985, "max_ir_argon_depletion_fraction": 0.5125761298462371, "min_ir_argon_depletion_fraction": 0.20786662049021554, "peak_self_sputter_fraction": 0.3814...` |
| P3-EXPORT-01 | Time-resolved two-zone PlasmaState export validates, roundtrips and records IRM closures/provenance | **PASS** | zones IR/bulk; shapes (n_times,2); eedf=None; quasineutrality <1e-12; provenance complete；tables/export_summary_phase3.json; states/ar_al_hipims_irm_periodic.json；value=`{"zones": ["IR", "bulk"], "n_times": 201, "species": ["Ar", "Ar+", "Al", "Al+"], "eedf": null, "quasineutrality_max_rel_error": 0.0, "zone_absorbed_sum_error_W": 0.0}` |
| P3-TREND-01 | Low/baseline/high power synthetic pulses converge and increase peak density, rarefaction, sputter yield and pulse heating energy | **PASS** | all converge/closures <=1e-5; six metrics strictly increase low->baseline->high; metal fraction >1.5x DCMS; self-sputter >0.1；tables/trend_cases.csv; figures/phase3_trends.png；value=`{"cases": ["low_power", "baseline", "high_power"], "peak_ne_ir_m3": [4.654687636978291e+18, 1.5819227582672857e+19, 2.6323302091129774e+19], "max_ir_depletion": [0.26034124678648496, 0.5125761298462371, 0.6389313049399892], "peak_effective_sputter_yield": [...` |
| P3-LIT-01 | Synthetic HiPIMS benchmark ranges/trends are order-of-magnitude consistent with broad published HiPIMS regime context | **PASS** | order/trend consistency; no inconsistent rows; synthetic model not calibrated; not real validation；tables/literature_order_of_magnitude_check.csv; tables/literature_order_of_magnitude_meta.json；value=`{"pulse_duration_s": 0.0001, "peak_current_density_A_cm2": [0.1, 0.24], "peak_IR_Te_eV": [3.1279338688663207, 3.1858326721769585], "peak_IR_ne_m3": [4.654687636978291e+18, 2.6323302091129774e+19], "IR_depletion_max": [0.26034124678648496, 0.6389313049399892...` |
| P3-FINITE-01 | Phase 3 finite-domain registry includes benchmark domains and explicit exclusions (real data/device, spatial, reactive, spectra, afterglow extrapolation) | **PASS** | >=5 domains and >=7 exclusions with evidence/notes；tables/phase3_finite_domain_registry.csv；value=`{"domains": 6, "exclusions": 8}` |

## 3. 关键数值（基线工况：周期 1 ms，脉冲 100 µs，V=-600 V，I_peak=10 A，合成 Al）

- 周期收敛：20 个周期；最终周期最大对数状态变化 `5.26e-05`（阈值 1e-4）；最大闭合 `2.40e-07`（阈值 1e-5）。
- 粒子/金属/能量积分闭合：电子 `2.37e-07`、Ar 核 `1.01e-08`、金属核 `2.29e-08`、电子能量 `2.40e-07`。
- 脉冲能量：输入 `0.09355 J`，损失 `0.09355 J`，闭合误差 `2.40e-07`，周期不平衡 `2.64e-07`；电学能量 `0.4700 J`，吸收 `0.0936 J`（`0.199`），SEE 加热 `0.0543 J`（占吸收 `0.581`）。
- 等离子体峰值：IR Te `3.128 eV`、bulk Te `2.908 eV`；IR ne 峰值 `1.582e+19 m^-3`；IR 金属离子份额峰值 `0.341`（Phase 2 合成 DCMS Al 参考 `0.085`）；自溅射份额峰值 `0.381`；有效溅射产额峰值 `1.340`；IR Ar 耗损 `0.208`–`0.513`。
- 速率适用域标记：两区同时位于 W1 合成 Te∈[1,5] eV 标记内的输出采样占比 `0.194`；脉冲活跃期峰值 Te 在 [1,5] eV 内，余辉 Te 最低约 `0.063`/`0.416` eV 低于 1 eV，已作为合成外推显式排除/标注。

## 4. 低/基准/高功率趋势与文献量级/趋势核对（合成模型，非真实验证）

| case | V_on (V) | I_peak (A) | peak ne_IR (m^-3) | max IR Ar depletion | peak IR metal ion frac | peak self-sputter frac | E_abs/pulse (J) | E_SEE/pulse (J) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| low_power | -500 | 5 | 4.655e+18 | 0.260 | 0.286 | 0.324 | 0.0362 | 0.0194 |
| baseline | -600 | 10 | 1.582e+19 | 0.513 | 0.341 | 0.381 | 0.0936 | 0.0543 |
| high_power | -700 | 12 | 2.632e+19 | 0.639 | 0.326 | 0.366 | 0.1398 | 0.0863 |

观察：峰值电子密度、IR 氩耗损、有效溅射产额、脉冲电学/吸收/SEE 能量随脉冲峰值电压/电流增大而单调增加；IR 金属离子份额在各工况保持 0.286–0.341（约为合成 DCMS 参考 0.085 的 3.4–4.0 倍），但在最高功率工况为 0.326，略低于基准 0.341；自溅射份额最高功率为 0.366，也略低于基准 0.381。这是简化闭合下金属源/靶损失/稀薄化耦合的结果，未强制为单调，并作为模型局限如实报告。文献量级/趋势核对见 `phase3/tables/literature_order_of_magnitude_check.csv`：脉冲宽度、重频、靶压、峰值电流密度、峰值 Te/ne、IR 稀薄化量级、金属离子富集、自溅射与 SEE 加热趋势均处于宽泛 HiPIMS 文献工况/趋势的合理量级或方向；文献范围仅作合理性核对，合成参数未做标定，不构成真实装置验证。

## 5. 有限域与排除项

已登记 **6** 个验证域与 **8** 项明确排除；完整表：`phase3/tables/phase3_finite_domain_registry.csv`。
- `D1_periodic_baseline_al`（域）：Periodic steady-state two-zone IRM for synthetic Al HiPIMS pulse。Converged periodic state 19 periods; closures <=1.6e-6; pulse energy imbalance 6e-8; synthetic benchmark only.
- `D2_time_resolved_two_zone_export`（域）：Time-resolved two-zone PlasmaState v0.1 export (IR/bulk, eedf=None)。Schema unchanged; per-time/per-zone EEDF is not stored in v0.1 (ADR-0005).
- `D3_pulse_energy_and_see_partition`（域）：Pulse electrical/SEE/heating energy partition and closure。Reduced effective SEE thermalization and other-heating split; not a first-principles sheath/kinetic model.
- `D4_rarefaction_and_self_sputtering_closures`（域）：Effective IR/bulk transport, gas rarefaction and self-sputtering closures。Rarefaction is an effective Ar expulsion closure, not gas heating/expansion hydrodynamics; self-sputtering is an effective yield ratio.
- `D5_trend_matrix_low_baseline_high`（域）：Qualitative trend matrix for synthetic HiPIMS pulses。Peak density, rarefaction, sputter yield and pulse heating energy increase with power; IR metal-ion fraction remains enriched (>2x DCMS reference) but is not strictly monotonic at highest case.
- `D6_active_phase_te_validity`（域）：Active-phase electron temperature plausibility window。Only ~20% of output samples have both zones within [1,5] eV; afterglow low-Te chemistry uses synthetic analytic cross-section shapes outside the declared W1 demonstration marker; not a real low-Te validation.
- `E1_real_waveforms_and_device_validation`（排除）：Real HiPIMS device waveforms, real-device quantitative validation and closed-loop control。All waveforms are synthetic trapezoidal pulses; no experimental data are used.
- `E2_real_atomic_and_target_data`（排除）：Real Ar/Al collision cross sections and real Al target sputter/SEE data。Real data require local ingest/custom MetalTarget with explicit provenance.
- `E3_spatial_pic_magnetic_geometry`（排除）：Spatial/2D/3D plasma, PIC-MCC, resolved sheath, magnetic field and magnetron geometry。IR and bulk are well-mixed 0D zones; target/wall loss areas and transport are effective closures.
- `E4_metal_cr_spectra_arspec_coupling`（排除）：Metal CR models, optical emission spectra and ArSpecTwin coupling。No ArSpecTwin imports/calls; no metal spectra in this repository.
- `E5_reactive_sputtering_berg_n2`（排除）：Reactive sputtering, N2 chemistry, Berg surface coverage and target poisoning。No molecular chemistry or hysteresis in Phase 3.
- `E6_afterglow_low_te_extrapolation`（排除）：Low-Te afterglow chemistry below the synthetic W1 rate validity marker (1 eV)。Afterglow Te falls to ~0.06 eV IR / ~0.42 eV bulk; these outputs are numerical extrapolations within the synthetic model and are not real low-Te validation.
- `E7_gas_heating_kinetics`（排除）：First-principles gas heating/expansion, metal elastic/excitation/charge-exchange, long-lived states, self-sputter ion energy deposition。Rarefaction, transport and heating are effective closures listed in the model equations.
- `E8_arbitrary_waveforms`（排除）：Arbitrary non-periodic/irregular/AC/RF waveforms and non-ion-dominated target current decomposition。Solver assumes a periodic sampled V(t)/I(t) waveform and DC-style target current closure I=e A_t(1+gamma)Gamma_t at each sample.

## 6. 图表与状态文件

- [基线周期波形、Te、ne、金属份额与稀薄化](phase3/figures/phase3_waveform_timeseries.png)
- [周期收敛与脉冲能量拆分](phase3/figures/phase3_convergence_energy.png)
- [低/基准/高功率趋势](phase3/figures/phase3_trends.png)
- 时间分辨双区导出状态：[ar_al_hipims_irm_periodic.json](phase3/states/ar_al_hipims_irm_periodic.json)
- 机器可读摘要：`phase3_validation_summary.json`；完整表：`phase3/tables/`。

## 7. 已知局限 / 未闭合项

- 全部速率/靶/波形为合成基准；无真实 HiPIMS 实验波形、无真实装置验证；文献范围仅作量级/趋势核对。
- 双区 0D 混合模型，无空间分辨/鞘层分辨/PIC/磁场几何；IR/bulk 输运、壁面/靶损失面积、二次电子热化效率、气体稀薄化、自溅射产额比均为有效闭合。
- 余辉 Te 低于 W1 合成速率适用域标记 1 eV 的部分属于数值外推，虽已在有限域表中标注，但不应作为真实低 Te 化学预测。
- 未包含金属弹性/激发、电荷交换、长寿命态、自溅射离子能量沉积、第一性原理气体加热/膨胀与反应溅射（Phase 4）；金属 CR/光谱另立任务。
- `PlasmaState v0.1` 不存逐时间/逐区 EEDF，因此时间分辨双区导出 `eedf=None`（ADR-0005）；Phase 4 尚未启动，需用户明确确认。

