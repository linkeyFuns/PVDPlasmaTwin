# Phase 2 验证报告：Ar–Al/Cu DCMS 与模式 B

生成时间：2026-12-30T17:29:33Z  
命令：`python scripts/run_phase2_validation.py`  
闸门状态：**PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE**（仅限合成基准范围）

> **范围声明**：本报告全部验证使用仓库内置的合成 Ar 与 Al/Cu 速率数据、合成 Al/Cu 靶产额/二次电子产额闭合参数；未使用真实 Al/Cu 碰撞/材料数据，未进行真实装置定量验证。金属 CR/光谱不在范围内。所有 UQ 标准差为示例性合成不确定度，不是实验误差。

## 1. 实现摘要

- 五态 Ar–金属 0D DCMS 全局模型：`[n_Ar, n_Ar+, n_M, n_M+, w_e]`，代数准中性 `n_e = n_Ar+ + n_M+`，双离子种类 Bohm 壁面损失，靶离子通量/溅射源，金属电离能量损失与金属损失闭合。
- 模式 B 电学映射：`E_i = V_plasma - V_target`（以地为参考，靶偏压 `V_target<0`，即 `|V_target|+V_plasma`），`gamma_see(E_i)`，`Gamma_t = I / [e A_t (1 + gamma)]`，`P_abs = eta_abs abs(V) I`；导出与一致性检查使用 `P_abs` 与靶电流恒等式。
- 合成数据资产：`ar_metal_synthetic_rate_benchmark_v0.1`（Al/Cu 电离）与 `ar_metal_synthetic_targets_v0.1`（Al/Cu 溅射产额、二次电子产额闭合参数），全部显式标记 `synthetic`。
- 推理层：有界非线性最小二乘、SVD 秩/条件数/相关性、轮廓似然、局部敏感性与一阶 UQ；电学单源不可辨识反例。
- 导出/CLI：`metal_steady_to_plasma_state`、`metal_transient_to_plasma_state`；`metal-steady`、`metal-transient`、`metal-scan`。

## 2. G2 验收检查

| 检查 ID | 内容 | 结果 | 关键数值 | 阈值/证据 |
|---|---|---|---|---|
| P2-DATA-01 | Synthetic metal rate/target assets load, hashes/validity are synthetic and marked; yields/SEE closure identities hold | **PASS** | `{"all_origin_synthetic": true, "targets": ["Al", "Cu"], "processes": ["al_ionization", "cu_ionization"]}` | all synthetic + identities exact；tables/metal_data_integrity.json; tables/metal_rate_coefficients.csv; tables/target_closure_samples.csv |
| P2-MODEB-01 | Mode B DC mapping satisfies P_abs=eta*abs(V)*I and I=e A_t (1+gamma) Gamma_t with target closure identities | **PASS** | `{"max_power_rel_error": 0.0, "max_target_current_rel_error": 0.0}` | < 1e-12 relative；tables/mode_b_operating_points.csv |
| P2-CLOSURE-01 | Ar-Al/Cu steady states close particle, metal, Ar nuclei and electron energy balances and export Mode B PlasmaState | **PASS** | `{"Al": {"Te_eV": 2.4850217177966827, "ne_m3": 9.739398700526998e+17, "metal_ion_fraction": 0.08526778014036139, "max_scaled_closure": 1.6535295446976985e-16}, "Cu": {"Te_eV": 2.40848344687023, "ne_m3": 1.9537953565895296e+18, "metal_ion_...` | mass/energy scaled residuals < 1e-12; solver residual < 1e-8; stable; within validity; Mode B identities < 1e-12；tables/steady_reference_metal.csv; states/ar_al_steady_mode_b.json; states/ar_cu_steady_mode_b.json; tables/metal_export_summary.json |
| P2-STABILITY-01 | 5-state Ar-metal Jacobian is step-size consistent and steady reference states are linearly stable | **PASS** | `{"max_jacobian_rel_difference": 4.115972465756263e-09, "max_real_eigenvalue_per_s": -50.02642113524082}` | Jacobian step diff < 1e-5; max Re(eigenvalue) < 0；tables/jacobian_check_metal.csv |
| P2-CLOSURE-02 | Ar-Al transient (0.1 s BDF) closes electron/Ar/metal particle and energy balances and relaxes to the steady state | **PASS** | `{"max_closure_relative": 1.0269109111817109e-09, "max_final_steady_deviation": 4.782968552625504e-07}` | closure < 1e-8; final deviation from steady < 1e-5；tables/transient_closure_metal.json; tables/transient_relaxation_timeseries.csv; states/ar_al_transient_relaxation.json |
| P2-SCAN-01 | Mode B voltage scans (300-500 V, fixed 2 A) stay stable/within validity and preserve electrical identities | **PASS** | `{"Al_points": 5, "Cu_points": 5, "Al_Te_range_eV": [2.4617782925676455, 2.4990481988712245], "Cu_Te_range_eV": [2.39661476341289, 2.4315581946565747]}` | all rows success/stable/residual<1e-8/within Te validity [1,5] eV; identity rel errors <1e-12；tables/voltage_scan_al.csv; tables/voltage_scan_cu.csv; figures/phase2_voltage_scan.png |
| P2-UQ-01 | Local Mode B sensitivity/UQ table is finite; P_abs has unit elasticity to eta_abs; illustrative sigmas propagate | **PASS** | `{"dlnPabs_dlnEta": 1.0000000000001348, "max_combined_relative_sigma": 0.19229646120778937, "ne_relative_sigma": 0.14627654773650345, "Te_relative_sigma": 0.015892161273913515}` | finite, non-negative; unit elasticity to eta_abs; illustrative uncertainty only；tables/uq_sensitivity_al.csv; tables/uq_summary_al.csv; figures/phase2_uq_sensitivity.png |
| P2-IDENT-01 | Single electrical operating point is structurally non-identifiable for eta_abs vs wall-loss scale; Te observation restores rank 2 | **PASS** | `{"electrical_only": {"rank": 1, "n_parameters": 2, "correlation": -1.0, "profile_max_delta_cost": 7.888609052210118e-27, "interval": [0.3, 1.0], "bounded": [false, false], "degenerate_pair_cost_max": 5.546678239835239e-28, "Te_span_eV_be...` | electrical-only rank 1, flat profile, unbounded interval, distinct states; electrical+Te rank 2 with finite lower bound；tables/identifiability_summary.json; tables/identifiability_degenerate_pairs.csv; tables/identifiability_profile_electrical.csv; figures/phase2_identifiability_profiles.png |

## 3. 关键数值

- **Al 稳态（模式 B，V=-350 V, I=2 A, eta=0.7）**：Te=2.4850 eV，ne=9.7394e+17 m⁻³，金属离子份额=0.0853，P_abs=490.0 W，求解相对残差=2.00e-15。
- **Cu 稳态（模式 B，V=-400 V, I=3 A, eta=0.7）**：Te=2.4085 eV，ne=1.9538e+18 m⁻³，金属离子份额=0.2194，P_abs=840.0 W，求解相对残差=1.47e-14。
- **瞬态闭合（Al，0.1 s，BDF，初始扰动）**：最大相对闭合误差=1.03e-09，末态相对稳态最大偏差=4.78e-07。
- **Mode B 电压扫描**：Al/Cu 各 5 点（300–500 V，2 A）全部成功、稳定、Te 在合成适用域内，电学恒等式相对误差 <1e-12。
- **局部 UQ（示例性合成 sigma）**：ne 相对不确定度=0.146，Te 相对不确定度=0.016；P_abs 对 eta_abs 弹性为 1。
- **电学单源不可辨识反例**：单工况电学拟合秩=1（2 参数），参数相关系数=-1.000000，轮廓似然最大 Δcost=7.89e-27（完全平坦，区间无界）。两对简并参数 (eta_abs, wall_loss_scale) 分别为 0.400/0.477 与 0.900/1.365，均以 ~0 残差复现电学观测，但 Te 差异 0.350 eV、金属离子份额差异 0.088；对应 ne 分别为 1.008e+18 与 9.556e+17 m⁻³。
- **加入 Te 观测后**：拟合秩=2，条件数=35.32，轮廓似然下界有限（1σ 区间下界 0.475，上端在参数上界内仍未闭合，说明电学+单一 Te 观测虽恢复满秩但条件数较大、对 eta_abs 的约束仍偏弱）。

## 4. 有限域与排除项

已登记 **6** 个验证域：
- `D1_mode_b_dc_steady_al`：Synthetic Al Mode B DC steady state。条件：V=-350 V, I=2 A, eta=0.7, p=0.5 Pa, Tg=300 K, V=10 L, A_wall=500 cm2, A_t=50 cm2, h=0.5, metal loss=200 s^-1。证据：tables/steady_reference_metal.csv; states/ar_al_steady_mode_b.json。
- `D2_mode_b_dc_steady_cu`：Synthetic Cu Mode B DC steady state。条件：V=-400 V, I=3 A, eta=0.7, same geometry/gas as D1。证据：tables/steady_reference_metal.csv; states/ar_cu_steady_mode_b.json。
- `D3_mode_b_voltage_scan`：Synthetic Al/Cu Mode B voltage scans at fixed 2 A。条件：|V|=300-500 V (5 points each), I=2 A, eta=0.7, same geometry/gas as D1。证据：tables/voltage_scan_al.csv; tables/voltage_scan_cu.csv; figures/phase2_voltage_scan.png。
- `D4_transient_relaxation_al`：Synthetic Al transient relaxation to steady state。条件：0.1 s, 21 outputs, BDF rtol=1e-7, cumulative closure diagnostics enabled, initial perturbation +-2-3%。证据：tables/transient_closure_metal.json; tables/transient_relaxation_timeseries.csv; figures/phase2_transient_closure.png。
- `D5_mode_b_electrical_consistency`：DC mean electrical mapping to plasma boundary。条件：P_abs=eta*abs(V)*I; I=e A_t (1+gamma_see) Gamma_t; E_i=V_plasma-V_target (V_target<0)。证据：tables/mode_b_operating_points.csv; tables/steady_reference_metal.csv; states/*_mode_b.json。
- `D6_uq_identifiability_synthetic_al`：Local UQ and electrical-only identifiability study。条件：Synthetic noise-free single DC operating point (V=-350 V, I=2 A), illustrative relative sigmas 10-20%。证据：tables/uq_summary_al.csv; tables/identifiability_summary.json; figures/phase2_identifiability_profiles.png。

明确排除 **7** 项：
- `E1_real_metal_data`：Real Al/Cu collision cross sections and target sputter/SEE yields。Bundled metal rate/target files are explicitly synthetic; real data require local ingest/custom MetalTarget with provenance.
- `E2_real_device_validation`：Real-device quantitative validation。No real magnetron measurements, no device connection or control.
- `E3_waveform_hipims_see_heating`：Pulsed/HiPIMS V(t)/I(t), separate SEE sheath heating, gas rarefaction。Phase 2 uses DC average V/I and effective absorbed-power coupling only.
- `E4_ar_star_pool_combined`：Combining the Phase 1 effective lumped Ar* pool with the Ar-metal model。Phase 1 Ar* pool remains a separate pure-Ar option; Phase 2 Ar-metal model is reduced Ar/Ar+/M/M+/e.
- `E5_metal_elastic_excitation_charge_exchange`：Metal elastic/excitation losses and ion charge-exchange chemistry。Metal ionization energy loss is included; omitted channels are explicit model boundaries.
- `E6_metal_cr_spectra`：Al/Cu metal CR models and optical emission spectra。No metal CR/spectra or ArSpecTwin coupling in this repository.
- `E7_target_current_decomposition`：Detailed target sheath, electron current fraction, magnetron geometry。Target ion flux is imposed from I/(e A_t (1+gamma)); Bohm target current is a diagnostic, not an enforced equality.

## 5. 图表与状态文件

- [电压扫描图](phase2/figures/phase2_voltage_scan.png)
- [瞬态闭合与弛豫图](phase2/figures/phase2_transient_closure.png)
- [局部敏感性热图](phase2/figures/phase2_uq_sensitivity.png)
- [电学单源不可辨识轮廓似然图](phase2/figures/phase2_identifiability_profiles.png)
- 导出状态：[Al 稳态模式 B](phase2/states/ar_al_steady_mode_b.json)、[Cu 稳态模式 B](phase2/states/ar_cu_steady_mode_b.json)、[Al 瞬态弛豫](phase2/states/ar_al_transient_relaxation.json)
- 机器可读摘要：`phase2_validation_summary.json`；完整表：`phase2/tables/`。

## 6. 已知局限 / 未闭合项

- 合成金属速率与靶产额/SEE 参数仅用于数值与流程验证，不能表述为 Al/Cu 真实材料数据或真实装置验证。
- 靶电流采用离子主导的 DC 有效闭合 `I = e A_t (1+gamma) Gamma_t`；未解析波形、电子电流份额、靶鞘层与磁控管几何；`I_bohm` 仅作为诊断量，不强制等于测量电流。
- 金属弹性/激发损失、电荷交换化学、金属表面返回与自溅射未包含；Ar* 有效池未与金属模型组合。
- 溅射产额/二次电子产额为分段线性/幂律有效闭合，超出参考能量为线性外推，需真实数据替换与标定。
- 金属 CR 与光学发射光谱另立任务；无 ArSpecTwin 依赖或调用。
- 真实 Ar/Al/Cu 许可数据核对与真实装置验证仍需后续独立任务；Phase 3（波形/HiPIMS IRM）需另行确认启动。

