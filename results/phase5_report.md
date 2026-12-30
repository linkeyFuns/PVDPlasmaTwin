# Phase 5 验证报告：模式 C 多观测同化、UQ、代理模型与工艺窗口优化

生成时间：2026-12-30T05:53:04Z  
命令：`python scripts/run_phase5_validation.py`  
状态：**PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE**（仅限合成基准范围）

> **范围声明**：本报告验证模式 C 多观测同化（合成电学电流代理 + Ar OES 代理 + 金属吸收/密度观测）、UQ/可辨识性、受限参数域 Chebyshev 响应代理（仅搜索加速，最终物理模型精修/校验）、留出工况验证、Mode C PlasmaState 导出与仿真层工艺窗口优化。全部观测、仪器标定（含 OES 任意单位标定）、噪声与参数为合成基准；未使用真实实验数据，未连接真实设备，未做闭环控制；未训练“工艺→Te/ne”端到端黑箱。

## 1. 实现摘要

- 观测模型 `ModeCObservationModel`：在参考 DC 工况（V=-350 V, I=2 A, 靶 50 cm², p=0.5 Pa）下，观测通道为 `electrical_current_A`（靶 Bohm 电流诊断）、`oes_ar_au`（Ar I 激发发射代理 `K_OES n_e n_g k_exc,Ar(Te)`，`K_OES=1e-22` 为合成任意标定）、`metal_absorption_density_m3`（金属中性密度，吸收/其他诊断代理）；相对噪声 2%/3%/4%。未知闭合并联参数 `[η_abs, 壁面损失面积尺度, 溅射产额尺度]`，合成真值 `[0.70, 1.00, 1.00]`，域 `[0.55,0.85]×[0.70,1.40]×[0.80,1.20]`。
- 渐进融合可辨识性：电学单观测量秩 1/3（不可辨识）；+Ar OES 秩 2/3（仍不可辨识）；+金属吸收观测秩 3/3、条件数 ~5.2，协方差/标准误有限。
- 代理模型 `ChebyshevResponseSurrogate`：3D 张量 Chebyshev 响应面（3^3=27 物理节点，log 输出插值），仅用于搜索/轮廓加速；最终参数、协方差和导出状态由物理模型精修/计算；域外抛出 `SurrogateDomainError` 或回退物理。
- 模式 C 同化：3 次独立重复×3 通道训练观测（9 残差，seed 20261230）→ 代理 NLS 搜索 + 物理残差 Gauss–Newton 精修（代理 Jacobian）→ 物理有限差分协方差；6 个留出 DC 工况（18 残差，独立噪声 seed）验证；物理基线 NLS（同初值/训练数据）用于精度/加速比对。
- UQ/可辨识性：物理协方差、log 参数相关、剖面对比（电学单源平坦无界 vs 全融合有界且覆盖真值）、线性传播 vs 代理 Monte Carlo 输出不确定度；弱/不可辨识时标准误 NaN、条件数 inf，不输出伪唯一解。
- Mode C 导出：`metal_steady_to_plasma_state(..., mode="C", uncertainty=..., provenance_extra=...)`，传播 ne/Te/Al/Al+ 的 1σ 不确定度，provenance 记录观测、参数/协方差、剖面区间、留出验证与代理元数据；`PlasmaState v0.1` schema 不变。
- 仿真层工艺优化：在合成 N₂/AlN Berg 稳态窗口扫描 Q∈[0.50,1.20] sccm，最大化化合物沉积通量并约束稳定态与 `θ_t≤0.5`；无真实设备/闭环控制。

## 2. 验收检查

| 检查 ID | 内容 | 结果 | 阈值/证据 |
|---|---|---|---|
| P5-OBS-01 | Synthetic Mode C observation model: electrical current + Ar OES proxy + metal absorption density, deterministic replicates, disjoint held-out conditions | **PASS** | 3 channels; 3 replicates x3 =9 training rows; 6 heldout conditions x3 =18 rows; disjoint; deterministic; positive values/sigmas；tables/training_observations.csv; tables/heldout_observations.csv；value=`{"channels": ["electrical_current_A", "oes_ar_au", "metal_absorption_density_m3"], "relative_sigma": {"electrical_current_A": 0.02, "oes_ar_au": 0.03, "metal_absorption_density_m3": 0.04}, "training_rows": 9, "training_replicates": 3, "h...` |
| P5-FUSION-01 | Single-point fusion progression: electrical-only rank 1/3, +Ar OES rank 2/3, +metal absorption rank 3/3 with finite condition number and covariance | **PASS** | ranks 1,2,3; electrical/+OES non-identifiable condition inf; full rank 3 finite condition <10; finite covariance/std only full；tables/fusion_identifiability.csv; tables/fusion_identifiability_details.json; figures/phase5_fusion_identifiability.png；value=`{"electrical_only": {"rank": 1, "identifiable": false, "condition_number": null, "singular_values": [69.78599451248404]}, "electrical_plus_oes": {"rank": 2, "identifiable": false, "condition_number": null, "singular_values": [76.22077397...` |
| P5-ASSIM-01 | Mode C multi-observation assimilation recovers synthetic truth and matches physics-only baseline fit | **PASS** | rank 3 identifiable; reduced chi2 in [0.3,1.8]; truth rel err <5%; |z|<3; baseline params agree <1e-4 and chi2 <1e-4；tables/fit_parameters.csv; tables/assimilation_summary.json; tables/baseline_physics_fit.json；value=`{"rank": 3, "identifiable": true, "condition_number": 6.410396532127618, "reduced_chi2": 0.5588790728432064, "chi2": 3.353274437059238, "dof": 6, "estimates": {"eta_abs": 0.6938742057166865, "wall_loss_area_scale": 0.9910630219708497, "s...` |
| P5-VALID-01 | Assimilated parameters predict held-out DC operating conditions at noise-limited standardized residuals | **PASS** | n=18; overall RMSE/sigma in [0.5,1.5]; per-condition max <2; heldout conditions disjoint from fit；tables/heldout_validation_predictions.csv; tables/heldout_validation_metrics.csv; tables/heldout_validation_overall.json；value=`{"n_heldout_residuals": 18, "rmse_over_sigma": 1.1373760029151556, "mae_over_sigma": 0.9839079598322802, "max_abs_standardized_residual": 2.0056404841722366, "per_condition_rmse_max": 1.3887466620136988, "heldout_conditions": ["ho_v300_i...` |
| P5-UQ-01 | Parameter/output UQ: covariance intervals contain truth, Monte Carlo agrees with linear propagation, full-fusion profile bounded while electrical-only profile is flat/unbounded | **PASS** | truth inside 95% linear intervals; MC/linear ratio in [0.75,1.25]; truth in 2σ linear and MC 90%; full profile bounded containing truth; electrical-only flat delta<1e-6 and unbounded；tables/uq_parameters.csv; tables/uq_outputs.csv; tables/profile_summary.json; tables/profile_*.csv; figures/phase5_profile_likelihood.png；value=`{"parameter_table": [{"parameter": "eta_abs", "truth": 0.7, "estimate": 0.6938742057166865, "std_error": 0.024432998159902748, "relative_std_error": 0.035212431819203416, "lower_95_linear": 0.6459864092889437, "upper_95_linear": 0.741762...` |
| P5-SURROGATE-01 | Bounded-domain Chebyshev surrogate meets error/speed evidence and is used only to accelerate physics-refined inference | **PASS** | max surrogate rel error <1%; mean <0.5%; forward speedup >100x; fit-only speedup >2x; final parameters physics-refined matching baseline <1e-4；tables/surrogate_error_summary.csv; tables/surrogate_test_points.csv; tables/surrogate_speed.json; figures/phase5_surrogate_uq.png；value=`{"max_relative_error": 0.004232048202066798, "max_mean_relative_error": 0.0018844206913921472, "error_by_output": [{"output": "electrical_current_A", "max_relative_error": 0.003978304233331935, "mean_relative_error": 0.001764726686135655...` |
| P5-EXPORT-01 | Mode C PlasmaState v0.1 export validates/roundtrips with parameter-propagated uncertainties and full assimilation provenance | **PASS** | mode C; uncertainty 4 positive keys; provenance assimilation rank3/heldout; applicability synthetic Mode C; schema 0.1.0; roundtrip exact；tables/export_summary_phase5.json; states/ar_al_assimilated_mode_c.json；value=`{"mode": "C", "n_times": 1, "species": ["Ar", "Ar+", "Al", "Al+"], "uncertainty": {"electron_density_m3": 2.141697292499572e+16, "electron_temperature_eV": 0.018909046315380106, "species/Al": 1.5728847400629022e+16, "species/Al+": 481574...` |
| P5-OPT-01 | Simulation-layer N2 process-window optimization increases compound deposition flux under target-coverage constraint (no real device/closed loop) | **PASS** | stable feasible optimum; theta_target <=0.5; improvement >20%; flow differs from baseline; scope states simulation-only/no closed-loop；tables/process_optimization_scan.csv; tables/process_optimization_summary.json；value=`{"best": {"flow_sccm": 0.94625, "theta_target": 0.46407241292419593, "compound_deposition_flux_m2_s": 4.634419482357234e+17, "film_compound_fraction_proxy": 0.08776914861759468, "branch": "low_p", "mode": "transition", "feasible": true},...` |
| P5-FINITE-01 | Phase 5 finite-domain registry covers fusion/assimilation/UQ/surrogate/optimization domains and explicit exclusions (real data, black-box surrogate, global optimization, pulsed/N2 chemistry, spectra) | **PASS** | >=5 domains and >=7 exclusions with evidence/notes；tables/phase5_finite_domain_registry.csv；value=`{"domains": 6, "exclusions": 8}` |

## 3. 关键数值

- **渐进融合秩/条件数**：electrical-only rank 1/3（cond=inf）、+OES rank 2/3（cond=inf）、+metal absorption rank 3/3（cond=5.189）；全融合参数相对标准误 eta_abs=3.52%, wall_loss_area_scale=5.27%, sputter_yield_ref_scale=4.31%。
- **真值恢复（噪声合成训练）**：估计值 eta_abs=0.69387, wall_loss_area_scale=0.99106, sputter_yield_ref_scale=0.99766；相对真值最大误差 `0.894%`；最大 |z| `0.251`；reduced χ² `0.559`（dof 6）；代理辅助/物理基线参数最大相对差 `2.78e-08`、χ² 相对差 `1.15e-12`。
- **留出工况验证**：6 个未见 DC 工况×3 通道=18 残差；总体 RMSE/σ=`1.137`，MAE/σ=`0.984`，最大 |标准化残差| `2.01`；分工况 RMSE/σ 最大 `1.389`。
- **UQ**：全融合参数 95% 线性区间均覆盖真值；完整融合 η_abs 95% 剖面区间 `[0.6571, 0.7214]`（有界，含真值 0.70）；电学单源剖面完全平坦（max Δχ² `1.11e-16`）且区间无界；输出线性 vs 代理 MC 相对 1σ 比值范围 `[0.965, 1.031]`，真值均落在 2σ 线性区间与 MC 90% 区间内。
- **代理误差/加速**：独立内点测试最大相对误差 `0.42%`（各输出见 `surrogate_error_summary.csv`）；单次前向加速 `1379×`（物理 `148.1 ms` vs 代理 `107.4 µs`）；仅拟合耗时 `1.70 s` vs 物理基线 `7.03 s`（`4.14×`）；含 27 点训练 `5.98 s`（`1.18×`，重复反演摊销拐点约 `0.8` 次拟合）。
- **Mode C 状态导出**：`mode=C`、schema `0.1.0`、`power_input=mode_C_assimilated_absorbed_power`；不确定度键 `['electron_density_m3', 'electron_temperature_eV', 'species/Al', 'species/Al+']`；状态 Te=`2.4820 eV`、ne=`9.7249e+17 m⁻³`；保存/回读一致。
- **仿真层工艺窗口优化**：Q 扫描 [0.50,1.20] sccm，约束 `θ_t≤0.5`、稳定态、最大化化合物沉积通量；最优 Q=`0.9463` sccm（`θ_t=0.464`、mode=transition、branch=low_p），化合物沉积通量 `4.634e+17` m⁻² s⁻¹，相对基线 Q=0.80 sccm 提升 `54.87%`。

## 4. 有限域与排除项

已登记 **6** 个验证域与 **8** 项排除；完整表：`phase5/tables/phase5_finite_domain_registry.csv`。
- `D1_mode_c_multi_observation_fusion`（域）：Synthetic Ar-Al DCMS Mode C fusion of electrical current diagnostic + Ar OES proxy + metal absorption density。Observations are synthetic instrument proxies (OES calibration 1e-22 arbitrary units; no real OES calibration). Progressive rank 1->2->3 and condition ~5.2.
- `D2_mode_c_assimilation_and_uq`（域）：Synthetic truth recovery, covariance/profile/Monte Carlo UQ and held-out operating-condition validation。Synthetic noise only; parameter truth recovered within ~1%, held-out RMSE/sigma ~1.14; linear and MC output UQ agree ~3%; no real experiment.
- `D3_bounded_domain_chebyshev_surrogate`（域）：Bounded-domain 3D Chebyshev response surface for inference acceleration。Max relative error 0.42%; forward eval speedup ~1379x; used only for search/profile acceleration; final parameters/covariance/state are physics-refined; outside domain raises/falls back to physics.
- `D4_mode_c_plasma_state_export`（域）：Mode C assimilated PlasmaState v0.1 with propagated uncertainty and provenance。Schema v0.1 unchanged; mode_C_assimilated_absorbed_power; no new fields; synthetic observations.
- `D5_simulation_process_optimization`（域）：Simulation-layer N2 flow optimization on synthetic Berg steady states。Optimum Q~0.946 sccm, theta_t~0.464, compound flux improvement ~55%; simulation-only no real device/closed-loop control.
- `D6_unidentifiability_reporting`（域）：Weak/unidentifiable observation-subset reporting。Rank-deficient cases report NaN standard errors/infinite condition number; electrical-only profile flat/unbounded; no pseudo-unique solution issued.
- `E1_real_experiment_or_device`（排除）：Real OES calibration, real electrical/absorption measurements, real device validation and closed-loop control。No real instrument calibration, no experimental data, no device connection or control; OES calibration constant is an arbitrary synthetic scale.
- `E2_end_to_end_black_box_surrogate`（排除）：End-to-end black-box process->Te/ne machine-learning surrogate。Surrogate is a bounded-domain physics-generated Chebyshev response surface for search/profile acceleration only; final results are physics-refined and verified; outside-domain raises or falls back to physics.
- `E3_real_material_and_plasma_data`（排除）：Real Ar/Al collision data, real target closures and real-mode-C observations。No real atomic or material data; all inference/validation is synthetic-benchmark scope.
- `E4_global_multiobjective_optimization`（排除）：Global/multi-objective optimization, design of experiments and production control。No real-time optimization, hardware actuation or closed-loop control; multi-objective/robust optimization remains future work.
- `E5_pulsed_surface_and_n2_chemistry`（排除）：Pulse-resolved surface coupling, detailed N/N2 plasma chemistry, N2 CR/spectra, time-resolved OES。Phase 5 assimilation uses steady Ar-Al DCMS Mode B at a DC operating point; no time-resolved HiPIMS/reactive coupling.
- `E6_metal_cr_spectra_arspec`（排除）：Metal CR models, optical spectra and ArSpecTwin coupling。No ArSpecTwin imports/calls; no metal CR/spectra.
- `E7_out_of_domain_extrapolation`（排除）：Extrapolation outside the surrogate box or outside plasma rate validity。No extrapolation claim for closure parameters or process conditions outside declared bounds; non-Maxwellian EEDF not considered.
- `E8_plasma_state_schema_extension`（排除）：New PlasmaState fields for observation/UQ/surrogate metadata。Schema remains 0.1.0; new metadata stored in existing provenance/applicability/uncertainty; any future field requires schema bump + ADR + migration.

## 5. 图表与状态文件

- [渐进融合灵敏度与奇异值](phase5/figures/phase5_fusion_identifiability.png)
- [剖面似然：电学单源平坦 vs 全融合有界](phase5/figures/phase5_profile_likelihood.png)
- [代理误差/加速、UQ 一致性与留出验证](phase5/figures/phase5_surrogate_uq.png)
- Mode C 同化状态：[ar_al_assimilated_mode_c.json](phase5/states/ar_al_assimilated_mode_c.json)
- 机器可读摘要：`phase5_validation_summary.json`；完整表：`phase5/tables/`。

## 6. 已知局限 / 未闭合项

- 全部观测、噪声、OES 任意单位标定与噪声 seed 为合成基准；无真实 OES 标定/实验数据/真实装置验证/闭环控制；不宣称真实测量不确定度。
- 模式 C 同化仅在稳态单 DC 工况训练 + 留出 DC 工况验证；未做时间分辨/脉冲或反应溅射模式 C 同化。
- 代理为受限参数域 Chebyshev 响应面，仅用于搜索/轮廓加速，最终参数/协方差/状态均由物理模型精修/校验；不是端到端黑箱工艺→Te/ne 模型；域外抛错或回退物理。
- 工艺窗口优化仅为一维仿真层 Berg 稳态扫描；无多目标/鲁棒优化、无硬件执行与闭环控制。
- 未引入新 PlasmaState 字段（v0.1 schema 0.1.0）；观测/UQ/代理信息存入 provenance/applicability/uncertainty；未来如需新字段须升版 + ADR。
- 未包含金属 CR/光谱、详细 N₂ 等离子体化学、脉冲分辨表面耦合或 ArSpecTwin 耦合；真实数据采集/标定留待后续。

