# Phase 4 验证报告：Berg 反应溅射表面迁移与 PlasmaState 双向耦合

生成时间：2026-12-30T17:29:48Z  
命令：`python scripts/run_phase4_validation.py`  
闸门状态：**PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE**（仅限合成基准范围）

> **范围声明**：本报告验证 Berg 模块迁移、Ar–N₂–Al (AlN, z=1) 合成表面参数迟滞/工艺窗口、双向耦合与 N₂ 降阶化学边界；未使用真实 Al–N₂/AlN 表面数据，未进行真实反应溅射装置验证。旧版 O₂ 案例仅用于迁移回归。PlasmaState v0.1 schema 不变，反应气体分压与表面覆盖率记录在耦合结果/provenance 中。金属 CR/光谱不在范围内。

## 1. 实现摘要

- 迁移 legacy PVDStateLab Berg 核心至 `src/pvdplasmatwin/surface/`：`parameters.py`（单位换算、O₂ 回归案例、N₂/AlN 合成默认案例）、`berg.py`（ODE、解析 Jacobian、派生通量、6 态守恒预算、模式分类、表面反馈描述符）、`solver.py`（稳态分支/折叠/根、解析稳定性、动态积分、双向扫描与跃迁分析）、`protocols.py`、`inference.py`（合成观测、有界 NLS 反演、轮廓似然、留出验证、OES-only 不可辨识基准）。
- N₂ 降阶化学：反应气体为双原子 N₂（标准摩尔质量 0.0280134 kg/mol），化合物 AlN 取 `z=1`，每个化合物位点结合 `z/2=0.5` 个 N₂ 分子（1 个 N 原子）；仅解析分压 `p_RG` 与靶/收集面覆盖率 `θ_t, θ_s`；不解析 N/N₂⁺/N⁺、振动/电子激发态、N₂ CR/光谱与空间分布（有限域 E3/E4/E6）。
- 双向耦合 `surface/coupling.py`：从 `PlasmaState` 提取靶离子通量（由 state 电流/电压与 provenance 靶闭合重建）、离子轰击能量（`V_p-V_target`（靶偏压 `V_target<0`））和气体稀薄化因子（两区 IR/bulk 的 Ar 密度比，单区为 1）；通量加权时间平均得到有效边界；表面反馈为总金属溅射产额因子 `(1-θ_t)+(Y_c/Y_m)θ_t` 与 SEE 产额因子 `(1-θ_t)+r_see θ_t`，分别缩放靶金属产额与 SEE 闭合；表面气体通量乘以稀薄化因子。稳态迭代直至反馈与等离子体变化收敛；耦合结果记录迭代历史、守恒与完整 provenance；`PlasmaState v0.1` schema 不变（ADR-0006）。
- CLI：新增 `berg-branch`（分支/折叠/根）与 `berg-coupled`（Ar–N₂–Al 双向耦合，输出耦合状态与迭代表）。

## 2. G4 验收检查

| 检查 ID | 内容 | 结果 | 阈值/证据 |
|---|---|---|---|
| P4-LEGACY-01 | Migrated Berg surface core reproduces legacy PVDStateLab folds, roots, dynamics, conservation and 200 s scan reference | **PASS** | fold rel err <1e-9; root theta <1e-8; dynamic <1e-6; closure <1e-10; scan diff <1e-6 sccm；tables/legacy_regression_reference.json; tables/legacy_regression_check.json；value=`{"max_fold_rel_error": 0.0, "root_theta_max_rel_error": 0.0, "root_stability_match": true, "dynamic_max_error": 0.0, "dynamic_max_closure_relative": 2.1692379820602435e-14, "scan_max_abs_diff_sccm": 0.0}` |
| P4-BERG-01 | Synthetic Ar-N2-Al (AlN) Berg branch shows hysteresis, 3 steady roots at Q=0.80 sccm, stable/unstable structure and pumping-speed narrowing | **PASS** | hysteresis width >0; 3 roots [stable, unstable, stable]; gas balance <1e-12; stability agreement >98%; higher pumping narrows window；tables/n2_hysteresis_metrics.json; tables/n2_process_window.csv; tables/n2_parameter_influence.csv; figures/phase4_n2_hysteresis.png；value=`{"q_lower_fold_sccm": 0.6634128841844382, "q_upper_fold_sccm": 0.9498560980056039, "hysteresis_width_sccm": 0.28644321382116567, "stability_agreement": 1.0, "roots_at_0.80_sccm": [{"p_Pa": 0.001238868823246277, "theta_target": 0.29964911...` |
| P4-N2-01 | Reduced N2/AlN chemistry accounting (0.5 N2 per compound site, 1 N per AlN) closes molecular and target N-atom balances; boundaries explicit | **PASS** | z=1, 0.5 N2/site; molecule and target N balances and release identity <1e-12; case origin synthetic; boundaries listed；tables/n2_chemistry_boundary.json；value=`{"stoichiometry_z": 1.0, "molecules_per_compound_site": 0.5, "molecule_balance_relative_error": 1.9621362546261905e-16, "target_n_balance_relative_error": 0.0, "compound_release_identity_relative_error": 0.0}` |
| P4-COUPLING-01 | Two-way PlasmaState <-> Berg coupling converges with nontrivial surface feedback and complete coupled-state provenance | **PASS** | converged; residual <=1e-5; iterations 2-25; metal factor differs >0.05; SEE factor <1; coverage in (0.05,0.8); PlasmaState provenance/applicability coupled；tables/coupling_iterations.csv; tables/coupling_summary.json; figures/phase4_coupling_convergence.png; states/ar_al_coupled_berg_n2.json；value=`{"n_iterations": 4, "residual": 5.432747955946837e-07, "tolerance": 1e-05, "theta_target": 0.26983574780474184, "theta_collector": 0.4416144954978825, "metal_yield_factor": 0.7601460019513406, "see_yield_factor": 0.9190492756585774, "rea...` |
| P4-CONSERVATION-01 | Coupled steady state closes plasma electron/Ar/metal/energy balances, Berg reactive-gas/target/collector balances and surface-feedback identities | **PASS** | plasma scaled closures and Berg balances <1e-12; steady residual <1e-8; identities <1e-12; coupling residual <=1e-5；tables/conservation_check_phase4.json；value=`{"max_plasma_scaled_closure": 8.425323736291188e-17, "plasma_relative_residual": 2.2969413451418857e-14, "max_berg_balance_relative": 3.210073049549976e-16, "feedback_identity_rel_error": 0.0, "yield_identity_rel_error": 0.0, "mode_b_pow...` |
| P4-BOUNDARY-01 | PlasmaState boundary extraction provides ion flux, ion energy and IR/bulk gas rarefaction; surface response closes balances | **PASS** | ion flux from target closure; energy from voltage; two-zone rarefaction factor IR/bulk in (0.3,0.95); Phase2 rarefaction=1; response balances <1e-12；tables/boundary_inputs_comparison.csv; tables/phase3_boundary_inputs_timeseries.csv; tables/phase3_surface_response.json; figures/phase4_boundary_inputs.png；value=`{"coupled_single_zone": {"label": "coupled_phase2_single_zone", "state_id": "phase4-synthetic-al-coupled-berg-n2", "zone_id": "chamber", "n_times": 1, "aggregation": "flux_weighted_mean", "effective_ion_flux_m2_s": 2.2548348399410958e+20...` |
| P4-INVERSION-01 | Legacy Berg inversion regression recovers parameters/validation noise level and reproduces OES-only structural non-identifiability | **PASS** | rank 3 identifiable; red chi2 in (0.5,1.5); truth error <5%; legacy diff <1e-4; validation RMSE ~1 and legacy diff <1e-3; OES rank 1 flat profile/unbounded CI/two starts equal p*；tables/inversion_fit_parameters.csv; tables/inversion_summary.json; tables/oes_benchmark_profile.csv；value=`{"fit_rank": 3, "fit_condition_number": 20.136471316768912, "reduced_chi2": 0.9184394859826601, "max_rel_error_vs_truth": 0.00480494236135239, "max_rel_diff_vs_legacy": 6.276635552146319e-07, "validation_rmse_over_sigma": 0.9872236521540...` |
| P4-FINITE-01 | Phase 4 finite-domain registry covers migration/coupling domains and explicit exclusions (real data/device, detailed N2 chemistry, spatial surface kinetics, pulse-resolved coupling, spectra/ArSpecTwin) | **PASS** | >=5 domains and >=7 exclusions with evidence/notes；tables/phase4_finite_domain_registry.csv；value=`{"domains": 6, "exclusions": 8}` |

## 3. 关键数值

- **Legacy 回归（O₂ z=2）**：synthetic/literature 折叠点最大相对误差 `0.00e+00`；Q_mid 三根稳定性与覆盖率一致；动态阶跃最大偏差 `0.00e+00`，累计守恒闭合 `2.17e-14`；200 s 双向扫描跃迁流量最大绝对差 `0.00e+00 sccm`。
- **N₂/AlN 合成迟滞**：Q_lower=`0.6634` sccm、Q_upper=`0.9499` sccm、宽度 `0.2864` sccm；Q=0.80 sccm 三根 θ_t = 0.300, 0.726, 0.946（稳定=[True, False, True]；模式=['transition', 'transition', 'compound']）；抽速 7.5→15→30 L/s 时窗口宽度 0.390, 0.286, 0.160 sccm（单调收窄）。
- **N₂ 化学计量与守恒**：每 AlN 位点 0.5 N₂/1 N 原子；气相分子平衡相对误差 `1.96e-16`；靶面 N 原子消耗与化合物溅射释放平衡 `0.00e+00`；释放当量恒等式误差 `0.00e+00`。
- **双向耦合（Al 放电 V=-350 V, I=0.32 A, η=0.7, 靶 80 cm², Q_N2=0.80 sccm, low_p 分支）**：4 次迭代收敛，残余 `5.43e-07`；θ_t=`0.2698`、θ_s=`0.4416`（transition），p_RG=`1.1421e-03 Pa`；金属产额反馈因子 `0.7601`、SEE 反馈因子 `0.9190`；放电 Te=`2.5049 eV`、ne=`1.5047e+17 m^-3`、金属离子份额 `0.0439`；等离子体最大缩放闭合 `8.43e-17`、Berg 最大平衡误差 `3.21e-16`。
- **PlasmaState 边界提取**：单区 Phase 2 耦合状态：rarefaction=1，离子通量重建与模型靶通量相对差 <1e-9；Phase 3 双区 HiPIMS 状态（201 时刻，IR/bulk）：通量加权有效离子能量 `589.8 eV`、时间平均离子通量 `8.346e+20 m^-2 s^-1`（峰值比 `0.080`）、有效稀薄化因子 `0.621`（范围 `0.480–0.800`）；由此边界驱动 Berg 表面响应守恒误差 `6.71e-16`。
- **反演与可辨识性回归（O₂ synthetic_lab, seed 20261229）**：3 参数拟合秩 3/3、条件数 `20.14`、reduced χ² `0.918`、参数相对真值最大误差 `0.48%`、与 legacy 估计最大相对差 `6.28e-07`；独立验证 RMSE/σ `0.9872`（legacy `0.9872`）。OES-only 基准：实用秩 1/2、不可辨识、相关 |r|=1、两起点均精确复现 p*=`0.006189 Pa`，95% 轮廓区间 `[0.05, 0.50]` 上下均无界，轮廓最大 Δχ²=`0.0113`。

## 4. 有限域与排除项

已登记 **6** 个验证域与 **8** 项排除；完整表：`phase4/tables/phase4_finite_domain_registry.csv`。
- `D1_legacy_berg_regression`（域）：Legacy PVDStateLab Berg O2 z=2 regression (synthetic_lab and literature_berg2005)。Legacy archived O2 cases used only for migration regression; not Phase 4 N2 prediction.
- `D2_n2_aln_berg_hysteresis`（域）：Synthetic Ar-N2-Al (AlN, z=1) Berg branch, hysteresis window and process states。Reduced N2 dosed as molecular reactive gas; AlN z=1; no real Al-N2 surface data.
- `D3_two_way_coupling`（域）：Steady two-way PlasmaState (Phase 2 Ar-Al/Cu Mode B) <-> Berg (Ar-N2-Al) coupling。4 iterations; residual ~5e-7; surface feedback changes metal yield factor ~0.76 and SEE factor ~0.92; steady only.
- `D4_plasma_state_boundary_extraction`（域）：PlasmaState -> ion flux, ion energy and two-zone IR/bulk Ar rarefaction extraction。Phase 3 pulsed boundary is reduced to flux-weighted effective scalars for steady Berg coupling; full pulse-resolved surface coverage is not solved.
- `D5_inversion_and_oes_benchmark`（域）：Legacy synthetic inversion regression and steady OES-only non-identifiability benchmark。Synthetic O2 regression reproduces legacy estimates to ~1e-7 relative; OES-only practical rank 1, flat profile, unbounded CI.
- `D6_coupled_validity_window`（域）：Coupled discharge/surface state inside synthetic validity and stability window。Synthetic benchmark only; no real material/device validation.
- `E1_real_surface_parameters`（排除）：Real Al-N2/AlN sticking coefficients, sputter yields, SEE yield ratio, site densities and surface kinetics。All N2-Al surface parameters are synthetic; legacy O2 cases are regression only. Real data require replacement with provenance.
- `E2_real_device_validation`（排除）：Real reactive-sputtering device data, hysteresis measurements and closed-loop control。No real experimental validation is claimed.
- `E3_detailed_n2_plasma_chemistry`（排除）：Detailed N/N2 plasma kinetics, N2 vibrational/electronic states, N2+/N+ ions, N2 CR/spectra。Plasma discharge state remains Ar/Al/e from Phase 2/3; N2 is a surface-dosed molecular gas in Berg with explicit N accounting.
- `E4_spatial_surface_kinetics`（排除）：Spatial/2D/3D plasma, surface diffusion, ion implantation/knock-on, sub-surface composition, target redeposition, compound layer thickness。Target/collector lumped-site model with 2 coverages and gas partial pressure.
- `E5_time_resolved_surface_coupling`（排除）：Pulse-resolved HiPIMS surface coverage and feedback。Steady Berg coupling with flux-weighted effective boundary; pulse-resolved surface dynamics remain future work.
- `E6_stoichiometry_generalization`（排除）：General compound stoichiometries, multi-gas mixtures, nitridation depth profiles, other target materials。No claim for other nitrides, oxynitrides or mixed reactive gases.
- `E7_generic_plasma_states_without_boundary_info`（排除）：Arbitrary PlasmaState without target closure provenance/waveform or explicit boundary overrides。States without these inputs raise a ValueError; no silent fallback.
- `E8_spectra_arspec_and_phase5`（排除）：Metal CR/optical spectra, ArSpecTwin coupling and Phase 5 data assimilation。No ArSpecTwin imports/calls; no CR/spectra; Phase 5 not started.

## 5. 图表与状态文件

- [N₂/AlN 合成迟滞分支与三根](phase4/figures/phase4_n2_hysteresis.png)
- [双向耦合迭代收敛](phase4/figures/phase4_coupling_convergence.png)
- [Phase 3 时间分辨状态提取的离子通量/能量/稀薄化边界](phase4/figures/phase4_boundary_inputs.png)
- 耦合导出状态：[ar_al_coupled_berg_n2.json](phase4/states/ar_al_coupled_berg_n2.json)
- 机器可读摘要：`phase4_validation_summary.json`；完整表：`phase4/tables/`；legacy 基准：`phase4/tables/legacy_regression_reference.json`。

## 6. 已知局限 / 未闭合项

- N₂/AlN 全部表面参数为合成有效值；真实 Al–N₂ 粘附/溅射产额/SEE 比/表面动力学需真实数据替换；legacy O₂ 仅作回归。
- 无真实反应溅射装置数据/迟滞测量/闭环；不宣称真实实验验证。
- 降阶 N₂ 化学只解析分子分压与两位点覆盖率；无 N/N₂⁺/N⁺ 等离子体化学、振动/电子激发态、N₂ CR/光谱、空间/亚表面/注入/扩散、靶再沉积与化合物层厚度。
- 仅稳态双向耦合；Phase 3 周期状态被加权为有效边界（通量平均、通量加权能量/稀薄化），未做脉冲分辨表面覆盖动力学。
- PlasmaState v0.1 无 N/N₂ 字段（schema 不变，ADR-0006）：反应气体分压和表面覆盖率只存于耦合结果/provenance；未来若纳入 PlasmaState 需升 schema + ADR。
- Phase 5 数据同化/AI 尚未启动；金属 CR/光谱另立任务；无 ArSpecTwin 依赖。

