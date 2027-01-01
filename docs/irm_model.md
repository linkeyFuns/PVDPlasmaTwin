# 双区 HiPIMS IRM、周期波形与时间分辨导出（Phase 3）

更新：2026-12-30。实现：`src/pvdplasmatwin/discharge/irm.py`、`irm_solver.py`、`export.py::hipims_periodic_to_plasma_state`、`visualization/phase3_figs.py`。验证：[docs/validation_phase3.md](validation_phase3.md)、[results/phase3_report.md](../results/phase3_report.md)。决策：[ADR-0005](decisions/ADR-0005-phase3-irm-waveforms-and-time-resolved-state.md)。

> **范围声明**：模型使用仓库内置的合成 Ar/Al 速率数据、合成 Al 靶产额/二次电子产额参数和**合成梯形脉冲波形**；不是真实 HiPIMS 材料/装置验证。文献范围（Raadu et al. 2011；Gudmundsson 2020 等 HiPIMS 综述/IRM 背景）仅作量级与趋势合理性核对，不作标定。余辉 Te 低于 W1 合成适用域标记 [1,5] eV 的区间是数值外推并已显式标注。

## 1. 双区 0D 状态

两个充分混合的 0D 区域：**IR**（靶前电离区，体积 `V_ir`，靶面积 `A_t`）与 **bulk**（体区/漂移区，体积 `V_b`，有效壁面损失面积 `A_wall,b`；可选 IR 壁面损失面积 `A_wall,ir`）。每区五态（SI）：

```text
IR   : [n_g, n_iA, n_m, n_iM, w_e]   (索引 0..4)
bulk : [n_g, n_iA, n_m, n_iM, w_e]   (索引 5..9)
```

局域准中性：`n_e,z = n_iA,z + n_iM,z`；`T_e,z = 2 w_z / (3 n_e,z e)`。总状态 10 维；累计诊断态 7 维（电子源/损失、Ar 储气层交换、金属源/损失、能量输入/损失，均按体积加权为总量）。

## 2. 周期波形与电学/加热拆分

`HipimsWaveform(time_s, voltage_V, current_A)`：单周期采样，`time_s[0]=0`、严格递增至周期 `T`，首尾值相等（周期）；`current_A >= 0`（电流幅值），电压可为负。`build_trapezoidal_pulse_waveform` 生成带上升/下降沿、期初延迟的梯形脉冲；`current_delay_s` 延迟电流起点并相应缩短电流脉冲，使电流不会越过电压脉冲终点；网格自动包含所有折点。任意时刻线性周期插值。

在任一时间采样点，靶闭合与 Phase 2 一致（离子主导 DC 有效闭合）：

```text
E_i(t)         = max(0, V_plasma - V_target(t))   # V_target<0 对地参考；= |V_target|+V_plasma
gamma(t)       = gamma_see(E_i)
Y_Ar(t)        = Y_M(E_i)
Gamma_t(t)     = I(t) / [e A_t (1 + gamma)]        (I=0 时为 0)
R_t(t)         = (A_t / V_ir) Gamma_t              [m^-3 s^-1]
```

电学功率拆分（显式 SEE 加热通道，无重复计数）：

```text
P_elec          = |V| I
P_plasma_pot    = V_plasma I
P_sheath_total  = I E_i = P_elec + P_plasma_pot
P_ion_target    = P_sheath_total / (1 + gamma)
P_see_sheath    = P_sheath_total * gamma / (1 + gamma)
P_plasma_pot    = P_elec - P_sheath_total
P_see_heat      = eta_see * P_see_sheath                 -> IR electrons
P_other_heat    = eta_other * (P_elec - P_see_sheath)    -> split f_ir: IR, (1-f_ir): bulk
P_abs           = P_see_heat + P_other_heat = eta_see P_see_sheath + eta_other (P_elec - P_see_sheath) <= P_elec
```

其中 `P_ion_target + P_see_sheath = P_elec + P_plasma_pot`（`P_elec=|V|I`，`P_plasma_pot=V_plasma I`）。`P_other_heat` 的可用功率池是 `P_elec - P_see_sheath`（离子靶功率 + 等离子体势功率 + 其他有效耦合）；当 `eta_see = eta_other = eta_abs` 且 `V_plasma=0` 时 `P_abs = eta_abs |V| I`，与 Phase 2 完全一致。

显式 SEE 项只表示“二次电子跨鞘层获得的能量按有效效率热化到 IR 电子”的降阶闭合；未解析鞘层输运、背散射能谱、电子电流分解，也不在电子能量方程中重复叠加 SEE 功率。

## 3. 粒子与能量方程

对每个区 `z ∈ {IR, bulk}`（符号 `z` 的局域项按该区密度/温度计算）：

反应源：`S_Ar,z = k_iz,Ar(T_z) n_e,z n_g,z`，`S_M,z = k_iz,M(T_z) n_e,z n_m,z`；电子碰撞 Ar 激发/电离损失与金属电离损失在电子能量方程中计入。

IR 靶损失：`target_loss_Ar = R_t f_Ar,ir`，`target_loss_M = R_t f_M,ir`（`f_M,ir = n_iM,ir/n_e,ir`），总离子/电子损失率 `R_t`；`Ar+` 靶/壁损失回到同区基态 Ar，金属离子损失离开等离子体。bulk 壁损失：`ν_wall,b,s ∝ h_l A_wall,b u_B,s(T_b)/V_b`，`Ar+` 回到 bulk 基态 Ar，`M+` 移除。IR 可选壁损失默认关闭（`A_wall,ir=0`）。

自溅射有效溅射源（IR）：

```text
Y_eff = (1 - f_M,ir) Y_Ar(E_i) + f_M,ir * (self_sputter_yield_ratio * Y_Ar(E_i))
S_M,IR = R_t * Y_eff
```

并诊断 `self_sputter_fraction = R_t f_M,ir r_self Y_Ar / S_M,IR` 与 `Y_eff > Y_Ar` 的增量；`self_sputter_yield_ratio` 是有效合成闭合参数（默认 1.2，非真实材料产额）。

IR 与 bulk 的重粒子交换（体积加权守恒）：

```text
EX_s,ir = -nu_ex (n_s,ir - n_s,b)
EX_s,b  = -(V_ir / V_b) EX_s,ir          => V_ir EX_s,ir + V_b EX_s,b = 0
```

气体稀薄化（降阶有效闭合）：

```text
nu_rarefy(t) = rarefaction_coupling * S_M,IR(t) / n_res
IR Ar 额外损失 = nu_rarefy n_g,ir ; bulk Ar 等量体积加权增益 = (V_ir/V_b) nu_rarefy n_g,ir
```

因此稀薄化仅重新分配 Ar 核、严格守恒；它是“溅射金属通量把 IR 背景 Ar 有效排出到 bulk”的降阶闭合，不是第一性原理气体加热/膨胀流体模型。默认 `rarefaction_coupling=10`。

连续方程（全局核对用）：

```text
dn_g,ir/dt  = -S_Ar,ir + target_loss_Ar + wall_loss_Ar,ir + EX_g,ir - nu_rarefy n_g,ir
dn_iA,ir/dt =  S_Ar,ir - target_loss_Ar - wall_loss_Ar,ir + EX_iA,ir
dn_m,ir/dt  =  S_M,IR - S_M,ir + EX_m,ir
dn_iM,ir/dt =  S_M,ir - target_loss_M - wall_loss_M,ir + EX_iM,ir
dn_g,b/dt   =  nu_g(n_res - n_g,b) - S_Ar,b + wall_loss_Ar,b + EX_g,b + (V_ir/V_b) nu_rarefy n_g,ir
dn_iA,b/dt  =  S_Ar,b - wall_loss_Ar,b + EX_iA,b
dn_m,b/dt   = -S_M,b - nu_m n_m,b + EX_m,b
dn_iM,b/dt  =  S_M,b - wall_loss_M,b + EX_iM,b
```

电子能量密度：

```text
dw_ir/dt = P_heat,ir/V_ir - loss_ir - nu_ee (w_ir - w_b)
dw_b/dt  = P_heat,b/V_b  - loss_b  + (V_ir/V_b) nu_ee (w_ir - w_b)
```

`loss_z = e n_e,z n_g,z (k_iz,Ar E_iz,Ar + k_exc,Ar E_exc,Ar) + e n_e,z n_m,z k_iz,M E_iz,M + (2m_e/m_Ar) k_el,Ar n_g,z w_z + e ε_wall,z × ion_loss_total,z`；`ε_wall,z = f_wall T_z + E_sheath`。电子能量交换体积加权抵消：`V_ir (-ν_ee(w_ir-w_b)) + V_b (+(V_ir/V_b)ν_ee(w_ir-w_b)) = 0`。

总粒子/能量恒等式（按体积加权）：电子粒子源=靶+壁损失；Ar 总量变化=bulk 储气层交换 `V_b ν_g(n_res-n_g,b)`（反应、输送、稀薄化、Ar+ 返回均抵消）；金属总量变化 = `V_ir S_M,IR` 减去靶/壁金属离子损失与 bulk 金属中性损失；总电子热能变化 = 总加热功率输入减总损失（交换抵消）。

## 4. 速率表与冷极限

为避免周期积分中重复 EEDF 积分，`HipimsIrmModel` 对 Ar 弹性/电离/激发与金属电离四个过程建立模块级缓存 PCHIP 速率表（默认 300 点，Te∈[0.03,15] eV，Maxwell EEDF `n_points=600`）；表内插值与直接积分相比在 Te=0.5–8 eV 的相对差约 `2e-5–1.7e-3`。Te < 0.03 eV 时返回 0（冷极限，电子-中性速率可忽略）；Te > 15 eV 时回退直接 Maxwell 积分。`IrmParameters.rate_table_*` 与 `eedf_n_points` 可配置。

## 5. 周期稳态求解

`src/pvdplasmatwin/discharge/irm_solver.py::solve_periodic_hipims`：

1. 初值：默认 `HipimsIrmModel.initial_state_guess()`（两区 Ar 约 `n_res`、`ne=1e15 m^-3`、`Te=2 eV`、少量金属）；也接受显式正状态。
2. 每周期在对数状态（10 个正变量）中积分，附加 7 个累计全局诊断态（初值清零）；`solve_ivp(..., method="BDF")`，默认迭代 `rtol=1e-6`，log 状态 `atol=1e-9`，累计粒子 `atol=1e6`、能量 `atol=1e-10`。
3. 每周期计算：`max_i |ln(y_end,i / y_start,i)|`（周期状态变化）、电子/Ar/金属/能量累计闭合、脉冲能量闭合与不平衡 `|E_in - E_loss| / E_in`。
4. 收敛判据：状态变化 ≤ `periodic_tolerance`（默认 `1e-4`）、最大累计闭合 ≤ `closure_tolerance`（默认 `1e-5`）、脉冲能量不平衡 ≤ `closure_tolerance`；未在 `max_periods`（默认 40）内收敛抛 `HipimsPeriodicSolveError`。
5. 以收敛末态为起点、更紧 `rtol`（默认 `1e-7`）重新积分一个完整周期，输出 `outputs_per_period`（默认 201）个时刻的状态、诊断表、累计时序与周期摘要（`HipimsPeriodicSolution`）。
6. 汇总能量积分使用独立 4001 点稠密网格对波形/功率拆分积分，避免输出采样过粗低估短脉冲上升/下降沿；并与 ODE 累计输入对照（验证中相对差 <1e-5）。

`HipimsPeriodicSolution.summary` 包含峰值/最小 Te、ne、金属离子份额、IR Ar 耗损、自溅射份额、有效产额、峰值功率、每脉冲电学/吸收/SEE/离子靶/等离子体势能量、吸收与 SEE 份额、两区同时处于 Te 合成适用域标记的采样占比等；`period_metrics` 记录收敛历史与最终周期闭合；`diagnostics` 为 201 个采样点的 `IrmDiagnostics` 列（`Te_ir_eV`、`Te_bulk_eV`、`n_e_ir`、`n_e_bulk`、`metal_ion_fraction_ir/bulk`、`ir_argon_depletion_fraction`、`self_sputter_fraction`、`see_heating_fraction_of_absorbed` 等）。

## 6. 时间分辨双区 PlasmaState 导出

`hipims_periodic_to_plasma_state(model, solution, mode="B", ...)`（`src/pvdplasmatwin/export.py`）：

- `zones = [IR, bulk]`：IR 带 `target_area_m2=A_t` 与可选 `wall_loss_area_m2`；bulk 带 `wall_loss_area_m2=A_wall,b`。
- `species_densities_m3`：`Ar, Ar+, M, M+` 形状 `(n_times, 2)`；`electron_density_m3 = n_Ar+ + n_M+`（逐区）；`Te` 与 `mean_electron_energy=1.5 Te` 逐区；`gas_pressure_Pa/gas_temperature_K` 为两个区常值（未解析 local gas T）。
- `eedf = None`：`PlasmaState v0.1` 每个状态最多存一个 EEDF，无法表达“逐时间 × 逐区”EEDF；因此不改 schema、不伪造单一 EEDF（ADR-0005）。
- `voltage_V`、`current_A`：波形采样后两区广播（全局电学输入）；`absorbed_power_W` 为 `[P_heat,IR(t), P_heat,bulk(t)]`，两区之和严格等于 `P_abs(t)`。
- `provenance`：模型名 `ar_metal_hipims_irm_0d_two_zone`、参数、靶、波形元数据、加热拆分、SEE/稀薄化/自溅射闭合与周期收敛/闭合指标、假设与来源；`applicability` 含 `status="synthetic_benchmark"`、`time_resolved_periodic=true`、`metal_spectra_or_cr_included=false`、`within_rates_validity` 与有效域警告。

CLI：`python -m pvdplasmatwin.cli hipims-periodic --target Al --state-out out/hipims.json`（默认基线脉冲：周期 1 ms、脉冲 100 µs、V_on=-600 V、I_peak=10 A、IR 1 L、bulk 9 L、靶 50 cm²、壁面 500 cm²、p=0.5 Pa；波形/几何/闭合/求解器参数均可通过命令行覆盖；`--periods-csv-out` 输出周期收敛表）。Streamlit 工作区仍为 Phase 1 纯 Ar 四标签；Phase 3 未要求界面。

## 7. 验证与有限域摘要

`python scripts/run_phase3_validation.py`（约 17 s）：8/8 检查通过，闸门 `PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`。基线合成 Al 脉冲：20 周期收敛（最终周期最大对数状态变化 `5.32e-5`），电子/Ar/金属/能量闭合 `7.75e-8 / 7.22e-9 / 3.08e-7 / 1.22e-7`，脉冲能量输入/损失 `0.093553/0.093553 J`（不平衡 `1.23e-7`）；吸收能量占电学 `0.199`，SEE 加热占吸收 `0.581`；峰值 IR Te `3.13 eV`、ne `1.58e19 m^-3`、金属离子份额 `0.341`（合成 DCMS Al 参考 `0.085`），IR Ar 耗损 `0.208–0.513`，自溅射份额峰值 `0.381`。低/基准/高功率趋势与文献量级/趋势核对、有限域（6 域 + 8 排除，含余辉低于 1 eV 合成外推标记）详见 [docs/validation_phase3.md](validation_phase3.md)。

## 8. 明确局限

- 合成数据/波形；非真实材料或真实装置验证；文献范围仅作合理性核对，不标定。
- 0D 双区混合，无空间/鞘层/PIC/磁场几何；输运、壁面/靶损失、SEE 热化效率、气体稀薄化、自溅射产额比均为有效闭合；无金属弹性/激发/电荷交换/长寿命态/自溅射离子能量沉积/第一性原理气体加热。
- 余辉 Te 低于 W1 合成速率适用域标记 [1,5] eV 的部分是数值外推并已在有限域中标注；脉冲活跃期峰值 Te 在 [1,5] eV 内。
- 任意非周期/不规则/AC/RF 波形、非离子主导靶电流分解不在范围内；假定周期波形与逐采样点 `I=e A_t(1+γ)Γ_t` 闭合。
- 无金属 CR/光谱、无 ArSpecTwin 依赖或调用；反应溅射/N₂/Berg 属 Phase 4（需用户确认），当前未启动。

## Phase 7 真实数据、低 Te 有效域与 Bohm 诊断

- 使用本地受限 NIFS/IEEJ/Puech 真实 Ar 截面数据（有效域 Te=[0.03,5] eV）后，HiPIMS 基线有效域采样占比由合成基准 0.195 提升至 1.000；仍保留 Maxwell EEDF 假设，余辉最低 Te≈0.07 eV 位于真实数据低能覆盖范围内。
- 新增 `target_edge_to_center_ratio` 与 `IrmDiagnostics.target_bohm_current_A / target_bohm_to_input_current_ratio` 诊断字段（不改变由输入电流施加靶通量的闭合；仅用于与输入电流偏差的工况分布）。多功率/气压/脉宽扫描与 ±15% 闭合参数敏感性、初始态/周期残差见 `results/phase7/tables/benchmark_hipims_*`。
- Gudmundsson 2020 开放获取综述范围核对（IR ne 1e18–1e19 m⁻³，1–4 A/cm²）与工况差异、无数字化曲线限制见 `benchmark_hipims_literature_check.json`。


## Phase 10 扩展：电流维持闭合、两通道功率沉积与求解器稳定性

- `IrmParameters.current_closure`：`"imposed"`（默认，保持 Phase 1–9 行为）或 `"bohm_limited"`。后者用 `I_supply = e A_t (1+γ_eff) h_t (n_iA,IR u_bA + n_iM,IR u_bM)` 限制有效靶流 `I_eff = min(I_input, max(I_supply,0))`；靶损失/电学功率/累计通量均改用 `I_eff`；诊断新增 `input_current_A/effective_current_A/bohm_supply_current_A/current_maintenance_ratio/current_limited`，summary 新增 `current_closure`、`peak_input/effective/bohm_supply_current_A`、`current_limited_any`、`current_limited_fraction_during_active_current`、`mean/min_current_maintenance_ratio_during_active_current`、`current_maintained_full_waveform`。
- `IrmParameters.power_deposition_model`：`"simplified"`（默认；Phase 9 公式）或 `"two_channel"`（`fast_secondary_recapture_fraction`、`fast_secondary_bulk_fraction` 显式分离高能二次电子与体热电子通道，保持 `P_abs≤P_elec`、`P_IR+P_bulk=P_abs`）；新诊断 `power_deposition_model`、`fast_secondary_recapture/ir/bulk_power_W`、`ir/bulk_thermal_heating_power_W`。
- `irm_solver`：新增电子密度下限（`1e8 m^-3`）与电子温度极端下限（`5e-3 eV`）事件；异常携带 `last_state/last_time_s/period_index/event/period_rows/period_closure`，`failure_snapshot()`/`save_failure_snapshot()` 保存失败前状态；`solve_periodic_hipims_continuation()` 提供参数连续延拓与状态携带；summary 增加最小密度、速率有效域、电流维持/非物理标志。
- Cu 约化网络数据与 Eq.(3)/(4) 校验见 `pvdplasmatwin.data.cu_network`；`ar_metal_cu_gudmundsson2022_reduced`（本地受限）替换 ADF04 作为 Cu 低激发/基态电离有效过程，ADF04 旧数据集保留对照。详见 [phase10_self_consistent_closure_and_cu_network.md](phase10_self_consistent_closure_and_cu_network.md) 与 [ADR-0012](decisions/ADR-0012-phase10-self-consistent-current-closure-cu-network-power-deposition-and-literature-conditions.md)。


## Phase 11 扩展：维持可信度、余辉/重燃、动态 Cu 亚稳态与严格文献协议

- **维持判断与可信度**：维持判据为活性阶段 `min(I_Bohm_supply/I_input) >= 1-1e-6`，与是否裁剪无关；`imposed` 供流不足标记 `current_supply_limited` 与 `imposed_current_exceeds_bohm_supply_not_clipped` 且不判维持。summary/credibility 增加 `within_rates_validity_{active_phase,high_current_phase,main_current_phase,afterglow}` 及比例、`current_supply_deficit_fraction_during_*`、`current_maintained_during_{active,high_current,main_current}_phase`、`min/mean_current_maintenance_ratio_during_*`、`physical_validity_status`、`status_flags`、`credible_for_{main_current_phase,active_phase,full_period}_analysis`、`device_validation_eligible=False`；summary 增加 `afterglow_extrapolation_flagged` 与 `current_closure_mode`。
- **相位定义**：active `I>0`；high `I>=0.1 I_peak`；main `I>=0.25 I_peak`；afterglow `I=0`。`physical_validity_status` 优先级：`nonphysical_condition_detected` → `rate_extrapolation_main_current_phase` → `current_supply_limited` → `transition_or_afterglow_rate_extrapolation` → `valid_model_scope`。可信度分别要求对应相位供流维持、对应相位速率有效、无非物理事件。
- **余辉/重燃**：`summary["afterglow"]`/顶层字段给出 `afterglow_time_s/fraction`、脉冲末端/最低/残留 IR `Te/ne`、`afterglow_ne_retention_fraction`、`afterglow_electron_loss_fraction`、`reignition_time_to_Te_1eV_s`、`reignition_ne_recovery_factor`、积分电离源/电子损失、壁损失/靶损失占电子损失比例与净电子损失占脉冲末端总数比例。当前 0D 映射在关断期靶损失为 0，壁损失占比为 1；不修改密度/温度下限或加热系数制造收敛。
- **Cu 有效域**：`ar_metal_cu_gudmundsson2022_reduced` applicability 为发表值 `[1.0,7.0]` eV（0.05–15 eV 仅数值网格/外推）；与 Ar 数据集交集 `[1.0,5.0]` eV 为组合 `rates_validity_electron_temperature_eV`。离线动态 Cu 亚稳态周期 ODE 与碰撞网络审计见 [phase11_hipims_maintenance_credibility_closure.md](phase11_hipims_maintenance_credibility_closure.md)。
- **`states_at_times`**：周期解提供稠密轨迹按任意内部时刻重建状态并向 `solve_periodic_hipims` 摘要提供 `dense_solution`；越界时刻抛出 `ValueError`。

## Phase 12 扩展：通量加权、预测电流、分辨 Cu 能级与理论弹性

- **通量加权物种靶损失**：靶面 Ar+/M+ 损失、溅射产额有效组成、SEE 金属份额使用 `n_i * u_b`（`u_b=sqrt(e Te/m)`）Bohm 粒子通量份额；密度份额仅作为观测保留。
- **current_closure="predicted"**：活性波形样本 `I_eff=I_Bohm_supply = e A_t (1+gamma) h_t (n_iA u_bA + n_iM u_bM)`，非活性为零；不裁剪输入。无外电路阻抗/限流时对 Cu Case I 理想自由运行不稳定（周期 1 发散），因此作为独立预测接口与单态恒等验证保留；稳定工程闭合仍为波形约束 `bohm_limited`。
- **metal_level_model="lumped" | "resolved_cu"**：默认旧 10 态 lumped。`resolved_cu` 在每区附加 2D5/2、2D3/2 绝对密度，形成 14 态；2P 采用 QSS：
  `n_2P = ne k03 n_S / [ne(k30 + k_iz,2P) + A_ground + A_2D5 + A_2D3]`（辐射寿命约 7 ns，避免余辉迹量刚性），并把 2P 生成/衰减/电离与辐射分支回写基态、2D5/2、2D3/2 与 Cu+。
  电子能损 `P_Cu = e*ne*[k01 n_S*1.39 + k02 n_S*1.64 + k03 n_S*3.8033 - k10 n_2D5*1.39 - k20 n_2D3*1.64 - k30 n_2P*3.8033 + k12 n_2D5*0.25 - k21 n_2D3*0.25 + k_iz0 n_S*7.726 + k_iz1 n_2D5*6.34 + k_iz2 n_2D3*6.04 + k_iz3 n_2P*3.94]` 只计一次；`k10/k20/k30/k21` 由详细平衡（统计权重 2/6/4/6 及阈值）计算。Ar+ + Cu → Ar + Cu+ 电荷转移显式耦合 Ar+/Cu+/Ar；Ar* Penning 因 IRM 无 Ar* 状态未在线上启用（离线五态动力学给定 Ar* 密度可算）。
  `global_totals` 金属库存包含分辨的 2D 态；周期求解器以模型状态维度泛化，痕量激发态在收敛 log 变化中使用相对本地金属库存 `1e-12` 下限，避免衰减到 1e-30 的迹量主导。
- **理论金属弹性**：`include_theoretical_metal_elastic=True` 时加入公开 screened-Coulomb Born 模型 `P_el=(2me/M)k_el ne n_M (3/2 e Te)`，显式 `source_class=theoretical`，非 evaluated 数据。
- **新增诊断**：`target_metal_ion_flux_fraction`、`cu_2d5/cu_2d3/cu_2p_density_*`、`metal_elastic_loss_*`、`metal_energy_loss_*`、`wall/inelastic/elastic_energy_loss_*`、`argon_refill_density_m3_s`、`argon_rarefaction_density_ir_m3_s`。
- 未改变 density/Te floor、加热/SEE 效率或稀化系数；默认 `low_te_collision_model="published_only"` 严格有效域仍为 Cu 1–7 eV / Ar 0.03–5 eV（组合 1–5 eV），余辉 Te 低于此范围时 flag 保持 false。
- 可选 `low_te_collision_model="cross_section_extension"`（仅 `resolved_cu`，需本地 ALADDIN 截面数据集）：floor 0.01 eV；Ar 低于 0.03 eV 用 IEEJ 截面积分，Cu 电离用 ALADDIN 截面积分，Cu* 电离用 Bogaerts Eq.(24) 阈值缩放截面，Cu 激发用 Eq.(3)/(4) 截面积分，退激发由截面积分速率详细平衡，2D5/2↔2D3/2 用锚定 Te=1 eV 的阶跃阈值截面近似。模型有效域变为 `[0.01,5]` eV 并打 `low_temperature_cross_section_extension_active` 标记，同时保留 `published_rates_validity_electron_temperature_eV=[1,5]`、`within_published_rates_validity_full_period` 与 `credible_for_full_period_published_fit_scope` 独立字段；不修改默认 published-only 门槛。
