# Phase 11：HiPIMS 放电维持机制与完整周期物理闭合

更新：2027-01-01。分支：`feat/phase11-hipims-maintenance-credibility`。范围：Phase 11.1 可信度整改、11.2 余辉与重燃机制、11.3 碰撞网络补齐与审计、11.4 严格同时间文献基准复现、11.5 CLI/配置/Workbench/PlasmaState/ArSpec 接口闭合。**不新增靶材/放电类型/大功能；不修改 ArSpecTwin；器件级物理验证保持 BLOCKED。**

## 1. Phase 11.1 可信度整改（最高优先级）

### 1.1 Cu 速率适用温度范围修正

- 本地 Cu 约化数据集 `ar_metal_cu_gudmundsson2022_reduced` 的有效适用域改为 Gudmundsson 2022 Table 1 冷电子拟合的已发表区间 **Te = 1–7 eV**；0.05–15 eV 仅作为数值插值/外推网格，不再声称为有效范围。
- 合并 Ar 数据集（NIFS/IEEJ，上限 5 eV）后，Cu HiPIMS 模型组合有效域为交集 **1–5 eV**。`rates_validity_electron_temperature_eV` 传播为 `[1.0, 5.0]`，越界样本计入外推标志与比例。
- 未修改任何文献拟合系数、能量阈值或速率值。

### 1.2 放电维持状态判断修正

- 维持判据统一为 **Bohm 供给电流与输入电流之比**：活性阶段（`I_input > 0`）逐样本 `r(t) = I_Bohm_supply(t) / I_input(t)`；当且仅当 `min r(t) >= 1 - 10^-6` 才判定 `current_maintained_during_active_phase=True`（`current_maintained_full_waveform` 同值）。这与是否采用电流裁剪闭合无关。
- `current_closure="imposed"` 时不裁剪 `I_eff=I_input`，若供流不足则额外标记 `imposed_current_exceeds_bohm_supply_not_clipped`，并且仍判 `current_maintained_*=False`、`physical_validity_status="current_supply_limited"`；不再把 imposed 供流不足状态当作有效放电。
- `current_closure="bohm_limited"` 时 `I_eff=min(I_input, max(I_supply,0))`，同时保持逐样本 `input_current_A`、`effective_current_A`、`bohm_supply_current_A`、`current_maintenance_ratio`、`current_limited` 诊断。
- 相位定义：active `I>0`；high `I>=0.1 I_peak`；main `I>=0.25 I_peak`；afterglow `I=0`。新增/统一字段：
  - `within_rates_validity_fraction_{active_phase,high_current_phase,main_current_phase,afterglow}`；
  - `min/mean_current_maintenance_ratio_during_{active,high_current,main_current}_phase`、`current_supply_deficit_fraction_during_*`、`current_maintained_during_*_phase`；
  - `physical_validity_status`（优先级：`nonphysical_condition_detected` → `rate_extrapolation_main_current_phase` → `current_supply_limited` → `transition_or_afterglow_rate_extrapolation` → `valid_model_scope`）、`status_flags`；
  - `credible_for_main_current_phase_analysis = current_maintained_main and within_main_current and not nonphysical`，`credible_for_active_phase_analysis` 与 `credible_for_full_period_analysis` 同理；`device_validation_eligible` 恒为 `False`。

### 1.3 SEE 诊断采样对齐

- Phase 10 验证脚本 `_single_pulse_metrics` 的 SEE 诊断采样由偏移索引改为 `range(0, n, 10)`，金属离子份额、时间与 SEE 评估使用同一轨迹样本；`same_time_samples` 也独立对齐目标时刻。

### 1.4 文献对照严格化（v0.4 同时间协议）

- 新公开 manifest `ar_al_cu_literature_hipims_benchmarks_v0.4.json`：要求在当前数字化波形电流最大时刻（Al 50 µs、Cu 40 µs）同时比较 Te、ne、metal_ion_fraction、argon_depletion_fraction。
- 仅当所有 required observables 均落入显式窗口时返回 `PASS`；任意一项失败返回 `NOT_MATCHED` 并列出 `failed_observables`；`completion_alone_pass=False`，求解完成本身永远不算 PASS。
- v0.4 明确不比较：Raadu 的 FPWR（模型闭合不同）、Cu²⁺（约化网络未含）、双电子群（本模型单 Maxwell 电子能量平衡）。
- 依此协议对 Phase 10 的两项文献检查复核，`P10-LIT-AL-01` 与 `P10-LIT-CU-01` 均由旧记录改判 `FAIL/NOT_MATCHED`（详见 `docs/validation_phase10.md`）。

### 1.5 UI/CLI 同步

- CLI `hipims-periodic` 新增/暴露 `--current-closure {imposed,bohm_limited}`、`--power-deposition-model {simplified,two_channel}`、`--fast-secondary-recapture-fraction`、`--fast-secondary-bulk-fraction`。
- `DeviceConfig` 同步字段、默认值（`imposed`/`simplified`、分数 0）、roundtrip 与校验（`simplified` 不允许非零 fast 分数；分数需在 `[0,1]`），并映射到 `IrmParameters`。
- 统一 Streamlit Workbench 增加闭合/功率模型选择与参数输入、电流维持/可信度诊断展示；验证仅做静态源码接线与接口行为检查，未交互式渲染 UI。

## 2. Phase 11.2 余辉与重燃机制

周期解在 `solve_periodic_hipims` 内由加密时间网格直接诊断关断期（`I_input=0`）：

- 关断时间 `afterglow_time_s/fraction`、脉冲末端 IR `Te/ne`；
- 余辉最低 `Te/ne`、末端残留 `Te/ne`、密度保留分数 `afterglow_ne_retention_fraction` 与电子损失分数；
- 重燃指标：`I>0` 后 IR Te 首次恢复到 1 eV 的时间 `reignition_time_to_Te_1eV_s`、密度恢复倍数；
- 积分粒子预算：余辉体积分电离源与电子损失（IR+bulk），壁损失/靶损失占电子损失比例，净电子损失占脉冲末端总电子数比例。

**定量解释 560 Hz Cu Case I 周期不能维持**（真实数字化波形，不调密度下限、不调加热系数）：

- 峰值输入 20.59 A，峰值 Bohm 供给仅 4.63 A；活性阶段最小维持比 0.184、平均供流亏缺分数 0.563；bohm_limited 解中 90.9% 活性样本被裁剪，imposed 解同样被判供流不足。
- 余辉占周期 97.8%（1.746 ms）；脉冲末端 IR Te≈0.98 eV，余辉最低≈0.013 eV，末端残留 Te≈0.014 eV，低于 Cu 有效下限 1 eV，余辉内有效样本比例 0。
- 末端密度保留 0.183（电子损失 0.817）；余辉积分电离源/电子损失比约 0.0367；此模型关断期靶损失为 0，壁损失占电子损失 1.0；净电子损失为脉冲末端总数的 0.495。每个周期必须从该低 Te/低密度残余态重新点燃，无法维持率有效周期放电。
- 0.15× 电流缩放模型范围算例（仅缩放数字化电流，显式非文献工况）：峰值输入 3.09 A、Bohm 供给峰值 3.74 A；主电流阶段最小维持比 1.19、平均 1.39、速率有效比例 1.0，`credible_for_main_current_phase_analysis=True`；但全周期仍 `False`（余辉内速率有效比例仅 0.00051），不声称全周期速率有效或器件验证。

## 3. Phase 11.3 碰撞网络补齐与审计

### 3.1 动态 Cu 亚稳态离线周期耦合

`data/cu_network.py::simulate_reduced_cu_metastables_periodic`：

- 状态 `x = [n(2D5/2)/n(Cu 2S1/2), n(2D3/2)/n(Cu), n(2P)/n(Cu)]`，基态 Cu 固定、Cu⁺ 为汇；电子碰撞速率来自本地 Table 1 冷电子拟合（激发 R10–R12、退激发、混合 R19、逐级电离 R21–R23、基态电离 R20），辐射衰变 A、可选 Ar⁺ 电荷转移/Ar* Penning 重粒子损失来自同一本地表；**不含 Cu 弹性动量转移**。
- 周期驱动：输入 IRM 稠密轨迹 `Te(t), ne(t), n_Cu_ground(t), n_Ar+(t)`，逐周期 RK45 积分（`max_step=period/200`），按周期边界相对变化收敛迭代至 `max_periods`；再积分一个周期输出闭合周期轨迹。
- 返回动态亚稳态比例/绝对密度、电子电离率、电子能损率、每次电子碰撞电离能损、收敛历史、`elastic_channel_included=False`、`two_way_coupling_to_irm=False`、`rates_validity_note/scope_note`。
- 真实 Cu Case I 与 0.15× 轨迹上均 5 周期收敛（峰值总亚稳态/基态比例分别约 1.19、0.81；目标 40 µs 约为 1.16、0.73）；两条轨迹仅 2.1% 时间在 Cu 1–7 eV 有效域内，余辉外推明确警告。该模块是**离线单向诊断**，不是 10 态 IRM 的反耦合亚稳态状态。

### 3.2 碰撞网络覆盖审计

`data/collision_network_audit.py::build_collision_network_audit` 按数据集 process kind 显式分类：

- 10 态 IRM 已含：Ar 电子弹性/激发/电离，金属激发/电离与 lumped 逐级电离；
- 离线诊断通道：Cu 分辨亚稳态/逐级电离、Cu–Ar⁺ 电荷转移/Ar* Penning，以及 Ar* BEB 理论逐级电离（可选集总池）；
- 缺失/阻塞（不伪造速率）：Cu 电子弹性；Cu 重粒子耦合进 10 态 IRM 或缺失 CT；Al 弹性/电荷交换/亚稳态分辨；`Ar*` 猝灭（`DATA-AR-QUENCHING`）。
- 返回 `policy="explicit_gap_audit_no_fabricated_rates"`、`all_missing_explicit=True`、`no_fabricated_rates=True` 与分项计数。

## 4. Phase 11.4 严格文献基准复现

v0.4 协议同时间比较结果（均 `NOT_MATCHED`，保留为物理证据，不调参掩盖）：

- **Al Raadu 2011 @ 50 µs**（bohm_limited 单脉冲）：Te=5.254 eV（窗口 [4.9,6.5] 通过）；ne=7.89×10¹⁸（[1.93,2.15]×10¹⁹ 失败）；金属份额 0.358（[0.16,0.22] 失败）；Ar 耗尽 0.406（[0.93,0.98] 失败）。峰值 Te=11.06 eV/ne=6.17×10¹⁹。
- **Cu Gudmundsson 2022 Case I @ 40 µs**：
  - 单脉冲 bohm_limited：Te=1.812 eV（[3.3,5.3] 失败），ne=9.29×10¹⁸（通过），金属份额 0.980（通过），Ar 耗尽 0.995（[0.15,0.40] 失败）。峰值时刻 Te=5.26 eV 晚于 40 µs（约 12 µs 处），说明旧“峰值对峰值”会掩盖同时间偏差。
  - 560 Hz 周期 bohm_limited：Te=2.032 eV（失败），ne=6.44×10¹⁸（通过），金属份额 0.987（通过），Ar 耗尽 0.991（失败）。
- 派生 Cu⁺/Ar⁺ 比仅作参考（单脉冲 49.3、周期 77.5，报告目标 5–20），不参与主评分。

## 5. Phase 11.5 软件端到端闭合

- `export.py::hipims_periodic_to_plasma_state`：PlasmaState `applicability` 携带 `discharge_credibility`、`physical_validity_status`、`status_flags`、`current_closure`、`power_deposition_model`、各相位维持/有效比例、`credible_for_*`、`device_validation_eligible=False`、`afterglow_extrapolation_flagged`。
- `interop.py::build_arspec_cr_request`：`applicability` 与 `source_provenance` 均传播上述可信度字段（顶层缺失时从嵌套 `discharge_credibility` 回退读取）；对未达到全周期/主阶段可信的状态生成显式警告；`device_validation_eligible=False`；不引入 ArSpecTwin 导入/运行时依赖。
- 真实周期解的导出与 ArSpec 请求在 `P11-CRED-PROP-01` 中验证；0.15× 状态保留主阶段可信标志同时全周期为 false。
- CLI/DeviceConfig/Workbench 见 §1.5；`P11-UI-CLI-01`、`P11-CRED-PROP-01` 通过。

## 6. 已知局限与未闭合项

1. 10 态 IRM 未反耦合 Cu 亚稳态；离线动态 ODE 为单向诊断，且缺 Cu 弹性动量转移。
2. Al 仅有集总激发+基态电离；Al 弹性/电荷交换/亚稳态分辨缺失；`Ar*` 猝灭仍无可靠数据。
3. 两区 0D IRM 的关断期壁损失/靶损失映射、磁约束/扩散、双电子群能量分配未闭合；文献数字化波形含数字化不确定度，气压/bulk 几何为显式假设，功率/加热参数未标定。
4. Cu 组合有效域仅 1–5 eV；周期余辉低于 1 eV，无法宣称全周期速率有效。
5. 无任何一个文献工况（Al 或 Cu）在严格同时间协议下匹配；0.15× 算例仅为模型范围主阶段可信案例，不是文献复现。
6. 器件级/实验物理验证保持 **BLOCKED**；所有结果为模块/数值/模型范围证据。
