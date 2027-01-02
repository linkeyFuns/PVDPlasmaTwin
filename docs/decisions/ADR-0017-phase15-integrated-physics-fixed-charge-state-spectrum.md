# ADR-0017: Phase 15 综合放电物理、固定电荷态光谱闭环与自适应有效工况域

日期：2027-01-02。状态：已采纳。

## 背景

Phase 14 审查确认：PVD→ArSpecTwin 光谱输出未保持输入各电荷态粒子数（Ar I/Ar II/Ar III 归一化后价态分布被改变、`charge_neutrality_ok=null`）；WP2 反向输运选错给体温度；工况五分类把点火失败误判为稳定维持；光谱验收仅检查至少一种 Ar 物种；WP4 15 周期固定预算无法建立有效工况域。Phase 15 在 Phase 14 基础上完成一体化放电物理、固定态光谱闭环与可复现的有效工况域。

## 决策

1. **一体化可选扩展态（WP3）**
   - `HipimsIrmModel` 在默认 10 态 / resolved Cu 14 态基态之后按开关追加扩展态：动态中性气体内能 `(ir_gas_internal_energy_density_J_m3, bulk_gas_internal_energy_density_J_m3)`、动态 Ar* 池 `(ir_ar_star_density_m3, bulk_ar_star_density_m3)`、双群热电子能量 `(ir_hot_electron_energy_density_J_m3, bulk_hot_electron_energy_density_J_m3)`。
   - 所有开关默认关闭，`state_size`/`state_names`/默认结果保持 Phase 3–14 回归兼容。
   - 中性气体与主 IRM 的基态 Ar 密度/交换/补充/稀化/反应转换耦合；IR–bulk 交换按压力驱动方向选取上游给体温度与内能；溅射风热化、壁能量交换、弹性加热项显式入账。
   - Ar* 池在线耦合：电子激发源、有效猝灭、壁损失、逐级电离（喂给 Ar+ 与电子源）、Penning 电离（消耗金属中性并产生金属离子与电子源）；电子源计入全局电子粒子账本。
   - 双群电子只拆分已有输入/损失（不重复计入电子能损）；基态总电子能量 RHS 与 Phase 14 一致，热/冷电子温度和热损失份额由显式参数决定。
   - 所有新增输运/猝灭/逐级/群间参数为显式有效模型假设（未标定）；evaluated Ar*、Cu 高激发态/Al 分辨能级数据缺口保持 BLOCKED，不伪造速率。

2. **固定电荷态光谱消费协议（WP2）**
   - `PlasmaState v0.1` 与 `arspec_cr_request v0.1.0` 契约不变；固定态谱输出采用本地版本化 schema `arspec_fixed_charge_state_spectrum 0.1.0`，包含 `input_targets_m3`、`species_totals_m3`、`charge_density_m3`、`charge_neutrality_relative_error`、`solver_acceptance`（含 `fixed_charge_state_conservation_ok`、`charge_neutrality_ok`、`all_imposed_targets_exact`）、`line_counts_by_species`、`key_lines` 与 `lines`。
   - 消费脚本 `scripts/arspec_fixed_charge_state_consumer.py` 由 ArSpecTwin 私有 venv 只读执行，不修改 ArSpecTwin 仓库、不引入包依赖；加载 ArSpecTwin CR 资产后在固定各价态总粒子数约束下求解能级布居，严禁跨价态重归一化。
   - 验收由 `pvdplasmatwin.spectral_consistency.validate_spectral_charge_state_consistency` 执行：逐物种精确检查 `ArI`/`ArII` 粒子数、`ArIII=0`、电荷中性、每条谱线物种标识与 `upper_level_id`/`lower_level_id` 前缀、关键线分别包含精确 `ArI` 与 `ArII`；不采用子串或“至少一种 Ar 物种”验收。
   - 当前固定态闭环仅覆盖纯 Ar Ar I/Ar II；金属/Ar* 多物种固定态仍 BLOCKED。

3. **运行工况与求解稳定性（WP1/WP4）**
   - 连续延拓 checkpoint schema `pvdplasmatwin_continuation_checkpoint 0.1.0`：校验 schema/version/start/target/parameter/state_names/state；在目标参数处 resume 直接复用状态并标记 `resumed_from_parameter`；失败前保存最后有限正状态。
   - 到达目标的严格验证求解采用显式刚性容差阶梯（BDF `rtol=final_rtol=1e-8`，失败后 BDF `1e-9` 或 Radau `1e-8`），不以放宽容差/门禁获取收敛；记录每次尝试与最终分辨周期状态变化、闭合与脉冲能量不平衡。
   - 工况五分类优先级固定为：有效域 `out_of_validity_domain` → 主电流相不维持 `periodic_extinction` → 全有效相不维持 `ignition_limited` → 耗尽/低密度 `periodic_extinction` → `stable_maintained`；求解失败始终单列 `numerical_failure`，不判为物理非维持。
   - WP4 采用 4 个固定锚点 + 最近已完成数值收敛锚点热启动 + 自适应周期预算 `(15, 30, 60)` + 每案例 checkpoint（`pvdplasmatwin_operating_domain_checkpoint 0.1.0`，收敛时持久化摘要/指标/周期数供安全复用）；最终闭合重试会收紧积分容差。数值收敛、物理有效域与放电维持能力分别成列输出；可靠锚点在数值阈值之外还要求 `stable_maintained`，并单独保留 `numerically_reliable_anchors`。不降低密度/Te 下限或加热系数，不将未收敛样本伪装为有效区域。

4. **契约与导出边界**
   - `PlasmaState v0.1` schema 不递增：扩展态仅存在于 IRM 求解器内部结果；导出 `hipims_periodic_to_plasma_state` 在 applicability/provenance 中显式记录 `phase15_integrated_coupling`（开关、`state_size`、`state_names`、`extension_fields_exported_in_plasma_state=false`），避免把带耦合的状态误认为纯基态模型输出。
   - CLI/Workbench/能力清单同步耦合参数、延拓 checkpoint 与验证摘要；公开证据仅保留摘要/CSV/哈希，完整受限谱与 checkpoint 保存在 gitignored `data_local/`。

## 后果

- 正向：真实 Cu Case I low-Te 扩展模型范围可完成 15%→100% 连续延拓并输出全周期守恒报告；纯 Ar 工况到固定电荷态理论谱闭环保持 Ar I/Ar II 粒子数与电荷中性；主 IRM 可开关地纳入中性气体、动态 Ar*+Penning 与双群电子；有效工况域以锚点+热启动+自适应预算建立并可恢复。
- 负向/未闭合：双群/中性气体/Ar* 参数为有效未标定模型假设；evaluated Ar* 与 Cu 高激发态/Al 分辨数据仍缺；金属/Ar* 固定态光谱仍 BLOCKED；严格 published-fit 全周期可信仍未建立；器件级验证保持 BLOCKED。
