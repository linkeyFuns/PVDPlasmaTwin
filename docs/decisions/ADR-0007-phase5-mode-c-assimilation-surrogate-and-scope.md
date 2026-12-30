# ADR-0007：Phase 5 模式 C 同化、受限域代理与范围边界

- 状态：已接受（2026-12-30，用户在 Phase 4 交付后回复“继续”确认推进 Phase 5）
- 影响范围：新增 `inference/assimilation.py`、`surrogate.py`、`process_optimization.py`、`visualization/phase5_figs.py`、`scripts/run_phase5_validation.py`、`results/phase5*`、`docs/data_assimilation.md`、`docs/validation_phase5.md`；`export.py` 扩展 `EXPORT_MODES=("A","B","C")` 与 mode C 功率来源标签；`inference/__init__.py` 导出；测试/CI/治理文档更新。`PlasmaState v0.1` schema 字段不变。

## 背景

Phase 0–4 已完成纯 Ar、Ar–Al/Cu DCMS/模式 B、双区 HiPIMS IRM、Berg 反应溅射迁移与稳态双向耦合；Phase 2 已建立有界 NLS/轮廓似然/局部 UQ/电学不可辨识反例。Phase 5 目标：模式 C 数据同化（电学 + OES + 其他观测融合、UQ、可辨识性报告、合成真值恢复、留出工况验证、先基线后代理模型及误差-加速比证据、仿真层工艺优化）；不训练“工艺→Te/ne”端到端黑箱，不接真实设备闭环。

## 决策

1. **模式 C 观测模型（合成）**：在 Phase 2 Ar–Al/Cu 金属 0D DCMS 模式 B 稳态模型上定义三通道合成观测：`electrical_current_A`（靶 Bohm 电流诊断）、`oes_ar_au`（`K_OES n_e n_g k_exc,Ar(Te)`，`K_OES=1e-22` 为合成任意单位 OES 标定，使用 W1 Ar 激发速率）、`metal_absorption_density_m3`（金属中性密度吸收/其他诊断代理）；相对 σ 2%/3%/4%。未知参数 `[η_abs, 壁面损失面积尺度, 溅射产额尺度]`，真值 `[0.70,1.0,1.0]`，参数盒 `[0.55,0.85]×[0.70,1.40]×[0.80,1.20]`。所有观测/标定/噪声/参数显式标记合成，不是真实实验数据或真实 OES 标定。
2. **渐进融合与不可辨识报告**：单参考工况下电学单源 1 观测/3 参数秩 1、+OES 秩 2、+OES+金属吸收秩 3（条件数约 5.2）；秩亏时标准误 NaN、条件数 inf、剖面不输出伪唯一解；完整融合轮廓似然有界并覆盖真值，电学单源轮廓平坦且无界。
3. **先基线后代理、多保真精修**：基线为完整物理 NLS（`fit_physics_baseline`）。代理为受限参数盒上的张量 Chebyshev 响应面（3^3=27 个物理节点，6 个正输出取 log 插值），由物理模型生成并给出独立测试点误差与加速比；**不训练/不使用端到端黑箱“工艺→Te/ne”模型**。代理仅用于候选搜索与快速剖面扫描；最终参数、协方差、轮廓剖面说明与导出状态均经物理模型精修/计算（代理 Jacobian + 物理残差 Gauss–Newton 精修，物理有限差分协方差）；代理在参数盒外抛 `SurrogateDomainError` 或显式回退物理；不用于域外预测/生产。
4. **UQ**：物理加权 Jacobian 协方差/标准误/相关；线性输出灵敏度传播 + 代理 Monte Carlo 一致性检查（比值 0.96–1.03）；参数与输出真值区间覆盖报告；所有 UQ 为合成噪声下的方法验证，不是真实测量不确定度。
5. **留出工况验证**：仅在参考工况训练（3 独立重复×3 通道=9 残差，seed 20261230）；6 个未见 DC 工况×3 通道=18 残差（独立噪声 seed）用于验证；合成真值恢复与留出 RMSE/σ~1.14；不将留出数据用于拟合。
6. **Mode C PlasmaState 导出与契约**：`EXPORT_MODES` 扩展为 `("A","B","C")`，mode C 表示同化/模型约束状态，`power_input="mode_C_assimilated_absorbed_power"`；`export_mode_c_state` 复用 `PlasmaState v0.1` 既有字段、`uncertainty` 映射（ne/Te/Al/Al+ 1σ 绝对不确定度）、`provenance["mode_c_assimilation"]` 与 `applicability` 记录观测/参数/协方差/秩/条件数/χ²/剖面/留出验证/代理元数据/精修历史；**schema 版本保持 `0.1.0`**，不新增字段；若未来需要显式观测/代理/表面字段，必须升版 + ADR + 契约测试/迁移。
7. **仿真层工艺优化**：在合成 N₂/AlN Berg 稳态窗口做一维 Q 扫描（0.50–1.20 sccm，稳定态且 `θ_t≤0.5`，最大化化合物沉积通量），最优 Q≈0.946 sccm，较基线 Q=0.80 sccm 提升 ~55%；仅仿真层演示，无真实设备、无执行器、无闭环/多目标/鲁棒优化。
8. **范围边界**：不做真实 OES 标定/电学/吸收测量或真实装置验证/闭环控制；不做脉冲/时间分辨模式 C 同化、反应溅射模式 C 同化、金属 CR/光谱、详细 N₂ 化学或 ArSpecTwin 耦合；合成数据/模型边界仍在有限域表与文档中明确登记。

## 后果

- 正面：Phase 0–5 主线规划在合成基准范围内收口；模式 C 多观测融合、UQ/可辨识性、代理误差/加速、留出验证、Mode C 导出与工艺窗口优化均可一键复跑；契约无破坏性变更（仅导出模式枚举增加 C，原 A/B 行为与测试保持）。
- 代价/限制：全部观测/标定/噪声/参数为合成；Mode C 仅稳态单参考工况训练 + DC 留出验证；代理限于 3D 参数盒且仅作搜索加速；工艺优化仅一维合成 Berg 演示；真实材料/装置验证、脉冲/时间分辨同化、替代观测标定与后续 AI 扩展仍需独立任务。
- 后续：真实数据采集/许可与装置验证、可能的新 PlasmaState schema 版本、更广域/多保真代理与多目标鲁棒优化、金属 CR/光谱协作等，均需用户确认后另立任务；不自动越级开展。
