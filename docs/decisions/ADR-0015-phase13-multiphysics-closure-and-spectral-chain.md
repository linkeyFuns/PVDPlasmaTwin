# ADR-0015: Phase 13 审查整改、独立单区 IRM/电路预测、气体稀化消融、参数扫描与光谱链路边界

日期：2027-01-02。状态：已采纳。

## 背景

Phase 12 审查指出 6 项工程/契约问题（Cu 字段语义、文献同时间实际时间校验、数值证据绝对路径、电流/功率导出口径、碰撞审计将 legacy stepwise 误标为已使用、Phase 11/12 专项检查未纳入 CI），并提出 WP0–WP5 的 Phase 13 计划。本轮围绕可用多物理放电闭合与光谱链路边界展开，保持与 ArSpecTwin 独立仓库关系，不合并仓库。

## 决策

1. **WP0 审查整改**
   - PlasmaState v0.1 的 Cu 物种密度恢复为规范定义的**基态 Cu(2S1/2)**；总中性 Cu 与 2D5/2、2D3/2、2P 时间/分区分辨布居放在 `provenance["resolved_metal_levels"]["time_series"]`。
   - `score_same_time` 增加实际时间校验：样本 `time_s` 必须与协议 `comparison_time_us` 在显式容差内一致，否则 `NOT_MATCHED`；不再只检查观测量窗口。
   - Phase 12/13 验证证据路径全部相对化（不写 Windows 本机绝对路径）；ArSpecTwin 探测命令只用占位路径。
   - IRM/PlasmaState 导出口径：`current_A` = 实际有效靶电流（`effective_current_A`），`voltage_V` = 实际施加靶电压；输入波形电流、有效电流、Bohm 供给电流、有效电功率、吸收功率时间序列独立保存在 `provenance["electrical_export_semantics"]`；电路模式额外区分电源供电功率与串联电阻损耗。
   - 碰撞网络审计增加三级状态矩阵 `channel_usage_matrix`（`data_acquired`/`code_wired`/`equation_used`/`usage_level`）；legacy 10 态模型对金属 stepwise 通道标为 `available_not_used_in_legacy_10_state_irm`，resolved Cu 模式才标为实际使用；Ar* 淬灭/Penning 等缺口保持显式阻塞。
   - CI `.github/workflows/ci.yml` 增加 Phase 11、12、13 专项检查的接口模式运行；Phase 12/13 脚本提供 `--interface-only` 公开检查路径。

2. **WP1 独立 IRM 与外电路耦合**
   - 新增 `discharge/single_zone_irm.py::SingleZoneIrmModel`：真正 5 态单区 `[Ar, Ar+, M, M+, w]`，直接靶损失/壁面或扩散边界损失/储气补充/金属中性损失，不使用双区快速混合极限；支持 lumped Al/Cu 文献条件单脉冲基准。
   - IRM 增加 `control_mode`（auto/current/voltage）与 `circuit_model`（ideal_waveform/series_resistance）参数及串联电阻 `series_resistance_ohm`；电压控制预测模式求解不动点 `I_eff=I_Bohm_supply(V_target)` 且 `V_target=V_supply+I_eff R_s`，输出电源功率、靶面电功率、串联电阻损耗与完整脉冲能量预算。
   - 稳定预测供流算例：Cu Case I 波形、resolved Cu + 低温柔性截面扩展、R_s=20 Ω，23 周期收敛；峰值预测电流 9.30 A（参考波形 20.59 A，非强制电流），电源能量 0.14425 J = 靶面 0.10722 J + 电阻 0.03702 J（相对闭合误差 6.3e-9），closure 4.7e-6、energy imbalance 7.8e-7；主相位/全周期可信 true（仅显式低温截面扩展模型范围，published-fit scope 仍 false；电压驱动活性采样 V_target<0，无零预测电流 flag），模型范围状态 `valid_model_scope_with_low_te_cross_section_extension`。
   - 真实 Case I resolved-Cu 全周期在低温柔性扩展下第 3 周期出现非有限状态（`real_case1_resolved_attempt.json` 如实记录，未调密度/Te 下限或加热系数强制收敛）。

3. **WP2 气体稀化/金属输运定量归因**
   - 在 Cu Case I 同几何/同波形下对 `rarefaction_coupling=0,0.1,0.25,0.5,1,2,5,10` 及 `gas_exchange_frequency` 进行独立消融：耗尽从 0.3%（rc=0）单调增至 99.9%（rc=10），gas refill 无法抵消高稀化率；定量确认有效稀化耦合是 99% Ar 耗尽的支配项。
   - 未用文献 25% 耗尽反推或伪造系数；消融矩阵给出明确敏感性范围与残差（rc=0.25 对应约 25%，但缺独立标定数据，不登记为已标定物理常数）。

4. **WP3 碰撞与能量动力学（本轮已做/阻塞）**
   - 已做：三级通道审计明确区分数据已获取/代码已接入/实际方程使用；低温柔性截面扩展保持；单区/双区碰撞能损与模型范围证据。
   - 未完成/阻塞：动态 Ar* 有效池及在线 Penning 反耦合、Cu 高激发态（4P/4D/4F/5s/5p/4d）、Al 最小分辨能级网络、独立高能电子群粒子/能量方程。全部以显式 gap 记录，不伪造速率或冒充已验证常数。

5. **WP4 参数扫描**
   - 新增 162 组 Al/Cu 单脉冲参数扫描：目标（Al/Cu）×气压（0.3/0.5/1.0 Pa）×电压（-450/-600/-750 V）×脉宽（20/40/80 µs）×周期（0.5/1/2 ms，覆盖频率/占空比）；输出 phase map CSV、非维持区域（主电流平台/严格活性期均为 162/162 非维持或失败，完成样本 0 组全程维持）和相对归一化敏感性排序。
   - 扫描采用 lumped 10 态单脉冲模型，单周期后辉记忆未在批量扫描中做多周期周期解；作为有限模型范围扫描证据并显式标注。

6. **WP5 光谱链路**
   - 三案例 PlasmaState（纯 Ar、Ar–Al DCMS、Ar–Cu HiPIMS 电路预测）导出版本化 `arspec_cr_request`；Ar–Cu 受限波形派生态/请求仍只存 `data_local/phase13/`。
   - ArSpecTwin 探测确认无 `arspec_cr_request` reader、无固定各价态布居约束；未修改 ArSpecTwin 仓库（其工作树含独立研发未提交变更），端到端光谱计算保持 **BLOCKED_CONSUMER_SYNC_REQUIRED**。

## 后果

- 通过/达成：WP0 六项修复与回归；独立单区 IRM；稳定电压控制串阻预测电流算例及完整电路能量预算；Ar 稀化定量归因与敏感性；162 组工况扫描与相图/敏感性排序；三案例版本化请求与接口/路径/语义整改；CI 纳入 Phase 11–13 接口检查。
- 阻塞/未达成：真实 Case I resolved-Cu 全周期不收敛（第 3 周期非有限，已留证据）；Ar* 动态池/在线 Penning、Cu 高激发态、Al 分辨能级、高能电子群未实现；Ar 稀化物理系数未标定（消融归因完成但未声称消除与 25% 差距）；ArSpecTwin 消费端未实现导致端到端光谱输出 BLOCKED；器件级验证保持 BLOCKED。
