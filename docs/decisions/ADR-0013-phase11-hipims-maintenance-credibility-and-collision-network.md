# ADR-0013: HiPIMS 放电维持可信度、余辉/重燃诊断、离线 Cu 亚稳态耦合与严格同时间文献协议（Phase 11）

日期：2027-01-01。状态：已采纳。

## 背景

Phase 10 审查发现五个必须整改的问题：

1. Cu 约化网络有效温度范围被错误扩展为 0.05–15 eV，而发表拟合有效域为 Te=1–7 eV；
2. 放电维持判断只看局部是否有电流/是否被裁剪，imposed 模式下供流不足可能被标成有效放电；
3. Phase 10 验证脚本 SEE 诊断采样索引偏移，导致时间与金属离子份额不对应；
4. 文献对照仅要求完成计算/峰值量级即可 PASS，未在同一时间比较多个观测量；
5. CLI/Workbench 未同步 Phase 10 新增的电流闭合与功率沉积模式。

同时需要推进：脉冲间电子损失/残余等离子体/亚稳态/电离种子/磁约束机制；Cu 亚稳态动态耦合、弹性散射、Ar* 淬灭、Al 冷却过程；严格同时间文献基准；软件端到端可信度传播。

## 决策

1. **有效域与维持判据修正**
   - Cu 约化数据集 applicability 改为 `[1.0,7.0]` eV，0.05–15 eV 仅数值网格/外推；与 Ar 数据集交集 `[1.0,5.0]` eV 作为组合有效域。
   - 维持判据改为 `min(I_Bohm_supply/I_input) >= 1-1e-6`（活性阶段），独立于电流闭合裁剪；imposed 供流不足加 `current_supply_limited` 与 `imposed_current_exceeds_bohm_supply_not_clipped`，不判维持。
   - 增加 active/high/main/afterglow 相位统计、`physical_validity_status`、`credible_for_main/active/full_period_analysis`、`device_validation_eligible=False`；主/活性/全周期可信度分别要求对应相位速率有效且供流维持且非物理事件未触发。

2. **余辉与重燃诊断**
   - 在 `solve_periodic_hipims` 的稠密周期轨迹上直接计算关断期时间份额、脉冲末端/最低/残留 Te 与 ne、密度保留与电子损失、重燃时间（Te 回到 1 eV）与密度恢复、积分电离源/电子损失/壁损失/靶损失粒子预算。
   - 不修改密度下限/Te 下限或加热系数制造收敛；无法维持的状态以标志与定量预算显式报告。

3. **Cu 亚稳态离线动态耦合与碰撞网络审计**
   - 新增 `data/cu_network.py::simulate_reduced_cu_metastables_periodic`：基于 Gudmundsson 2022 Table 1 冷电子拟合、Bogaerts 1998 能级能量、辐射衰变与本地重粒子表，驱动 `[2D5/2, 2D3/2, 2P]/ground` 周期 ODE；基态固定、Cu⁺ 为汇；周期边界迭代至收敛；不含弹性动量转移，不反耦合 10 态 IRM。
   - 新增 `data/collision_network_audit.py`：显式分离 10 态 IRM 已含通道、离线诊断通道与缺失/阻塞通道（Cu 弹性、Cu 重粒子耦合、Al 弹性/电荷交换/亚稳态、Ar* 猝灭）；不伪造任何速率。

4. **严格同时间文献协议（v0.4）**
   - 新增公开 manifest `ar_al_cu_literature_hipims_benchmarks_v0.4.json`；在数字化波形电流最大时刻（Al 50 µs、Cu 40 µs）同时比较 Te、ne、metal_ion_fraction、argon_depletion_fraction；所有观测量落入显式窗口才 PASS，否则 `NOT_MATCHED` 并列出失败项；`completion_alone_pass=False`。
   - 不可比项（FPWR、Cu²⁺、双电子群）显式记录不评分。Phase 10 两项文献检查按此协议改判 FAIL/NOT_MATCHED 并保留证据；不调参掩盖。

5. **接口与软件闭合**
   - CLI `hipims-periodic` 与 `DeviceConfig` 增加 `current_closure`、`power_deposition_model`、`fast_secondary_recapture_fraction`、`fast_secondary_bulk_fraction`，含默认、roundtrip 与非法组合校验；Workbench 增加选择器/输入与可信度诊断展示。
   - PlasmaState 导出与 ArSpec CR 请求传播 `discharge_credibility`、`status_flags`、`physical_validity_status`、各相位可信度与 `device_validation_eligible=False`；ArSpec 警告包含可信度标志；不引入 ArSpecTwin 导入/运行时依赖。

## 后果

- Cu Case I 560 Hz 真实电流在 bohm_limited 下收敛但供流不足（峰值供给约 4.63 A vs 输入 20.59 A，活性最小维持比 0.184），物理有效域失败且余辉 Te 低于 1 eV，明确不是维持放电；imposed 同样诊断供流不足。
- 0.15× 电流缩放周期算例成为模型范围主电流相位可信案例（主相位 100% 速率有效、供流满足），但全周期仍不可信；未调整密度下限/加热系数。
- 严格协议下 Al 与 Cu 文献工况均 `NOT_MATCHED`；这是当前两区 0D IRM、缺冷却/弹性/重粒子通道与未标定功率参数的诚实结果，不能宣称文献复现或器件验证。
- Cu 动态亚稳态为离线单向诊断，不能作为 10 态 IRM 状态；Cu 弹性、Al 完整碰撞/冷却与 Ar* 猝灭仍是后续阻塞项。
- 器件级物理验证保持 BLOCKED。
