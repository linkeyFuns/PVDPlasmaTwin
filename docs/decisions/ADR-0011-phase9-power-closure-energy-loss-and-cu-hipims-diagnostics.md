# ADR-0011: External/plasma-potential power separation, energy-loss benchmark, theoretical Ar* BEB data and Cu-HiPIMS failure diagnostics (Phase 9)

日期：2026-12-31。状态：已采纳。

## 背景

Phase 8 审查指出：

1. 低靶电压/高等离子体势下 `P_abs > P_elec`（Cu 实验 SEE 靶在 −0.1 V/+20 V/1 A 时 0.541 W > 0.1 W），说明原功率拆分把等离子体势内部交换当作外部电源；
2. Cu 激发引入后电子密度下降 >95%，周期解未闭合；Phase 8 验证中 `cu_irm_periodic_with_excitation_converged=False` 是硬编码而非求解器结果；
3. Cu ADF04 数据缺低能亚稳态，缺少独立碰撞能量损失基准；
4. 二次电子发射未区分 Ar+ 与自离子；
5. 数据需求状态按 Phase 拆分，统计与 UI 未统一；
6. Al SEE 与 Ar* 理论数据存在可访问来源但未接入；文献工况代理与原文条件差距未显式区分。

## 决策

1. **外部/内部功率拆分**
   - `P_elec=|V_target|I` 仅分解为 `P_ion_target_ext + P_see_sheath_ext`（按 `1/(1+γ)` 与 `γ/(1+γ)`）。
   - `P_plasma_pot=V_plasma I` 分解为 `P_plasma_pot_ion + P_plasma_pot_see`，仅作内部势能交换；物理动能 `P_ion_target/P_see_sheath` 仍包含该部分并保持 `P_ion+P_see=P_elec+P_plasma_pot`。
   - 电子加热仅使用外电源 SEE 通道：`P_see_e=η_see P_see_sheath_ext`、`P_other_e=η_other(P_elec-P_see_sheath_ext)`，从公式上保证 `0≤P_abs≤P_elec`；`V_plasma=0` 精确退化旧公式。
   - `hipims_electrical_consistency` 增加外部功率分解残差检查。

2. **独立碰撞能量损失基准**
   - 新增 `ArMetalGlobalModel.collisional_energy_loss_per_ionization(Te)`：`ε_c=E_iz+(k_exc E_exc+k_el E_el)/k_iz`；独立脚本重算验证。
   - 明确 Al/Cu 缺金属弹性动量转移；Cu ADF04 7 能级缺 1.39/1.64 eV 3d9 4s2 亚稳态通道，记录为模型敏感性/数据缺口，不用填补值调参掩盖。

3. **Ar* 理论数据**
   - 公开数据集 `ar_star_stepwise_beb_v0.1`（`source_class=theoretical`，`redistributable=true`）由 Ali & Stone 2008 Table 4 的 B/U/N/m 与 BEB Eq.(3) 生成；不包含猝灭速率。
   - 纯 Ar 可选 Ar* 池用显式 `star_quench_frequency_per_s` 闭合；不伪称完整 Ar* 化学。

4. **Al 实验 SEE 本地数字化**
   - 从大学存档 Marcak 2015 PDF Fig.2(c) 数字化清洁 Al 400–1800 eV 锚点（~25% 误差、Ei<250 eV 排除）；因 AIP 版权/无再分发许可，仅本地 `data_local/` 保存 PDF、数字化 JSON 与 target manifest；公开仓库只留元数据/哈希/重建脚本。

5. **SEE 入射离子种类**
   - `MetalTarget` 新增 `see_projectile_species`、`self_see_yield_ratio`、`self_see_note` 与 `effective_secondary_electron_yield(E, metal_ion_fraction)`；未提供自离子比例时返回 Ar+ 值并标记 `self_ion_see_assumed_equal_to_Ar_plus_unverified`，不静默等产额。
   - IRM `electrical_terms(..., metal_ion_fraction=...)` 用成分加权 γ；DCMS 操作点支持 `metal_ion_fraction_for_see`；现有实验仅 Ar+，自离子数据仍缺。

6. **Cu-HiPIMS 求解诊断**
   - `solve_periodic_hipims` 集成异常加 `period i/max` 信息；IRM 速率表缓存键加入 Maxwell 表内容和，避免延拓缩放复用旧缓存。
   - Phase 8/9 验证均实际调用求解器记录状态/错误；增加 3 初始态、Radau/LSODA 对比、实验 SEE 与文献 SEE 两套激发缩放连续延拓。
   - 不承诺 Cu 全量新数据周期解收敛；在获得更完整 Cu 激发/SEE 与求解诊断前保持 `NOT_CONVERGED`。

7. **统一数据状态与文献条件尝试**
   - 27 项需求新增 `current_status` 与 `status_history`，保留 `phase7_status`/`phase8_status*`；summary 新增 `current_status_counts`；UI/CLI 使用统一当前字段。
   - 新增 `ar_al_cu_literature_hipims_benchmarks_v0.2.json` 记录 Raadu 2011/Gudmundsson 2022 上报条件与实际尝试，未解析几何/波形显式列出；尝试结果作为失败日志记录，不声称复现文献工况。

## 后果

- Phase 8 及以前 `Vp=0` 数值基准不变；非零 Vp 低电压工况功率不再超额；所有新失败/不收敛结果保留在 `results/phase9/`。
- Cu 电子密度大幅下降被定位为当前 ADF04 集总激发/缺失通道下的强冷却敏感性，需文献 ε_c 曲线与更完整低能级数据验证，而非调参修复。
- 器件级验证、完整文献波形/几何、Cu+/Al+ 自离子 SEE、Ar* 猝灭仍为显式阻塞。
