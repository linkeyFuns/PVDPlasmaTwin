# ADR-0010: Ground-referenced plasma potential, ADF04 Maxwellian excitation path and experimental SEE anchors (Phase 8)

日期：2026-12-31。状态：已采纳。

## 背景

Phase 7 交付后审查发现：`E_i = |V| - V_p` 在靶电势与等离子体势都以地为参考时符号错误（−350 V 靶、+20 V 等离子体对应 370 eV，而非 330 eV）；Al/Cu 电子碰撞激发未进入能量平衡；Cu Ar⁺ SEE 仍为通用金属常数；HiPIMS 文献基准与统计字段语义需要补强。

## 决策

1. **电势与能量**
   - `voltage_V` 为靶对地有符号电势（溅射靶 `voltage_V < 0`），`plasma_potential_V >= 0` 为对地等离子体势。
   - `E_i = max(0, V_p - V_target)`（负靶偏压下即 `|V_target|+V_p`）；活性正电流拒绝正靶偏压与负 `V_p`。
   - IRM 功率恒等式改为 `P_ion_target + P_see_sheath = P_elec + P_plasma_pot`，其中 `P_elec=|V_target|I`、`P_plasma_pot=V_p I`、`P_sheath_total=I E_i`；`P_abs<=P_elec` 保持。
   - 该约定是显式物理边界，不把等离子体势贡献静默并入 `|V|`。

2. **ADF04 直接 Maxwell 速率路径**
   - `RateProcess` 新增 `rate_model="maxwellian_table"`（仅非弹性过程），携带 `maxwellian_temperature_eV`、`maxwellian_rate_m3_s`、`maxwellian_energy_loss_eV`；`energy_loss_rule="temperature_table"`。
   - 与能量分辨截面+EEDF 积分路径保持独立：ADF04 的 `Υ(T)` 经 Maxwell 速率公式转为 `q(T)`，不反演伪造截面表；`rate_coefficient_from_eedf` 对表路径明确拒绝。
   - OPEN-ADAS 原始文件/派生完整表仅存 `data_local/`（个人研究使用、不可再分发），公开仓库只保留解析器、来源/哈希/许可元数据。

3. **金属激发进入能量方程**
   - 当金属速率数据集含 `<element>_excitation_lumped`（或靶显式 `excitation_process_id`）时，`ArMetalGlobalModel` 与 `HipimsIrmModel` 将 `e n_e n_M k_exc(T) E_exc(T)` 加入电子能量损失；无该过程保持旧结果。
   - 局部 Al/Cu 组合数据集 `ar_metal_{al,cu}_real_20261231` 将 ALADDIN 电离截面与 ADF04 激发合并（多来源、本地许可）；Phase 7 基础 5 数据集保持不变，扩展数据集单列于摄取报告 `extension_datasets`。

4. **实验 SEE 锚点**
   - `MetalTarget` 新增 `see_model="table"`、`see_table_energy_eV`、`see_table_yield`；锚点间线性插值、端点外截断，明确是有限域近似。
   - 公开新增 CC BY 4.0 manifest `ar_cu_buschhaus2022_see_target_v0.1.json`（Buschhaus 2022，DOI `10.1088/1361-6595/ac4c4c`），包含清洁 Cu 的 0.04（<300 eV）与 0.07（800 eV）锚点，以及 Gudmundsson 2020 Table 1 的 Cu 溅射拟合；`source_class="experimental"`。
   - 氧化/空气暴露 Cu 的 0.2/0.4@800 eV 仅记录为敏感性上界；Al SEE（Marcak 2015，闭源）不编造，保持阻塞。

5. **文献 HiPIMS 基准**
   - 公开 manifest `ar_al_cu_literature_hipims_benchmarks_v0.1.json` 分别记录 Raadu 2011 / Gudmundsson 2022 可确认摘要条件与假设代理参数，`scope="literature_condition_proxy_not_full_waveform_validation"`。
   - 代理结果只作为可复现模型对比/收敛与趋势检查，不声称完整波形复现或实验验证；未能收敛的 Cu IRM 含激发工况明确记录为限制。

6. **统计语义**
   - 电离数据集比较中的 `max_over_min_ratio` 与 `spread_relative=(max-min)/min` 分开命名、分开报告，避免把 149% 相对差误写为 1.49 比值。

## 后果

- Phase 1–7 默认 `V_p=0` 的数值基准不变；显式 `V_p>0` 的测试结果按 370/620 eV 更新，并同步文档、能力声明与验证脚本。
- 含真实金属激发的 DCMS 结果显著改变（Cu 金属离子份额升高、电子密度下降），应视为模型/数据敏感性，而非实验验证；所有状态仍为 `mixed_synthetic_external_sources` 或更低，`validated_domain=null`。
- 器件级验证、Al SEE、Ar* 速率、完整 HiPIMS 波形仍为显式阻塞；后续获得可访问全文/许可数据后再建立完整基准。
