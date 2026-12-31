# Phase 9 物理可信度收敛、金属碰撞能量损失与 Cu-HiPIMS 求解诊断

更新：2026-12-31。相关：[validation_phase9.md](validation_phase9.md)、[results/phase9_report.md](../results/phase9_report.md)、[ADR-0011](decisions/ADR-0011-phase9-power-closure-energy-loss-and-cu-hipims-diagnostics.md)、[THIRD_PARTY_DATA.md](../THIRD_PARTY_DATA.md)。

> **范围声明**：本轮以“物理正确性、可复现失败诊断与数据边界收敛”为主，不扩大外围功能，不通过回退旧数据掩盖 Cu-HiPIMS 未闭合并问题。器件级/实验物理验证仍 **BLOCKED**；文献条件尝试仍不是完整波形/几何复现。

## 1. 低靶电压功率闭合修复（P9-POWER-01）

Phase 8 的 `P_ion + P_see = P_elec + P_plasma_pot` 把等离子体势能量当成额外电源：在 Cu 实验 SEE 靶、`V_target=-0.1 V`、`V_plasma=+20 V`、`I=1 A` 时可得到 `P_abs=0.541 W > P_elec=0.1 W`。本轮不再简单截断，而是拆分外电源通道与内部势能交换：

- `P_elec = |V_target| I`
- `P_ion_target_ext = |V_target| I_i`，`P_see_sheath_ext = |V_target| I_se`，且 `P_ion_target_ext + P_see_sheath_ext = P_elec`
- `P_plasma_pot = V_plasma I = P_plasma_pot_ion + P_plasma_pot_see` 仅作内部势能交换
- 物理动能：`P_ion_target = P_ion_target_ext + P_plasma_pot_ion`，`P_see_sheath = P_see_sheath_ext + P_plasma_pot_see`
- 电子加热只使用外电源 SEE 通道：`P_see_e = η_see P_see_sheath_ext`，`P_other_e = η_other (P_elec - P_see_sheath_ext)`，因此严格有 `0 ≤ P_abs ≤ P_elec`
- `V_plasma=0` 时严格退化为 Phase 8 及更早公式，已有 `V_p=0` 数值基准不变。

历史低电压案例修复后：`P_abs=0.0123 W`、`P_elec=0.1 W`，12 个低电压/高 `V_p` 网格点全部满足 `0≤P_abs≤P_elec` 与两条功率恒等式。

## 2. 金属碰撞能量损失独立基准（P9-ENERGYLOSS-01）

按如下定义计算单位金属电离碰撞能损，并用独立重算核验（相对差 `0.0`）：

`ε_c(T_e) = E_iz + (Σ_j k_exc,j E_exc,j + k_el E_el) / k_iz`

当前 Al/Cu 金属数据集仅有电离与 ADF04 集总激发，**缺少金属弹性动量转移**，故 `k_el E_el=0` 并在表中显式标注 `metal_elastic_included=false`。

| Te (eV) | Al ε_c (eV) | Cu ε_c (eV) | Al k_exc/k_iz | Cu k_exc/k_iz |
|---:|---:|---:|---:|---:|
| 1 | 174.8 | 4586.7 | 42.3 | 1312.4 |
| 2 | 49.6 | 420.0 | 10.7 | 116.1 |
| 3 | 29.3 | 175.8 | 5.7 | 46.8 |
| 5 | 18.2 | 80.8 | 3.0 | 20.2 |

这解释了 Phase 8 中 Cu 等离子体剧烈变化：在 ALADDIN 电离速率较低、ADF04 7 能级激发速率高的情况下，Cu 每电离一次伴随约 176 eV（Te=3 eV）非弹性能量损失，电子能量被强烈消耗，DCMS 电子密度下降一个数量级。**这不是已证明的物理正确结果，而是需要与独立文献曲线核对的模型敏感性**。

**Cu 数据缺口**：`ls#cu0.dat` 仅含 3d10 4s/4p/5s/4d/5p/5d/4f 等 7 个 LS 能级，缺少 Gudmundsson 2022 使用的 3d9 4s2 亚稳态激发（阈值约 1.39/1.64 eV）；弹性/电荷交换也缺失。Gudmundsson 2022 全文/图 1 在本环境仍无法机器读取（出版社/仓库限制），因此图 1 数值对照未完成，作为后续阻塞记录，不用推测值填充。

## 3. Cu-HiPIMS 真实周期求解诊断（P9-CUHIPIMS-01）

`scripts/run_phase8_validation.py` 中硬编码 `cu_irm_periodic_with_excitation_converged=False` 已移除；Phase 8/9 验证均实际调用 `solve_periodic_hipims` 并记录异常类型、消息与失败周期。`irm_solver.py` 在集成异常中加入 `period i/max` 定位信息，且 IRM 速率表缓存键补入 Maxwell 表内容，避免不同激发缩放复用旧缓存。

全量 Cu 周期求解（NIFS/IEEJ Ar + ALADDIN Cu 电离 + ADF04 Cu 激发 + Buschhaus 2022 实验 Cu SEE；−600 V、10 A、0.5 Pa、100 µs、1 ms 周期）：

- 初始态 `standard`（ne=1e18, Te=3 eV）BDF：`period 1/12` 集成失败（步长小于浮点间距）；
- `high_density_cool`（1e19, 2 eV）BDF：`period 2/12` 同类失败；
- `low_density_cool`（1e18, 1.5 eV）BDF：`period 1/12` 同类失败；
- `Radau`：`period 1/8` 状态非有限值失败；`LSODA`：`period 1/8` 状态超出物理域（基态 Ar/电子能量密度非正）。

激发缩放连续延拓（−600 V、10 A、BDF、最多 12/20 周期）：

- 使用 **实验 Cu SEE 靶**： excitation scale = 0, 0.25, 0.5, 0.75, 1.0 均未收敛/集成失败（实验 SEE 较低时单独就难以维持周期解）；
- 使用 **文献 Cu SEE 拟合** 隔离激发效应：scale=0 时 15 周期收敛（峰值 Te_IR=2.69 eV、ne_IR=1.75×10¹⁹ m⁻³）；scale=0.1/0.3/0.5 在 20 周期内未收敛（末周期最大 log 状态变化 4.5×10⁻³–1.0×10⁻²）；scale=0.7/1.0 分别在 period 10/20、period 2/20 集成失败。说明 ADF04 集总激发导致强冷却/刚性，是当前 Cu 周期解不闭合的直接数值—物理耦合因素，而不是单个回退参数问题。

初始态诊断（Te_IR=3 eV，ne=1e18）：`p_inelastic_ir=1.39×10⁵ W/m³`、`p_wall_ir=5.67×10⁴ W/m³`、Cu 激发速率 `2.39×10⁻¹³ m³/s`，显示激发非弹性损失占主导。完整结果表：`results/phase9/tables/cu_hipims_*.csv`。

## 4. Ar* 亚稳态理论数据（P9-ARSTAR-01）

新增公开理论数据集 `ar_star_stepwise_beb_v0.1`（`origin=external`、`source_class=theoretical`、`redistributable=true`）：

- 来源：M. A. Ali, P. M. Stone, *Int. J. Mass Spectrom.* **271** (2008) 51–57, DOI `10.1016/j.ijms.2007.10.006`，表 4 的 Ar 3p5 4s 3P2 轨道 B/U/N/m 参数与 BEB 公式（Eq. 3），由 `scripts/build_ar_star_beb_dataset.py` 生成；
- 阈值 4.2113 eV，BEB 截面峰值 `8.88×10⁻²⁰ m²`（约 14.7 eV），Te=3 eV 速率 `3.87×10⁻¹⁴ m³/s`；
- 纯 Ar 可选 `include_excited_pool=True` 与 `stepwise_ionization_process_id="ar_star_stepwise_ionization"` 稳态收敛（残差 `1.33×10⁻¹⁴`）；
- **限制**：这是理论补充而非实验评估数据；Ar* 猝灭仍仅支持显式有效 `star_quench_frequency_per_s` 输入，尚无已获取的可追溯猝灭速率数据集，不伪造。

## 5. Al 实验 SEE 本地数字化（P9-ALSEE-01）

找到大学存档 PDF：`https://ep2.ruhr-uni-bochum.de/files/paper/2015/RSICorbellaSEEC_2.pdf`（Marcak et al. 2015, DOI `10.1063/1.4932309`）。对图 2(c) 清洁 Al Ar+ SEE 曲线按 300 dpi 坐标标定数字化，取 400–1800 eV 锚点（400:0.053, 500:0.078, 600:0.082, 800:0.072, 1000:0.067, 1200:0.072, 1400:0.085, 1600:0.112, 1800:0.131）；论文声明误差约 25%；Ei<250 eV 因大振荡/未研究被排除（200 eV 点仅记录于 metadata 说明，不用于模型）。

因 AIP 版权与无再分发许可，**PDF 与数字化点仅保存在 gitignored `data_local/sources/marcak2015_al_see/` 与本地 target manifest**，公开仓库只含来源元数据/哈希/摄取脚本；`scripts/ingest_local_physical_data.py` 可在本地重建 `ar_al_marcak2015_see_target_v0.1`。本地 DCMS Al 收敛：Te=2.518 eV、ne=7.64×10¹⁷ m⁻³，能量闭合一致性通过。该数据为 Ar+→Al 清洁表面近似，不是 Al2O3 表面。

## 6. SEE 入射离子种类区分（P9-SEE-01）

`MetalTarget` 现在区分 `see_projectile_species`（默认 Ar+）与自离子：

- `secondary_electron_yield(E, projectile_species)` 对 Ar+ 返回锚点/拟合值；对自离子使用显式 `self_see_yield_ratio`（若提供）；
- `effective_secondary_electron_yield(E, metal_ion_fraction)` 返回成分加权 γ 与 `self_ion_see_assumption`；未提供自离子 SEE 比例时明确标记 `self_ion_see_assumed_equal_to_Ar_plus_unverified`，不静默假设；
- IRM `electrical_terms(..., metal_ion_fraction=...)` 使用成分加权 γ 计算 `Γ_t = I/[eA_t(1+γ_eff)]` 与功率分配；DCMS 操作点提供 `metal_ion_fraction_for_see` 参数并保留默认 Ar+ 条件。
- 目前 Buschhaus 2022 与 Marcak 2015 都只测 Ar+；Cu+→Cu、Al+→Al SEE 无实测数据，默认等产额仅作显式标记，需用户提供实验/理论比例覆盖。

## 7. 统一数据状态（P9-DATA-01）

`data_requirement_registry_v0.1.json` 为全部 27 项加入统一 `current_status` 与 `status_history`（保留 `phase7_status` 及 `phase8_status*` 历史字段）；`requirements.py` 新增 `current_status_counts` 并保留 `phase7_status_counts` 兼容旧验证脚本；UI 数据页显示 `current_status`。当前统计：

- `acquired_callable=9`
- `partially_acquired_callable=5`（Al/Cu 激发、Cu SEE、Al SEE 本地数字化、文献代理基准）
- `theoretically_supplemented=7`
- `no_reliable_data=6`
- `source_found_license_pending=0`
- 合计 27；Phase 7 历史统计保持 `9/2/6/10` 不变。

## 8. 文献条件尝试与局限

Phase 9 新增 `ar_al_cu_literature_hipims_benchmarks_v0.2.json`，把审查给出的原文条件（Raadu 2011：15 cm 靶、100 µs、100 A、−800 V、50 Hz；Gudmundsson 2022：Cu、约 0.5 Pa、0.9 A/cm²）与实际可确认字段分开记录，并实际运行：

- Al 上报条件尝试（100 A/−800 V/50 Hz，未解析 IR 几何/实测波形）：period 2/8 集成失败；
- Cu 上报条件尝试（0.9 A/cm²，合成梯形波形）：period 1/8 集成失败。

两例均记录为 `reported_condition_attempt_with_unresolved_geometry_and_waveform`，不声称复现文献工况。要完成真正同条件比较，仍需原文 IR 几何、实测 V(t)/I(t) 波形、功率耦合参数及可机器读取的文献结果曲线；当前只有代理案例（`v0.1` 的 10 A/−600 V 降尺度代理不应当作 Raadu 复现）。

## 9. 可复现命令

```bash
python scripts/ingest_local_physical_data.py
python scripts/build_ar_star_beb_dataset.py   # 如重建公开理论 BEB 数据
python scripts/run_phase9_validation.py --require-local-data
python -m pytest -q
```

公开 CI 无本地受限/数字化数据时，Phase 9 脚本仅执行公共接口检查（P0/数据状态/BEB/SEE 公开部分）；本机结果写入 `results/phase9/`，不提交 `data_local/`。
