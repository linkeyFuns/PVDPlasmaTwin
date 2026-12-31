# Phase 9 验证与验收（物理可信度收敛与 Cu-HiPIMS 诊断）

更新：2026-12-31。**总体状态**：P0 功率闭合、独立能量损失基准、理论 Ar* 数据、本地 Al SEE 与 Cu-HiPIMS 可复现失败诊断的**模块/数值/代理范围通过**；**器件级/实验物理验证仍 BLOCKED**，Cu-HiPIMS 新数据组合周期解**未闭合**且已完整记录，不通过回退旧数据掩盖。

Gate（本地数据模式）：`PASS_FOR_PHASE9_MODULE_CREDIBILITY_AND_DIAGNOSTIC_SCOPE_DEVICE_VALIDATION_BLOCKED`。结果：[results/phase9_report.md](../results/phase9_report.md)、[results/phase9/phase9_validation_summary.json](../results/phase9/phase9_validation_summary.json)。复跑：

```bash
python scripts/ingest_local_physical_data.py
python scripts/run_phase9_validation.py --require-local-data
```

## 1. 验收检查（本地完整模式 8/8 PASS）

| ID | 类型 | 内容 | 关键实测 | 判据/证据 |
|---|---|---|---|---|
| P9-POWER-01 | 数值物理一致性 | 低靶电压功率闭合与外部/势能拆分 | 历史 `V=-0.1 V, Vp=20 V, I=1 A`、Cu 实验 SEE：`P_elec=0.1 W`、`P_abs=0.01231 W`；12 个低电压/高 Vp 网格点全部 `0≤P_abs≤P_elec`，`P_ion_ext+P_see_ext=P_elec`，`P_ion+P_see=P_elec+P_plasma_pot` | `results/phase9/tables/power_closure_low_voltage_grid.csv` |
| P9-DATA-01 | 数据治理 | 统一 `current_status` + 历史字段 | 27 项全部有 current_status/status_history；当前计数 `acquired=9, partially_acquired=5, theoretical=7, no_reliable=6, source_found=0`；Phase 7 历史 `acquired=9, source_found=2, theoretical=6, no_reliable=10` 保持不变 | `data_requirement_registry_v0.1.json`、`requirements.py`、UI 数据页 |
| P9-ARSTAR-01 | 理论原子数据 | BEB Ar(3P2) 逐级电离数据集 + 可选 Ar* 池 | 数据集 `source_class=theoretical`；阈值 4.2113 eV，BEB 峰值 `2.83×10⁻²⁰ m²`，Te=3 eV 速率 `1.23×10⁻¹⁴ m³/s`；纯 Ar 池稳态残差 `1.33×10⁻¹⁴`；猝灭为显式假设输入（1000 s⁻¹） | `ar_star_stepwise_beb_v0.1.manifest.json`、`scripts/build_ar_star_beb_dataset.py` |
| P9-SEE-01 | 表面模型一致性 | 入射离子种类区分与自离子假设标记 | Ar+→Cu 200 eV γ=0.04；默认 Cu+ 等产额标记 `self_ion_see_assumed_equal_to_Ar_plus_unverified`；显式 `self_see_yield_ratio=0.5` 在 f_M=0.8 给 200 eV γ=0.024，IRM 使用成分加权 γ 并标记 `explicit_self_ion_see_ratio` | `metal_targets.py`、`irm.py` |
| P9-ENERGYLOSS-01 | 独立物理数据基准 | ε_c(Te) 独立重算与缺失通道审计 | Al ε_c=174.8/49.6/29.3/18.2 eV @1/2/3/5 eV；Cu=4586.7/420.0/175.8/80.8 eV；独立重算相对差 0；Cu 缺 1.39/1.64 eV 3d9 4s2 亚稳态与金属弹性；文献图 1 对照因全文不可访问未完成 | `results/phase9/tables/benchmark_metal_collisional_energy_loss.csv` |
| P9-ALSEE-01 | 实验表面数据（本地） | Marcak 2015 图 2(c) Al SEE 数字化本地接入 | 400 eV γ=0.053、1800 eV γ=0.131；`source_class=experimental`；~25% 误差、Ei<250 eV 排除；Al DCMS 收敛 Te=2.518 eV、ne=7.64×10¹⁷ m⁻³，闭合通过；PDF/点在 data_local，不入库 | `data_local/rates/ar_al_marcak2015_see_target_v0.1.manifest.json`、`local_physical_sources_v0.1.json` |
| P9-CUHIPIMS-01 | 求解器诊断 | 实际 Cu-HiPIMS 周期求解、初始态、方法比较、激发连续延拓 | 全量实验 SEE+ADF04 激发：3 个初始态 BDF 在 period 1–2 集成失败，Radau 非有限值，LSODA 越物理域；文献 SEE 靶连续延拓：scale=0 收敛（15 周期，Te_IR=2.69 eV，ne=1.74×10¹⁹ m⁻³），scale=0.1/0.3/0.5 未收敛，0.7/1.0 集成失败；实验 SEE 靶下 scale 0–1 全部未收敛/失败；所有结果由真实求解器调用产生 | `results/phase9/tables/cu_hipims_periodic_solve_attempts.csv`、`cu_hipims_excitation_continuation*.csv`、`cu_hipims_initial_state_diagnostics.csv` |
| P9-BENCH-REPORTED-01 | 文献条件尝试 | Raadu 2011 上报条件与 Gudmundsson 2022 上报条件实际尝试 | Al 100 A/−800 V/50 Hz 尝试 period 2/8 集成失败；Cu 0.9 A/cm² 尝试 period 1/8 集成失败；明确 unresolved geometry/waveform，不声称复现 | `ar_al_cu_literature_hipims_benchmarks_v0.2.json`、`benchmark_reported_condition_attempts.csv` |

## 2. 验证体制分层

| 体制 | 状态 | 说明 |
|---|---|---|
| 数值与物理一致性 | **PASS** | 低电压功率闭合、SEE 成分加权、统一数据状态 |
| 独立真实数据/理论模块基准 | **PASS** | Al/Cu ε_c 独立重算、BEB Ar* 理论数据、Al 本地实验 SEE 锚点 |
| 文献条件模型尝试 | **ATTEMPT/FAILURE LOGGED** | Raadu 2011/Gudmundsson 2022 上报条件尝试真实运行并失败；不是完整工况复现 |
| Cu-HiPIMS 新数据周期收敛 | **NOT CONVERGED** | 实际求解器失败/不收敛，诊断记录完整；不硬编码、不回退旧数据掩盖 |
| 器件级/实验物理验证 | **BLOCKED（未执行）** | 无完整许可装置几何/波形/诊断数据集 |

## 3. 关键局限与下一轮建议

1. **Cu 激发物理正确性待核**：ADF04 7 能级集总激发导致 ε_c(Te=3 eV)≈176 eV，远高于 Al 的 29 eV，直接解释 Cu 电子密度下降；但 Cu ADF04 缺 1.39/1.64 eV 3d9 4s2 亚稳态通道、缺金属弹性/电荷交换，且未能与 Gudmundsson 2022 图 1 数值曲线核对。下一轮需要获取该论文 Table 2/图 1（合法许可/机构访问）并补充低能级激发数据，再用 ε_c 曲线逐点验证，而不是先调参“修好”密度。
2. **Cu-HiPIMS 求解失败可复现**：全量数据组合在多种初值/方法下失败；文献 SEE 连续延拓显示 excitation scale=0 可收敛、scale≥0.1 不收敛/失败。下一步应针对刚性来源（强激发冷却、Te/密度动态范围）做方程缩放/求解器容差与物理诊断，而不是把 `cu_irm_periodic_with_excitation_converged` 写死或回退旧数据。
3. **文献条件复现不完整**：Raadu 2011 实际几何、波形、功率耦合参数与 Gudmundsson 2022 三组历史工况波形/几何仍缺可机器读取来源；上报条件尝试失败，需机构访问/作者数据或用户提供原文与波形后才能做同条件比较。
4. **SEE 自离子数据缺失**：现有实验仅 Ar+ 入射；Cu+→Cu、Al+→Al SEE 需要新实验/理论或显式用户比例，默认等产额仅作为已标记假设。
5. **Ar* 猝灭缺失**：BEB 仅补逐级电离；猝灭速率仍为显式有效输入，未获取可追溯数据集。
6. **Al SEE 仅本地数字化**：AIP 版权限制导致 PDF/点不入公开仓库；~25% 误差与 Ei<250 eV 低能区限制保留。

## 4. 回归

提交前需通过全量 pytest、ruff、compileall、wheel build，以及 Phase 1–8 验证脚本；Phase 8 的 Cu IRM 收敛标志已改为真实求解器结果。
