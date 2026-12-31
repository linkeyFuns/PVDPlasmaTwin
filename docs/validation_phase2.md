# Phase 2 验证与闸门（Ar–Al/Cu DCMS，模式 B）

更新：2026-12-30。**总体状态：Phase 2 在合成基准范围内完成；G2 状态 `PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`。** 完整结果：[results/phase2_report.md](../results/phase2_report.md)、[results/phase2_validation_summary.json](../results/phase2_validation_summary.json)。运行：`python scripts/run_phase2_validation.py`（约 21 s）。

> 所有验证使用内置**合成** Ar/Cu 速率数据与合成 Al/Cu 靶产额/二次电子产额闭合参数；未使用真实 Al/Cu 原子/材料数据，未进行真实装置定量验证；金属 CR/光谱不在范围。示例性 UQ 标准差不是实验误差。

## 1. G2 验收检查（脚本 8 项全部 PASS）

| ID | 内容 | 实测关键值 | 判据/证据 |
|---|---|---|---|
| P2-DATA-01 | 合成金属速率/靶参数加载、哈希/适用域、`synthetic` 标记；产额/SEE 恒等式 | 数据集 `ar_metal_synthetic_rate_benchmark_v0.1`（sha256 `50de6537…`）；Al/Cu 目标 `origin=synthetic`；`Y(E_th)=0`、`Y(E_ref)=Y_ref` | `tables/metal_data_integrity.json`、`metal_rate_coefficients.csv`、`target_closure_samples.csv` |
| P2-MODEB-01 | 模式 B DC 映射：`P_abs=η|V|I`、`I=e A_t(1+γ)Γ_t`、`E_i=V_p-V_target`（对地参考，`V_target<0`）、`Y`/`γ` 恒等式 | 最大相对误差 0.0 | `<1e-12`；`tables/mode_b_operating_points.csv` |
| P2-CLOSURE-01 | Al/Cu 稳态粒子/金属/Ar 核/能量闭合；PlasmaState 模式 B 导出往返 | Al：Te=2.4850 eV，ne=9.7394e17 m⁻³，金属离子份额 0.0853，最大缩放逐点闭合 1.65e-16；Cu：Te=2.4085 eV，ne=1.9538e18 m⁻³，份额 0.2194，闭合 8.15e-17；求解残差 <1e-14；均稳定且在 Te∈[1,5] eV 适用域 | 缩放闭合 <1e-12；求解残差 <1e-8；电学恒等式 <1e-12；`tables/steady_reference_metal.csv`、`metal_export_summary.json`、`states/ar_al_steady_mode_b.json`、`ar_cu_steady_mode_b.json` |
| P2-STABILITY-01 | 5 态 Jacobian 步长一致性（1e-6 vs 5e-5）与线性稳定性 | 最大相对 Frobenius 差 4.12e-9；最大 Re(λ)=−50.03 s⁻¹ | 差 <1e-5，Re(λ)<0；`tables/jacobian_check_metal.csv` |
| P2-CLOSURE-02 | Al 瞬态（0.1 s，BDF，初始扰动 ±2–3%）累计闭合与稳态一致性 | 最大相对闭合 1.03e-9；末态相对稳态最大偏差 4.78e-7；导出瞬态状态无 EEDF、含 Al/Al+ | 闭合 <1e-8；末态偏差 <1e-5；`tables/transient_closure_metal.json`、`transient_relaxation_timeseries.csv`、`states/ar_al_transient_relaxation.json` |
| P2-SCAN-01 | Al/Cu 模式 B 电压扫描（300–500 V，固定 2 A，各 5 点） | 全部成功/稳定/残差 <1e-8/Te∈[1,5] eV；Al Te 2.462–2.499 eV，Cu Te 2.397–2.432 eV；电学恒等式 <1e-12 | `tables/voltage_scan_al.csv`、`voltage_scan_cu.csv`、`figures/phase2_voltage_scan.png` |
| P2-UQ-01 | 模式 B 局部敏感性与一阶合成 UQ | `∂lnP_abs/∂lnη_abs=1.0`；合成相对不确定度 ne=0.146，Te=0.0159，最大 0.192 | 有限、非负；`tables/uq_sensitivity_al.csv`、`uq_summary_al.csv`、`figures/phase2_uq_sensitivity.png` |
| P2-IDENT-01 | 电学单源不可辨识反例 vs 加入 Te 观测 | 仅电学：秩 1，相关 −1.0，轮廓 max Δcost=7.9e-27，1σ 区间 [0.30,1.00] 无界；简并两对 (0.4,0.477)/(0.9,1.365) 残差 ~0，但 Te 差 0.350 eV、金属离子份额差 0.0878、ne 1.008e18 vs 9.556e17；加 Te：秩 2，条件数 35.3，1σ 下界 0.475 | `tables/identifiability_summary.json`、`identifiability_degenerate_pairs.csv`、`identifiability_profile_*.csv`、`figures/phase2_identifiability_profiles.png` |

## 2. 有限域登记

完整 CSV：`results/phase2/tables/phase2_finite_domain_registry.csv`（6 个域 + 7 项排除）。摘要：

**验证域**：D1 Al 模式 B 稳态（V=-350 V, I=2 A, η=0.7）；D2 Cu 模式 B 稳态（V=-400 V, I=3 A, η=0.7）；D3 Al/Cu 模式 B 电压扫描（300–500 V，2 A）；D4 Al 瞬态弛豫（0.1 s BDF）；D5 DC 模式 B 电学恒等式闭合；D6 电学单源可辨识性/局部 UQ（单工况示例）。

**明确排除**：E1 真实 Al/Cu 截面与靶产额/SEE 数据；E2 真实装置定量验证；E3 波形/脉冲/HiPIMS 与独立二次电子加热/气体稀薄化（Phase 3）；E4 与 Phase 1 有效 Ar* 池组合；E5 金属弹性/激发损失与电荷交换；E6 金属 CR/光谱（另立任务）；E7 靶电流电子份额分解、鞘层与磁控几何（0D 有效闭合，`I_bohm` 仅诊断）。

## 3. 复跑与实测环境

```bash
python -m pytest -q
python scripts/run_phase2_validation.py
python -m pvdplasmatwin.cli metal-steady --target Al --mode B --voltage-V -350 --current-A 2 --efficiency 0.7 --edge-to-center 0.5 --target-edge-to-center 0.92 --gas-exchange-per-s 50 --state-out out/al.json
python -m pvdplasmatwin.cli validate-state out/al.json
```

本机验证（2026-12-30，Python 3.13）：脚本 8/8 PASS，总耗时约 20.9 s；pytest 结果见交付记录/CI。CI 运行 `run_validation.py`（Phase 1）与 `run_phase2_validation.py`（Phase 2）以及金属 CLI smoke。

## 4. 开放项（不阻塞合成范围 G2）

1. **真实 Al/Cu 数据**：许可截面、靶溅射产额与二次电子产额需本地摄取/自定义 `MetalTarget` 并带来源；当前合成数据不可用于真实材料预测。
2. **真实装置验证**：未做；本闸门不声称真实实验验证。
3. **Phase 3（需用户另行确认）**：V(t)/I(t) 波形、HiPIMS IRM、二次电子加热、气体稀薄化、自溅射、靶电流分解。
4. **Phase 5/后续**：多工况/多观测（OES 等）联合反演、全局可辨识性与更完整 UQ；Phase 2 仅给出单工况结构性反例与局部 UQ 骨架。
5. **金属 CR/光学光谱**：另立任务，不修改 ArSpecTwin。

**G2 判定**：Ar–Al/Cu 粒子/能量闭合、模式 B 电学能量一致性、UQ 与电学单源不可辨识反例、有限域表均已完成 → **PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE**（合成基准范围）；进入 Phase 3 前需用户明确确认。
