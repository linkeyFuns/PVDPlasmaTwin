# Phase 4 验证与闸门（Berg 反应溅射迁移与双向耦合）

更新：2026-12-30。**总体状态：Phase 4 在合成基准范围内完成；G4 状态 `PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`。** 结果：[results/phase4_report.md](../results/phase4_report.md)、[results/phase4_validation_summary.json](../results/phase4_validation_summary.json)。运行：`python scripts/run_phase4_validation.py`（约 9 s）。

> 范围：legacy PVDStateLab Berg 核心迁移与回归；合成 Ar–N₂–Al (AlN, z=1) 表面参数迟滞/工艺窗口；稳态 PlasmaState↔Berg 双向耦合；N₂ 降阶化学边界。未使用真实 Al–N₂/AlN 表面数据，未进行真实反应溅射装置验证；legacy O₂ 案例仅用于迁移回归。PlasmaState v0.1 schema 不变（ADR-0006）。

## 1. G4 验收检查（脚本 8/8 PASS）

| ID | 内容 | 实测关键值 | 判据/证据 |
|---|---|---|---|
| P4-LEGACY-01 | 迁移 Berg 核心复现 legacy O₂ z=2 折叠、根、动态、守恒与 200 s 双向扫描 | 折叠/根/扫描最大相对/绝对差 0；Q_mid 三根稳定与覆盖率一致；动态阶跃终态误差 0、累计守恒闭合 `2.17e-14` | 折叠 <1e-9；根 θ <1e-8；动态 <1e-6；闭合 <1e-10；扫描差 <1e-6 sccm；`tables/legacy_regression_reference.json`、`legacy_regression_check.json` |
| P4-BERG-01 | 合成 Ar–N₂–Al (AlN) 迟滞、折叠、稳定性与泵速趋势 | Q_lower=0.6634、Q_upper=0.9499 sccm、宽度 0.2864 sccm；Q=0.80 sccm 三根 θ_t=0.300/0.726/0.946，稳定=[T,F,T]；稳定/不稳定与 dQ/dp 一致率 >98%；抽速 7.5→15→30 L/s 宽度 0.390→0.286→0.160 sccm；气量平衡 <1e-12 | `tables/n2_hysteresis_metrics.json`、`n2_process_window.csv`、`n2_parameter_influence.csv`、`figures/phase4_n2_hysteresis.png` |
| P4-N2-01 | N₂/AlN 化学计量与降阶边界 | z=1，0.5 N₂/位点（1 N/位点）；气相分子平衡 `1.96e-16`；靶 N 原子消耗=化合物溅射释放（相对误差 0）；释放恒等式误差 0；`case_info.status=synthetic`，未解析物种列表明确 | `tables/n2_chemistry_boundary.json` |
| P4-COUPLING-01 | PlasmaState↔Berg 双向耦合收敛与反馈 | V=-350 V, I=0.32 A, η=0.7, 靶 80 cm², Q_N2=0.80 sccm, low_p：4 次迭代收敛，残余 `5.43e-7`；θ_t=0.270、θ_s=0.442（transition），p_RG=`1.142e-3 Pa`；金属产额反馈 0.760、SEE 反馈 0.919；放电 Te=2.505 eV、ne=`1.505e17 m⁻³`、金属离子份额 0.0439；耦合状态 provenance/applicability 完整并验证 | `tables/coupling_iterations.csv`、`coupling_summary.json`、`figures/phase4_coupling_convergence.png`、`states/ar_al_coupled_berg_n2.json` |
| P4-CONSERVATION-01 | 耦合态等离子体与表面守恒/恒等式 | 等离子体最大缩放闭合 `8.43e-17`，稳态相对残差 `<1e-14`；Berg 最大平衡 `3.21e-16`；反馈因子=相对沉积通量、有效金属产额恒等式、Mode B 功率恒等式相对误差均 <1e-12；耦合残余 5.4e-7 | `tables/conservation_check_phase4.json` |
| P4-BOUNDARY-01 | PlasmaState 提取离子通量/能量/稀薄化并驱动表面响应 | 单区耦合状态：flux 重建=模型靶通量（<1e-9），E=350 eV，rarefaction=1；Phase 3 双区 201 点状态：通量加权 E=589.8 eV、平均离子通量 `8.346e20 m⁻² s⁻¹`（峰值比 0.080）、有效稀薄化 0.621（范围 0.48–0.80）；Time-averaged 边界驱动 Berg 响应守恒 `1.1e-16` | `tables/boundary_inputs_comparison.csv`、`phase3_boundary_inputs_timeseries.csv`、`phase3_surface_response.json`、`figures/phase4_boundary_inputs.png` |
| P4-INVERSION-01 | Legacy 反演回归与 OES-only 不可辨识 | 3 参数拟合秩 3/3、条件数 20.14、reduced χ²=0.918、相对真值最大误差 0.48%、与 legacy 最大相对差 `6.28e-7`；验证 RMSE/σ=0.9872（legacy 0.9872）；OES-only：实用秩 1/2、不可辨识、相关 −1、条件数 inf、p*=`0.006189 Pa` 与 legacy 相同、两起点一致、95% 区间 [0.05,0.50] 上下无界、轮廓 max Δχ²=0.0113 | `tables/inversion_fit_parameters.csv`、`inversion_summary.json`、`oes_benchmark_profile.csv` |
| P4-FINITE-01 | 有限域登记 | 6 个验证域 + 8 项排除，均含条件/证据/说明 | `tables/phase4_finite_domain_registry.csv` |

## 2. 复跑

```bash
python -m pytest -q
python scripts/run_phase4_validation.py
python -m pvdplasmatwin.cli berg-branch --case al_n2_synthetic --flow-sccm 0.8
python -m pvdplasmatwin.cli berg-coupled --state-out out/coupled_berg.json
python -m pvdplasmatwin.cli validate-state out/coupled_berg.json
```

本机（2026-12-30，Python 3.13）：`run_phase4_validation.py` 8/8 PASS，约 8.9 s。CI 运行 Phase 1/2/3/4 验证脚本与 CLI smoke（含 `berg-coupled`）。

## 3. 有限域登记摘要（6 域 + 8 排除）

**验证域**：D1 legacy Berg O₂ 迁移回归；D2 合成 Ar–N₂–Al (AlN, z=1) 迟滞/工艺窗口；D3 稳态 PlasmaState↔Berg 双向耦合；D4 PlasmaState 边界提取（Phase 2 单区 + Phase 3 双区周期状态有效降阶）；D5 legacy 合成反演与 OES-only 基准；D6 耦合态有效性/稳定性窗口（Te=2.5 eV 在合成 [1,5] eV 内、稳定、守恒）。

**明确排除**：E1 真实 Al–N₂/AlN 表面参数（粘附、产额、SEE 比、位点密度、动力学）；E2 真实反应溅射装置/迟滞测量/闭环；E3 详细 N/N₂ 等离子体化学、N₂⁺/N⁺、振动/电子激发态、N₂ CR/光谱；E4 空间/2D/3D、表面扩散、离子注入/敲出、亚表面成分、靶再沉积、化合物层厚度；E5 脉冲分辨表面耦合（Phase 3 状态降阶为通量加权有效边界）；E6 其他化学计量/混合气体/其他靶材；E7 无靶闭合 provenance/波形且未显式提供边界的任意 PlasmaState（直接报错，不静默回退）；E8 金属 CR/光谱、ArSpecTwin 耦合与 Phase 5 数据同化。

## 4. 开放项（不阻塞合成范围 G4）

1. 真实 Al–N₂/AlN 粘附系数、溅射产额、SEE 比、位点密度与表面动力学未获取；N₂/AlN 参数为合成有效值；legacy O₂ 仅为迁移回归。
2. 无真实装置验证；需要真实反应溅射迟滞/工艺曲线与独立观测。
3. 降阶 N₂ 分子化学边界需在后续任务中扩展（N/N₂⁺/N⁺、振动/电子态、N₂ CR 另立任务）。
4. 稳态耦合/脉冲平均边界；脉冲分辨表面覆盖与反馈留待后续；`PlasmaState v0.1` 无 N/N₂ 字段（schema 不变，ADR-0006）。
5. Phase 5（模式 C 数据同化/AI）尚未启动，需用户明确确认；金属 CR/光谱另立任务。

**G4 判定**：Berg 模块迁入 `surface/`、双向耦合收敛与守恒、legacy 守恒/折叠/反演回归、Ar–N₂ 降阶化学来源与边界均完成 → **`PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`**（合成基准范围）；进入 Phase 5 前需用户明确确认。
