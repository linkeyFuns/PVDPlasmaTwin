# Phase 5 验证与验收（模式 C 数据同化、UQ、代理模型与工艺窗口）

更新：2026-12-30。**总体状态：Phase 5 在合成基准范围内完成；状态 `PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`。** 结果：[results/phase5_report.md](../results/phase5_report.md)、[results/phase5_validation_summary.json](../results/phase5_validation_summary.json)。运行：`python scripts/run_phase5_validation.py`（约 30 s）。

> 范围：合成电学电流代理 + Ar OES 代理 + 金属吸收/密度观测；受限参数域 Chebyshev 响应面仅用于搜索/剖面加速，最终参数/协方差/状态由物理模型精修/校验；未使用真实实验数据/真实 OES 标定/真实设备，未做闭环控制；未训练“工艺→Te/ne”端到端黑箱。Phase 4 默认表面参数/波形等合成资产保持不变。

## 1. 验收检查（脚本 9/9 PASS）

| ID | 内容 | 实测关键值 | 判据/证据 |
|---|---|---|---|
| P5-OBS-01 | 合成模式 C 观测模型与数据集：电学电流 + Ar OES 代理 + 金属吸收密度；确定性重复；留出工况不相交 | 3 通道；3 独立重复 ×3=9 训练行；6 留出工况 ×3=18 行；训练/留出工况集合不相交；seed 确定性复现；全部正有限；相对 σ=2%/3%/4% | 3 通道/9+18 行/不相交/确定性；`tables/training_observations.csv`、`heldout_observations.csv` |
| P5-FUSION-01 | 渐进多观测融合可辨识性（参考工况） | 电学单源 rank 1/3、不可辨识、cond=inf、std=NaN；+Ar OES rank 2/3、不可辨识、cond=inf；+金属吸收 rank 3/3、cond=5.19、全融合相对标准误 η 3.52%/壁面尺度 5.27%/产额尺度 4.31% | 秩 1/2/3；rank<3 时 std NaN/cond inf；满秩有限条件数 <10；`tables/fusion_identifiability.csv`、`fusion_identifiability_details.json` |
| P5-ASSIM-01 | 模式 C 合成真值恢复与物理基线对比 | 估计 `η_abs=0.69387, wall_scale=0.99106, yield_scale=0.99766`；相对真值最大误差 0.89%、最大 |z|=0.25；dof=6、χ²=3.35、reduced χ²=0.559；rank 3、cond 6.41；与物理基线参数最大相对差 2.8e-8、χ² 相对差 <1e-12 | 最大真值误差 <5%、|z|<3；reduced χ²∈[0.3,1.8]；基线一致 <1e-4；`tables/fit_parameters.csv`、`assimilation_summary.json`、`baseline_physics_fit.json` |
| P5-VALID-01 | 留出 DC 工况验证 | 6 工况 ×3=18 残差；总体 RMSE/σ=1.137；MAE/σ=0.984；最大 |std resid|=2.01；分工况 RMSE/σ 最大 1.389；工况与训练不相交 | 总体 RMSE/σ∈[0.5,1.5]；分工况 <2.0；`tables/heldout_validation_predictions.csv`、`heldout_validation_metrics.csv` |
| P5-UQ-01 | 参数/输出 UQ、MC 检验与剖面似然 | 参数 95% 线性区间均覆盖真值；全融合 η 95% 剖面区间 [0.6571,0.7214] 有界且含真值；电学单源剖面平坦（max Δχ²=1.1e-16）且区间 [0.55,0.85] 上下无界；输出线性 vs 代理 MC 相对 1σ 比值 0.965–1.031；真值均在 2σ 线性区间与 MC 90% 区间内；金属离子密度相对 σ=5.8% | 参数真值覆盖；MC/线性比值∈[0.75,1.25]；全融合剖面有界含真值；电学单源平坦/无界；`tables/uq_parameters.csv`、`uq_outputs.csv`、`profile_summary.json`、`profile_*.csv`、`figures/phase5_profile_likelihood.png` |
| P5-SURROGATE-01 | 受限参数域 Chebyshev 代理精度与加速证据 | 27 物理节点；12 个独立随机内点最大相对误差 0.42%（均值 ≤0.19% 每输出）；单次前向加速 ~1.4×10³×（最近实测 ~1379×，物理 ~178 ms vs 代理 ~64 µs）；仅拟合耗时 1.80 s vs 基线 6.95 s（约 3.9–4.1×）；含训练 6.07 s（约 1.1–1.2×，摊销拐点 ~1.5 次）；最终参数物理精修与基线一致 <1e-4 | 最大误差 <1%、均值 <0.5%；前向加速 >100×；仅拟合加速 >2×；最终物理校验；`tables/surrogate_error_summary.csv`、`surrogate_test_points.csv`、`surrogate_speed.json`、`figures/phase5_surrogate_uq.png` |
| P5-EXPORT-01 | Mode C PlasmaState 导出/往返（当前加法 schema 0.2.0，v0.1 加载迁移保留） | `mode=C`、schema `0.2.0`、`power_input=mode_C_assimilated_absorbed_power`；不确定度键 `electron_density_m3, electron_temperature_eV, species/Al, species/Al+` 均正；provenance 含 `mode_c_assimilation`（rank 3、identifiable、heldout RMSE/σ、代理/参数/协方差/剖面）；applicability Mode C/synthetic；状态 Te=2.4820 eV、ne=9.7249e17 m⁻³；保存/回读一致 | 契约/往返通过；`tables/export_summary_phase5.json`、`states/ar_al_assimilated_mode_c.json` |
| P5-OPT-01 | 仿真层 Berg 工艺窗口优化 | Q∈[0.50,1.20] sccm、约束稳定态与 θ_t≤0.5、最大化化合物沉积通量：最优 Q=0.9463 sccm、θ_t=0.464、低分支/过渡态、化合物通量 4.634e17 m⁻² s⁻¹，较基线 Q=0.80 sccm 提升 54.87%；可行扫描行 103 | 可行/稳定/约束满足；提升 >20%；Q 偏离基线；明确 simulation-only、无真实设备/闭环；`tables/process_optimization_scan.csv`、`process_optimization_summary.json` |
| P5-FINITE-01 | 有限域登记 | 6 个验证域 + 8 项排除，均含条件/证据/说明 | `tables/phase5_finite_domain_registry.csv` |

## 2. 复跑

```bash
python -m pytest -q
python scripts/run_phase5_validation.py
```

本机（2026-12-30，Python 3.13）：`run_phase5_validation.py` 9/9 PASS，约 30 s。CI 运行 Phase 1–5 全部验证脚本与测试。

## 3. 有限域登记摘要（6 域 + 8 排除）

**验证域**：D1 模式 C 三通道融合可辨识性（参考工况、3 参数合成真值）；D2 模式 C 同化/UQ/留出验证（3 重复训练、6 留出工况）；D3 受限参数域 Chebyshev 代理（27 节点、精度/加速、仅搜索加速 + 物理精修）；D4 Mode C PlasmaState 导出（不确定度/provenance、当前加法 schema 0.2.0 且兼容加载 v0.1）；D5 仿真层 N₂ 工艺窗口优化；D6 弱/不可辨识观测子集报告（秩亏 NaN/inf、平坦剖面无界）。

**明确排除**：E1 真实实验/OES 标定/吸收测量/真实设备验证/闭环控制；E2 端到端黑箱“工艺→Te/ne”机器学习代理；E3 真实 Ar/Al 原子与材料数据；E4 全局/多目标/鲁棒优化与生产控制；E5 脉冲/时间分辨表面或 N₂ 化学、N₂ CR/光谱；E6 金属 CR/光谱与 ArSpecTwin 耦合；E7 参数盒外外推/非 Maxwell EEDF/合成适用域外推；E8 Phase 5 专属 PlasmaState 新字段（当前 schema 0.2.0 为 Phase 16B 加法升级，Phase 5 元数据仍存 provenance/applicability/uncertainty）。

## 4. 开放项（不超出合成基准声明）

1. 全部观测/标定/噪声为合成基准；真实 OES 标定、真实电学/吸收测量、真实装置与闭环控制未做。
2. 模式 C 同化仅限稳态单参考工况训练 + 留出 DC 工况验证；未做时间分辨/脉冲或反应溅射模式 C 同化。
3. 代理仅为受限参数域响应面（3^3 节点），精度/适用域有限；它是搜索/剖面加速工具，最终结果由物理模型给出；更广参数域/更高维代理与误差界留待后续。
4. 工艺优化为一维仿真层 Berg 演示；无多目标/鲁棒/全局优化与硬件执行。
5. 真实数据获取、金属 CR/光谱、详细 N₂ 化学、脉冲分辨耦合与 ArSpecTwin 协作仍需独立任务。
6. `PlasmaState v0.1` schema 不变；未来新增字段需升版 + ADR + 契约测试/迁移。

**Phase 5 判定**：模式 C 合成多观测同化、真值恢复、留出验证、UQ/可辨识性与不可辨识报告、代理误差/加速证据、Mode C 导出与仿真层工艺优化均完成 → **`PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`**（合成基准范围）。项目 Phase 0–5 主线规划已全部交付；真实数据/装置验证与后续扩展需另行立项。
