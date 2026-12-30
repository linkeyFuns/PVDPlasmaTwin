# 模式 C 多观测数据同化、UQ、代理模型与工艺窗口（Phase 5）

更新：2026-12-30。实现：`src/pvdplasmatwin/inference/assimilation.py`、`surrogate.py`、`process_optimization.py`；`visualization/phase5_figs.py`；`export.py` 扩展 mode C；验证脚本 `scripts/run_phase5_validation.py`。验证：[docs/validation_phase5.md](validation_phase5.md)、[results/phase5_report.md](../results/phase5_report.md)。决策：[ADR-0007](decisions/ADR-0007-phase5-mode-c-assimilation-surrogate-and-scope.md)。

> **范围声明**：全部观测（电学电流诊断、Ar OES 代理、金属吸收/密度）、仪器标定（含 OES 任意单位标定 `K_OES=1e-22`）、噪声、参数与验证工况均为**合成基准**；未使用真实 OES 标定/实验数据，未连接真实设备，未做闭环控制；未训练“工艺→Te/ne”端到端黑箱。代理仅为受限参数域响应面，最终参数/协方差/状态均由物理模型精修/校验。

## 1. 模式 C 观测模型与数据

`ModeCObservationModel` 在 Phase 2 Ar–Al/Cu 金属 0D DCMS 模式 B 稳态模型上定义合成观测算子。参考工况：`V=-350 V, I=2 A, 靶 50 cm², 腔体 10 L, 有效壁面损失面积 500 cm², p=0.5 Pa, T_g=300 K, h_l=0.5, h_target=0.92`。未知闭合并联参数：

```text
theta = [eta_abs, wall_loss_area_scale, sputter_yield_ref_scale]
truth = [0.70, 1.00, 1.00],  bounds = [0.55,0.85] x [0.70,1.40] x [0.80,1.20]
```

`eta_abs` 为功率耦合效率，`wall_loss_area_scale` 缩放有效壁面损失面积，`sputter_yield_ref_scale` 缩放 Al 靶溅射产额参考值（均作为有效闭合参数；合成真值为方法验证设定，不是真实材料常数）。观测通道：

| 通道 | 定义 | 类型/单位 | 相对 σ |
|---|---|---|---:|
| `electrical_current_A` | 模型靶 Bohm 电流诊断 `I_bohm`（由最终稳态态求出） | 电学代理 / A | 2% |
| `oes_ar_au` | `K_OES · n_e · n_g · k_exc,Ar(T_e)`，`K_OES=1e-22` 为合成任意标定；使用 W1 Ar 集总激发速率 | Ar OES 代理 / 任意单位 a.u. | 3% |
| `metal_absorption_density_m3` | 金属中性密度 `n_M`（吸收/其他密度诊断代理） | 其他观测 / m⁻³ | 4% |

噪声为独立高斯（`sigma = relative_sigma * |truth|`）。训练集：参考工况下 3 次独立重复 ×3 通道 = 9 残差（seed 20261230、+0/+1/+2），用于统计 dof 与 reduced χ²；留出验证集：6 个未见 DC 工况（V=-300 V/I=2 A、V=-400 V/I=2 A、I=1.60 A、I=2.40 A、V=-320 V/I=2.30 A、V=-380 V/I=1.70 A），各 3 通道、独立噪声（seed 20261231+idx），共 18 残差，训练/留出工况集合不相交。

## 2. 渐进多观测融合可辨识性

在参考工况真值处，对相对灵敏度 `S = ∂ln y / ∂ln θ` 按相对 σ 加权（`J_w = S/σ`）做 SVD/伪协方差，得到：

| 观测子集 | 观测数 | 参数数 | 秩 | 可辨识 | 条件数 | 参数相对标准误 |
|---|---:|---:|---:|---|---:|---|
| 电学单源 | 1 | 3 | 1 | 否 | inf | NaN（显式报告） |
| 电学 + OES | 2 | 3 | 2 | 否 | inf | NaN（显式报告） |
| 电学 + OES + 金属吸收 | 3 | 3 | 3 | 是 | 5.19 | η 3.52%、壁面尺度 5.27%、产额尺度 4.31% |

设计矩阵/奇异值/相关矩阵见 `results/phase5/tables/fusion_identifiability_details.json`。秩亏时标准误为 NaN、条件数 inf，不输出伪唯一解。

## 3. 同化流程与代理模型

### 3.1 基线物理模型

`ModeCObservationModel.predict` 每次由 `build_mode_b_model` + `solve_steady_metal` 求解物理稳态并计算上述通道与诊断输出（Te、ne、金属离子份额等）。`fit_physics_baseline` 用原有 `inference.least_squares_identifiability` 做纯物理有界 NLS（3 点有限差分 Jacobian），作为精度/耗时基线（单条件 9 残差、3 参数、初始 `[0.60,1.18,0.92]`）。

### 3.2 受限参数域 Chebyshev 响应代理

`ChebyshevResponseSurrogate`（`inference/surrogate.py`）：

- 在每个参数维取 3 个 Chebyshev–Gauss 节点（3D 共 27 个物理求解节点），在参数盒内对 6 个正输出（3 观测 + Te/ne/金属离子份额）取对数做张量 Chebyshev 插值（次数 2）。
- **定位与边界**：这是由物理模型生成的受限域响应面，**不是**端到端黑箱 `工艺→Te/ne` 模型；只用于同化候选搜索与快速剖面扫描。最终报告的参数、协方差和导出 `PlasmaState` 均由基线物理模型精修/计算；预测在参数盒外抛 `SurrogateDomainError`（或显式调用 `predict_with_fallback` 回退物理）；不用于域外外推或生产预测。
- 误差/加速证据（验证）：27 节点训练约 4 s；12 个独立随机内点相对误差最大 0.42%（各输出 0.05–0.42%）；单次前向评估物理 ~178 ms vs 代理 ~64 µs（最近实测约 1379×，随计时在 ~10³× 量级波动）；物理基线拟合 ~6.95 s vs 代理辅助拟合仅 1.80 s（约 3.9–4.1×，不含训练）；含 27 点训练一次总耗时 ~6.07 s（约 1.1–1.2×），摊销拐点约 1.5 次同类反演（训练后可重复用于搜索/剖面）。

### 3.3 代理辅助同化（多保真精修）

`surrogate_assisted_fit`：

1. 在代理残差上用 `least_squares_identifiability` 从初始 `[0.60,1.18,0.92]` 快速求得候选 `x_s`（~10 ms）。
2. 以 `x_s` 为起点做阻尼 Gauss–Newton 精修：**代理 Jacobian + 物理残差**，每步至多一次物理求解（回溯线搜索），通常 1 步收敛（实测物理精修 4 次求解、~0.62 s）。
3. 在物理精修点用中心有限差分（6 次物理求解）计算加权观测 Jacobian、SVD 秩/条件数、参数协方差/标准误/相关矩阵与全部输出的相对灵敏度；残差/χ²/reduced χ² 亦由物理模型计算。
4. 若精修无进展或残差异常，可回退到纯物理 `least_squares_identifiability`（`fit_physics_baseline`）；验证中代理辅助与物理基线参数最大相对差 `2.8e-8`、χ² 相对差 `<1e-12`。

验证结果（合成噪声训练，3 重复 ×3 通道）：估计 `η_abs=0.69387, wall_scale=0.99106, yield_scale=0.99766`；相对真值最大误差 0.89%，最大 |z|=0.25；dof=6、χ²=3.35、reduced χ²=0.559；秩 3、条件数 6.41。

## 4. UQ 与可辨识性报告

- **参数协方差/区间**：物理加权 Jacobian 的 `(JᵀJ)⁻¹`；参数 95% 线性区间均覆盖合成真值；z 分数 `[-0.25,-0.17,-0.05]`。
- **轮廓似然**（`profile_likelihood_study_with_observations`，在代理残差上对 η_abs 扫描 15 点并优化壁面/产额尺度；最终参数/协方差仍为物理模型；阈值 95% χ²=3.841）：
  * 电学单源：轮廓完全平坦（max Δχ²=1.1e-16），95% 区间 `[0.55,0.85]` 上下无界；
  * 电学+OES：Jacobian 秩 2/3、不可辨识（标准误 NaN/条件数 inf）；η 方向轮廓虽上升（max Δχ²~56），但存在未约束的参数组合，协方差奇异；
  * 全融合：η 95% 轮廓区间 `[0.6571,0.7214]` 有界且包含真值 0.70，max Δχ²~58。
- **输出 UQ（线性 vs Monte Carlo）**：由物理相对灵敏度与参数协方差一阶传播得到 Te/ne/金属中性/金属离子份额等相对 1σ；再用拟合高斯协方差抽取 400 组参数，经代理（在参数盒内，全部样本落域内）预测输出，计算 MC 相对标准差。线性与 MC 比值范围 `[0.965, 1.031]`，所有输出真值落在 2σ 线性区间与 MC 90% 区间内（合成噪声下自洽）。OES 合成噪声 sigma 3% 时，Ar OES 输出相对 σ≈3.0%；Te 相对 σ≈0.76%，ne≈2.2%，金属中性密度≈4.0%，金属离子份额≈4.6%，金属离子密度（`n_e f_ion` 传播）≈5.8%。

## 5. 留出工况验证

`heldout_validation` 用同化参数（物理模型）预测 6 个未参与训练的 DC 工况的 3 通道观测，与独立噪声合成观测比较：18 残差总体 RMSE/σ=1.137、MAE/σ=0.984、最大 |标准化残差|=2.01，各工况 RMSE/σ 0.59–1.39，处于噪声受限水平。该验证仅证明合成真值/噪声下的方法自洽，不是真实装置验证。

## 6. Mode C PlasmaState 导出

`export_mode_c_state` 在拟合参数处用物理模型求解参考工况稳态，调用 `metal_steady_to_plasma_state(..., mode="C", uncertainty=..., provenance_extra=...)`：

- `mode="C"`、`schema_version="0.1.0"`、`power_input="mode_C_assimilated_absorbed_power"`；
- `uncertainty` 包含 `electron_density_m3`、`electron_temperature_eV`、`species/Al`、`species/Al+`（由参数协方差通过局部灵敏度传播的 1σ 绝对不确定度）；
- `provenance["mode_c_assimilation"]` 记录观测通道/相对 σ/OES 标定/参考工况/训练 seed/拟合参数/真值误差/协方差/相关/奇异值/秩/条件数/χ²/代理元数据/物理精修历史/参数与输出 UQ/留出验证/剖面区间；`applicability` 标明 `assimilation_mode="C"`、`observations_origin="synthetic"`、`status="synthetic_benchmark"`、`surrogate_used="bounded_domain_chebyshev_then_physics_refined"`；
- 导出状态经 `PlasmaState.validate` 与 JSON+NPZ 往返校验；`PlasmaState v0.1` schema 未增加任何字段。

## 7. 仿真层工艺窗口优化

`optimize_nitride_process_window`（`inference/process_optimization.py`）在合成 Ar–N₂–Al Berg 模型上做一维工艺窗口扫描（Q∈[0.50,1.20] sccm，稳定稳态，约束 `θ_t ≤ 0.5` 避免靶中毒，最大化收集面化合物沉积通量）：最优 Q≈0.9463 sccm（低分支，`θ_t=0.464`，过渡态），化合物沉积通量 `4.634e17 m⁻² s⁻¹`，相对基线 Q=0.80 sccm（`θ_t=0.300`）提升 54.9%。这是**仿真层**优化演示：不连接设备、不执行控制、无多目标/鲁棒优化。

## 8. 局限与边界

- 合成观测/标定/噪声/参数/工况；无真实 OES 标定、真实实验数据、真实装置验证或闭环控制；不宣称真实测量不确定度。
- 模式 C 同化仅稳态单参考工况训练 + 留出 DC 工况验证；未做时间分辨/脉冲或反应溅射模式 C 同化。
- 代理仅用于受限域搜索/剖面加速，非端到端黑箱；域外抛错/回退物理；最终结果由物理模型给出。
- 工艺优化为一维合成 Berg 演示；无全局/多目标/鲁棒优化与硬件执行。
- `PlasmaState v0.1` schema 不变；未来新增字段须升版 + ADR + 契约测试/迁移。
- 不包含金属 CR/光谱、详细 N₂ 等离子体化学、脉冲分辨表面耦合或 ArSpecTwin 耦合。
