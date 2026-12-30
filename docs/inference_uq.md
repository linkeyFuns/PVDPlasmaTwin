# Phase 2 反演、可辨识性与局部 UQ

更新：2026-12-30。实现：`src/pvdplasmatwin/inference/least_squares.py`、`uq.py`、`electrical_identifiability.py`；验证证据：[results/phase2_report.md](../results/phase2_report.md)、`results/phase2/tables/identifiability_summary.json`、`uq_summary_al.csv`。

> 所有数据与不确定度均为合成示例：单个无噪声 DC 工况，电学相对标准差 2%、Te 观测相对标准差 5%、UQ 参数相对标准差 10–20%（eta_abs 10%、壁面损失面积尺度 10%、金属损失频率 20%、溅射产额参考值 15%、二次电子产额 20%）。它们用于演示方法，不是实验误差棒。

## 1. 有界 NLS 与可辨识性诊断

`least_squares_identifiability(residual_fn, x0, lower, upper, parameter_names=...)`：

- 输入残差必须是已按测量不确定度加权的白化残差；`trf` 有界求解，3 点有限差分 Jacobian。
- 输出：参数估计、残差、奇异值、秩（`max(m,n) * eps * s_max` 容差）、条件数（仅满秩有限，否则 `inf`）、伪协方差 `pinv(JᵀJ)`、归一化参数相关矩阵、标准误（仅满秩给出，秩亏为 `NaN`，不伪造唯一解）、`identifiable`。
- 秩亏时 `parameter_correlation` 由伪协方差归一化给出，用于提示参数共线方向；它不代表可唯一估计的误差相关。

`profile_likelihood` / `profile_interval`：对指定参数在网格上固定、重新优化其余参数；输出每个网格点的 `cost = 0.5 ||r||²` 与 `delta_cost`；区间以 `delta_cost <= threshold` 定义（白化高斯下 1 参数 `1.0` ≈ 1σ，`3.84` ≈ 95%），网格覆盖到边界时标记 `bounded_lower/upper=False`。

`local_sensitivity(fn, x, ...)`：中心有限差分；`relative=True` 返回无量纲弹性 `S_ij = (x_j / y_i) ∂y_i/∂x_j`（`x_j=0` 或 `y_i=0` 时退为绝对导数）。`SensitivityResult.uq(relative_sigma)` 假设独立相对不确定度，一阶传播 `σ_rel(y_i) = sqrt(Σ_j (S_ij σ_j)²)`。

## 2. 电学单源不可辨识反例

### 设计

- 目标 Al，模式 B 工况 `V=-350 V, I=2 A, η_abs=0.7`，几何/气压/损失闭合见 `ElectricalStudyConfig` 默认值。
- 为消除靶电流闭合不一致的影响，真实工作点的 `target_edge_to_center_ratio` 取使 `I_bohm = I` 的自洽值（约 0.92）。
- 数据：由真实模型产生的单个电学工况，观测 `I_obs = I_bohm(truth) = 2 A`（无噪声），电学相对标准差 2%；另生成 `Te_obs = 2.485 eV`（5% 相对标准差，模拟 OES 等状态观测）。
- 未知参数：`eta_abs`（功率耦合效率，[0.2,1.0]）与 `wall_loss_area_scale`（有效壁面损失面积相对基准 0.05 m² 的尺度，[0.2,3.0]）。
- 正演：每个候选参数用模式 B 构建模型并求稳态（`P_abs = eta |V| I_obs`，靶通量由 `I_obs` 按靶闭合给出），预测 `I_bohm`；电学残差 `(I_bohm - I_obs)/(0.02 I_obs)`。加入 Te 后增加第二残差 `(Te - Te_obs)/(0.05 Te_obs)`。

### 实测结果（合成基准）

| 项目 | 仅电学 (1 观测) | 电学 + Te (2 观测) |
|---|---|---|
| 拟合参数数 | 2 | 2 |
| Jacobian 秩 | **1** | **2** |
| 条件数 | `inf` | 35.3 |
| 参数相关 | **−1.0** | 0.998（弱可辨识） |
| 标准误 | NaN（不伪造） | eta 0.193，wall 0.346 |
| 拟合值 | (eta=0.667, wall_scale=0.940)，残差 ~0 | (0.700, 1.000) |
| 轮廓似然 max Δcost | **7.9e-27（完全平坦）** | 3.66（在 eta=0.3） |
| 1σ 轮廓区间 | [0.30, 1.00]，上下均无界 | 下界 0.475；上端在参数上界 1.0 内仍未闭合 |

两对简并参数（均以 ~0 残差精确复现电学观测）：

| eta_abs | wall_loss_scale | Te (eV) | ne (m⁻³) | 金属离子份额 | 电学残差 cost |
|---|---|---|---|---|---|
| 0.400 | 0.477 | 2.253 | 1.008e18 | 0.153 | 6e-29 |
| 0.900 | 1.365 | 2.603 | 9.556e17 | 0.065 | 2e-28 |

结论：**单个电学 DC 工况 + 两个有效闭合参数不能唯一确定等离子体状态**；沿 `eta_abs–wall_loss_area` 简并曲线 `I_bohm` 可精确保持不变，但 Te、ne、金属离子份额显著不同。加入 Te 观测后恢复秩 2，验证了“多源/状态观测打破电学简并”的方向；但条件数仍 ~35、相关 ~0.998，单一 Te 观测只给出弱约束，说明 Phase 5 融合 OES/其他观测与不确定性建模是必要的。该反例是结构性/局部可辨识性结论，来自合成无噪声数据，不能表述为某个真实装置的实验可辨识性结论。

## 3. 局部 UQ（模式 B 真实工况点）

参数：`eta_abs, wall_loss_area_scale, metal_loss_frequency_per_s, sputter_yield_ref, gamma_see_ref`；输出：`ne, Te, n_M, n_M+, 金属离子份额, I_bohm, P_abs`。代表性弹性（Al 默认工况）：

- `ne`: 对 eta_abs +1.11、对 wall_scale −0.94、对 sputter_yield_ref +0.07、对 gamma_see_ref +0.01；一阶合成相对不确定度 ≈ 14.6%。
- `Te`: 对 eta_abs −0.015、对 wall_scale +0.156、对 metal_loss −0.002；合成相对不确定度 ≈ 1.6%。
- `P_abs`: 对 eta_abs 弹性 = 1.0（精确），其余为 0。
- 金属中性/离子密度对 sputter_yield_ref 弹性 ≈ 0.98–1.02，对 wall_scale 负相关（−1.1 ~ +0.4 分项）；金属离子份额对 eta_abs −0.85、对 sputter_yield_ref +0.95。

这些数值只说明局部敏感性与一阶传播流程；真实应用需用真实数据的观测误差/先验替换示例 sigma，并注意强相关参数下的一阶线性近似局限（见反例中 eta/wall 的强共线）。

## 4. 局限

- 轮廓似然/协方差为局部线性/高斯近似，未做全局多峰扫描或贝叶斯采样。
- 电学反例采用单工况；多工况电学数据可能提高可辨识性，但 Phase 2 未宣称多工况电学可唯一识别所有闭合参数，需后续用多工况/多观测验证。
- 无实验噪声、模型误差与观测偏差建模；不把合成 UQ 数值当作真实装置不确定度。
