# PVDStateLab 物理模型、参数来源与反演方法

本文档说明 [src/pvdstatelab/physics/berg.py](../src/pvdstatelab/physics/berg.py) 中实际实现的方程、单位约定、参数来源与适用边界，以及反演/可辨识性算法。文档中的符号与代码字段一一对应。

---

## 1. 模型定位与假设

实现的是**零维、充分混合、单靶、单一双原子反应气体的经典动态 Berg 模型**，用于描述反应气体分压、靶面化合物覆盖率、收集面（基片+腔壁合并）化合物覆盖率的瞬态与稳态演化，以及金属/化合物溅射与沉积通量。

显式假设：

1. 腔室内反应气体理想、等温（温度 $T$）、空间均匀；总压与 Ar 分压不进入反应气体分子守恒（Ar 仅作为惰性背景）。
2. 反应气体为双原子分子 $X_2$（默认 O$_2$），形成的化合物为 $MX_z$（默认 $z=2$，类氧化物）。每个化合物位点含 1 个金属原子与 $z$ 个反应原子，对应 $z/2$ 个反应气体分子。
3. 靶面和收集面具有恒定的金属原子位点面密度 $n_t, n_s$（单位 m$^{-2}$），每个位点要么是金属态，要么是化合物态；覆盖率 $\theta_t,\theta_s\in[0,1]$ 为化合物位点占比。
4. 靶面化合物只通过裸金属位点上的反应气体化学吸附形成，通过离子溅射去除；不包含离子注入、敲出注入、亚表面层、再沉积、表面扩散与溅射产额随能量/角度的变化。
5. 离子电流密度为有效值 $J_i$（A m$^{-2}$）；溅射产额 $Y_m, Y_c$ 为常数（分别定义为每入射离子溅射的金属原子数与化合物化学式单位数）。
6. 收集面接收到靶面溅射的金属原子和化合物化学式单位；金属原子覆盖化合物位点时不改变气相，但把该位点的反应气体“埋藏”进薄膜（在守恒预算中显式计入）；化合物沉积到已化合物位点计为“过生长”。
7. 收集面不单独考虑离子轰击溅射。
8. 所有方程使用 SI 单位；界面单位（sccm、L/s、cm$^2$、mA/cm$^2$ 等）仅在边界换算。

---

## 2. 常数与单位换算

| 量 | 值 | 说明 |
|---|---|---|
| $k_B$ | $1.380649\times10^{-23}$ J/K | SI 精确常数 |
| $e$ | $1.602176634\times10^{-19}$ C | SI 精确常数 |
| $N_A$ | $6.02214076\times10^{23}$ mol$^{-1}$ | SI 精确常数 |
| 1 sccm | $101325\times10^{-6}/60 = 1.68875\times10^{-3}$ Pa m$^3$ s$^{-1}$ | 1 cm$^3$/min @ 101325 Pa, 273.15 K |
| 1 L/s | $10^{-3}$ m$^3$/s | |
| 1 L | $10^{-3}$ m$^3$ | |
| 1 cm$^2$ | $10^{-4}$ m$^2$ | |
| 1 mA/cm$^2$ | 10 A/m$^2$ | |
| O$_2$ 摩尔质量 | $0.031998$ kg/mol | 物理常数（NIST/CIAAW） |

> 实现注意：sccm 换算必须包含大气压因子 101325 Pa；早期探索脚本曾漏掉该因子，现已由单元测试 `test_sccm_conversion_has_atmospheric_pressure_factor` 固定。

---

## 3. 状态方程

状态向量 $y=(p,\theta_t,\theta_s)$：反应气体分压 $p$（Pa）、靶面覆盖率 $\theta_t$（1）、收集面覆盖率 $\theta_s$（1）。

### 3.1 通量定义

反应气体分子到达表面的 Hertz–Knudsen 通量：

$$
\Gamma_{\mathrm{RG}}=\frac{p}{\sqrt{2\pi m k_B T}}=\kappa p,\qquad m=\frac{M}{N_A}\quad[\text{molecules m}^{-2}\text{s}^{-1}]
$$

离子通量（含二次电子修正）：

$$
\Phi_i=\frac{J_i}{e(1+\gamma_{\mathrm{see}})}\quad[\text{ions m}^{-2}\text{s}^{-1}]
$$

面积比 $r=A_t/A_s$，入口流量 $Q$ 的内部单位为 Pa m$^3$ s$^{-1}$（界面 sccm 按上表换算）。

### 3.2 三个平衡方程

**反应气体分子守恒（以分压表示）：**

$$
\frac{dp}{dt}=\frac{1}{V}\left[Q-S_p p-k_B T\,\Gamma_{\mathrm{RG}}\Big(\alpha_t A_t(1-\theta_t)+\alpha_s A_s(1-\theta_s)\Big)\right]
$$

- $Q$：反应气体入口流量；$S_p p$：泵抽除通量。
- $k_B T\,\alpha_t\Gamma_{\mathrm{RG}} A_t(1-\theta_t)$：靶面裸金属位点化学吸附消耗（每个位点消耗 1 个双原子分子）；收集面项同理。

**靶面化合物覆盖率：**

$$
\frac{d\theta_t}{dt}=\frac{1}{n_t}\left[\frac{2}{z}\,\alpha_t\Gamma_{\mathrm{RG}}(1-\theta_t)-\Phi_i Y_c\theta_t\right]
$$

- 第一项：化学吸附在裸金属靶位点上生成化合物位点；一个双原子分子提供 2 个反应原子，每个化合物位点需 $z$ 个反应原子，故每吸附 1 个分子可生成 $2/z$ 个化合物位点。
- 第二项：离子溅射去除化合物位点；$Y_c$ 为每离子溅射的化合物化学式单位数。

**收集面化合物覆盖率：**

$$
\frac{d\theta_s}{dt}=\frac{1}{n_s}\left[\frac{2}{z}\,\alpha_s\Gamma_{\mathrm{RG}}(1-\theta_s)
-r\Phi_i Y_m(1-\theta_t)\,\theta_s
+r\Phi_i Y_c\theta_t\,(1-\theta_s)\right]
$$

- 第一项：裸金属收集面上的化学吸附生成化合物。
- 第二项：金属态靶溅射出的金属原子到达收集面，覆盖化合物位点使其变为金属态（埋藏）。
- 第三项：化合物态靶溅射出的化合物化学式单位到达收集面，在金属位点上形成化合物。

这三项与收集面总沉积通量一致：金属原子到达通量 $F_{\mathrm{met}}=r\Phi_iY_m(1-\theta_t)$，化合物到达通量 $F_{\mathrm{comp}}=r\Phi_iY_c\theta_t$（均为收集面单位面积通量）。

### 3.3 解析 Jacobian

代码 [physics/berg.py](../src/pvdstatelab/physics/berg.py) 使用解析 Jacobian（`berg_jacobian`）加速隐式/多步积分并判定线性稳定性。单元测试 `test_analytic_jacobian_matches_finite_differences` 以中心差分核验。

---

## 4. 派生输出与运行模式

`derived_outputs` 输出（全部 SI）：

| 键名 | 物理意义 | 单位 |
|---|---|---|
| `gamma_reactive_m2_s` | $\Gamma_{\mathrm{RG}}$ | molecules m$^{-2}$ s$^{-1}$ |
| `ion_flux_m2_s` | $\Phi_i$ | ions m$^{-2}$ s$^{-1}$ |
| `target_chemisorption_molecules_s` | 靶面化学吸附消耗 | molecules/s |
| `collector_chemisorption_molecules_s` | 收集面化学吸附消耗 | molecules/s |
| `pump_molecules_s` | 泵抽除分子数 | molecules/s |
| `target_metal_sputter_flux_m2_s` | $\Phi_iY_m(1-\theta_t)$，金属态靶溅射金属原子 | atoms m$^{-2}$ s$^{-1}$ |
| `target_compound_sputter_flux_m2_s` | $\Phi_iY_c\theta_t$，化合物溅射化学式单位 | formula units m$^{-2}$ s$^{-1}$ |
| `target_total_metal_sputter_flux_m2_s` | 靶总金属原子溅射通量（两项之和） | metal atoms m$^{-2}$ s$^{-1}$ |
| `collector_metal_deposition_flux_m2_s` | $F_{\mathrm{met}}$ | atoms m$^{-2}$ s$^{-1}$ |
| `collector_compound_deposition_flux_m2_s` | $F_{\mathrm{comp}}$ | formula units m$^{-2}$ s$^{-1}$ |
| `collector_total_metal_deposition_flux_m2_s` | $F_{\mathrm{met}}+F_{\mathrm{comp}}$ | metal atoms m$^{-2}$ s$^{-1}$ |
| `relative_deposition_flux` | $\Phi_{\mathrm{rel}}=\dfrac{F_{\mathrm{met}}+F_{\mathrm{comp}}}{r\Phi_iY_m}=(1-\theta_t)+\dfrac{Y_c}{Y_m}\theta_t\in(0,1]$ | 1 |
| `film_compound_fraction_proxy` | $F_{\mathrm{comp}}/(F_{\mathrm{met}}+F_{\mathrm{comp}})$，到达收集面的金属原子中属化合物态的比例（不是完整薄膜化学计量） | 1 |
| `target_reactive_release_equiv_molecules_s` | $(z/2)\Phi_iY_c\theta_t A_t$，靶面化合物溅射携带的反应气体分子当量 | molecules/s |

**运行模式标签**（`classify_mode`，界面与报告中为中文）：$\theta_t\le0.1$ → 金属态；$0.1<\theta_t<0.9$ → 过渡态；$\theta_t\ge0.9$ → 化合物态。阈值是**报告用操作定义**，不是相变判据。双稳窗口内低分支在工作流量处可能被标为“过渡态”（例如合成案例中间流量低分支 $\theta_t\approx0.31$），这不改变其作为稳定金属侧分支的身份。

**稳定性判据**：平衡点的三维 Jacobian 全部特征值实部为负则线性稳定。稳态分支 $Q(p)$ 上，稳定段对应 $dQ/dp>0$，中间不稳定段对应 $dQ/dp<0$；验证脚本核验两者一致率 > 98%（折叠点附近除外）。

---

## 5. 稳态分支、折叠与扫描路径

### 5.1 稳态闭式解（以 $p$ 为参数）

$$
\theta_t^\infty=\frac{\frac{2}{z}\alpha_t\Gamma_{\mathrm{RG}}}{\frac{2}{z}\alpha_t\Gamma_{\mathrm{RG}}+\Phi_iY_c}
=\frac{p}{p+p_t^*},\qquad
p_t^*=\frac{(z/2)\Phi_iY_c}{\alpha_t\kappa}
$$

$$
\theta_s^\infty=\frac{\frac{2}{z}\alpha_s\Gamma_{\mathrm{RG}}+r\Phi_iY_c\theta_t^\infty}
{\frac{2}{z}\alpha_s\Gamma_{\mathrm{RG}}+r\Phi_iY_c\theta_t^\infty+r\Phi_iY_m(1-\theta_t^\infty)}
$$

$$
Q(p)=S_p p+k_BT\,\Gamma_{\mathrm{RG}}\Big[\alpha_tA_t(1-\theta_t^\infty)+\alpha_sA_s(1-\theta_s^\infty)\Big]
$$

$Q(p)$ 是 S 形曲线；局部极大点与局部极小点即鞍结折叠（`upper_flow_fold` / `lower_flow_fold`）。折叠点用对数网格检测局部极值后以有界标量极小化精化（`minimize_scalar`，`xatol=1e-12`）。

### 5.2 根求解与路径依赖

给定流量 $Q$，在 $\ln p$ 网格上对 $Q(p)-Q$ 找符号变化区间，再用 `brentq` 精化，得到全部稳态根并按 $p$ 排序。双稳窗口内有 3 个根：低 $p$ 稳定、中间不稳定、高 $p$ 稳定。`select_steady_state(branch)` 支持 `low_p`、`high_p`、`auto`。

**稳态分支 ≠ 实际扫描路径**：正/反向动态扫描从对应侧的稳态平衡出发，有限扫描速率下跃迁发生在折叠点之外（正向高于上折叠点、反向低于下折叠点），且动态迟滞宽度大于静态宽度；扫描越慢，跃迁流量越逼近数学折叠点。代码中 `analyze_scan` 用 $|d\theta_t/dt|$ 峰值定位动态跃迁并报告与折叠点的有符号滞后；`run_bidirectional_scan` 的默认初值分别为低流量 `low_p` 与高流量 `high_p`。

---

## 6. 反应气体分子守恒预算（诊断扩展）

为在数值上严格核验守恒，`simulate_protocol(..., compute_budget=True)` 将以下三个诊断量并入同一 ODE 一同积分（不反馈影响三状态动力学）：

- 被金属沉积埋藏的化合物位点中的反应气体分子数：
  $\dfrac{dN_{\mathrm{buried}}}{dt}=\dfrac{z}{2}A_sF_{\mathrm{met}}\theta_s$
- 沉积到已化合物收集面（过生长）的分子数：
  $\dfrac{dN_{\mathrm{over}}}{dt}=\dfrac{z}{2}A_sF_{\mathrm{comp}}\theta_s$
- 净输入（入口减泵抽）累计分子数：
  $\dfrac{dN_{\mathrm{source}}}{dt}=\dfrac{Q-S_pp}{k_BT}$

总持气量：

$$
N_{\mathrm{tot}}(t)=\underbrace{\frac{pV}{k_BT}}_{\text{气相}}+\underbrace{\frac{z}{2}n_tA_t\theta_t}_{\text{靶顶层}}+\underbrace{\frac{z}{2}n_sA_s\theta_s}_{\text{收集面顶层}}+N_{\mathrm{buried}}+N_{\mathrm{over}}
$$

精确平衡：$\dfrac{dN_{\mathrm{tot}}}{dt}=\dfrac{Q-S_pp}{k_BT}$，即 $N_{\mathrm{tot}}(t)-N_{\mathrm{tot}}(0)=N_{\mathrm{source}}(t)$。验证脚本报告的最大相对闭合误差为 $2.0\times10^{-13}$（相对气相+顶层持气量尺度）。早期仅在稀疏输出网格上做梯形积分时误差约 $10^{-4}$，因此改为扩展 ODE 状态，避免把求积误差误判为方程不守恒。

---

## 7. 虚拟观测、噪声与协议

### 7.1 观测通道

| 通道 | 对应虚拟传感器 | 定义 | 单位 |
|---|---|---|---|
| `p_Pa` | 质谱/电容薄膜规等效分压 | $p(t)$ | Pa |
| `rel_flux` | 石英微天平/沉积速率等效归一化通量 | $\Phi_{\mathrm{rel}}(t)$ | 1 |
| `oes` | 已校准的金属发射强度代理 | $1-\theta_t(t)$ | 1 |

注意：`oes` 是理想化代理（与靶面金属分数成正比、无背景/校准误差）；真实 OES 的标定与背景会在后续真实数据阶段引入。

### 7.2 合成噪声模型

每个观测点独立高斯噪声，标准差

$$
\sigma_c=\sqrt{(\mathrm{rel}_c\,|y_c^{\mathrm{true}}|)^2+\mathrm{abs}_c^2}
$$

默认配置（`data/cases.py::DEFAULT_NOISE`）：

| 通道 | 相对噪声 | 绝对下限 |
|---|---|---|
| `p_Pa` | 2.0% | $10^{-5}$ Pa |
| `rel_flux` | 1.5% | $10^{-4}$ |
| `oes` | 1.5% | $10^{-4}$ |

反演残差权重使用观测值按同一公式计算 $\sigma_c$（固定权重，不随候选参数变化）；数值上对低噪声情形几乎无差别。随机种子默认 20261229。

### 7.3 合成案例协议（`build_default_protocols`）

由当前参数稳态折叠点 $Q_{\min}, Q_{\max}$ 自动构造：$q_{\mathrm{low}}=0.35Q_{\min}$，$q_{\mathrm{mid}}=(Q_{\min}+Q_{\max})/2$，$q_{\mathrm{high}}=1.70Q_{\max}$。时间尺度取气相停留时间 $\tau_{\mathrm{gas}}=V/S_p$：慢扫描时长 $\max(120,100\tau_{\mathrm{gas}})$ s（121 点），阶跃保持时长 $\max(25,12\tau_{\mathrm{gas}})$ s（61 点）。

| 协议 | 数据集 | 初态 | 流量程序 | 用途 |
|---|---|---|---|---|
| `train_step_up` | train | $q_{\mathrm{low}}$，`low_p` | 阶跃到 $q_{\mathrm{high}}$ 保持 | 金属→化合物瞬态 |
| `train_step_down` | train | $q_{\mathrm{high}}$，`high_p` | 阶跃到 $q_{\mathrm{low}}$ 保持 | 化合物→金属瞬态 |
| `train_ramp_up` | train | $q_{\mathrm{low}}$，`low_p` | 线性 $q_{\mathrm{low}}\to q_{\mathrm{high}}$ | 正向慢扫描（跨越上折叠） |
| `val_step_into_window` | validation | $q_{\mathrm{low}}$，`low_p` | 阶跃到窗口内 $q_{\mathrm{mid}}$ 保持 | 独立验证：路径依赖保持（留出） |
| `val_ramp_down` | validation | $q_{\mathrm{high}}$，`high_p` | 线性 $q_{\mathrm{high}}\to q_{\mathrm{low}}$ | 独立验证：反向扫描（留出） |

验证协议从不参与拟合，只用于 `evaluate_predictions` 的独立预测误差评估。

### 7.4 CSV 宽表格式

| 列 | 必需 | 含义 |
|---|---|---|
| `protocol_id` | 是 | 协议标识 |
| `time_s` | 是 | 采样时间（协议内严格递增） |
| `q_sccm` | 是 | 该时刻流量；相邻采样间线性插值，恒流段即阶跃后流量 |
| `p_Pa` / `rel_flux` / `oes` | 至少一列 | 观测值（允许 NaN 表示缺失） |
| `dataset` | 否 | `train` / `validation`，缺省 `train` |
| `q_init_sccm` | 否 | 初始平衡流量，缺省为协议首个 `q_sccm` |
| `initial_branch` | 否 | `low_p` / `high_p` / `auto`，缺省 `low_p` |

阶跃由 `q_init_sccm`（初始平衡流量）与 `time_s=0` 起的恒定 `q_sccm` 表达；不要在 CSV 中写重复时间点。`protocols_from_observations` 会重建 `Protocol` 对象，`fit_parameters` 通过求解初始平衡得到候选参数下的初值（即初值随候选参数自洽更新）。

---

## 8. 参数反演与可辨识性方法

### 8.1 有界非线性最小二乘

**待反演参数（默认）**：$\alpha_t$（靶粘附系数）、$\alpha_s$（收集面粘附系数）、$Y_c$（化合物溅射产额）。$Y_m$ 固定（合成案例 0.9）；界面可选择同时反演 $Y_m$。

**边界与初值（合成案例默认）**：$\alpha_t\in[0.02,0.50]$（初值 0.24）、$\alpha_s\in[0.01,0.40]$（初值 0.15）、$Y_c\in[0.02,0.30]$（初值 0.14）。初值故意偏离真值，不使用真值作为起点。

**目标函数**：白化残差

$$
r_i(\boldsymbol{x})=\frac{y_i^{\mathrm{model}}(\boldsymbol{x})-y_i^{\mathrm{obs}}}{\sigma_i},\qquad
\chi^2(\boldsymbol{x})=\sum_i r_i^2
$$

使用 `scipy.optimize.least_squares(method='trf')`，中心差分 Jacobian（`jac='3-point'`，`diff_step=1e-3`），`x_scale='jac'`，`ftol=xtol=gtol=1e-9`，`max_nfev=120`（界面/验证）。正演使用 LSODA，`rtol=1e-8`、`atol=(1e-10,1e-11,1e-11)`；差分步长大于积分误差，避免有限差分 Jacobian 被 ODE 容差噪声污染（求解器敏感性见验证文档）。

### 8.2 不确定度与相关性

在最优解处计算中心差分白化残差 Jacobian $J$（$m\times n$）。对 $J=U\mathrm{diag}(s)V^T$：

- 协方差（噪声标准差已知）：$C=V\mathrm{diag}(s^{-2})V^T$，标准误 $\mathrm{SE}_j=\sqrt{C_{jj}}$。
- 若自由度 $>0$，另给出按约化 $\chi^2$ 缩放的 $C_{\mathrm{scaled}}=C\cdot\chi^2/\mathrm{dof}$ 与标准误；界面主表展示已知噪声标准误。
- 相关系数 $r_{ij}=C_{ij}/(\mathrm{SE}_i\mathrm{SE}_j)$。若数值秩亏，协方差、相关性不可用，标准误置为 $\infty$。
- **相对灵敏度矩阵** $J_{\mathrm{rel}}=J\,\mathrm{diag}(x)$（列对应 $\partial r/\partial\ln x$），其奇异值 $s_{\mathrm{rel}}$ 与条件数 $\kappa=s_{\max}/s_{\min}$ 与参数量纲/尺度无关，用于诊断。

### 8.3 可辨识性判据

`identifiability_summary` 综合以下证据：

1. **秩亏**：相对奇异值小于 $10^{-6}s_{\max}$ 的方向视为实际不可辨识（`practical_rank < n`），或机器精度秩亏。
2. **病态**：条件数 $>10^5$ 或非有限。
3. **强相关**：$\max_{i<j}|r_{ij}|>0.98$。
4. **轮廓似然弱约束**：固定某参数并重优化其余参数，$\Delta\chi^2=\chi^2_{\mathrm{prof}}-\chi^2_{\min}$；95% 置信区间取 $\Delta\chi^2\le\chi^2_{1,0.95}=3.84146$。若区间触及参数边界（未闭合）或宽度超过边界范围的 50%，判为弱约束。局部网格取 $\hat x_j\pm4\,\mathrm{SE}_j$ 内 11 点（含估计值），逐点以 `least_squares` 重优化其余参数；若 SE 非有限则覆盖全边界 21 点。
5. 任一判据触发即输出 `identifiable=False` 及中文原因；全部通过才判为“在当前通道、工况与噪声假设下可辨识”。

### 8.4 不可辨识反例（压力受控稳态 OES）

这是一个**结构性简并**基准：假设压力 $p$ 受控（作为自变量）、只测靶面稳态 OES 代理 $1-\theta_t^\infty(p)$。由稳态闭式解

$$
\theta_t^\infty(p)=\frac{p}{p+p_t^*},\qquad p_t^*=\frac{(z/2)\Phi_iY_c}{\alpha_t\kappa}
$$

观测只依赖比值 $Y_c/\alpha_t$。在 $p\in[10^{-4},0.05]$ Pa 的 40 个对数点上生成无噪声观测，反演 $(\alpha_t,Y_c)$，边界 $\alpha_t\in[0.05,0.50]$、$Y_c\in[0.02,0.30]$，真值 $(0.15,0.10)$。从两个不同初值 $(0.30,0.20)$ 与 $(0.075,0.05)$ 出发得到两组不同参数，$\chi^2\approx0$，$p_t^*$ 完全相同；实际秩 1、条件数 $\sim4.4\times10^{10}$、$|r|=1.000$，轮廓似然在全边界内 $\Delta\chi^2\le0.17$，95% 区间 $[0.05,0.50]$ 两端不闭合。反演器据此报告不可辨识。

这个反例也说明：**流量控制下的气相平衡与动态弛豫会打破该简并**（$\alpha_t$ 与 $Y_c$ 分别影响消耗幅度和弛豫速率），因此在完整反应器动态实验中三参数可辨识；但在真实工作中若只做恒压稳态靶面测量并试图分别标定二者，必须明确报告简并。

---

## 9. 参数表、逐项来源与案例数值

| 字段（SI 单位） | 符号 | 界面单位 | 文献案例值（界面/SI） | 合成案例值（界面/SI） | 来源与标注 |
|---|---|---|---|---|---|
| `pumping_speed_m3_s` (m$^3$/s) | $S_p$ | L/s | 80 L/s / 0.08 | 15 L/s / 0.015 | 文献：Gudmundsson 2020 图 12/13 说明；合成：合成设定 |
| `chamber_volume_m3` (m$^3$) | $V$ | L | 50 L / 0.05 | 40 L / 0.04 | 文献图注未给 $V$；两案例均为**补充设定**（只影响动态时间尺度，不影响稳态分支） |
| `target_area_m2` (m$^2$) | $A_t$ | cm$^2$ | 150 / 0.015 | 80 / 0.008 | 文献：图注；合成：合成设定 |
| `collector_area_m2` (m$^2$) | $A_s$ | cm$^2$ | 2500 / 0.25 | 2000 / 0.20 | 文献：图注；合成：合成设定 |
| `ion_current_density_A_m2` (A/m$^2$) | $J_i$ | mA/cm$^2$ | 3.333 mA/cm$^2$ / 33.333（$I_D=0.5$ A 除以 $A_t$） | 4.0 / 40.0 | 文献：图注 $I_D=0.5$ A + 定义 $J_i=I_D/A_t$；合成：合成设定 |
| `gas_temperature_K` (K) | $T$ | K | 300 / 300 | 300 / 300 | 设定（未由图注给出） |
| `reactive_gas_molar_mass_kg_mol` (kg/mol) | $M$ | g/mol | 31.998 / 0.031998 | 31.998 / 0.031998 | O$_2$ 物理常数（NIST/CIAAW） |
| `stoichiometry_z` (1) | $z$ | 1 | 2 / 2 | 2 / 2 | 类氧化物假设（如 TiO$_2$ 的 O/Ti=2）；图注未声明 $z$，为明确假设 |
| `alpha_target` (1) | $\alpha_t$ | 1 | 1.0 / 1.0 | 0.15 / 0.15 | 文献：图注 $S_{\mathrm{RG}}=1$；合成：合成设定 |
| `alpha_collector` (1) | $\alpha_s$ | 1 | 1.0 / 1.0 | 0.08 / 0.08 | 文献：图注 $S_{\mathrm{RG}}=1$；合成：合成设定 |
| `yield_metal` (metal atoms/ion) | $Y_m$ | atoms/ion | 1.5 / 1.5 | 0.9 / 0.9 | 文献：图注 $Y_{\mathrm{MM}}=1.5$；合成：合成设定，量级参考综述第 5 节 Ti 金属约 0.69（500 eV Ar$^+$），非材料常数 |
| `yield_compound` (formula units/ion) | $Y_c$ | units/ion | 0.3 / 0.3 | 0.10 / 0.10 | 文献：图注 $Y_{\mathrm{CC}}=0.3$，在 $z=2$ 下映射为化合物化学式单位/离子（映射假设；原文可能按原子产额计，未获得全文逐式核对）；合成：合成设定，量级参考综述第 5 节 TiO$_2$ 约 0.05 |
| `site_density_target_m2` (m$^{-2}$) | $n_t$ | $10^{19}$ m$^{-2}$ | $1\times10^{19}$ | $1\times10^{19}$ | **通用合成位点密度**，不是材料常数（图注未给出） |
| `site_density_collector_m2` (m$^{-2}$) | $n_s$ | $10^{19}$ m$^{-2}$ | $1\times10^{19}$ | $1\times10^{19}$ | 同上 |
| `secondary_electron_yield` (1) | $\gamma_{\mathrm{see}}$ | 1 | 0 / 0 | 0 / 0 | 约定 $J_i$ 为有效离子电流密度；若输入实测放电电流密度，应设 $\gamma_{\mathrm{see}}>0$ 或先换算 |

**文献案例定位**：`literature_berg2005` 是“文献可追溯 + 明确补全”的案例，不是对原文图 12 的逐像素复现（原文全文未获取、图注未给出的体积/位点密度/温度/化学计量比均明确标为补充设定）。`synthetic_lab` 全部数值为合成设定，仅用于方法验证。

---

## 10. 适用条件与模型局限

**适用**：理解/教学反应磁控溅射迟滞的物理起源；比较不同工艺参数对折叠流量与迟滞宽度的影响；在 0D 近似下生成动态压力/沉积通量/OES 代理信号；检验反演算法与实验设计（单/多通道、留出工况、可辨识性）。

**不适用/需谨慎**：

- 定量预测真实材料（如 TiO$_2$、Al$_2$O$_3$、TiN）的绝对产额、分压或沉积速率：需要真实材料/设备参数，当前案例含合成补全；
- 需要空间分辨（靶侵蚀跑道、基片-靶距离）、等离子体参数耦合、脉冲/射频/HiPIMS 波形、Ar 分压与气体加热、泵对不同气体抽速差异的场景；
- 需要离子注入/亚表面层/再沉积/敲出注入等 RSD 机制的场景（参见 Strijckmans & Depla 2014）；
- 真实实验的模型结构误差与噪声相关性问题（当前噪声为独立高斯；不确定度为局部线性化/轮廓似然，不含模型形式误差）。

---

## 11. 参考文献与核验记录（2026-12-29）

1. **S. Berg, T. Nyberg**, “Fundamental understanding and modeling of reactive sputtering processes”, *Thin Solid Films* **476** (2005) 215–230. DOI: [10.1016/j.tsf.2004.10.051](https://doi.org/10.1016/j.tsf.2004.10.051)。
   - 核验：DOI 重定向至 Elsevier PII S0040609004016876；Crossref API 返回标题、作者、期刊、卷 476、页 215–230、2005 年 4 月。
   - 访问边界：全文受版权限制未获取。模型结构依据 Gudmundsson (2020) 第 5.1 节对 Berg 模型的综述与标准 Berg 平衡方程；文献参数经该综述图 12/13 说明转引。
2. **J. T. Gudmundsson**, “Physics and technology of magnetron sputtering discharges”, *Plasma Sources Science and Technology* **29** (2020) 113001. DOI: [10.1088/1361-6595/abb7bd](https://doi.org/10.1088/1361-6595/abb7bd)。
   - 核验：开放获取，IOPscience 页面读取成功（2026-12-29）；第 5.1 节包含靶/基片/腔室三平衡方程、Hertz–Knudsen 通量、图 12/13 参数说明；第 5 节给出 Ti 金属/氧化物溅射产额差异及临界抽速概念。
   - 说明：综述公式在原子/分子计数与化学计量因子 $2/z$ 的写法上存在混合约定；本实现按“双原子分子 + 每个化合物位点 $z/2$ 个分子”重新推导并在本文档第 3 节给出自洽形式，未逐式照搬。
3. **K. Strijckmans, D. Depla**, “A time-dependent model for reactive sputter deposition”, *Journal of Physics D: Applied Physics* **47** (2014) 235302. DOI: [10.1088/0022-3727/47/23/235302](https://doi.org/10.1088/0022-3727/47/23/235302)。
   - 核验：IOPscience 页面元数据与摘要读取成功（2026-12-29）；摘要确认其模型 RSD2013 为时间依赖、空间分辨模型，包含靶/基片化学吸附、直接与敲出注入、亚表面化合物形成、沉积与再沉积。
   - 访问边界：全文受版权限制未获取。本版未实现 RSD2013 机制，仅作为模型局限说明与下一阶段扩展参考。
