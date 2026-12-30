# 纯 Ar 0D 全局模型核心（Phase 1 / W2）

- 状态：**W2 已完成**（模型核心、解析状态导数 Jacobian、逐点守恒诊断、验证测试）
- 代码：[src/pvdplasmatwin/discharge/global_ar.py](../src/pvdplasmatwin/discharge/global_ar.py)、[power.py](../src/pvdplasmatwin/discharge/power.py)
- 测试：`tests/discharge/test_global_ar.py`、`tests/discharge/test_power.py`
- 尚未包含：稳态/瞬态求解器、功率/气压扫描、`PlasmaState` 导出、CLI/UI（W3–W5）

> 本模块是**纯 Ar 放电解物理基准**的 0D 核心；不是完整磁控溅射装置模型。默认内置速率数据是 W1 的**合成基准**，不是真实 Ar 原子数据。

---

## 1. 模型假设与边界

1. 0D、充分混合、等温气体（`gas_temperature_K`）；等离子体均匀，**准中性** $n_i=n_e$，不单独演化离子密度。
2. 纯 Ar：基态 `Ar`、离子 `Ar+`、电子 `e`；可选一个显式标注为 `effective_lumped` 的有效激发态池 `Ar*`（**不是光谱能级**）。
3. EEDF 为 Maxwell 分布（`maxwellian_eedf(Te)`）；速率系数 $k_j(T_e)$ 由 W1 `RateDataset` 的截面表积分得到，并随 $T_e$ 变化。
4. 壁面损失：离子以 Bohm 通量损失，复合后返回基态 Ar；电子以相同通量损失，并携带有效壁面能量。磁约束通过**有效壁面损失面积** $A_{\mathrm{eff}}$ 与边心密度比 $h_l$ 显式进入。
5. 中性气体：基态 Ar 通过线性储气层交换项 $\nu_g(n_{\mathrm{res}}-n_g)$ 与外部流量/抽气耦合（$\nu_g=0$ 时为封闭气体）；$n_{\mathrm{res}}=p/(k_BT_g)$。不建模空间气体稀薄化（留待 Phase 3 IRM）。
6. 功率输入为**已吸收到电子系统的功率** $P_{\mathrm{abs}}$；最小 DC 电学换算 $P_{\mathrm{abs}}=\eta_{\mathrm{abs}}|V|I$ 见 `absorbed_power_from_electrical`。全局模型不对二次电子加热/欧姆加热分别建模；不得在 $P_{\mathrm{abs}}$ 之外重复叠加二次电子能量。
7. 约化模式（无 Ar*）中集总激发视为电子能量损失并快速回到基态，**不永久消耗基态 Ar**；显式 Ar* 模式中激发将基态转为 Ar*，Ar* 经有效淬灭/壁面返回基态（$\nu_q$），可选地经步进电离转为 Ar+。
8. 不包含：分子/杂质化学、Ar III、金属、空间输运、非 Maxwell EEDF、气体加热、离子能量分布、亚稳态辐射/输运、真实装置几何与磁场位形。

---

## 2. 状态变量

| 模式 | 状态向量 $y$ | 说明 |
|---|---|---|
| 约化（默认） | $[n_e,\ n_g,\ w_e]$ | $n_e$ 电子密度（$=n_i$），$n_g$ 基态 Ar 密度，$w_e$ 电子热能密度 |
| 含有效 Ar* 池 | $[n_e,\ n_g,\ n_*,\ w_e]$ | 增加有效激发态密度 $n_*$（单位 m$^{-3}$） |

所有数密度单位 m$^{-3}$，$w_e$ 单位 J m$^{-3}$。电子温度由

$$
T_e\,[\mathrm{eV}]=\frac{2}{3}\frac{w_e}{n_e e}=\frac{2}{3e}\frac{w_e}{n_e},\qquad
\bar\varepsilon_e=\frac{3}{2}T_e=\frac{w_e}{n_e e}\ \ [\mathrm{eV}]
$$

得到；$e=1.602176634\times10^{-19}$ C。电子热能为 $w_e=\tfrac32 n_e e T_e$（Maxwell 平均能量 $\tfrac32T_e$）。

模型定义域要求 $n_e>0$、$n_g>0$、$w_e>0$、$n_*\ge0$；越界状态在 `rhs/jacobian/diagnostics` 中显式报错，不在核心内静默裁剪（W3 求解器负责物理域内步进/边界策略）。

---

## 3. 方程

记号：$\Gamma_{\mathrm{RG}}$ 不进入本模型；速率系数 $k_{\mathrm{el}},k_{\mathrm{iz}},k_{\mathrm{exc}},k_{\mathrm{sw}}$ 对应 W1 过程 `elastic/ionization/excitation/stepwise`（若未启用步进电离，$k_{\mathrm{sw}}=0$）；能量损失取自过程元数据 $E_{\mathrm{iz}},E_{\mathrm{exc}},E_{\mathrm{sw}}$（eV）。

Bohm 速度、壁面损失频率与壁面能量：

$$
u_B=\sqrt{\frac{e T_e}{M_{\mathrm{Ar}}}},\qquad
\nu_{\mathrm{wall}}=h_l u_B\frac{A_{\mathrm{eff}}}{V},\qquad
\varepsilon_{\mathrm{wall}}=f_{\mathrm{wall}}T_e+E_{\mathrm{sheath}}
$$

其中 $M_{\mathrm{Ar}}$ 为中性 Ar 质量（由 `neutral_molar_mass_kg_mol` 给出，默认 0.039948 kg/mol），$f_{\mathrm{wall}}$ 默认 2.0，$E_{\mathrm{sheath}}$ 默认 0 eV（若需包含鞘层压降可显式设置）。

### 3.1 约化模式（`include_excited_pool=False`）

**电子/离子粒子平衡：**

$$
\frac{dn_e}{dt}=k_{\mathrm{iz}}(T_e)n_e n_g-\nu_{\mathrm{wall}}(T_e)n_e
$$

**基态 Ar 平衡：**

$$
\frac{dn_g}{dt}=\nu_g(n_{\mathrm{res}}-n_g)-k_{\mathrm{iz}}n_e n_g+\nu_{\mathrm{wall}}n_e
$$

（激发不改变基态数；离子壁面复合返回基态。）

**电子热能密度平衡：**

$$
\frac{dw_e}{dt}=\frac{P_{\mathrm{abs}}}{V}
-e\,n_e n_g\big(k_{\mathrm{iz}}E_{\mathrm{iz}}+k_{\mathrm{exc}}E_{\mathrm{exc}}\big)
-\alpha_{\mathrm{el}}k_{\mathrm{el}}n_g w_e
-\nu_{\mathrm{wall}}n_e e\,\varepsilon_{\mathrm{wall}}
$$

其中 $\alpha_{\mathrm{el}}=2m_e/M_{\mathrm{Ar}}$；弹性项等价于 $(2m_e/M_{\mathrm{Ar}})\nu_{en}\tfrac32n_eeT_e$（冷中性气体 Maxwell 电子）。第一项为基态电离与集总激发非弹性损失，第三项为弹性碰撞能量转移，第四项为壁面损失。

**总氩核守恒恒等式**（用于诊断）：$N_{\mathrm{Ar}}=n_e+n_g$ 满足

$$
\frac{d(n_e+n_g)}{dt}=\nu_g(n_{\mathrm{res}}-n_g)
$$

电离产生/消耗与壁面离子复合在总和上精确抵消。

### 3.2 含有效 Ar* 池（`include_excited_pool=True`）

额外参数 $\nu_q>0$：Ar* 有效淬灭/壁面返回基态频率（必须显式给 >0；默认模型不带池）。

$$
\frac{dn_e}{dt}=k_{\mathrm{iz}}n_en_g+k_{\mathrm{sw}}n_en_*-\nu_{\mathrm{wall}}n_e
$$

$$
\frac{dn_g}{dt}=\nu_g(n_{\mathrm{res}}-n_g)-k_{\mathrm{iz}}n_en_g-k_{\mathrm{exc}}n_en_g+\nu_{\mathrm{wall}}n_e+\nu_qn_*
$$

$$
\frac{dn_*}{dt}=k_{\mathrm{exc}}n_en_g-k_{\mathrm{sw}}n_en_*-\nu_qn_*
$$

$$
\frac{dw_e}{dt}=\frac{P_{\mathrm{abs}}}{V}
-e\,n_en_g\big(k_{\mathrm{iz}}E_{\mathrm{iz}}+k_{\mathrm{exc}}E_{\mathrm{exc}}\big)
-e\,n_en_*k_{\mathrm{sw}}E_{\mathrm{sw}}
-\alpha_{\mathrm{el}}k_{\mathrm{el}}n_g w_e
-\nu_{\mathrm{wall}}n_ee\,\varepsilon_{\mathrm{wall}}
$$

若 `stepwise_ionization_process_id=None`，则 $k_{\mathrm{sw}}=0$、$E_{\mathrm{sw}}=0$，Ar* 仅由激发源与淬灭返回构成（没有步进电离）。若提供步进过程，则必须为 `kind="stepwise_ionization"`。

**总氩核恒等式**：$N_{\mathrm{Ar}}=n_e+n_g+n_*$ 仍满足 $\dfrac{dN_{\mathrm{Ar}}}{dt}=\nu_g(n_{\mathrm{res}}-n_g)$；激发、步进电离、淬灭、壁面复合在总和上精确抵消。

> 注：Ar* 池的有效激发能量损失 $E_{\mathrm{exc}}$ 与步进电离损失 $E_{\mathrm{sw}}$ 来自 W1 过程元数据。若 $E_{\mathrm{exc}}+E_{\mathrm{sw}}=E_{\mathrm{iz}}$，则 Ar* 路径的总电子能量代价与直接电离一致；模型不对 Ar* 储存能单独建能量状态，淬灭时该部分能量视为已离开电子系统。W3/W4 文档与 `PlasmaState.applicability` 必须标明 Ar* 的有效性。

---

## 4. 参数（`ArGlobalParameters`）

| 字段 | 单位 | 默认/要求 | 说明 |
|---|---|---|---|
| `volume_m3` | m³ | 必填 >0 | 0D 体积 $V$ |
| `effective_wall_loss_area_m2` | m² | 必填 >0 | 有效壁面损失面积 $A_{\mathrm{eff}}$（磁约束/几何闭合参数） |
| `absorbed_power_W` | W | 必填 ≥0 | 电子系统吸收功率 $P_{\mathrm{abs}}$ |
| `gas_pressure_Pa` | Pa | 必填 >0 | 储气层目标压力，决定 $n_{\mathrm{res}}=p/(k_BT_g)$ |
| `gas_temperature_K` | K | 必填 >0 | 气体温度 |
| `gas_exchange_frequency_per_s` | s⁻¹ | 必填 ≥0 | 基态 Ar 储气层交换频率 $\nu_g$；0=封闭气体 |
| `edge_to_center_ratio` | 1 | 1.0，须 ∈(0,1] | 边心密度比 $h_l$（零维闭合参数） |
| `wall_kinetic_energy_factor` | 1 | 2.0，≥0 | 壁面每损失电子动能因子（$\times T_e$） |
| `wall_sheath_energy_eV` | eV | 0.0，≥0 | 壁面每对损失的附加鞘层能量（可选） |
| `include_excited_pool` | bool | False | 是否启用有效 Ar* 池 |
| `star_quench_frequency_per_s` | s⁻¹ | 0.0；启用池时必须 >0 | Ar* 有效淬灭/壁面返回频率 $\nu_q$ |
| `stepwise_ionization_process_id` | str/None | None | 可选步进电离过程 ID（启用池时） |
| `elastic_process_id` | str | `ar_elastic_momentum_transfer` | 弹性动量转移过程 ID |
| `ionization_process_id` | str | `ar_ionization` | 基态电离过程 ID |
| `excitation_process_id` | str | `ar_excitation_lumped` | 集总激发过程 ID |
| `neutral_molar_mass_kg_mol` | kg/mol | 0.039948 | Ar 中性摩尔质量（标准原子量默认） |
| `eedf_n_points` | 1 | 600，≥200 | Maxwell EEDF 构造点数（速率积分用） |
| `rate_derivative_rel_step` | 1 | 1e-3，须 ∈(0,0.1) | $dk/dT_e$ 中心差分相对步长 |

`ArGlobalModel(rates, params)` 启动时校验：W1 数据集与过程存在、过程 `kind` 匹配（elastic=`elastic_momentum_transfer`、ionization=`ionization`、excitation=`excitation_lumped`、stepwise=`stepwise_ionization`）；速率数据集 `validity.electron_temperature_eV` 若为两元素列表则用于诊断的适用范围标记（不硬限制外推）。

---

## 5. 功率耦合（最小 DC 入口）

```python
from pvdplasmatwin.discharge import absorbed_power_from_electrical
P_abs = absorbed_power_from_electrical(voltage_V=-300.0, current_A=1.0, power_coupling_efficiency=0.8)  # 240 W
```

- $P_{\mathrm{abs}}=\eta_{\mathrm{abs}}|V|I$；允许负靶压（取绝对值），电流须 ≥0，$\eta_{\mathrm{abs}}\in[0,1]$。
- $\eta_{\mathrm{abs}}$ 是**有效闭合参数**，不是普适常数；仅支持 DC 平均值。波形、离子/电子电流分解、相位与脉冲效应留待后续阶段；本函数不声称解析波形。

---

## 6. Jacobian 与守恒诊断

### 6.1 Jacobian

`ArGlobalModel.jacobian(t, y)`：

- 对 $n_e,n_g,n_*,w_e$ 的偏导为解析式（包括 $T_e$ 随 $n_e,w_e$ 变化引起的速率与壁面频率链式项）；
- 仅 $dk_j/dT_e$ 用中心差分（步长 `rate_derivative_rel_step * T_e`）从 W1 速率积分器求得；模型自治，$t$ 不显式出现。
- 测试以完整 RHS 的中心差分核验（`test_jacobian_matches_central_finite_differences`），判据最大行归一化相对误差 `< 5e-4`；实测样例：约化模式 `1.42e-4`，含 Ar* 模式 `4.89e-5`。

### 6.2 逐点诊断（`GlobalModelDiagnostics`）

`model.diagnostics(y)` 返回派生量、各损失通道与闭合残差，包括：

- 粒子：`electron_particle_source_m3_s`、`electron_wall_loss_m3_s`、`electron_particle_rhs_m3_s`、`electron_particle_residual_m3_s`；
- 氩核：`argon_total_rhs_m3_s`、`argon_external_rhs_m3_s = ν_g(n_res-n_g)`、`argon_balance_residual_m3_s`；
- 能量：`absorbed_power_density_W_m3`、`inelastic_ground_power_W_m3`、`stepwise_inelastic_power_W_m3`、`elastic_power_W_m3`、`wall_power_W_m3`、`total_loss_power_W_m3`、`electron_energy_rhs_W_m3`、`electron_energy_residual_W_m3`；
- 闭合/闭包：`bohm_speed_m_s`、`wall_loss_frequency_per_s`、`wall_energy_per_electron_eV`、`rate_coefficients_m3_s`、`within_rates_validity`、`rates_validity_electron_temperature_eV`。

恒等式（由测试断言，相对残差 `< 1e-12`）：

$$
\dot n_e = S_e^{\mathrm{particle}}-\nu_{\mathrm{wall}}n_e,\qquad
\dot N_{\mathrm{Ar}}=\nu_g(n_{\mathrm{res}}-n_g),\qquad
\dot w_e=\frac{P_{\mathrm{abs}}}{V}-P_{\mathrm{inel}}-P_{\mathrm{step}}-P_{\mathrm{elastic}}-P_{\mathrm{wall}}
$$

`to_dict()` 输出 JSON 友好的标量/字典，可用于 W4 `PlasmaState.provenance/diagnostics` 导出。

---

## 7. 物理解析极限与测试证据（W2）

测试文件：`tests/discharge/test_global_ar.py`（15 项）与 `tests/discharge/test_power.py`（7 项）。W2 不实现生产求解器；稳态根由测试内的有界对数状态 `scipy.optimize.least_squares` 辅助求得，仅用于核验平衡关系。

### 7.1 约化模式稳态（内置合成速率，$P_{\mathrm{abs}}=200$ W，$V=0.01$ m³，$A_{\mathrm{eff}}=0.05$ m²，$p=0.5$ Pa，$T_g=300$ K，$\nu_g=10$ s⁻¹）

| 量 | 值 |
|---|---:|
| $n_e$ | $2.269330\times10^{17}$ m$^{-3}$ |
| $n_g$ | $1.207162\times10^{20}$ m$^{-3}$（≈ $n_{\mathrm{res}}$） |
| $T_e$ | 2.749129 eV |
| 平均电子能量 | 4.123694 eV |
| 吸收功率密度 / 总损失 | 20000 / 20000 W m$^{-3}$ |
| 非弹性 / 弹性 / 壁面损失 | 17386.86 / 37.51 / 2575.63 W m$^{-3}$ |

核验的解析条件：$k_{\mathrm{iz}}n_g=\nu_{\mathrm{wall}}$（粒子平衡）、吸收功率密度=总损失、粒子源=壁面损失、基态 Ar 储气交换与微小耗尽一致（相对残差 `< 1e-9`）。电子密度与温度均为正、$T_e$ 位于数据集适用域 1–5 eV 内。这些是**合成基准数值**，不是真实装置预测。

### 7.2 含 Ar* 池稳态（测试用常数截面合成速率，$E_{\mathrm{iz}}=15.76$、$E_{\mathrm{exc}}=11.55$、$E_{\mathrm{sw}}=4.21$ eV，$\nu_q=10^6$ s⁻¹，其余参数同上）

| 量 | 值 |
|---|---:|
| $n_e$ | $2.326075\times10^{17}$ m$^{-3}$ |
| $n_*$ | $6.438052\times10^{15}$ m$^{-3}$（约 $2.8\%n_e$） |
| $T_e$ | 1.985568 eV |
| 总损失 | 20000 W m$^{-3}$ |
| 步进电离功率 | 7.13 W m$^{-3}$ |
| 基态非弹性 / 弹性 / 壁面损失 | 18337.68 / 34.70 / 1620.48 W m$^{-3}$ |

四条平衡方程（电子、基态、Ar*、能量）相对残差 `< 1e-9`；Ar* 源（激发）与汇（淬灭返回 + 步进电离）平衡；总氩核平衡闭合。

### 7.3 其他极限

- **零功率**：$P_{\mathrm{abs}}=0$ 时 $\dot w_e=-P_{\mathrm{loss}}<0$，能量密度严格衰减；不对瞬时粒子导数作“必为负”的错误假设（热初态下电离源仍可能暂时大于壁面损失）。
- **封闭气体**：$\nu_g=0$ 时 $\dfrac{d(n_e+n_g+n_*)}{dt}=0$（数值上到浮点舍入）；外源项 $\nu_g(n_{\mathrm{res}}-n_g)=0$。
- **储气极限**：$n_g=n_{\mathrm{res}}$ 时 `ground_refill=0`；总氩核导数为零，粒子的产生/损失只在电子与基态之间重分配。
- **壁面闭合**：Bohm 速度、$\nu_{\mathrm{wall}}$、$\varepsilon_{\mathrm{wall}}$ 与 $A_{\mathrm{eff}}/V$、$h_l$ 的显式关系逐项核验；未把磁约束藏进拟合常数。
- **数据集适用域标记**：$T_e=0.5$ 或 6.0 eV 时 `within_rates_validity=False`，但核心仍返回数值（供 W3 在域外显式标记/限制）。

---

## 8. 用法示例

```python
import numpy as np
from pvdplasmatwin.constants import ELEMENTARY_CHARGE_C
from pvdplasmatwin.data import load_bundled_synthetic_dataset
from pvdplasmatwin.discharge import ArGlobalModel, ArGlobalParameters

params = ArGlobalParameters(
    volume_m3=0.01,
    effective_wall_loss_area_m2=0.05,
    absorbed_power_W=200.0,
    gas_pressure_Pa=0.5,
    gas_temperature_K=300.0,
    gas_exchange_frequency_per_s=10.0,
)
model = ArGlobalModel(load_bundled_synthetic_dataset(), params)

n_e = 1.0e16
n_g = params.reservoir_density_m3
w_e = 1.5 * n_e * ELEMENTARY_CHARGE_C * 3.0   # Te = 3 eV
y = np.array([n_e, n_g, w_e])

rhs = model.rhs(0.0, y)
jac = model.jacobian(0.0, y)
diag = model.diagnostics(y)
print(diag.electron_temperature_eV, diag.electron_energy_residual_W_m3)
```

含 Ar* 池：在 `ArGlobalParameters` 中设 `include_excited_pool=True`、`star_quench_frequency_per_s>0`，并在速率数据集中提供 `kind="stepwise_ionization"` 过程（或将该 ID 保持为 `None`）；状态向量变为 `[n_e, n_g, n_*, w_e]`。

---

## 9. 已知局限与 W3–W5 交接

- **没有生产求解器**：稳态根、瞬态积分、功率/气压扫描与求解器容差/步长敏感性由 W3 实现；W2 的测试内根求解不作为生产 API。
- **参数闭合依赖设备**：$A_{\mathrm{eff}}$、$h_l$、$f_{\mathrm{wall}}$、$E_{\mathrm{sheath}}$、$\nu_g$、$\nu_q$ 是有效闭合参数；必须随结果记录并在有限域内使用，不能当作普适材料常数。
- **Maxwell EEDF 假设**：磁控/ HiPIMS 可能显著非 Maxwell；EEDF 字段与表格化扩展留待后续版本（需升 schema/契约）。
- **合成速率数据**：当前内置数据集为 W1 合成基准；真实 Ar 速率/截面必须经 `ingest-rates` 本地摄取并在 W3/W5 记录来源、适用域与误差。公开 CI 不依赖受限数据。
- **无功率波形/二次电子分解/气体加热/空间效应/金属与分子化学**；这些分别属于后续阶段或扩展任务。

W3 将基于本核心实现稳态/瞬态求解器与验证；W4 将把模型结果写入 `PlasmaState` 并提供 CLI/最小 UI；W5 完成有限域核对与 Phase 1 闸门评审。
