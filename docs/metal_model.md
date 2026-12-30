# Ar–Al/Cu DCMS 0D 全局模型与模式 B（Phase 2）

更新：2026-12-30。实现：`src/pvdplasmatwin/discharge/global_ar_metal.py`、`metal_solver.py`、`inference/electrical_identifiability.py`、`inference/least_squares.py`、`inference/uq.py`。验证证据见 [docs/validation_phase2.md](validation_phase2.md) 与 [results/phase2_report.md](../results/phase2_report.md)。

> **范围声明**：公开仓库内置的 Al/Cu 电离截面与靶产额/二次电子产额参数均为显式标记的 **synthetic** 数据，仅用于数值与流程验证；**不是**真实 Al/Cu 材料数据，也**不是**真实装置定量验证。金属 CR 与光学发射光谱不在本阶段范围（另立任务）。

## 1. 状态与准中性

状态向量（SI）：

```text
[n_g (Ar), n_iA (Ar+), n_m (M), n_iM (M+), w_e (J/m^3)]
```

其中 `M = Al 或 Cu`，`w_e = 1.5 n_e e T_e`（`T_e` 单位 eV）。电子密度由准中性代数约束给出：

```text
n_e = n_iA + n_iM
T_e = 2 w_e / (3 n_e e)
```

与 Phase 1 纯 Ar 模型不同，金属模型显式区分两种一价正离子，不使用电子密度作为独立状态；电子粒子平衡是两离子方程之和。可选有效 `Ar*` 池未与本模型组合（见有限域排除项 E4）。

## 2. 反应与粒子平衡

使用的速率过程（W1 `RateDataset`，Maxwell EEDF 积分）：

- Ar：`ar_elastic_momentum_transfer`、`ar_ionization`、`ar_excitation_lumped`（纯 Ar 约化/不会与 Ar* 池混用）；
- 金属：目标对应的 `al_ionization` 或 `cu_ionization`（合成数据第一电离阈值 5.99 / 7.73 eV；能量损失等于电离阈值）。

靶边界（模式 B 或模式 A 给出靶总离子通量密度 `Γ_t [m^-2 s^-1]` 与离子轰击能量 `E_i [eV]`）：

```text
R_t = (A_t / V) Γ_t                         [m^-3 s^-1]
S_M = R_t Y_M(E_i)                          [m^-3 s^-1]
ν_wall,s = (h_l A_wall / V) sqrt(e T_e / m_s),  s ∈ {Ar+, M+}
```

靶物种损失按体区离子密度份额分配：

```text
target_loss_Ar = R_t n_iA / n_e
target_loss_M  = R_t n_iM / n_e
```

OED：

```text
dn_g/dt  = ν_g (n_res - n_g) - k_iz_Ar n_e n_g + ν_wall,Ar n_iA + R_t n_iA/n_e
dn_iA/dt = k_iz_Ar n_e n_g - ν_wall,Ar n_iA - R_t n_iA/n_e
dn_m/dt  = S_M - k_iz_M n_e n_m - ν_m n_m
dn_iM/dt = k_iz_M n_e n_m - ν_wall,M n_iM - R_t n_iM/n_e
```

其中 `n_res = p / (k_B T_g)`，`ν_g` 为线性储气层交换频率，`ν_m` 为有效金属中性损失频率（沉积/输运到壁面/基底，显式闭合参数）。`Ar+` 在壁面/靶损失时回到基态 `Ar`；金属原子/离子离开等离子体后视为沉积/移除，不再返回。

粒子平衡恒等式（逐点与累计检查）：

- 电子粒子：`d n_e/dt = (dn_iA/dt + dn_iM/dt) = k_iz_Ar n_e n_g + k_iz_M n_e n_m - (wall_loss_Ar + wall_loss_M + R_t)`；
- Ar 核：`d(n_g+n_iA)/dt = ν_g (n_res - n_g)`（壁面/靶返回与电离项抵消）；
- 金属核：`d(n_m+n_iM)/dt = S_M - ν_m n_m - ν_wall,M n_iM - R_t n_iM/n_e`。

## 3. 电子能量平衡

```text
dw_e/dt = P_abs/V
          - e n_e n_g (k_iz_Ar E_iz,Ar + k_exc,Ar E_exc,Ar)
          - e n_e n_m k_iz_M E_iz,M
          - (2 m_e / m_Ar) k_el,Ar n_g w_e
          - e (f_wall T_e + E_sheath) (wall_loss_Ar + wall_loss_M + R_t)
```

- 金属电离能量损失按数据集 `energy_loss_eV` 计入；Phase 2 未包含金属弹性/激发损失与电荷交换（排除项 E5）。
- 壁面/靶对电子-离子对的能量损失使用统一有效 `ε_wall = f_wall T_e + E_sheath`；`E_sheath` 为有效闭合参数，**不**把数百 eV 的靶偏压直接当作电子热能损失。
- 模式 B 的吸收功率 `P_abs` 已包含二次电子加速等总有效功率；不再额外叠加二次电子加热项，避免重复计数。

## 4. 靶产额与二次电子产额闭合

`MetalTarget`（`src/pvdplasmatwin/data/metal_targets.py`，内置参数文件 `data/manifests/ar_metal_synthetic_targets_v0.1.json`）：

```text
Y_M(E) = 0,                                                    E <= E_th
       = Y_ref * ((E - E_th)/(E_ref - E_th))^p,                E >  E_th

γ_se(E) = clip(γ_ref * (E - E_γ,th)/(E_γ,ref - E_γ,th), 0, γ_max)
```

内置合成参数（Al：Y_ref=0.6 @300 eV，γ_ref=0.10 @300 eV，阈值 25 eV；Cu：Y_ref=1.2，γ_ref=0.12）仅用于验证模型结构与电学约束，**不是**评估过的材料产额；超过参考能量的线性/幂律外推是模型闭合，需真实数据替换与标定。`origin="synthetic"` 写入导出状态 provenance。

## 5. 模式 B DC 电学映射

`dcms_electrical_operating_point(target, voltage_V, current_A, target_area_m2, power_coupling_efficiency, plasma_potential_V)`：

```text
E_i   = max(0, V_plasma - V_target)                     [eV]   (V_target<0 ground-referenced; |V_target|+V_plasma)
γ     = γ_se(E_i)
Γ_t   = I / [e A_t (1 + γ)]                             [m^-2 s^-1]
Y     = Y_M(E_i)
P_abs = η_abs |V| I                                     [W]
```

恒等式检查：`P_abs = η_abs |V| I`；`I = e A_t (1+γ) Γ_t`（导出 `metal_steady_to_plasma_state` / `metal_transient_to_plasma_state` 在 mode B 下校验两者，不匹配时拒绝导出）。

**显式闭合假设**：DC 平均靶电流视为离子主导并乘以 `(1+γ)` 二次电子倍增；不解析电子电流份额、靶鞘层、磁控管几何或波形。模型另外诊断 `I_bohm = e A_t (1+γ) h_target (n_iA u_B,Ar + n_iM u_B,M)`，但不强制 `I_bohm = I`（0D 闭合下 `I_bohm/I` 为诊断量，见有限域 E7）。

模式 A 接受直接输入 `absorbed_power_W`、`target_ion_flux_m2_s`、`ion_impact_energy_eV`，用于无 V/I 约束的过程驱动案例；CLI `metal-steady --mode A` 提供此入口。

## 6. 求解器

`src/pvdplasmatwin/discharge/metal_solver.py`：

- `solve_steady_metal`：对数状态有界 `least_squares`（行缩放、物理初值、精修、线性稳定性）；正稳态残差阈值 `1e-8`。
- `run_metal_voltage_scan`：固定 DC 电流的模式 B 电压扫描（续算、失败行记录）。
- `simulate_metal_transient`：对数/物理坐标 `solve_ivp`；附加 7 个累计诊断状态（电子源/损失、Ar 外部交换、金属源/损失、能量输入/损失），直接检查电子/Ar/金属/能量闭合。默认 `BDF`（Radau 在未缩放累计诊断状态上较慢；BDF 在验证案例中闭合误差 `<1e-8`）。
- 有限差分 Jacobian（相对步长 `1e-6`），验证中与 `5e-5` 步长对比相对 Frobenius 差 `<1e-8`，稳态最大实部特征值 `<0`。

## 7. 导出与 CLI

- `metal_steady_to_plasma_state` / `metal_transient_to_plasma_state`（`src/pvdplasmatwin/export.py`）：输出 `Ar, Ar+, M, M+` 物种；`electron_density_m3 = n_Ar+ + n_M+`；`zones[0].target_area_m2` 记录靶面积；稳态带 Maxwell EEDF，瞬态无 EEDF；provenance 记录模式 B 开关量、靶闭合、双速率数据集、假设与数据来源；`applicability.metal_spectra_or_cr_included=false`、`status="synthetic_benchmark"`。无需修改 `PlasmaState v0.1` schema。
- CLI：
  - `pvdplasmatwin.cli metal-steady --target Al --mode B --voltage-V -350 --current-A 2 --efficiency 0.7 --edge-to-center 0.5 --target-edge-to-center 0.92 --gas-exchange-per-s 50 --state-out out/al.json`
  - `pvdplasmatwin.cli metal-transient ... --duration-s 0.01 --n-times 5`
  - `pvdplasmatwin.cli metal-scan --target Cu --mode B --voltages -300 -400 -500 --csv-out out/scan.csv`
  - `--ar-manifest` / `--metal-manifest` / `--allow-restricted-local` 可替换为本地数据；自定义真实靶参数通过 Python API 构造 `MetalTarget`（带 `origin`/`notes` 与据来源）传入 `ArMetalGlobalModel`。
- Streamlit 四标签工作区当前仍为 Phase 1 纯 Ar 案例；Phase 2 通过核心 API/CLI/导出/验证脚本交付（G2 无 UI 要求）。

## 8. 数据与来源

- 合成金属速率：`data/manifests/ar_metal_synthetic_rate_benchmark_v0.1.manifest.json` + `data/rates/ar_metal_synthetic_rate_benchmark_v0.1.data.json`（`scripts/build_synthetic_metal_rate_dataset.py`，LF 换行确保 sha256 一致；`origin="synthetic"`、`redistributable=true`）。
- 合成靶闭合：`data/manifests/ar_metal_synthetic_targets_v0.1.json`（`origin="synthetic"`，非评估材料常数）。
- 真实 Al/Cu 截面与靶产额/SEE 需通过本地 `data_local/` 摄取或代码内显式 `MetalTarget` 替换，并保持来源/版本/许可/适用域记录；不得把内置合成参数表述为真实数据。

## 9. 已知局限 / 未闭合项

- 无真实 Al/Cu 原子/表面数据；无真实装置验证。
- 靶电流离子主导闭合，无电子电流分解、鞘层/磁控几何、波形/脉冲、HiPIMS 二次电子加热（Phase 3）。
- 无金属弹性/激发损失、电荷交换、自溅射、表面返回；未与有效 Ar* 池组合。
- 无金属 CR/光谱（另立任务）；无 ArSpecTwin 依赖或调用。
- 溅射产额/SEE 为有效分段线性/幂律闭合，需真实数据替换/校准。

## Phase 6 补充：模式 B 一致性与外部靶

- 新增 `discharge/consistency.py::operating_point_consistency` 与 `metal_solution_consistency`，独立核验 `E_i=V_p-V_target`（对地参考、`V_target<0`、`V_p≥0`）、`Γ_t=I/[eA_t(1+γ)]`、`P_abs=η|V|I`、SEE/溅射闭合与粒子/能量/溅射源残差；验证脚本记录残差 `<1e-9`/`<1e-8`。
- 明确闭合限制：模式 B 由输入电流与 SEE 施加靶通量；0D 状态反算的 Bohm 靶电流仅作诊断，记录 `target_current_ratio_bohm_to_measured`，不强制与输入电流相等。
- 靶参数可通过 `load_target_manifest` / CLI `--target-manifest` 显式提供；状态可信度同时纳入 Ar 速率、金属速率与靶参数组件，混合来源标为 `mixed_synthetic_external_sources`。

## Phase 7 文献靶闭合与真实金属电离

- `MetalTarget` 新增可选 `sputter_model="power_law_fit"`（`Y=a E^b`，`sputter_fit_a/b`）与自溅射拟合（`self_sputter_fit_a/b`、`self_sputter_yield_ratio(E)`），原 `threshold_power` 合成闭合保持默认兼容。公开 CC BY 4.0 文献资产 `ar_al_cu_literature_targets_v0.1` 提供 Al/Cu Ar⁺ 与自离子拟合参数（Gudmundsson 2020/Anders 2010）及通用清洁/污染金属 SEE 参考；SEE 非材料专属。
- 真实 Al/Cu 电离截面来自本地受限 NIFS ALADDIN（`ar_metal_nifs_aladdin_20261230`）；与真实 Ar 数据组合时 Module 级基准见 `results/phase7/tables/benchmark_dcms_real_and_synthetic.csv`。有效闭合参数未标定，状态可信度为 `mixed_synthetic_external_sources`。
