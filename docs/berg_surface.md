# Berg 反应溅射表面模型与 PlasmaState 双向耦合（Phase 4）

更新：2026-12-30。实现：`src/pvdplasmatwin/surface/`（`parameters.py`、`berg.py`、`protocols.py`、`solver.py`、`inference.py`、`coupling.py`）；CLI `berg-branch`、`berg-coupled`；验证脚本 `scripts/run_phase4_validation.py`。验证证据：[docs/validation_phase4.md](validation_phase4.md)、[results/phase4_report.md](../results/phase4_report.md)。决策：[ADR-0006](decisions/ADR-0006-phase4-berg-surface-coupling-and-n2-boundaries.md)。

> **范围声明**：Phase 4 将 legacy PVDStateLab 的 Berg 反应溅射模型迁入 `surface/`，默认案例为**明确标记的合成 Ar–N₂–Al (AlN, z=1)** 参数；legacy 的 O₂ z=2 案例仅用于迁移回归。未使用真实 Al–N₂/AlN 表面数据，未进行真实反应溅射装置验证；不解析详细 N/N₂ 等离子体化学、N₂ CR/光谱或空间表面动力学。

## 1. 迁移范围与 legacy 回归

从 `legacy/pvdstatelab`（归档标签 `pvdstatelab-v0.1.0`，不修改、不导入）迁入：

- `BergParameters`（SI 参数与 sccm/L/cm²/mA·cm⁻² 单位换算；新增 `surface_rarefaction_factor` 有效因子，默认 1.0 时与 legacy 逐位一致）；
- 三态动态 Berg 方程 `[p_RG (Pa), θ_t, θ_s]`、解析 Jacobian、派生通量/相对沉积通量/薄膜化合物分数代理、模式分类、六态累计反应气体守恒预算；
- 稳态分支 `Q(p)`、鞍结折叠（`upper_flow_fold`/`lower_flow_fold`）、全部稳态根、解析线性稳定性与分支选择；
- 流量协议（阶梯/线性斜坡）、动态积分与累计守恒、双向扫描/跃迁检测、稳态一致性；
- 合成观测生成（`p_Pa`、`rel_flux`、`oes` 代理，独立高斯噪声，默认噪声配置）、有界 NLS 反演（基于共享 `inference` 层）、轮廓似然、留出验证、OES-only 不可辨识基准。

**Legacy 回归基准**：`results/phase4/tables/legacy_regression_reference.json` 由归档 legacy 代码与既有结果表生成（来源与说明写入文件 provenance）。新实现在测试/验证中直接读取该 JSON 基准，不 import legacy。实测：O₂ synthetic_lab 与 literature_berg2005 折叠点/根最大相对误差 0；动态阶跃终态偏差 0（累计守恒闭合 `2.2e-14`）；200 s 双向扫描跃迁流量差 0 sccm；反演估计与 legacy 最大相对差 `6.3e-7`，验证 RMSE/σ 与 legacy 一致至 `<1e-6`；OES-only 基准实用秩 1、相关 `|r|=1`、两起点 p* 与 legacy 完全一致、95% 轮廓区间完全无界。

**案例**：
- `al_n2_synthetic`（默认）：N₂（摩尔质量 0.0280134 kg/mol，标准物理常数），AlN `z=1`，其余粘附系数/产额/位点密度为合成有效参数（`S_p=15 L/s, V=40 L, A_t=80 cm², A_s=2000 cm², J_i=40 A/m², α_t=0.15, α_s=0.08, Y_m=0.9, Y_c=0.10, n=1e19 m^-2, T=300 K, γ_see=0`）。
- `legacy_synthetic_o2`：legacy synthetic_lab 原参数（O₂ z=2），仅回归。
- `legacy_literature_o2`：legacy literature_berg2005（S_p=80 L/s, A_t=150 cm², A_s=2500 cm², I_D=0.5 A, Y_m=1.5, Y_c=0.3 等，转引自 Gudmundsson 2020 / Berg & Nyberg 2005），仅回归。

## 2. Berg 方程与 N₂ 降阶化学

状态 `y=[p, θ_t, θ_s]`，双原子反应气体 X₂ 形成化合物 MX_z。有效 Hertz–Knudsen 通量：

```text
Γ_RG = f_rare * κ * p,  κ = 1/sqrt(2π m k_B T),  m = M/N_A
Φ_i  = J_i / [e (1 + γ_see)]
```

其中 `f_rare = surface_rarefaction_factor`（默认 1；耦合时来自 PlasmaState 的气体稀薄化因子）。方程：

```text
dp/dt = (1/V) [ Q - S_p p - k_B T Γ_RG ( α_t A_t (1-θ_t) + α_s A_s (1-θ_s) ) ]

dθ_t/dt = (1/n_t) [ (2/z) α_t Γ_RG (1-θ_t) - Φ_i Y_c θ_t ]

dθ_s/dt = (1/n_s) [ (2/z) α_s Γ_RG (1-θ_s)
                    - (A_t/A_s) Φ_i Y_m (1-θ_t) θ_s
                    + (A_t/A_s) Φ_i Y_c θ_t (1-θ_s) ]
```

**N₂–AlN 降阶边界**（Phase 4）：
- 反应气体为双原子 N₂ 分子，化合物 AlN 取 `z=1`（每个 AlN 位点含 1 个 Al + 1 个 N）；每个化合物位点对应 `z/2=0.5` 个 N₂ 分子（1 个 N 原子）。
- 只解析气相分子分压 `p` 与两个覆盖率 `θ_t, θ_s`；不解析 N/N₂⁺/N⁺ 等离子体物种、N₂ 振动/电子激发态、表面扩散、离子注入/敲出、亚表面成分、靶再沉积、化合物层厚度。Ar/Al/e 放电状态仍由 Phase 2/3 的 PlasmaState 提供。
- N 原子衡算在稳态闭合：靶面 N 消耗 `2 × target_chemisorption` = 化合物溅射释放 `z Φ_i Y_c θ_t A_t`；`target_reactive_release_equiv_molecules_s = (z/2) Φ_i Y_c θ_t A_t`。验证中气相分子平衡、靶 N 平衡与释放恒等式误差均 `<1e-14`。
- 派生输出（SI）：`gamma_reactive_m2_s`（有效）、`gamma_reactive_ideal_m2_s`、`ion_flux_m2_s`、`target/collector_chemisorption_molecules_s`、`pump_molecules_s`、`target_metal_sputter_flux_m2_s`、`target_compound_sputter_flux_m2_s`、`collector_*_deposition_flux_m2_s`、`relative_deposition_flux`、`film_compound_fraction_proxy`、`target_effective_metal_yield_factor`、`target_reactive_release_equiv_molecules_s`。

**稳态闭式**：`θ_t(p)=p/(p+p_t^*)`，`p_t^*=(z/2)Φ_i Y_c/(α_t κ_eff)`；`θ_s` 由生成/金属埋藏/化合物沉积平衡给出；`Q(p)=S_p p + k_B T Γ_RG[α_t A_t(1-θ_t)+α_s A_s(1-θ_s)]` 为 S 形曲线；折叠点由局部极值检测与有界标量极小化精化。`classify_mode` 阈值（θ_t≤0.1 金属、≥0.9 化合物、其余过渡）是报告用操作定义，不是相变判据。

## 3. 合成 Ar–N₂–Al 迟滞与工艺窗口

`al_n2_synthetic` 分支存在双稳窗口：Q_lower=`0.6634 sccm`、Q_upper=`0.9499 sccm`、宽度 `0.2864 sccm`；Q=0.80 sccm 有三个稳态根：θ_t=0.300（稳定，过渡态）、0.726（不稳定）、0.946（稳定，化合物态）。抽速 7.5→15→30 L/s 时窗口宽度 `0.390→0.286→0.160 sccm` 单调收窄。工艺窗口表见 `results/phase4/tables/n2_process_window.csv`。

## 4. PlasmaState ↔ Berg 双向耦合

`src/pvdplasmatwin/surface/coupling.py`：

### 4.1 PlasmaState → 表面边界

`extract_plasma_boundary_inputs(state, zone_id=None, ..., aggregation="flux_weighted_mean")`：

- **子区**：默认选 `IR`（若存在）否则第一个 zone。
- **靶离子通量**：若 state 有 `current_A`、`voltage_V`、provenance `target` 闭合参数与 zone `target_area_m2`，按与 Phase 2/3 一致的靶闭合重建：
  `E_i=max(0,V_p-V_target)`（`V_target<0` 对地参考），`γ=γ_se(E_i)`，`Φ_i(t)=|I(t)|/[e A_t (1+γ(t))]`（`I=0` 时为 0）；否则回退 provenance `electrical_operating_point.target_ion_flux_m2_s`，或使用显式 `ion_flux_m2_s` 覆盖；否则报错（不静默猜测）。
- **离子轰击能量**：显式覆盖，或 `E_i(t)=max(0,V_p-V_target(t))`（对地参考，靶偏压 `V_target<0`；即 `|V_target|+V_p`），或 provenance 标量。
- **气体稀薄化因子**：显式覆盖；若 state 同时含 `IR` 与 `bulk` 区且含 `Ar`，取 `f_rare(t)=clip(n_Ar(IR)/n_Ar(bulk), 1e-6, 1]`；单区状态取 1（注明无稀薄化参考）。该因子作为有效系数乘在 Berg 表面 Hertz–Knudsen 通量上（靶与收集面统一有效闭合）。
- **有效聚合**（默认 `flux_weighted_mean`）：`Φ_eff = ∫Φ dt / T`（时间平均）；`E_eff = ∫Φ E dt / ∫Φ dt`；`f_eff = ∫Φ f_rare dt / ∫Φ dt`；稳态单点退化为其值。`aggregation="mean"` 或 `"peak"` 可选。该聚合把 Phase 3 脉冲状态降阶为稳态 Berg 的有效边界（未做脉冲分辨表面动力学，有限域 E5）。

### 4.2 边界 → Berg 参数

`effective_berg_parameters(base_params, boundary, target, reference_ion_energy_eV=300, scale_surface_yields_by_ion_energy=True)`：

- `J_i = e Φ_eff` 且 `γ_see=0`，使 `ion_flux_m2_s = Φ_eff`；
- 可选按离子能量缩放产额：`factor = Y_M(E_eff)/Y_M(E_ref)`（来自 `MetalTarget.sputter_yield`，低于阈值时报错；参考能量默认 300 eV 为合成闭合），`Y_m,Y_c` 同乘该因子；
- `surface_rarefaction_factor = base * f_eff`。

### 4.3 表面 → 放电反馈

`surface_feedback_descriptors(...)`：

```text
metal_yield_factor = (1-θ_t) + (Y_c/Y_m) θ_t = relative_deposition_flux
see_yield_factor   = (1-θ_t) + r_see θ_t        (r_see = compound_to_metal_see_ratio, 默认 0.7 合成)
effective_metal_sputter_yield = Y_m * metal_yield_factor
```

`effective_metal_sputter_yield` 的总金属通量因子缩放靶金属产额（Phase 2 金属模型建靶时 `sputter_yield_ref` 乘 `metal_yield_factor`）；`see_yield_factor` 缩放靶 SEE 闭合（`gamma_see_ref` 乘该因子），从而改变 Mode B 靶离子通量与 SEE 加热，形成非线性双向反馈。`r_see=0.7` 是合成有效参数，不是真实 AlN/Al SEE 比；需真实数据替换。

### 4.4 耦合迭代（`solve_coupled_plasma_surface`）

专门用于 Phase 2 Ar–Al/Cu Mode B 稳态求解器 + Berg 稳态：每轮用当前反馈因子构造有效靶 → `build_mode_b_model` → `solve_steady_metal` → 导出 `PlasmaState` → 提取边界 → 有效 Berg 参数 → 求该流量/分支的全部稳态并选分支 → 计算反馈；以 `metal_yield_factor`/`see_yield_factor` 与等离子体 Te/ne 变化为收敛判据（默认 `tolerance=1e-5`, `max_iterations=25`, `relaxation∈(0,1]`）；同时要求耦合几何靶面积一致。收敛后重新导出带完整 provenance 的 `PlasmaState`；`CoupledPlasmaSurfaceResult` 返回等离子体状态、稳态解、有效靶、Berg 有效参数/状态/反馈、迭代历史与守恒指标。`PlasmaState v0.1` schema 不变；反应气体分压/覆盖率/反馈保存于 `provenance["plasma_surface_coupling"]` 与 `applicability.surface_coupling` 及返回对象（ADR-0006）。

**验证基线**（V=-350 V, I=0.32 A, η=0.7, 靶 80 cm², 10 L 腔体, p=0.5 Pa, Q_N2=0.80 sccm, low_p 分支）：4 次迭代收敛，反馈残余 `5.4e-7`；θ_t=0.270、θ_s=0.442（transition），p_RG=`1.14e-3 Pa`；金属产额反馈因子 0.760、SEE 反馈因子 0.919；放电 Te=2.505 eV、ne=`1.50e17 m^-3`、金属离子份额 0.0439；等离子体缩放闭合 `8.4e-17`、Berg 平衡 `3.2e-16`。Phase 3 HiPIMS 周期状态（201 点，IR/bulk）提取：通量加权有效离子能量 589.8 eV、平均离子通量 `8.35e20 m^-2 s^-1`、有效稀薄化因子 0.621；由此边界驱动 Berg 表面响应守恒 `<1e-12`。

## 5. 反演与可辨识性迁移

`surface/inference.py` 复用 Phase 2 建立的 `inference` 有界 NLS/轮廓似然工具，提供：`generate_synthetic_observations`（与 legacy 相同噪声模型与 random 调用次序）、`prepare_observations`、`fit_berg_parameters`（返回 `BergFitResult`：参数、标准误、相关、秩、条件数、reduced χ²、留出预测工具）、`profile_berg_parameter`、`evaluate_berg_predictions`、`fit_steady_oes_benchmark`。Legacy 回归实测：O₂ synthetic_lab 3 参数拟合秩 3、条件数 20.1、reduced χ²=0.918、与 legacy 估计最大相对差 `6.3e-7`、验证 RMSE/σ=0.9872；OES-only 基准（压力受控、仅 θ_t(p)）实用秩 1、不可辨识、相关 −1、两起点均给出 p*=`0.006189 Pa`，95% 轮廓区间 [0.05,0.50] 上下无界。`inference.least_squares_identifiability` 新增可选 `relative_rank_tolerance`（默认行为不变），用于实用秩判定。

## 6. CLI

- `python -m pvdplasmatwin.cli berg-branch --case al_n2_synthetic --flow-sccm 0.8 [--csv-out ...]`：输出指定案例的迟滞指标、折叠点、稳态根与分支 CSV。
- `python -m pvdplasmatwin.cli berg-coupled [--target Al] [--flow-sccm 0.80] [--branch low_p] [--voltage-V -350 --current-A 0.32 --efficiency 0.7 --target-area-cm2 80 ...] [--state-out ...] [--iterations-csv-out ...]`：运行 Ar–N₂–Al 双向耦合，输出摘要、迭代记录与耦合 `PlasmaState`。

## 7. 已知局限

- 合成 Ar–N₂–Al 参数与 legacy O₂ 回归；无真实 Al–N₂/AlN 表面数据或真实装置验证。
- N₂ 仅为降阶分子反应气体；无 N/N₂⁺/N⁺、振动/电子态、N₂ CR/光谱、空间/亚表面/注入/扩散、靶再沉积与化合物层厚度。
- 仅稳态双向耦合；Phase 3 脉冲状态降阶为通量时间平均、通量加权能量/稀薄化有效边界；无脉冲分辨表面覆盖率动力学。
- `PlasmaState v0.1` 无 N/N₂ 字段，schema 不变（ADR-0006）；如未来纳入需升版 + ADR/契约测试/迁移。
- 无金属 CR/光谱、无 ArSpecTwin 依赖；Phase 5 数据同化/AI 尚未启动。
