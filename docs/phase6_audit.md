# Phase 6 架构与物理问题审查报告

更新：2026-12-30（Phase 6 交付）。本报告记录对 Phase 0–5 既有实现的架构、数据来源与物理闭合审查；审查以当前源码（`src/pvdplasmatwin/`）、测试与文档为依据。Phase 6 **不引入完整 PIC-MCC 或复杂 N₂/金属 CR 网络**，不改变 `PlasmaState v0.1` schema。

## 1. 审查范围与结论摘要

审查对象：`state/` 契约与导出、`discharge/` 纯 Ar/Ar–金属/HiPIMS 模型及求解器、`surface/` Berg 与双向耦合、`data/` 速率与靶资产、`inference/`、`app/`/`cli.py`、CI/文档/许可。

**总体结论**：既有方程/量纲/守恒与导出契约在合成基准范围内自洽；发现的主要问题是**数据可信度分类不完整（混合来源可能被误标为 `model_output`）**、**外部靶参数选择路径缺失**、**电学/靶通量一致性检查未作为一等验收对象**、**本机绝对 manifest 路径进入状态**以及若干文档/版本状态不一致。上述问题已在 Phase 6 修复或明确登记为阻塞/局限。

## 2. 架构审查

| 项目 | 发现 | Phase 6 处置 |
|---|---|---|
| 依赖方向 | `state/` 仅依赖 numpy；`discharge/`、`surface/`、`export/` 分层清晰；`app/`/`cli.py` 为编排层；无 ArSpecTwin/legacy 导入 | 保持；新增 `interop.py` 仅依赖 `state/`，文件适配不反向依赖 ArSpecTwin；新增 `data/credibility.py`、`capabilities.py`、`workflows.py`、`analysis.py` 符合分层 |
| 可信度分类 | 旧 `export.py` 仅按 Ar/金属速率 `origin` 判断状态，**忽略 `MetalTarget.origin`**；IRM 导出硬编码 `"synthetic_benchmark"` | 新增 `SOURCE_CLASSES` 六类 + 未分类外部 fallback；导出统一组合速率/靶/表面组件，任一 synthetic 即保持合成/混合状态；混合状态为 `mixed_synthetic_external_sources`，永不标 `model_output` |
| 外部数据选择 | 金属速率支持 `--ar-manifest/--metal-manifest`，但靶参数只能使用内置合成值；UI 只支持纯 Ar 本地 manifest | `data/metal_targets.py` 新增 `MetalTarget` 来源字段与 `load_target_manifest(..., allow_restricted_local=...)`；CLI/配置/工作台支持显式靶 manifest 与外部速率 manifest；受限数据仅在本地加载 |
| 状态 provenance | `manifest_path` 直接写入本机绝对路径；`rates` provenance 未含 `source_class`/license | 改为便携引用 `package://pvdplasmatwin/data/...` 或 `local://<filename>`；增加 `source_class`、license、sources、manifest SHA256；状态新增 `data_credibility`、`model_capability`、`physical_validation`、`uncertainty_status` |
| 配置/运行记录 | 只有 CLI 参数，无可复现实验配置与运行记录 | 新增 `DeviceConfig`/`ConditionConfig`（v0.1.0）与 `run_condition_config`，记录配置/设备 SHA256、数据选择/可信度、模型能力、求解摘要、状态 SHA256 |
| 契约 | `PlasmaState v0.1`；新增信息需避免破坏字段 | 未改变 schema 版本/字段/形状；新增数据全部在 `applicability`/`provenance`/`uncertainty` 中，schema 保持 `0.1.0`（ADR-0008） |
| 工程一致性 | `cli info` 仍称 Phase 5 not started；README/roadmap/architecture 多处旧状态；旧结果含本机绝对路径；无 LICENSE | 修复 `info`/文档/版本（软件版本 0.2.0）；CI 增加 3.11–3.13、ruff、compileall、wheel build；历史结果在 Phase 6 验证复跑时重写为便携路径；许可证仅给出建议（见 `license_review.md`），未擅自添加 LICENSE（Phase 7 所有者已确认 MIT，详见 `THIRD_PARTY_DATA.md`） |

## 3. 物理模型闭合审查

### 3.1 纯 Ar 0D 全局模型

- **方程/量纲**：电子粒子平衡 `dn_e/dt = k_iz n_e n_g - ν_wall n_e`；Ar 核平衡含储气线性交换；电子能量密度 `w_e = 1.5 n_e e T_e`（J/m³），`P_abs/V` 与非弹性/弹性/Bohm 壁面损失闭合；单位与 SI 约定一致（`electron_temperature_eV`、`gas_temperature_K`）。
- **守恒/边界**：求解器逐点粒子/Ar 核/能量闭合与瞬态累计追踪已验证（Phase 1 9/9）；Bohm 壁面损失使用有效壁面面积与 `h_l`，为明确有效闭合，不是几何解析解。
- **假设限制**：Maxwell EEDF；`Ar*` 为 `effective_lumped` 有效池、**不是光谱能级**；储气层线性交换；不含气体加热/空间输运。已在 `applicability.model_capability` 中声明。

### 3.2 Ar–Al/Cu DCMS（模式 A/B）

- **方程/量纲**：五态 `[n_Ar, n_Ar+, n_M, n_M+, w_e]`，准中性 `n_e=n_Ar+ + n_M+`；金属电离能量损失、金属中性损失/靶溅射源、两种离子各自 Bohm 壁面损失；模式 B `Γ_t = I/[e A_t (1+γ_see)]`，`P_abs=η_abs|V|I`，`E_i=V_p-V_target`（对地参考，溅射靶 `V_target<0`）。
- **符号/参考点**：靶电压采用对地有符号电势（溅射靶 `V_target<0`，正值活性输入被拒绝）；`V_p≥0` 为对地等离子体势；`E_i=V_p-V_target=|V_target|+V_p`。电压符号保留在 provenance。
- **一致性核验（Phase 6 新增 `discharge/consistency.py`）**：`operating_point_consistency` 校验 `I=eA_t(1+γ)Γ_t`、`P_abs=η|V|I`、`E_i`、SEE/溅射闭合及模型参数与操作点一致性；`metal_solution_consistency` 校验靶通量拆分 `target_loss_ar+target_loss_metal=target_ion_loss`、溅射源 `R_t Y`、电子/Ar/金属/能量逐点残差。实测：Mode B 操作点恒等式最大残差 `0.0`，金属解闭合最大残差 `1.65e-16`，Bohm/输入电流诊断比 `0.999993`（验证脚本 `P6-AUDIT-01`）。
- **重要闭合限制**：模式 B 中靶通量由输入电流和 SEE 闭合**施加**，0D 等离子体态反算的 Bohm 靶电流 `eA_t(1+γ)h_t(n_iA u_bA+n_iM u_bM)` 是独立诊断，**不被强制等于输入电流**。`ArMetalDiagnostics.target_current_ratio_bohm_to_measured` 及状态 provenance 记录该比值；本报告不将其误称为电流自洽求解。
- **假设限制**：线性/幂律溅射与截断线性 SEE 为有效闭合；金属弹性/激发/电荷交换未包含；Maxwell EEDF；无金属 CR/光谱。

### 3.3 双区 HiPIMS IRM 与周期波形

- **方程/量纲**：IR/bulk 各 5 态，10 维状态；逐区准中性 `n_e,z=n_iA,z+n_iM,z`；`T_e,z=2w_e,z/(3n_e,z e)`；IR↔bulk 重粒子交换按 `V_ir/V_bulk` 体积守恒；电子热交换 `p_ex_ir=ν_ee(w_ir-w_b)`、`p_ex_b=(V_ir/V_bulk)p_ex_ir`，全局体积加权和为 0；稀薄化将 IR Ar 以 `ν_rare n_g_ir` 移向 bulk 并保持 Ar 核守恒。
- **电学与功率分配**：逐样本 `E_i=V_p-V_target`、`Γ_t=I/[eA_t(1+γ)]`；`P_elec=|V|I`、`P_plasma_pot=V_p I`、`P_ion_target+P_see_sheath=P_elec+P_plasma_pot=I E_i`；`P_see_e=η_see P_see_sheath`，`P_other_e=η_other(P_elec-P_see_sheath)`，`P_abs=P_see_e+P_other_e≤P_elec`；`P_abs` 按 `other_heating_ir_fraction` 分配到两区。`hipims_electrical_consistency` 对波形采样逐项核验，实测最大残差 `1.52e-16`；当 `η_see=η_other=η_abs, V_p=0` 时退化为 `P_abs=η_abs|V|I`（Phase 3 已验证）。
- **重复能量计数检查**：吸收功率仅由 `P_see_e+P_other_e` 注入电子能量方程，不再叠加 `P_see_sheath` 或 `|V|I`；`P_abs≤P_elec` 在验证中检查（最大溢出 ≤1e-9 W 量级）。
- **速率适用域与余辉外推**：求解器速率插值表范围 `[0.03, 15] eV`（PCHIP），合成速率数据声明适用域 `[1, 5] eV`；`Te<0.03 eV` 冷端返回 0，`0.03–1 eV` 属于 PCHIP 外推。Phase 6 在 `hipims_solution_consistency`/状态 `applicability.afterglow_extrapolation_flagged`/provenance `rate_validity_and_extrapolation` 中显式记录低于适用域的 time/zone 比例，不将其表述为经评估数据支持。
- **假设限制**：双区 0D 还原（无空间/PIC）；稀薄化/自溅射/SEE 效率为有效闭合；无逐时/逐区 EEDF（`eedf=None`）；无 N₂ 化学/金属 CR。

### 3.4 Berg 表面与双向耦合

- **方程/量纲**：三态 `[p_RG, θ_t, θ_s]`；Hertz-Knudsen 反应气体通量、靶/收集面化学吸附、金属/化合物溅射与沉积、抽气 Q 平衡；守恒预算与 legacy 金标准回归（Phase 4 8/8）。
- **耦合与可信度**：PlasmaState 提供离子通量/能量/IR-bulk 稀薄化；Berg 反馈金属产额因子/SEE 因子；稳态迭代收敛与守恒已验。Phase 6 修复：耦合导出的综合可信度现在包含**表面参数组件**（默认 `al_n2_synthetic` 为 synthetic；legacy 文献 O₂ 仅回归且标为局部 literature），不会因放电速率非合成而掩盖表面合成参数。
- **限制**：默认 N₂/AlN 表面参数全部为合成有效值；详细 N/N₂ 化学、空间/亚表面动力学、脉冲分辨耦合未包含；N₂/覆盖率存于耦合 provenance/结果而非 PlasmaState schema。

### 3.5 模式 C 同化与导出

- 观测模型/渐进融合/代理边界/物理精修/UQ 已在 Phase 5 验证；Phase 6 仅补充模型能力声明引用，并确认合成观测/标定/噪声状态为 `synthetic_benchmark`。无端到端黑箱模型。

## 4. 已修复问题清单

| 编号 | 问题 | 严重度 | 修复/登记 |
|---|---|---|---|
| F1 | 导出可信度忽略靶/表面合成组件，可能把混合来源误标为 `model_output` | 高 | `export.py` + `data/credibility.py` 保守组合；新增测试 `test_mixed_export_includes_target_and_records_credibility` |
| F2 | IRM 导出硬编码 `synthetic_benchmark`，外部非合成输入也被误标 | 中 | 改为基于 Ar/金属/靶组件组合的可信度状态 |
| F3 | 状态 provenance `manifest_path` 写入本机绝对路径 | 中 | 便携引用 `package://`/`local://`；Phase 6 产物不再含本机绝对路径 |
| F4 | 外部靶参数无法显式选择，仅内置合成 | 高 | `load_target_manifest` + CLI `--target-manifest` + 配置/工作台选择 |
| F5 | 模式 B/IRM 电学一致性只存在于公式推导，无独立核验 API/验收 | 中 | 新增 `discharge/consistency.py` 与 Phase 6 检查 `P6-AUDIT-01` |
| F6 | 余辉低 Te 低于适用域在状态中仅有汇总 `within_rates_validity` | 中 | 增加状态 applicability/provenance 显式标志与 lower-validity fraction；验证脚本记录 |
| F7 | `cli info`/README/roadmap/architecture 状态与版本不一致 | 低 | 版本 0.2.0、文档统一 Phase 0–6 状态与物理验证阻塞声明 |
| F8 | 无标准化设备/工况配置与运行记录 | 中 | `workflows.py` + `examples/configs/` + `run-case` + run record hashes |
| F9 | HiPIMS 仅参数化梯形波形，无真实 CSV 导入策略 | 高 | `discharge/waveform_io.py` + CLI/配置/工作台支持显式单位/极性/周期/端点/异常值/重采样 |
| F10 | 无 ArSpecTwin 文件接口规范/样例 | 中 | `interop.py` + `docs/interop/arspec_cr_request_v0.1.md` + 样例 JSON + 契约测试；无运行期依赖 |
| F11 | 无许可证文件/声明，易产生授权歧义 | 中 | `docs/license_review.md` 给出 MIT/Apache-2.0 建议与第三方数据边界；**未擅自添加 LICENSE** |

## 5. 未闭合/明确排除项

- 完整 PIC-MCC、空间分辨/磁控几何、第一性原理气体加热与膨胀；
- 详细 N/N₂⁺ 等离子体化学、N₂/金属 CR 与光谱正演/标定；
- 逐时/逐区 EEDF（PlasmaState v0.1 限制，需升版 + ADR + 迁移）；
- 真实实验/装置数据与独立文献基准定量物理验证（**BLOCKED**，见 `docs/validation_phase6.md`）；
- 真实材料/表面/诊断参数（未伪造；全部需许可核验与本地摄取）；
- 设备连接、自动控制/闭环与多目标鲁棒工艺优化。

## 6. 参考文件

- `src/pvdplasmatwin/data/credibility.py`、`data/requirements.py`、`data/benchmarks.py`、`capabilities.py`
- `src/pvdplasmatwin/discharge/consistency.py`、`discharge/waveform_io.py`
- `src/pvdplasmatwin/workflows.py`、`interop.py`、`analysis.py`
- `src/pvdplasmatwin/app/unified_workbench.py`
- `results/phase6/tables/physics_audit_checks.csv`、`physics_audit_details.json`
- `docs/data_requirements.md`、`docs/validation_phase6.md`、`docs/interop/arspec_cr_request_v0.1.md`
