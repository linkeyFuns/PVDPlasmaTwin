# 开发路线图（Phase 0–5）

更新：2026-12-30。当前状态：**Phase 0、Phase 1（纯 Ar 0D 全局模型 MVP，W1–W5）与 Phase 2（Ar–Al/Cu DCMS + 模式 B）均已完成（合成基准范围）；Phase 3 尚未启动，需用户明确确认**。

> **边界**：Phase 1 与 Phase 2 所有验证均使用内置**合成**速率数据与解析/合成参考；Phase 2 的 Al/Cu 靶产额与二次电子产额参数同样为显式 `synthetic` 闭合，未使用真实 Al/Cu 数据、未进行真实装置定量验证。Phase 1 G1：**在合成/解析基准范围内通过**（9/9 脚本检查、pytest、AppTest、无头健康检查、CI）；Phase 2 G2：**`PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`**（8/8 脚本检查；见 [validation_phase2.md](validation_phase2.md)）。开放项：真实 Ar/Al/Cu 数据核对、真实装置验证、波形/HiPIMS（Phase 3）、金属 CR/光谱（另立任务）。

## 已确认决策

1. 原 `PVDStateLab` 仓库改名为 `PVDPlasmaTwin`，旧版本标签 `pvdstatelab-v0.1.0`，旧代码归档 `legacy/pvdstatelab/`。
2. Phase 1 独立开发，不依赖、不调用、不导入 ArSpecTwin；未来协作仅走版本化文件契约，另立任务设计。
3. Phase 1 接受 `Ar / Ar+ / e + Maxwell EEDF`，`Ar*` 作为可选的 `effective_lumped` 有效池（不是光谱能级）。
4. Al/Cu 金属 CR 与光谱另立任务；Phase 2 完成金属放电状态、模式 B 电学约束、UQ/可辨识性，不包含金属 CR/光谱。
5. 本项目为多 Agent 协作项目：以 `AGENTS.md`、`PlasmaState` 契约、阶段闸门与 PR 模板约束协作。

## 阶段状态

| 阶段 | 目标 | 状态 | 主要交付 |
|---|---|---|---|
| Phase 0 | 仓库改名、归档、规范、契约、CI | **已完成** | `pvdplasmatwin` 包、PlasmaState v0.1、契约测试、`AGENTS.md`/`CONTRIBUTING.md`、路线图/ADR、CI |
| Phase 1 | 纯 Ar 0D 全局模型 MVP | **完成（W1–W5；合成/解析基准范围）** | W1：速率数据/哈希/许可/摄取/Maxwell 积分；W2：模型核心、壁面闭合、Jacobian、守恒诊断；W3：稳态/瞬态求解、扫描、累计守恒追踪、一致性与容差/步长敏感性；W4：PlasmaState 导出（模式 A/B）、CLI 案例、最小 Streamlit 工作区与 AppTest；W5：`scripts/run_validation.py` 9/9 检查、4 图/表/4 导出状态、有限域登记、`validation_summary.json` 与 `results/phase1_report.md` |
| Phase 2 | Ar–Al/Cu DCMS 与模式 B | **完成（合成基准范围；G2 `PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`）** | 五态 Ar–金属 0D 模型；合成 Al/Cu 电离速率与靶产额/SEE 闭合；模式 B DC V/I 映射；稳态/瞬态/扫描；PlasmaState 金属导出与 CLI；有界 NLS/UQ/可辨识性与电学单源不可辨识反例；验证脚本/报告/有限域表；金属 CR/光谱另立任务 |
| Phase 3 | HiPIMS IRM | 未开始（需用户确认） | 双区瞬态模型、V/I 波形、二次电子加热、气体稀薄化、自溅射、周期稳态、时间分辨状态导出 |
| Phase 4 | Ar–N₂–Al 反应溅射 | 计划 | 迁入 Berg 表面模块、双向耦合、迟滞与工艺窗口、legacy 回归 |
| Phase 5 | 模式 C 数据同化与 AI | 计划 | 电学/OES/其他观测融合、UQ、可辨识性、代理模型、工艺优化（仿真层） |

轮次估算（按 6–12 h 集中收口轮）：Phase 1 约 2–3 轮；Phase 2 约 2–3 轮；Phase 3 约 3–4 轮；之后各 2–3 轮。实际以阶段闸门为准。

---

## Phase 0 交付清单（本次）

- [x] GitHub 仓库改名 `PVDPlasmaTwin`，旧快照标签 `pvdstatelab-v0.1.0`。
- [x] 旧 PVDStateLab 代码/文档/结果整体归档到 `legacy/pvdstatelab/`，新主线零导入。
- [x] 新包 `src/pvdplasmatwin/`、`pyproject.toml`、CI、PR 模板、`.gitattributes`/`.editorconfig`/`.gitignore`。
- [x] `PlasmaState v0.1`：物种注册表、EEDF、状态校验、JSON+NPZ I/O、CLI `info/demo-state/validate-state`。
- [x] 契约与协作文档：`docs/plasma_state_contract.md`、`docs/architecture.md`、`AGENTS.md`、`CONTRIBUTING.md`、ADR-0001..0003、`docs/data_provenance.md`。
- [x] 契约测试与 CLI 测试；CI 在 `main`/PR 上运行。

**Phase 0 明确未做**：任何放电物理求解器、速率/截面数据、功率/电学模型、Streamlit 工作区、ArSpecTwin 适配器。

---

## Phase 1：纯 Ar 0D 全局模型（已完成，合成/解析基准范围）

**定位**：纯 Ar 放电物理基准（DC/稳态优先，含瞬态与功率/气压扫描），不是完整真实磁控溅射装置模拟。

### 规划模型最小集

- 物种：`Ar`、`Ar+`、`e`；`Ar*` 可选集总有效池（显式标注 `effective_lumped=true`），用于步进电离/有效激发能量损失闭合。
- 电子能量：Maxwell EEDF（`maxwellian_eedf(Te)`），速率系数由截面/速率表对 EEDF 积分；`PlasmaState.eedf` 输出同一 EEDF 与 `eedf_source`。
- 粒子平衡：电子碰撞电离、可选步进电离、壁面损失（Bohm 通量 + 有效壁面损失面积/约束因子）；准中性约束；中性气体采用明确声明的储气层或补给/抽气平衡，并在文档说明闭合边界。
- 电子能量平衡：吸收功率 − 非弹性损失（电离/激发）− 弹性损失 − 壁面能量损失；如用 `P_abs` 输入则不再重复叠加二次电子加热（避免能量重复计数）。
- 模式 A：`P_abs` 或 `η_abs·P_supply` 正向预测；模式 B：Phase 1 只接 DC 平均 V/I 的最小电学入口，波形留到 Phase 2/3。
- 求解：稳态求根 + 瞬态积分；功率/气压扫描；`PlasmaState` 输出；CLI 案例；最小 Streamlit 工作区。

### 工作包（可并行派发给不同 Agent）

1. **[x] W1 速率数据与积分器（已完成）**：`src/pvdplasmatwin/data/rates.py`、`ingest.py`；manifest/数据哈希与许可闸门；本地 `data_local/` 摄取（`ingest-rates`）；Maxwell/任意归一化 EEDF 速率积分；内置明确标记的合成 Ar 基准数据集（非真实原子数据）；`rates` CLI；`docs/rate_data.md`；测试 `tests/data/*`。W1 不包含全局模型物理解算。
2. **[x] W2 全局模型核心（已完成）**：`src/pvdplasmatwin/discharge/global_ar.py`、`power.py`；约化 Ar/Ar+/e + Maxwell EEDF 与可选有效 Ar* 池；电子/基态/Ar*/能量平衡、Bohm 壁面闭合、线性储气层交换；半解析 Jacobian（仅 dk/dTe 中心差分）；`GlobalModelDiagnostics` 逐点闭合；DC `η|V|I` 功率换算；`docs/global_model.md`；测试 `tests/discharge/*`。W2 不包含生产稳态/瞬态求解器（W3）。
3. **[x] W3 求解与验证（已完成）**：`src/pvdplasmatwin/discharge/solver.py`；对数状态有界稳态求解（生成初值 + 精修 + 线性稳定性）、稳态参数扫描（续算 + 失败行记录）、瞬态对数/物理坐标积分与 4 个累计守恒状态、`steady_transient_consistency`、求解器容差/步长敏感性测试；`docs/solver.md`；测试 `tests/discharge/test_solver.py`。
4. **[x] W4 输出与界面（已完成）**：`src/pvdplasmatwin/export.py`（模式 A/B 导出、provenance/applicability/可选 uncertainty、稳态 EEDF/瞬态无 EEDF）；CLI `global-steady`/`global-transient`/`global-scan`/`app`；最小 Streamlit 工作区（`app.py`、`app/streamlit_app.py`）与 Plotly 图；`docs/export_and_ui.md`；测试 `tests/test_export.py`、CLI 扩展、`tests/test_app.py`。
5. **[x] W5 验证与闸门（已完成）**：`scripts/run_validation.py`（约 10 s）生成 `results/validation_summary.json`、`results/phase1_report.md`、4 张图、验证表、4 个导出状态；6 个合成/解析有限域 + 5 项排除；G1 在合成/解析基准范围内通过；真实 Ar 数据核对与真实装置验证明确列为开放项。

Phase 1 的开放项（真实 Ar 数据摄取与核对、真实装置验证）仍为独立开放任务，继续仅在有限域内声明可用。

---

## Phase 2：Ar–Al/Cu DCMS 与模式 B（已完成，合成基准范围）

**定位**：在纯 Ar 0D 全局模型基础上加入 Al/Cu 金属放电状态、金属电离与能量损失、靶通量/溅射/二次电子有效闭合、DC 模式 B 电学约束，以及可复跑 UQ/可辨识性反例；不含波形/HiPIMS、金属 CR/光谱、反应溅射。

### 交付清单

- [x] **P2-1 数据资产**：`ar_metal_synthetic_rate_benchmark_v0.1`（Al/Cu 电离，LF sha256 `50de6537…`）与 `ar_metal_synthetic_targets_v0.1.json`（Al/Cu 产额/SEE 闭合，显式 `synthetic`）；加载器/测试。
- [x] **P2-2 模型核心**：`discharge/global_ar_metal.py`：状态 `[n_Ar, n_Ar+, n_M, n_M+, w_e]`，准中性 `n_e=n_Ar+ + n_M+`，双离子 Bohm 壁面损失，靶离子通量/溅射源，金属电离损失与金属损失闭合，逐点守恒诊断，有限差分 Jacobian。
- [x] **P2-3 模式 B 与求解**：`dcms_electrical_operating_point`（`E_i=|V|-V_p`、`γ_se`、`Γ_t=I/[eA_t(1+γ)]`、`P_abs=η_abs|V|I`）；`discharge/metal_solver.py`（对数稳态、电压扫描、BDF 瞬态+7 累计闭合状态）。
- [x] **P2-4 导出与 CLI**：`metal_steady_to_plasma_state`、`metal_transient_to_plasma_state`（`Ar/Ar+/M/M+`，模式 B 双恒等式校验，provenance）；CLI `metal-steady`/`metal-transient`/`metal-scan`。
- [x] **P2-5 推理/UQ**：`inference/least_squares.py`（有界 NLS、SVD 秩/条件数/相关、轮廓似然）、`uq.py`（局部弹性/一阶传播）、`electrical_identifiability.py`（电学单源反例与 Te 恢复秩 2）。
- [x] **P2-6 验证与闸门**：`scripts/run_phase2_validation.py` 8/8 PASS、`results/phase2_report.md`、`phase2_validation_summary.json`、4 图、表、3 导出状态、6 域 + 7 排除有限域登记；`docs/metal_model.md`、`docs/inference_uq.md`、`docs/validation_phase2.md`、ADR-0004、CI/治理测试。

### 暂定验收阈值（Phase 2 冻结）

- 稳态粒子/金属/Ar 核/电子能量缩放逐点闭合 `< 1e-12`，求解相对残差 `< 1e-8`，线性稳定，Te 在合成适用域 [1,5] eV；
- 模式 B `P_abs=η|V|I` 与 `I=eA_t(1+γ)Γ_t` 相对误差 `< 1e-12`；
- 瞬态累计闭合 `< 1e-8`，末态相对稳态偏差 `< 1e-5`（0.1 s BDF 案例）；
- Jacobian 步长一致性 `< 1e-5`，最大实部特征值 `< 0`；
- 电学单源反例：2 参数/1 电学观测 Jacobian 秩 1、轮廓似然平坦、1σ 区间无界且两对简并参数给出不同 Te/金属离子份额；加入 Te 观测后秩 2 且给出有限下界；
- 有限域登记完成；不宣称真实材料/装置验证。

**G2 状态**：`PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`（2026-12-30，脚本 8/8）；开放项为真实 Al/Cu 数据、真实装置验证、波形/HiPIMS（需用户明确启动 Phase 3）与金属 CR/光谱（另立任务）。

### 暂定验收阈值（Phase 1 结束时以实测冻结）

- 粒子数闭合与电子能量闭合相对误差 `< 1e-8`（增广诊断状态）；
- 稳态与长时瞬态偏差 `< 1e-5`；默认求解器对紧参考偏差 `< 1e-4`；
- 覆盖率/密度/温度非负、有限；`PlasmaState` 契约测试全部通过；
- Maxwell 速率系数积分与所选参考表/解析极限在声明适用域内一致（具体容差在 W1 记录）；
- 至少 3 个来源可追溯的 Ar 参考工况或明确标记的 synthetic 基准，给出 ne、Te、电离率、壁面损失占比与有限域说明；
- 不宣称真实设备定量验证。

**闸门 G1**：上述证据齐备且 `docs/validation.md` 有实际命令/数值/未闭合项，方可进入 Phase 2。

---

## Phase 2–5 摘要

- **Phase 2（Ar–Al/Cu DCMS，模式 B，已完成，合成基准范围）**：见上方交付清单与 [docs/validation_phase2.md](validation_phase2.md)；金属光谱另立任务。
- **Phase 3（HiPIMS IRM）**：IR/体区、V(t)/I(t) 波形、二次电子加速加热、气体稀薄化、自溅射、周期稳态收敛、时间分辨 `PlasmaState` 导出；参考 Raadu et al. 2011 与 Gudmundsson 2020。
- **Phase 4（Ar–N₂–Al 反应溅射）**：从 `legacy/pvdstatelab` 迁移 Berg 模块到 `surface/`，用 `PlasmaState` 提供离子通量/能量/气体稀薄化并接收表面反馈；保留旧守恒/折叠/反演回归测试；降阶 N₂ 化学显式标边界。
- **Phase 5（模式 C 与 AI）**：泛化反演/可辨识性骨架（有界 NLS、轮廓似然、SVD 秩/条件数、UQ）；电学 + OES + 其他观测融合；先基线后代理模型；不训练“工艺→Te/ne”端到端黑箱；不接真实设备闭环。

## 明确不做

- 不在任何阶段引入 ArSpecTwin 运行期依赖或修改其代码（跨项目协作另立任务，仅版本化文件）；
- 不把金属 CR/光谱、N₂ 详细 CR、空间流体/PIC、波形/HiPIMS 混入当前主干（Phase 3+ 需用户确认）；
- 不引入数据库、微服务、FastAPI/React 平台；界面保持轻量；
- 不伪造材料常数、不把合成/文献结果说成真实实验验证；
- 不在阶段闸门未通过或用户未确认时越级实现后续阶段；Phase 3 尚未启动。
