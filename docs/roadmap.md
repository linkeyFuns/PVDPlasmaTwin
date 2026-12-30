# 开发路线图（Phase 0–5）

更新：2026-12-30。当前状态：**Phase 0 与 Phase 1 纯 Ar 0D 全局模型 MVP（W1–W5）已完成（合成/解析基准范围）；Phase 2 尚未启动，需用户明确确认**。

> **Phase 1 边界**：所有验证使用 W1 内置合成速率基准与常数阶跃解析参考；未使用真实 Ar 碰撞数据、未进行真实装置定量验证。Phase 1 闸门 G1 状态：**在合成/解析基准范围内通过**（脚本 9/9 检查、pytest 121 项、AppTest、无头界面健康检查、CI）；开放项：真实 Ar 数据核对、真实装置验证。

## 已确认决策

1. 原 `PVDStateLab` 仓库改名为 `PVDPlasmaTwin`，旧版本标签 `pvdstatelab-v0.1.0`，旧代码归档 `legacy/pvdstatelab/`。
2. Phase 1 独立开发，不依赖、不调用、不导入 ArSpecTwin；未来协作仅走版本化文件契约，另立任务设计。
3. Phase 1 接受 `Ar / Ar+ / e + Maxwell EEDF`，`Ar*` 作为可选的 `effective_lumped` 有效池（不是光谱能级）。
4. Al/Cu 金属 CR 与光谱另立任务；Phase 2 先做金属放电状态与（后续）Ar 谱线导出。
5. 本项目为多 Agent 协作项目：以 `AGENTS.md`、`PlasmaState` 契约、阶段闸门与 PR 模板约束协作。

## 阶段状态

| 阶段 | 目标 | 状态 | 主要交付 |
|---|---|---|---|
| Phase 0 | 仓库改名、归档、规范、契约、CI | **已完成** | `pvdplasmatwin` 包、PlasmaState v0.1、契约测试、`AGENTS.md`/`CONTRIBUTING.md`、路线图/ADR、CI |
| Phase 1 | 纯 Ar 0D 全局模型 MVP | **完成（W1–W5；合成/解析基准范围）** | W1：速率数据/哈希/许可/摄取/Maxwell 积分；W2：模型核心、壁面闭合、Jacobian、守恒诊断；W3：稳态/瞬态求解、扫描、累计守恒追踪、一致性与容差/步长敏感性；W4：PlasmaState 导出（模式 A/B）、CLI 案例、最小 Streamlit 工作区与 AppTest；W5：`scripts/run_validation.py` 9/9 检查、4 图/表/4 导出状态、有限域登记、`validation_summary.json` 与 `results/phase1_report.md` |
| Phase 2 | Ar–Al/Cu DCMS 与模式 B | 待启动（需用户确认） | 金属溅射/电离、二次电子、电学 V/I 输入、有效功率耦合、UQ 与电学不可辨识反例；金属 CR/光谱另立任务 |
| Phase 3 | HiPIMS IRM | 计划 | 双区瞬态模型、V/I 波形、二次电子加热、气体稀薄化、自溅射、周期稳态、时间分辨状态导出 |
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

## Phase 1：纯 Ar 0D 全局模型（下一步）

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

**Phase 2 尚待用户确认启动**；在此之前不得在 `discharge/` 中加入金属/分子化学或模式 B 扩展代码。Phase 1 的开放项（真实 Ar 数据摄取与核对、真实装置验证）应在 Phase 2 前或并行以独立任务推进，并继续仅在有限域内声明可用。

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

- **Phase 2（Ar–Al/Cu DCMS，模式 B）**：金属原子/离子平衡、离子通量与能量、溅射产额、二次电子产额、金属电离能量损失；DCMS 电学 V/I 约束与 `η_abs` 有效耦合；电学单源不可辨识反例与 UQ；金属光谱另立任务。
- **Phase 3（HiPIMS IRM）**：IR/体区、V(t)/I(t) 波形、二次电子加速加热、气体稀薄化、自溅射、周期稳态收敛、时间分辨 `PlasmaState` 导出；参考 Raadu et al. 2011 与 Gudmundsson 2020。
- **Phase 4（Ar–N₂–Al 反应溅射）**：从 `legacy/pvdstatelab` 迁移 Berg 模块到 `surface/`，用 `PlasmaState` 提供离子通量/能量/气体稀薄化并接收表面反馈；保留旧守恒/折叠/反演回归测试；降阶 N₂ 化学显式标边界。
- **Phase 5（模式 C 与 AI）**：泛化反演/可辨识性骨架（有界 NLS、轮廓似然、SVD 秩/条件数、UQ）；电学 + OES + 其他观测融合；先基线后代理模型；不训练“工艺→Te/ne”端到端黑箱；不接真实设备闭环。

## 明确不做

- 不在 Phase 1 引入 ArSpecTwin 依赖或修改其代码；
- 不把金属 CR/光谱、N₂ 详细 CR、空间流体/PIC 混入早期主干；
- 不引入数据库、微服务、FastAPI/React 平台；界面保持轻量；
- 不伪造材料常数、不把合成/文献结果说成真实实验验证；
- 不在阶段闸门未通过时越级实现后续阶段。
