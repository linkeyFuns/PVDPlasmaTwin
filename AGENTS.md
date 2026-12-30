# AGENTS.md — PVDPlasmaTwin 多 Agent 协作规范

本文件对所有在本仓库工作的 Agent 与开发者具有约束力。开始任务前必须先读本文件、[docs/architecture.md](docs/architecture.md)、[docs/roadmap.md](docs/roadmap.md) 与 [docs/plasma_state_contract.md](docs/plasma_state_contract.md)。若用户当次指令与本文件冲突，以用户当次指令为准，并在交付说明中记录偏差。

## 1. 项目当前状态与硬边界

- 仓库：`PVDPlasmaTwin`（由 `PVDStateLab` 改名而来；旧快照在 `legacy/pvdstatelab/`，标签 `pvdstatelab-v0.1.0`）。
- 当前阶段：**Phase 0、Phase 1（纯 Ar 0D 全局模型 MVP，W1–W5）与 Phase 2（Ar–Al/Cu DCMS + 模式 B）均已完成（合成基准范围）；Phase 3 尚未启动，需用户明确确认**。Phase 1/2 验证脚本 `scripts/run_validation.py`、`scripts/run_phase2_validation.py`、结果 `results/`、CLI 与最小 Streamlit 工作区均已交付；Phase 2 新增金属核心 API/CLI/PlasmaState 导出/UQ 与可辨识性工具/验证报告。开放项：真实 Ar/Al/Cu 数据核对、真实装置验证；内置速率/靶参数是合成基准，不是真实原子/材料数据。
- **Phase 1 独立开发**：不得在依赖、代码、测试、CI 中引入、导入或调用 ArSpecTwin。状态导出仅按 `PlasmaState` 契约文件进行；未来跨项目协作另立任务。
- **Phase 1 范围**：纯 Ar 0D 全局模型；物种 `Ar / Ar+ / e`，Maxwell EEDF；`Ar*` 仅作为可选的、`effective_lumped=true` 的有效池。
- **Phase 2 范围（已授权）**：Ar–Al/Cu 0D DCMS 全局模型（`Ar/Ar+/M/M+/e`）、金属电离能量损失、靶通量/溅射/二次电子有效闭合、模式 B DC 平均 `V/I → P_abs=η_abs|V|I` 与 `I=e A_t(1+γ)Γ_t`、UQ/可辨识性工具与电学单源不可辨识反例、PlasmaState 金属导出、CLI 金属命令。**不得**在 Phase 2 引入 V(t)/I(t) 波形/HiPIMS IRM、空间分辨、PIC、反应溅射 Berg/Ar–N₂、金属 CR/光谱、与 Phase 1 有效 Ar* 池的组合，除非用户明确批准进入后续阶段。
- **金属光谱另立任务**：Al/Cu 金属 CR/光谱不在当前仓库范围。
- **不修改 `legacy/`**：除非任务明确要求维护归档；新主线不得 import `legacy` 或 `pvdstatelab`。
- **不做真实设备控制/连接**；合成数据与文献数据验证不得表述为真实实验验证。

## 2. 必须遵守的工程与物理规则

1. **单位**：核心内部统一 SI；`electron_temperature_eV`、`mean_electron_energy_eV`、EEDF 能量用 eV，`gas_temperature_K` 用 K；界面/文件边界必须显式换算并写清单。禁止隐式单位混用（如 cm⁻³、mTorr、cm²/s 直接进核心）。
2. **规范物种 ID**：只使用 `pvdplasmatwin.state.species` 注册表（`Ar, Ar+, Ar*, Al, Al+, Cu, Cu+`）。别名仅允许出现在显式 import/export 映射处；`Ar*` 不得传给任何光谱/CR 模块当作真实能级。
3. **数据与参数来源**：禁止伪造材料常数；每个参数/速率/截面记录来源、版本、适用域、许可与哈希。区分 `synthetic` / `literature` / `experimental`。受限数据（例如 LXCat Puech/NGFSRDW、McElroy、OPEN-ADAS 等按各自条款）不得进入公开仓库；放 `data_local/` 或通过本地摄取脚本加载，manifest 入库。
4. **守恒与验收优先**：每个物理模型必须有粒子守恒、能量守恒、准中性/边界检查、非负/有界检查、稳态–瞬态一致性、求解器容差与步长敏感性；新增模型必须附带可复跑验证脚本或测试。数值验证仅证明实现与方法，不夸大为实验验证。
5. **可辨识性**：涉及反演时，必须给出估计值与不确定度；参数简并/不可辨识时必须明确报告，不得输出伪唯一解。
6. **接口契约**：`src/pvdplasmatwin/state/` 是共享契约层。修改字段、单位、语义、默认值、序列化格式必须：
   - 更新 `docs/plasma_state_contract.md`；
   - 递增 `SCHEMA_VERSION`（语义化版本）并保留加载旧版本的迁移策略；
   - 新增/修改 ADR 与契约测试；
   - 在 PR 中显式标注影响范围。
7. **依赖方向**：`state/` 只依赖 numpy；`discharge/` 可依赖 `state/`；`visualization/` 只读结果；`app/`、`cli.py` 做编排。核心物理模块不得依赖 Streamlit、FastAPI 或 ArSpecTwin。
8. **禁止提交**：`.venv/`、缓存、密钥/令牌、`data_local/`、原始受限数据、本机绝对路径、未经来源核验的常数表。

## 3. 目录与写入范围

| 目录/文件 | 用途 | 协作规则 |
|---|---|---|
| `src/pvdplasmatwin/state/` | PlasmaState 契约、物种、EEDF、I/O | **共享契约文件**；修改前检查其他分支/任务；必须更新契约文档与测试 |
| `src/pvdplasmatwin/discharge/` | Phase 1 纯 Ar 与 Phase 2 Ar–金属全局模型/求解器 | 一个任务只动自己声明的子模块；Phase 1 文件保持既有接口 |
| `src/pvdplasmatwin/inference/` | Phase 2 有界 NLS、可辨识性、轮廓似然、局部 UQ、电学反例（Phase 5 扩展） | 不伪造可辨识结论；秩亏必须显式报告 |
| `src/pvdplasmatwin/data/` | 速率/靶参数资产、manifest/哈希/许可、本地摄取 | 合成资产必须显式 `origin=synthetic`；真实数据仅本地/显式来源 |
| `src/pvdplasmatwin/surface/` | Phase 4 反应溅射 | 当前保持占位，不提前实现 |
| `src/pvdplasmatwin/visualization/`、`app/` | 只读结果/薄编排 | 核心物理模块不得依赖 Streamlit；Phase 2 界面非 G2 必需 |
| `tests/` | 自动测试 | 与代码改动同 PR 提交；不得删除既有有效测试来“通过” |
| `docs/decisions/` | ADR | 契约/边界/架构决策必须记录 |
| `docs/roadmap.md`、`docs/architecture.md`、`AGENTS.md`、`README.md`、`pyproject.toml`、`.github/` | 共享治理文件 | 修改需在任务说明/PR 中列出原因；不要顺手格式化 |
| `legacy/` | 归档 | 只读；除明确归档修复任务外不修改 |
| `data_local/` | 本地受限数据 | 已 gitignore；不得强制加入版本库 |

**写入纪律**：

- 只修改任务声明范围内的文件；需要跨范围改动时先说明。
- 发现工作区有他人未提交改动时，**不要覆盖、回退、stash 或提交他人的文件**；只 `git add` 自己改的文件。
- 不使用 `git add -A` / `git add .`；不 `commit --amend` 已发布提交；不 `push --force`；不修改 git 配置；不推送/合并远程，除非用户明确要求。
- 每个独立任务使用独立分支：`feat/<phase>-<topic>`、`fix/<topic>`、`docs/<topic>`、`chore/<topic>`。

## 4. 任务工作流（Agent 必须按此执行）

1. **读上下文**：本文件 → 阶段路线图 → 架构 → 相关源码/测试/ADR。
2. **声明范围**：在开工说明或分支/提交信息中写清阶段、目标、允许修改的目录、明确不做什么。
3. **小步实现**：一个可验收纵切；不顺手重构无关代码，不新开全面架构调整。
4. **验证**：运行 `python -m pytest -q`；若涉及契约，运行 `python -m pvdplasmatwin.cli validate-state` 或相应契约测试；记录实际命令与关键数值。不能验证的部分明确写出原因。
5. **文档**：新增/修改模型需要方程、单位、参数来源、适用域/未闭合项；新增契约字段需要契约文档 + ADR + schema 版本。
6. **交付/交接**：按下方格式报告；不要声称未运行或未通过的检查已通过。

### 交接报告格式

```text
阶段/范围：
改动文件：
实现内容：
验证命令与实际结果：
已知局限 / 未闭合项：
需要其他 Agent 或用户确认的事项：
```

## 5. 阶段闸门（未通过不得越级）

- **G0 → Phase 1**：仓库结构/CI 通过；PlasmaState v0.1 契约测试通过；无 ArSpecTwin 依赖；受限数据未入库。
- **G1 → Phase 2**：纯 Ar 全局模型粒子/能量闭合、稳态–瞬态一致性、求解器敏感性、速率系数核对、有限域登记、CLI/最小 UI 与文档完成（阈值见 `docs/validation.md`）。
- **G2 → Phase 3**：Ar–Al/Cu 粒子/能量闭合、模式 B 电学能量一致性、UQ 与电学单源不可辨识反例、有限域表完成。**状态：在合成基准范围内通过（`PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`）**；证据 `scripts/run_phase2_validation.py` 8/8、`results/phase2_report.md`、`docs/validation_phase2.md`。真实 Al/Cu 数据、真实装置验证仍开放；**Phase 3 需用户明确启动**。
- **G3 → Phase 4**：IRM 周期收敛、脉冲能量闭合、已发表工况趋势/量级核对完成。
- **G4 → Phase 5**：反应溅射 Berg 耦合回归通过、Ar–N₂ 降阶化学来源与边界清晰。

## 6. 当前任务清单（供派发）

- [x] 任务 1（W1）：速率数据 manifest/哈希/许可、本地 `data_local/` 摄取、Maxwell EEDF 积分器、内置合成 Ar 基准与 CLI `rates/ingest-rates`。详见 `docs/rate_data.md`。
- [x] 任务 2（W2）：纯 Ar 0D 全局模型核心（粒子/能量/中性平衡、壁面损失、功率换算、可选集总 Ar*、半解析 Jacobian、逐点守恒诊断），消费 W1 `RateDataset`。详见 `docs/global_model.md`。
- [x] 任务 3（W3）：稳态/瞬态求解器（对数状态稳态、累计守恒追踪瞬态、线性稳定性）、功率/气压稳态扫描、稳态–瞬态一致性与求解器容差/步长敏感性测试。详见 `docs/solver.md`。
- [x] 任务 4（W4）：`PlasmaState` 导出（模式 A/B）、CLI 稳态/瞬态/扫描案例、最小 Streamlit 工作区与 AppTest。详见 `docs/export_and_ui.md`。
- [x] 任务 5（W5）：完整验证脚本、Phase 1 图表/表格/`validation_summary.json`、有限域登记、Phase 1 闸门评审与文档收口。结果见 `results/phase1_report.md` 与 `docs/validation.md`。

**G1 状态**：在合成/解析基准范围内通过（`scripts/run_validation.py` 9/9、pytest、AppTest、无头健康检查、CI）。开放项：真实许可 Ar 数据核对、真实装置定量验证。

### Phase 2 任务清单（已完成，合成基准范围）

- [x] 任务 1：合成金属速率数据集 `ar_metal_synthetic_rate_benchmark_v0.1`（Al/Cu 电离，LF sha256）与合成靶闭合参数 `ar_metal_synthetic_targets_v0.1.json`；加载器与测试。
- [x] 任务 2：Ar–金属五态 0D 全局模型（`global_ar_metal.py`）：双离子准中性、Bohm 壁面损失、靶离子通量/溅射源、金属电离能量损失/损失闭合、逐点守恒诊断、FD Jacobian。
- [x] 任务 3：模式 B DC 映射（`dcms_electrical_operating_point`）、稳态/瞬态求解器（`metal_solver.py`）、电压扫描、累计闭合诊断；`PlasmaState` 金属导出与 CLI `metal-steady/transient/scan`。
- [x] 任务 4：推理/UQ（`inference/least_squares.py`、`uq.py`、`electrical_identifiability.py`）：有界 NLS、秩/条件数/相关、轮廓似然、局部弹性/UQ、电学单源不可辨识反例。
- [x] 任务 5：`scripts/run_phase2_validation.py`、`results/phase2_report.md`、`phase2_validation_summary.json`、4 图/表/3 导出状态、6 域 + 7 排除有限域登记、`docs/metal_model.md`、`docs/inference_uq.md`、`docs/validation_phase2.md`、ADR-0004、CI 与治理测试。

**G2 状态**：`PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`（8/8 脚本检查；合成基准范围）。开放项：真实 Al/Cu 数据、真实装置定量验证、波形/HiPIMS（Phase 3）、金属 CR/光谱（另立任务）。**Phase 3 需用户明确启动；当前 Phase 2 任务清单已收口。**

任务划分时保持接口先定：合成/占位数据仅用于数值与流程验证，**不得把占位/合成结果标为真实物理或实验验证**；新阶段启动需用户明确确认。
