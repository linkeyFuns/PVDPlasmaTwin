# PVDPlasmaTwin

面向磁控溅射与 PVD 工艺的**物理约束等离子体状态建模引擎**：从设备/工艺条件（功率、气压、气体、靶材、电压电流波形等）求解等离子体状态，并为后续反应溅射表面模型、数据同化与工艺优化提供统一状态接口。

> **当前状态：Phase 1 纯 Ar 0D 全局模型 MVP 已完成（W1–W5，合成/解析基准范围）**：速率数据 manifest/许可/哈希与本地摄取；Maxwell EEDF 速率积分；纯 Ar 0D 全局模型核心（可选有效 Ar* 池）；稳态/瞬态求解器与功率/气压扫描；累计守恒追踪与求解器容差/步长敏感性；`PlasmaState v0.1` 导出（模式 A/B）；CLI 案例；最小 Streamlit 工作区；完整验证脚本、图表、有限域登记与 Phase 1 闸门材料。
> **边界**：验证仅使用 W1 内置合成速率数据与常数阶跃解析参考，**未使用真实 Ar 碰撞数据、未进行真实装置定量验证**。Phase 2（Ar–Al/Cu DCMS、金属 CR 另立任务）尚未开始，需用户明确启动。本工具不连接真实设备、不做自动控制。

[![ci](https://github.com/linkeyFuns/PVDPlasmaTwin/actions/workflows/ci.yml/badge.svg)](https://github.com/linkeyFuns/PVDPlasmaTwin/actions/workflows/ci.yml)

---

## 1. 项目边界与已确认决策

- **独立开发**：Phase 1 **不依赖、不调用、不导入 ArSpecTwin**；后续如需协作，仅通过版本化 JSON/NPZ/CSV 文件与契约交换，不修改 ArSpecTwin 源码。
- **Phase 1 范围**：纯 Ar 0D 全局模型；物种为 `Ar / Ar+ / e`，采用 Maxwell EEDF，必要时增加显式标注的集总 `Ar*` 有效池（用于步进电离/能量收支，**不是光谱能级**）。
- **金属光谱另立任务**：Phase 2 的 Al/Cu 放电状态先行；Al/Cu 金属 CR 与光谱支持不在本项目当前范围。
- **多 Agent 协作**：仓库以 [AGENTS.md](AGENTS.md) 为共同开发约束，以 [docs/plasma_state_contract.md](docs/plasma_state_contract.md) 为接口契约；共享文件与契约变更需显式说明。
- **旧项目归档**：原 PVDStateLab（Berg 反应溅射 + 反演 MVP）保留在 [legacy/pvdstatelab](legacy/pvdstatelab/README.md)，标签 `pvdstatelab-v0.1.0`；新主线不导入 legacy，Berg 模块将在 Phase 4 重新迁入 `surface/`。

完整阶段计划与闸门见 [docs/roadmap.md](docs/roadmap.md)。

---

## 2. 安装与快速检查

要求 Python 3.11+（当前在 Python 3.13 下开发与测试）。

```bash
python -m venv .venv
# Git Bash / Linux / macOS:
.venv/Scripts/python.exe -m pip install --upgrade pip      # Linux/macOS: .venv/bin/python
.venv/Scripts/python.exe -m pip install -e ".[dev]"
```

运行测试与契约演示：

```bash
python -m pytest -q
python scripts/run_validation.py          # 重新生成 results/ 图表、表、导出状态与 phase1_report.md（约 10 s）
python -m pvdplasmatwin.cli info
python -m pvdplasmatwin.cli rates --te 2 3 4
python -m pvdplasmatwin.cli global-steady --power-W 200 --state-out out/steady_state.json
python -m pvdplasmatwin.cli validate-state out/steady_state.json
python -m pvdplasmatwin.cli global-transient --power-W 100 --step-to-power-W 400 --duration-s 0.5 --n-times 21
python -m pvdplasmatwin.cli global-scan --parameter gas_pressure_Pa --values 0.2 0.5 1.0 2.0
python -m pvdplasmatwin.cli app          # 或 streamlit run app.py
```

`global-steady` 等放电案例命令当前使用 W1 内置**合成** Ar 基准数据集；真实/受限数据请按 [docs/rate_data.md](docs/rate_data.md) 在本地 `data_local/` 摄取，并通过 `--manifest PATH --allow-restricted-local` 使用。`demo-state` 仍是仅用于契约演示的合成占位状态。

`demo-state` 同时写出 `plasma_state.json`（元数据 manifest）与 `plasma_state.npz`（数组）；`validate-state` 会重新校验 schema、形状、单位范围并打印摘要。`rates` 默认使用内置**合成** Ar 基准数据集，输出各电子温度下的 Maxwell 速率系数；真实/受限数据请按 [docs/rate_data.md](docs/rate_data.md) 在本地 `data_local/` 摄取。

---

## 3. 仓库结构

```text
PVDPlasmaTwin/
├── AGENTS.md                     # 多 Agent 协作与工程红线（先读）
├── CONTRIBUTING.md               # 分支、提交、PR、ADR、发布流程
├── app.py                        # Streamlit 入口（最小工作区，W4）
├── pyproject.toml / requirements.txt
├── src/pvdplasmatwin/
│   ├── state/                    # PlasmaState v0.1：species、EEDF、状态校验、JSON+NPZ I/O
│   ├── discharge/                # W2：全局模型核心（global_ar.py）、DC 功率（power.py）；W3：求解/扫描（solver.py）
│   ├── surface/                  # Phase 4：反应溅射 Berg 模块（占位）
│   ├── inference/                # Phase 5：反演、数据同化、可辨识性（占位）
│   ├── data/                     # W1：速率 manifest/哈希/许可、本地摄取、Maxwell 积分器
│   ├── export.py                 # W4：W2/W3 结果 → PlasmaState v0.1（模式 A/B）
│   ├── visualization/            # W4：瞬态/扫描 Plotly 图
│   ├── app/                      # W4：最小 Streamlit 工作区
│   └── cli.py                    # info / validate / rates / ingest-rates / global-steady / global-transient / global-scan / app
├── tests/                        # 契约、速率数据/摄取、全局模型核心与求解器、导出、CLI、界面与仓库治理测试
├── docs/
│   ├── architecture.md           # 分层、依赖方向、接口边界
│   ├── roadmap.md                # Phase 0–5、闸门与当前状态
│   ├── plasma_state_contract.md  # PlasmaState v0.1 契约（实现与文档一致）
│   ├── rate_data.md              # W1：速率 manifest、积分公式、本地摄取与合成基准警告
│   ├── global_model.md           # W2：纯 Ar 0D 全局模型方程、闭合、Jacobian、诊断与解析校验
│   ├── solver.md                 # W3：稳态/瞬态求解器、扫描、守恒追踪、一致性与容差敏感性
│   ├── export_and_ui.md          # W4：PlasmaState 映射、CLI 案例与最小 Streamlit 工作区
│   ├── data_provenance.md        # 数据来源、许可与公开仓库红线
│   ├── validation.md             # Phase 0–1 实际验证记录、W1–W5 证据与 G1 闸门
│   └── decisions/                # ADR-0001..0003
├── scripts/run_validation.py     # W5：一键复算 Phase 1 验证、图表、表、状态与摘要
├── results/                      # W5 产物：validation_summary.json、phase1_report.md、figures/、tables/、states/
├── .github/                      # CI（pytest + CLI smoke + validation script）与 PR 模板
└── legacy/pvdstatelab/           # 原 PVDStateLab v0.1.0 归档（只读参考，不参与新主线）
```

---

## 4. PlasmaState v0.1（当前核心交付）

- **形态**：JSON manifest + NPZ 数组（`allow_pickle=False`）；瞬时状态带 `time_s` 与分区 `zones`，数组形状统一为 `(n_times, n_zones)`。
- **单位口径**：SI 为主；电子温度/平均能量与 EEDF 能量用 eV，气体温度用 K，长度/面积/体积/密度/流量用 SI。
- **规范物种**：`Ar, Ar+, Ar*, Al, Al+, Cu, Cu+`；别名只在导入/导出边界使用（例如 `Ar I → Ar`、`Ar II → Ar+`）。Phase 1 仅启用 `Ar/Ar+/Ar*`。
- **EEDF**：`energy_eV` 严格递增且非负，`probability_per_eV` 满足 $\int f(E)\,dE = 1$（容差 `1e-6`，不静默重归一化）；Maxwell 分布由 `maxwellian_eedf(Te)` 生成。
- **自描述**：`mode (A/B/C/unspecified)`、`applicability`、`provenance`（模型/版本/参数/数据来源/假设）、可选 `uncertainty` 与电学字段。

完整字段、校验规则、序列化布局与版本演进规则见 [docs/plasma_state_contract.md](docs/plasma_state_contract.md)。

---

## 5. 路线图摘要

| 阶段 | 目标 | 状态 |
|---|---|---|
| Phase 0 | 改名归档、仓库规范、PlasmaState v0.1、CI 与协作规范 | 已完成 |
| Phase 1 | 纯 Ar 0D 全局模型 MVP：W1 速率数据/积分器；W2 模型核心；W3 求解器/扫描/一致性；W4 导出/CLI/UI；W5 验证/有限域/闸门 | **完成（W1–W5；合成/解析基准范围）** |
| Phase 2 | Ar–Al/Cu DCMS、金属溅射/电离、模式 B 电学约束、UQ/不可辨识反例（金属 CR/光谱另立任务） | 待启动（需用户确认） |
| Phase 3 | HiPIMS 瞬态电离区模型（IRM）与波形驱动 | 计划 |
| Phase 4 | Ar–N₂–Al 反应溅射 + Berg 耦合 | 计划 |
| Phase 5 | 模式 C 数据同化、UQ、代理模型与工艺优化 | 计划 |

Phase 1 的详细任务、定量验收与闸门见 [docs/roadmap.md](docs/roadmap.md) 与 [docs/validation.md](docs/validation.md)；W1 速率数据与积分器见 [docs/rate_data.md](docs/rate_data.md)，W2 全局模型核心见 [docs/global_model.md](docs/global_model.md)，W3 求解器/扫描见 [docs/solver.md](docs/solver.md)，W4 导出/CLI/工作区见 [docs/export_and_ui.md](docs/export_and_ui.md)。

### Phase 1 实测摘要（合成/解析基准范围）

- `python scripts/run_validation.py`：9/9 脚本检查通过，生成 [results/phase1_report.md](results/phase1_report.md)、[results/validation_summary.json](results/validation_summary.json)、4 张图、验证表与 4 个 `PlasmaState` 导出状态。
- 速率积分解析校验最大相对误差 `3.64e-5`；约化稳态（200 W，合成速率）`n_e=2.26933e17 m^-3`、`Te=2.749129 eV`，残差 `1.27e-14`；Ar* 池稳态 `Te=1.985568 eV`、`n*=6.43805e15 m^-3`。
- 功率扫描 20–400 W 与气压扫描 0.2–2.0 Pa 全部成功稳定，残差 `< 2e-14`（约化模式 Te 与功率无关为结构性质）；功率阶跃 100→400 W 累计粒子/能量闭合 `9.05e-12`/`3.40e-12`，2 s 后相对 400 W 稳态偏差 `8.84e-11`。
- 求解器容差/步长敏感性：4 个变体对 LSODA `1e-10` 参考的最大 Te 相对误差 `1.75e-7`，闭合 `< 1e-8`；Jacobian 对有限差分最大误差：约化 `1.42e-4`、Ar* 池 `4.89e-5`。
- 6 个已验证有限域（全部 `synthetic` 范围）与 5 项明确排除项记录在 `results/tables/finite_domain_registry.csv` 与 `docs/validation.md`；Phase 1 闸门状态：**在合成/解析基准范围内通过**；真实 Ar 数据与真实装置验证未做。

---

## 6. 参与开发

- 开始任何修改前请先读 [AGENTS.md](AGENTS.md)（多 Agent 协作规则）与相关 ADR。
- 分支与 PR 流程见 [CONTRIBUTING.md](CONTRIBUTING.md)；PR 请使用仓库模板并附实际测试命令与输出。
- 当前阶段禁止事项：引入 ArSpecTwin 运行期依赖、导入或修改 `legacy/` 作为新主线依赖、提交受限原始原子数据、声称已完成真实实验验证、提前实现 Phase 2+ 物理。

## 7. 许可

本仓库尚未声明开源许可证；在许可证确定前，默认仅限项目内部协作使用。第三方数据/代码的许可独立适用，见 [docs/data_provenance.md](docs/data_provenance.md)。
