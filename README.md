# PVDPlasmaTwin

面向磁控溅射与 PVD 工艺的**物理约束等离子体状态建模引擎**：从设备/工艺条件（功率、气压、气体、靶材、电压电流波形等）求解等离子体状态，并为后续反应溅射表面模型、数据同化与工艺优化提供统一状态接口。

> **当前状态：Phase 1 纯 Ar 0D 全局模型 MVP 与 Phase 2 Ar–Al/Cu DCMS + 模式 B 均已完成（合成基准范围）**。Phase 2 交付：五态 Ar–金属 0D 全局模型、双离子准中性、靶通量/溅射/二次电子闭合、模式 B DC V/I 有效耦合、有界 NLS/UQ/可辨识性工具、电学单源不可辨识反例、PlasmaState 金属导出、CLI 金属案例、完整验证脚本/图表/有限域登记与 G2 材料。**Phase 3（HiPIMS IRM/波形）尚未开始，需用户明确确认。**
> **边界**：所有验证仅使用仓库内置的**合成** Ar/Al/Cu 速率数据与合成 Al/Cu 靶产额/SEE 闭合参数，**未使用真实 Al/Cu（或 Ar）碰撞/材料数据、未进行真实装置定量验证**；UQ 标准差为示例性合成值。金属 CR/光谱另立任务。本工具不连接真实设备、不做自动控制。

[![ci](https://github.com/linkeyFuns/PVDPlasmaTwin/actions/workflows/ci.yml/badge.svg)](https://github.com/linkeyFuns/PVDPlasmaTwin/actions/workflows/ci.yml)

---

## 1. 项目边界与已确认决策

- **独立开发**：不依赖、不调用、不导入 ArSpecTwin；未来协作仅通过版本化 JSON/NPZ/CSV 文件与契约交换，不修改 ArSpecTwin 源码。
- **Phase 1（纯 Ar）**：0D 全局模型，物种 `Ar / Ar+ / e + Maxwell EEDF`，可选显式标注的集总 `Ar*` 有效池（不是光谱能级）。
- **Phase 2（Ar–Al/Cu DCMS，模式 B）**：物种 `Ar / Ar+ / M / M+ / e`（`M=Al, Cu`）；金属溅射/电离、二次电子产额有效闭合、金属电离能量损失、DC 平均 `V/I → P_abs=η_abs|V|I` 与 `I=e A_t(1+γ)Γ_t`；不解析波形/靶电流电子份额/金属 CR 光谱。
- **金属光谱另立任务**：Al/Cu 金属 CR 与光学发射光谱不在当前仓库范围。
- **多 Agent 协作**：以 [AGENTS.md](AGENTS.md) 为共同约束，以 [docs/plasma_state_contract.md](docs/plasma_state_contract.md) 为共享接口契约；共享文件修改需说明。
- **旧项目归档**：原 PVDStateLab 保留在 [legacy/pvdstatelab](legacy/pvdstatelab/README.md)（标签 `pvdstatelab-v0.1.0`）；新主线不导入 legacy。

完整计划与闸门见 [docs/roadmap.md](docs/roadmap.md)；Phase 2 模型见 [docs/metal_model.md](docs/metal_model.md)、[docs/inference_uq.md](docs/inference_uq.md)、[docs/validation_phase2.md](docs/validation_phase2.md)。

---

## 2. 安装与快速检查

要求 Python 3.11+（在 Python 3.13 下开发与测试）。

```bash
python -m venv .venv
# Git Bash / Linux / macOS:
.venv/Scripts/python.exe -m pip install --upgrade pip      # Linux/macOS: .venv/bin/python
.venv/Scripts/python.exe -m pip install -e ".[dev]"
```

测试与验证：

```bash
python -m pytest -q
python scripts/run_validation.py          # Phase 1：results/ 图表、表、导出状态、phase1_report.md（约 10 s）
python scripts/run_phase2_validation.py   # Phase 2：results/phase2_report.md、phase2_validation_summary.json、phase2/（约 21 s）
python -m pvdplasmatwin.cli info
```

Phase 1 CLI 快速检查：

```bash
python -m pvdplasmatwin.cli rates --te 2 3 4
python -m pvdplasmatwin.cli global-steady --power-W 200 --state-out out/steady_state.json
python -m pvdplasmatwin.cli global-transient --power-W 100 --step-to-power-W 400 --duration-s 0.5 --n-times 21
python -m pvdplasmatwin.cli global-scan --parameter gas_pressure_Pa --values 0.2 0.5 1.0 2.0
python -m pvdplasmatwin.cli validate-state out/steady_state.json
python -m pvdplasmatwin.cli app          # 最小 Streamlit 四标签工作区（Phase 1 纯 Ar）
```

Phase 2 Ar–金属 CLI 案例（模式 B DCMS）：

```bash
python -m pvdplasmatwin.cli metal-steady --target Al --mode B --voltage-V -350 --current-A 2 --efficiency 0.7 \
  --edge-to-center 0.5 --target-edge-to-center 0.92 --gas-exchange-per-s 50 --state-out out/al_steady.json
python -m pvdplasmatwin.cli validate-state out/al_steady.json
python -m pvdplasmatwin.cli metal-transient --target Al --mode B --voltage-V -350 --current-A 2 --efficiency 0.7 \
  --edge-to-center 0.5 --target-edge-to-center 0.92 --gas-exchange-per-s 50 --duration-s 0.01 --n-times 5
python -m pvdplasmatwin.cli metal-scan --target Cu --mode B --current-A 2 --efficiency 0.7 \
  --edge-to-center 0.5 --target-edge-to-center 0.5 --gas-exchange-per-s 50 --voltages 300 400 500 --csv-out out/cu_scan.csv
```

CLI 默认使用内置**合成**速率/靶数据；真实/受限数据请按 [docs/rate_data.md](docs/rate_data.md) 在本地 `data_local/` 摄取，并通过 `--ar-manifest`/`--metal-manifest`/`--allow-restricted-local` 使用；自定义真实靶参数通过 Python API 的 `MetalTarget` 提供并带来源。`demo-state` 仍是仅用于契约演示的合成占位状态。

---

## 3. 仓库结构

```text
PVDPlasmaTwin/
├── AGENTS.md                     # 多 Agent 协作与工程红线（先读）
├── CONTRIBUTING.md               # 分支、提交、PR、ADR、发布流程
├── app.py                        # Streamlit 入口（Phase 1 四标签工作区）
├── pyproject.toml / requirements.txt
├── src/pvdplasmatwin/
│   ├── state/                    # PlasmaState v0.1：species、EEDF、校验、JSON+NPZ I/O
│   ├── discharge/                # global_ar.py / solver.py / power.py（Phase 1）；global_ar_metal.py / metal_solver.py（Phase 2）
│   ├── surface/                  # Phase 4 反应溅射 Berg 模块（占位）
│   ├── inference/                # Phase 2：有界 NLS、可辨识性、轮廓似然、局部 UQ、电学反例（Phase 5 继续扩展）
│   ├── data/                     # 速率 manifest/哈希/许可、本地摄取、Maxwell 积分；合成 Ar 与 Al/Cu 速率/靶参数
│   ├── export.py                 # 纯 Ar 与 Ar–金属结果 → PlasmaState v0.1（模式 A/B）
│   ├── visualization/            # Plotly 图（figures.py）+ Phase 1/2 matplotlib 报告图
│   ├── app/                      # 最小 Streamlit 工作区（Phase 1）
│   └── cli.py                    # info/rates/ingest-rates/global-* / metal-steady/transient/scan / app
├── tests/                        # 契约、数据、全局模型、求解器、导出、推理/UQ、CLI、界面、仓库治理
├── docs/
│   ├── architecture.md           # 分层、依赖方向、接口边界
│   ├── roadmap.md                # Phase 0–5、闸门与当前状态
│   ├── plasma_state_contract.md  # PlasmaState v0.1 契约
│   ├── rate_data.md              # 速率 manifest、积分公式、本地摄取与合成基准警告
│   ├── global_model.md / solver.md / export_and_ui.md   # Phase 1 模型/求解/导出
│   ├── metal_model.md            # Phase 2 Ar–Al/Cu 模型、模式 B、靶闭合与 CLI/导出
│   ├── inference_uq.md           # Phase 2 反演、轮廓似然、局部 UQ 与电学不可辨识反例
│   ├── data_provenance.md        # 数据来源、许可与公开仓库红线
│   ├── validation.md             # Phase 0–1 验证与 G1
│   └── validation_phase2.md      # Phase 2 验证、有限域与 G2
│   └── decisions/                # ADR-0001..0004
├── scripts/run_validation.py     # Phase 1 一键复算
├── scripts/run_phase2_validation.py  # Phase 2 一键复算
├── results/                      # phase1_report.md、validation_summary.json、figures/、tables/、states/、phase2/ 与 phase2_report.md
├── .github/                      # CI（pytest + CLI smoke + Phase 1/2 validation）与 PR 模板
└── legacy/pvdstatelab/           # 原 PVDStateLab v0.1.0 归档（只读参考）
```

---

## 4. PlasmaState v0.1（共享接口）

- **形态**：JSON manifest + NPZ 数组（`allow_pickle=False`）；数组形状 `(n_times, n_zones)`。
- **单位口径**：SI 为主；电子温度/平均能量/EEDF 能量用 eV，气体温度用 K。
- **规范物种**：`Ar, Ar+, Ar*, Al, Al+, Cu, Cu+`；Phase 1 启用 `Ar/Ar+/Ar*`；Phase 2 Ar–金属模型使用 `Ar, Ar+, M, M+, e`（`Al/Al+` 或 `Cu/Cu+`）。
- **EEDF**：`energy_eV` 严格递增非负，`probability_per_eV` 满足 ∫f(E)dE=1（容差 `1e-6`）；稳态带 Maxwell EEDF，瞬态无 EEDF（v0.1 限制）。
- **Phase 2 映射**：`electron_density_m3 = n_Ar+ + n_M+`；`zones[0].target_area_m2` 记录靶面积；模式 B provenance 记录 `I = e A_t (1+γ)Γ_t` 靶电流闭合、双速率数据集、合成靶闭合、`metal_spectra_or_cr_included=false`；无需提升 schema 版本。

完整字段、校验规则与版本演进见 [docs/plasma_state_contract.md](docs/plasma_state_contract.md)。

---

## 5. 路线图摘要

| 阶段 | 目标 | 状态 |
|---|---|---|
| Phase 0 | 改名归档、仓库规范、PlasmaState v0.1、CI 与协作规范 | 已完成 |
| Phase 1 | 纯 Ar 0D 全局模型 MVP（W1–W5） | **完成（W1–W5；合成/解析基准范围）** |
| Phase 2 | Ar–Al/Cu DCMS 与模式 B：金属溅射/电离、二次电子/能量闭合、DC V/I 约束、UQ 与电学不可辨识反例（金属 CR/光谱另立任务） | **完成（合成基准范围；G2 `PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`）** |
| Phase 3 | HiPIMS 瞬态电离区模型（IRM）与 V(t)/I(t) 波形、二次电子加热、气体稀薄化 | 未开始（需用户确认） |
| Phase 4 | Ar–N₂–Al 反应溅射 + Berg 耦合 | 计划 |
| Phase 5 | 模式 C 数据同化、多源观测融合、UQ、代理模型与工艺优化 | 计划（Phase 2 已建立推理/UQ 基础） |

详细任务与闸门见 [docs/roadmap.md](docs/roadmap.md)。

### Phase 1 实测摘要（合成/解析基准范围）

- `python scripts/run_validation.py`：9/9 检查通过；生成 [results/phase1_report.md](results/phase1_report.md)、[results/validation_summary.json](results/validation_summary.json)、4 图、表与 4 个导出状态。
- 速率积分解析最大相对误差 `3.64e-5`；约化稳态（200 W）`ne=2.26933e17 m^-3`、`Te=2.749129 eV`；Ar* 池 `Te=1.985568 eV`、`n*=6.43805e15 m^-3`。
- 功率/气压扫描全部成功稳定；功率阶跃累计粒子/能量闭合 `9.05e-12`/`3.40e-12`，2 s 后相对 400 W 稳态偏差 `8.84e-11`；求解器敏感性最大 Te 相对误差 `1.75e-7`。
- 6 个合成有限域 + 5 项排除；G1 在合成/解析基准范围通过；真实 Ar 数据与真实装置验证未做。

### Phase 2 实测摘要（合成基准范围）

- `python scripts/run_phase2_validation.py`：8/8 检查通过，约 21 s；生成 [results/phase2_report.md](results/phase2_report.md)、[results/phase2_validation_summary.json](results/phase2_validation_summary.json)、4 张图、表与 3 个金属导出状态；G2 状态 `PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`。
- **稳态（模式 B，合成 Al/Cu）**：Al（-350 V, 2 A, η=0.7）`Te=2.4850 eV`、`ne=9.7394e17 m^-3`、金属离子份额 0.0853；Cu（-400 V, 3 A）`Te=2.4085 eV`、`ne=1.9538e18 m^-3`、份额 0.2194；粒子/金属/Ar 核/能量缩放闭合 `≤1.65e-16`，求解残差 `<1e-14`，均线性稳定。
- **模式 B 电学恒等式**：`P_abs=η|V|I` 与 `I=e A_t(1+γ)Γ_t` 相对误差 0；Al/Cu 电压扫描 300–500 V（2 A）全部成功稳定且在 Te∈[1,5] eV 合成适用域内。
- **瞬态闭合（Al，0.1 s BDF，初始扰动）**：最大相对闭合 `1.03e-9`，末态相对稳态最大偏差 `4.78e-7`。
- **UQ/可辨识性**：示例性合成 UQ 相对不确定度 ne=0.146、Te=0.0159；单个电学工况下 η_abs 与壁面损失面积尺度：Jacobian 秩 1、相关 −1.0、轮廓似然完全平坦（max Δcost `7.9e-27`）、1σ 区间上下无界；两对简并参数均精确复现电学观测但 Te 相差 0.350 eV、金属离子份额相差 0.0878。加入 Te 观测后恢复秩 2（条件数 35.3，仍弱约束）。
- **有限域**：6 个验证域 + 7 项明确排除（真实 Al/Cu 数据、真实装置验证、波形/HiPIMS、Ar* 池组合、金属弹性/激发/电荷交换、金属 CR/光谱、靶电流分解/鞘层几何）。

---

## 6. 参与开发

- 开始任何修改前请先读 [AGENTS.md](AGENTS.md) 与相关 ADR。
- 分支与 PR 流程见 [CONTRIBUTING.md](CONTRIBUTING.md)；PR 请附实际测试命令与输出。
- 禁止事项：引入 ArSpecTwin 运行期依赖、把 `legacy/` 当新主线依赖、提交受限原始数据、把合成/示例结果表述为真实实验验证、未经用户确认启动 Phase 3、把合成 Al/Cu 参数当作真实材料常数。

## 7. 许可

本仓库尚未声明开源许可证；在许可证确定前默认仅限项目内部协作使用。第三方数据/代码许可独立适用，见 [docs/data_provenance.md](docs/data_provenance.md)。
