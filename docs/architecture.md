# 架构说明

## 1. 目标与非目标

**目标**：建立从 PVD 工艺/电学输入到等离子体状态的物理约束计算引擎，以版本化的 `PlasmaState` 作为唯一对外状态接口，使后续表面反应、数据同化、光谱协作与工艺优化都围绕同一状态定义展开。

**当前状态与非目标**：Phase 0–5 主线规划均已完成（合成基准范围）：Pure Ar、Ar–Al/Cu DCMS/模式 B、双区 HiPIMS IRM、Berg 反应溅射迁移与双向耦合、模式 C 合成多观测同化/UQ/受限域代理/工艺窗口优化；**非目标/后续独立任务**：真实实验/OES 标定/装置验证/闭环控制、端到端黑箱代理、完整三维等离子体仿真、PIC-MCC、空间/鞘层分辨与磁控几何、第一性原理气体加热、详细 N/N₂ 等离子体化学与 N₂ CR/光谱、空间/亚表面表面动力学、脉冲分辨表面耦合、脉冲/反应溅射模式 C 同化、金属 CR/光谱（另立任务）、ArSpecTwin 运行期耦合。

## 2. 分层与数据流

```text
工艺/设备/电学输入（配置、波形、工况）
              │
              ▼
┌─────────────────────────────────────────────┐
│ discharge/                                  │
│  chemistry / rate data / EEDF               │
│  power & electrical coupling                │
│  global model (Phase 1 Ar / Phase 2 metal) │
│  → two-zone HiPIMS IRM (Phase 3)            │
└─────────────────────────────────────────────┘
              │  写出
              ▼
┌─────────────────────────────────────────────┐
│ state/  PlasmaState v0.1（共享契约，只依赖 numpy）│
│  JSON manifest + NPZ arrays                 │
└─────────────────────────────────────────────┘
        │              │              │
        ▼              ▼              ▼
  visualization/   inference/    文件导出（未来）
  诊断与图表       反演/UQ/同化   版本化 JSON/NPZ/CSV
        │
        ▼
   app/ 与 cli.py（编排层，不写物理公式）
```

已实现/仍待扩展：

- `inference/`（Phase 2 已实现基础）：有界 NLS、SVD 秩/条件数/相关、轮廓似然、局部弹性与一阶 UQ、电学单源不可辨识反例；Phase 5 继续扩展到电学+OES 多源融合、全局/贝叶斯 UQ 等。
- `surface/`（Phase 4，占位）：读取 `PlasmaState` 的离子通量/能量与气体密度，耦合反应溅射表面覆盖率，返回有效产额/气体消耗。
- 外部光谱/CR 协作（另立任务）：仅通过版本化文件导出 `PlasmaState`，不在本仓库 import ArSpecTwin。

## 3. 模块职责与依赖方向

| 模块 | 职责 | 允许依赖 | 不允许 |
|---|---|---|---|
| `pvdplasmatwin.state` | `PlasmaState`、`Zone`、`EEDF`、规范物种、校验、JSON+NPZ I/O | numpy | scipy、Streamlit、ArSpecTwin、legacy |
| `pvdplasmatwin.discharge` | Phase 1 纯 Ar 全局模型；Phase 2 Ar–金属 DCMS/模式 B；Phase 3 双区 HiPIMS IRM、周期波形与周期求解器 | `state`、`data`、numpy/scipy/pandas | 直接写 UI、跨项目 import、在核心内静默裁剪越界状态 |
| `pvdplasmatwin.data` | 速率数据 manifest/哈希/许可校验、本地摄取、Maxwell 速率积分、合成 Ar/Al/Cu 速率与靶参数、数据治理 | numpy、`state` | 把受限原始数据放入公开仓库、把合成基准/合成靶参数当真实数据 |
| `pvdplasmatwin.surface` | Phase 4 Berg 反应溅射表面模型（参数/ODE/稳态折叠/动态扫描/反演）与 PlasmaState 双向耦合 | `state`、`discharge`、`inference`、numpy/scipy/pandas | 反向依赖 `app`、导入 legacy 或 ArSpecTwin |
| `pvdplasmatwin.inference` | Phase 2 有界 NLS/轮廓似然/SVD 可辨识性/局部 UQ/电学反例；Phase 5 模式 C 同化、Chebyshev 代理、工艺窗口优化 | 模型 callable、`discharge`/`surface` 公共接口、`state` | 把特定实验硬编码进核心、秩亏时输出伪唯一解、端到端黑箱替代物理 |
| `pvdplasmatwin.export` | W4/Phase 2/3/5：结果 → PlasmaState v0.1（模式 A/B/C、provenance/applicability/uncertainty） | `state`、`discharge` | 新物理闭合、外部 ArSpecTwin 调用 |
| `pvdplasmatwin.visualization` | W4：Plotly 图；Phase 1/2 matplotlib 报告图 | `discharge` 结果、plotly/matplotlib | 修改物理状态 |
| `pvdplasmatwin.app`、`cli.py` | W4：参数输入、调用核心、PlasmaState/CSV 导出；CLI 放电案例 | 所有公共模块 | 重复实现物理公式、静默修正非法输入 |

**依赖规则**：

1. `state/` 是叶子模块，只依赖 numpy；任何模块都可以依赖它，它不依赖任何业务模块。
2. `discharge/` 只通过 `PlasmaState` 与外部交换结果；内部求解器可有自己的私有数据结构，但输出必须可无损转成 `PlasmaState`。
3. `legacy/` 与新主线完全隔离；新包不得 `import pvdstatelab` 或 `from legacy...`。
4. 任何阶段不得在 `pyproject.toml`、源码、测试中依赖或调用 ArSpecTwin（跨项目协作另立任务，仅版本化文件）。
5. 核心物理模块不得在 import 时要求 Streamlit；UI 只是薄编排层。

## 4. 当前目录

```text
src/pvdplasmatwin/
├── __init__.py          # 版本
├── __main__.py          # python -m pvdplasmatwin
├── cli.py               # info/rates/global-*/metal-*/validate-state/app
├── state/
│   ├── species.py       # 规范物种 + 别名 + Phase 1 启用检查
│   ├── eedf.py          # EEDF 契约 + Maxwellian 构造
│   ├── plasma_state.py  # PlasmaState / Zone 与校验
│   └── io.py            # JSON manifest + NPZ
├── export.py            # W4：模型结果 → PlasmaState v0.1（模式 A/B）
├── discharge/           # Phase 1：global_ar.py/solver.py/power.py；Phase 2：global_ar_metal.py/metal_solver.py；Phase 3：irm.py/irm_solver.py
├── surface/             # Phase 4：parameters.py/berg.py/protocols.py/solver.py/inference.py/coupling.py
├── inference/           # Phase 2：least_squares.py/uq.py/electrical_identifiability.py；Phase 5：assimilation.py/surrogate.py/process_optimization.py
├── data/                # rates.py、ingest.py、metal_targets.py、manifests/、rates/（合成 Ar/Al/Cu 基准）
├── visualization/       # figures.py（Plotly）；report_figs.py/phase2_figs.py/phase3_figs.py/phase4_figs.py/phase5_figs.py（matplotlib 报告图）
└── app/                 # W4：streamlit_app.py（最小四标签工作区）
app.py                   # Streamlit 根入口（Phase 1 四标签）
```

## 5. 关键设计取舍

- **为什么选择 JSON manifest + NPZ 而不是单个 JSON**：时间/分区/物种数组可能较大；manifest 可读、可 diff、可记录来源与适用域，NPZ 高效且 `allow_pickle=False` 安全加载。
- **为什么数组统一为 `(n_times, n_zones)`**：稳态是 `(1, 1)` 的特例，Phase 3 的 IR/体区双区模型不需要更换 schema；同时避免一维数组在时间/分区之间的歧义。
- **为什么 `Ar*` 显式标记 `effective_lumped`**：全局模型的激发态损失与步进电离需要有效池，但它不是能级布居；接口层必须防止未来被误当作光谱输入。
- **为什么 Phase 1 不与 ArSpecTwin 耦合**：当前 ArSpecTwin 没有 `PlasmaState` 契约，且其 CR 入口只接受 `te_eV/ne_m3/total_ar_m3/...`；先独立完成纯 Ar 基准与契约，后续再以文件接口对接，避免两个项目互相锁死。
- **多 Agent 并行**：契约层冻结后，速率数据/manifest、全局模型核心、求解器/验证、CLI/UI 可以由不同 Agent 在独立目录并行；共享文件修改需走 ADR 与契约测试。
