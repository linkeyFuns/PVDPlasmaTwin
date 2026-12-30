# ADR-0001：项目改名、旧代码归档与 Phase 1 独立开发

- 日期：2026-12-30
- 状态：已接受

## 背景

PVDStateLab 已完成反应溅射 Berg 模型与反演 MVP，但项目定位调整为 **PVDPlasmaTwin**：先做磁控溅射“工艺 → 等离子体状态”的放电物理引擎，再逐步扩展金属、HiPIMS 与反应溅射。原 PVDStateLab 代码与新 Phase 1 主线（纯 Ar 0D 全局模型）在模型对象、状态接口和阶段目标上不同。

同时，ArSpecTwin v0.9.3 已存在，但没有 `PlasmaState` 契约，其 CR 入口只接受特定标量输入（`te_eV, ne_m3, total_ar_m3, ...`），且 EEDF 路径仅覆盖 Ar I，金属 CR 能力未确认。

## 决策

1. 将公开仓库 `linkeyFuns/PVDStateLab` 改名为 `linkeyFuns/PVDPlasmaTwin`（GitHub 自动重定向旧 URL）。
2. 旧 PVDStateLab 快照打标签 `pvdstatelab-v0.1.0`，代码、测试、文档与验证结果整体归档到 `legacy/pvdstatelab/`；新主线不 import、不依赖 legacy。Berg 模块留待 Phase 4 重新迁入 `surface/`。
3. **Phase 1 独立开发**：不在 `pyproject.toml`、源码、测试、CI 中依赖/导入/调用 ArSpecTwin。未来协作另立任务，通过版本化 JSON/NPZ/CSV 文件契约进行，不修改 ArSpecTwin 源码。
4. 新包名 `pvdplasmatwin`，先建立 `PlasmaState v0.1` 契约、仓库规范、CI 与多 Agent 协作规则，再实现 Phase 1 物理。
5. Al/Cu 金属 CR/光谱作为独立任务，不纳入当前仓库路线。

## 影响

- 旧项目结果仍可在 `legacy/pvdstatelab/` 查阅与复算；新主线代码结构、依赖与测试均从零规范。
- 新主线无需等待 ArSpecTwin 接口变更，可独立完成 Phase 1 基准与验证。
- 未来若需要 ArSpecTwin 消费 PlasmaState，应另行设计导出适配任务（可能在 ArSpecTwin 侧做变更）。
