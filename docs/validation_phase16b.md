# Phase 16B 验证与验收（PVD 光谱与工艺工作台）

更新：2027-01-02。分支 `feat/phase16b-workbench`（基线 main `3a0c5f0`）。Gate：`PASS_FOR_SOFTWARE_AND_PROTOCOL_SCOPE_DEVICE_VALIDATION_BLOCKED`（7 checks：6 PASS + 1 `PASS_LOCAL_ONLY`；0 FAIL）。官方证据：[results/phase16b/phase16b_report.md](../results/phase16b/phase16b_report.md)、[results/phase16b/phase16b_validation_summary.json](../results/phase16b/phase16b_validation_summary.json)、[results/phase16b/tables/evidence_hashes.csv](../results/phase16b/tables/evidence_hashes.csv)。

复现：
```bash
python scripts/run_phase16b_validation.py   # 公开无外部依赖；若存在 gitignored data_local/phase16b 本地真实证据则记录为 PASS_LOCAL_ONLY
python -m pytest -q
python -m ruff check src tests scripts
python -m compileall -q src tests scripts
```

## 1. 检查结果（7 项：6 PASS / 1 PASS_LOCAL_ONLY / 0 FAIL）

| ID | 状态 | 内容与实测 |
|---|---|---|
| P16B-WP1-STATE-V02-DYNAMIC-GAS-01 | PASS | PlasmaState v0.2 保存/回读、旧 v0.1 加法迁移、`Ar*` 作为光谱能级被拒绝；Phase 15 动态中性气体周期状态导出（54 周期收敛）schema `0.2.0`，`gas_temperature_K` 1085.51→1546.23 K（变化 460.73 K）、`gas_pressure_Pa` 1.17013→2.00453 Pa（变化 0.83440 Pa），理想气体最大相对误差 `2.03e-16`、单原子内能关系最大相对误差 `2.19e-16`；`species_totals_m3` 含 Ar/Al/Cu 总离子/中性/核类键；扩展字段导出标记 `true`；耗时约 9.8 s |
| P16B-WP2-STRICT-PROTOCOL-MIXED-BACKGROUND-01 | PASS | 混合 Ar–Al–Cu 合成协议状态（真实 `ne=1.3e16 m^-3`，离子账本总电荷 `1.3e16`，含 `Al+`/`Cu+`）构建并校验 v0.2 请求；接受响应准中性相对误差 `0.0`、`Ar*` 非光谱、`metal_cr_included=false`；30/30 严格变异全部被拒绝：非有限辐射亮度/波长、请求 ID/身份哈希/源状态 ID 不匹配、数据版本哈希不一致、声明 Te 域外、波长范围不一致、缺失/空/未知轴/无界适用域、约束残差被篡改、外部源汇不等于 `-Ap`、外部源汇别名映射缺失/畸形/不一致、约束与外部源汇未区分、电荷账本缺离子、旧版 `relative_error_to_true_ne` 账本键、账本/顶层准中性相对误差缺失或不一致、离子电荷或电荷密度畸形/不一致、Ar/背景电荷账本不一致、非法背景策略、背景离子密度归零；`state_modified=false`、`arspec_repository_modified=false` |
| P16B-WP4-MULTI-TIME-DUAL-ZONE-PIPELINE-01 | PASS | 合成双区周期状态 `contract_test` 流水线 6 条记录全部校验通过（0 失败），时间索引 `[0,1,2]`、区域 `[IR,bulk]`、归一化权重 `{IR:0.25, bulk:0.75}`、`complete_period=true`、`period_s=2e-4`、梯形积分；最大准中性/约束相对误差 `0.0`；约束与外部源汇区分、`Ar*` 不映射光谱能级、无金属 CR、背景离子账本保留；`contract_test` 明确 `physical_spectrum=false`；空间加权积分最高线 Ar I 811.754 nm 对应 `1.3754e-7 J m^-2 sr^-1`（时间平均 `6.877e-4 W m^-2 sr^-1`）；12 个产物完整 |
| P16B-WP5-BATCH-ORCHESTRATION-01 | PASS | 示例批量规范校验/兼容性/前提检查通过，任务拓扑顺序 `pure_ar_steady → spectra_from_pure_ar`；首次运行 2 `success`、二次运行 2 `cached`，`batch_status.json` schema 正确；缺失配置故障场景首任务 `failed`/`PrerequisiteError`、依赖任务 `skipped`/`DependencyFailed`、独立任务 `success`；修复规范后恢复为 2 `success` + 独立任务 `cached`，失败/跳过数归零并保留尝试历史 |
| P16B-WP6-CLI-WORKBENCH-CONSISTENCY-01 | PASS | CLI `spectral-run` 与直接流水线 `request_content_sha256` 一致（`bb769dcd…`）、校验全部通过、`contract_test` 非物理；AppTest 无头检查 Workbench 顶层六模块顺序正确、默认状态来源 `session`、标准化工况运行真实后端 `pure_ar_global`（schema `0.2.0`）、批量校验/运行/状态正常、虚拟光谱 `contract_test` 运行通过且状态/ArSpecTwin 仓库未修改、4 个 CSV 下载按钮存在；UI 与 CLI 使用同一会话状态/请求参数产生完全相同请求身份与校验结果（`ui_cli_request_identity_match=true`、`ui_cli_validation_match=true`）；耗时约 1.7 s |
| P16B-WP4-LOCAL-REAL-PERIODIC-PIPELINE-01 | PASS_LOCAL_ONLY | 本地 gitignored 真实周期状态经 `external_consumer` 的域内子集证据（`time_indices=[1,2,3,4]`，IR/bulk）8 条记录全部通过，物理光谱 `true`，最大准中性相对误差 `2.045e-15`，空间积分最高 Ar I 线 811.754/763.721/842.696 nm（`1.028/0.371/0.309 W m^-2 sr^-1` 时间平均）；因全周期余辉最低 Te 约 `0.07099 eV` 低于外部数据集声明 Te 域 `[1,4.5] eV`，全周期运行被显式拒绝，`complete_period=false`、`period_s=null`；完整产物仅存 `data_local/phase16b/`。公开 CI 无本地 artifact 时该检查为 `NOT_EVALUATED_LOCAL_ARTIFACT_ABSENT`，不伪造通过 |
| P16B-WP7-EVIDENCE-HYGIENE-01 | PASS | `results/phase16b/` 下 JSON/CSV/Markdown 本机绝对路径扫描 0 命中 |

## 2. 边界、局限与未闭合项

- 已达成（软件/协议范围）：PlasmaState v0.2 加法契约（动态气体密度/内能、双群电子、物种总量、已分辨能级子集）与 v0.1 迁移；动态气体状态下压力/温度随时间真实变化而非固定值；固定电荷态光谱 v0.2 严格非有限值/请求响应身份/数据版本/适用域/约束与外部源汇区分校验；混合 Ar–Al/Cu 背景保持真实 `ne` 与完整离子电荷账本；有效 `Ar*` 不映射真实光谱能级；多时间点双区流水线输出时间分辨/空间加权/脉冲积分谱；可配置批量规范/依赖/兼容检查/完整性校验缓存/状态/恢复/重试；Workbench 六模块与 CLI 请求身份及校验一致；示例与公开证据可复现且无本机绝对路径。
- 未达成/阻塞：`contract_test` 仅为合成协议测试，不是物理光谱；外部物理光谱仅本地只读 ArSpecTwin 资产上的模型假设、非实验/器件验证，且全周期因余辉低 Te 超出声明域而拒绝，仅域内子集通过；金属 CR 与 Al/Cu 谱线不构建；A 线物理方程/速率/阈值未修改；器件级验证保持 `BLOCKED_DEVICE_LEVEL_VALIDATION`。
- 真实周期状态/完整谱/外部消费缓存仅存 gitignored `data_local/phase16b/`；公开仓库仅保存派生指标、哈希与显式标注的合成协议测试/示例产物。

## 3. 实际 UI 检查记录

`results/phase16b/workbench_ui_inspection.json` 记录 AppTest 无头工作台检查：无 exception/error；六个顶层模块标签为 `设备与工况 / 物理求解 / 等离子体状态 / 工况空间 / 虚拟光谱 / 验证与数据` 且顺序正确；嵌套标签观测到 `纯 Ar / DCMS / HiPIMS / Berg 反应溅射` 与 `状态演化 / 导出与校验`；条件/批量/光谱真实后端执行成功；`contract_test` 后端明确标记物理光谱 `false`；虚拟光谱 CSV 下载键 `dl_unified_spectral_*` 完整。

## 4. 工程质量记录

- `.venv/Scripts/python.exe -m pytest -o addopts="" -q` → **322 passed, 6 skipped, 8 warnings**（约 79.8 s；skips 为既有外部环境依赖测试）
- `.venv/Scripts/python.exe -m ruff check src tests scripts` → **All checks passed**
- `.venv/Scripts/python.exe -m compileall -q src tests scripts` → **OK**
- `.venv/Scripts/python.exe scripts/run_phase16b_validation.py` → `gate=PASS_FOR_SOFTWARE_AND_PROTOCOL_SCOPE_DEVICE_VALIDATION_BLOCKED failed=[]`
- 公开证据 `results/phase16b/` 绝对路径扫描 → 0 hits；本地受限状态/输出仅在 `data_local/phase16b/`。
