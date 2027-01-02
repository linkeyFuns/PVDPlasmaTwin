# ADR-0018: PlasmaState v0.2 加法契约与固定电荷态光谱 v0.2 协议

- 状态：已接受（Phase 16B，2027-01-02）
- 相关：`docs/plasma_state_contract.md`、`docs/interop/arspec_fixed_charge_state_spectrum_v0.2.md`、ADR-0017

## 背景

Phase 15 IRM 主模型支持动态中性气体、有效 `Ar*` 池、在线 Penning 与冷热双群电子，但导出器仍把 `gas_temperature_K`/`gas_pressure_Pa` 写为固定参数，且 `PlasmaState v0.1` 没有字段承载动态气体密度/内能、双群电子、物种总量或已分辨能级子集。固定电荷态光谱消费协议 v0.1 也没有严格校验 NaN/Infinity、请求/响应身份、数据版本、光谱适用域，以及混合 Ar–Al/Cu 背景下的完整离子电荷账本；被替换平衡方程的外部源汇与粒子数约束残差容易混淆。

## 决策

1. **PlasmaState 升级到 `0.2.0`（纯加法）**：新增可选字段 `gas_density_m3`、`gas_internal_energy_density_J_m3`、`electron_groups`、`species_totals_m3`、`level_populations_m3`。既有字段名称、单位、形状和含义不变。`state/` 仅依赖 numpy。
2. **加载兼容 `0.1.0`**：`SUPPORTED_LOAD_SCHEMA_VERSIONS=("0.1.0","0.2.0")`。加载 `0.1.0` 时按加法迁移，缺失的新字段为 `None`/`{}`，并在 `provenance["schema_migrations"]` 记录迁移，不伪造动态气体或光谱能级数据。
3. **动态气体闭包**：`gas_density_m3` 存在时校验 $P=n_g k_B T$；`gas_internal_energy_density_J_m3` 存在时校验单原子内能 $u=\frac{3}{2}n_g k_B T$。Phase 15 扩展态导出逐时间/逐区动态值，不再导出固定温度/压力；固定参数保留在 provenance 中并注明未用于动态工况。
4. **有效 `Ar*` 非光谱能级**：`level_populations_m3` 禁止 `Ar*`、任何有效集总物种及以 `Ar*` 开头的能级 ID；`electron_groups` 要求热/冷密度闭合到 `electron_density_m3`、温度闭合到 `electron_temperature_eV`、非负，并在同时给出时校验能量闭合。双群电子不在物种密度中重复计数。
5. **ArSpec 请求升级到 `0.2.0`**：保留 `0.1.0` 请求读取兼容；新增 `request_content_sha256`（规范化 JSON 身份哈希）、完整离子电荷账本 `charge_ledger_m3`（所有离子 + 总电荷 + 真实电子密度 + 相对误差）、非 Ar 背景离子 `background_ion_densities_m3`/`background_ion_charge_density_m3` 与 `metal_cr_included=false`。不构建金属 CR，不修改 ArSpecTwin 仓库；背景离子只进入电荷账本、不进入活动光谱求解，保持真实 `ne`。
6. **固定电荷态光谱响应升级到 `0.2.0`**：严格解析 JSON（拒绝 NaN/Infinity 常量）并递归有限性检查；响应必须回显请求身份（`request_id`、`request_content_sha256`、源状态/记录索引/时间/分区、Te/ne/Ar*）与数据版本（模型、数据集哈希、温度策略、消费端版本）；必须提供显式 `applicability`（波长范围、LOS、适用域声明状态与告警、`simulation_assumption_only`/`experimental_validation` 标志），不伪造未声明的适用域；必须分别报告：
   - `constraint_residuals`：被施加粒子数约束的物种总量与目标之差（约束行残差）；
   - `equilibrium_residuals`：未替换平衡方程行的完整 Ar I/Ar II 矩阵残差范数；
   - `replaced_equilibrium_equations`：被替换稳态平衡行上的 $A p$ 与外部源汇 $S_{ext}=-A p$（约定 $Ap+S_{ext}=0$），显式声明与约束残差不同；
   - 完整混合背景 `charge_ledger_m3` 与真实 `ne` 的一致性。
   旧 `0.1.0` 响应仍可由校验器读取（保持既有测试/本地旧产物兼容），新消费者对 `0.2.0` 请求输出 `0.2.0` 响应。
7. **适用域策略**：若本地 ArSpecTwin 数据集未声明光谱有效域，响应必须置 `validity_domain=null`、`domain_status="not_declared_by_spectral_dataset"` 并给出告警；若请求状态超出已声明域，校验失败；结果始终是模拟假设，`experimental_validation=false`，器件级验证仍 BLOCKED。

## 影响

- `state/` 契约版本升级，旧测试中的 schema 版本期望同步更新；旧 v0.1 状态文件可迁移加载。
- 导出器在 Phase 15 扩展态打开时输出真实动态气体/双群/Ar*/能级子集字段。
- 固定电荷态请求/响应 schema 版本变为 `0.2.0`；样例请求已重新生成；本地 ArSpecTwin 消费脚本为独立只读脚本，未修改 ArSpecTwin。
- 不修改任何放电物理方程、速率、阈值或验证门禁；不把合成/契约测试结果表述为实验或器件验证。
