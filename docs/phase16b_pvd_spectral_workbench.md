# Phase 16B：PVD 光谱与工艺工作台（PlasmaState v0.2、光谱协议 v0.2、流水线与六模块 Workbench）

更新：2027-01-02。分支：`feat/phase16b-workbench`；基线：main `3a0c5f0`（Phase 15）。范围：PlasmaState v0.2 加法契约与动态气体导出、固定电荷态光谱 v0.2 严格协议与混合 Ar–Al/Cu 背景、多时间点双区光谱流水线、可配置批量编排/缓存/恢复、Workbench 六模块重组、CLI/UI 一致性与端到端证据。不修改 A 线放电物理方程、不新增金属 CR、不修改 ArSpecTwin 仓库、不引入 ArSpecTwin 运行期依赖；器件级验证保持 BLOCKED。

## 1. WP1 PlasmaState v0.2 加法契约与动态气体导出

- `SCHEMA_VERSION = "0.2.0"`；加载兼容 `0.1.0`（`SUPPORTED_LOAD_SCHEMA_VERSIONS`），旧 v0.1 文件按加法迁移并在 `provenance["schema_migrations"]` 记录，缺失的新字段为 `None`/`{}`，不伪造动态值或光谱能级。
- 新增可选字段（既有字段名称、单位、形状和含义不变）：

| 字段 | 形状/单位 | 语义 |
|---|---|---|
| `gas_density_m3` | `(n_times, n_zones)` m⁻³ | 动态中性气体总密度 |
| `gas_internal_energy_density_J_m3` | `(n_times, n_zones)` J m⁻³ | 单原子气体热内能密度 |
| `electron_groups` | JSON 扩展对象或 `None` | 可选冷/热/主电子群密度与温度分组；群密度和闭合到 `electron_density_m3`、温度闭合到 `electron_temperature_eV`、群能量和闭合到总电子能量（若给出）；不在 `species_densities_m3` 重复计数 |
| `species_totals_m3` | `{name: (n_times, n_zones)}` 或 `{}` | 物种/核类总量（如 `Ar_total`、`Ar_total_ion`、`Al_total_ion`、`metal_total_neutral`）；与逐物种密度独立，不替代原字段 |
| `level_populations_m3` | `{level_id: (n_times, n_zones)}` 或 `{}` | 已分辨能级子集；仅接受真实光谱能级 ID，禁止 `Ar*` 及任何 `effective_lumped` 有效集总物种作为能级或前缀 |

- 动态气体关系（存在对应字段时校验，`gas_density_m3` 与 `gas_internal_energy_density_J_m3` 同时给出时也检查相容）：

$$P_g = n_g k_B T_g,\qquad u_g = \frac{3}{2} n_g k_B T_g\quad[\mathrm{J\,m^{-3}}].$$

- Phase 15 IRM 扩展态 (`couple_neutral_gas_dynamic=True`) 导出时写入逐时间/逐区动态 `gas_density_m3`、`gas_internal_energy_density_J_m3`，并令 `gas_temperature_K`、`gas_pressure_Pa` 为该动态值（不再写固定参数）；固定输入参数保留在 provenance 并注明未用于动态工况。`species_totals_m3` 写入 Ar/Al/Cu 核与总离子/中性总量；动态 `Ar*`/双群电子等按 v0.2 扩展字段携带，`Ar*` 仍保持有效池语义、不进入 `level_populations_m3`。
- 未开启扩展态时，既有 Phase 1–15 模型导出行为与回归保持兼容；未打开动态气体时不新造时间变化气体字段。

## 2. WP2/WP3 固定电荷态光谱协议 v0.2 与混合 Ar–Al/Cu 背景

详见 [interop/arspec_fixed_charge_state_spectrum_v0.2.md](interop/arspec_fixed_charge_state_spectrum_v0.2.md) 与 [ADR-0018](decisions/ADR-0018-phase16b-plasma-state-v0.2-and-spectral-protocol.md)。

### 2.1 请求 `arspec_cr_request 0.2.0`

- 规范化 JSON 身份哈希 `request_content_sha256 = SHA256(canonical_json(request excluding this field))`（keys 排序、紧凑分隔符、UTF-8、`allow_nan=False`）。
- 每条 `(time, zone)` 记录保留真实 `electron_density_m3`（不由背景离子重算或截断），并含：
  - `charge_ledger_m3`：所有状态离子的 `ion_densities_m3`、`ion_charge_densities_m3`、`ion_charges`、`total_ion_charge_density_m3`、`electron_density_m3`、`charge_neutrality_relative_error`、`includes_all_state_ions=true`、`ar_star_in_charge_ledger=false`；
  - 非 Ar⁺ 背景离子（如 `Al+`、`Cu+`）的 `background_ion_densities_m3`、`background_ion_charge_density_m3`，策略 `background_policy="inactive_background_ions_preserved_not_solved_metal_cr_excluded"`、`metal_cr_included=false`；
  - `Ar*` 仅作为 `ar_star_effective_lumped_m3` 有效池，明确非光谱能级。
- 校验拒绝非有限数、总 Ar 不一致、`Ar*` 声明为光谱能级、缺失或不闭合的离子账本、金属 CR 声明。
- 兼容读取 `0.1.0` 请求；新构建请求为 `0.2.0`。

### 2.2 响应 `arspec_fixed_charge_state_spectrum 0.2.0`

- 严格 JSON 解析拒绝 `NaN`/`Infinity` 常量并递归校验所有数值有限。
- 校验请求/响应身份：`request_id`、`request_content_sha256`、`source_state_id`、`request_record_index`、`record_time_s`、`record_zone_id`、输入 Te/ne/Ar*。
- 校验数据版本：`data_version` 的 `model_id`、`dataset_sha256`、`temperature_policy`、`consumer_version`、`request_schema_version` 与顶层/请求一致。
- 校验光谱适用域：响应必须提供显式 `applicability`（声明波长范围、LOS、`validity_domain` 或 `null`、`domain_status`、告警、仅模拟/无实验验证标志）；`validity_domain` 若为映射则必须非空、仅含受支持轴（`electron_temperature_eV`、`electron_density_m3`）、每轴为有限正递增 `[lo, hi]` 二元界且至少一个有效轴，`domain_status` 必须与实际在域/域外一致；声明域外请求拒绝；数据集未声明适用域时置 `null` 并给出告警，不伪造适用域；波长范围与响应谱线一致。
- 区分三类残差（`Ap + S_ext = 0` 约定）：
  - `constraint_residuals`：被替换行施加的物种总粒子数约束残差（目标 − 求得总量）；
  - `equilibrium_residuals`：未替换的 Ar I/Ar II 稳态矩阵行的完整残差范数；
  - `replaced_equilibrium_equations`：被替换平衡方程行的 `A p` 平衡残差与外部源汇 `S_ext = -A p`，并要求 `distinct_from_constraint_residuals=true`。
- 验收扩展：保留旧六项 `solver_acceptance`，新增请求身份、数据版本、适用域、完整离子账本、约束/平衡残差、约束与外部源汇区分等标志；混合背景下总离子电荷账本闭合到真实 `ne`（相对容差 `1e-6`），纯 Ar `Ar+ == ne` 为特例而非通用约束。账本必须给出与 `ion_densities_m3` 键集合一致的 `ion_charges` 与 `ion_charge_densities_m3`（离子电荷为规范整价且电荷密度 `= z_i n_i`），使用规范键 `charge_neutrality_relative_error`（拒绝旧 `relative_error_to_true_ne`）并与重算值一致；顶层准中性相对误差、`ar_charge_density_m3`/`background_ion_charge_density_m3`、策略字符串 `inactive_background_ions_preserved_not_solved_metal_cr_excluded` 必须一致；`replaced_equilibrium_equations` 必须含与 `ArI`/`ArII` 精确对应的 `removed_row_external_source_m3_s` 映射，且各项等于 `external_source_sink_term_S_m3_s`。
- 消费者脚本 `scripts/arspec_fixed_charge_state_consumer.py` 独立只读运行；背景离子只进入电荷账本，不求解金属 CR、不产生金属谱线；有效 `Ar*` 不映射真实能级；不修改 ArSpecTwin 仓库、`state_modified=false`、`arspec_repository_modified=false`。旧 `0.1.0` 响应仍可由校验器读取。

## 3. WP4 多时间点、双区光谱流水线

实现：`src/pvdplasmatwin/spectral_pipeline.py`；CLI：`spectral-run`；Workbench：虚拟光谱模块。

### 3.1 后端

| 后端 | 行为 | 物理光谱标记 |
|---|---|---|
| `contract_test` | 显式标注的合成协议测试谱，用于流水线/UI/一致性的无外部环境测试；不是物理 CR 计算 | `physical_spectrum=false` |
| `precomputed` | 按 `(request_id, request_content_sha256, record_index)` 精确匹配预计算响应 JSON；缺失即报错 | 由响应字段与校验决定 |
| `external_consumer` | 通过子进程调用独立只读消费脚本，显式配置 ArSpecTwin 私有 Python、asset root、可选 src/脚本/缓存目录；不导入也不修改 ArSpecTwin | 外部响应声明且通过校验时为 `true`（仍仅模拟假设） |

### 3.2 选择与聚合

- 从现有 `PlasmaState`（含 Phase 15 双区周期状态）构建请求；每选中 `(time_index, zone_id)` 一条记录；`precomputed`/`request_path` 必须与状态内容完全匹配，不允许把其他状态的谱复用到当前状态。
- `request_id` 与固定 `created_utc` 决定可复现请求身份；CLI 与 Workbench 使用相同状态/参数时 `request_content_sha256` 与校验结果一致。
- 选中时间点必须严格递增。设谱线 $\ell$ 在区域 $z$、时间 $t_i$ 的辐射亮度为 $L_{\ell,z}(t_i)$ [W m⁻² sr⁻¹]，归一化区域权重 $w_z>0,\ \sum_z w_z=1$（缺省等权）：

$$L_{\ell}^{\mathrm{spatial}}(t_i)=\sum_z w_z L_{\ell,z}(t_i),$$

$$E_{\ell,z}=\int_{t_0}^{t_{N-1}} L_{\ell,z}(t')\,dt' \approx \sum_{i=0}^{N-2}\frac{t_{i+1}-t_i}{2}\left[L_{\ell,z}(t_i)+L_{\ell,z}(t_{i+1})\right]\quad[\mathrm{J\,m^{-2}\,sr^{-1}}],$$

$$\bar L_{\ell,z}=\frac{E_{\ell,z}}{t_{N-1}-t_0},\qquad \bar L_{\ell}^{\mathrm{spatial}}=\frac{E_{\ell}^{\mathrm{spatial}}}{t_{N-1}-t_0}.$$

- 稳态单时间点：`integration_method="not_applicable_steady_state"`，积分值为 `null`、时间平均即该时刻值。
- `complete_period=true` 仅当选中状态全部时间索引且时间网格跨度非零；此时 `period_s` 为时间跨度，否则 `period_s=null`、积分只是部分周期/子区间积分并显式标记（不能将子区间积分称作全周期脉冲能量）。

### 3.3 产物

给定输出目录时写出：`arspec_request.json`、`pipeline_result.json`、`time_resolved_spectra.csv`、`spatial_weighted_time_resolved_spectra.csv`、`pulse_integrated_spectra.csv`、`spatial_weighted_pulse_integrated_spectra.csv`、`records/record_*.json`（逐记录请求身份、后端来源、校验结果与响应路径/摘要），并在 `pipeline_result.json` 中记录 `artifact_paths`、限制与 `state_modified=false`、`arspec_repository_modified=false`。

### 3.4 本地真实周期状态证据（非公开受限数据）

本地只读真实周期状态经 `external_consumer` 的域内子集（`time_indices=[1,2,3,4]`，IR/bulk）8 条记录全部校验通过，最大准中性相对误差 `2.05e-15`，物理光谱标记 `true`，最高 Ar I 积分线约 `811.754/763.721/842.696 nm`；因余辉 Te 最低约 `0.07099 eV` 低于外部数据集声明的连续 Te 域 `[1, 4.5] eV`，全周期运行显式拒绝，`complete_period=false`。完整输出/日志仅存 gitignored `data_local/phase16b/`，公开仓库仅保留汇总表。

## 4. WP5 批量工况任务编排

实现：`src/pvdplasmatwin/batch.py`；CLI：`batch-validate`、`batch-run`、`batch-status`；示例：`examples/spectral/batch_example_v0.1.json`。

- 规范 schema：`pvdplasmatwin_batch_spec 0.1.0`；状态：`pvdplasmatwin_batch_status 0.1.0`；缓存条目：`pvdplasmatwin_batch_cache_entry 0.1.0`。
- 任务类型：
  - `condition`：`config_path` 指向标准化工况配置，调用既有 `run_condition_config`（真实后端）；产物含导出 `PlasmaState`；
  - `spectral`：`state_path` 或 `state_from_task`（依赖任务的导出状态），参数透传流水线（`backend`/`backend_config`/`request_id`/`created_utc`/`request_path`/`time_indices`/`zone_ids`/`zone_weights`/`include_transitions`/`write_csv`/`rel_tol`）。
- 严格校验：schema/版本、未知字段、`task_id` 唯一/格式、未知依赖、循环依赖、`state_from_task` 必须列入 `depends_on`、`output_subdir` 禁止路径穿越/指向 tasks 根目录/任务间父子目录重叠；依赖拓扑排序执行。
- 兼容/前提检查（`check_task_compatibility`/`check_batch_compatibility`）区分硬失败与前提缺失：条件配置/设备文件、状态文件、支持的 schema、模型能力、谱后端、外部消费环境 `python_executable`/`asset_root`/脚本/ArSpecTwin src 等显式记录；缺失前提时状态 `failed` 且错误类型 `PrerequisiteError`，不以缓存命中掩盖。
- 缓存：每任务确定性 cache key 覆盖任务定义、规范版本、配置/状态文件内容哈希（状态 manifest 归一化运行时间戳，状态数组按 manifest `arrays_file` 解析并哈希）、相关选项与外部资产配置指纹；命中前对任务输出目录做精确文件/目录索引与 SHA256 完整性校验，产物被增删改即失效重跑；相同输入二次运行全部 `cached` 且不增加 attempt；依赖上游状态的 `spectral` 任务将缓存判定推迟到依赖任务完成后，用当前上游输出重算 cache key，上游工况变更时自动失效重跑。
- 状态/失败恢复：`batch_status.json` 原子更新，每任务记录 `status`（`pending/running/success/cached/failed/skipped`）、`attempts_total`、历史、错误类型/消息、缓存命中、产物摘要；`resume=true` 支持修复规范后恢复失败任务；依赖失败的任务标记 `skipped`/`DependencyFailed`，独立任务继续执行；`only_tasks` 选择性执行不触碰未选任务；`max_retries` 有界重试并记录失败尝试历史。
- 失败分类：`PrerequisiteError`（外部前提/输入文件缺失）、`DependencyFailed`、配置/解析错误、任务执行异常（未知）等，不把失败改写为成功或物理结论。

## 5. WP6 六模块 Workbench 与 CLI

实现：`src/pvdplasmatwin/app/unified_workbench.py`、`cli.py`；入口 `python -m pvdplasmatwin.cli app` / `streamlit run app.py`。侧栏保留数据资产来源、设备配置与综合可信度；共享物理后端不复制公式。详见 [workbench.md](workbench.md)。

顶层六个有序模块：

1. **设备与工况**：展示侧栏设备配置（SI 输入）与数据可信度；加载/校验/运行标准化工况配置（`run_condition_config` 真实后端），保存 `unified_condition_state` 供后续模块使用，显示模型/任务/条件 ID/schema 摘要。
2. **物理求解**：嵌套 `纯 Ar`、`DCMS`、`HiPIMS`（含 Phase 15 综合耦合/延拓/checkpoint 控件）、`Berg 反应溅射` 四个真实后端求解子页。
3. **等离子体状态**：嵌套 `状态演化`、`导出与校验`（PlasmaState JSON/NPZ 下载、回读校验、`arspec_cr_request` 文件适配与 `Ar*` 排除说明）。
4. **工况空间**：批量规范校验/兼容性检查、`run_batch` 执行、缓存/恢复、持久化状态刷新、任务结果表；同时保留 Berg 合成参数反演/UQ 演示（明确合成基准）。
5. **虚拟光谱**：状态来源默认会话状态（可选文件）、后端 `contract_test`/`precomputed`/`external_consumer`、`request_id`/固定 UTC 时间戳、时间索引/区域/区域权重/逐跃迁选项、输出目录与后端配置；展示校验指标、物理光谱标记、分区/空间加权积分谱与 CSV 下载；`contract_test` 显示非物理警告。
6. **验证与数据**：数据需求/来源可信度、模型能力与适用域、独立文献/物理验证阻塞门、Phase 15 验证摘要与 Phase 16B 验证摘要。

CLI 新增/同步：

- `spectral-run --state ... [--output-dir ...] [--backend ...] [--request-id ...] [--created-utc ...] [--time-indices ...] [--zone-ids ...] [--zone-weights-json ...] [--no-transitions]`
- `batch-validate --spec ...`
- `batch-run --spec ... [--output-dir ...] [--no-resume] [--only-tasks ...] [--max-retries ...]`
- `batch-status --output-dir ...`
- `info` 增加 `plasma_state_schema="0.2.0"`、`phase16b_models` 与 `phase16b_status`。

## 6. 边界与阻塞

- 所有 `contract_test` 光谱为合成协议测试，不是物理或实验光谱；外部 `external_consumer` 光谱为本地只读 ArSpecTwin 资产上的模型假设结果，仍未完成器件级/实验验证，器件级验证保持 BLOCKED。
- 不构建金属 CR、不产生 Al/Cu 谱线；混合背景仅保持真实 `ne` 与完整离子电荷账本；有效 `Ar*` 永不映射真实光谱能级；未修改 ArSpecTwin 仓库。
- 真实受限数据/完整谱/本地周期输出仅存 `data_local/`；公开证据只含派生指标/哈希/相对路径，无本机绝对路径。
- 未建立严格 published-fit 全周期可信解；Phase 14/15 仍开放的 evaluated 数据、多物种固定态、金属 CR、器件验证等保持原状。
