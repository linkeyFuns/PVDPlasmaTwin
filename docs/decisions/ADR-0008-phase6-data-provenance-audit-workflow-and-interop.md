# ADR-0008：Phase 6 数据可信度、物理审查、标准化工作流与 ArSpec 文件适配

- 状态：已接受（2026-12-30，用户在 Phase 5 交付后下达 Phase 6 任务并明确要求提交独立 PR、等待审查、不自动合并）
- 影响范围：新增 `data/credibility.py`、`data/requirements.py`、`data/benchmarks.py`、`capabilities.py`、`discharge/consistency.py`、`discharge/waveform_io.py`、`workflows.py`、`interop.py`、`analysis.py`、`app/unified_workbench.py`、`scripts/run_phase6_validation.py`、数据/模型/基准 manifest、示例配置/波形、文档与测试；修改 `data/rates.py`、`data/metal_targets.py`、`data/ingest.py`、`export.py`、`surface/coupling.py`、`inference/assimilation.py`、`cli.py`、`app/streamlit_app.py`、CI/治理文档/版本（软件版本 0.2.0）。`PlasmaState v0.1` schema 字段不变。

## 背景

Phase 0–5 在合成基准范围内完成了物理模型与同化工具，但存在：混合来源可信度可能被误标（靶/表面组件未纳入）、外部靶参数无法显式选择、电学一致性缺独立检查、状态含本机绝对路径、无标准化配置/运行记录/CSV 波形策略、无统一工作台、无 ArSpec 文件适配规范、物理验证未接入真实数据。用户要求 Phase 6 将软件从合成科研原型推进到可追溯物理数据、可信模型与统一工作流，且不得把合成验证宣传为真实物理验证。

## 决策

1. **六类来源 + 保守混合可信度**：定义 `synthetic/evaluated/literature/theoretical/experimental/calibrated`（以及旧 `external` 的保守 fallback `unclassified_external`）。导出状态时组合全部数据/靶/表面组件；任一合成即保持 `synthetic_benchmark` 或 `mixed_synthetic_external_sources`，绝不误标 `model_output`，`validated_domain` 恒为 null。
2. **数据需求登记与显式资产选择**：建立 27 项机器可读需求登记（available/acquirable/needs_theory/missing）；支持 `load_target_manifest` 与 CLI/配置/UI 显式外部 Ar/金属速率与靶 manifest；受限数据可再分发闸门为 `allow_restricted_local` 且仅本地；公开仓库继续仅含合成资产。
3. **模型能力/适用域声明与闭合审查**：新增 `model_capabilities_v0.1.json` 与 `capabilities.py`，机器声明各模型方程摘要、适用域、数值/物理验证与限制/排除项；新增 `discharge/consistency.py` 核验 Mode B 目标电流/靶通量/SEE/功率、IRM 功率分配/周期闭合/外推标志与符号约定。明确 Mode B 的 Bohm 靶电流仅为诊断，不强制等于输入电流；不引入 PIC-MCC 或复杂 N₂/金属 CR。
4. **标准化配置与 CSV 波形导入**：`DeviceConfig`/`ConditionConfig` v0.1.0 与 `run_condition_config` 生成运行记录（配置/设备 SHA256、数据选择/可信度、模型能力、求解摘要、状态哈希）；`WaveformImportSpec` 显式处理时间单位（s/ms/us/ns）、电压/电流极性、周期、周期端点策略（require/average）、异常值策略（error/clip）、线性插值与重采样，并记录源文件 SHA256/导入元数据。
5. **数值验证与物理验证分离**：能力声明与验证摘要显式区分 numerical validation 与 physical validation；Phase 6 物理验证状态为 **BLOCKED**（`literature_benchmark_registry_v0.1.json` 给出证据化阻塞原因），并拒绝合成数据冒充独立基准；不得将合成/软件检查通过表述为真实物理验证。
6. **统一 Streamlit 科研工作台**：`app/streamlit_app.py` 保留 Phase 1 兼容页面（既有 AppTest 回归保持通过），新增统一工作台（纯 Ar、DCMS、HiPIMS 梯形/CSV、Berg 分支/耦合、时间/物种演化、合成反演/UQ、数据来源与适用域、导出/回读校验与 ArSpec 请求下载）；前端只调用后端接口，不重复实现物理公式；不连接设备/不做自动控制。
7. **ArSpecTwin 独立文件适配**：`arspec_cr_request v0.1.0` 文件规范；映射 Ar 基态/Ar+/总氩；`Ar*` 仅作为 `ar_star_effective_lumped_m3` 且 `ar_star_is_spectroscopic_level=false`、`ar_excited_level_populations_m3=null`；时间/分区逐 `(time_s, zone_id)` 输出、不静默平均；`eedf` 有则嵌入、无则显式标记不可用；不确定度仅传播状态已有直接 1σ；`spectral_forward.included=false`；无 ArSpecTwin 运行期依赖/导入/修改。
8. **工程收口与许可**：软件版本 0.2.0；CI 增加 Python 3.11/3.12/3.13 矩阵、ruff、compileall、wheel build 与 Phase 6 CLI smoke；许可证仅形成建议文档（MIT vs Apache-2.0）与第三方数据边界，**不擅自添加 LICENSE 或决定条款**。

## 后果

- 正面：状态文件准确携带来源可信度、模型能力/物理验证边界/不确定度声明；混合来源不再误标；外部数据与靶参数可显式接入且许可受控；HiPIMS CSV 波形/标准配置/运行记录可复现；统一工作台实际可运行核心任务；ArSpec 文件对接规范与样例就绪；数值/物理验证边界清晰。
- 代价/限制：真实外部物理数据仍未入库，物理验证 BLOCKED；Mode B Bohm 靶电流诊断比值与输入电流不强制自洽属闭合限制；IRM 余辉低 Te 外推、无逐时/逐区 EEDF；默认 N₂/AlN 表面参数仍合成；许可证决定待所有者；`PlasmaState` 新字段仍需升版+ADR+迁移。
- 后续：获得许可的独立文献/装置基准与真实材料/表面/波形数据后另立任务接入并完成物理验证；光谱正演/标定与跨项目运行期协作需另行设计；PIC-MCC、详细 N₂/金属 CR、脉冲分辨表面耦合等不自动纳入。
