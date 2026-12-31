# ADR-0009：Phase 7 真实物理数据接入、独立模块级基准与 HiPIMS 诊断

- 状态：已接受（2026-12-30，用户在 Phase 6 PR #1 后下达 Phase 7 任务；以 PR #1 最新提交为基线另建分支/PR，不自动合并）
- 影响范围：新增 `data/external.py`、`scripts/ingest_local_physical_data.py`、`scripts/run_phase7_validation.py`、`data/manifests/local_physical_sources_v0.1.json`、`data/manifests/ar_al_cu_literature_targets_v0.1.json`、`examples/configs/local_only/`、`results/phase7*`、Phase 7 文档与测试；修改 `data/credibility.py`、`data/requirements.py`、`data/requirements` manifest、`data/metal_targets.py`、`discharge/waveform_io.py`、`discharge/irm.py`、`export.py`、`workflows.py`、`app/unified_workbench.py`、`cli.py`、`data/__init__.py`；`PlasmaState v0.1` schema 不变；软件版本保持 0.2.0（避免破坏既有回归断言，发布版本待定）。

## 背景

Phase 6 建立了来源分类、需求登记与统一工作流，但真实数据未接入、物理验证阻塞。Phase 7 目标：完成至少一个真实外部物理数据的核心放电案例、独立数据/模型基准比较、HiPIMS 低 Te 有效域与闭合诊断、ArSpec 接口闭环，同时不进行无关功能扩展、不引入未验证复杂模型、不伪造数据/来源。

## 决策

1. **本地受限真实数据接入分层**：从用户本机已有/公开渠道获取真实数据集（NIFS/IEEJ Ar、LXCat Puech Ar、NIFS ALADDIN Ar I/II 与 Al/Cu I 电离）置于 gitignored `data_local/sources/`；公开仓库只提交来源/许可/引用/哈希元数据、自研解析/摄取脚本与基准汇总，不提交 raw 或完整派生截面表。Puech 禁止再分发/商业使用；NIFS 数据需引用且再分发需复核。
2. **核心求解器实际调用**：`scripts/ingest_local_physical_data.py` 将本地 raw 解析成标准 `RateDataset`（`origin=external`、`source_class=evaluated/literature`、`redistributable=false`，显式 `[0.03,5] eV` Maxwell 有效域）；CLI `--manifest/--ar-manifest/--metal-manifest --allow-restricted-local`、配置 `data.*`、统一工作台本地 manifest 输入均实际可加载并运行（已验证 CLI/配置/UI）。集总激发 = 逐级截面求和，有效能量损失取 Te=3 eV 速率加权阈值（IEEJ 12.642 eV、Puech 12.938 eV），近似显式记录。
3. **文献靶闭合（公开 CC BY 4.0）**：新增 `ar_al_cu_literature_targets_v0.1`，采用 Gudmundsson 2020 开放综述 Table 1（Anders 2010 TRIM 拟合）Ar⁺/自离子溅射 `Y=aE^b` 参数与 §7.5 通用清洁/污染金属 SEE 参考（0.07/0.16@400 eV）。`MetalTarget` 增加可选 `sputter_model="power_law_fit"` 与 `self_sputter_fit_a/b`，保持原 `threshold_power` 行为兼容；保留 `source_class=literature`、CC BY 4.0 引用，并将通用 SEE 标注为非材料专属。
4. **Task 0 收口修复**：`validate_origin_source_class` 强制 origin/source_class 一致；`assemble_model_credibility` 统一覆盖数据/靶/表面/**波形**/**有效闭合组件**并供导出/工作流/UI 共用；CLI 输出增加 `data_credibility`；新增非零 Vp/±V/不一致拒绝/组件覆盖测试。
5. **独立基准而非合成自真值**：实现独立解析 EEDF 数值积分、独立纯 Ar 直接求解器、独立自写 Berg Radau 积分器；与生产实现对比；与三套真实 Ar 电离数据集、本地 ArSpecTwin 预计算速率（可选本地软件交叉参考）和开放文献范围对比；明确数值/文献数字化/工况缺失/假设差异。结果证明真实数据显著改变预测（Cu 金属离子份额合成 0.219 -> 真实数据混合 0.358；HiPIMS ne 合成 1.58e19 -> 真实 8.57e18），且原合成靶闭合相对文献有 9–45% 偏差。
6. **HiPIMS 低 Te 可信度与诊断**：真实截面数据覆盖低能端并显式声明 Te=[0.03,5] eV，使 HiPIMS 有效域采样占比由合成 0.195 提升到 1.000（原 80.3% 低于 1 eV 问题）；仍明确 Maxwell EEDF 为假设。新增多功率/气压/脉宽扫描、±15% 关键闭合参数敏感性、初始态敏感性与周期残差；新增 IRM 诊断靶 Bohm 电流与比值（仅诊断，不改变靶通量由输入电流施加的闭合；DCMS 与 IRM 多工况分布见结果表）。
7. **验证层级**：分离数值验证、独立模块级物理数据/模型基准、器件级物理验证；仅前两者 PASS，器件级明确 BLOCKED。Gate：`PASS_FOR_NUMERICAL_AND_INDEPENDENT_MODULE_BENCHMARK_SCOPE_DEVICE_VALIDATION_BLOCKED`。公开 CI 无本地受限数据时 Phase 7 脚本运行接口模式和回归测试，不伪造真实数据基准。
8. **ArSpecTwin 独立文件接口闭环**：用真实纯 Ar、Ar–Al DCMS、Ar–Al HiPIMS 状态生成并校验 `arspec_cr_request v0.1` 样例，核对 Ar/Ar⁺/总 Ar/ne/Te/EEDF/时间/分区语义；不修改 ArSpecTwin、不增加运行期依赖。

## 后果

- 正面：至少 5 个本地真实数据集可由核心求解器/CLI/配置/UI 实际调用；完成截面/速率、纯 Ar、Ar–Al/Cu DCMS、HiPIMS、溅射/表面五个方向的独立数据/模型/程序基准；数据接入率与剩余缺口可量化；HiPIMS 低 Te 有效域问题有数据级解决路径；Bohm 诊断有工况分布。
- 代价/限制：真实数据为本地受限许可、公开 CI 无法复现完整基准；有效输运/闭合仍为合成组件，故真实数据状态为 `mixed_synthetic_external_sources` 而非“物理验证通过”；集总激发单能量损失、金属激发缺失、SEE 非材料专属、器件级验证仍阻塞；软件版本暂保持 0.2.0。
- 后续：许可表面/装置数据获取与器件级验证、Maxwell 网格提升与重冻结、多组激发、跨项目光谱正演/标定另立任务。
