# ADR-0004：Phase 2 Ar–Al/Cu 0D DCMS、模式 B 与合成数据边界

- 状态：已接受（2026-12-30，用户在目标“实现 Phase 2”中授权启动 Phase 2）
- 影响范围：`discharge/` 新增 Ar–metal 模型/求解器；`data/` 新增合成金属速率与靶参数；`inference/` 从占位变为有界 NLS/UQ/可辨识性；`export.py` 新增金属导出；`cli.py` 新增金属命令；`visualization/phase2_figs.py`；文档、验证脚本、结果与 CI。`PlasmaState v0.1` schema 字段不变。

## 背景

Phase 1 已完成纯 Ar 0D 全局模型与 G1（合成/解析基准范围）。路线图 Phase 2 目标：Ar–Al/Cu DCMS 金属溅射/电离、二次电子、电学 V/I 输入、有效功率耦合、UQ 与电学单源不可辨识反例、有限域表；金属 CR/光谱另立任务。

## 决策

1. **模型范围**：新增独立 `ArMetalGlobalModel`，状态 `[n_Ar, n_Ar+, n_M, n_M+, w_e]`，准中性 `n_e = n_Ar+ + n_M+`，双离子 Bohm 壁面损失；不修改 Phase 1 `ArGlobalModel`，不与其 Ar* 池组合。
2. **靶闭合**：模式 B 由 DC 平均 `V, I, η_abs` 计算 `E_i=V_p-V_target`（对地参考，`V_target<0`）、`γ_se(E_i)`、`Γ_t=I/[e A_t(1+γ)]`、`P_abs=η_abs|V|I`；靶按总离子通量施加损失并按体区离子份额分配，溅射源 `R_t Y_M(E_i)`；`P_abs` 不重复叠加二次电子加热。模式 A 接受直接吸收功率/靶通量/轰击能量。
3. **数据与合成标记**：新增内置 `ar_metal_synthetic_rate_benchmark_v0.1`（Al/Cu 电离，sha256 锁定 LF JSON）与 `ar_metal_synthetic_targets_v0.1.json`（Al/Cu 产额/SEE 闭合），全部 `origin="synthetic"`、可再分发、显式“非真实材料数据”。不改用真实受限数据；真实数据由本地摄取/自定义 `MetalTarget` 提供。
4. **热化/能量闭合**：包含金属电离能量损失；Phase 2 不含金属弹性/激发损失、电荷交换、靶电子电流分解与波形。
5. **可辨识性与 UQ**：`inference/` 提供通用有界 NLS、SVD 秩/条件数、相同伪协方差相关、轮廓似然、局部弹性与一阶传播；以合成单工况反例证明电学单源下 `η_abs` 与有效壁面损失面积结构不可辨识，并以 Te 观测展示秩恢复但弱约束。所有示例 sigma 显式标记为合成示例，不作实验误差表述。
6. **导出契约**：复用 `PlasmaState v0.1` 已注册的 `Al, Al+, Cu, Cu+` 与 `Zone.target_area_m2`，不递增 schema 版本；新增金属导出函数在 mode B 下校验 `P_abs` 与靶电流恒等式，provenance 明确 `metal_spectra_or_cr_included=false`。
7. **UI 边界**：Phase 2 通过核心 API/CLI/PlasmaState/验证脚本交付；Streamlit 工作区保持 Phase 1 四标签，不阻塞 G2。金属界面与 Phase 3 波形 UI 留待后续任务。

## 后果

- 正面：Phase 2 物理/电学/UQ/可辨识性纵切可在合成基准上复跑；接口与 provenance 延续 Phase 1 规范；无外部项目依赖。
- 代价/限制：内置 Al/Cu 参数为合成，不能用于真实材料预测；靶电流与输运为 0D 有效闭合；电学+Te 仅弱约束（条件数 ~35，相关 ~0.998）；真实数据/装置验证仍需独立任务。
- 后续：Phase 3（HiPIMS IRM、波形、二次电子加热等）需用户确认后启动；金属 CR/光谱另立任务；与 ArSpecTwin 的协作仍仅通过版本化文件，另立任务设计。
