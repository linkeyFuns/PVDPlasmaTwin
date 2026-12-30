# ADR-0006：Phase 4 Berg 表面模块迁移、双向耦合与 N₂ 降阶化学边界

- 状态：已接受（2026-12-30，用户在 Phase 3 交付后回复“开始”确认启动 Phase 4）
- 影响范围：新增 `src/pvdplasmatwin/surface/`（`parameters.py`、`berg.py`、`protocols.py`、`solver.py`、`inference.py`、`coupling.py` 替代原占位）、`visualization/phase4_figs.py`、CLI `berg-branch`/`berg-coupled`、`scripts/run_phase4_validation.py`、`results/phase4*`、`docs/berg_surface.md`、`docs/validation_phase4.md`；`inference/least_squares.py` 增加可选 `relative_rank_tolerance`（默认行为不变）；`PlasmaState v0.1` schema 不变。

## 背景

Phase 1–3 已完成纯 Ar、Ar–Al/Cu DCMS/模式 B、双区 HiPIMS IRM。Phase 4 目标：把 legacy PVDStateLab 的 Berg 反应溅射模块迁入 `surface/`，用 `PlasmaState` 提供离子通量/能量/气体稀薄化并接收表面反馈；保留旧守恒/折叠/反演回归；Ar–N₂ 降阶化学来源与边界清晰；G4 → Phase 5。

## 决策

1. **迁移而非重写**：将 legacy Berg 三态 ODE、解析 Jacobian、位点平衡、派生通量、六态累计反应气体守恒预算、稳态分支/折叠/根/解析稳定性、动态协议、双向扫描/跃迁检测与反演迁移至 `surface/`，方程与单位换算保持一致（`f_rare=1` 时逐位复现 legacy）。新主线与测试**不 import legacy**；legacy 回归以归档代码/结果生成的金标准 `results/phase4/tables/legacy_regression_reference.json` 对比（测试/验证直接读取该文件）。
2. **默认 Ar–N₂–Al (AlN, z=1)**：反应气体 N₂ 采用标准摩尔质量 `0.0280134 kg/mol`（物理常数），AlN 取 `z=1`，每个化合物位点对应 `z/2=0.5` 个 N₂ 分子（1 个 N 原子）。N₂/AlN 粘附系数、金属/化合物产额与位点密度默认均为**显式合成有效参数**（`case_info.status=synthetic`）；legacy O₂ z=2 的 synthetic_lab / literature_berg2005 仅作迁移回归，不用于 N₂ 预测。
3. **N₂ 降阶化学边界**：只解析分子分压 `p` 与靶/收集面覆盖率 `θ_t, θ_s`；不解析 N/N₂⁺/N⁺ 等离子体物种、N₂ 振动/电子激发态、空间/亚表面/离子注入/敲除/扩散、靶再沉积与化合物层厚度。N 原子衡算通过 `z/2` 位点化学计量与派生释放当量显式闭合；未解析项在有限域登记（E3/E4/E6）。
4. **PlasmaState → 表面边界**：`extract_plasma_boundary_inputs` 从 state 的电流/电压与 provenance 靶闭合重建靶离子通量 `Φ_i(t)=|I|/[e A_t(1+γ_se(E_i))]`（或 provenance 标量 / 显式覆盖），由对地参考的 `V_p-V_target` 得到离子能量；对 `IR/bulk` 双区状态取 `f_rare=clip(n_Ar(IR)/n_Ar(bulk),0,1]` 作为有效气体稀薄化因子（单区为 1）；以 `flux_weighted_mean`（时间平均通量；通量加权能量/稀薄化）聚合为稳态 Berg 有效边界。缺少所需信息且未显式覆盖时报错，不静默回退。
5. **表面 → 放电反馈**：定义 `metal_yield_factor=(1-θ_t)+(Y_c/Y_m)θ_t`（等于 `relative_deposition_flux`，缩放靶金属产额）与 `see_yield_factor=(1-θ_t)+r_see θ_t`（缩放靶 SEE 闭合；`r_see=0.7` 为合成有效参数）；`effective_berg_parameters` 以 `J_i=e Φ_eff, γ_see=0` 匹配边界离子通量，并按 `Y_M(E_eff)/Y_M(E_ref)`（参考 300 eV 合成闭合）有效缩放产额；`surface_rarefaction_factor` 乘在 Hertz–Knudsen 表面通量上。`solve_coupled_plasma_surface` 以 Phase 2 Ar–Al/Cu Mode B 稳态模型与 Berg 稳态迭代至反馈/等离子体变化收敛，并记录完整迭代历史/provenance/守恒。
6. **PlasmaState v0.1 不升版**：v0.1 无 N/N₂ 物种字段；耦合反应气体分压、覆盖率、反馈与边界存于 `CoupledPlasmaSurfaceResult` 以及导出 `PlasmaState` 的 `provenance["plasma_surface_coupling"]` 与 `applicability.surface_coupling`。这是显式边界决策，不伪造物种字段；如未来需将 N₂/表面状态纳入 PlasmaState，必须升 `SCHEMA_VERSION`、更新契约/测试/ADR 并给出迁移。
7. **反演回归**：`surface/inference.py` 复用 Phase 2 `inference` NLS/轮廓似然工具，保持 legacy 合成观测噪声与 RNG 调用次序；OES-only 压力受控基准用 `inference.least_squares_identifiability` 新增的可选 `relative_rank_tolerance=1e-6` 报告实用秩 1/不可辨识，其余默认调用行为不变。
8. **范围排除**：不做真实 Al–N₂ 数据/装置验证；不做脉冲分辨表面覆盖耦合（Phase 3 状态仅以有效边界参与稳态耦合）；不做 N₂ 详细等离子体化学/CR/光谱、金属 CR/光谱、ArSpecTwin 耦合或 Phase 5 数据同化。Streamlit 工作区仍为 Phase 1；Phase 4 通过 API/CLI/验证脚本交付。

## 后果

- 正面：Berg 表面模块、稳态/hysteresis/反演回归与双向耦合在合成基准上可复跑；legacy 数值回归一致（折叠/动态/扫描/反演差异 ≤1e-6 量级或 0）；接口契约无破坏性变更。
- 代价/限制：N₂/AlN 参数与耦合闭合为合成有效模型；无真实数据/装置验证；仅稳态耦合与有效边界聚合；`PlasmaState` 不携带 N₂/表面字段；G4 证据仅限合成范围。
- 后续：Phase 5（模式 C 数据同化与 AI）需用户明确确认；真实数据、脉冲分辨表面耦合、详细 N₂ 化学与金属 CR/光谱均需独立任务。
