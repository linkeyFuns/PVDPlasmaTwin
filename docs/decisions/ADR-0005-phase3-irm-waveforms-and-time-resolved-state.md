# ADR-0005：Phase 3 双区 HiPIMS IRM、周期波形与时间分辨 PlasmaState 决策

- 状态：已接受（2026-12-30，用户在 Phase 2 交付后回复“开始”确认启动 Phase 3）
- 影响范围：新增 `discharge/irm.py`、`discharge/irm_solver.py`、`export.py::hipims_periodic_to_plasma_state`、`visualization/phase3_figs.py`、CLI `hipims-periodic`、`scripts/run_phase3_validation.py`、`results/phase3*`、`docs/irm_model.md`、`docs/validation_phase3.md`；未修改 `legacy/` 与 ArSpecTwin。

## 背景

Phase 1（纯 Ar 0D）与 Phase 2（Ar–Al/Cu DCMS、模式 B、UQ/可辨识性）已完成。路线图 Phase 3 目标：HiPIMS 电离区模型（IRM）、V(t)/I(t) 波形、二次电子加速加热、气体稀薄化、自溅射、周期稳态收敛、时间分辨 `PlasmaState` 导出；G3 → Phase 4：IRM 周期收敛、脉冲能量闭合、已发表工况趋势/量级核对、时间分辨契约（必要时升版 + ADR）。

## 决策

1. **模型结构**：采用双区 0D 还原 IRM（IR + bulk），每区五态 `[n_Ar, n_Ar+, n_M, n_M+, w_e]`（10 维），局域准中性，双离子种类；体积加权守恒的 IR↔bulk 重粒子交换与电子能量交换；bulk 壁损失 + IR 靶损失；bulk 储气层补给与金属中性损失。相比空间/PIC 模型显式降阶，不解析磁控几何/鞘层结构。
2. **周期波形与靶闭合**：`HipimsWaveform` 要求单周期采样、端点周期、`I(t)≥0`；每个采样点使用与 Phase 2 一致的离子主导靶电流闭合 `I=e A_t(1+γ_se(E_i))Γ_t`；支持合成梯形脉冲构造（含电流延迟且在电压脉冲内结束）。
3. **二次电子加热显式通道**：将电学功率拆为 `P_elec=abs(V)I`，`P_plasma_pot=V_plasma I`，`P_sheath_total=I E_i=P_elec+P_plasma_pot`（`E_i=V_plasma-V_target`，靶偏压 `V_target<0`），离子靶功率 `P_ion_target=P_sheath_total/(1+γ)`，SEE 鞘层功率 `P_see_sheath=P_sheath_total γ/(1+γ)`；有效加热 `P_see_heat=η_see P_see_sheath` 到 IR 电子，`P_other_heat=η_other(P_elec-P_see_sheath)` 按 `f_other_ir` 分到 IR/bulk；`P_abs=P_see_heat+P_other_heat ≤ P_elec`。当 `η_see=η_other=η_abs` 且 `V_plasma=0` 时严格退化为 Phase 2 `P_abs=η_abs|V|I`，保证无重复计数与兼容性。
4. **气体稀薄化与自溅射**：采用显式标注的有效闭合——`ν_rarefy=rarefaction_coupling·S_M,IR/n_res` 将 IR Ar 有效排到 bulk（严格 Ar 守恒，非第一性原理加热/膨胀）；自溅射 `Y_eff=(1-f_M)Y_Ar+f_M·r_self Y_Ar`（默认 `r_self=1.2` 为合成有效参数），并诊断自溅射贡献份额。默认 `rarefaction_coupling=10`、`ν_ex=1000 s^-1`、`ν_ee=5000 s^-1`、储气层 `ν_g=1000 s^-1`（合成有效闭合，需真实数据标定）。
5. **周期稳态**：逐周期 BDF 对数状态积分（10 态 + 7 累计全局诊断态），以最大对数状态变化（默认 `1e-4`）、粒子/金属/能量累计闭合与脉冲能量不平衡（默认 `1e-5`）为收敛判据；收敛后以更紧 `rtol=1e-7` 重算一个 201 采样点的完整周期；能量汇总积分使用独立 4001 点稠密网格以解析短脉冲上升/下降沿。
6. **时间分辨 `PlasmaState` 契约：不升版，复用 v0.1**：现有 `PlasmaState v0.1` 已支持多区 `(n_times, n_zones)`、时间网格、`Zone.target_area_m2`、`voltage_V/current_A/absorbed_power_W` 逐时逐区数组与已有规范物种 `Ar, Ar+, Al, Al+, Cu, Cu+`。因此导出使用 `zones=[IR, bulk]`、`eedf=None`（v0.1 每状态最多一个 EEDF，不能表达逐时间×逐区 EEDF，不伪造单一 EEDF）；`absorbed_power_W` 为每区加热功率，两区之和=`P_abs(t)`，波形两区广播。**schema 版本保持 `0.1.0`**；若未来需要逐时间/逐区 EEDF 或新字段，必须升 schema 版本 + ADR + 契约测试与迁移策略。该选择在导出 provenance/applicability 中明确记录。
7. **数据与验证边界**：全部使用合成 Ar/Al 速率、合成 Al 靶闭合与合成梯形脉冲；不引入真实受限数据；文献（Raadu et al. 2011；Gudmundsson 2020 等）仅用于宽泛量级/趋势合理性核对，不标定参数、不宣称真实装置验证。有限域显式登记余辉 Te 低于 W1 合成适用域标记 [1,5] eV 的数值外推（E6）。
8. **范围排除**：不实现空间/2D/3D/PIC/磁控几何、第一性原理气体加热/膨胀、金属弹性/激发/电荷交换/自溅射离子能量沉积、反应溅射/N₂/Berg（Phase 4）、金属 CR/光谱（另立任务）；不调用/修改 ArSpecTwin。Streamlit 工作区保持 Phase 1 纯 Ar 四标签，Phase 3 通过 API/CLI/导出/验证脚本交付（G3 无 UI 要求）。

## 后果

- 正面：可在合成基准上复跑周期收敛、脉冲能量闭合、SEE 加热、稀薄化、自溅射、低/中/高功率趋势与时间分辨双区导出；v0.1 契约无破坏性变更，Phase 1/2 导出与测试保持通过。
- 代价/限制：双区 0D 有效闭合与合成数据，不能用于真实装置定量预测；余辉低 Te 区域为合成外推；高功率下金属离子份额/自溅射份额略非单调；`eedf=None` 限制下游光谱/CR 使用；文献核对仅定性/量级。
- 后续：Phase 4（反应溅射 Berg/Ar–N₂）需用户明确确认后启动；金属 CR/光谱另立任务；跨项目文件契约协作另立任务。
