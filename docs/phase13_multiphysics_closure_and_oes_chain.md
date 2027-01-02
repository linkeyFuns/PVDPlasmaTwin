# Phase 13：Ar–Al/Cu 磁控溅射多物理放电闭合与光谱计算链路建设

更新：2027-01-02。分支：`feat/phase13-multiphysics-closure-and-oes-chain`，基线 PR #7（b23f507）。范围：WP0 审查整改、WP1 独立单区 IRM 与电路预测、WP2 Ar 稀化/金属输运消融、WP3 碰撞/能量动力学（完成项与显式阻塞）、WP4 162 组参数扫描、WP5 PlasmaState→ArSpec 请求与消费端边界。不合并仓库、不修改 ArSpecTwin、不伪造速率或收敛、器件级验证保持 BLOCKED。

## 1. WP0 审查整改（全部完成）

1. **PlasmaState Cu 字段语义**：`hipims_periodic_to_plasma_state` 对 resolved 态恢复规范定义 `Cu = 基态 2S1/2`；总中性 Cu 与 `2D5/2/2D3/2/2P` 时间/分区分辨布居保留在 `provenance["resolved_metal_levels"]["time_series"]`（含 `Cu_total_neutral_m3`、`Cu_ground_2S_m3`）。
2. **文献同时间评分**：`literature_validation.score_same_time` 校验样本实际 `time_s` 与协议 `comparison_time_us`（显式容差）一致；错误时间样本（如 39 µs 代替 40 µs）返回 `NOT_MATCHED` 且 `time_match=False`，不再只看观测量窗口。
3. **数值证据路径**：Phase 12/13 证据 JSON/表格路径全部相对化；探测输出使用 `<ARSPECTWIN_ROOT>` 占位；无 Windows 绝对路径（Phase 13 扫描自动检查）。
4. **电流/功率导出口径**：`PlasmaState.current_A` = 实际有效靶电流（`effective_current_A`），`voltage_V` = 实际施加靶电压；输入波形电流、有效电流、Bohm 供给电流、电功率、吸收功率时间序列保存在 `provenance["electrical_export_semantics"]`；电路模式另区分电源供电功率与串联电阻损耗。
5. **碰撞网络覆盖审计**：`collision_network_audit.py` 增加三级状态 `data_acquired/code_wired/equation_used/usage_level` 与 `channel_usage_matrix`；legacy 10 态模型中金属 `stepwise_ionization` 标为 `available_not_used_in_legacy_10_state_irm`，resolved Cu 模式才标为实际使用；Ar* 猝灭/Penning 等缺口显式阻塞、不伪造速率。
6. **CI 阶段验证**：`.github/workflows/ci.yml` 在 Python 3.13 job 增加 Phase 11 `--interface-only`、Phase 12 `--interface-only`、Phase 13 `--interface-only`；Phase 12 脚本新增接口模式，Phase 13 脚本提供 `--interface-only`（无需本地受限数据）。

回归：`tests/test_phase12_resolved_physics.py` 增加时间错配、三级审计、电路恒等式、单区 IRM、低温柔性扩展等测试；全量 pytest 通过（见验证文档）。

## 2. WP1 独立单区 IRM 与外部电路预测

### 2.1 独立单区 IRM

新增 `discharge/single_zone_irm.py::SingleZoneIrmModel`：真正 5 态单区 `[Ar, Ar+, M, M+, w]`，直接储气补充 `nu_gas(n_res-n_g)`、直接金属中性损失、直接靶面/扩散边界（默认靶面积边界，可显式给 IR 壁面积）Bohm 损失与稀疏化，不采用双区快速混合近似。与双区 lumped 同一几何/波形/时刻对照：

| 工况 @ 时刻 | 单区 Te/ne/mf/depletion | 双区 Te/ne/mf/depletion |
|---|---|---|
| Al Raadu @50 µs | 8.33 eV / 3.16e19 / 0.275 / 0.930 | 5.24 eV / 7.81e18 / 0.342 / 0.405 |
| Cu Case I @40 µs | 2.19 eV / 2.85e19 / 0.998 / 0.999 | 1.82 eV / 9.30e18 / 0.989 / 0.996 |

单区对照显式分离几何/壁面/扩散边界映射与双区输运误差；单区边界面积假设为靶面积（显式模型映射，不是文献几何唯一值）。

### 2.2 外电路耦合与预测电流

`IrmParameters`/`DeviceConfig`/CLI 新增：
- `control_mode="auto"|"current"|"voltage"`；
- `circuit_model="ideal_waveform"|"series_resistance"`；
- `series_resistance_ohm`（>0 when series_resistance）。

电压控制预测模式：活性波形样本由 `I_eff=I_Bohm_supply` 自洽求解，串联电阻满足 `V_target=V_supply+I_eff R_s`（靶压幅值被电阻降；`I_eff=0` 当 `V_target>=0`）；电学项输出 `supply_voltage_V`、`electrical_power_from_supply_W`、`electrical_power_W`（靶面）、`series_resistor_loss_W`；周期 summary 增加 `electrical_energy_from_supply_per_pulse_J`、`series_resistor_energy_per_pulse_J`。

稳定非强制电流算例（Cu Case I 波形，resolved Cu + 低温柔性截面扩展，R_s=20 Ω，`current_closure="predicted"`）：
- 23 周期收敛（outputs 61/final_rtol=1e-6），峰值参考输入电流 20.59 A，峰值预测有效电流 **9.29 A**（非强制输入）。
- 脉冲能量预算：电源 `0.14425 J` = 靶面电功率 `0.10722 J` + 串联电阻 `0.03702 J`，相对闭合误差 `6.3e-9`；ODE closure `4.7e-6`、energy imbalance `7.8e-7`。
- peak Te 3.44 eV、min Te 0.0295 eV、peak ne 1.75e19 m⁻³；主相位可信 true、全周期可信 false（电路合规极限样本 1 个导致部分活性样本预测电流为 0，flag `predicted_current_zero_at_some_active_sample`；显式低温截面扩展模型范围，published-fit scope 仍 false；KCL 残差 2.6e-13、电压残差 0 V），状态 `valid_model_scope_with_low_te_cross_section_extension`。
- 真实 Case I resolved-Cu（无串阻不缩放真实波形、低温柔性扩展）全周期尝试在第 3 周期出现非有限状态（`real_case1_resolved_attempt.json` 记录 failure period/event；未调 floor 或加热系数强制收敛）。阻塞归因为供流受限/后辉边缘的物种状态刚性与真实电流维持不足，需进一步数值/物理闭合，不伪造收敛。

## 3. WP2 Ar 气体稀化与金属输运定量归因

在 Cu Case I 同几何/同波形单脉冲 resolved-Cu 下做独立消融（`rarefaction_transport_ablation.csv`）：

| rarefaction_coupling | Ar depletion @40 µs | Te (eV) | ne (m⁻³) |
|---:|---:|---:|---:|
| 0.0 | 0.003 | 2.20 | 4.20e19 |
| 0.1 | 0.111 | 2.19 | 4.25e19 |
| 0.25 | 0.252 | 2.19 | 4.32e19 |
| 0.5 | 0.442 | 2.18 | 4.43e19 |
| 1.0 | 0.692 | 2.16 | 4.62e19 |
| 2.0 | 0.908 | 2.14 | 4.92e19 |
| 5.0 | 0.996 | 2.08 | 5.45e19 |
| 10.0 | 0.999 | 2.03 | 5.88e19 |

另做 `gas_exchange_frequency_per_s=[100,1000,5000,20000]` 消融：bulk refill 无法抵消高稀化率，`rarefaction_coupling=10` 时耗尽仍近 1。结论：当前有效稀疏化闭合 `nu_rarefy=coupling*S_M/n_res` 是 Cu Ar 耗尽 99.9% 的支配原因；几何/输运/refill 为次级项。`rc=0.25` 数值上对应 ~25% 耗尽，但缺少独立气体标定数据，不将其登记为已标定物理常数；后续需独立气压/密度诊断或显式稀疏化物理模型（气体加热/膨胀/溅射风动量）标定。该工作包完成定量归因与敏感性边界，不声称已消除与文献 25% 的差距。

## 4. WP3 碰撞与能量动力学状态

已实现/已审计：
- 三级使用状态审计（数据已获取/代码已接入/实际方程使用）覆盖 Ar 弹性/激发/电离、Cu 分辨能级激发/混合/退激发/辐射/逐级电离/电离/电荷转移、理论弹性等；legacy 10 态 stepwise 不再误标。
- Cu 低温柔性截面扩展（网格/Ar IEEJ 截面积分、ALADDIN 电离、Eq.(3)/(4) 激发、阈值缩放 Cu* 电离、阶跃混合、详细平衡退激发）与 Fig.1 能损残差审计（−12%~−33%，不拟合）保持。
- 单区/双区/分辨能级/电路对照给出模型范围证据。

显式未完成/阻塞（不伪造速率）：
- 动态 Ar* 有效亚稳态池及在线 Penning 反耦合（IRM 当前无 Ar* 状态；Penning 仅在离线五态动力学可用）。
- Cu 高激发态（3d9 4s 4p 4P/4D/4F、5s、5p/4d）速率表与本地不可得的 Shorifuddoza evaluated 弹性数据。
- Al 最小分辨能级网络与弹性/电荷交换/亚稳态通道。
- 独立高能电子群的粒子/能量方程。

## 5. WP4 参数扫描

`parameter_scan_phase_map.csv` 与 `parameter_scan_sensitivity_ranking.csv`：
- 162 组 Al/Cu 单脉冲算例：目标 Al/Cu × 气压 0.3/0.5/1.0 Pa × 电压 -450/-600/-750 V × 脉宽 20/40/80 µs × 周期 0.5/1/2 ms（覆盖频率 2000/1000/500 Hz 与 duty 变化），采样时刻为半周期后辉段；主电流平台（输入≥25%峰值）与严格活性期任一采样最低供给/输入比用于维持判定（补充点火后采样时刻）。
- 结果：162 全部运行（120 完成、42 数值求解失败）；120 个完成样本按主电流平台与严格活性期均判定为非维持（0 组全程维持），42 个数值失败独立归类为 `numerical_failure_unknown`；原因是 20 A 参考波形在点火建立阶段供给电流远低于输入。输出相图与相对归一化敏感性排序；该结论为单脉冲 lumped 模型范围，不声称多周期后辉记忆。
- 敏感性（相对范围综合分）：duty/voltage/pulse width/period 等次序；扫描使用 lumped 10 态单脉冲模型，未包含多周期后辉记忆；明确为有限模型范围扫描。

## 6. WP5 光谱链路与消费端边界

- 三案例 PlasmaState：纯 Ar 基准（IEEJ）、Ar–Al DCMS（IEEJ+ALADDIN+文献靶）、Ar–Cu HiPIMS 电路预测（resolved Cu + 低温柔性扩展，61 时间点）；Ar–Cu 受限波形派生态/请求仍只写 gitignored `data_local/phase13/`。
- 全部通过 `validate_arspec_cr_request`，保留 `spectral_forward.included=false`、EEDF 可用性语义、适用域/不确定性；WP0 语义检查通过（`Cu` 基态 2S，`current_A` 有效电流）。
- ArSpecTwin 消费端探测：其源码无 `arspec_cr_request`/pvdplasmatwin reader，公共 CR 接口无固定各价态布居约束（仅总密度约束）；状态 `BLOCKED_CONSUMER_SYNC_REQUIRED_NO_CR_REQUEST_READER_AND_NO_FIXED_CHARGE_STATE_CONSTRAINT`。本轮未修改 ArSpecTwin 仓库（其工作树含独立研发未提交变更），未强制用封闭 CR 重求价态；端到端光谱计算结果仍 BLOCKED，需要在 ArSpecTwin 同步开发版本化 reader + 固定电荷态约束。

## 7. 验收清单对照（0/9 → 实际）

| 项目 | 状态 |
|---|---|
| 修复所有 P0/P1 审查问题 | 完成（WP0 6 项） |
| 忠实于文献的独立 IRM 基准 | 完成（真正 5 态单区 IRM；Al/Cu 对照） |
| 稳定电路耦合预测电流算例 | 完成（电压控制 + 20 Ω 串阻；预测峰值 9.29 A vs 参考 20.59 A；完整电路能量预算） |
| 真实 Case I 分辨 Cu 能级全周期 | 未收敛/阻塞（第 3 周期非有限；保留证据，未调门禁） |
| Ar* 动态 + Penning 在线 | 未实现/阻塞（显式 gap） |
| Ar 稀化定量原因 | 完成消融归因与敏感性；未标定物理系数、未声称消除差距 |
| ≥100 组多参数扫描 | 完成 162 组、相图/非维持区域/敏感性 |
| 工况—等离子体—光谱结果 | PVD 状态与请求完成；ArSpecTwin 消费端阻塞，端到端光谱 BLOCKED |
| CI/守恒/数值收敛 | 完成：CI 纳入 Phase11–13 接口检查；pytest/ruff/compile/wheel/CLI 与接口模式检查（详见验证文档；未修改 UI 页面） |

器件级/实验验证保持 BLOCKED；所有模型范围证据不构成器件验证。
