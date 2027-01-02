# Phase 15：综合放电物理、固定电荷态光谱闭环与自适应有效工况域

更新：2027-01-02。分支：`feat/phase15-integrated-physics-fixed-state`。范围：WP1 真实工况连续延拓/守恒/稳定性，WP2 版本化固定电荷态光谱闭环，WP3 主 IRM 可选中性气体/动态 Ar*+Penning/双群电子耦合，WP4 锚点+延拓+热启动+checkpoint 有效工况域，WP5 CLI/Workbench/能力清单/证据同步。不修改 ArSpecTwin 仓库、不引入 ArSpecTwin 依赖；不伪造速率/收敛、不降低门禁；器件级验证保持 BLOCKED。

## 1. WP3 主 IRM 一体化可选扩展态

基态仍为 10 态（`Ar/Ar+/M/M+/e` 两区，resolved Cu 为 14 态）。以下扩展状态按开关顺序追加在基态之后，默认全部关闭，`state_size`、`state_names` 与 Phase 3–14 回归路径不变：

| 开关 | 追加状态（每区 1 个，IR/bulk） | SI 单位 |
|---|---|---|
| `couple_neutral_gas_dynamic` | `ir/bulk_gas_internal_energy_density_J_m3` | J m⁻³ |
| `couple_ar_star_penning` | `ir/bulk_ar_star_density_m3` | m⁻³ |
| `couple_two_group_electrons` | `ir/bulk_hot_electron_energy_density_J_m3` | J m⁻³ |

扩展态不写入 `PlasmaState v0.1`（schema 不变）；`hipims_periodic_to_plasma_state` 在 applicability/provenance 的 `phase15_integrated_coupling` 中显式记录开关、`state_size`、`state_names` 与 `extension_fields_exported_in_plasma_state=false`。

### 1.1 动态中性气体耦合

令区体积 $V_z$、中性气体密度 $n_{g,z}$（基态 0/5 分量）、气体内能密度 $E_{g,z}$（扩展态），理想气体关系：

$$T_{g,z}=\frac{2E_{g,z}}{3 n_{g,z} k_B},\qquad P_{g,z}=n_{g,z}k_B T_{g,z}.$$

- 压力驱动交换：$q_{\mathrm{ex}}=C_{\mathrm{flow}}\,(P_{g,IR}-P_{g,bulk})/(k_B T_{\mathrm{res}})$（粒子数/s）；IR 密度变化 $-q_{\mathrm{ex}}/V_{IR}$，bulk $+q_{\mathrm{ex}}/V_b$，粒子总数严格抵消。
- 储气补充：$\dot n_{\mathrm{refill},z}=f_{\mathrm{refill}}(n_{\mathrm{res}}-n_{g,z})$，$Q_{\mathrm{refill},z}=V_z\dot n_{\mathrm{refill},z}$，其中 $n_{\mathrm{res}}=P_{\mathrm{res}}/(k_B T_{\mathrm{res}})$。
- 能量账本：$dE_{g,z}/dt$ 由弹性电子-中性加热、溅射风热化、补充/交换携带内能、稀化输运、反应转换（电离/复合/靶回补/电荷交换/Ar* 转移）携带内能及壁能量交换组成。给体温度/内能选择严格按流向：
  - 交换 $q_{\mathrm{ex}}\ge0$ 取上游 IR 内能 $u_{g,IR}$，否则取 bulk $u_{g,bulk}$；
  - 补充 $Q_{\mathrm{refill},z}\ge0$ 取储气内能 $u_{\mathrm{res}}=\tfrac32 k_B T_{\mathrm{res}}$，反向取本区 $u_{g,z}$；
  - 稀化 IR→bulk 携带 IR 给体内能 $u_{g,IR}$。
- 壁损失 $-f_{\mathrm{wall}}(E_{g,z}-\tfrac32 n_{g,z} k_B T_{\mathrm{res}})$；溅射风源 $=\eta_{\mathrm{wind}}\cdot\tfrac12(y_{\mathrm{eff}}\Gamma_{i,t})m_M v_{\mathrm{wind}}^2 A_t/V_{IR}$。
- 显式诊断 `gas_energy_balance_residual_ir/bulk_W_m3` 应为零（实现恒等式），并检查反向输运给体温度与总能量守恒。

### 1.2 动态 Ar* 池 + 在线 Penning / 逐级电离

有效 Ar* 池 $n_{*,z}$ 与基态 Ar 密度耦合；源项复用当前 Ar 速率数据集激发频率 $k_{\mathrm{exc}}(T_e)$（其电子能量损失已由基态电子能量方程计入，不重复加入）：

$$\frac{dn_{*,z}}{dt}=k_{\mathrm{exc}} n_{e,z} n_{g,z} - (\nu_q+\nu_{\mathrm{wall}})n_{*,z}-k_{\mathrm{step}}n_{e,z}n_{*,z}-k_{\mathrm{Pen}}n_{*,z}n_{M,z}.$$

对基态各分量：

- 基态 Ar：$-S_*+\nu_q n_*+\nu_{\mathrm{wall}}n_*+P_{\mathrm{Pen}}$（Penning 将 Ar* 还原为 Ar 基态）；
- Ar⁺：$+k_{\mathrm{step}}n_e n_*$；
- 金属中性 M：$-P_{\mathrm{Pen}}$；金属离子 M⁺：$+P_{\mathrm{Pen}}$；
- 全局电子源：$V_z(k_{\mathrm{step}}n_e n_*+P_{\mathrm{Pen}})$ 计入粒子账本；
- 可选能量损失 $e\,k_{\mathrm{step}}n_e n_* E_{\mathrm{extra}}$ 记入电子/inelastic 损失与全局能量账本（`ar_star_stepwise_extra_energy_eV` 默认 0，即当前仅显式记录可选附加能损，不伪造能量闭合）。

默认参数：`ar_star_quenching_frequency_per_s=1e5`、`ar_star_wall_loss_frequency_per_s=2e4`、`ar_star_stepwise_rate_m3_s=0`、`ar_star_penning_rate_m3_s=4.2e-15`（Gudmundsson 2022 Table 1 量级，文献有效值）、`ar_star_excitation_energy_eV=11.55`。除 Penning 速率外均为显式未标定模型假设；evaluated Ar* 猝灭/逐级/Penning 数据缺口保持 BLOCKED。

### 1.3 可选双群电子（不重复计数）

区总电子密度 $n_e$ 与总电子能量密度 $W_e$ 保持基态值；定义 $n_h=f_h n_e$、$n_c=(1-f_h)n_e$、$W_h$ 为扩展态、$W_c=W_e-W_h$，温度 $T_{e,g}=2W_g/(3n_g e)$（eV）。热群方程：

$$\frac{dW_h}{dt}=f_{\mathrm{in}}P_{\mathrm{in}} - s_h P_{\mathrm{loss}} - Q_{hc},$$

其中热损失份额 $s_h=n_h(k_{\mathrm{ion},h}+k_{\mathrm{exc},h})/[n_h(k_{\mathrm{ion},h}+k_{\mathrm{exc},h})+n_c(k_{\mathrm{ion},c}+k_{\mathrm{exc},c})]$（无反应速率时回退 $f_h$），群间交换

$$Q_{hc}=\nu_{hc}\frac{n_hn_c}{n_e}\cdot\frac32 e\,(T_{e,h}-T_{e,c})\quad [\mathrm{W\,m^{-3}}].$$

基态总电子能量输入/损失 f 向量保持不变（验证相对差 ≤1e-12），double-count 检查 `P_inelastic`、loss 与总功率恒等式不变。当前双群仅作能量账本分配与温度诊断，冷/热电离/激发速率只用于损失份额，不向基态粒子方程额外注入电离源，避免与基态 Ar 电离重复计数；为显式模型范围近似。

### 1.4 参数与来源状态

| 参数组 | 默认/示例 | 状态 |
|---|---|---|
| 中性气体补充/交换/壁频、风热化/风速 | 1000 s⁻¹、1e-4 m³/s、0、0.05、1e4 m/s | 显式未标定有效假设 |
| Ar* 猝灭/壁/逐级/初始/附加能 | 1e5 s⁻¹、2e4 s⁻¹、0、1e12 m⁻³、0 eV | 显式未标定有效假设 |
| Ar* Penning | 4.2e-15 m³/s | 文献 Table 1 量级有效值，非本器件标定 |
| Ar* 激发源 | 当前 Ar 速率数据集 `ar_excitation` | 随数据集来源类别（`synthetic`/本地受限真实） |
| 双群 $f_h,f_{\mathrm{in}},\nu_{hc},k_{\mathrm{ion/exc}}$ | 0.05、0.5、1e3 s⁻¹、1e-16/1e-15 m³/s、0 | 显式未标定有效假设 |
| evaluated Ar*、Cu n≥5 高激发态、Al 分辨能级 | — | **BLOCKED**，不伪造 |

## 2. WP2 固定电荷态光谱闭环（只读 ArSpecTwin 消费）

- 请求：`PlasmaState → arspec_cr_request v0.1.0`（`pvdplasmatwin.interop.validate_arspec_cr_request`），记录输入 `ar_ground_m3`（Ar I）、`ar_ion_m3`（Ar II）、`total_ar_m3`、`electron_density_m3` 与可选有效 `Ar*`。
- 消费：`scripts/arspec_fixed_charge_state_consumer.py` 在 ArSpecTwin 私有 venv 中只读运行（`--arspectwin-src ../ArSpecTwin/src --asset-root ../ArSpecTwin/outputs/r4-9-4/asset-root`），选择数据集中 `ArI`/`ArII` 能级块；对每个物种块用一行精确总粒子数约束替换稳态平衡行，求解线性约束矩阵；`ArIII` 固定为 0；不允许跨价态归一化。
- 输出 schema：`arspec_fixed_charge_state_spectrum 0.1.0`。字段含 `input_targets_m3`、`species_totals_m3`、`charge_density_m3`、`charge_neutrality_relative_error`、`solver_acceptance`（`full_matrix_residual_ok`、`nonnegative_ok`、`particle_number_conservation_ok`、`fixed_charge_state_conservation_ok`、`charge_neutrality_ok`、`all_imposed_targets_exact`）、`line_counts_by_species`、`key_lines`、`lines`（每条含精确 `species` 及 `ArI:`/`ArII:` 前缀能级 ID）。
- 验收：`pvdplasmatwin.spectral_consistency.validate_spectral_charge_state_consistency` 精确校验 Ar I/Ar II 粒子数相对误差 ≤1e-6、Ar III=0、总 Ar 账本、电荷中性 `ArII+2*ArIII ≈ ne`、每条谱线物种/能级 ID 一致、关键线分别存在正辐射的精确 `ArI` 与 `ArII`；不再接受“至少一种 Ar 物种”或子串判定。
- 受限完整谱只写 `data_local/phase15/arspec/`；公开仓库仅保留摘要/哈希。当前仅纯 Ar Ar I/Ar II 闭环，金属/Ar* 多物种固定电荷态消费保持 BLOCKED。

## 3. WP1 真实工况连续延拓与全周期守恒

- 真实 Cu Case I（Gudmundsson 2022，数字化波形，`bohm_limited`，resolved Cu，`low_te_collision_model="cross_section_extension"`）：0.15→1.0 电流缩放连续延拓，checkpoint schema `pvdplasmatwin_continuation_checkpoint 0.1.0`，校验 schema/version/start/target/parameter/state_names/state，支持在已达目标处 resume 并复用最后状态；失败时保存最后有限正状态。
- 到达目标后执行直接目标求解（显式刚性容差阶梯：BDF `rtol=final_rtol=1e-8`，失败时退到 BDF `1e-9` 或 Radau `1e-8`；记录每次尝试），报告最终分辨周期最大对数状态变化、最大闭合相对残差、脉冲能量不平衡、全周期粒子/能量闭合、峰值/最低 Te、有效/供给电流比与模型范围可信度。仍为显式 low-Te 扩展模型范围，`published_fit_scope=false`；未降低密度/Te 下限或加热系数。

## 4. WP4 自适应有效工况域

- 全因子 24 组 Al/Cu × p(0.5,1.0 Pa) × V(−450,−600 V) × I(2,5,10 A)，周期 1 ms、脉宽 80 µs、上升/下降 5 µs、电流延迟 2 µs、n_uniform=31；4 个计划锚点 `Al_p0.5_V600_I2`、`Al_p0.5_V600_I5`、`Cu_p0.5_V600_I2`、`Cu_p0.5_V600_I5`。
- 锚点以初始猜测求解；非锚点按归一化 p/V/I 距离选择最近已完成数值收敛锚点状态热启动（热启动仅为数值初值，物理有效性独立记录）。自适应预算 `(15, 30, 60)` 周期：15 周期失败且 `last_log_state_change<=0.25` 升 30，30 周期失败且 `<=0.15` 升 60；最终闭合错误可触发一次预算重置重试并将积分容差收紧 10×（`1e-5→1e-6`）；非有限/负值/floor 事件立即停止并保留最后有限正状态到 `data_local/phase15/wp4_checkpoints/{case}.json`（schema `pvdplasmatwin_operating_domain_checkpoint 0.1.0`，收敛 checkpoint 同时持久化 `summary`/`period_metrics`/`n_periods` 供安全复用）。
- 分类与三轴分离：`classify_periodic_operating_point` 优先级为有效域→主电流相不维持→仅主维持（`ignition_limited`）→耗尽/低密度→`stable_maintained`；失败单列 `numerical_failure`。CSV 显式列 `numerical_convergence`、`physical_validity`、`discharge_maintenance`。
- 验收要求：24 案例、2–4 个物理有效可靠锚点（`stable_maintained` 且最终状态变化 ≤1e-4、闭合与脉冲能量不平衡 ≤1e-5）；单独列出 `numerically_reliable_anchors`（仅数值阈值）避免把有效域外 Cu 锚点误称为物理可靠；不把未收敛案例重标为物理熄灭，不将非维持区域冒充稳定域。

## 5. WP5 同步

- CLI `hipims-periodic` 新增 `--couple-neutral-gas-dynamic`、`--couple-ar-star-penning`、`--couple-two-group-electrons` 及其参数；新增 `--continuation-start-scale/--continuation-target-scale/--continuation-initial-step/--continuation-max-step/--continuation-max-attempts/--checkpoint/--resume-checkpoint`；输出 payload 记录 `phase15_coupling` 与 `continuation`。
- Workbench HiPIMS 页新增 Phase 15 综合耦合折叠面板（默认关闭），结果记录耦合状态数；数据页读取 `results/phase15/phase15_validation_summary.json` 显示 gate/core/blocked/headline。
- `model_capabilities_v0.1.json` 登记 Phase 15 扩展态、固定电荷态纯 Ar 光谱闭环、自适应工况域与显式阻塞/局限；`cli info` 输出 Phase 15 模型和状态。
- 公开证据位于 `results/phase15/`，完整受限数据/checkpoint/谱只存 gitignored `data_local/phase15/`。
