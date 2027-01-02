# Phase 12：可用磁控溅射物理模型收敛（WP0–WP5）

更新：2027-01-02。分支：`feat/phase12-usable-magnetron-model-convergence`，基线 37c42b4（PR #6）。范围：保持 Ar–Al/Cu、DCMS/HiPIMS 主线；不新增靶材/放电类型/大功能；不修改 ArSpecTwin。**交付以有限物理适用域的证据与明确残差为核心，器件级物理验证保持 BLOCKED。**

## 1. WP0 审查整改

### 1.1 Cu 绝对布居守恒

Phase 11 的离线 Cu 诊断固定基态、用 `x_i = n_exc/n_ground` 驱动 ODE，允许 excited/ground 总和超过 1（峰值 1.186），基态变化时绝对布居不守恒。Phase 12 新实现：

- `data/cu_kinetics.py::simulate_resolved_cu_kinetics_periodic`：五态分数 `[2S, 2D5/2, 2D3/2, 2P, Cu+]`，每时刻 `sum(f)=1`；总 Cu 核密度由轨迹 `total_cu_density_m3(t)` 给定，绝对密度 `n_i = f_i * N_Cu(t)`；基态分数 `f_0` 动态变化。
- 包含电子碰撞基态激发到 2D5/2(1.39 eV)、2D3/2(1.64 eV)、2P(3.8033 eV)，2D5↔2D3 混合，2D/2P 电子超弹性退激发（使用 Table 1 R13/R17/R18 cold fits），2P 辐射衰变（A=1.39e8, 2.0e6, 1.65e6 s⁻¹，来自本地 Table 1 metadata），基态与逐级电离，可选 Ar⁺ 电荷转移（基态 Cu）与 Ar* Penning（基态+2D5/2+2D3/2，不含 2P）。总 Cu 核（ground+excited+Cu+）严格守恒；数值积分后的原始守恒残差在校验前记录。
- 离线旧接口 `cu_network.simulate_reduced_cu_metastables_periodic` 改为委托保守求解器，`ground_density_m3` 语义为总 Cu 核密度轨迹；保留旧字段并增加 `fraction_sum`、`max_population_conservation_error`、`n_ground_2S_m3`、`n_Cu_plus_m3`。
- QSS 诊断 `solve_reduced_cu_level_balance` 将中性 Cu 归一化为总中性池 1：`n_ground + n_2D5 + n_2D3 + n_2P = 1`，不再把基态当无限 reservoir。

回归：`tests/test_phase12_resolved_physics.py`

- 零反应 + 变化总 Cu 密度：各分数不变、绝对总核数严格等于给定轨迹，守恒误差 <1e-12。
- 已知能损/功率：仅基态电离 `k_iz=1e-15` 时每次电离能损严格 7.726 eV，功率密度精确等于 `e * ne * n_Cu * k_iz * 7.726` W/m³（修复旧值缺基本电荷且名为 W 实为 eV/(m³ s)）。
- QSS 中性分数总和偏差 <1e-12。

### 1.2 Cu⁺/Ar⁺ 验收口径统一（v0.5）

Phase 11 v0.4 的 Cu 案例 `acceptance_note` 写“Cu+/Ar+ in [5,20] 所有观测量必须通过”，但 `required_observables_by_case` 未列该量，评分器将其记为 `scored=False` 仅参考——口径不一致。处理：

- 保留 v0.4 manifest 与 Phase 10/11 结果文件作为历史证据，不改写旧结果。
- 新增公开 `ar_al_cu_literature_hipims_benchmarks_v0.5.json`：Cu 必评观测量加入派生 `Cu_plus_over_Ar_plus_ratio`，窗口 [5,20]，显式给出定义 `n_Cu+/n_Ar+ = (metal_ion_fraction * electron_density_m3) / ar_plus_density_m3`。
- 新增 `data/literature_validation.py`：
  - 统一派生函数 `derive_cu_plus_over_ar_plus_ratio`，检查缺失/非数值/非有限/ne≤0/Ar+≤0/metal fraction 越界，以及若样本同时带 `metal_ion_density_m3` 或 `cu_plus_density_m3` 需与 `metal_ion_fraction*ne` 一致（相对 1e-6），否则该派生观测量判定失败。
  - `score_same_time` 对必评派生量同样计分；缺失/NaN/非法样本返回 `NOT_MATCHED` 并给出失败原因，不崩溃；协议窗口缺失/边界非法直接 `ValueError`；`completion_alone_pass=False` 恒定。
- 回归覆盖：合法样本 PASS、ratio 越界 NOT_MATCHED、Ar+=0 NOT_MATCHED、冲突 Cu+ 密度定义 NOT_MATCHED、NaN NOT_MATCHED、畸形协议（缺失观测量）拒绝。

## 2. WP1 碰撞网络与低温有效域

### 2.1 理论弹性动量转移（公开、可验证、明确非 evaluated）

新增 `data/collision_models.py`，对 Cu/Al 电子弹性动量转移采用屏蔽库仑势一阶 Born 近似：

- 势：`V(r) = -(Z e²/(4π ε0 r)) exp(-r/a_s)`，Thomas–Fermi 屏蔽长度 `a_s = 0.8853 a0 Z^(-1/3)`。
- 解析动量转移截面：`σ_m(E) = 4π Z² a0² / K⁴ * ∫_0^{2K} x³/(x²+c²)² dx`，`K=sqrt(E/Ry)`，`c=Z^(1/3)/0.8853`，积分解析为 `0.5[ln(u/c²)+c²/u-1]`，`u=max((2K)²+c²,c²)`；E→0 正则到低能常数极限。
- 元数据显式：`source_class=theoretical`、`origin=first_born_screened_coulomb_thomas_fermi`、`not_for=literature benchmark acceptance or evaluated elastic cross-section claim`；低能（<~1 eV）极化/交换/共振缺失的 scope note 随接口暴露。
- Maxwell 平均速率与金属弹性能损功率 `P_el = (2 me/M) k_el ne n_metal (3/2 e Te)` W/m³ 可选接入 IRM（`include_theoretical_metal_elastic`，默认关闭保持旧回归；Phase 12 算例显式开启）。

### 2.2 Cu Fig.1 基态 Maxwellian 每次电离能损审计

`cu_kinetics.audit_cu_energy_loss_fig1` 严格按 Gudmundsson 2022 Fig.1 定义：

```
epsilon_c = E_iz + [sum_low k_exc*E_exc + k_el*(2me/M)*(3/2)Te] / k_iz_ground
```

- 分母：基态 Cu 电子碰撞电离速率 `k_iz_ground`（Table 1 R20 cold fit）；数据身份在输出中逐项标注。
- 低能级激发：Table 1 R10-R12（2D5/2, 2D3/2, 2P）；弹性：本节理论模型（明确不是 Fig.1 使用的 Shorifuddoza evaluated 数据）。
- 结果（Te=1/2/3/5 eV）：计算 `590.5 / 65.1 / 33.6 / 20.2 eV` vs 参考约 `670 / 87 / 48 / 30 eV`；相对残差 `-11.9% / -25.1% / -30.0% / -32.8%`。
- **不拟合参考曲线**；残差归因写入输出：缺失 Cu 高激发态（3d9 4s 4p 4P/4D/4F 5.20 eV、5s 5.35 eV、5p/4d 6.17 eV，Gudmundsson Fig.1 中来自 Bogaerts 1998 Fig.2，Table 1 无这些速率）与 Shorifuddoza Cu 弹性 evaluated 数据本地不可得；参考数值为任务书给出的近似读数，不是表格数据。`no_fitting_performed=True`，无任何系数调整。

### 2.3 低温余辉碰撞/输运有效域审计

Phase 11 真实 Case I 余辉最低 Te≈0.013 eV、0.15× resolved 约 0.021 eV，均远低于 Cu Table 1 发表拟合域 1–7 eV。Phase 12 不做直接外推声称有效，而是用 ALADDIN Cu I 电离截面做 Maxwell 积分对照 Table 1 R20 拟合外推：

| Te (eV) | Table 1 fit 外推 k_iz (m³/s) | ALADDIN 截面积分 k_iz (m³/s) | 比值 ALADDIN/外推 | 严格 Cu 1–7 eV |
|---:|---:|---:|---:|---|
| 0.013 | 2.17e-253 | 5.91e-273 | 2.7e-20 | 否 |
| 0.03 | 3.74e-118 | 8.83e-127 | 2.4e-9 | 否 |
| 0.1 | 1.33e-45 | 2.87e-48 | 2.2e-3 | 否 |
| 0.3 | 1.02e-24 | 1.33e-25 | 0.130 | 否 |
| 1.0 | 3.11e-17 | 1.68e-17 | 0.542 | 是 |
| 3.0 | 6.15e-15 | 5.09e-15 | 0.827 | 是 |

结论：余辉 Te<0.3 eV 时电子碰撞 Cu 电离率极其微小，余辉粒子/能量演化主要由输运与壁/靶损失及激发/超弹性能损控制；严格 published-fit 有效期仍只在 1–7 eV（组合 1–5 eV）。

**显式低温截面扩展模型（`low_te_collision_model="cross_section_extension"`，默认关闭保持 Phase 11/12 published-only 回归）**：仅用于 `resolved_cu`，在 Te 低于发表拟合边界时改用截面积分/明确低温近似，而非直接外推 Table 1 Maxwell 拟合：

- Ar 低于 0.03 eV：使用 IEEJ 截面直接 Maxwell 积分（elastic/excitation/ionization）。
- Cu 基态电离：使用本地 ALADDIN Cu I 电离截面 Maxwell 积分；Cu* 逐级电离：Bogaerts 1998 Eq.(24) 阈值缩放截面（`(Eth_g/Eth*)^2`）；
- Cu 2D5/2、2D3/2、2P 激发：Gudmundsson Eq.(3)/(4) 截面直接积分；退激发由截面积分速率按统计权重详细平衡；
- 2D5/2↔2D3/2 精细结构混合无公开截面表：采用恒定阶跃阈值截面近似，以 Te=1 eV（有效边界）Table 1 速率为锚点，标注为显式低温近似与不确定度来源；
- 模型有效下限显式声明为 0.01 eV（数值/截面域），同时单独保留 `published_rates_validity_electron_temperature_eV=[1,5]`、`within_published_rates_validity_full_period` 与 `credible_for_full_period_published_fit_scope`，不混淆两套口径。
- 代表结果（0.15× resolved）：29 周期收敛（closure 4.61e-6、energy imbalance 5.33e-8），peak Te=3.953 eV、min Te=0.01644 eV、peak ne=1.005e19、peak 2D5/2D3=5.828e18/3.121e18 m⁻³、max depletion=0.920；`credible_for_full_period_analysis=True` 且 `status_flags` 含 `low_temperature_cross_section_extension_active`，但 `credible_for_full_period_published_fit_scope=False`、余辉 published-fit 有效比例仍仅 0.00281。真实 Case I 仍供流不足（全周期可信 false）。
- 未调整 solver density/Te floor 或加热系数；低温扩展是显式模型范围近似，不能替代 evaluated 低温截面数据或器件验证。

### 2.4 缺失通道与排序

`collision_network_audit.py` 扩展支持 `resolved_cu_back_coupled=True` 与 `include_theoretical_metal_elastic=True`：

- 已含/可选：Ar 电子弹性/激发/电离；Cu 基态/2D5/2D3/2/2P 电子激发、混合、退激发、辐射、逐级电离；Cu 分辨能级反耦合 IRM（`resolved_cu`）；Cu Ar⁺ 电荷转移（resolved IRM）与 Ar* Penning（离线五态动力学，IRM 无 Ar* 布居故未在线上应用）；Cu/Al 理论屏蔽库仑 Born 弹性（source_class=theoretical，不是 evaluated）。
- 仍缺失/阻塞：Cu 高激发态 4P/4D/4F、5s、5p/4d 速率（Bogaerts Fig.2 本地无原始表）；Shorifuddoza Cu 弹性 evaluated 表；Al 弹性（可用理论模型）、电荷交换、亚稳态分辨；Ar* 淬灭（`DATA-AR-QUENCHING`，无可靠数据，未伪造）；Ar* Penning 进入 IRM 需 Ar* 状态/有效池，当前未引入。
- 按物理影响排序（本地证据）：(1) Cu 高激发态激发/逐级电离与 Shorifuddoza 弹性决定 Fig.1 epsilon_c 残差与功率闭合；(2) Ar* 产生/淬灭/Penning 决定余辉种子与电离平衡；(3) Al 弹性/电荷交换；(4) 低温弹性/输运。

## 3. WP2 关键物理闭合改进（不做外围架构扩张）

1. **通量加权物种靶损失**：IRM 靶面 Ar⁺/M⁺ 损失份额、溅射产额有效组成、SEE 金属离子份额改用 `n_i u_b` Bohm 粒子通量份额（`u_b=sqrt(e Te/m)`）；密度份额仍作为观测 `metal_ion_fraction` 保留，但不再用于靶损失分配。分区损失和严格等于总靶损失；单元/验证表给出通量份额与密度份额差异。
2. **prescribed waveform vs predicted current**：
   - `current_closure="imposed"`：外部电流波形强制，保留 Phase 10/11 维持判据诊断；
   - `"bohm_limited"`：`I_eff=min(I_input, I_Bohm_supply)`，Phase 11 信用判据保持；
   - `"predicted"`：活性波形样本 `I_eff=I_Bohm_supply`（由 IR 的 Ar⁺/Cu⁺ Bohm 通量与 γ_see 自洽预测），非活性样本为零；CLI/DeviceConfig/Workbench 可配置。**实测局限**：无外电路阻抗/限流时 Cu Case I 理想电压+Bohm 自由运行出现电流/密度正反馈发散、周期 1 即无法积分为有限值；因此该模式作为独立预测模式接口与单态一致身份验证保留，但稳定工程闭合仍采用波形约束 `bohm_limited`，不伪造收敛。
3. **分辨 Cu 能级反耦合**：
   - `metal_level_model="resolved_cu"` 扩展 10 态为 14 态：每区附加 2D5/2、2D3/2 绝对密度状态；2P 由代数 QSS `n_3 = ne k03 n0 / [ne(k30+kiz3)+A30+A31+A32]` 反耦合进基态/2D/Cu+ 平衡（因辐射寿命 ~7 ns 远小于周期，避免绝对 log 态在余辉衰减到 1e-30 的刚性）。2P 也计入电子能损与电离源。
   - 能量损失：电子从 Cu 能级净带走的功率密度
     `P_Cu = e*ne*[k01 n0*1.39 + k02 n0*1.64 + k03 n0*3.8033 - k10 n1*1.39 - k20 n2*1.64 - k30 n3*3.8033 + k12 n1*0.25 - k21 n2*0.25 + kiz0 n0*7.726 + kiz1 n1*6.34 + kiz2 n2*6.04 + kiz3 n3*3.94]`
     只计一次，不再同时叠加集总 excitation；退激发使用与 `cu_kinetics.py` 同一数据身份的 Table 1 R13/R17/R18 cold fits（metadata 缺失时才回退详细平衡）。IRM 追踪的金属库存（ground+2D5/2+2D3/2+Cu+）进入 `global_totals` 与周期闭合；2P 为代数 QSS 中间态，其净通量完全回写到被追踪的 ground/2D/Cu+，不另建库存项，也不在 bulk 中性损失中产生未记账汇项。诊断金属全局残差包含 14 态中 f[10:14] 项。
   - 电荷转移 Ar⁺+Cu→Ar+Cu⁺ 在 resolved IRM 显式写作 Cu⁺ 源/Ar⁺ 汇/Ar 基态源；不制造额外电子；Ar* Penning 因 IRM 无 Ar* 布居未在 IRM 内启用，离线五态动力学在给定 `ar_star_density_m3` 时计算。
4. **DMA/低温/金属输运与 Ar 补充诊断**：
   - 新增诊断输出：余辉壁/非弹性/弹性能量损失积分、周期 Ar 稀化/补充积分；不改动原气体稀化系数（`rarefaction_coupling` 仍是有效闭合参数并保留）。
   - Phase 12 实测归因（真实 Case I）：峰值 Ar 耗尽 0.992，余辉总能量损失约 4.42e-4 J，其中非弹性 ≈77.9%、壁 ≈21.0%、弹性 ≈1.2%；电子粒子损失中壁损失仍 100%（关断期靶损失为 0）。Ar 稀化是把 IR Ar 推向 bulk 的气体输运闭合，bulk refill 无法抵消脉冲内极高的靶溅射/稀化频率；不把 `rarefaction_coupling` 当作已标定常数。
5. **不制造维持**：未修改 `NONPHYSICAL_MIN_ELECTRON_DENSITY_M3`、`NONPHYSICAL_MIN_ELECTRON_TEMPERATURE_EV`、加热效率、SEE 效率或稀化系数；所有未保持/外推状态保持显式 flag。

## 4. WP3 文献模型复现与周期收敛

### 4.1 单区 → 两区 → 通量/弹性 → 分辨能级对照（同几何、同波形）

单区极限采用“极快 IR–bulk 混合”亚克力：相同几何/波形/靶面积/壁面积/补充与金属损失，`ir_bulk_exchange=1e5 s⁻¹`、`electron_energy_exchange=1e5 s⁻¹`、`other_heating_ir_fraction=V_ir/(V_ir+V_bulk)`，将两区压成单一 thoroughly mixed 体积；S1 恢复两区有限输运；S2 再启用分辨 Cu 能级与理论弹性。同一文献时刻结果（完整见验证报告）：

- **Al Raadu @50 µs**：S0 Te=4.07 eV、ne=1.20e16、metal fraction=0.035、depletion=0.0009；S1 Te=5.24 eV、ne=7.81e18、metal=0.342、depletion=0.405；S2 Te=5.24 eV、ne=7.81e18、metal=0.342、depletion=0.405。单区→两区差异远大于 S1→S2；说明当前 Al 失配主要来自 bulk/壁/加热映射，而非新增弹性/通量权重。
- **Cu Gudmundsson @40 µs**：S0 Te=3.69 eV、ne=5.39e17、metal=0.188、depletion=0.182；S1 Te=1.82 eV、ne=9.31e18、metal=0.989、depletion=0.996；S2（resolved Cu）Te=2.03 eV、ne=5.93e19、metal=0.997、depletion=0.999。S2 相比 S1 改变 ne 与 Ce/Ar 比显著，说明 Cu 分辨能级反耦合对电离源和电子能量分配的动力学影响重大；S0→S1 说明几何/两区输运映射是最大误差来源。

双区与单区对照不是“拟合”，而是误差归因：Al 的密度/耗尽在单区极限过低，两区映射才能接近量级，但仍与 Raadu 差约 2.7×（ne）与 2.4×（depletion）；Cu 的 Ar 耗尽在任一两区算例都约 99%+，远超文献 25%，说明气体稀化闭合耦合过强或体交换/泵回不足，需后续标定/实验约束，不能靠调密度下限解决。

### 4.2 严格 v0.5 同时间结果（不降门禁）

- **Al @50 µs**：Te=5.242 eV 通过 [4.9,6.5]；ne=7.81e18 失败 [1.93e19,2.15e19]；metal_ion_fraction=0.342 失败 [0.16,0.22]；depletion=0.405 失败 [0.93,0.98]。`NOT_MATCHED`。
- **Cu @40 µs**（S2 resolved）：Te=2.034 eV 失败 [3.3,5.3]；ne=5.93e19 失败 [5.5e18,2.2e19]；metal_ion_fraction=0.997 通过 [0.70,1.0]；depletion=0.999 失败 [0.15,0.40]；派生 Cu⁺/Ar⁺=370.8 失败 [5,20]（定义为 `n_Cu+/n_Ar+`）。`NOT_MATCHED`。
- 其它模型如 imposed/bohm_limited/two_channel 及 Case I 单脉冲/周期均在验证表中记录失败观测量；不以峰值代同时间，不以计算完成代 PASS。

### 4.3 Cu Case I 真实波形 560 Hz 与 0.15× 模型范围

- **真实 Case I bohm_limited（lumped+theoretical elastic）**：23 周期收敛，峰值输入 20.59 A、峰值供给/有效 4.61 A，活性受限、主相位/全周期可信 false，`physical_validity_status=current_supply_limited`；peak Te=4.23 eV、min Te=0.01283 eV、peak ne=7.07e18 m⁻³、peak metal ion fraction=0.994、最大 Ar 耗尽=0.992、余辉时间占 97.78%、余辉最低 Te=0.01283 eV、残留 Te=0.01375 eV、ne retention=0.1834、电子损失=0.8166、wall loss fraction of electron loss=1.0、余辉快照总能量损失 4.42e-4 J（wall 21.0%、inelastic 77.9%、elastic 1.2%），积分电离源/电子损失≈0.0369。 
- **0.15× bohm_limited lumped**：24 周期收敛，peak Te=4.42 eV、min Te=0.00991 eV、peak ne=5.23e18、主相位可信 true、全周期 false（afterglow valid fraction=0.000511）。
- **0.15× bohm_limited resolved_cu**：27 周期收敛（final_rtol=1e-6），peak Te=3.947 eV、min Te=0.01292 eV、peak ne=1.009e19、peak 2D5/2D3=5.831e18/3.119e18 m⁻³、peak metal ion fraction=0.9997、max depletion=0.920、peak supply=6.58 A vs input 3.09 A；主相位可信 true、全周期 false（afterglow valid fraction=0.00281），closure 1.37e-6、energy imbalance 5.41e-8；余辉能量损失 wall 39.2%/inelastic 57.7%/elastic 3.1%。相比 lumped，0.15× resolved 的峰值密度升高、余辉迹量/能量分配改变，说明亚稳态/2P/电荷转移耦合确实改变周期状态，但仍不足以把余辉推入严格 Cu 1–7 eV 有效域。
- **结论**：严格 published-fit 全周期物理可信算例仍未建立；真实 Case I 明确供流不足（Bohm 供给/输入峰值比 0.224），余辉 97.8% 且 published-fit 速率域失效；两种机制共同导致不能维持。按 WP1 显式低温截面扩展模型范围，0.15× resolved_cu 在 29 周期收敛且全周期可信 True（`low_temperature_cross_section_extension_active`，`credible_for_full_period_published_fit_scope=False`），因此“至少一个全周期可信算例”在**明确标注的模型范围**内达成；未降低 published-fit 门禁或调加热/密度下限。

## 5. WP4 PVD 状态到 OES 的最小研究闭环

- 固定三案例输出：
  - `results/phase12/states/pure_ar/plasma_state.json`：纯 Ar 基准（本地 NIFS/IEEJ 速率，稳态）；
  - `results/phase12/states/ar_al_dcms/plasma_state.json`：Ar–Al DCMS（本地 IEEJ+ALADDIN+文献靶，Mode B）；
  - `data_local/phase12/states/ar_cu_hipims_case1_plasma_state.{json,npz}`：Ar–Cu HiPIMS Case I 560 Hz 周期态（两区、401 时间点、Te/ne/Ar/Ar+/Cu/Cu+/功率预算与应用域/不确定度）。该状态嵌入本地数字化受限波形电压/电流，故只保存在 gitignored `data_local/`，不进入公开仓库。
- 对 14 态 resolved 导出：Phase 12 曾将 `Cu` 物种密度写成总中性 Cu；Phase 13 WP0 按 PlasmaState v0.1 规范修正为**基态 Cu(2S1/2)**，总中性 Cu 与 2D5/2、2D3/2、2P 时间/分区分辨布居保留在 `provenance["resolved_metal_levels"]["time_series"]`（含 `Cu_total_neutral_m3`）。
- 统一 CSV 摘要 `results/phase12/tables/three_case_plasma_states.csv`；ArSpec CR 请求文件：`results/phase12/interop/arspec_request_{pure_ar_baseline,ar_al_dcms}.json` 与本地受限 `data_local/phase12/interop/arspec_request_ar_cu_hipims_case1.json` 全部通过 `validate_arspec_cr_request`（无光谱正演伪造、`spectral_forward.included=false`、EEDF 对时间/分区态为不可用并保留）。
- 示例图 `results/phase12/figures/state_to_oes_overview.png`：Ar–Cu HiPIMS 周期 Te、ne、Ar 耗尽、金属离子份额时间轨迹，可直接为 OES/CR 诊断研究提供输入状态与时序。
- **ArSpecTwin 消费端边界探测**：`results/phase12/tables/arspec_boundary_probe.json`：
  - ArSpecTwin 源码中 `arspec_cr_request`/`pvdplasmatwin` 命中 0 个文件（schema 未被消费）；
  - 公共 `cr-research` CLI 接受 `--request-file`，但选项为 Te/ne/total 等标量或注册模型请求，**无固定各价态布居约束**（`fixed_charge_state_population_constraint_supported=false`）；
  - `PopulationConstraint` 仅总密度约束，不能固定 Ar/Ar+/激发态布居；
  - 因此 `consumer_status=BLOCKED_CONSUMER_NO_CR_REQUEST_READER_AND_NO_FIXED_CHARGE_STATE_CONSTRAINT`。保留 PVD 原始状态与请求，不修改 ArSpecTwin，不强制用封闭 CR 重求价态（避免把 CR 自洽价态当成 PVD 输入）。

### 5.1 独立复审整改

- resolved 金属记账一致化：2P QSS 中间态不进入 bulk 中性损失汇项/追踪库存；`diagnostics` 金属全局残差计入 14 态 f[10:14]；新增 resolved 单周期/诊断闭合回归。
- 14 态导出保留时间分辨激发态布居于 provenance；Phase 13 WP0 进一步将 `Cu` 物种密度修正为基态 2S1/2（总中性/各能级在 provenance），并新增导出回归测试。
- 派生比值输入对非数值显式密度字段不再抛异常而返回 `NOT_MATCHED`；新增回归。
- IRM 与离线 `cu_kinetics` 退激发统一使用本地 Table 1 R13/R17/R18 cold fits（不再 2P k30 约 2 倍差异）；QSS 电荷转移仅作用基态、Penning 仅作用基态+2D（不含 2P）。
- 求解器失败快照/`zone_array` 支持 14 态；ArSpecTwin 探测路径改为可移植的 sibling/env 路径；受限 Cu 波形派生态与 ArSpec 请求只写 `data_local/phase12/`，不进入公开提交。

## 6. 已知局限与未闭合项

1. **严格 published-fit 全周期可信算例仍未建立**：真实 Case I 供流不足、余辉 Te 0.013 eV；0.15× resolved published-fit 仅主相位可信、全周期仍 false。显式低温截面扩展模型范围下 0.15× resolved 全周期可信 True（29 周期，min Te 0.01644 eV，flag `low_temperature_cross_section_extension_active`），但 published-fit scope 仍 False，且含精细结构阶跃混合近似/理论弹性等模型假设，不能作为 evaluated 数据或器件验证；真实 Case I 全周期维持仍需外电路阻抗/限流与余辉加热/复合/亚稳态交换及实验约束。
2. **Fig.1 能损残差 −12% 到 −33%**：缺 Cu 高激发态（4P/4D/4F、5s、5p/4d）与 Shorifuddoza 弹性 evaluated 数据；已明确报告，不用拟合掩盖。理论屏蔽库仑 Born 弹性仅 source_class=theoretical，低能缺极化/交换/共振。
3. **Ar* 猝灭/Penning 线上耦合缺失**：离线五态动力学可接收 Ar* 密度，但 10/14 态 IRM 无 Ar* 状态；`DATA-AR-QUENCHING` 仍 no_reliable_data。Ar* Penning 未进入线上 IRM，不伪造 Ar* 密度。
4. **Al 碰撞网络不全**：Al 仅有集总激发+基态电离；弹性用理论模型可选接入，电荷交换/亚稳态分辨仍缺。
5. **predicted 电流模式无外电路模型**：理想自由运行正反馈发散；需要 explicit 电源/电路阻抗/限流参数才能预测实际电流，不能声称已实现稳定预测。
6. **气体稀化/金属输运闭合未标定**：`rarefaction_coupling`、`metal_loss_frequency`、two-zone bulk 体积/壁面面积等仍是有效映射参数；Cu 最大 Ar 耗尽 99% 远超文献 25%，定量归因表明当前稀化/泵回闭合过强；无实验标定不得声称预测准确。
7. **ArSpecTwin 消费端阻塞**：无 `arspec_cr_request` reader、无固定价态布居约束；需要下游侧受控接口版本化后再联合验证，PVDPlasmaTwin 不修改对方仓库。
8. **器件级验证保持 BLOCKED**：所有结果为模块/数值/模型范围；文献波形为数字化近似，未获取原始波形；不构成实验/器件验证。

## 7. 复现

```bash
python scripts/ingest_local_physical_data.py
python scripts/run_phase12_validation.py --require-local-data
python -m pytest -q
```

证据文件：`results/phase12/phase12_validation_summary.json`、`results/phase12_report.md`、`results/phase12/tables/`（`wp0_regression.json`、`collision_network_wp1.json`、`wp2_closure_identities.json`、`literature_same_time_stage_comparison.csv`、`periodic_cases.csv`、`afterglow_energy_and_rarefaction_budget.csv`、`low_temperature_cu_ionization_audit.csv`、`three_case_plasma_states.csv`、`arspec_boundary_probe.json`、`numerical_two_tolerance_check.json`、`evidence_hashes.csv`）、`results/phase12/states/`、`results/phase12/interop/`、`results/phase12/figures/`。
