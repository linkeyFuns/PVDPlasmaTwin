# Phase 16A 验证与验收（Integrated PVD Physics Engine）

更新：2027-01-02。分支 `feat/phase16a-physics`（基线 `3a0c5f0`）。Gate：`PARTIAL_PASS_MODEL_SCOPE_WITH_EXPLICIT_BLOCKED_DATA_AND_DEVICE_GAPS`。官方证据：[results/phase16a/phase16a_report.md](../results/phase16a/phase16a_report.md)、[results/phase16a/phase16a_validation_summary.json](../results/phase16a/phase16a_validation_summary.json)。

复现：
```bash
python scripts/run_phase16a_validation.py --require-local-data   # 完整本地模式（需 data_local/ 受限真实数据与 Phase 15 目标状态）
python scripts/run_phase16a_validation.py --interface-only       # CI 无本地受限数据接口/合成模式
python -m pytest -q
```

## 1. 检查结果

`PARTIAL_PASS_MODEL_SCOPE_WITH_EXPLICIT_BLOCKED_DATA_AND_DEVICE_GAPS`：core checks passed=`true`，**12 PASS / 0 FAIL / 2 BLOCKED**（完整本地模式，14 项检查；BLOCKED 为 WP2 published-fit/器件边界与 WP6 evaluated 数据缺口）。

| 检查 ID | 状态 | 说明 |
|---|---|---|
| `P16A-WP3-TWO-GROUP-BOUNDARY-NETWORK-FEEDBACK-01` | PASS | 双群严格边界、解析导数、群速率恒等式与主网络/能量 RHS 回写 |
| `P16A-WP1-INTEGRATED-PERIODIC-ABLATION-01` | PASS | 六配置完整周期收敛与闭合 |
| `P16A-WP1-GAS-AR-STAR-CONVERGENCE-01` | PASS | gas+Ar*/Penning 周期状态与完整守恒 |
| `P16A-WP1-GAS-ENERGY-LEDGER-01` | PASS | 独立 0.25 µs 密集网格动态气体能量账本（非相消标度） |
| `P16A-WP1-COUPLING-CONTRAST-01` | PASS | 耦合前后对照与扩展活动记录 |
| `P16A-WP2-CU-CASE1-FULL-TARGET-BUDGET-01` | PASS | 真实 Cu Case I 1.0× 完整目标电流预算与 99.898% 耗尽归因 |
| `P16A-WP2-PUBLISHED-FIT-DEVICE-BOUNDARY-01` | BLOCKED | published-fit 与器件级验证边界显式保留（`false`） |
| `P16A-WP4-EXTENDED-OPERATING-SCAN-01` | PASS | 36 工况扫描、同靶材热启动与指纹检查点 |
| `P16A-WP4-CU-ANCHOR-OR-FAILURE-EVIDENCE-01` | PASS | Cu 无有效域稳定锚点，但全部收敛 Cu 工况有密集早段 bulk Te/供给/有效性证据（阈值未放宽） |
| `P16A-WP5-CHECKPOINT-FINGERPRINT-AUDIT-01` | PASS | 完整模型/波形/配置/数据/版本指纹与 WP4 检查点校验 |
| `P16A-WP6-DATA-SUPPLEMENT-LAYERS-01` | PASS | 公开理论 Ar* BEB 层、本地 Cu 高能级/Al 分辨清单与缺口分层 |
| `P16A-WP6-EVALUATED-DATA-GAPS-01` | BLOCKED | evaluated Ar* 猝灭/Penning、Cu 高激发态完整速率、Al 分辨网络缺口 |
| `P16A-WP7-B-LINE-STATE-HANDOFF-01` | PASS | 真实周期状态 + 动态气体/Ar*/双群变量只读交接与校验 |
| `P16A-WP7-EVIDENCE-PATHS-01` | PASS | 公开证据无本机绝对路径 |

## 2. WP3 双群电子严格边界与群分辨速率回写

| 项目 | 实测结果 |
|---|---|
| 混合求解坐标 | `phase16a_hybrid_solver_state_transform 1.0.0`；正状态对数坐标，Ar* `log(n+1e-6)` 允许零边界，热电子能量用可逆 logistic 分数（`eps=1e-12`）分别对 IR/bulk 总电子热能编码，严格保证 `0 < E_hot < E_total`；state_size=16，扩展切片 `neutral_gas_energy=[10,12]`、`ar_star=[12,14]`、`two_group_hot=[14,16]` |
| 往返与解析导数 | `roundtrip_boundary_ok=true`、`analytic_derivative_ok=true`（对数、Ar* 偏移及热群分数链式导数相对误差 ≤1e-12） |
| 非法域拒绝 | `hot_zero`、`hot_equal_total_ir`、`hot_equal_total_bulk`、`negative_ar_star` 均显式 `ValueError`（`invalid_domain_rejections` 全 true） |
| 群分辨速率与主网络 | 合成检验 `te_hot=25 eV`、`te_cold=1.315789 eV`、`k_avg=2.6575998155e-15 m³/s`、`k_cold=1.4170914831e-19`、`k_hot=5.3149303837e-14`、比值 18753.90；`group_rate_identity_ok=true`、`energy_rhs_identity_ok=true`；求解签名 `two_group_group_resolved_collision_rates=true` |
| 跨区热群输运与有效性 | 非对称两区状态（IR/bulk 热群能量份额 0.5/0.25）验证 IR 热方程 `-p_ex_hot_ir`、bulk 热方程 `+p_ex_hot_b`（`p_ex_hot_b=(V_ir/V_bulk)p_ex_hot_ir`）：`interzone_hot_exchange_ir_W_m3=75.10203`、`interzone_hot_exchange_bulk_W_m3=8.34467`、体积加权残差 0.0 W；速率有效性同时检查平均与冷/热群温度（热群超限时 `within_rates_validity=false`，求解器 published-fit 有效性同步检查群温度）；集总金属能损按冷/热群分别求值并求和 |
| 全扩展周期解 | `two_group` 与 `all` 均收敛，见 WP1；热群峰值温度超出 Ar/Cu 发布速率有效域上界时有效性标志与 published-fit 全周期可信度如实置 false，不做外推合规声明 |

## 3. WP1 动态中性气体与 Ar*/Penning 完整周期集成与消融

本地真实 Al 锚点（Raadu 2011 参考几何/波形 -600 V/2 A、0.5 Pa，本地 Ar/Al 真实数据；气体/Ar*/双群参数为显式未标定有效假设）上六种配置全部收敛并通过粒子/能量闭合（迭代末周期对数状态变化 ≤1e-4、闭合与脉冲能量不平衡 ≤1e-5）：

| 配置 | state_size | 最终尝试周期数 | 迭代末变化 | 最终分辨变化 | 最大闭合 | 脉冲能量不平衡 | peak Te_ir (eV) | peak ne_ir (m⁻³) | max Ar 耗尽 | 扩展活动 |
|---|---|---|---|---|---|---|---|---|---|---|
| base | 10 | 19 | 8.86e-5 | 6.01e-5 | 3.37e-6 | 3.31e-6 | 3.4900 | 1.7492e18 | 0.19020 | 基线 |
| gas | 12 | 427 | 9.99e-5 | 9.94e-5 | 4.28e-6 | 4.37e-6 | 3.4896 | 1.7490e18 | 0.18983 | peak Tg IR/bulk=1011.3/1133.3 K |
| ar_star | 12 | 16 | 6.53e-5 | 8.14e-4 | 1.84e-6 | 9.90e-7 | 3.4591 | 1.8301e18 | 0.19205 | peak Ar* IR=3.783e17 m⁻³，Penning=6.806e20 m⁻³s⁻¹ |
| two_group | 12 | 22 | 8.42e-5 | 6.17e-5 | 8.25e-6 | 8.25e-6 | 2.6894 | 2.2040e18 | 0.19106 | peak Te_hot IR=6.764 eV，min Te_cold IR=0.09141 eV |
| gas_ar_star | 14 | 26 | 9.63e-5 | 1.67e-4 | 3.91e-6 | 3.82e-6 | 3.4588 | 1.8299e18 | 0.19166 | Tg IR/bulk=1015.2/1145.0 K，Ar*=3.783e17，Penning=6.807e20 |
| all | 16 | 27 | 9.56e-5 | 1.61e-4 | 5.29e-6 | 5.34e-6 | 2.6740 | 2.2963e18 | 0.19217 | Tg IR/bulk=983.9/1143.0 K，Ar*=2.886e17，Te_hot=6.664 eV，Te_cold=0.09107 eV，Penning=6.921e20 |

- 预算尝试如实记录：`gas` 先在 300 周期预算失败（last change=1.016e-3），延续到 800 预算后 427 周期收敛；`gas_ar_star` 先在 60 周期预算失败（2.589e-4），延续到 160 预算后 26 周期收敛；所有配置均使用同一容差（不放宽）。
- 独立动态气体能量账本（4002 点 0.25 µs 密集网格积分全部显式气体能量源项 vs 首末气体内能变化）：
  - `gas`：净变化 2.8269505e-6 J vs 分量积分 2.8283928e-6 J，绝对分量积分 5.589754e-4 J，气体总内能库存 2.933280e-2 J，绝对残差 1.4423e-9 J；非相消标度（`max(绝对分量积分, 库存)`）相对残差 4.9169e-8；净变化归一化比值 5.0993e-4（仅作数值对账诊断）。
  - `gas_ar_star`：净变化 2.7536096e-6 J vs 分量积分 2.7538330e-6 J，绝对分量积分 5.622794e-4 J，库存 2.963098e-2 J，绝对残差 2.2340e-10 J；非相消标度相对残差 7.5395e-9；净变化比值 8.1124e-5（诊断）。
  - `all`：净变化 −2.7201534e-6 J vs 分量积分 −2.7166686e-6 J，绝对分量积分 5.517656e-4 J，库存 2.955643e-2 J，绝对残差 3.4848e-9 J；非相消标度相对残差 1.1790e-7；净变化比值 1.2811e-3（诊断）。
  - 三项非相消标度相对残差均 ≤1e-5；周期状态下气体内能净变化近相消，因此净变化比值仅保留为诊断字段，门禁不放宽。
- 耦合前后对照（相对 base 关键量相对差写入 `wp1_integrated_ablation_summary.json`）：`gas` peak Te −0.0091%、ne −0.0145%、Bohm −0.0175%（动态气体单独效应很小，与 bulk 大储库热惯性一致）；`ar_star` peak ne +4.624%、Bohm +3.940%、金属离子份额 −1.131%；`two_group` peak Te −22.940%、ne +26.001%、金属离子份额 −25.485%、自溅射份额 −21.566%、Bohm +3.257%；`all` peak Te −23.381%、ne +31.274%、Bohm +7.524%、金属离子份额 −25.077%、自溅射份额 −21.315%。吸收加热能/脉冲在六配置保持同一固定值 0.0125479613 J（电学能量 0.0863868887 J）。
- 速率有效域：`base`/`gas`/`ar_star`/`gas_ar_star` 全周期与主电流相位有效性分数均为 1.0；`two_group` 与 `all` 因热群温度峰值 6.764/6.664 eV 超过发布速率上界 5 eV，`within_rates_validity_fraction_full_period=0.92954`、主电流相位 `0.066225`，主电流相位有效性标志与 published-fit 全周期可信度按检查结果如实为 false（`within_published_rates_validity_full_period=false`、`credible_for_full_period_published_fit_scope=false`），不做外推合规声明；六配置电流 active/main-current 维持均通过；`device_validation_eligible=false`、`published_fit_scope_claimed=false`。
- 双群速率比诊断在冷群极低 Te 时可出现极大值（冷群电离速率接近下溢，分母以 1e-300 下限计算），属于有效双群模型诊断而非物理标定；全扩展解同时记录热/冷群能量、群间交换与 loss 份额。

## 4. WP2 真实 Cu Case I 完整目标电流 99.898% Ar 耗尽诊断

本地受限真实 Cu Case I（560 Hz 数字化波形，周期 1/560 s、`resolved_cu`、`cross_section_extension`、`cu_real`、目标电流 1.0×，从已验证严格目标状态积分完整周期，状态规模 14，801 输出点，BDF 成功 `nfev=17444`、约 17.9 s）：

- 峰值 IR Ar 耗尽分数 **0.9989817582**（40.1786 µs，`ng_ir=1.22918e17 m⁻³`）；该峰值同时出现 peak 有效电流 20.35612 A、Bohm 供给 39.15536 A、`Te_ir=1.67023 eV`、`ne_ir=7.40076e19 m⁻³`、自溅射份额 0.999913、有效溅射产额 3.36024、金属离子份额 0.999982、靶离子通量 6.12755e22 m⁻²s⁻¹、峰值电功率 11538.72 W。余辉/峰后阶段 IR Ar 恢复（恢复比例 −0.82457，对应耗尽降至约 0.175）。
- 全周期粒子/能量闭合（库存归一化；另保留净变化比诊断）：`f_ng_ir_minus_delta_relative_to_reservoir=5.977e-9`、`global_argon_closure_relative_to_inventory=3.389e-11`、`energy_imbalance_relative=1.045e-8`；净变化归一化值 0.2033/0.0587 显式保留为相消诊断；bulk refill −6.58407115e8 粒子与全局 Ar 变化 −6.58407121e8 粒子比 1.0000000083；全部闭合残差 ≤1e-5。全周期能量输入/损失 0.0249158771/0.0249158772 J（存储电子能量变化 8.98e-11 J）。
- 定量归因：主脉冲期间 IR 局部稀化项（靶通量驱动，`rarefaction_coupling=10`，积分 3.3068e15 粒子）超过 IR 压力交换补充（`ex_g_ir` 3.3040e15 粒子），造成局部 99.898% IR Ar 耗尽；余辉阶段压力交换项恢复 IR Ar（`ex_g_ir` 3.1859e15），全周期净 Ar 变化仅由 bulk 储库 refill（−6.584e8）决定。该循环为模型范围（显式有效耦合）结果；`no_threshold_or_parameter_tuning=true`、`published_fit_scope=false`、`device_validation_eligible=false`；未调低门禁或参数掩盖异常。

## 5. WP4 扩展 36 工况扫描与 Cu 锚点/失败证据

36 组 `Al/Cu × p{0.5,1,2} Pa × V{-600,-700} V × I{1,2,5} A`（1 ms 周期/80 µs 脉冲/5 µs 边沿/2 µs 延迟/31 点；Al 用本地真实 Ar/Al 数据，Cu 用与 lumped 模型兼容的本地 Cu 数据，非 resolved_cu Case I 模型），按距中心工况 `(p=1, V=-600, I=2)` 距离排序；最终运行扫描耗时 115.4 s（全部 33 个完成工况复用已校验检查点）：

| 维度 | 结果 |
|---|---|
| 总工况 / 完成 / 数值失败 | 36 / 33 / 3 |
| 分类（全部完成工况） | `stable_maintained` 16（全部为 Al）；`out_of_validity_domain` 17（全部为 Cu） |
| Al | 18 组：16 completed（全部 `stable_maintained`）；2 组数值失败：`Al_p2_V600_I5`（final resolved period closure 1.213e-5 >1e-5，period 1）、`Al_p1_V700_I5`（60 周期预算后 max log state change 8.246e-5 <1e-4 但 max closure 1.828e-5 >1e-5） |
| Cu | 18 组：17 completed（全部 `out_of_validity_domain`）、1 组数值失败：`Cu_p0.5_V700_I5`（60 周期预算后 max log state change 2.671e-4 >1e-4，max closure 4.230e-6）；**无有效域稳定锚点**（`cu_valid_stable_maintained_anchor_ids=[]`） |
| Cu 完成工况范围（阈值未变：耗尽 0.98 / peak ne 1e16 m⁻³ / Cu Te 1–5 eV） | peak ne 1.876e18–4.121e18 m⁻³；peak Te_ir 2.681–3.841 eV；max Ar 耗尽 0.6453–0.9884；peak effective current 1.000–2.457 A；peak Bohm 1.214–2.457 A；active-phase supply deficit fraction 0.0026–0.7818 |
| Cu 密集早段 bulk Te/有效性证据 | 17 组全部有界：`dense_min_te_bulk_main_eV` 0.31283–0.36833 eV（全部低于 Cu 下限 1 eV）；`dense_te_bulk_below_1eV_fraction_main` 0.04967–0.10265；`dense_te_bulk_below_1eV_duration_main_s` 3.499–7.498 µs；`dense_within_validity_fraction_main` 0.89073–0.94371；`within_rates_validity_main_current_phase=false` |
| 热启动 | `warm_start_used_count=34`（2 组中心工况用 `initial_guess`），`warm_start_cross_target_count=0`；同靶材同模型状态维度最近邻；最终运行 `warm_start_applied_in_this_run_count=3`（3 组数值失败工况以同靶材最近邻热启动求解；33 组完成工况复用已校验检查点，不重复求解） |
| 检查点 | schema `pvdplasmatwin_phase16a_operating_checkpoint` v`0.2.0`（行 schema 1.0.0）；最终运行 `checkpoint_reused_verified_count=33`、`checkpoint_written_verified_count=0`、`checkpoint_rejected_count=0`、`checkpoint_files_verified_count=33`（首次冷扫描写出的 33 个检查点均经完整指纹与状态/收敛校验后复用；3 组失败不写检查点、重新求解并精确记录失败） |

- 3 组数值失败均保留显式 `error`、`failure_event=HipimsPeriodicSolveError`、`failure_period_index` 与 `classification=numerical_failure`，未生成/未标记收敛检查点（`checkpoint_status=not_written_failed`）；收敛失败的周期无最终密集证据，精确残差/周期指标即为失败证据。
- Cu 锚点验收口径：若没有 `stable_maintained` Cu 有效域锚点，则每个收敛 Cu 工况必须保留密集早段 bulk Te/有效性/供给字段；本运行满足该口径且未降低阈值（`no_threshold_relaxation=true`）。Cu 结果只列数值收敛/有效域外证据，不冒充有效域稳定锚点。

## 6. WP5 检查点完整指纹

- 指纹 schema `pvdplasmatwin_checkpoint_fingerprint` v`1.0.0`，审计结果 `ok=true`：同模型摘要确定性一致；参数、扩展开关、波形、额外角色元数据任一变化均改变摘要；数据集实际文件字节变化改变摘要；无指纹 legacy、篡改摘要、陈旧指纹（当前参数不匹配）全部拒绝（stale 错误：`mismatch in: params`）。
- 模型指纹摘要（审计模型）：`8240bb0114103e881b9c1b94b04475cf6bbef66a282165b1480fc8867527c2f3`。
- WP4 检查点审计：schema `pvdplasmatwin_phase16a_operating_checkpoint` v`0.2.0`；最终运行 `written_verified_count=0`、`reused_verified_count=33`、`rejected_count=0`、`files_verified_count=33`，与 33 个完成工况一致（详见 `wp5_checkpoint_fingerprint_audit.json` 的 `wp4_checkpoint_audit_summary`）；所有完成检查点均通过完整指纹与状态/收敛阈值校验，3 组失败未写检查点。

## 7. WP6 数据分层补充与阻塞边界

- 公开理论层：Ali & Stone (2008) BEB Ar(3P2) 逐级电离截面（`ar_star_stepwise_beb_v0.1`，`source_class=theoretical`、`redistributable=true`、阈值 4.2113 eV、Te 有效域 0.05–5 eV），Maxwell 积分速率表 0.1/0.2/0.5/1/1.5/2/3/5 eV 写入 `wp6_ar_star_beb_maxwellian_rates.csv`：1 eV=1.3644203233e-15、2 eV=1.6053776919e-14、5 eV=8.1589067109e-14 m³/s；显式非 evaluated/实验数据，不生成 Ar* 猝灭速率。
- 本地受限层（仅 gitignored `data_local/phase16a/data_supplement/`，公开仅摘要/哈希）：Bogaerts 1998 Table 1 Cu 有效能级 6–8 方案 3 个能级（能量 5.2/5.35/6.17 eV，仅能量/权重，无跃迁速率）；OPEN-ADAS Al I ADF04 本地资产清单哈希核对通过：总 294 能级、14 个束缚能级、24 个基态项跃迁、文件 40418 行，阈值 3.4309 eV、参考能损 4.0951 eV，状态 `EVALUATED_RESOLVED_SOURCE_AVAILABLE_LOCALLY_LUMPED_IN_PRODUCTION`。
- 显式 BLOCKED：evaluated Ar* 猝灭/Penning/逐级数据、Cu 高激发态完整跃迁速率、Al 分辨能级完整网络均无本地可获取许可机器可读数据；生产模型保持显式有效/未标定参数，不伪造速率/来源；理论层、本地可用层、阻塞层严格分离（`all_layers_separated=true`）。

## 8. WP7 B 线只读交接

- 产物：`results/phase16a/interop/phase16a_periodic_state_handoff.json`（schema `pvdplasmatwin_phase16a_periodic_state_handoff` v`0.1.0`，`handoff_id=phase16a-wp1-integrated-al-anchor`，来源 WP1 `all` 配置），SHA-256 `50ada8cf1c26a8820202d4ddf064160db0fbf22b1bd451a90be3b7357fe98716`（102901 bytes，LF 规范换行），校验 `ok=true`、`failures=[]`。
- 内容：完整周期时间网格 31 点（0..1 ms）、16 维状态（含扩展切片与最终状态）、14 组派生字段（ground Ar、gas_density/gas_temperature/gas_internal_energy/gas_energy_balance_residual、ar_star_density、electron_groups `model=two_group_effective`、species/species_totals、resolved Cu level_populations 仅显式 Cu 能级；本 Al 锚点 `level_populations_m3=null`）、闭合/可信度指标（数值周期收敛与主电流相位电流维持为 true；`within_rates_validity_full_period=false`、`within_published_rates_validity_full_period=false`、`credible_for_full_period_published_fit_scope=false`、`physical_validity_status=rate_extrapolation_main_current_phase`）与完整模型指纹 `fingerprint_sha256=8b041f49a4bda7e01430f25612948d0e609cbbfe60e4d772c05fa2bc12de6e96`。
- 语义守卫：`device_validation_eligible=false`、`published_fit_scope_claimed=false`、`ar_star_is_effective_lumped=true`、`ar_star_allowed_in_level_populations=false`、`plasma_state_v01_schema_unchanged=true`、`b_line_ui_modified_by_phase16a=false`；`target_consumer_contract=PlasmaState v0.2 additive fields (read-only negotiation)`；`has_gas_extension/has_ar_star_extension/has_two_group_extension` 全 true。协商说明见 [docs/interop/phase16a_b_line_handoff.md](interop/phase16a_b_line_handoff.md)。
- 未修改 B 线应用界面 `src/pvdplasmatwin/app/unified_workbench.py`，未修改 ArSpecTwin，无 ArSpecTwin 运行期导入/依赖。

## 9. 验收对照与局限

- 已达成：六配置完整周期收敛与守恒（含启用气体和 Ar* 的 `gas_ar_star` 与全扩展 `all`）；动态气体独立能量账本；Ar*/Penning 与双群耦合前后对照；真实 Cu Case I 1.0× 目标电流定量耗尽归因（模型范围，库存归一化全周期闭合）；双群热电子严格边界与群分辨速率主网络反馈；内容寻址检查点完整模型/波形/配置/数据哈希/版本指纹；36 工况扩展扫描 33 完成/3 精确失败与 17 组 Cu 密集有效域外证据；数据分层与阻塞边界；B 线只读周期状态交接。
- 未达成/阻塞：严格 `published_fit` 全周期 Cu 解与器件级验证仍 BLOCKED；evaluated Ar*/Cu 高激发态/Al 分辨数据缺口 BLOCKED；动态气体/Ar*/双群有效参数未标定；36 工况扫描未获得有效域内 Cu 稳定锚点（17 组 Cu 全部 `out_of_validity_domain`，最低 bulk 主相位 Te 0.313–0.368 eV <1 eV，1 组数值失败），原阈值与参数未调整；`two_group`/`all` 热群峰值 6.764/6.664 eV > 5 eV，速率有效域外及 published-fit 全周期可信度已如实为 false；不修改 B 线应用界面与 ArSpecTwin，不合并 PR。

## 10. 工程质量记录

- `.venv/Scripts/python.exe -m pytest -o addopts="" -q` → **316 passed, 8 warnings**（116.09 s；8 warnings 为既有外部数据 RateIntegrationWarning）
- `.venv/Scripts/python.exe -m pytest -q tests/test_phase16a_physics.py` → **9 passed**
- `.venv/Scripts/python.exe -m ruff check src tests scripts` → All checks passed
- `.venv/Scripts/python.exe -m compileall -q src tests scripts` → OK
- `.venv/Scripts/python.exe scripts/run_phase16a_validation.py --require-local-data`（完整本地模式，最终证据运行）→ exit 0，gate `PARTIAL_PASS_MODEL_SCOPE_WITH_EXPLICIT_BLOCKED_DATA_AND_DEVICE_GAPS`，14 检查 = 12 PASS / 0 FAIL / 2 BLOCKED（`P16A-WP2-PUBLISHED-FIT-DEVICE-BOUNDARY-01`、`P16A-WP6-EVALUATED-DATA-GAPS-01`），总耗时 702.8 s；WP4 扫描 115.4 s；WP7 交接产物 SHA-256 `50ada8cf1c26a8820202d4ddf064160db0fbf22b1bd451a90be3b7357fe98716`（102901 bytes，LF 规范换行），`wp7_b_line_handoff_summary.json` 的预览字段与产物一致（31 时间点、16 状态、`target_consumer_contract` 正确）。
- `.venv/Scripts/python.exe scripts/run_phase16a_validation.py --interface-only` → exit 0，gate `PARTIAL_PASS_WITH_EXPLICIT_BLOCKED_DATA_GAPS`，4 检查 = 3 PASS / 1 BLOCKED（`P16A-WP6-EVALUATED-DATA-GAPS-01`），`phase16a_interface_only_summary.json` 已保留，full-run 表格由备份恢复。
- 公开证据局部绝对路径扫描（盘符绝对路径、`/d/Dev`、用户目录）→ 0 命中；`evidence_hashes.csv` 11 项路径/字节数/SHA-256 全部与 `results/phase16a/` 实际文件核对一致。
- B 线应用界面 `src/pvdplasmatwin/app/unified_workbench.py` diff 为空；ArSpecTwin 未修改且新模块无 ArSpecTwin 导入/依赖；`data_local/phase16a/`（检查点、WP2 累加器、WP6 本地资产清单）保持 gitignored，未进入公开证据。
