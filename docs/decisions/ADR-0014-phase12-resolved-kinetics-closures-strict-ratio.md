# ADR-0014: Phase 12 可用磁控溅射物理模型收敛（WP0–WP5）

日期：2027-01-02。状态：已采纳。

## 背景

Phase 11 交付后，模型虽可运行，但存在审查指出的四类问题：Cu 亚稳态绝对布居不守恒、功率单位混用、Cu⁺/Ar⁺ 验收口径不一致，以及缺少反耦合金属能级/弹性/重粒子过程、低温余辉有效域分析与完整周期可信算例。Phase 12 以 37c42b4 为基线，在保持 Ar–Al/Cu、DCMS/HiPIMS 主线和不修改 ArSpecTwin 的前提下推进物理闭合。

## 决策

1. **WP0 审查整改**
   - Cu 动力学绝对布居改为总 Cu 核密度分数 `[2S, 2D5/2, 2D3/2, 2P, Cu+]`，严格 `sum(f)=1`；离线周期动力学中基态动态变化，不再将基态当无限 reservoir。
   - 修正 Cu 电子能损功率单位：返回绝对功率密度 `electron_energy_loss_rate_W_m3 = e * n_Cu * L_eV`（W/m³）；旧的 per-ground 别名显式乘基本电荷。
   - 新增 v0.5 文献协议 manifest 与 `literature_validation.py`：将 `Cu_plus_over_Ar_plus_ratio` 列为显式派生必评观测量（`n_Cu+/n_Ar+ = metal_ion_fraction*ne/ar_plus_density`）；非法/冲突/非有限样本返回 `NOT_MATCHED`，协议窗口畸形直接抛错；v0.4 历史证据保留不变。

2. **WP1 碰撞网络与低温有效域**
   - 新增公开理论模型 `collision_models.py`：对 Cu/Al 电子弹性动量转移使用屏蔽库仑势一阶 Born 近似（Thomas–Fermi 屏蔽长度），显式标注 `source_class=theoretical`、适用限制和“不可作为 evaluated 数据或文献基准”。
   - 新增 `cu_kinetics.py`：保守 Cu 五态动力学（基态、2D5/2、2D3/2、2P、Cu+），包含电子激发/混合/超弹性退激发、2P 辐射衰变、基态/逐级电离、可选 Ar+ 电荷转移与 Ar* Penning；电子能损只计一次（激发-超弹性+混合+电离阈值），分母明确为全部电子碰撞 Cu 电离（排除重粒子电离）。
   - 按 Gudmundsson 2022 Fig.1 基态 Maxwellian 定义建立 `audit_cu_energy_loss_fig1`，在 Te=1/2/3/5 eV 对比约 670/87/48/30 eV；不拟合参考曲线，显式输出 −11.9%/−25.1%/−30.0%/−32.8% 残差并归因于缺失的高激发态（4P/4D/4F、5s、5p/4d，Bogaerts Fig.2）和本地不可得的 Shorifuddoza 弹性数据。
   - 低温余辉审计：将 Table 1 fit 外推与 ALADDIN Cu I 电离截面 Maxwell 积分在 0.013–3 eV 对比；低 Te 下两者均指数极小，不把外推当作有效数据。

3. **WP2 关键物理闭合**
   - IRM 靶面物种损失、溅射产额与 SEE 金属份额改为 `n_i * u_b` Bohm 粒子通量加权，而非简单密度占比。
   - 新增 `current_closure="predicted"`：活性波形样本 `I_eff = I_Bohm_supply`；`imposed`/`bohm_limited` 保持并保留原维持判据。
   - 新增 `metal_level_model="resolved_cu"`：IRM 状态扩展为 14 态（IR/bulk 各动态耦合 2D5/2、2D3/2，2P 因 ~7 ns 辐射寿命采用 QSS 代数耦合），Cu+ 由基态/2D/2P 电子电离与 Ar+ 电荷转移产生，避免金属集总激发重复计能；2P/CT 均回写基态、亚稳态、Ar 与 Cu+ 平衡。
   - 新增可选理论金属弹性能量损失项（默认关闭保持回归；Phase 12 算例显式开启）。
   - 金属总库存 `global_totals` 包含分辨亚稳态；周期求解器状态维度/收敛度规范化支持 14 态；对痕量激发态相对本地金属库存设 `1e-12` 收敛下限，避免衰减到 1e-30 的迹量主导 log 变化（基态 10 态路径不变）。
   - 新增诊断：余辉壁/非弹性/弹性能量损失预算、Ar 补充/稀化积分；不调整密度/Te 下限或加热系数。
   - 独立复审整改：2P QSS 仅作代数中间态，不计入追踪库存/bulk 损失汇；`diagnostics` 金属平衡计入 f[10:14]；14 态导出在 provenance 保留时间分辨 2D/2P 布居；Phase 13 WP0 按 PlasmaState v0.1 规范将 Cu 物种密度改为基态 Cu(2S1/2)；IRM/离线 `cu_kinetics` 退激发统一用 Table 1 R13/R17/R18 fits；受限 Cu 波形派生态/ArSpec 请求仅存 `data_local/phase12/`。

4. **WP3 文献与周期收敛**
   - 建立同几何/同波形对照序列：S0 快速混合单区极限 → S1 两区输运 → S2 通量加权+理论弹性/分辨 Cu 能级，量化几何映射与动力学/过程误差。
   - 真实 Cu Case I 560 Hz bohm_limited 周期收敛（23 周期）：峰值输入 20.59 A、Bohm 供给 4.61 A，主相位/全周期可信 false，状态 `current_supply_limited`；余辉最低 Te≈0.0128 eV，最大 Ar 耗尽 0.992，余辉能量损失中非弹性 ≈0.779、壁 ≈0.210、弹性 ≈0.012，电子损失仍以壁损失为主。
   - 0.15× 电流缩放模型范围算例：lumped 主相位可信、全周期 false；resolved_cu 27 周期收敛（final_rtol=1e-6），峰值 Te≈3.947 eV、min Te≈0.01292 eV、peak ne≈1.009e19、peak 2D5/2D3≈5.831e18/3.119e18 m⁻³，published-fit 主相位可信 true、全周期 false（严格 Cu fit 1–7 eV / 组合 1–5 eV 未通过）。
   - 显式低温截面扩展（`low_te_collision_model="cross_section_extension"`，floor 0.01 eV）：Ar IEEJ 截面积分 + Cu ALADDIN 电离积分 + Eq.(3)/(4) 激发积分 + 阈值缩放 Cu* 电离 + 以 Te=1 eV 为锚点的精细结构阶跃混合 + 详细平衡退激发；0.15× resolved 29 周期收敛（closure 4.61e-6、energy imbalance 5.33e-8），peak Te≈3.953 eV、min Te≈0.01644 eV、peak 2D5/2D3≈5.828e18/3.121e18 m⁻³，`credible_for_full_period_analysis=True` 且 `credible_for_full_period_published_fit_scope=False`；published-fit 有效域与真实 Case I 全周期可信保持 false，不混淆两套口径。
   - 严格 v0.5 Al/Cu 同时间对照均 `NOT_MATCHED`：Cu 派生 Cu+/Ar+ 计分后 ratio 也失败；不混用定义、不以峰值代替同时间。
   - predicted 模式在理想电压+Bohm 自由运行（无外电路阻抗/限流）下对 Case I 不稳定/发散，作为明确闭合局限报告；稳定闭合仍用波形约束 bohm_limited。未伪造整周期可信 PASS。

5. **WP4–WP5 状态到 OES 与验收**
   - 固定三案例（纯 Ar 基准、Ar–Al DCMS、Ar–Cu HiPIMS Case I）导出带时间/分区、Te、ne、价态密度（PlasmaState v0.1 物种）、适用域与不确定性的状态文件；生成 ArSpec CR 请求文件并校验；输出时间轨迹示例图。
   - ArSpecTwin 消费端探测：公开源码无 `arspec_cr_request` reader，CLI 无固定各价态布居约束；未修改 ArSpecTwin、未强制用封闭 CR 重求价态，明确记录消费端阻塞并保留原状态。
   - 双容差/输出时间网格 BDF 周期收敛对照、独立守恒检查、证据 SHA-256 哈希与未闭合项清单。

## 后果

- 正向：WP0 三个问题有回归测试；Cu 能级/电荷交换/理论弹性进入主模型可选闭合；单区/两区/分辨能级对照和余辉能量/气体预算可复算；三案例 PlasmaState 与 ArSpec 请求可作为 OES 后续研究输入。
- 负向/未达成：严格 published-fit 全周期物理可信算例仍未建立（真实 Case I 供流不足，余辉 Te 远低于 Cu fit 1 eV；0.15× resolved published-fit 仅主相位可信）；显式低温截面扩展模型范围下 0.15× resolved 全周期可信（含精细结构阶跃混合/理论弹性等模型假设，published-fit scope 仍 false）；Al/Cu 严格 v0.5 文献对照 NOT_MATCHED；predicted 模式缺外电路模型不稳定；缺失高激发态/Shorifuddoza 弹性/Ar* 猝灭/Al 分辨碰撞/ArSpecTwin 固定布居约束仍阻塞。
- 设备级物理验证继续 BLOCKED；所有证据属模块/数值/模型范围。
