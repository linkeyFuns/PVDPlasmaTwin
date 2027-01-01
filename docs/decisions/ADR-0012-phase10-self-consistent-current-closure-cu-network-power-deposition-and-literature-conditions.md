# ADR-0012: Self-consistent current closure, reduced Cu collision network, two-channel power deposition, solver stability and literature-condition comparison (Phase 10)

日期：2026-12-31。状态：已采纳。

## 背景

Phase 9 审查指出：

1. IRM 无条件以输入电流计算靶面损失 `R_t = I/[e V_IR (1+γ)]`，低密度/强冷却下持续抽取等离子体，可能直接造成 Cu-HiPIMS 方程奇异/积分失败；
2. Cu 碰撞网络缺 Freund 1990 实测电离、Zatsarinny 2010 低激发态、Bogaerts 1998 反应网络、Gudmundsson 2022 激发公式/完整 IRM；ADF04 7 能级集总激发过强；
3. 功率沉积用固定 `η_see/η_other`，未区分高能二次电子与体电子作用，且无简化模型对照；
4. 求解器缺真实连续延拓、事件检测、失败前状态保存与非物理工况识别；
5. 缺实际文献条件/几何/波形对照（此前只有代理案例）；
6. Ar* 理论电离已接入但仍归入缺失项，应拆分电离与猝灭需求；
7. Gudmundsson 2022 对 Cu⁺→Cu SEE 采用≈0 近似，需作为显式对照方案。

## 决策

1. **电流闭合**
   - `IrmParameters.current_closure` 新增 `"imposed"`（默认，保持 Phase 1–9 回归）与 `"bohm_limited"`。
   - `bohm_limited`：`I_supply = e A_t (1+γ_eff) h_t (n_iA,IR u_bA + n_iM,IR u_bM)`，`I_eff = min(I_input, I_supply)`；所有靶损失、电学项、功率和 ODE 累计量使用 `I_eff`；逐时刻/汇总记录 `input/effective/supply current`、`current_maintenance_ratio`、`current_limited`、活动时间受限比例、`current_maintained_full_waveform`。
   - 电流受限/熄灭不冒充成功维持放电；默认仍为 imposed 以免破坏历史数值基准。

2. **Cu 约化碰撞网络**
   - 本地摄取 Gudmundsson 2022 Table 1 冷电子速率（R10–R12 低激发、R20 Freund 测量拟合基态电离、R21–R23 逐级电离、R19 混合等）成标准 `RateDataset`（`ar_metal_cu_gudmundsson2022_reduced`，`source_class=literature`，`redistributable=false`）；Bogaerts 1998 Table 1 能级方案与重粒子速率保存在网络元数据；原 ADF04 数据集保留用于对照。
   - 新增 `data/cu_network.py`：拟合求值、Eq.(3)/(4) 截面独立 Maxwell 积分、表格构造、四能级 Cu(QSS) 亚稳态/能损诊断；验证 Eq.(3) 与 Table 1 R10/R11 Te≥2 eV 差 `<0.5%`，Eq.(4) 与 R12 差 12–76% 显式记录。
   - APS Freund 1990、Zatsarinny 2010 原始 PDF（HTTP 401/订阅墙）与 Shorifuddoza 2021（Cloudflare）未获取，不伪造；Cu 弹性动量转移缺失、10 态 IRM 不动态耦合亚稳态，显式标为缺口。

3. **功率沉积**
   - `IrmParameters.power_deposition_model` 新增 `"simplified"`（默认）与 `"two_channel"`。
   - `two_channel` 显式分离：高能二次电子通道带 `fast_secondary_recapture_fraction` 与 `fast_secondary_bulk_fraction`（IR/bulk 路由）；其余外电源功率经 `η_other` 与 `other_heating_ir_fraction` 分配；保留 `P_abs≤P_elec`、`P_IR+P_bulk=P_abs` 恒等式及新诊断字段。
   - 所有效率/路由参数仍为有效、未标定闭合并登记 `no_reliable_data`；Cu Case I 敏感性（η_other=0.1/0.25/two_channel）证明其影响巨大，不把单组参数当预测真值。

4. **数值稳定性**
   - `_integrate_one_period` 增加电子密度下限（1e8 m⁻³）与电子温度极端下限（5e-3 eV）终态事件，并在积分前检查初态；`HipimsPeriodicSolveError` 携带 `last_state/last_time_s/period_index/event/period_rows/period_closure`，`failure_snapshot()/save_failure_snapshot()` 可保存。
   - 新增 `solve_periodic_hipims_continuation`：参数连续延拓、状态携带、失败步长减半并记录前失败状态，只有到达目标参数才 `converged=True`。
   - summary 增加电流维持、最小密度、速率有效域与非物理标志。

5. **文献工况对照（取代新代理）**
   - 新增公开 manifest `ar_al_cu_literature_hipims_benchmarks_v0.3.json`，记录 Raadu 2011 Al 参考放电与 Gudmundsson 2022 Cu Case I 的论文条件、Table 4/正文几何、局部数字化波形哈希、模型映射假设与文献对照目标；波形数组因源论文/图线版权保存在本地 `data_local/`。
   - Al：实际几何/条件/Fig.4(a) 数字化波形单脉冲；报告现代模型峰值 Te/ne 高于文献（不匹配），压力 0.5 Pa 为未解析假设，不声称复现。
   - Cu：实际几何/条件/Fig.2(a) 数字化波形单脉冲；简化 η_other=0.1 bohm_limited 脉冲相对照落在报告 Te/ne/Cu⁺ 主导范围；全 560 Hz 周期 bohm_limited 解收敛但为电流饥饿/低 Te 且超出速率有效域，显式标记非维持放电。
   - Cu⁺→Cu SEE≈0 作为显式 `self_see_yield_ratio=0` 对照目标（Gudmundsson 2022/Anders 2008），仅适用于 Cu⁺ 主导，不静默替换 Ar⁺ 实验锚点。

6. **数据需求拆分与状态**
   - `DATA-AR-STEPWISE` 拆为 `DATA-AR-STEPWISE-IONIZATION`（theoretically_supplemented，BEB 理论）与 `DATA-AR-QUENCHING`（no_reliable_data）；共 28 项，保留 phase7/8 历史与 status_history；Phase 7 acquired_callable 保持 9；更新 Cu 电离/激发/SEE、波形、文献基准、加热拆分及证据。
   - 更新 registry/验证脚本/测试/UI 动态统计；公开 `local_physical_sources` 加入新本地源元数据、哈希与 `access_blocked_sources`。

## 后果

- 默认 `imposed` 与简化功率模型保持 Phase 1–9 回归；`bohm_limited`/`two_channel` 为显式可选闭合，用于自洽诊断与敏感性对照。
- Cu 约化数据集把 ε_c(3 eV) 从 175.8 eV 降到 33.6 eV，使先前失败的 Cu-HiPIMS 代理工况可收敛，但全周期电流维持/文献匹配仍受后辉/壁损失/能量闭合限制，需后续阶段处理。
- 器件级物理验证仍 BLOCKED；文献工况对照、数字化波形、本地受限 Cu 网络数据均不得宣称为装置验证或参数标定。
