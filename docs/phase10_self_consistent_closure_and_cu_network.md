# Phase 10：自洽放电电流闭合、Cu 约化碰撞网络、两通道功率沉积与文献工况对照

更新：2026-12-31。相关：[validation_phase10.md](validation_phase10.md)、[results/phase10_report.md](../results/phase10_report.md)、[ADR-0012](decisions/ADR-0012-phase10-self-consistent-current-closure-cu-network-power-deposition-and-literature-conditions.md)、[THIRD_PARTY_DATA.md](../THIRD_PARTY_DATA.md)。

> **范围声明**：本轮完成 Phase 9 审查指出的结构性放电闭合、Cu 约化反应网络与功率沉积模型整改，并完成求解器事件检测/失败快照/真实连续延拓和两套文献工况对照。**器件级/实验物理验证仍 BLOCKED**；文献工况对照使用开放论文的真实几何/条件和数字化图线波形，但仍包含显式未解析参数与模型映射假设，不构成完整装置复现或参数标定。

## 1. 放电电流闭合（`current_closure="imposed" | "bohm_limited"`）

Phase 9 的 IRM 无条件用输入电流 `I(t)` 计算靶面离子损失：

`R_t = I(t) / [e V_IR (1 + γ)]`

在低等离子体密度或高 Cu 激发冷却下，该强制损失远大于电离供给，导致等离子体被外部电流“抽空”、方程刚性/奇异及积分失败。

Phase 10 增加可选的 **Bohm 供给限制闭合**（默认仍为 `imposed`，保留 Phase 1–9 数值回归）：

- 靶面最大离子供给电流（以体积平均 IR 离子密度和 Bohm 速度估计）：
  `I_supply = e A_t (1 + γ_eff) h_t (n_iA,IR u_B,Ar + n_iM,IR u_B,Cu)`
- 有效靶电流：
  `I_eff = min(I_input, max(I_supply, 0))`（`bohm_limited`）；`I_eff = I_input`（`imposed`）
- 所有电学项、靶损失、功率拆分和 ODE 累计量均使用 `I_eff`；逐时刻诊断记录 `input_current_A`、`effective_current_A`、`bohm_supply_current_A`、`current_maintenance_ratio = I_supply / I_input`、`current_limited`。
- 周期解 summary 记录 `current_closure`、`peak_input_current_A`、`peak_effective_current_A`、`peak_bohm_supply_current_A`、`current_limited_any`、`current_limited_fraction_during_active_current`、`mean/min_current_maintenance_ratio_during_active_current`、`current_maintained_full_waveform`。
- 当前受限（`current_limited=True`）不再被静默当成维持放电；验证脚本将其与低密度/熄灭/非物理事件一并记录。

实测（Phase 10 验证，10 A / −600 V / 低密度初始态）：imposed 下 `I_eff=10 A`、`R_t=5.90×10²² m⁻³s⁻¹`、Bohm 供给约 `1.32 A`；`bohm_limited` 下 `I_eff=I_supply≈1.32 A`、`R_t` 降至约 `6.88×10²¹ m⁻³s⁻¹`，且若持续受限会导致等离子体衰减/熄灭，并触发非物理事件快照。**这说明低密度下“电流不可维持”是必须显式识别的工况，而不是用更强求解器掩盖的数值问题。**

## 2. Cu 约化碰撞网络与独立数据校验

### 2.1 来源与本地数据

- **Gudmundsson et al. 2022**（Surf. Coat. Technol. 442, 128189, DOI `10.1016/j.surfcoat.2022.128189`，CC BY-NC-ND 4.0）：获取开放全文 PDF，解析 Table 1 Cu 冷电子速率公式及 Eq.(2)–(4)、Cu+→Cu SEE≈0 说明和 Case I/II/III 工况/Table 4 几何。PDF/提取 JSON 仅保存于 gitignored `data_local/sources/gudmundsson2022_cu_irm/`；公开仓库仅保留引用、哈希、公式代码和来源元数据。
- **Bogaerts, Gijbels & Carman 1998**（Spectrochim. Acta B 53, 1679–1703）：本地保存 PDF 并提取 Table 1 的 8 个 Cu 原子有效能级、7 个 Cu⁺ 能级 + Cu²⁺ 的能级/统计权重方案。本地 PDF/JSON 不入库。
- **Freund et al. 1990**（DOI `10.1103/PhysRevA.41.3575`）：APS 全文 PDF 返回 HTTP 401（订阅墙），未获取原始表格；**没有伪造**。Cu 基态电离改用 Gudmundsson 2022 Table 1 R20 拟合（该拟合明确基于 Freund 1990 实测截面），与现有 NIFS ALADDIN LOTZ 评估对照（Te=3 eV：`6.15×10⁻¹⁵` vs `5.09×10⁻¹⁵ m³/s`）。
- **Zatsarinny et al. 2010**（DOI `10.1103/PhysRevA.81.062705`）：APS 全文订阅墙、Flinders 仓库无全文；未获取原始截面。低激发态采用 Gudmundsson 2022 Eq.(3) 公式（论文声明与 Zatsarinny 等一致），并用 Eq.(3) 独立积分 Maxwell 速率与 Table 1 R10/R11 拟合交叉校验（Te≥2 eV 最大相对差 `<0.5%`；Te=1 eV 位于 1–7 eV 拟合边界外，约 9–10%）。Eq.(4) 2P 公式与 Table 1 R12 拟合差约 12–76%，已显式记录，不伪称完全一致。
- **Shorifuddoza et al. 2021**（Cu 弹性散射，DOI `10.1002/qua.26460`）：开放 preprint 下载被 Cloudflare 拦截；未获取原始弹性散射表，**Cu 弹性动量转移能量损失仍缺失并显式标注**。

### 2.2 已接入过程（`ar_metal_cu_gudmundsson2022_reduced`，本地受限）

冷电子 Maxwell 直接表（Te 网格 0.05–15 eV；拟合有效区间 1–7 eV，超出范围外推并由 validity 标注）：

- 低激发通道：`2D5/2`（1.39 eV，R10）、`2D3/2`（1.64 eV，R11）、`2P` 合并（3.79/3.81 eV，R12；阈值能量损失按 f=0.22/0.44 加权为 3.8033 eV）。
- 合并低激发 `cu_excitation_lumped`：R10+R11+R12 速率之和，能量损失为速率加权有效损失。
- 基态电离 `cu_ionization`：R20（Freund 1990 测量拟合，阈值 7.726 eV）。
- 亚稳态/2P 逐级电离通道：`cu_stepwise_ionization_2d5_2`、`cu_stepwise_ionization_2d3_2`、`cu_stepwise_ionization_2p` 及合并表 `cu_stepwise_ionization_lumped`（R21–R23）。
- 重粒子过程（Ar⁺+Cu 电荷转移 R25、Ar*+Cu Penning R26/R27）和辐射跃迁 A 值保存在本地网络元数据；10 态 IRM 不直接调用。
- 新增 `src/pvdplasmatwin/data/cu_network.py`：公式拟合求值、Eq.(3)/(4) 截面与 Maxwell 积分、Table 1→RateProcess 表构造、四能级中性 Cu 准稳态（QSS）亚稳态/能损诊断（不含弹性；非 10 态动态亚稳态耦合）。

关键物理结果（Te=3 eV）：

| 量 | ADF04 旧 Cu 数据集 | Gudmundsson 约化网络 |
|---|---:|---:|
| k_iz (m³/s) | 5.09×10⁻¹⁵ | 6.15×10⁻¹⁵ |
| k_exc,lumped (m³/s) | 2.39×10⁻¹³ | 5.11×10⁻¹⁴ |
| ε_c (eV) | 175.8 | 33.6（仅基态+低激发合并） |
| QSS 逐级电离诊断 ε per e-impact ionization | — | 16.2（含亚稳态分数 2D5≈0.69、2D3≈0.42；能量单位 eV，非 10 态 IRM 闭合） |

仅将 Cu 激发由 ADF04 过强 7 能级集总表替换为 Gudmundsson Table 1 低能级网络后，先前 12 周期失败的 Cu-HiPIMS 代理工况在 imposed 模式下 44 周期收敛（峰值 Te_IR≈3.36 eV、ne_IR≈1.17×10¹⁸ m⁻³），证明 Phase 9 诊断的强冷却是主要瓶颈之一；但该收敛仍不满足电流维持（平均 `I_supply/I_input≈0.16`），因此不能当作自洽放电验证。

## 3. 两通道功率沉积模型（保留简化模型对照）

`IrmParameters.power_deposition_model`：

- `"simplified"`（默认，Phase 1–9 回归）：`P_see_e = η_see P_see_sheath_ext` 全部进入 IR 电子；`P_other_e = η_other (P_elec − P_see_sheath_ext)` 按 `other_heating_ir_fraction` 分到 IR/bulk。
- `"two_channel"`：显式区分高能二次电子通道与体/热电子通道：
  - `P_fast_available = (1 − r_recap) η_see P_see_sheath_ext`
  - 高能二次电子热化部分按 `fast_secondary_bulk_fraction` 分成 IR/bulk；`r_recap` 为二次电子回捕/损失比例。
  - 其余外电源功率 `P_elec − P_see_sheath_ext` 经 `η_other` 热化后按 `other_heating_ir_fraction` 分到 IR/bulk。
  - 恒等式 `P_abs = P_fast_available + P_other_e ≤ P_elec`、`P_IR + P_bulk = P_abs` 严格保持；诊断新增 `fast_secondary_recapture_power_W`、`fast_secondary_ir/bulk_power_W`、`ir/bulk_thermal_heating_power_W`。
- **参数物理边界**：`η_see`、`η_other`、`r_recap`、`fast_secondary_bulk_fraction` 仍是有效/可校准闭合参数（CLOSURE-HEATING-SPLIT 仍登记为 `no_reliable_data`），不冒充文献常数。Cu Case I 敏感性：`simplified η_other=0.1` 单脉冲得 Te≈5.26 eV、ne≈1.12×10¹⁹ m⁻³（与 literature 4.3–6.8 eV、~10¹⁹ 相符）；`η_other=0.25` 升至 ne≈7.4×10¹⁹；`two_channel(η_other=0.5, r_recap=0.5, fast_bulk=0.5)` 升至 Te≈16 eV、ne≈1.65×10²⁰。因此模型对功率分配极敏感，必须显式做敏感性对照而不是只选收敛参数。

## 4. 数值求解稳定性整改

- **事件检测**：`_integrate_one_period` 对 log 态集成增加终态事件：
  - 电子密度下限 `NONPHYSICAL_MIN_ELECTRON_DENSITY_M3 = 1e8 m⁻³`
  - 电子温度下限 `NONPHYSICAL_MIN_ELECTRON_TEMPERATURE_EV = 5e-3 eV`（低于速率表有效下限的极端值）
  - 初始态低于阈值在积分前即识别；事件触发时抛出带 `event`、`last_state`、`last_time_s` 的 `HipimsPeriodicSolveError`。
- **失败前状态保存**：异常携带 `last_state`、`period_index`、`period_rows`、`period_closure`；`failure_snapshot()` / `save_failure_snapshot()` 可序列化保存。验证脚本写出 `results/phase10/tables/solver_failure_snapshot.json`。
- **真实连续延拓**：新增 `solve_periodic_hipims_continuation(model_factory, start, target, ...)`：逐步改变参数，用上一步收敛末态作为下一步初态；失败时步长减半并记录前失败状态；返回全部 attempt 记录，只有真正到达目标参数才 `converged=True`。Phase 10 验证对 Cu 激发比例 0→0.5→1.0 续接成功（3/3 attempts），每步记录收敛周期与电流受限指标。
- **非物理工况识别**：除事件外，summary 增加 `min_ne_ir_m3`、`min_ne_bulk_m3`、`within_rates_validity`、`current_maintained_full_waveform`、`nonphysical_condition_detected`；不再把“电流受限/熄灭/速率域外后辉”当成维持放电。

## 5. 文献工况对照（取代 Phase 8/9 合成波形代理对照）

公开 manifest `ar_al_cu_literature_hipims_benchmarks_v0.3.json` 记录两套真实工况的论文条件、几何、数字化来源与未解析模型映射假设；波形数组因源 PDF/图线版权保持 `data_local/` 本地。

### 5.1 Al：Raadu et al. 2011 参考放电

- 实际来源：KTH DiVA green OA PDF；几何 r1=2 cm、r2=7 cm、z1=0.1 cm、z2=3 cm；环带面积 `π(r2²−r1²)=0.014137 m²`、`V_IR=4.241×10⁻⁴ m³`；波形自 Figure 4(a) 彩色曲线数字化（5 µs 采样，0–150 µs，含功率恒等式标定）。
- 未解析/映射假设：论文正文未给出气压，使用 0.5 Pa 显式假设；两区模型 bulk 体积 0.01 m³、bulk 壁面积 0.01 m² 为显式映射假设，不是论文参数。
- 单脉冲（250 µs 窗口，初始 ne=10¹⁶ m⁻³, Te=1 eV）结果：
  - imposed：峰值 Te_IR=16.1 eV、ne_IR=7.52×10¹⁹ m⁻³、峰值金属离子份额 0.58、Ar 最大耗尽 0.999；
  - bohm_limited：峰值 Te_IR=11.06 eV、ne_IR=6.17×10¹⁹ m⁻³、金属离子份额 0.50、耗尽 0.999。
  - 论文 IRM 在电流峰值报告 Te≈5.5 eV（z2 范围 4.9–6.5）、ne≈2.1×10¹⁹、nM+/ne≈0.19、Ar 耗尽 96.5%。
  - **Phase 11.1 严格同时间复核（50 µs，bohm_limited）**：Te=5.254 eV 通过窗口 [4.9,6.5]；ne=7.889×10¹⁸（窗口 [1.93,2.15]×10¹⁹）、金属份额 0.358（窗口 [0.16,0.22]）、Ar 耗尽 0.406（窗口 [0.93,0.98]）均失败；轨迹峰值 Te=11.06 eV/ne=6.17×10¹⁹ 不在同一时刻。`P10-LIT-AL-01` 改判 **FAIL/NOT_MATCHED**，不声称复现成功。原因候选包括缺少 Al 线辐射/更完整冷却通道、气压未解析、两区映射和有效加热参数差异。

### 5.2 Cu：Gudmundsson et al. 2022 Case I

- 实际来源：CC BY-NC-ND 开放 PDF；几何 Table 4（rc1=6 mm, rc2=20 mm, z1=2 mm, z2=28 mm；`V_IR=3.201×10⁻⁵ m³`）；50.8 mm Cu 靶、0.5 Pa、40 µs、560 Hz；Figure 2(a) 实测曲线数字化（0.5 µs 采样；数字化峰值 I≈21.0 A、平台 V≈−576 V，对上报告 20 A/−575 V）。
- 单脉冲（200 µs 窗口，ne₀=10¹⁸, Te₀=4 eV，简化模型 η_other=0.1）：
  - bohm_limited + 实验 Cu Ar⁺ SEE 锚点：轨迹峰值 Te_IR=5.26 eV（约 12 µs）、ne_IR=1.12×10¹⁹ m⁻³、峰值金属离子份额 0.98。**Phase 11.1 严格同时间复核（40 µs）**：Te=1.812 eV（窗口 [3.3,5.3] 失败）、ne=9.289×10¹⁸（窗口 [5.5×10¹⁸,2.2×10¹⁹] 通过）、金属份额 0.980（[0.70,1.0] 通过）、Ar 耗尽 0.995（[0.15,0.40] 失败）。旧“峰值对峰值”匹配（峰值落报告 Te 4.3–6.8 eV/ne~10¹⁹ 范围）不能替代同时间比较；`P10-LIT-CU-01` 改判 **FAIL/NOT_MATCHED**。
  - imposed：峰值 Te=6.45 eV、ne=1.27×10¹⁹。
  - **Cu⁺→Cu SEE≈0 显式对照**（Gudmundsson 2022 采用，源自 Anders 2008）：bohm_limited 下峰值 Te=5.13 eV，但 ne 降至 2.54×10¹⁸ m⁻³；说明 Cu⁺ 主导时该假设显著降低 SEE 加热，需与实验 Ar⁺ 锚点作情景对照，且仅在 Cu⁺ 主导靶流条件适用。实现为显式 `self_see_yield_ratio=0.0` 对比目标，不静默替换默认假设。
  - two_channel（η_other=0.5, r_recap=0.5, fast_bulk=0.5）：峰值 Te=15.98 eV、ne=1.65×10²⁰，明显偏离文献；功率分配参数未标定，不用于拟合。
- **全 560 Hz 周期求解诊断**（Phase 11.1 严格复跑）：bohm_limited + simplified η_other=0.1 在 23 周期收敛，峰值 Te_IR=4.232 eV、最低 0.013 eV、峰值 ne_IR=7.090×10¹⁸ m⁻³、峰值 Bohm 供给 4.633 A（对应输入峰值 20.586 A）、活性时间最小维持比 0.184、电流受限比例 0.909、`current_maintained_full_waveform=false`、`credible_for_full_period_analysis=false`。该周期解是**供流饥饿/余辉低 Te 的收敛状态**，不是文献中的维持放电；Phase 11 余辉诊断显示余辉占周期 97.8%、残留 Te≈0.014 eV、密度保留 0.183、壁损失占电子损失 1.0、余辉电离源/电子损失比约 0.037。后续仍需整改后辉电子加热/磁约束/扩散映射、金属亚稳态反耦合与 Cu 弹性通道。

## 6. 数据管理与 Ar* 需求拆分

`data_requirement_registry_v0.1.json` 由 27 项拆分为 **28 项**：

- 拆分 `DATA-AR-STEPWISE` → `DATA-AR-STEPWISE-IONIZATION`（`theoretically_supplemented`，资产 `ar_star_stepwise_beb_v0.1:ar_star_stepwise_ionization`，source_class=`theoretical`）+ `DATA-AR-QUENCHING`（`no_reliable_data`，仍为显式有效 `star_quench_frequency_per_s` 输入）。
- Phase 7 历史计数：`acquired_callable=9` 保持；`no_reliable_data` 由 10 变 11（两项拆分均保留 Phase 7 历史状态），总 28。
- Phase 10 当前计数：`acquired_callable=8`、`partially_acquired_callable=7`（Al/Cu 激发、Al/Cu SEE、Cu 电离、波形、文献工况）、`theoretically_supplemented=8`、`no_reliable_data=5`、`source_found_license_pending=0`；逐项证据/历史见 registry 与验证 summary。
- 同步更新：数据状态表/CLI/UI 自动读取 registry，无硬编码 27；Phase 7/9 验证脚本兼容新计数；数据页字段 `current_status` 已展示。`local_physical_sources_v0.1.json` 新增 Gudmundsson 2022、Bogaerts 1998、Raadu 2011 本地源元数据/哈希及 `access_blocked_sources`（Freund 1990、Zatsarinny 2010、Shorifuddoza 2021）明确记录访问失败原因。

## 7. 可复现命令

```bash
python scripts/ingest_local_physical_data.py
python scripts/run_phase10_validation.py --require-local-data
python -m pytest -q
```
