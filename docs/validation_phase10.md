# Phase 10 验证与验收（自洽放电闭合、Cu 网络、功率沉积与文献工况）

更新：2026-12-31；**2027-01-01 经 Phase 11.1 严格复核修订**。**总体状态**：电流维持闭合、Cu 约化碰撞网络、两通道功率沉积、事件检测/失败快照/连续延拓的**模块/数值/数据检查 5 项 PASS**；两项文献对照在 v0.4 严格同时间协议下为 **FAIL/NOT_MATCHED**（原 7/7 PASS 口径被取代）；**器件级/实验物理验证仍 BLOCKED**。Cu Case I 560 Hz 周期 bohm_limited 解为供流受限/余辉低 Te 状态；Al Raadu 与 Cu 单脉冲在电流最大时刻均不满足文献窗口；均如实记录、未拟合掩盖。

Gate（本地数据模式）：`FAIL`（5/7 PASS；此前 `PASS_FOR_PHASE10_SELF_CONSISTENT_CLOSURE_AND_LITERATURE_CONDITION_SCOPE_DEVICE_VALIDATION_BLOCKED` 因文献验收过松在 Phase 11.1 被修订）。结果：[results/phase10_report.md](../results/phase10_report.md)、[results/phase10/phase10_validation_summary.json](../results/phase10/phase10_validation_summary.json)。复跑：

```bash
python scripts/ingest_local_physical_data.py
python scripts/run_phase10_validation.py --require-local-data
```

> 严格复核变更（Phase 11.1）：文献验收不再以“完成计算/峰值量级”作为 PASS，而是在数字化波形电流最大时刻（Al 50 µs、Cu 40 µs）同时比较 Te、ne、metal_ion_fraction、argon_depletion_fraction，所有观测量落入显式窗口才 PASS，否则 `FAIL/NOT_MATCHED` 并列出失败观测量（v0.4 协议，见 `ar_al_cu_literature_hipims_benchmarks_v0.4.json`）。Phase 10 自身仍使用既有 v0.3 manifest 作条件/窗口来源，评分改为同时间严格判据。

## 1. 验收检查（本地完整模式 5/7 PASS，2 FAIL）

| ID | 类型 | 内容 | 关键实测 | 判据/证据 |
|---|---|---|---|---|
| P10-CURRENT-01 | 数值物理一致性 | Bohm 供给限制电流闭合、current-limited 标志与非物理事件快照 | 合成校验 10 A 输入：imposed `I_eff=10 A`、`R_t=5.20×10²²`；bohm_limited `I_supply=1.32 A`、`I_eff=1.32 A`、`R_t=6.88×10²¹`、`current_limited=true`；低密度初态触发 `electron_density_floor` 并保存 `last_state` | `HipimsIrmModel.effective_target_current`、`IrmDiagnostics`、`HipimsPeriodicSolveError`/`failure_snapshot`；`current_closure_diagnostics.csv`、`solver_failure_snapshot.json` |
| P10-CU-NETWORK-01 | 独立物理数据/约化网络 | Gudmundsson 2022 Table 1 Cu 低激发/电离/逐级电离 + Eq.(3)/(4) 校验 + QSS/ADF04 对照 | 新数据集 `ar_metal_cu_gudmundsson2022_reduced`（本地受限，source_class=literature）；Te=3 eV：k_iz=6.15×10⁻¹⁵、k_exc,lumped=5.11×10⁻¹⁴ m³/s；ε_c 33.6 eV（ADF04 旧 175.8 eV）；Eq.(3) 与 R10/R11 在 Te≥2 eV 最大差 0.46%，Eq.(4) 与 R12 差至 76%；QSS 亚稳态 2D5=0.69、2D3=0.42（非负）；Cu 弹性/Freund/Zatsarinny 原文不可得记录。Phase 11 将有效域修正为 1–7 eV | `src/pvdplasmatwin/data/cu_network.py`、`data_local/rates/ar_metal_cu_gudmundsson2022_reduced.manifest.json`、`cu_network_energy_loss.csv`、`cu_network_formula_check.csv` |
| P10-SOLVER-01 | 数值求解稳定性 | 真实参数连续延拓（Cu 激发比例 0→1）+ 状态携带 + 失败快照 | 3 次 attempt：0.0/0.5/1.0 全部收敛；末态 peak Te_IR=2.63 eV、peak ne_IR=1.35×10¹⁹ m⁻³、peak Bohm 供给 9.00 A、平均电流维持比 2.03、活动时间电流受限比例 0.861（含低电流边沿）；事件快照存在 | `solve_periodic_hipims_continuation`、`continuation_attempts.csv`、`solver_failure_snapshot.json` |
| P10-POWER-01 | 数值物理一致性/敏感性 | 两通道与简化功率沉积恒等式与 Cu Case I 单脉冲敏感性 | 简化 P_abs=1200 W；two_channel（η_other=0.4, r_recap=0.25, fast_bulk=0.4）P_abs=2525 W、fast IR=315 W/bulk=210 W；所有通道和/恒等式/`0≤P_abs≤P_elec` 成立；Case I 单脉冲敏感性记录（见 `power_deposition_cu_case1.csv`） | `electrical_terms`/`IrmDiagnostics`、`power_deposition_comparison.csv`、`power_deposition_cu_case1.csv` |
| P10-LIT-AL-01 | 文献工况对照 | Raadu 2011 Al 参考放电：实际几何/条件 + Fig.4(a) 数字化波形 + 显式未解析气压/bulk 假设 | **严格同时间（50 µs，bohm_limited）**：Te=5.254 eV（窗口 4.9–6.5，通过）；ne=7.889×10¹⁸（窗口 1.93–2.15×10¹⁹，失败）；金属离子份额 0.358（窗口 0.16–0.22，失败）；Ar 耗尽 0.406（窗口 0.93–0.98，失败）。轨迹峰值 Te=11.06 eV、ne=6.17×10¹⁹（峰值非同一时刻）。`matched_within_literature_range=false`，**FAIL/NOT_MATCHED** | `ar_al_cu_literature_hipims_benchmarks_v0.3.json`、`literature_al_raadu2011.csv` |
| P10-LIT-CU-01 | 文献工况对照/求解诊断 | Gudmundsson 2022 Case I Cu：实际几何/条件 + Fig.2(a) 数字化波形 + 约化 Cu 网络 + Cu+ SEE≈0 对照 + 全周期诊断 | **单脉冲严格同时间（40 µs，simplified η_other=0.1 bohm_limited 实验 SEE）**：Te=1.812 eV（窗口 3.3–5.3，失败）；ne=9.289×10¹⁸（窗口 5.5×10¹⁸–2.2×10¹⁹，通过）；金属份额 0.980（窗口 0.70–1.0，通过）；Ar 耗尽 0.995（窗口 0.15–0.40，失败）；轨迹峰值 Te=5.26 eV 出现在约 12 µs，晚于 40 µs。imposed 同时间 Te=2.364 eV 亦失败；Cu+ SEE≈0 同时间 Te=2.241 eV/ne=1.494×10¹⁸；two_channel 同时间 Te=15.98 eV/ne=1.557×10²⁰。**全 560 Hz 周期 bohm_limited**：23 周期收敛，peak Te=4.23 eV、min 0.013 eV、peak ne=7.09×10¹⁸、peak 供给 4.63 A（输入峰值 20.59 A）、活动受限比例 0.909、`current_maintained_full_waveform=false`、`within_rates_validity=false`。**FAIL/NOT_MATCHED** | `literature_cu_gudmundsson2022.csv`、`literature_cu_periodic_attempt.csv` |
| P10-DATA-01 | 数据治理 | Ar* 拆分、统一状态/历史与文献 manifest | 28 项：`DATA-AR-STEPWISE-IONIZATION` theoretical_supplemented（BEB）、`DATA-AR-QUENCHING` no_reliable_data；前合并 ID 已移除；Phase 7 acquired_callable 保持 9；当前计数 acquired=8, partially=7, theoretical=8, no_reliable=5, source_found=0；公开 v0.3 manifest 存在 | `data_requirement_registry_v0.1.json`、`requirements.py`、`ar_al_cu_literature_hipims_benchmarks_v0.3.json` |

## 2. 验证体制分层

| 体制 | 状态 | 说明 |
|---|---|---|
| 数值与物理一致性 | **PASS** | 电流闭合/受限标志/事件快照、功率通道恒等式、简化回归 |
| Cu 约化碰撞网络/数据模块 | **PASS_LOCAL** | Gudmundsson Table 1 本地摄取、Eq.(3) 交叉验证、ADF04 对照、QSS 诊断；弹性/原文缺失显式记录（有效域在 Phase 11 修正为 1–7 eV） |
| 求解器稳定性 | **PASS_LOCAL** | 事件检测、失败快照、真实连续延拓 0→1 |
| 文献工况对照（同时间严格协议） | **NOT_MATCHED** | Al @ 50 µs 三项失败；Cu @ 40 µs 单脉冲与周期均 Te/Ar 耗尽失败；非器件验证 |
| 全周期自洽维持放电 | **NOT ESTABLISHED** | Cu Case I 560 Hz bohm_limited 周期解供流不足/余辉 Te 低于 1 eV；Al 50 Hz 完整周期未声称复现；Phase 11 余辉/亚稳态/审计进一步量化 |
| 器件级/实验物理验证 | **BLOCKED（未执行）** | 无完整许可的装置几何/原始波形/诊断数据集；无参数标定 |

## 3. 主要局限

1. **原始数据获取受限**：Freund 1990（APS 401）、Zatsarinny 2010（APS 订阅墙/无 OA 副本）、Shorifuddoza 2021（Cloudflare）未获取；不伪造。Cu 基态电离采用 Gudmundsson R20（基于 Freund 测量拟合），低激发采用 Eq.(3) 公式并与 Table 1 拟合核对；**Cu 弹性动量转移能量损失仍缺失**；Phase 11 的动态 Cu 亚稳态周期 ODE 为离线单向诊断，未反耦合 10 态 IRM。
2. **功率沉积参数未标定**：`η_see/η_other/r_recap/fast_secondary_bulk_fraction` 是有效闭合参数；敏感性显示峰值 ne/Te 可大范围变化；不能声称模型已预测/校准。
3. **全周期维持放电未建立**：Cu Case I 560 Hz bohm_limited 周期解峰值 Bohm 供给约 4.63 A（输入峰值约 20.59 A）、90.9% 活性时间受限、余辉 97.8% 且 Te 低于 1 eV；Al 仅单脉冲相且显著偏离文献。这反映两区 IRM 的后辉电子能量/亚稳态/磁约束/壁损失映射不足，而不是求解器问题。
4. **文献同时间不匹配**：v0.4 同时间协议下 Al 在 50 µs 的 ne/金属份额/Ar 耗尽失败，Cu 在 40 µs 的 Te 与 Ar 耗尽失败；峰值对峰值的旧比较掩盖了时间演化偏差。Raadu 气压未在正文给出（用 0.5 Pa 显式假设）；两区 bulk 体积/壁面积/加热分配为显式未标定假设；波形为论文图线数字化，非原始测量文件。
5. **许可边界**：Gudmundsson 2022 为 CC BY-NC-ND（本地受限，公开仓库仅元数据/哈希/代码）；Bogaerts 1998 及 Raadu 2011 PDF/数字化表仅本地；Cu+→Cu SEE≈0 为显式对照选项，仅适用于 Cu⁺ 主导且需与 Ar⁺ 实验锚点并列报告。
6. **Ar* 猝灭仍缺**：拆分后 `DATA-AR-QUENCHING` 仍为 `no_reliable_data`，`star_quench_frequency_per_s` 仍是有效输入；BEB 仅覆盖逐级电离理论截面。

## 4. 回归

提交前须通过全量 `pytest`、`ruff`、`compileall`、wheel build，以及 Phase 1–9 验证脚本；Phase 7/9 数据状态断言已适配 28 项拆分的当前/历史计数（Phase 7 `acquired_callable=9` 保持）。Phase 10 严格复核后两项文献检查为 FAIL 属预期诚实结果，不得回退验收标准或调参伪造 PASS。
