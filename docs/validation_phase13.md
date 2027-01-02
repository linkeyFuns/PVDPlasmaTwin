# Phase 13 验证与验收（多物理放电闭合与 OES 链路）

更新：2027-01-02。基线 PR #7（b23f507），分支 `feat/phase13-multiphysics-closure-and-oes-chain`。**总体状态**：WP0 审查整改、WP1 独立单区 IRM 与电压控制串阻预测电流电路算例、WP2 稀化/输运消融归因、WP3 三级碰撞审计、WP4 162 组参数扫描、WP5 状态→ArSpec 请求均完成；**2 项显式 BLOCKED**：真实 Case I resolved-Cu low-Te 全周期未收敛（第 3 周期非有限）、ArSpecTwin 消费端缺少 `arspec_cr_request` reader 与固定各价态布居约束；WP3 所列动态 Ar* 池/在线 Penning、Cu 高激发态、Al 分辨能级、独立高能电子群未实现，明确记录为缺口，不伪造数据/收敛。器件级验证保持 BLOCKED。

Gate（本地完整模式）：`PARTIAL_PASS_ARSPEC_CONSUMER_AND_RESOLVED_CASE1_BLOCKED_WP3_GAPS`（脚本退出码 1 为 BLOCKED 信号；核心 8 项 PASS，0 FAIL，2 BLOCKED）。官方结果：[results/phase13_report.md](../results/phase13_report.md)、[results/phase13/phase13_validation_summary.json](../results/phase13/phase13_validation_summary.json)、[results/phase13/tables/](../results/phase13/tables/)。

复现：

```bash
python scripts/run_phase13_validation.py --require-local-data   # 约 1.5–2.5 分钟
python scripts/run_phase13_validation.py --interface-only       # CI 安全公开接口检查
python -m pytest -q
```

## 1. 检查结果（本地完整模式 10 项：8 PASS / 2 BLOCKED）

| ID | 状态 | 类型 | 内容与实测 |
|---|---|---|---|
| P13-WP0-REVIEW-FIXES-01 | PASS | WP0 | 同时间评分校验实际 `time_s`（40 µs PASS，39 µs 错时为 NOT_MATCHED）；三级碰撞审计矩阵 11 行；legacy stepwise 为 `available_not_used_in_legacy_10_state_irm` 且 `equation_used=False`；Cu 基态/电流导出语义由测试覆盖 |
| P13-WP1-SINGLE-ZONE-01 | PASS | WP1 单区 IRM | 独立 5 态单区 IRM 与双区同几何/波形对照：Al @50 µs 单区 Te=8.327 eV/ne=3.162e19/mf=0.275/depletion=0.930 vs 双区 5.242/7.811e18/0.342/0.405；Cu @40 µs 单区 2.192 eV/2.850e19/0.998/0.999 vs 双区 1.821/9.304e18/0.989/0.996 |
| P13-WP1-CIRCUIT-PREDICTED-01 | PASS | WP1 外电路 | Cu Case I 波形、resolved Cu + low-Te 扩展、电压控制 + R_s=20 Ω、predicted：23 周期收敛（~52 s）；峰值输入 20.586 A，峰值预测有效电流 9.293 A；电源能量 0.144246 J = 靶面 0.107225 J + 串阻 0.037021 J，预算相对误差 6.26e-9；closure 4.70e-6、energy imbalance 7.76e-7；peak Te 3.440 eV/min Te 0.02954 eV/peak ne 1.753e19；`credible_main=True`、`credible_full=False`（显式低温截面扩展模型范围；电路合规极限样本 1 个导致部分活性样本预测电流为 0，flag `predicted_current_zero_at_some_active_sample`）；边界括根后电路 KCL 相对残差 2.57e-13、电压残差 0 V |
| P13-WP1-REAL-CASE1-RESOLVED-01 | BLOCKED | WP1 真实 Case I | 真实 560 Hz bohm_limited 波形 + resolved Cu + low-Te 扩展全周期尝试第 3/15 周期失败：`periodic integration failed: state must contain only finite values`；未提高密度/Te 下限或加热系数；诊断记录为供流受限/余辉边缘代数-物种状态刚性（详见 `real_case1_resolved_attempt.json`） |
| P13-WP2-RAREFACTION-ABLATION-01 | PASS | WP2 稀化归因 | 单脉冲 resolved-Cu 消融：`rarefaction_coupling=0→10` 时 Ar depletion 0.0033→0.999；gas exchange 100–20000 s⁻¹ 不能抵消高稀化率；归因主导项为 effective rarefaction 闭合，未标定物理系数、未拟合文献 |
| P13-WP3-COLLISION-USAGE-AUDIT-01 | PASS | WP3 碰撞审计 | Cu 审计计数：included 7 / offline_diagnostic 1 / missing_or_blocked 3；矩阵 11 行；legacy stepwise 不再误标实际使用；resolved 模式仅在线标记 Ar+ 电荷转移，Cu Ar* Penning 因无在线 Ar* 池单列为阻塞；在线 Ar* 池/Penning、Cu 高激发态、Al 分辨能级、高能电子群显式缺口 |
| P13-WP4-PARAMETER-SCAN-01 | PASS | WP4 参数扫描 | 162 组（Al/Cu×气压 0.3/0.5/1 Pa×电压 −450/−600/−750 V×脉宽 20/40/80 µs×周期 0.5/1/2 ms）；120 完成、42 求解失败；完成样本中主电流平台与严格活性期均判定为 120/120 非维持（0 组全程维持，点火建立阶段供给不足）；42 个数值失败独立归类 `numerical_failure_unknown`，不计入物理非维持；unclassified=0；输出相图与相对归一化敏感性排序（duty/voltage/pulse width 居前，target/pressure 较低） |
| P13-WP5-STATE-ARSPEC-REQUESTS-01 | PASS | WP5 状态/请求 | 纯 Ar（Te 2.473 eV，ne 3.848e17）、Ar–Al DCMS（2.515 eV，8.294e17）、Ar–Cu HiPIMS 预测电路（61 点，Te 0.0295–2.850 eV，ne 9.03e16–1.711e19，`Cu_ground_semantic_ok=True`、`current_export_semantics_ok=True`）；准中性残差 0；ArSpec 请求全部通过校验；Ar–Cu 受限派生态/请求仅在 gitignored `data_local/phase13/` |
| P13-WP5-ARSPEC-CONSUMER-01 | BLOCKED | WP5 消费端 | ArSpecTwin 源码无 `arspec_cr_request`/pvdplasmatwin reader（hits=[]），无固定电荷态布居约束信号（signals=[]）；状态 `BLOCKED_CONSUMER_SYNC_REQUIRED_NO_CR_REQUEST_READER_AND_NO_FIXED_CHARGE_STATE_CONSTRAINT`；未修改对方仓库，端到端光谱 BLOCKED |
| P13-WP0-EVIDENCE-PATHS-01 | PASS | WP0 证据卫生 | 扫描 `results/phase13` 全部 JSON/CSV（含 JSON 转义形式）无本机绝对路径；`run_record.json` 的 manifest 路径为相对路径 |

## 2. 验收清单 9 项对照

| 项目 | 状态 | 说明 |
|---|---|---|
| 修复所有 P0/P1 审查问题 | 完成 | WP0 六项均有代码/回归/证据；路径卫生扫描已覆盖转义路径并修正为相对路径 |
| 忠实于文献的独立 IRM 基准 | 完成 | 真正 5 态单区 IRM；同几何/波形 Al/Cu 单区 vs 双区对照；单区壁面边界面积采用显式靶面积映射 |
| 稳定电路耦合预测电流算例 | 完成 | 电压控制 + 20 Ω 串联电阻 predicted，23 周期收敛，完整电源/靶面/串阻能量预算；预测峰值 9.29 A vs 参考 20.59 A |
| 真实 Case I 分辨 Cu 能级全周期 | 阻塞（保留实际结果） | 第 3/15 周期非有限；保持门禁，未强制收敛；稳定算例为模型范围而非真实电流全周期复现 |
| Ar* 动态池 + 在线 Penning | 未实现（显式缺口） | 碰撞审计记录 `missing_or_blocked`；仅在离线五态动力学可用；不伪造速率 |
| Ar 稀化定量归因 | 完成归因/敏感性，未标定系数 | `rarefaction_coupling` 单调支配 Ar depletion；gas refill 不能抵消；不把 `rc=0.25` 登记为已标定常数 |
| ≥100 组参数扫描/相图/敏感性/非维持区域 | 完成 | 162 组：120 完成且全为非维持（0 维持）、42 数值失败独立未知；相图与敏感性排序生成；明确点火段供给不足机制 |
| 工况—等离子体—光谱结果 | 部分完成，消费端阻塞 | 三案例 PlasmaState/请求完成；ArSpecTwin 缺 reader 与固定价态约束，端到端光谱 BLOCKED |
| CI/守恒/数值收敛 | 完成 | CI 增加 Phase 11–13 `--interface-only`；pytest/ruff/compile/wheel/CLI/Workbench 记录见下节 |

## 3. 关键证据与局限

- 单区/双区对照见 `results/phase13/tables/single_zone_vs_two_zone.csv`；电路算例见 `circuit_predicted_case.json`；真实 Case I 失败记录见 `real_case1_resolved_attempt.json`。
- 稀化消融见 `rarefaction_transport_ablation.csv`；碰撞审计见 `collision_usage_audit.json`；扫描相图/敏感性见 `parameter_scan_phase_map.csv`、`parameter_scan_sensitivity_ranking.csv`。
- 状态与请求：`results/phase13/states/{pure_ar,ar_al_dcms}/`、`results/phase13/interop/`；受限 Ar–Cu 预测电路状态/请求在 `data_local/phase13/`（不入公开库）。
- 参数扫描使用 lumped 10 态单脉冲模型（每周期单脉冲窗口），不代表多周期后辉记忆；频率/duty 趋势为瞬态扫描趋势。
- 预测电流电路算例仅模型范围证据；不构成器件/实验验证。
- 严格文献同时间匹配仍为 Phase 12 的 `NOT_MATCHED`，本轮未改变文献判据或降低门禁。

## 4. 工程质量记录

```text
.venv/Scripts/python.exe -m pytest -o addopts="" -q
-> 283 passed, 8 warnings (WP0 fix 后重跑)

.venv/Scripts/python.exe -m ruff check src tests scripts
-> All checks passed!

.venv/Scripts/python.exe -m compileall -q src tests scripts
-> passed; wheel build passed (pvdplasmatwin-0.2.0-py3-none-any.whl, 381055 bytes / 373K)

CLI smoke: hipims-periodic --help shows --current-closure,
--metal-level-model, --low-te-collision-model, --control-mode,
--circuit-model, --series-resistance-ohm

Interface checks:
-> Phase 11 --interface-only: INTERFACE_ONLY_PASS
-> Phase 12 --interface-only: INTERFACE_ONLY_PASS
-> Phase 13 --interface-only: INTERFACE_ONLY_PASS
```

- 本地完整模式最终证据：Phase 12 `gate=PARTIAL_PASS_LITERATURE_NOT_MATCHED`（文献严格匹配未通过，预期）；Phase 13 `gate=PARTIAL_PASS_ARSPEC_CONSUMER_AND_RESOLVED_CASE1_BLOCKED_WP3_GAPS`（8 PASS / 0 FAIL / 2 BLOCKED）。
- 独立复审后已修复：串联电阻由固定点改为有界括根（brentq）、新增电路合规极限标志与逐时刻 KCL/电压残差、扫描补活性时刻采样并区分数值失败未知与物理非维持、补写 `wp0_review_fixes.json`、resolved Cu 审计归入 included 且仅 Ar+ CT 计为在线使用（Penning 单列阻塞）、predicted 活性相判定改为 V_target<0、敏感性 JSON 与 CSV 排序一致、导出补 supply/resistor 时间序列、单区限制为 ideal_waveform 非 predicted 并显式拒绝不兼容继承 API、Workbench 接入外电路参数。
- 路径卫生：`results/phase12` 与 `results/phase13` 全部 JSON/CSV（含 JSON 转义）扫描无本机绝对路径；run_record 的 manifest 引用为相对路径（`_portable_ref`）。
- Phase 1–12 历史证据保留；Phase 13 证据位于 `results/phase13/`；`results/phase13/tables/evidence_hashes.csv` 记录 SHA-256。
- 本轮未修改 ArSpecTwin 仓库；未修改 `legacy/` 或引入 `pvdstatelab` 导入；受限 Cu 波形派生态/请求仅位于 gitignored `data_local/phase12/`、`data_local/phase13/`。
