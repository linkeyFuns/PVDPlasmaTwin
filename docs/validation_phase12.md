# Phase 12 验证与验收（可用磁控溅射物理模型收敛）

更新：2027-01-02。基线 37c42b4。**总体状态**：WP0 审查整改、WP1 碰撞网络/理论补充/低温截面扩展、WP2 通量/预测/分辨 Cu 能级闭合、WP4 三案例状态与 ArSpec 边界探测、WP5 数值双容差检查完成；**WP3 显式低温截面扩展模型范围内完成一个全周期可信算例**（0.15× resolved，published-fit 严格口径仍 False），**严格 published-fit 全周期可信算例未建立**；严格 v0.5 文献 Al/Cu 同时间比较为 **NOT_MATCHED**，ArSpecTwin 消费端与器件级验证保持 **BLOCKED**。

Gate（本地完整模式）：`PARTIAL_PASS_LITERATURE_NOT_MATCHED`（脚本退出码 1 为文献未全部通过信号，不伪造 PASS）。官方结果：[results/phase12_report.md](../results/phase12_report.md)、[results/phase12/phase12_validation_summary.json](../results/phase12/phase12_validation_summary.json)、[results/phase12/tables/](../results/phase12/tables/)。

复现：

```bash
python scripts/ingest_local_physical_data.py
python scripts/run_phase12_validation.py --require-local-data   # 约 1.5–2.5 分钟
python -m pytest -q
```

## 1. 检查结果（本地完整模式 13 项：11 PASS / 2 NOT_MATCHED）

| ID | 状态 | 类型 | 内容与实测 |
|---|---|---|---|
| P12-WP0-CONSERVATION-POWER-RATIO-01 | PASS | WP0 单位/守恒/口径 | 零反应+变化总 Cu 核态：守恒误差 0.0（<1e-12），绝对总核严格等于 N(t)；已知能损：7.726 eV、P=e·ne·n_Cu·k_iz·E_iz 精确一致；v0.5 派生 Cu+/Ar+ 计分，越界/Ar+=0/冲突定义/NaN 均 NOT_MATCHED；畸形协议拒绝 |
| P12-WP1-LOW-TE-CROSS-SECTION-01 | PASS | WP1 低温扩展 | Cu Eq.3/Eq.4 激发截面、阈值缩放 Cu* 电离、以 1 eV Table1 为锚点的精细结构阶跃混合在 Te=0.3 eV 均为正有限；显式模型范围近似，不改 published-fit flags |
| P12-WP1-COLLISION-NETWORK-01 | PASS | WP1 碰撞与能损 | 理论屏蔽库仑 Born 弹性（source_class=theoretical，Cu/Al 正且有界）；QSS 中性分数和=1；保守五态 Cu 动力学收敛、守恒误差 3.6e-15；Fig.1 残差 −11.9%/−25.1%/−30.0%/−32.8%，无拟合；碰撞审计 Cu 计数含理论模型、resolved IRM 通道与 Ar* 猝灭缺口 |
| P12-WP2-CLOSURE-IDENTITIES-01 | PASS | WP2 闭合恒等式 | predicted 单态 I_eff=I_Bohm_supply 且未裁剪；通量份额 `n_Mu_b/(n_Au_b+n_Mu_b)` 与密度份额 0.2 显著不同且靶损失两物种和=总损失 |
| P12-WP3-SINGLE-VS-TWO-ZONE-01 | PASS | WP3 单区/两区/分辨对照 | 6 个同几何/同波形 Al/Cu 同时间样本全部有限；S0 单区混合极限 vs S1 两区 vs S2 分辨能级；差异表见 `literature_same_time_stage_comparison.csv` |
| P12-WP3-LIT-AL-01 | NOT_MATCHED | 文献同时间 | Al @50 µs：Te=5.242（通过），ne=7.81e18、metal fraction=0.342、depletion=0.405 失败 |
| P12-WP3-LIT-CU-01 | NOT_MATCHED | 文献同时间（含比值） | Cu @40 µs resolved：Te=2.034、ne=5.93e19、depletion=0.999、Cu+/Ar+=370.8 失败；metal fraction=0.997 通过 |
| P12-WP3-PERIODIC-CHECKS-01 | PASS | 周期收敛/预算 | 真实 Case I：23 周期，closure 1.21e-6、energy imbalance 1.17e-6；0.15× resolved published-fit：27 周期，closure 1.37e-6、energy imbalance 5.41e-8；0.15× resolved low-Te cross-section：29 周期，closure 4.61e-6、energy imbalance 5.33e-8；预算/审计表生成 |
| P12-WP3-FULL-PERIOD-CREDIBLE-TARGET | PASS | WP3 验收目标（显式模型范围） | 0.15× resolved low-Te cross-section：29 周期，peak Te 3.953 eV、min Te 0.01644 eV、peak ne 1.005e19、peak 2D5/2D3=5.828e18/3.121e18 m⁻³，`credible_for_full_period_analysis=True`、`credible_for_full_period_published_fit_scope=False`、published-fit 余辉有效比例仍 0.00281；真实 Case I 仍供流不足/全周期 false；未调 floor/加热系数 |
| P12-WP4-STATE-OES-DATA-01 | PASS | 状态到 OES 数据 | 纯 Ar / Ar–Al DCMS / Ar–Cu HiPIMS 三案例 PlasmaState 校验通过、准中性残差 <1e-6、ArSpec 请求文件全部通过校验；Ar–Cu HiPIMS 派生态/请求仅本地 `data_local/phase12/`（嵌入受限数字化波形，不入公开库） |
| P12-WP4-STATE-OES-DATA-02 | PASS | 示例图/ArSpec 边界 | 示例图生成（132 KB +）；ArSpecTwin 探测：无 `arspec_cr_request` reader、无固定各价态布居约束 → `BLOCKED_CONSUMER_NO_CR_REQUEST_READER_AND_NO_FIXED_CHARGE_STATE_CONSTRAINT`，未修改对方仓库 |
| P12-WP4-CLI-CONFIG-WORKBENCH-01 | PASS | 软件同步 | DeviceConfig predicted/resolved_cu/theoretical_elastic roundtrip+mapping；CLI help 暴露 `--current-closure predicted`、`--metal-level-model resolved_cu`、`--include-theoretical-metal-elastic`；Workbench 源码含 resolved_cu 选择器 |
| P12-WP5-NUMERICS-TWO-TOLERANCES-01 | PASS | 双容差/双时间网格 | BDF rtol/final_rtol 5e-6/1e-6/1e-7 + 输出网格 51/101/201 三组均收敛；peak Te 3.12783/3.12780/3.12780 eV（差 <0.05 eV），peak ne 1.58524/1.58529/1.58529e19（相对差 <0.1%），closure ≤4.9e-6、energy imbalance ≤4.9e-6 |

## 2. 关键证据摘要

- **WP0 单位/守恒**：绝对 Cu 分数和=1；离线周期守恒误差 3.6e-15；已知单通道能损 7.726 eV 与 W/m³ 精确；`Cu_plus_over_Ar_plus_ratio` 在 v0.5 必评且定义唯一。
- **WP1 能损审计**：Fig.1 参考 [670,87,48,30] eV，按显式基态 k_iz 分母计算 [590.5,65.1,33.6,20.2] eV，残差 −11.9%/−25.1%/−30.0%/−32.8%，误差源：缺失 Cu 高激发态（4P/4D/4F、5s、5p/4d）及本地不可得 Shorifuddoza 弹性 evaluated 表；理论弹性贡献仅 0.43/0.023/0.010/0.006 eV/电离，远不足以弥补残差，说明残差主因是缺失高激发态而非弹性；未拟合参考曲线。
- **WP2 通量加权**：靶面物种份额用 `n_i u_b`，与密度占比在测试态差异 >1e-4；预测电流单态恒等式通过；Case I predicted 自由运行因缺外电路阻抗/限流发散（模型/电路闭合局限，不伪造收敛）。
- **WP3 单区→两区→分辨能级**（50/40 µs 同时间）：
  - Al：S0 (Te=4.07, ne=1.20e16, mf=0.035, depl=0.0009) → S1 (5.24, 7.81e18, 0.342, 0.405) → S2 (5.24, 7.81e18, 0.342, 0.405)；S0→S1 主导，说明几何/两区映射是 Al 最大误差源。
  - Cu：S0 (3.69, 5.39e17, 0.188, 0.182, ratio 0.232) → S1 (1.82, 9.31e18, 0.989, 0.996, ratio 88.5) → S2 resolved (2.03, 5.93e19, 0.997, 0.999, ratio 370.8)；分辨能级使 ne/ratio 显著变化，两区输运映射亦主导量级。
- **真实 Case I 周期 560 Hz bohm_limited**：23 周期；peak Te=4.23 eV、min Te=0.01283 eV、peak ne=7.07e18、peak mf=0.994、max depletion=0.992；peak input=20.59 A、peak supply/eff=4.61 A；主相位/全周期可信 false，status=`current_supply_limited`；afterglow 97.78%，residual Te=0.01375 eV，ne retention=0.1834，electron loss=0.8166，wall fraction of electron loss=1.0，afterglow 能量损失 4.42e-4 J：wall 21.0%/inelastic 77.9%/elastic 1.2%，电离源/电子损失≈0.0369。
- **0.15× resolved_cu 周期（published-fit）**：27 周期；peak Te=3.947 eV、min Te=0.01292 eV、peak ne=1.009e19、peak 2D5=5.831e18、peak 2D3=3.119e18、peak mf=0.9997、max depletion=0.920、peak supply=6.58 A vs input 3.09 A；主相位可信 true、全周期 false（afterglow valid fraction 0.00281）。
- **0.15× resolved_cu 周期（显式低温截面扩展）**：29 周期；peak Te=3.953 eV、min Te=0.01644 eV、peak ne=1.005e19、peak 2D5=5.828e18、peak 2D3=3.121e18、max depletion=0.920；主相位/全周期可信 true，flag `low_temperature_cross_section_extension_active`，但 `credible_for_full_period_published_fit_scope=False`、published-fit afterglow 有效比例 0.00281；模型有效域声明 `[0.01,5]` eV（显式截面扩展），非 published-fit。
- **低温 Cu 电离**：Te=0.013/0.03/0.1/0.3/1/3 eV 下 Table 1 外推 k_iz=2.2e-253/3.7e-118/1.3e-45/1.0e-24/3.1e-17/6.2e-15 m³/s，ALADDIN 截面积分=5.9e-273/8.8e-127/2.9e-48/1.3e-25/1.7e-17/5.1e-15 m³/s；低温下两者均极小，但严格 Cu 1–7 eV 有效域仍不覆盖余辉，全周期 flag 保持 false。
- **WP4 状态**：纯 Ar/Ar–Al DCMS 状态与 ArSpec 请求保存于 `results/phase12/states/`、`results/phase12/interop/`；Ar–Cu HiPIMS 受限波形派生态与请求保存在 gitignored `data_local/phase12/`（避免再分发数字化受限波形）；状态摘要见 `three_case_plasma_states.csv`；ArSpecTwin 消费端阻塞证据见 `arspec_boundary_probe.json`（无 schema reader，公共 CLI 无固定各价态布居约束；不修改对方仓库、不强用封闭 CR 重求价态）。

## 3. 验证体制分层

| 体制 | 状态 | 说明 |
|---|---|---|
| WP0 单位/守恒/协议 | **PASS** | 合成回归、精确解析能损、错误输入拒绝 |
| WP1 模块/理论补充 | **PASS_LOCAL_THEORETICAL_BOUNDED** | 理论弹性 source_class=theoretical；Fig.1 残差显式；缺失通道审计不伪造 |
| WP2 闭合恒等式 | **PASS** | 通量加权与 predicted 单态身份；predicted 周期无外电路不稳定已报告 |
| WP3 文献同时间 | **NOT_MATCHED** | Al/Cu 均不匹配；v0.5 ratio 计分后 Cu 多一项失败 |
| WP3 全周期可信算例 | **ESTABLISHED_MODEL_SCOPE_EXTENDED（严格 published-fit NOT_ESTABLISHED）** | 0.15× resolved 显式低温截面扩展 29 周期全周期可信 true；published-fit scope 与真实 Case I 仍 false |
| WP4 状态到 OES | **PASS_WITH_CONSUMER_BLOCKED** | 三案例 PlasmaState/请求/示例图完成；ArSpecTwin 消费端阻塞明确 |
| WP5 数值/回归 | 见下节 | 双容差/网格 BDF 通过；全量测试/ruff/compile/浏览器见交付记录 |
| 器件级物理验证 | **BLOCKED** | 无器件标定/许可原始数据/实验验证 |

## 4. 主要局限

1. 严格 published-fit 全周期可信算例目标未建立；显式低温截面扩展模型范围内 0.15× resolved 全周期可信（含精细结构阶跃混合近似/理论弹性，published-fit scope 单独为 false），真实 Case I 仍供流不足，不降低 published-fit 门禁或调加热/密度下限。
2. Fig.1 ε_c 残差 −12%..−33%，缺 Cu 高激发态与 Shorifuddoza 弹性 evaluated 数据；理论弹性不能替代 evaluated 数据。
3. Ar* 淬灭仍无可靠数据；Ar* Penning 仅在离线五态动力学中可用，未在线上 IRM 引入 Ar* 状态；Al 弹性/电荷交换/亚稳态分辨仍缺。
4. predicted 电流模式在无外电路阻抗/限流时对 Case I 发散，需后续 explicit 电路模型。
5. Cu 最大 Ar 耗尽 99%+ 与文献 25% 差异巨大，归因指向稀化/体交换/泵回有效闭合未标定；无实验数据不得声称定量预测。
6. ArSpecTwin 无 `arspec_cr_request` reader / 固定各价态布居约束；消费端阻塞，未修改对方仓库。
7. 器件级/实验验证保持 BLOCKED。

## 4.1 独立复审整改

复审发现的阻断项已修复并加入回归测试：resolved 2P QSS 记账/金属全局残差包含 f[10:14]；14 态导出保留时间分辨 2D/2P 布居；Phase 13 WP0 将 PlasmaState 的 Cu 字段修正为基态 Cu(2S1/2)（总中性/能级在 provenance）；畸形显式 Cu+ 密度字段返回 invalid 而非异常；IRM/cu_kinetics 退激发统一使用 Table 1 cold fits；QSS 重粒子通道范围与 metadata 一致；求解器失败快照/zone_array 支持 14 态；ArSpecTwin 探测路径去掉机器绝对路径；受限 Cu 波形派生态/请求移动到 gitignored `data_local/phase12/`。复审确认无 ArSpecTwin/legacy 导入、`git ls-files data_local` 为空、ArSpecTwin 工作树干净。

## 5. 工程质量记录

```text
.venv/Scripts/python.exe -m pytest
-> 283 passed, 8 warnings

.venv/Scripts/python.exe -m ruff check src tests scripts
-> All checks passed!

.venv/Scripts/python.exe -m compileall -q src tests scripts
-> passed; wheel build passed (pvdplasmatwin-0.2.0-py3-none-any.whl, 372K)

CLI smoke: hipims-periodic --help shows --current-closure {imposed,bohm_limited,predicted},
--metal-level-model {lumped,resolved_cu}, --include-theoretical-metal-elastic,
--low-te-collision-model {published_only,cross_section_extension}, --low-te-extension-floor-eV, --low-te-metal-manifest

Streamlit workbench (real headless server + in-app browser):
-> loaded unified research workbench page; HiPIMS tab shows current-closure/power-deposition/metal-level selectors;
   clicked "运行 HiPIMS 周期求解" with default synthetic waveform; 20 periods converged;
   displayed Te_IR peak 3.128 eV, ne_IR peak 1.585e19 m^-3, maintenance flags and physical_validity_status.
```

- Phase 2–9 回归脚本（本地完整模式，Phase 7–9 使用 `--require-local-data`）：全部退出码 0；其重写的既有生成物已恢复，未纳入 Phase 12 差异。
- Phase 1–11 历史证据保留（包括 v0.4 manifest 与旧结果）；Phase 12 新证据位于 `results/phase12/`。
- `results/phase12/tables/evidence_hashes.csv` 记录全部证据文件 SHA-256。
- 独立复审记录见 PR 审查意见与修复提交（若复审发现阻塞项会继续修复后再提交）。
