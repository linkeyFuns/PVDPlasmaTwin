# Phase 11 验证与验收（HiPIMS 维护机制、余辉/重燃、碰撞网络与严格文献协议）

更新：2027-01-01。**总体状态**：Phase 11.1 可信度整改、11.2 余辉/重燃、11.3 碰撞网络补齐/审计、11.4 严格同时间文献比较协议、11.5 软件接口闭合均已完成并验证；**文献基准在严格同时间协议下为 NOT_MATCHED（如实保留），器件级/实验物理验证仍 BLOCKED**。

Gate（本地完整数据模式）：`PARTIAL_PASS_LITERATURE_NOT_MATCHED`。核心检查（11.1/11.2/11.3/11.5 与协议完整性）全部 PASS；`P11-LIT-AL-01`、`P11-LIT-CU-01` 为 `NOT_MATCHED`。由于未全部通过，验证脚本以退出码 1 结束；该退出码是诚实失败信号，不是把 `NOT_MATCHED` 改记为 PASS。接口模式（无本地受限数据）Gate：`INTERFACE_ONLY_PASS`。

结果：[results/phase11_report.md](../results/phase11_report.md)、[results/phase11/phase11_validation_summary.json](../results/phase11/phase11_validation_summary.json)、[results/phase11/tables/](../results/phase11/tables/)。复跑：

```bash
python scripts/ingest_local_physical_data.py
python scripts/run_phase11_validation.py --require-local-data   # 约 4–5 分钟（周期解 + Cu 亚稳态 ODE）
python scripts/run_phase11_validation.py --interface-only        # 无本地数据接口/协议检查
python -m pytest -q
```

## 1. 验收检查（本地完整模式 11 项；9 PASS / 2 NOT_MATCHED）

| ID | 状态 | 类型 | 内容 | 关键实测/证据 |
|---|---|---|---|---|
| P11-UI-CLI-01 | PASS | 接口与传播 | CLI flags、DeviceConfig 校验/映射、Workbench 静态接线、PlasmaState→ArSpec 可信度传播 | `--current-closure`、`--power-deposition-model`、fast 分数；非法 `simplified`+非零 fast 分数拒绝；`interface_checks.json` |
| P11-CU-VALIDITY-01 | PASS | 物理数据有效域 | Cu 约化网络有效域修正为发表值 Te=1–7 eV，0.05–15 eV 仅数值网格/外推 | Cu manifest applicability `[1.0,7.0]`；与 Ar `[0.03,5.0]` 交集 `[1.0,5.0]`；`cu_validity.json` |
| P11-CURRENT-MAINT-01 | PASS | 数值/物理一致性 | 供流比维持判据覆盖 imposed 与 bohm_limited、主电流相位 | imposed 供流不足 Case I 标 `current_supply_limited`+`imposed_current_exceeds_bohm_supply_not_clipped`；0.15× 主相位可信；`maintenance_imposed_vs_bohm.csv`、`maintenance_credibility.json` |
| P11-SEE-SAMPLING-01 | PASS | 诊断对齐 | Phase10 SEE 采样时间/金属离子份额对齐修正 | 40 µs 金属份额与独立对齐轨迹一致；峰值 SEE 与独立 `range(0,n,10)` 一致；`see_sampling_check.json` |
| P11-AFTERGLOW-01 | PASS | 余辉/重燃物理 | 560 Hz Case I + 0.15× 模型范围余辉电子损失、残余、重燃与不能维持定量解释 | 两算例收敛且未改密度下限/加热系数；Case I 供流不足+余辉越界；0.15× 主相位 100% 有效/可信而全周期 false；`afterglow_cases.csv`、`afterglow_credibility.json` |
| P11-CU-META-01 | PASS | 碰撞网络动态耦合 | Table 1 冷电子拟合驱动周期 Cu(2D5,2D3,2P) 亚稳态 ODE | 两条收敛轨迹均 5 周期收敛；动态比例/能损有限；显式 one-way/offline/无弹性/余辉 Te 越界警告；`cu_metastable_dynamic_summary.json` 与时间序列 CSV |
| P11-COLLISION-AUDIT-01 | PASS | 碰撞网络数据审计 | Ar 弹性在 IRM；Cu 亚稳态离线；Cu/Al 弹性/电荷交换/亚稳态与 Ar* 猝灭缺口显式 | Cu 计数 included 6 / offline 3 / missing 3；不伪造速率；`collision_network_audit_{cu,al}.json`、`.csv` |
| P11-STRICT-PROTOCOL-01 | PASS | 文献比较协议 | v0.4 同时间严格评分完整性（无仅完成即 PASS） | 合成全匹配→PASS；单观测量越界→NOT_MATCHED 且列 failed；所有实际结果 `completion_alone_pass=False`；`literature_same_time_comparison.json` |
| P11-LIT-AL-01 | NOT_MATCHED | 文献工况比较 | Al Raadu 2011 @ 50 µs（v0.4 同时间协议） | Te 5.254 eV 通过；ne 7.889e18、金属份额 0.358、耗尽 0.406 未通过窗口；`literature_same_time_al.csv` |
| P11-LIT-CU-01 | NOT_MATCHED | 文献工况比较 | Cu Gudmundsson 2022 Case I @ 40 µs（单脉冲 + 560 Hz 周期） | 单脉冲 Te 1.812 eV、Ar 耗尽 0.995 失败；周期 Te 2.032 eV、Ar 耗尽 0.991 失败；`literature_same_time_cu.csv` |
| P11-CRED-PROP-01 | PASS | 互操作可信度传播 | 真实周期解经 PlasmaState 导出与版本化 ArSpec CR 请求传播可信度 | 保留 `discharge_credibility`/`status_flags`/`device_validation_eligible=False`；警告含可信度标志；0.15× 主阶段可信/全周期 false；`interface_checks.json` |

## 2. 验证体制分层

| 体制 | 状态 | 说明 |
|---|---|---|
| 数值与物理一致性（11.1/11.2） | **PASS** | Cu 有效域、供流维持判据、SEE 采样对齐、余辉/重燃定量诊断 |
| 碰撞网络补齐/审计（11.3） | **PASS_LOCAL** | 离线动态 Cu 亚稳态周期 ODE + 覆盖审计；缺口显式无伪造 |
| 文献同时间复现（11.4） | **NOT_MATCHED** | v0.4 严格协议下 Al 与 Cu 均不匹配；保留为证据，不调参掩盖 |
| 软件接口闭合（11.5） | **PASS** | CLI、DeviceConfig、Workbench 接线、PlasmaState→ArSpec 可信度传播 |
| 映射/文献条件范围 | **COMPLETED_WITH_LIMITATIONS** | 真实几何/数字化波形 + 显式未解析/映射假设；非器件验证 |
| 器件级/实验物理验证 | **BLOCKED（未执行）** | 无完整许可装置数据/标定；无任何器件级声明 |

## 3. 关键结果摘要

- **为什么周期放电不能维持（Case I 560 Hz bohm_limited）**：峰值输入 20.59 A vs 峰值 Bohm 供给 4.63 A；活性最小维持比 0.184，平均供流亏缺 0.563；余辉 1.746 ms（97.8%），脉冲末端 Te 0.98 eV→余辉最低 0.013 eV；密度保留 0.183，电子损失 0.817；余辉电离源/电子损失比 0.0367；壁损失占比 1.0（模型关断期靶损失为 0）；净电子损失为脉冲末端总数 0.495。状态 `physical_validity_status=current_supply_limited`，`credible_for_full_period_analysis=False`。
- **imposed 模式同样不把供流不足当有效放电**：Case I imposed 周期收敛（25 周期），峰值有效电流 20.59 A 未被裁剪但 Bohm 供给仅 4.95 A；活性最小维持比 0.240，标记 `current_supply_limited` + `imposed_current_exceeds_bohm_supply_not_clipped`，主相位/全周期可信均为 false。
- **模型范围主阶段可信案例（0.15× 电流缩放）**：峰值输入 3.09 A，活性最小维持比 1.192、主相位最小 1.192/平均 1.386，主相位速率有效比例 1.0，`credible_for_main_current_phase_analysis=True`；全周期仍 false（余辉有效比例 0.00051）；未调整密度下限或加热系数。
- **Cu 动态亚稳态（离线）**：真实 Case I 轨迹 5 周期收敛，峰值总亚稳态/基态 1.186（40 µs 1.159），每次电子电离能损 22.7 eV；0.15× 轨迹峰值 0.809（40 µs 0.733），能损 17.8 eV；仅约 2.1% 时间在 Cu Te 有效域 [1,7] eV，显式警告外推。
- **严格文献失败观测量**：
  - Al @ 50 µs：ne、metal_ion_fraction、argon_depletion_fraction 失败（Te 通过）。
  - Cu 单脉冲 @ 40 µs：electron_temperature_eV、argon_depletion_fraction 失败；周期同时间同样这两项失败。派生 Cu⁺/Ar⁺ 比仅参考不计分。

## 4. 主要局限

1. Cu 动态亚稳态是离线单向 ODE，不是 10 态 IRM 反耦合状态；Cu 弹性动量转移缺失。
2. Al 弹性/电荷交换/亚稳态分辨与 `Ar*` 猝灭仍缺失/阻塞；无速率伪造。
3. 文献数字化波形、未解析气压/bulk 几何、未标定加热/功率参数均影响比较；Al/Cu 均未在同时间协议下匹配。
4. 两区 0D IRM 的后辉电子加热/能量闭合、磁约束/扩散映射与双电子群未闭合；文献比较不能证明器件物理。
5. Workbench 仅静态源码接线 + 接口行为验证，未交互式渲染 Streamlit UI。
6. 器件级物理验证保持 BLOCKED；所有检查属于模块/数值/模型范围证据。

## 5. 回归与工程质量

```text
.venv/Scripts/python.exe -m pytest -q
267 passed
```

新增测试：
- `tests/test_phase11_collision_and_audit.py`：合成 Cu 表驱动动态亚稳态 ODE（收敛、周期边界、one-way、无弹性、输入校验）与碰撞网络审计；本地 Cu manifest 有效域 [1,7] eV 检查。
- `tests/test_phase11_interfaces.py`：CLI flags、DeviceConfig 默认/roundtrip/非法组合拒绝/映射、ArSpec 可信度与警告传播、Workbench 静态接线。
- `tests/discharge/test_irm_solver.py`：维持/可信度字段、imposed 供流不足标志、余辉存在、`states_at_times` 端点重建与越界错误。

Phase 10 严格复核：重跑 `scripts/run_phase10_validation.py --require-local-data` 后 gate `FAIL`（5/7 PASS；`P10-LIT-AL-01`、`P10-LIT-CU-01` 改判 FAIL），已同步更新 `docs/validation_phase10.md`；历史旧口径 PASS 不再有效。
