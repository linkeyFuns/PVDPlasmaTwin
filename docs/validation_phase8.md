# Phase 8 验证与验收（物理数据补全与文献工况代理基准）

更新：2026-12-31。**总体状态**：P0 物理一致性、OPEN-ADAS ADF04 Al/Cu 激发、Cu 实验 SEE 锚点与文献代理基准的**模块级/代理范围通过**；**器件级/实验物理验证仍 BLOCKED**。Gate：`PASS_FOR_PHASE8_MODULE_DATA_AND_LITERATURE_PROXY_SCOPE_DEVICE_VALIDATION_BLOCKED`（本地数据模式）。结果：[results/phase8_report.md](../results/phase8_report.md)、[results/phase8/phase8_validation_summary.json](../results/phase8/phase8_validation_summary.json)。复跑：

```bash
python scripts/ingest_local_physical_data.py
python scripts/run_phase8_validation.py --require-local-data
```

> **验证范围分层**：
> - **数值/物理一致性**：对地参考电势与功率恒等式（PASS）。
> - **独立真实数据模块基准**：OPEN-ADAS ADF04 Al/Cu 激发速率表进入 DCMS/IRM 能量方程、Cu 实验 SEE 锚点接入（PASS；数据许可为本地/CC BY 边界）。
> - **文献模型对比（代理）**：Al Raadu 2011、Cu Gudmundsson 2022 的摘要条件 + 显式代理假设（PASS 仅指可复现且收敛，不是完整波形复现或验证）。
> - **器件级/实验物理验证**：**BLOCKED（未执行）**。

## 1. Phase 8 验收检查（本地完整模式 6/6 PASS）

| ID | 验证类型 | 内容 | 关键实测 | 判据/证据 |
|---|---|---|---|---|
| P8-P0-01 | 数值物理一致性 | 对地参考电势符号、DCMS/IRM `E_i`、IRM 功率闭合、正靶偏压拒绝 | −350 V 靶/+20 V 等离子体 → DCMS `E_i=370 eV`；IRM −600/+20 V → `E_i=620 eV`、`P_plasma_pot=200 W`、`P_ion+P_see=6200 W=P_elec+200`；`P_abs≤P_elec`；`hipims_electrical_consistency` 通过 | `E_i=V_p−V_target`；`P_ion+P_see=P_elec+V_p I`；`tests/discharge/test_phase7_sign_convention.py`、`tests/test_phase8_physics_data.py` |
| P8-STATS-01 | 报告语义 | 区分最大/最小比值与相对差 `(max−min)/min` | `max_over_min_ratio` 1.372–2.490；`spread_relative` 最大 1.490（149%） | `results/phase7/tables/benchmark_ionization_dataset_comparison.csv`；`docs/phase7_data_and_benchmarks.md`、`docs/validation_phase7.md` |
| P8-ADF04-01 | 真实原子数据摄取 | OPEN-ADAS ADF04 Al I `ic#al0.dat`、Cu I `ls#cu0.dat` 本地哈希、解析、重建校验、本地许可闸门 | raw sha256 匹配；`git ls-files data_local` 空；Al `al_excitation_lumped`：阈值 3.431 eV、Te=3 eV 损失 4.094 eV、k=2.11×10⁻¹³ m³/s；Cu `cu_excitation_lumped`：阈值 3.450 eV、损失 3.586 eV、k=2.39×10⁻¹³ m³/s；重解析与 manifest 一致 | `local_physical_sources_v0.1.json`；`data_local/ingest_report_phase7.json`；`results/phase8/phase8_validation_summary.json` |
| P8-EXC-01 | 真实数据能量方程 | Al/Cu 激发进入 DCMS 与 IRM 电子能量汇；与无激发基线对比 | Al DCMS：`p_inelastic_metal` 665→3991 W/m³；Cu（实验 SEE 靶）：3029→45131 W/m³；DCMS 残差均 `<1e-12`、一致性通过；Al IRM 含激发 40 周期内收敛（峰值 Te_IR=3.14 eV、ne_IR=5.2×10¹⁸ m⁻³）；Cu IRM RHS 电子能量汇减小；**Cu IRM 含 ADF04 激发周期解未收敛** | `results/phase8/tables/benchmark_metal_excitation_energy_balance.csv` |
| P8-SEE-01 | 表面实验数据 | Buschhaus 2022 CC BY 4.0 清洁 Cu Ar⁺ SEE 锚点与 DCMS 接入、可信度 target=experimental | 200 eV γ=0.04；800 eV γ=0.07；DCMS（−350 V/2 A，Cu ADF04 激发+实验 SEE）收敛：Te=2.50 eV、ne=5.35×10¹⁶ m⁻³、metal_frac=0.769；`metal_target source_class=experimental`，综合状态 `mixed_synthetic_external_sources` | `src/pvdplasmatwin/data/manifests/ar_cu_buschhaus2022_see_target_v0.1.json`；`THIRD_PARTY_DATA.md` |
| P8-BENCH-01 | 文献工况代理 | Raadu 2011 Al 与 Gudmundsson 2022 Cu 代理 HiPIMS 周期求解；条件/假设分离 | Al：20 周期收敛，峰值 Te_IR=3.14 eV、ne_IR=5.20×10¹⁸ m⁻³、metal_frac=0.490、自溅射份额 0.530、含 Al ADF04 激发；Cu：11 周期收敛，Te_IR=2.77 eV、ne_IR=1.78×10¹⁹ m⁻³、metal_frac=0.816、自溅射份额 0.841（使用旧 ALADDIN 电离+文献 SEE，不含 Cu 激发）；两者周期一致性通过，`proxy_only=true` | `src/pvdplasmatwin/data/manifests/ar_al_cu_literature_hipims_benchmarks_v0.1.json`；`results/phase8/tables/benchmark_literature_proxy_hipims.csv` |

## 2. 数值 / 独立物理 / 代理 / 器件级验证分开统计

| 体制 | 状态 | 范围 |
|---|---|---|
| 数值与物理一致性 | **PASS** | P0 电势/功率恒等式、DCMS/IRM 闭合、残差与单元测试 |
| 独立真实数据模块基准 | **PASS** | OPEN-ADAS ADF04 Al/Cu 激发表（本地许可）、Cu 实验 SEE 锚点（CC BY 4.0）、DCMS/IRM 能量方程 |
| 文献工况代理模型对比 | **PROXY_ONLY（PASS 仅指收敛/可复现）** | Raadu 2011 Al、Gudmundsson 2022 Cu；摘要条件 + 显式代理假设；不是完整波形或几何复现 |
| 器件级/实验物理验证 | **BLOCKED（未执行）** | 无完整许可装置数据集/波形/独立实验测量；不声称真实装置验证 |

## 3. 已知限制与未完成项

1. **文献代理不是实测基准**：两篇文献全文/图数据在当前离线环境无法机器读取（出版社付费墙/仓库反爬），未数字化的 V(t)/I(t)、完整 IR 几何与功率耦合参数以显式假设替代；不能作为真实装置验证或参数标定依据。
2. **Cu IRM 含 ADF04 激发/实验 SEE 未收敛**：在测试闭合参数（−600 V、10 A、0.5 Pa、100 µs 等）下周期积分失败；DCMS 收敛且 IRM 单步 RHS 证明激发为能量汇，问题记录为数值/闭合限制，未用降判据或伪造收敛掩盖。
3. **Al SEE 仍阻塞**：Marcak et al. 2015 找到但出版社闭源，无开放数值表；未编造。
4. **Ar\\* 亚稳态关键反应仍缺可追溯速率**：纯 Ar 模型已有可选 Ar* 池与 stepwise 过程契约，但未获取可信的逐级电离/淬灭速率数据集；未用合成值冒充真实数据。
5. **Cu ADF04 数据集范围**：`ls#cu0.dat` 仅含 7 个低能级（4s/4p/5s/4d/5p/5d/4f），未覆盖高激发态；Al `ic#al0.dat` 仅保留 14 个低于电离势的束缚能级；能量损失为基态项有效加权近似。
6. **数据许可**：OPEN-ADAS 原始/完整派生表不得再分发，保持 `data_local/` 本地；公开仓库仅含解析脚本、哈希/元数据与 CC BY 4.0 Cu SEE 锚点。

## 4. Phase 1–7 回归

- 全量 pytest、ruff、compileall、wheel build 需在提交前全部通过（见最终提交记录/CI）。
- Phase 1–7 验证脚本与基准结果保留；P0 符号修复影响仅限显式非零 `V_p` 或正靶偏压测试（此前 Phase 1–7 默认 `V_p=0` 的数值基准不因符号约定改变）。
- Phase 7 数据摄取继续报告 5 个基础数据集，新增 Al/Cu ADF04 数据集列在 `extension_datasets` 中，不改写 Phase 7 历史验收范围；Phase 8 单独验收。
