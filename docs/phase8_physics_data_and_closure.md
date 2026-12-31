# Phase 8 物理数据补全、Ar–Al/Cu 反应网络与文献工况代理基准

更新：2026-12-31。相关：[validation_phase8.md](validation_phase8.md)、[results/phase8_report.md](../results/phase8_report.md)、[ADR-0010](decisions/ADR-0010-phase8-potential-convention-metal-excitation-and-see.md)、[THIRD_PARTY_DATA.md](../THIRD_PARTY_DATA.md)。

> **范围声明**：本轮完成 P0 电势/功率一致性修复、OPEN-ADAS ADF04 Al I/Cu I 电子碰撞激发本地接入、Cu 实验 Ar⁺ SEE 锚点（CC BY 4.0）、文献 HiPIMS 工况代理基准和统计语义修复。**器件级/实验验证仍 BLOCKED**；文献 HiPIMS 基准是显式假设的代理基准，不是完整波形数字化或实验验证。OPEN-ADAS 原始文件与派生完整表只保存在 gitignored `data_local/`，不进入公开仓库。

## 1. P0 物理一致性修复

### 1.1 对地参考电势与离子轰击能量

统一约定（`discharge/power.py::ion_impact_energy_eV`）：

- `voltage_V`：靶电势相对接地的有符号值；溅射靶为负偏压（`voltage_V < 0`）。
- `plasma_potential_V`：等离子体势相对接地的非负值（`V_p >= 0`）。
- 单价正离子到靶的鞘层能量：`E_i = max(0, V_p - V_target)`；对 `V_target<0` 即 `E_i = |V_target| + V_p`。
- 例：靶 −350 V、等离子体势 +20 V → **370 eV**（此前实现为 `|V|−V_p = 330 eV`，已修正）。
- 活性正电流要求靶负偏压；正靶偏压或负 `V_p` 被拒绝。

### 1.2 电学功率闭合

`P_elec = |V_target| I` 为靶电源输入功率；`P_plasma_pot = V_p I` 为对地等离子体势内部势能交换（**Phase 9 起不再作为额外电源**）。IRM 逐样本满足：

- `P_ion_target + P_see_sheath = P_elec + P_plasma_pot = I E_i`，其中外电源通道 `P_ion_target_ext + P_see_sheath_ext = P_elec`
- Phase 9 修正：`P_see_e = η_see P_see_sheath_ext`，`P_other_e = η_other (P_elec - P_see_sheath_ext)`，从而严格 `0 ≤ P_abs ≤ P_elec`；Phase 8 原始实现曾用完整 `P_see_sheath` 导致低靶电压下超额，已在 Phase 9 修复（ADR-0011）。
- `hipims_electrical_consistency` 已按该恒等式更新；DCMS `operating_point_consistency` 同步使用 `E_i = V_p - V_target`。

## 2. 原子数据：OPEN-ADAS ADF04 Al I / Cu I 激发

- **来源与许可**：OPEN-ADAS（The ADAS Project, University of Strathclyde）Terms & Conditions：个人研究使用，不得再分发、商业化或未经书面许可纳入代码/系统；原始文件仅保存在 `data_local/sources/open_adas_al_cu_20261231/`，不入公开仓库。
  - Al I：`ic#al0.dat`（`adf04/cophps#al/dw/ic#al0.dat`），294 个能级（14 个低于电离阈值的束缚能级），24 条基态项到束缚激发态跃迁；源温度网格 100 K–2×10⁶ K。
  - Cu I：`ls#cu0.dat`（`adf04/copmm#29/ls#cu0.dat`），7 个低激发能级，5 条基态到激发态跃迁；源温度网格 500 K–5×10⁵ K。
  - SHA256 与 URL 见 `src/pvdplasmatwin/data/manifests/local_physical_sources_v0.1.json`。
- **独立速率路径**：ADF04 存储的是热平均有效碰撞强度 `Υ_{l→u}(T)`，不是能量分辨截面。新增 `RateProcess.rate_model="maxwellian_table"` 直接存储 Maxwell 速率表与逐温度有效能量损失，不伪造截面表、不混入 EEDF 截面积分路径：
  `q_{l→u}(T) = 8.629×10^-6 cm³ s⁻¹ · Υ_{l→u}(T) / (g_l √T[K]) · exp(−ΔE/Te)`（换算为 m³/s）。
  对基态精细结构（≤100 cm⁻¹）按统计权重平均，仅保留低于电离势的束缚上能级；有效激发能量损失为速率加权 ΔE。
- **本地标准数据集**（`scripts/ingest_local_physical_data.py` 生成，`origin=external`、`source_class=evaluated`、`redistributable=false`）：
  - `ar_metal_al_real_20261231`：`al_ionization`（NIFS ALADDIN，能量分辨截面）+ `al_excitation_lumped`（OPEN-ADAS ADF04 直接 Maxwell 表，阈值 3.431 eV，Te=3 eV 有效损失 4.095 eV，k=2.11×10⁻¹³ m³/s）。
  - `ar_metal_cu_real_20261231`：`cu_ionization` + `cu_excitation_lumped`（阈值 3.450 eV，Te=3 eV 有效损失 3.586 eV，k=2.39×10⁻¹³ m³/s）。
- **进入能量平衡**：`ArMetalGlobalModel` 与 `HipimsIrmModel` 在金属速率数据中存在约定过程 `<element>_excitation_lumped`（或靶 `excitation_process_id` 显式指定）时，把 `e n_e n_M (k_iz E_iz + k_exc E_exc(Te))` 计入电子能量方程；无该过程时保持旧行为。DCMS 实测（−350 V/2 A/Al 与 Cu 文献靶/实验 SEE 靶）：含激发时 `p_inelastic_metal` 显著增加且能量残差 <1×10⁻⁸；Al IRM 含激发周期解在最大 40 周期内收敛；Cu IRM 含 ADF04 激发在测试闭合下未收敛，已记录为限制（RHS 能量汇已核验）。

## 3. 表面数据：Cu 实验 Ar⁺ SEE

- **公开资产**：`src/pvdplasmatwin/data/manifests/ar_cu_buschhaus2022_see_target_v0.1.json`（`origin=external`、`source_class=experimental`、`redistributable=true`、CC BY 4.0）。
- **来源**：R. Buschhaus, M. Prenzel, A. von Keudell, *Plasma Sources Sci. Technol.* **31** (2022) 025017, DOI `10.1088/1361-6595/ac4c4c`。从可访问正文提取的清洁多晶 Cu 锚点：
  - `E_i < 300 eV`：势发射 `γ = 0.04 ± 0.01`；
  - `E_i = 800 eV`：清洁 Cu `γ = 0.07`（氧化 Cu 0.2、空气暴露 Cu 0.4 作为敏感性上界，不作默认）。
- **模型**：`MetalTarget.see_model="table"` 使用锚点线性插值，范围外端点截断；0–800 eV 外为有效近似，不是完整数字化曲线。该目标还保留 Gudmundsson 2020 文献溅射/自溅射幂律拟合参数（CC BY 4.0）。
- **Al SEE 阻塞**：Marcak et al. 2015（DOI `10.1063/1.4932309`）确认是 Al Ar⁺ 束实验（≤2 keV），但出版社闭源、无可复用的开放数值表，未编造数值；`DATA-AL-SEE` 仍为待许可/数据。

## 4. 文献 HiPIMS 基准（代理）

公开 manifest：`src/pvdplasmatwin/data/manifests/ar_al_cu_literature_hipims_benchmarks_v0.1.json`，显式区分“可从摘要/元数据确认的条件”和“本实现的代理假设”：

| 代理案例 | 来源 | 可确认条件 | 代理假设 | 结果（仅模型对比） |
|---|---|---|---|---|
| `al_raadu2011_proxy` | Raadu et al. 2011 PSST 20 065007, DOI `10.1088/0963-0252/20/6/065007` | Ar、100 µs 脉冲、15 cm 直径 Al 靶、IRM I | 0.5 Pa、−600 V 方波近似、峰值 10 A、IR 体积 1e-3 m³、其余闭合参数 | 收敛（20 周期），峰值 Te_IR=3.14 eV，ne_IR=5.2×10¹⁸ m⁻³，金属离子份额峰值 0.49 |
| `cu_gudmundsson2022_proxy_j0p9` | Gudmundsson et al. 2022 Surf. Coat. Technol. 442 128189, DOI `10.1016/j.surfcoat.2022.128189` | Cu、约 0.5 Pa、峰值电流密度 0.9–1.3 A/cm²、三组历史实验；摘要报告 Cu⁺ 主导靶电流、背吸引 44–50%、电离概率 61–69%、离化通量份额 32–40% | 靶面积 0.00111 m²（使 10 A 对应 0.90 A/cm²）、−600 V、100 µs、其余闭合参数 | 收敛（11 周期），峰值 Te_IR=2.77 eV，ne_IR=1.78×10¹⁹ m⁻³，金属离子份额 0.82；**使用旧 ALADDIN 电离数据集 + 通用文献 SEE 拟合**（含 ADF04 激发/实验 SEE 的 Cu IRM 未收敛） |

**明确限制**：Raadu 2011 与 Gudmundsson 2022 全文/图数据在本环境未能机器访问（出版社付费墙/仓库反爬），没有数字化实测 V(t)、I(t) 或完整几何参数。因此这些案例是**可复现的文献工况代理模型对比**，不构成完整波形复现或实验验证；不能据此声称器件级验证通过。

## 5. 统计语义修复

Phase 7 报告中 `benchmark_ionization_dataset_comparison.csv` 同时有 `max_over_min_ratio` 与 `spread_relative=(max-min)/min`。之前报告把后者（最大 1.49，即 149%）误写成“最大/最小比 1.49”。现已分别命名并报告：三套 Ar 电离数据在 Te=1–5 eV 的 `max_over_min_ratio` 为 `1.37–2.49`，最大相对差 `(max-min)/min` 为 `149%`（Te=1 eV）。

## 6. 数据状态与剩余阻塞

- Phase 8 相关更新见 `data_requirement_registry_v0.1.json` 的 `phase8_status` / `phase8_evidence`：
  - Al/Cu 激发：`partially_acquired_callable`（仅激发；弹性/电荷交换仍缺）。
  - Cu SEE：`partially_acquired_callable`（清洁表面锚点；氧化/污染曲线与更高能区未数字化）。
  - 文献基准：`partially_acquired_callable`（代理工况；非完整波形/几何复现）。
  - 等离子体势：`theoretically_supplemented`（符号/功率闭合已修正；Vp 仍为有效输入）。
  - Ar* 步进电离/淬灭：仍 `no_reliable_data`（纯 Ar 可选 Ar* 池契约保留，未伪造速率）。
  - Al SEE、真实波形、N₂/AlN 表面参数、校准观测等：仍阻塞。
- 器件级物理验证：仍 **BLOCKED**。

## 7. 可复现命令

```bash
# 本地 raw 文件放置于 data_local/sources/ 后（见 local_physical_sources_v0.1.json）
python scripts/ingest_local_physical_data.py
python scripts/run_phase8_validation.py --require-local-data

# 新本地示例（需本地数据）
python -m pvdplasmatwin.cli run-case --config examples/configs/local_only/condition_ar_al_dcms_real_with_metal_excitation_v0.1.json --output-dir out/phase8_al_dcms
python -m pvdplasmatwin.cli run-case --config examples/configs/local_only/condition_ar_cu_dcms_real_experimental_see_v0.1.json --output-dir out/phase8_cu_dcms
```

公开 CI 无 `data_local/` 时 Phase 8 脚本只执行 P0/统计/公开 SEE 接口检查；完整本地检查由本机生成 `results/phase8/`（不含 raw 数据）。
