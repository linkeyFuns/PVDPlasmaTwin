# Phase 3 验证与闸门（双区 HiPIMS IRM，周期波形）

更新：2026-12-30。**总体状态：Phase 3 在合成基准范围内完成；G3 状态 `PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`。** 结果：[results/phase3_report.md](../results/phase3_report.md)、[results/phase3_validation_summary.json](../results/phase3_validation_summary.json)。运行：`python scripts/run_phase3_validation.py`（约 17 s）。

> 全部验证使用内置**合成** Ar/Al 速率数据、合成 Al 靶闭合参数与合成梯形脉冲波形；未使用真实 HiPIMS 波形/材料数据，未进行真实装置验证。文献范围（Raadu et al. 2011；Gudmundsson 2020 等 HiPIMS IRM/综述背景）仅作量级/趋势合理性核对，不作标定。余辉 Te 低于 W1 合成速率适用域标记 1 eV 的部分属于数值外推并已显式标注。

## 1. G3 验收检查（脚本 8/8 PASS）

| ID | 内容 | 实测关键值 | 判据/证据 |
|---|---|---|---|
| P3-WAVEFORM-01 | 周期波形与电学/加热拆分恒等式 | `P_ion_target+P_see_sheath=P_elec+P_plasma_pot`（`P_plasma_pot=V_p I`）、`P_abs=P_see_heat+P_other_heat≤P_elec`、`I=eA_t(1+γ)Γ_t`、`P_abs` 拆分到两区等最大相对误差均为 0；周期端点一致、电流非负 | 全部误差 `<1e-12`；`tables/waveform_power_partition_baseline.csv` |
| P3-PERIODIC-01 | 周期稳态收敛与闭合恒等式 | 20 周期收敛；最终周期最大对数状态变化 `5.32e-5`；电子/Ar/金属/能量闭合 `7.75e-8 / 7.22e-9 / 3.08e-7 / 1.22e-7`；脉冲能量不平衡 `1.23e-7` | 状态变化 ≤1e-4，闭合与能量不平衡 ≤1e-5；`tables/period_convergence_baseline.csv`、`period_metrics_baseline.json` |
| P3-ENERGY-01 | 脉冲能量闭合与电学/SEE/加热拆分 | 输入/损失 `0.093553 / 0.093553 J`；闭合 `1.22e-7`、不平衡 `1.23e-7`；电学能量 `0.470003 J`（离子靶 `0.392414`、SEE 鞘层 `0.077589`、等离子体势 0）；吸收 `0.093554 J`（占电学 `0.199`），其中 SEE 加热 `0.054312 J`（占吸收 `0.581`）；稠密网格吸收积分与 ODE 输入相对差 `~8e-6` | 闭合/不平衡 ≤1e-5；拆分恒等式 <1e-12；SEE 份额∈(0,1)；`tables/energy_partition_baseline.csv` |
| P3-PHYSICS-01 | 稀薄化、自溅射、SEE 加热与金属离子富集 | 峰值 IR Te=3.128 eV、bulk Te=2.908 eV；IR ne 峰值 `1.582e19 m^-3`；IR 金属离子份额峰值 `0.341`（合成 Phase 2 DCMS Al 参考 `0.0853`）；IR Ar 耗损 `0.208–0.513`；自溅射份额峰值 `0.381`；有效产额峰值 `1.340`（> Ar 产额 1.2545 @600 V）；SEE 占吸收 `0.581` | 耗损∈[0.05,0.90]；自溅射份额∈(0.1,1)；有效产额>Ar 产额；金属份额>1.5×DCMS；峰值 Te∈[1,5] eV；`tables/summary_baseline.json`、`dcms_reference_al.json` |
| P3-EXPORT-01 | 时间分辨双区 PlasmaState 导出/往返 | zones `IR,bulk`；201 时刻；物种 `Ar,Ar+,Al,Al+`；`eedf=None`；两区准中性误差 0；两区吸收功率之和误差 0 W；schema 0.1.0 不变；provenance 含周期收敛/闭合、SEE、稀薄化、自溅射闭合；`metal_spectra_or_cr_included=false` | 契约/往返通过；`tables/export_summary_phase3.json`、`states/ar_al_hipims_irm_periodic.json` |
| P3-TREND-01 | 低/基准/高功率三工况趋势 | 低(V=-500,I=5)→基准(-600,10)→高(-700,12)：峰值 ne `4.65e18→1.58e19→2.63e19 m^-3`；IR 耗损 `0.260→0.513→0.639`；有效产额 `1.095→1.340→1.568`；吸收/SEE 每脉冲能量 `0.0362/0.0194→0.0936/0.0543→0.1398/0.0863 J` 均严格增加；IR 金属离子份额 `0.286→0.341→0.326`（高功率略低于基准）、自溅射份额 `0.324→0.381→0.366`（略非单调） | 三工况全部收敛/闭合 ≤1e-5，6 项指标严格单调；金属份额>1.5×DCMS；自溅射>0.1；`tables/trend_cases.csv`、`figures/phase3_trends.png` |
| P3-LIT-01 | 文献量级/趋势核对（定性/量级，合成模型） | 脉冲 100 µs；重频 1 kHz；|V| 500–700 V；峰值电流密度 0.10–0.24 A/cm²；峰值 IR Te 3.13–3.19 eV；IR ne `4.65e18–2.63e19 m^-3`；IR 耗损 26–64%；金属离子份额 0.29–0.34 vs DCMS 0.085；自溅射份额 0.32–0.38；SEE 加热占吸收 0.53–0.60 | 各量级/趋势与宽泛 HiPIMS 文献背景一致（高功率耗损 64% 笔记为模型高值）；无 inconsistent；`tables/literature_order_of_magnitude_check.csv`、`literature_order_of_magnitude_meta.json` |
| P3-FINITE-01 | 有限域登记 | 6 个验证域 + 8 项排除，均有条件/证据/说明 | `tables/phase3_finite_domain_registry.csv` |

## 2. 双区模型与周期求解关键数值（基线，合成 Al）

- 工况：周期 1 ms、脉冲 100 µs、上升/下降 10 µs、电流延迟 10 µs、V_on=-600 V、I_peak=10 A；IR 1 L、bulk 9 L、靶 50 cm²、bulk 壁面 500 cm²、p=0.5 Pa、T_g=300 K；`eta_see=0.7`、`eta_other=0.1`、`f_other_ir=0.5`、`self_sputter_yield_ratio=1.2`、`rarefaction_coupling=10`。
- 周期解（20 周期，初始态 `ne=1e15 m^-3, Te=2 eV`）：最终输出 201 采样点；两区同时处于 W1 合成 Te∈[1,5] eV 标记内的采样占比 `0.194`；脉冲活跃期峰值 Te 在 [1,5] eV 内，余辉 Te 最低约 0.063 eV（IR）/0.418 eV（bulk），明确作为合成外推标注。
- 能量：每脉冲电学 `0.4700 J`、吸收 `0.09355 J`（`0.199`）；SEE 加热 `0.05431 J`（占吸收 `0.581`）；脉冲能量输入≈损失（不平衡 `1.23e-7`）；T=1 ms 时周期解累计能量闭合 `1.22e-7`。

## 3. 有限域登记摘要（6 域 + 8 排除）

完整表：`results/phase3/tables/phase3_finite_domain_registry.csv`。

**验证域**：D1 基线周期 Al 脉冲；D2 时间分辨双区导出（IR/bulk，`eedf=None`，schema v0.1）；D3 脉冲电学/SEE/加热拆分与闭合；D4 有效 IR/bulk 输运、气体稀薄化与自溅射闭合；D5 低/基准/高功率趋势矩阵与定性文献核对；D6 脉冲活跃期 Te∈[1,5] eV 合理性窗口（余辉低于 1 eV 为合成外推并标记）。

**明确排除**：E1 真实 HiPIMS 装置波形/真实装置验证/闭环控制；E2 真实 Ar/Al 截面与靶产额/SEE 数据；E3 空间/2D/3D/PIC-MCC/鞘层分辨/磁场与磁控几何；E4 金属 CR/光谱与 ArSpecTwin 耦合；E5 反应溅射/N₂/Berg/靶中毒（Phase 4）；E6 余辉 Te 低于 1 eV 合成适用域标记的低 Te 外推；E7 第一性原理气体加热/膨胀、金属弹性/激发/电荷交换/长寿命态/自溅射离子能量沉积；E8 任意非周期/不规则/AC/RF 波形与非离子主导靶电流分解。

## 4. 复跑与平台环境

```bash
python -m pytest -q
python scripts/run_phase3_validation.py
python -m pvdplasmatwin.cli hipims-periodic --target Al --state-out out/hipims.json
python -m pvdplasmatwin.cli validate-state out/hipims.json
```

本机（2026-12-30，Python 3.13）：`run_phase3_validation.py` 8/8 PASS，约 17.2 s；pytest 结果见交付记录/CI（Phase 1/2 既有测试保持通过）。CI 运行 Phase 1/2/3 验证脚本与金属/HiPIMS CLI smoke。

## 5. 开放项（不阻塞合成范围 G3）

1. 真实 HiPIMS 波形/实验观测与真实 Al/Cu 材料数据未使用；无真实装置定量验证。
2. 双区 0D 有效闭合（输运、稀薄化、SEE 热化、自溅射、损失面积）需真实数据标定；余辉低 Te 区域属于合成外推。
3. 高功率工况 IR 金属离子份额/自溅射份额略非单调，说明简化闭合的局限，未强行调成单调趋势；需进一步物理/数据约束。
4. `PlasmaState v0.1` 无逐时间/逐区 EEDF；时间分辨导出 `eedf=None`（ADR-0005）。若未来需要 EEDF 时间/分区存储，需升 schema 版本并加 ADR/迁移。
5. Phase 4（反应溅射、N₂、Berg 表面耦合）尚未启动，需用户明确确认；金属 CR/光谱仍另立任务。

**G3 判定**：IRM 周期收敛、脉冲能量闭合、已发表工况趋势/量级核对、时间分辨 PlasmaState 导出与契约决策均完成 → **PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE**（合成基准范围）；进入 Phase 4 前需用户明确确认。
