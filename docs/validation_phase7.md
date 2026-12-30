# Phase 7 验证与验收（物理数据接入与独立基准）

更新：2026-12-30。**总体状态**：模块级独立物理数据/模型基准通过；器件级/完整装置物理验证 **BLOCKED**。Gate：`PASS_FOR_NUMERICAL_AND_INDEPENDENT_MODULE_BENCHMARK_SCOPE_DEVICE_VALIDATION_BLOCKED`。结果：[results/phase7_report.md](../results/phase7_report.md)、[results/phase7_validation_summary.json](../results/phase7_validation_summary.json)。复跑：`python scripts/run_phase7_validation.py --require-local-data`（需先本地摄取，见 [phase7_data_and_benchmarks.md](phase7_data_and_benchmarks.md)）。公开 CI 无本地受限数据时脚本自动运行接口模式并返回 `PASS_FOR_INTERFACE_SCOPE_LOCAL_PHYSICAL_DATA_ABSENT`。

> **验证范围分层**：
> - **数值验证**：闭合恒等式、求解器、格式/往返、UI/CLI 接口（PASS）。
> - **独立物理数据/模型基准（模块级）**：真实外部截面/速率数据（本地受限）、CC BY 4.0 文献溅射/SEE 拟合、独立数值积分/独立 ODE 程序、Gudmundsson 2020 开放获取综述量级范围（PASS，附条件差异与缺项）。
> - **器件级物理验证**：**BLOCKED（未执行）**；无完整许可装置数据集，不把模块级/合成结果宣传为真实装置验证。

## 1. Phase 7 验收检查（本地完整模式 11/11 PASS，约 90 s）

| ID | 验证类型 | 内容 | 关键实测 | 判据/证据 |
|---|---|---|---|---|
| P7-CLOSEOUT-01 | 收口治理 | Phase 6 收口：非零 Vp/±V 极性、origin/source_class 一致性、波形+有效闭合可信度、CLI/config/run-record/导出源码一致 | `E_i=Vp-V_target`：-350 V 靶 +20 V 等离子体 → 370 eV；Vp<0 与正靶偏压拒绝；不一致 origin/source_class 拒绝；合成波形/闭合物类 `synthetic`、外部实验波形进入组件；CLI/config/run-record 与状态可信度一致 | 全部通过；`tests/discharge/test_phase7_sign_convention.py`；`tests/test_phase7_benchmark_gate.py` |
| P7-DATA-01 | 真实数据摄取 | 5 个本地真实数据集 SHA256 校验/标准 manifest 加载；27 项登记 Phase 7 状态完整；raw 未入库 | 5 数据集（IEEJ/Puech/ALADDIN Al-Cu/ALADDIN ArI/ArII）；raw hash 全匹配；`git ls-files data_local` 为空；状态计数 acquired=9/source_found=2/theory=6/missing=10 | 全部通过；`tables/local_physical_assets.csv`、`phase7_data_requirement_status.csv` |
| P7-RATE-01 | 独立物理数据基准 | 独立解析 EEDF 细网格积分 vs 生产 Maxwell 积分；三套真实 Ar 电离数据集对比；本地 ArSpecTwin 软件交叉核验 | 独立积分最大相对差 3.47%（Te=1 eV 近阈，Te≥2 eV <1%）；Ar k_iz 最大/最小比值 1.37–2.49，最大相对差 `(max-min)/min` 149%（Te=1 eV）；ArSpecTwin 14 过程/322 点中位差 0.074%、p95 0.89%、最大 5.48% | 最大积分差 <5%；ArSpecTwin 中位<1%、p95<5%、max<10%；`tables/benchmark_rate_integration*.csv/json` |
| P7-AR-01 | 纯 Ar 模型基准 | 真实 IEEJ/Puech 纯 Ar 稳态 vs 合成；独立直接求解器对比 | IEEJ Te=2.7608 eV、ne=1.986e17 m⁻³；Puech Te=2.7839 eV、ne=1.909e17 m⁻³；独立解 Te/ne 相对差 3.0e-4/9.0e-4、残差在 1e-8 量级；实数据状态 `mixed`，合成 `synthetic_benchmark` | 稳定/残差<1e-8/往返；独立求解差<1%；`tables/benchmark_pure_ar_*.csv/json`、`states/pure_ar_*` |
| P7-DCMS-01 | Ar–Al/Cu 模型基准 | IEEJ/Puech Ar + ALADDIN Al/Cu 电离 + CC BY 文献靶拟合 vs 合成基线 | Al(IEEJ) Te=2.5145 eV、ne=8.294e17、metal frac=0.0936；Cu Te=2.3656 eV、ne=1.947e18、frac=0.3576；靶拟合公式误差 0；合成 vs 文献靶差 Al +9.3%/+45.3% (300/500 eV)、Cu −41.5%/−20.4% | 全部稳定/残差<1e-8/Mode B 一致性通过；公式误差<1e-12；`tables/benchmark_dcms_*.csv`、`benchmark_literature_target_*` |
| P7-HIPIMS-01 | HiPIMS 真实/文献基准 | 真实数据基线收敛/有效域/初始态敏感性/文献范围 | 峰值 Te_IR=3.131 eV、ne_IR=8.567e18 m⁻³；闭合 5.7e-7；有效域占比 1.000（合成 0.195，即原 80.5% 低于域）；初始态差 1.74e-4；Gudmundsson 2020 IR ne 1e18–1e19 范围内（0.2 vs 1–4 A/cm² 工况差异注明） | 收敛/闭合≤1e-5/有效占比≥0.95/初始态差<1e-3/文献范围含基线；`tables/benchmark_hipims_baseline.json`、`...literature_check.json` |
| P7-HIPIMS-02 | 数值稳定性/UQ | 多功率、多气压、多脉宽扫描 + 关键闭合 ±15% 不确定度 + 周期残差 | 7 个工况全部收敛/闭合≤1.6e-6/有效占比 1.0；8 个 ±15% 扰动全部收敛；峰值 ne 范围 7.68e18–9.45e18 m⁻³；周期残差与能量不平衡记录于表 | 全部收敛/闭合≤1e-5/有效占比≥0.95；`benchmark_hipims_cases.csv`、`...cycle_residuals.csv`、`...closure_uncertainty.csv` |
| P7-BOHM-01 | 诊断分布 | DCMS 6 个电压/气压工况与 IRM 7 个工况 Bohm/输入电流比值分布 | DCMS ratio 0.609–0.958（中位 0.777）；IRM 活跃期中位 0.520–1.542（h_t=0.5，7 工况）；均有限正且非强制为 1 | DCMS≥6/IRM≥5 工况有限正；`benchmark_bohm_current_distribution.csv` |
| P7-SURFACE-01 | 独立程序基准 | 独立手写 Berg Radau 积分器 vs 生产求解器；文献靶公式独立核验 | 状态最大相对差 3.04e-11，沉积通量相对差 0；靶拟合公式误差 0 | 状态差<1e-3、通量<1e-9、公式<1e-12；`benchmark_surface_independent_solver.json` |
| P7-INTEROP-01 | 互操作契约 | 真实纯 Ar/Ar–Al DCMS/Ar–Al HiPIMS -> ArSpec CR 请求物理语义 | 纯 Ar 1 条（EEDF 可用）；DCMS 1 条（EEDF 可用）；HiPIMS 82 条时间×分区（EEDF 不可用）；Ar/Ar+/总数/ne/Te 与源状态逐一相等；Ar* 非光谱；spectral_forward=false | 全部语义核对通过；`interop/*.json`、`docs/interop/sample_arspec_cr_request_real_ar_v0.1.json` |
| P7-UI-01 | 软件 UI 集成 | AppTest 本地真实 manifest 加载与纯 Ar/DCMS 计算 | 0 异常/0 错误；状态 dataset_id 为本地 IEEJ/ALADDIN；目标 `source_class=literature`；预览/状态可信度 `mixed_synthetic_external_sources` | 通过；`tables/ui_phase7_local_assets.json` |

## 2. 数值 / 独立物理 / 器件级验证分开统计

| 体制 | 状态 | 范围 |
|---|---|---|
| 数值验证 | **PASS** | 闭合恒等式、求解器收敛、格式/往返、UI/CLI 源一致性（含 Phase 1–6 回归） |
| 独立物理数据/模型基准（模块级） | **PASS** | 真实截面/速率积分、纯 Ar、Ar–Al/Cu DCMS、HiPIMS 真实数据+开放文献范围、文献靶溅射/SEE 拟合、独立表面 ODE 程序；均为模型/数据级，不是完整装置验证 |
| 器件级/完整装置物理验证 | **BLOCKED（未执行）** | 无许可且字段完整的装置数据集（几何+波形+实测等离子体量）；不声称真实装置验证 |

## 3. Phase 1–6 回归

- 全量 pytest、Phase 1–6 验证脚本保持不变通过（2026-12-30 本机：242 项全部通过，含 Phase 7 新增 18 项；公开 CI 中本地受限数据测试按环境跳过，其余通过）。
- Phase 6 收口修复（Task 0）已纳入并通过：`origin/source_class` 一致性校验、波形/有效闭合可信度、非零 Vp/极性测试、CLI/config/UI/导出源一致性。

## 4. 实际数据接入率与剩余阻塞

| 分类 | 数量（27 项） | 说明 |
|---|---:|---|
| 已获取并可被核心求解器/API 实际调用 | 9 | Ar momentum/excitation/ionization（本地受限 IEEJ/Puech/ALADDIN）、Al/Cu 电离（本地 ALADDIN）、Al/Cu 溅射/自溅射（CC BY 文献拟合）、标准摩尔质量 |
| 已找到来源且需许可/用户授权 | 2 | Al/Cu 表面专属 SEE（仅有通用金属 0.07/0.16 范围） |
| 已通过理论/有效模型补足 | 6 | 壁面损失、储气交换、金属损失、IR 交换、稀薄化、Maxwell EEDF（有效闭合/理论假设，非测量） |
| 确实无足够可靠数据（附依据） | 10 | Ar* 步进/淬灭、Al/Cu 激发/弹性/电荷交换、η_abs、SEE/加热拆分、等离子体势、N₂/AlN 表面参数、真实波形、真实 Mode C 观测、完整器件级基准 |

**主要阻塞**：
1. 器件级/完整装置物理验证：缺少完整许可文献/实验数据集；当前仅有模块级对比。
2. 真实材料/表面数据：Al/Cu 激发/弹性/电荷交换、表面专属 SEE、N₂/AlN 表面参数。
3. 有效输运/闭合参数未标定（壁损失、气相交换、金属损失、η_abs、IRM 加热拆分/稀薄化/自-溅射标量比）；虽做 ±15% 敏感性扫描，仍属合成 effective closure。
4. 真实 HiPIMS 波形与真实诊断（OES/吸收/电学）未接入；HiPIMS 文献对比存在工况/电流密度差异且无数字化曲线。
5. 生产默认 600 点 EEDF 在低 Te 近阈电离的最高 ~3.5% 离散误差；建议后续统一提升积分网格并重冻结基准。
6. 许可：项目代码已采用 MIT License（`LICENSE`，所有者 2026-12-30 确认）；新增真实数据均本地受限/需引用；CC BY 4.0 文献靶参数已在 manifest/`THIRD_PARTY_DATA.md` 注明归属，MIT 不覆盖本地受限或第三方数据。

## 5. 下一轮建议（需用户确认后另立）

- 获取许可的 Al/Cu 表面特定 SEE/溅射数据、N₂/AlN 真实表面参数与完整 HiPIMS 装置数据后开展器件级验证；
- 升级 Maxwell EEDF 积分网格并重冻结阶段性基准（同时评估对 Phase 1–6 数值结果影响）；
- 将多阈值激发能级结构引入（多组激发/能量损失）并做能量平衡影响分析；
- 若需光谱对接，另立 ArSpecTwin 光谱正演/标定任务，保持 `arspec_cr_request` 文件契约与运行期独立。
