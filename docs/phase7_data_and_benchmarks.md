# Phase 7 物理数据接入与独立基准（Physics Data & Reference Benchmark）

更新：2026-12-30。相关：[validation_phase7.md](validation_phase7.md)、[results/phase7_report.md](../results/phase7_report.md)、[ADR-0009](decisions/ADR-0009-phase7-physical-data-and-independent-benchmarks.md)、[phase7_web_data_search.md](phase7_web_data_search.md)、[license_review.md](license_review.md)。摄取脚本：[scripts/ingest_local_physical_data.py](../scripts/ingest_local_physical_data.py)；解析模块：[src/pvdplasmatwin/data/external.py](../src/pvdplasmatwin/data/external.py)。

> **数据分层与许可声明**：项目原创代码与自制合成资产采用 **MIT License**（根目录 `LICENSE`，所有者 2026-12-30 确认），但 MIT **不覆盖**第三方数据；本轮接入的真实外部物理数据（LXCat Puech、NIFS/IEEJ、NIFS ALADDIN）均为**本地受限/仅本地研究使用**，原始文件与完整派生截面表保存在 gitignored 的 `data_local/`，**不进入公开仓库**；公开仓库只包含解析/摄取脚本、来源/许可/哈希元数据、CC BY 4.0 文献拟合参数（带引用）与基准汇总结果。`data_local` 数据在公开 CI 中不可用，CI 仅运行接口/回归检查。第三方数据归属与边界见 [THIRD_PARTY_DATA.md](../THIRD_PARTY_DATA.md)。

## 1. 实际接入的数据资产

元数据登记：`src/pvdplasmatwin/data/manifests/local_physical_sources_v0.1.json`（来源、URL、引用、许可、raw 文件 SHA256、本地路径）。本地摄取输出（`data_local/rates/`，`origin=external`、`source_class=evaluated/literature`、`redistributable=false`）：

| 数据集 | 来源与引用 | 原始数据 | 解析/模型映射 | 适用域与限制 |
|---|---|---|---|---|
| `ar_nifs_ieej_20261224` | NIFS/IEEJ 推荐 Ar 电子碰撞截面集，IEEJ Technical Report #853 (2001) | `data_local/sources/nifs_ieej_ar_20261224/Ar.dat`，sha256 `286d71c1…` | 1 elastic + 6 excitation 逐级截面求和为 lumped（阈值 11.549 eV，Te=3 eV 速率加权有效能量损失 12.642 eV）+ ionization（15.755 eV）；单位 1e-20 m² | 截面表 0–120/100 eV；声明 Maxwell 速率有效域 Te=[0.03,5] eV；低能余辉 Te≥0.07 eV 落在域内；Maxwell EEDF 为假设 |
| `ar_lxcat_puech_20260911` | LXCat Puech 数据库，Puech & Torchin, J. Phys. D 19, 2309 (1986)；2026-09-11 获取 | `data_local/sources/lxcat_puech_20260911/lxcat_puech_ar_complete_20260911.txt`，sha256 `8d46eb21…` | 42 过程：1 elastic + 40 excitation 求和 lumped（阈值 11.548 eV，有效损失 12.938 eV）+ 1 ionization（15.8 eV）；m² | 原始许可禁止再分发/商业使用；截面 0–150/200 eV；Te=[0.03,5] eV 声明；同样存在集总激发有效能量损失近似 |
| `ar_metal_nifs_aladdin_20261230` | NIFS ALADDIN；Al I BELFAST (JPCRD-17/88)，Cu I LOTZ (A.P.J.SUPP-14/67)；2026-12-30 获取 | `aladdin_al1_ion_10582.html`（`1f54fa0d…`）、`aladdin_cu1_ion_77189.html`（`8215ebb8…`） | `al_ionization` / `cu_ionization`；cm²→m²；重复阈值能量点求平均；阈值 6.0/7.73 eV | 本地仅研究引用；NIFS 再分发需复核；表至 1 MeV；Te=[0.03,5] eV 声明 |
| `ar_ionization_nifs_aladdin_20261224` | NIFS ALADDIN Ar I BELFAST | `aladdin_ar1_ground_ionization_20707.html`（`0ace0088…`） | `ar_ionization`（独立基准，不用于默认求解） | 本地仅研究引用 |
| `ar_plus_ionization_nifs_aladdin_20261224` | NIFS ALADDIN Ar II BELFAST | `aladdin_ar2_ground_ionization_20842.html`（`283d3ccf…`） | `ar_plus_ionization`（独立基准；当前求解器未跟踪 Ar²⁺） | 本地仅研究引用 |

**公开仓库新增的文献靶闭合资产**：`src/pvdplasmatwin/data/manifests/ar_al_cu_literature_targets_v0.1.json`（`origin=external`、`source_class=literature`、CC BY 4.0，引用 J. T. Gudmundsson, *Plasma Sources Sci. Technol.* **29** (2020) 113001, DOI `10.1088/1361-6595/abb7bd` Table 1 转引 Anders 2010 TRIM 拟合）：

- Ar⁺→Al：`Y = 0.0296 E^0.512`；Al⁺→Al 自溅射：`Y = 0.1042 E^0.370`；
- Ar⁺→Cu：`Y = 0.1421 E^0.468`；Cu⁺→Cu 自溅射：`Y = 0.0691 E^0.556`；
- SEE：Gudmundsson 2020 §7.5 引用的 Phelps/Petrović 拟合在 400 eV 对清洁/污染金属给出 0.07/0.16；本资产采用通用清洁金属参考 0.07@400 eV 并记录污染表面 0.16 为敏感性范围；**不是 Al/Cu 表面专属曲线**，`gamma_see_max=0.3` 为模型截断。
- `MetalTarget` 新增 `sputter_model="power_law_fit"` 及 `self_sputter_fit_a/b`，保持原 `threshold_power` 合成闭合兼容。`retained effective closures`（壁面损失、储气交换、金属损失、η_abs、IRM 加热拆分/稀薄化/自执行标量比等）仍为**合成有效闭合组件**，因此含真实数据的导出状态可信度为 `mixed_synthetic_external_sources`，不是已验证物理状态。

**如何重建本地数据**（需先合法获取并放置本地 raw 文件；仓库不提供受限 raw 文件）：

1. 将下列 raw 文件放置到 `data_local/sources/` 对应路径并核对 SHA256（见 `local_physical_sources_v0.1.json`）：
   - Puech：`data_local/sources/lxcat_puech_20260911/lxcat_puech_ar_complete_20260911.txt`（从 LXCat 许可访问后本地保存；本机从用户已有 ArSpecTwin 本地受限数据复制）；
   - NIFS/IEEJ：`data_local/sources/nifs_ieej_ar_20261224/Ar.dat`（`http://dpc.nifs.ac.jp/DB/IEEJ/datafiles/Ar/Ar.dat`）；
   - NIFS ALADDIN：`data_local/sources/nifs_aladdin_ar_20261224/aladdin_ar1_ground_ionization_20707.html`、`...ar2...20842.html`；`data_local/sources/nifs_aladdin_al_cu_20261230/aladdin_al1_ion_10572...`（实际路径 `aladdin_al1_ion_10582.html`、`aladdin_cu1_ion_77189.html`）；URL 见元数据 manifest。
2. 运行 `python scripts/ingest_local_physical_data.py`（验证 raw SHA256、解析、生成 `data_local/rates/*.manifest.json/.data.json` 与 `data_local/ingest_report_phase7.json`）。
3. CLI/UI 使用 `--allow-restricted-local` 与显式 `data_local/rates/...manifest.json` 路径；本地示例配置在 `examples/configs/local_only/`。

## 2. 27 项需求登记的实际处理状态

完整表：`results/phase7/tables/phase7_data_requirement_status.csv`；汇总：`acquired_callable=9`，`source_found_license_pending=2`，`theoretically_supplemented=6`，`no_reliable_data=10`（`phase7_status_vocabulary` 见 registry manifest）。

- **已获取并可被核心求解器实际调用（9）**：Ar momentum/excitation/ionization（IEEJ/Puech/ALADDIN）、Al/Cu 电离（ALADDIN）、Al/Cu 溅射与自溅射（CC BY 文献拟合）、标准摩尔质量物理常数；其中 Ar/Cu/Al 真实碰撞数据为**本地 only**，求解器可通过显式 manifest 实调用（已由 CLI/配置/UI 验证）。
- **已找到来源且需要许可/用户授权（2）**：Al/Cu SEE（仅通用清洁/污染金属 0.07/0.16 范围，缺少材料表面专属数据与再分发许可）。
- **已通过理论/有效模型补足（6）**：壁面损失、储气交换、金属损失、IR 交换、稀薄化、Maxwell EEDF（显式理论/有效闭合假设；不是伪造测量）。
- **确实不存在足够可靠数据（10）**：Ar* 步进/淬灭、Al/Cu 激发/弹性/电荷交换、η_abs、SEE/其他加热拆分、等离子体势、N₂/AlN 表面参数、真实波形、真实 Mode C 观测、完整器件级文献基准；每项在 registry 中附有依据，未用合成数据冒充。

## 3. 独立基准方法与结果摘要

所有表格在 `results/phase7/tables/`，完整叙述见 `results/phase7_report.md`：

1. **截面与速率积分**（`benchmark_rate_integration.csv`、`benchmark_rate_integration_summary.json`）：独立手写 log-log 插值 + 解析 Maxwell EEDF 细网格积分 vs 生产 `RateDataset`（600 点 EEDF）。Te=1/2/3/5 eV 最大相对差 `3.47%`（出现在 Te=1 eV 近阈 Ar 电离，源于生产 600 点 EEDF 离散；Te≥2 eV 时 `<1%`）；即生产默认积分存在可见的低 Te 近阈离散误差，后续可提高默认 EEDF 网格或自适应积分（本轮不破坏冻结基准，明确记录）。三套真实 Ar 电离数据集在 Te=1–5 eV 的 `k_iz` 最大/最小比值范围为 `1.37–2.49`，对应最大相对差 `(max-min)/min` 为 `149%`（Te=1 eV；真实评估数据差异，非单一真值）。本地 ArSpecTwin 预计算 Puech 14 个映射激发过程/322 点交叉核验：中位相对差 `0.074%`、95 分位 `0.89%`、最大 `5.48%`（低速率近阈点；仅本地独立软件参考，不形成运行期依赖）。
2. **纯 Ar 全局模型参考案例**（`benchmark_pure_ar_global_model.csv`、`benchmark_pure_ar_independent_solver.json`）：IEEJ -> Te=2.7608 eV、ne=1.986e17 m⁻³；Puech -> Te=2.7839 eV、ne=1.909e17 m⁻³；独立直接求解器使用解析 EEDF 积分与自写方程，与生产 IEEJ 结果 Te/ne 相对差 `3.0e-4`/`9.0e-4`，粒子/能量残差 `<1.9e-8`。合成基准仍在 Te≈2.749 eV、ne≈2.269e17 m⁻³。
3. **Ar–Al/Cu DCMS 参考案例**（`benchmark_dcms_real_and_synthetic.csv`、`benchmark_literature_target_closure.json`）：Al（IEEJ+ALADDIN+文献靶）Te=2.5145 eV、ne=8.294e17 m⁻³、metal ion fraction 0.0936、Y_sputter=0.594；Cu（IEEJ+ALADDIN+文献靶）Te=2.3656 eV、ne=1.947e18 m⁻³、metal ion fraction 0.3576、Y=2.346；合成基线分别为 Al Te=2.4850/ne=9.739e17/frac=0.0853、Cu Te=2.4085/ne=1.954e18/frac=0.2194。真实金属电离率显著改变金属离子份额（Cu +63% 相对合成）与等离子体状态。文献靶公式核验最大相对差 0；合成靶与文献靶相对差：Al 300/500 eV +9.3%/+45.3%，Cu 300/500 eV −41.5%/−20.4%（显示原合成靶闭合偏差，不能用于真实材料预测）。
4. **HiPIMS IRM 真实数据与文献案例**（`benchmark_hipims_baseline.json`、`benchmark_hipims_cases.csv`、`benchmark_hipims_literature_check.json`）：真实 IEEJ+ALADDIN+文献靶基线 27 周期收敛，峰值 Te_IR=3.131 eV、ne_IR=8.567e18 m⁻³，脉冲闭合 `5.7e-7`；真实数据有效域 `[0.03,5] eV` 内采样占比 **1.000**（合成基准仅 **0.195**，即原约 80.3% 低于 `[1,5] eV` 标记；真实数据截面覆盖低能端并通过显式 0.03 eV 下端解决低 Te 余辉有效性，但 Maxwell EEDF 仍为假设）。Gudmundsson 2020 开放获取综述报告 IR 峰值 ne 1e18–1e19 m⁻³（对应 1–4 A/cm²），本基线 0.2 A/cm² 也落在此宽范围内（工况不完全匹配、无数字化曲线，仅量级/趋势核对）。不同初始态收敛终态最大相对差 `1.74e-4`；多功率（550–650 V/7–11 A）、气压（0.5–2 Pa）、脉宽（100–200 µs）全部收敛；关键闭合参数 ±15% 扫描全部收敛，峰值 ne 范围 `7.68e18–9.45e18 m⁻³`。
5. **溅射产额与表面反应独立程序/文献对比**（`benchmark_hipims...`/`benchmark_literature_target_*`、`benchmark_surface_independent_solver.json`）：独立自写 Berg 方程 Radau 积分器（不调用 `surface.berg/solver` 的 RHS/Jacobian）与生产求解器在 legacy literature-traceable O₂ 协议上状态最大相对差 `3.0e-11`，独立沉积通量公式相对差 0；文献靶拟合公式一致性 `<1e-12`。N₂/AlN 表面参数仍为合成，不能作为真实表面验证。
6. **ArSpecTwin 接口闭环**（`results/phase7/interop/`、`docs/interop/sample_arspec_cr_request_real_ar_v0.1.json`）：真实纯 Ar 稳态请求（1 条记录、EEDF 可用）、真实 Ar–Al DCMS 请求（1 条记录、EEDF 可用）、真实 Ar–Al HiPIMS 请求（82 条 `(time, zone)` 记录、EEDF 不可用、Ar* 排除在光谱能级之外）；逐项核对 Ar 基态/Ar⁺/总 Ar、ne、Te、EEDF、时间与分区物理语义一致；不修改 ArSpecTwin，无运行期依赖。

## 4. 边界与未解决项

- **器件级/完整装置物理验证仍 BLOCKED**：缺少许可允许、含完整几何/波形/测量量的独立装置数据集；本轮提供的是模块级独立数据/模型基准，不等价于真实装置验证。
- **联网检索结果（2026-12-30）**：按“以上所需数据先联网检索”要求检索公开数据后，未发现可直接摄取且许可允许的完整装置/真实波形/表面专属 SEE/Al·Cu 激发数据集；候选来源（Zenodo 15044956 真实 HiPIMS 波形 CC BY 4.0 但为 Ti 靶且文件下载受限 403/429、ONERA Cu TEEY 为电子诱导非离子诱导、HPLPB/Acta Physica Sinica 摘要、arXiv 2301.03524 AlN 无开放数据、NIFS ALADDIN Al 多类查询无记录）及阻塞依据记录于 [phase7_web_data_search.md](phase7_web_data_search.md)；27 项需求状态未虚增。
- 真实碰撞数据为本地受限许可：LXCat Puech 禁止再分发/商业使用；NIFS/IEEJ/ALADDIN 需引用且再分发需复核；原始与完整派生截面表未入公开仓库。
- 集总激发采用单一有效能量损失近似（Te=3 eV 速率加权：IEEJ 12.642 eV、Puech 12.938 eV），多阈值能级结构被压缩；影响高能电子能量平衡，需后续多组/能级数据改进。
- `ar_metal` 模型的金属激发/弹性/电荷交换仍缺失；目标 SEE 仅通用金属 0.07–0.16 范围；表面特定 SEE、N₂/AlN 表面参数与真实波形仍缺失。
- 生产 Maxwell 速率积分默认 600 点 EEDF 在 Te=1 eV 近阈电离上相对解析细网格有最高 ~3.5% 离散误差；当前冻结基准保持一致，建议后续收敛轮统一升级网格并重冻结。
- Mode B/IRM 靶通量仍由输入电流和 SEE 闭合施加；Bohm 靶电流仅诊断（DCMS ratio 0.61–0.96，IRM 活跃期中位 0.52–1.54，h_t=0.5 诊断），不强制等于输入电流。

## 5. 可复现命令

```bash
# 本地 raw 数据就绪后
python scripts/ingest_local_physical_data.py
python scripts/run_phase7_validation.py --require-local-data

# 本地真实数据公开接口示例
python -m pvdplasmatwin.cli rates --manifest data_local/rates/ar_nifs_ieej_20261224.manifest.json --allow-restricted-local --te 1 2 3 5
python -m pvdplasmatwin.cli run-case --config examples/configs/local_only/condition_pure_ar_real_nifs_ieej_v0.1.json --output-dir out/phase7_pure_ar
python -m pvdplasmatwin.cli run-case --config examples/configs/local_only/condition_ar_al_dcms_real_local_v0.1.json --output-dir out/phase7_dcms
python -m pvdplasmatwin.cli run-case --config examples/configs/local_only/condition_ar_al_hipims_real_local_v0.1.json --output-dir out/phase7_hipims

# 公开仓库即可运行（文献靶拟合参数 CC BY 4.0）
python -m pvdplasmatwin.cli metal-steady --target Al --target-manifest src/pvdplasmatwin/data/manifests/ar_al_cu_literature_targets_v0.1.json --mode B --voltage-V -350 --current-A 2 --efficiency 0.7
```

> 公开 CI 没有本地受限 raw 数据，`scripts/run_phase7_validation.py` 自动进入接口/冒烟模式并正常退出；完整 Phase 7 本地基准结果由本机生成并提交 `results/phase7*`（不含 raw 数据）。
