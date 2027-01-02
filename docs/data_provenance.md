# 数据来源、许可与公开仓库红线

## 1. 原则

1. **可追溯**：每条速率系数/截面/原子数据记录来源（文献/数据库/版本/访问日期）、适用域、单位、许可与文件哈希（sha256）。
2. **不伪造**：不得凭记忆填写材料常数、产额、截面或文献数值；未找到可靠来源的数据必须标为 `synthetic` 并说明理由与适用边界。
3. **公开仓库最小化**：仓库只放 manifest、元数据、可再分发的小表、明确标记的 `synthetic` 数据与本地摄取/校验脚本。受限原始数据只放本机 `data_local/`（已 gitignore）。
4. **类型标记**：数据与案例必须按 Phase 6 六类 `source_class` 标记：`synthetic` / `evaluated` / `literature` / `theoretical` / `experimental` / `calibrated`（旧 manifest 仅 `origin=external` 时保守回退 `unclassified_external`）；`synthetic` 仅用于数值与方法验证，不得表述为真实实验验证。混合来源按保守规则组合（见 §6）。
5. **模型与数据解耦**：状态/结果记录所用的 manifest 版本与哈希，使结果可复算；数据更新不静默改变基准。

## 2. 已知外部数据的许可边界（参考）

以下约束来自前期对 ArSpecTwin 数据资产的核对，PVDPlasmaTwin 必须同样遵守，除非获得明确授权：

| 来源 | 已知限制 | 在 PVDPlasmaTwin 中的处理 |
|---|---|---|
| LXCat（如 Puech、NGFSRDW 等） | 不可再分发；不得用于商业用途（以具体条目为准） | 仅提供 manifest/下载说明/本地摄取脚本；原始文件不入公开仓库 |
| BOLSIG+ CSV 边界文件 | 由本地 BOLSIG+ 计算生成，输入数据集受上游许可约束 | 本地生成/保存，仓库只放 manifest 与哈希；可再分发小表须逐项核对 |
| McElroy 2024 Ar II ADF04 | 需引用 DOI，本地使用受限 | 仅本地 `data_local/`；manifest 记录 DOI 与许可状态 |
| OPEN-ADAS | 个人使用限制，无书面再分发许可 | 仅本地摄取，不提交原始数据 |
| NIST ASD | 公开数据库，使用须引用并遵守 NIST 条款 | 可记录引用与哈希；原始导出大文件仍建议本地摄取 |
| 合成数据 | 无第三方许可问题 | 必须显式标记 `synthetic` 与生成参数/随机种子 |

> 本表是工程约束，不构成法律意见；具体许可以各数据源原始条款为准。若需将某数据集纳入公开仓库，必须先确认许可并在 PR 中记录。

## 3. 数据 manifest 建议字段（Phase 1 实现）

```json
{
  "dataset_id": "ar_collision_rates_v0.1",
  "kind": "electron_impact_rate_table",
  "origin": "synthetic | external | published_fit",
  "license": {"name": "synthetic", "redistributable": true, "notes": "..."},
  "sources": [
    {"source_id": "...", "version": "...", "access_date": "YYYY-MM-DD", "doi": "...", "url": "...", "sha256": "..."}
  ],
  "species_ids": ["Ar", "Ar+"],
  "processes": ["elastic_momentum_transfer", "ionization", "excitation_lumped"],
  "units": {"energy": "eV", "cross_section": "m^2", "rate_coefficient": "m^3/s"},
  "validity": {"electron_temperature_eV": [1.0, 5.0], "notes": "..."},
  "files": [{"path": "data/rates/ar/...", "sha256": "...", "redistributable": true}]
}
```

Phase 1 实现速率数据模块时必须给出实际 manifest，并在公开 CI 中使用 synthetic 或可再分发表，确保 CI 不依赖本地受限数据。

## 4. 提交前检查

- `git status --short` / `git diff --cached --name-only` 确认没有 `data_local/`、大体积原始表、密钥或本机绝对路径。
- 新增文献数值：在文档/代码注释中给出出处（作者/年份/DOI 或表号）与适用域。
- 新增合成数据：记录生成脚本、参数、随机种子与 `origin: "synthetic"`。
- 修改已有数据 manifest：递增版本并记录变更原因；不要覆盖历史哈希而不留记录。

## 5. 当前仓库状态

截至 Phase 2，本仓库仍**不包含任何外部原子/碰撞数据或真实靶材数据**。内置数据资产全部显式 `origin: synthetic`、`redistributable: true`：

- `ar_synthetic_rate_benchmark_v0.1`：解析合成 Ar 截面基准（`scripts/build_synthetic_rate_dataset.py`），仅用于契约/数值积分/Phase 1 验证，**不是经过评估的 Ar 碰撞数据**；
- `ar_metal_synthetic_rate_benchmark_v0.1`：合成 Al/Cu 电离基准（`scripts/build_synthetic_metal_rate_dataset.py`，LF sha256 `50de6537032fecf68abbf2835dbdd0b11fb4c05d918e0dab5bd0c19e16dafb37`），仅用于 Phase 2 数值/流程验证，**不是真实金属截面**；
- `ar_metal_synthetic_targets_v0.1.json`：合成 Al/Cu 溅射产额与二次电子产额有效闭合参数（阈值 25 eV、参考 300 eV，线性/幂律形式，非评估材料数据），真实靶参数须通过自定义 `MetalTarget` 或带来源的替换显式提供。

详见 [rate_data.md](rate_data.md)、[metal_model.md](metal_model.md)。`demo-state` 数值只是 `demo_only` 契约演示。Phase 2 UQ 中的所有 sigma（2%/5%/10–20%）均为示例性合成不确定度，不是实验误差。

Phase 5 未新增真实实验数据或真实 OES 标定：模式 C 观测（电学电流诊断、Ar OES 激发发射代理、金属吸收/密度）、`K_OES=1e-22` 的 OES 任意单位标定、所有噪声/重复/留出工况与真值均为**合成基准**（`scripts/run_phase5_validation.py`、`inference/assimilation.py`），不得表述为真实测量或真实不确定度；Phase 5 的 6 个验证域 + 8 项排除已登记在 `results/phase5/tables/phase5_finite_domain_registry.csv`。

Phase 4 新增的 Ar–N₂–Al (AlN, z=1) 表面参数为显式标记的**合成有效值**（`surface/parameters.py::al_n2_synthetic_case` 与 `CASE_INFO`），仅 N₂ 标准摩尔质量 0.0280134 kg/mol（物理常数）与 AlN z=1 化学计量；legacy O₂ z=2 的 synthetic_lab / literature_berg2005 案例仅作迁移回归（金标准 `results/phase4/tables/legacy_regression_reference.json`，来源写入其 provenance）；未引入真实 Al–N₂/AlN 表面数据或真实反应溅射装置数据。

Phase 3 未新增任何真实 HiPIMS 波形/材料数据：周期梯形脉冲由 `build_trapezoidal_pulse_waveform` 合成；速率/靶闭合沿用上述 `synthetic` 资产；文献（Raadu et al. 2011；Gudmundsson 2020 等）仅作为宽泛量级/趋势核对背景，不复制受限数据、不作参数标定。所有 Phase 3 产物的 `applicability.status` 为 `synthetic_benchmark`，真实波形/实验数据须由用户显式提供并标注来源/许可/适用域。

非再分发真实数据的本地摄取流程：`python -m pvdplasmatwin.cli ingest-rates --spec ... --output-dir data_local/rates`；加载时必须显式 `allow_restricted_local=True`。`data_local/` 已 gitignore，任何情况下不得强制加入版本库。

## 6. Phase 6 来源分类、混合可信度与外部资产

- **六类来源**：`synthetic`、`evaluated`、`literature`、`theoretical`、`experimental`、`calibrated`（`pvdplasmatwin.data.credibility.SOURCE_CLASSES`）；`unclassified_external` 仅作旧 manifest 缺 `source_class` 的保守 fallback。
- **保守组合**：导出时组合 Ar 速率、金属速率、靶闭合、表面参数全部组件；任一 `synthetic` 即 `synthetic_benchmark`（全合成）或 `mixed_synthetic_external_sources`（混合），绝不误标 `model_output`；`validated_domain` 恒为 null。`combine_credibility` 规则与测试见 `tests/data/test_credibility.py`。
- **显式外部资产**：`RateDataset`/`MetalTarget` 增加 `source_class`、`license`、`sources`、`dataset_id` 等；外部速率通过 `load_rate_dataset`/CLI `--ar-manifest`/`--metal-manifest`，外部靶通过 `load_target_manifest`/`--target-manifest`/配置 `data.target_manifest` 显式选择；非再分发 manifest 需 `allow_restricted_local=True` 且应位于 `data_local/`。
- **便携 provenance**：状态 provenance 的 `manifest_path` 采用 `package://pvdplasmatwin/data/...`（内置）或 `local://<文件名>`（外部本地），并记录 manifest SHA256、data sha256、license/source_class，不再写入本机绝对目录。
- **数据需求登记**：Phase 10 起 28 项 `data_requirement_registry_v0.1.json`（Ar* 电离/猝灭拆分）（available/acquirable/needs_theory/missing）见 `docs/data_requirements.md` 与 `results/phase6/tables/`；内置资产仍全部为合成基准（`origin=synthetic`、`source_class=synthetic`、`redistributable=true`），物理常数（摩尔质量）单独标注。
- **物理验证阻塞**：`literature_benchmark_registry_v0.1.json` 明确记录独立 Ar–Al/Cu 文献/装置基准 **BLOCKED**（无许可且字段完整的真实数据集入库），`validate_literature_benchmark_case` 拒绝任何 synthetic 组件冒充物理基准；Phase 6 未新增真实实验数据。
- **许可**：项目代码采用 MIT License（`LICENSE`，所有者 2026-12-30 确认），仅覆盖原创代码与自制合成资产；第三方/本地受限数据边界见 `docs/license_review.md` 与 `THIRD_PARTY_DATA.md`。

## 7. Phase 7 真实物理数据与许可边界

- **本地受限真实数据**（不提交）：LXCat Puech Ar（`redistribution_allowed=false`、`commercial_use_allowed=false`，Puech & Torchin 1986）、NIFS/IEEJ 推荐 Ar（IEEJ Technical Report #853, 2001；免费访问需引用、再分发需复核）、NIFS ALADDIN Ar I/II 与 Al/Cu I 电离（BELFAST/LOTZ；免费访问需引用、再分发需复核）。元数据登记：`src/pvdplasmatwin/data/manifests/local_physical_sources_v0.1.json`（URL/引用/许可/期望本地路径/SHA256）；raw 与摄取产物位于 gitignored `data_local/`，使用 `scripts/ingest_local_physical_data.py` 在本地重建并由 `--allow-restricted-local` 显式加载。
- **公开可再分发文献拟合**：`src/pvdplasmatwin/data/manifests/ar_al_cu_literature_targets_v0.1.json` 的 Al/Cu 溅射/自溅射幂律拟合参数与通用清洁/污染金属 SEE 参考来自开放获取综述 J. T. Gudmundsson, *Plasma Sources Sci. Technol.* **29** (2020) 113001（DOI `10.1088/1361-6595/abb7bd`，CC BY 4.0；Table 1 转引 Anders 2010；§7.5 引 Phelps/Petrović 拟合），已在 manifest 中保留 CC BY 归属与引用，且 SEE 标注为非材料专属。
- **可信度传播**：真实 rate_dataset（evaluated/literature）与仍为合成的 `effective_closures` 组件组合后，导出状态可信度为 `mixed_synthetic_external_sources`；`validated_domain=null`、`physical_validation.status=not_validated`。模块级独立基准结果见 `results/phase7/`，不改变器件级物理验证 BLOCKED 声明。

## 8. 项目代码许可（2026-12-30 决定）

项目原创代码与自制合成基准资产采用 MIT License（见根目录 `LICENSE` 与 `THIRD_PARTY_DATA.md`）；该许可不覆盖本地受限真实数据（LXCat Puech、NIFS/IEEJ、NIFS ALADDIN，raw 在 `data_local/` 不入库）及第三方文献/CC BY 4.0 参数归属。详见 `docs/license_review.md`。

## 7. Phase 8 新增数据与边界

- **OPEN-ADAS ADF04**：Al I `ic#al0.dat`、Cu I `ls#cu0.dat` 仅本地 `data_local/sources/open_adas_al_cu_20261231/`（sha256 见 `local_physical_sources_v0.1.json`）；OPEN-ADAS 条款为个人研究使用，禁止再分发或未经书面许可纳入代码/系统；公开仓库只含解析器与元数据，原始/派生完整表不入库。
- **CC BY 4.0 实验 Cu SEE 锚点**：Buschhaus et al. 2022, PSST 31 025017, DOI `10.1088/1361-6595/ac4c4c`；公开 manifest `ar_cu_buschhaus2022_see_target_v0.1.json` 保留归属/DOI；仅清洁 Cu 文本锚点（0.04<300 eV、0.07@800 eV），氧化/空气暴露 0.2/0.4 仅作敏感性上界。
- **文献代理基准**：Raadu 2011（DOI `10.1088/0963-0252/20/6/065007`）与 Gudmundsson 2022（DOI `10.1016/j.surfcoat.2022.128189`）仅保存摘要可确认条件与显式代理假设，不复制受限图表；Marcak 2015（DOI `10.1063/1.4932309`）Al SEE 仍阻塞、未编造。

## 8. Phase 9 理论与本地数据补充

- **Ar* BEB 理论数据**：`ar_star_stepwise_beb_v0.1`（`source_class=theoretical`、`redistributable=true`）由 Ali & Stone 2008 Table 4 的 B/U/N/m 参数与 BEB Eq.(3) 生成，公开仓库仅保存派生理论表与出处；不包含 Ar* 猝灭速率。
- **Marcak 2015 Al SEE 数字化**：AIP 版权/无再分发许可；PDF 与图 2(c) 数字化 JSON/本地 target manifest 仅存 `data_local/`，不入公开仓库；~25% 误差与 Ei<250 eV 测量限制已记录。
- **OPEN-ADAS Cu 数据缺口**：7 能级 LS 集总激发缺 1.39/1.64 eV 3d9 4s2 亚稳态通道，且无金属弹性/电荷交换；`ε_c` 结果作为模型敏感性而非已验证物性；文献 Fig.1 对比待合法获取全文。
- **上报条件尝试**：`ar_al_cu_literature_hipims_benchmarks_v0.2.json` 仅存我们自己的代理配置与 DOI 引用，不复制论文图表；未解析几何/波形字段显式标注，实际求解失败记录在 `results/phase9/`。


## 9. Phase 10 新增本地来源、数字化波形与受阻访问记录

- **Gudmundsson et al. 2022**（Surf. Coat. Technol. 442, 128189；CC BY-NC-ND 4.0）：开放 PDF 仅保存在 `data_local/sources/gudmundsson2022_cu_irm/`；提取 Table 1 Cu 速率与几何/工况的 JSON `gudmundsson2022_table1.json`、`gudmundsson2022_case1_fig2a_waveform.json` 均为本地研究使用、`redistributable=false`。公开仓库仅含引用/元数据/哈希/公式解析代码与公开文献工况 manifest。
- **Bogaerts, Gijbels & Carman 1998**（Spectrochim. Acta B 53, 1679）：PDF 与 Table 1 能级方案提取 JSON 仅本地 `data_local/sources/bogaerts1998_cu_cr/`；无再分发许可。
- **Raadu et al. 2011**（PSST 20, 065007）：KTH DiVA green OA PDF 与 Figure 4(a) 数字化波形 JSON 仅本地 `data_local/sources/raadu2011_al_irm/`；未发现明确再分发许可，不提交原始 PDF/图线数组。
- **访问受阻未伪造**：Freund et al. 1990（APS PDF HTTP 401）、Zatsarinny et al. 2010（APS 订阅墙/无开放全文）、Shorifuddoza et al. 2021（Cloudflare 挑战）原始文件均未获取；`local_physical_sources_v0.1.json` 的 `access_blocked_sources` 记录状态与替代使用边界（Gudmundsson R20/ Eq.(3) 公式等），Cu 弹性动量转移仍缺失。
- **公开 manifest**：`ar_al_cu_literature_hipims_benchmarks_v0.3.json` 只包含文献条件、几何/映射假设、数字化元数据与本地波形哈希，不含原始波形数组；实验 Cu Ar⁺ SEE 锚点（CC BY 4.0）与 BEB 理论 Ar* 公开数据集继续保留原许可/归属。


## 10. Phase 11 严格文献协议、动态 Cu 亚稳态离线耦合与碰撞网络审计

- **公开 manifest**：`ar_al_cu_literature_hipims_benchmarks_v0.4.json` 仅包含作者整理的对比协议、同时间窗口、不可比项说明与 DOI 引用（Raadu 2011；Gudmundsson 2022 Case I）；不含论文正文、图线或数字化波形数组；数字化波形仍仅存 `data_local/`。
- **动态 Cu 亚稳态模块**：`data/cu_network.py::simulate_reduced_cu_metastables_periodic` 仅使用本地受限 `ar_metal_cu_gudmundsson2022_reduced` 的 Table 1 冷电子拟合与重粒子参数（Gudmundsson 2022 CC BY-NC-ND，本地研究使用、不再分发）与公开代码；驱动轨迹来自本地模型，不新增外部原始数据。返回值为离线单向诊断，明确 `two_way_coupling_to_irm=false`、`elastic_channel_included=false`，不改变 10 态 IRM 数据/模型资产。
- **碰撞网络审计**：`data/collision_network_audit.py` 仅依据现有 Ar/Cu/Al 数据集与本地 Cu manifest 的 process 元数据分类；Cu 弹性、Cu 重粒子耦合进 10 态 IRM、Al 弹性/电荷交换/亚稳态分辨与 `Ar*` 猝灭列为缺失/阻塞，不生成或填充任何速率。
- **许可与边界不变**：Phase 7–10 的本地受限数据（OPEN-ADAS ADF04、Gudmundsson 2022、Bogaerts 1998、Raadu 2011、Marcak 2015、LXCat Puech、NIFS/IEEJ、NIFS ALADDIN、CC BY 4.0 公开 Cu SEE 与 BEB 理论 Ar* 等）许可与分发边界保持原样；Phase 11 未新增受限原始数据入库。

## 11. Phase 12 数据/理论模型边界

- 新增公开 v0.5 文献协议 manifest `ar_al_cu_literature_hipims_benchmarks_v0.5.json`：只含作者整理的窗口/定义/协议和既有来源元数据；不复制论文图表或数字化波形；v0.4 保留为历史证据。
- 新增公开理论模型 `collision_models.py`（screened-Coulomb Born Cu/Al 弹性）：`source_class=theoretical`、公式与参数来自基本物理常数（CODATA Bohr radius/Rydberg/电子质量）和 Thomas-Fermi 屏蔽因子 0.8853；不是 evaluated 文献表，不能用于文献 PASS 或器件验证；低能限制显式说明。
- `cu_kinetics.py` 的速率拟合仍只从本地 `data_local/` 的 Gudmundsson 2022 Table 1 读取并在运行时传入；公开仓库不包含原始 PDF/表格数据；本地 manifest 的 `source_metadata` 增加辐射衰变常数（来自同一本地 Table 1），仍 gitignored。
- 未新增/提交任何受限原始数据；未修改 ArSpecTwin；三案例 PlasmaState 与 ArSpec 请求仅使用本地数据生成，请求文件保留 `spectral_forward.included=false` 与 `ar_excited_level_populations_m3=null`。Ar–Cu HiPIMS 状态（含数字化受限波形电压/电流采样）及其 ArSpec 请求仅写 gitignored `data_local/phase12/`，不入公开提交；公开结果只保留摘要表/报告/示例图（不含原始波形采样序列）。

## 12. Phase 13 边界与受限输出

- Phase 13 未新增受限原始数据入库；新增 5 态单区 IRM、串联电阻电路耦合、Ar 稀化消融与 162 组参数扫描仅使用已有本地速率/波形数据与公开文献协议元数据。
- Ar–Cu HiPIMS 电路预测状态（含受限数字化波形电压/电流）与对应 ArSpec 请求只写 gitignored `data_local/phase13/`；`results/phase13/` 仅保留相对路径的摘要表/JSON/报告与纯 Ar/Ar–Al DCMS 公共状态请求。
- ArSpecTwin 仓库未修改；端到端光谱输出消费端阻塞（无 arspec_cr_request reader、无固定各价态布居约束）。

## 13. Phase 14 边界与受限输出

- 未新增受限原始数据入库；WP2 中性气体候选闭合、WP3 Ar* 池/双群电子方程与 WP4 全周期有效工况图均使用显式参数/既有本地数据集，所有未标定有效参数均明确标注，不冒充 evaluated 数据。
- WP5 通过只读调用本地 ArSpecTwin R4.11 `cr-research` CLI 生成 PVD 纯 Ar 态理论源谱；因输出依赖本地受限原子数据（McElroy 2024 / local-only），完整 300–900 nm 谱文件仅保存在 gitignored `data_local/phase14/arspec/`，公开仓库只保留摘要 JSON、条件/数据哈希、关键线列表引用与哈希，不复制原始受限谱数组。
- ArSpecTwin 仓库未修改；多物种固定各电荷态布居约束与 versioned `arspec_cr_request` reader 缺失保持显式 BLOCKED。
