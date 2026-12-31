# Phase 7 联网数据检索记录（2026-12-30）

检索目标：如 Phase 7 阻塞清单所列，为 Al/Cu 表面专属 SEE、N₂/AlN 表面参数、真实 HiPIMS 波形、Mode C 真实观测、完整器件级基准及有效闭合标定数据寻找**带明确许可、可验证、可实际摄取**的来源。未发现满足条件并可直接入库的新数据；以下为检索到的候选来源、核验情况、未接入原因与下一步动作。所有未获取数据保持原阻塞状态，不以候选/摘要替代实际数值。

## 1. 检索范围与查询方式

- 公开网络检索（WebSearch）：Al/Cu ion-induced secondary electron yield / SEE、N₂/AlN sticking/sputter parameters、HiPIMS discharge voltage-current waveform dataset、OES calibration argon plasma dataset、Langmuir probe HiPIMS dataset。
- Zenodo REST API（记录元数据检索；2026-12-30 多次请求间歇返回 HTTP 429/403 “unusual traffic”，未绕过访问限制）。
- OpenAlex API（open-access 文献检索）。
- NIFS ALADDIN CGI 查询（Ar/Al/Cu 各过程）。

## 2. 候选来源与核验结果

| 需求项 | 候选来源（已核验元数据/摘要） | 许可/访问 | 与需求差异/未接入原因 | 下一步解除动作 |
|---|---|---|---|---|
| 真实 HiPIMS 波形 `DATA-WAVEFORM` | Zenodo `10.5281/zenodo.15044956`：Farahani et al., “On unipolar and bipolar HiPIMS pulse configurations to enhance energy flux to insulating surfaces”，配套论文 DOI `10.1088/1361-6595/adbdef` / arXiv:2412.04154；含 `2024_ZCU_FAV_Farahani_02.zip`（77 MB）电压/电流波形数据与 Metadata | Zenodo 元数据标注 **CC BY 4.0**；但文件下载在当前网络被 Zenodo 返回 HTTP 403/429（unusual traffic），未获取 | 论文实验为 **Ti 平面靶**（100 mm，24.4 L 腔体，Ar 1 Pa 40 sccm，负脉冲平均 500 W，正脉冲 +100 V），不是 Al/Cu；即使下载也不直接适用于当前 Al/Cu 模型，需另立 Ti 资产或仅作波形格式/测试研究 | 在获正常访问/许可下载后核验文件格式与许可元数据；评估是否作为单独 Ti 波形扩展或导入格式测试（不作为 Al/Cu 物理验证） |
| Al/Cu 表面专属 SEE `DATA-AL-SEE` / `DATA-CU-SEE` | Zenodo `10.5281/zenodo.3648704`：“ONERA copper TEEY measurements with various surface state and incidence angle”（CC BY 4.0 元数据）；HPLPB 2026 DOI `10.11884/HPLPB202739.260248`（金属离子致合金靶 SEY，Ti/Gd 离子 → 合金/难熔金属） | ONERA 记录为电子诱导总电子产额（TEEY），不是 Ar+/金属离子诱导 SEE；HPLPB 文献不是 Al/Cu 且未见开放数据/再分发许可 | 过程或材料不匹配，不能当 Al/Cu ion-induced SEE 数据；未获取/未摄取 | 继续检索/请求 Al、Cu 清洁/氧化表面的 Ar⁺/金属离子 SEE–能量数据（优先开放许可）；或由实验/授权数据提供 |
| N₂/AlN 表面参数 `DATA-BERG-N2-ALN` | arXiv:2301.03524 / J. Phys. D: Appl. Phys. DOI `10.1088/1361-6463/acc07e`（AlN in Ar/N₂ 溅射与薄膜沉积的 physics-separating ANN）；MDPI Materials `10.3390/ma16083258`（反应溅射建模综述，开放获取） | arXiv 页面许可为 non-exclusive distribution；未核实可再分发数据包；MDPI 为开放获取综述但无完整 Berg 参数数据 | arXiv 摘要/正文提及 Al 粘附概率约 98–99%，但未提供可验证的完整 N₂/AlN 粘附/化合物产额/位点密度/泵速参数集；不能拼凑成真实 Berg 参数 | 向作者请求/确认数据与许可，或获取公开表面实验数据；若不可得，保持 `al_n2_synthetic` 明确标记 |
| 完整器件级基准 `DATA-LITERATURE-BENCHMARK` | 公开检索与 OpenAlex 未发现完整开放 Ar–Al/Cu DCMS/HiPIMS 装置数据集（几何+V/I+实测 Te/ne）；开放获取 Gudmundsson 2020 综述仅提供叙述性范围（已用于量级核对）；Acta Physica Sinica 2026 DOI `10.7498/aps.75.20251748` 摘要给出 Ti HiPIMS 探针/OES/IRM 数值但无开放数据与许可 | 无可再分发完整数据集；部分论文受版权保护/无补充数据 | 缺少完整工况/波形/实测状态与明确许可；不能以摘要数值/合成补全替代独立基准 | 由用户提供或授权本地装置数据集，按 `validate_literature_benchmark_case` 门禁接入；确认许可与数字化误差 |
| Mode C 真实观测 `DATA-OBS-MODEC` | WebSearch 未发现开放许可的低压 Ar/Al 磁控等离子体“已标定 OES + 吸收/密度 + 电学”完整观测数据集；结果多为大气压/其他装置/付费文献 | 无可复用许可数据 | 无标定仪器响应/噪声/多通道同步数据，不能用于真实同化 | 提供/授权实测多通道数据与标定文件；保持 Phase 5 合成标定标签 |
| Al/Cu 激发/弹性/电荷交换 `DATA-AL/CU-EXCITATION` | NIFS ALADDIN 查询 `PR=EXC/ELAST/SPU/ELE&ELEM=Al` 于 2026-12-30 均返回 `No Record found`；WebSearch/OpenAlex 未找到开放可摄取数据集 | 无可用记录 | 当前仍无可靠数值截面/能量损失数据 | 后续检索/请求许可数据或理论计算，独立任务扩展模型 |
| 有效闭合/标定参数（`CLOSURE-*`） | 无公开装置标定数据集；需本装置量热/探针/波形/气流瞬态测量 | 设备特定数据，非通用公开数据 | 无法由公开文献替代；继续作为显式 `effective_closures` 合成组件并保留 ±15% 敏感性 | 用户提供装置测量数据后做全局/贝叶斯标定与不确定度传播 |

## 3. 结论与阻塞状态

- **未新增可摄取数据**：本轮检索未产生可合法再分发且匹配模型工况的完整数据；`phase7_status` 维持原状（`acquired_callable=9`、`source_found_license_pending=2`、`theoretically_supplemented=6`、`no_reliable_data=10`）。
- **最接近的可获取候选**：Zenodo `10.5281/zenodo.15044956`（CC BY 4.0，真实 HiPIMS 波形，但 Ti 靶且本网络下载受限）；需在正常访问/许可确认后另行核验，不能冒充 Al/Cu 数据。
- **不伪造/不绕过**：未使用未核验论文数值、未绕过 Zenodo 访问限制、未把电子诱导 Cu TEEY 当作离子诱导 SEE、未把综述范围当作完整器件基准。
- 相关检索证据同步写入 `src/pvdplasmatwin/data/manifests/data_requirement_registry_v0.1.json` 的 `phase7_evidence` 字段与 `results/phase7/tables/phase7_data_requirement_status.csv`。
