# 许可证状态与建议（Phase 6 W6.6 / Phase 7 决定）

更新：2026-12-30。

## 0. 所有者决定（2026-12-30）

- **项目代码许可证：MIT License**（所有者明确确认“MIT许可”）；已添加根目录 `LICENSE`（Copyright (c) 2026 PVDPlasmaTwin contributors）；`pyproject.toml` 添加 `license = {file = "LICENSE"}`；`README.md` 更新许可声明；新增 `THIRD_PARTY_DATA.md` 说明第三方数据边界。
- **该决定不改变第三方/本地受限数据的许可**：LXCat Puech、NIFS/IEEJ、NIFS ALADDIN 等本地 raw 数据仍不入公开仓库且按各自条款使用；CC BY 4.0 文献靶拟合参数继续保留归属与引用。MIT 仅覆盖原创代码与自制合成资产。

## 1. 决定前状态检查（历史记录）

- 仓库根目录当时没有 `LICENSE` / `COPYING` 文件；
- `pyproject.toml` 当时没有 `license` 字段；
- `README.md` 当时未声明项目代码许可证；
- 代码仓库为公开 GitHub 仓库，但公开可见不等于自动授予再分发/商业使用许可；
- 仓库包含的数据资产为明确标记的合成基准（`origin=synthetic`，自制），不涉及第三方数据再分发；
- 外部/受限数据（如未来接入的 LXCat、NIST 导出、文献数据）按各来源条款单独管理，`data_local/` 已 gitignore，**不得因项目代码许可证而自动再分发**。

## 2. 建议选项（不构成法律意见）

建议由项目所有者/版权持有人明确决定，推荐在以下两者中择一：

| 选项 | 优点 | 注意事项 |
|---|---|---|
| **MIT License** | 简单、宽松、科研工具常用，便于学术与工业采用 | 无明示专利授权条款；需保留版权与许可声明；不提供担保 |
| **Apache License 2.0** | 宽松且包含明示专利授权、贡献与免责条款，适合有多方协作/机构背景的项目 | 文本较长，需附 `NOTICE`（如有）并正确标注修改 |

若项目涉及机构职务成果、基金资助或商业转化约束，应先取得机构/资助方确认后再选择；如希望防止未授权商业使用，则需考虑其他更严格许可，但会降低采用便利性，应明确权衡。

## 3. 本轮处置（Phase 6 历史记录；Phase 7 已由所有者确认 MIT）

- Phase 6 当轮未擅自添加 `LICENSE` 文件或修改授权条款（遵守“不擅自决定授权条款”）；
- 建议所有者决定后：
  1. 在根目录添加选定许可证全文（如 `LICENSE`）；
  2. 在 `pyproject.toml` 添加 `license = {file = "LICENSE"}` 或 SPDX 表达式（按所选工具链）；
  3. 在 `README.md` 增加 License 小节；
  4. 为第三方数据/文献建立单独的 `THIRD_PARTY_DATA.md`（来源、许可、引用、是否可再分发）；
  5. 在后续 PR/发布说明中记录许可选择与贡献者版权归属。
- 在许可决定前，外部使用者应默认“保留所有权利”，不得将本仓库代码/数据用于未授权再分发；仓库内合成数据仅用于数值/方法验证，不是真实材料/实验数据。

## 4. 第三方数据许可边界（摘要）

详见 `docs/data_provenance.md`：LXCat 等集合通常不可再分发且限制商业使用；NIST ASD 需引用并遵守条款；文献数据需逐项确认；本轮未新增任何真实外部数据，不存在新的第三方数据再分发。真实数据接入时须把许可元数据写入 manifest（`license`、`redistributable`、`source_class`、`sources`）并经过本地闸门。

## 5. Phase 7 新增数据许可说明

- 本地摄取的真实数据集（LXCat Puech、NIFS/IEEJ、NIFS ALADDIN）**不进入公开仓库**：Puech 明确 `redistribution_allowed=false`、`commercial_use_allowed=false`；NIFS 数据为免费公开访问但要求引用/致谢，再分发与商业使用需逐项复核。公开仓库仅保存来源、引用、许可状态与 SHA256 元数据及解析/摄取脚本。
- 公开新增的 `ar_al_cu_literature_targets_v0.1` 拟合参数与通用 SEE 参考来自开放获取综述 J. T. Gudmundsson, *Plasma Sources Sci. Technol.* **29** (2020) 113001（DOI `10.1088/1361-6595/abb7bd`，CC BY 4.0，文中 Table 1 引 Anders 2010；§7.5 引 Phelps/Petrović 拟合）。manifest 已记录 CC BY 4.0 归属、DOI 与来源；使用/转引时需保留引用。若项目未来选择 LICENSE，须同时检查该 CC BY 归属与本地受限数据不得再分发的边界。
- 2026-12-30 项目所有者确认采用 **MIT License**，已按上述步骤添加 `LICENSE`、`pyproject.toml` license 字段、README 许可声明与 `THIRD_PARTY_DATA.md`；本地受限数据与 CC BY 4.0 归属边界见 `THIRD_PARTY_DATA.md`。

## 6. Phase 8 数据许可新增说明

- OPEN-ADAS ADF04 Al/Cu 数据按 OPEN-ADAS Terms & Conditions 仅本地个人研究使用；原始和完整派生表不入公开仓库、不得再分发，见 `THIRD_PARTY_DATA.md`。
- Buschhaus 2022 清洁 Cu SEE 锚点为 CC BY 4.0，公开 manifest 保留 DOI/归属/许可；Gudmundsson 2020 文献拟合继续 CC BY 4.0 归属；MIT 不覆盖第三方数据。

## 7. Phase 9 新增数据许可边界

- Ar* BEB 理论数据集由公开参数计算生成，按 `source_class=theoretical` 公开并保留 Ali & Stone 2008 DOI 引用；不重分发论文 PDF。
- Marcak 2015 AIP 存档 PDF 与 Fig.2(c) 数字化点仅本地 `data_local/` 使用，不进入 MIT 公开仓库、不得再分发；公开仓库只保留元数据/哈希/重建脚本。
- OPEN-ADAS 数据仍按个人研究使用、禁止再分发；`ar_al_cu_literature_hipims_benchmarks_v0.2.json` 仅含自有代理配置与 DOI。
