# 数据需求、来源分类与外部资产接入（Phase 6 W6.1）

更新：2026-12-31。机器可读登记：`src/pvdplasmatwin/data/manifests/data_requirement_registry_v0.1.json`；验证表：`results/phase6/tables/data_requirement_registry.csv`、`data_asset_inventory.csv`。

## 1. 来源分类与可信度政策

`source_class` 取值（`pvdplasmatwin.data.credibility.SOURCE_CLASSES`）：

| 类别 | 含义 | 典型使用 |
|---|---|---|
| `synthetic` | 合成/解析或人工设定的有效闭合，不来自真实物理数据 | 当前全部内置速率、靶产额/SEE、波形、表面参数、Phase 5 观测 |
| `evaluated` | 经过评估整理的公开原子/碰撞数据（如评估数据库），需遵守其许可 | 未来本地摄取的 Ar/Al/Cu 截面 |
| `literature` | 来自文献/公开数据库但需逐项引用与许可核查 | 未来文献基准/靶参数 |
| `theoretical` | 理论计算/第一性原理或推导模型数据 | 理论截面/闭合计算 |
| `experimental` | 实验测量数据（装置/材料/诊断） | 未来独立实验基准、实测波形 |
| `calibrated` | 由标定/反演得到的有效参数（非通用材料常数） | `η_abs`、装置特定有效闭合 |
| `unclassified_external` | 旧 manifest 仅有 `origin=external` 且无 `source_class` 时的保守 fallback | 不允许被当作已验证物理类别 |

**保守组合规则**（`combine_credibility`）：

- 全部组件为 `synthetic` → 状态 `synthetic_benchmark`，`support_level=synthetic_only`；
- 任一组件为 `synthetic` 且存在其他类别 → `mixed_synthetic_external_sources`，`support_level=not_real_physics_validated_mixed_sources`；
- 外部未分类 → `external_unclassified_sources`；
- 无合成但多类外部 → `mixed_external_sources`；
- 单一外部类别 → `external_data_model_output`；
- 所有组合的 `validated_domain` 均为 `null`；**不得因存在外部数据就声称真实装置验证**。

旧 `origin` 到 `source_class` 的 fallback：`synthetic→synthetic`、`published_fit→calibrated`、`external→unclassified_external`。新 manifest 强烈建议显式提供 `source_class`、`license`、`sources` 与文件 SHA256。

## 2. 数据/闭合需求登记摘要

登记覆盖 Ar、Al、Cu 电子碰撞过程、靶溅射产额/SEE、金属/Ar 输运有效闭合、HiPIMS 波形、EEDF、Berg N₂/AlN 表面参数、Mode C 观测及独立验证基准，共 **28 项**（Phase 10 将原 `DATA-AR-STEPWISE` 拆分为 `DATA-AR-STEPWISE-IONIZATION` 与 `DATA-AR-QUENCHING`）。状态定义：

- `available`：物理常数或已具备许可且可直接追溯的数据（当前仅标准摩尔质量等物理常数）；
- `acquirable`：已知存在公开/可授权来源，但需本地摄取、许可核验与哈希；
- `needs_theory`：需要理论/有效闭合模型，不能由通用材料表替代；
- `missing`：当前没有充分验证的来源/数值，**不得伪造**。

当前登记分布（实际以 `results/phase6/tables/data_requirement_summary.json` 为准）：`available` 1 项（标准摩尔质量物理常数）、`acquirable` 11 项、`needs_theory` 8 项、`missing` 8 项（Phase 10 拆分后）。所有内置速率/靶/表面/观测当前资产均显式 `synthetic`（除物理常数与有效闭合假设说明）。

| 类别 | 代表条目 | 真实数据状态 | 当前资产 | 说明/边界 |
|---|---|---|---|---|
| Ar 碰撞 | `DATA-AR-MOMENTUM/EXCITATION/IONIZATION` | `acquirable` | `ar_synthetic_rate_benchmark_v0.1`（synthetic） | 公开低温等离子体数据库可获取，但需逐项核对许可并本地摄取；公开仓库不内置受限原始数据 |
| Ar* 有效池 | `DATA-AR-STEPWISE-IONIZATION` / `DATA-AR-QUENCHING` | `needs_theory` / `missing` | BEB 理论逐级电离（`ar_star_stepwise_beb_v0.1`）；猝灭无资产 | Phase 10 拆分：电离为 theoretical_supplemented；猝灭仍 no_reliable_data，仅显式有效输入；`Ar*` 不得当光谱能级 |
| Al/Cu 碰撞 | `DATA-AL/CU-IONIZATION`、`DATA-AL/CU-EXCITATION` | `acquirable`/`missing` | `ar_metal_synthetic_rate_benchmark_v0.1`（synthetic） | 当前仅含金属电离能量损失；激发/弹性/电荷交换显式未包含 |
| 靶闭合 | `DATA-AL/CU-SPUTTER`、`DATA-AL/CU-SEE` | `acquirable` | `ar_metal_synthetic_targets_v0.1`（synthetic） | 溅射/SEE 依赖表面与离子条件；无通用常数；需带来源的外部靶 manifest |
| 物理常数 | `DATA-MOLAR-MASSES` | `available` | 标准摩尔质量（物理常数） | 与合成产额/SEE 有效闭合分开记录 |
| 输运/有效闭合 | `CLOSURE-WALL-LOSS`、`CLOSURE-GAS-EXCHANGE`、`CLOSURE-METAL-LOSS`、`CLOSURE-ETA-ABS`、`CLOSURE-IR-EXCHANGE`、`CLOSURE-RAREFACTION`、`CLOSURE-SELF-SPUTTER`、`CLOSURE-HEATING-SPLIT`、`CLOSURE-PLASMA-POTENTIAL` | `needs_theory`/`missing`/`acquirable` | 合成/假设默认或用户输入 | 有效闭合参数不能当材料常数；需装置标定/理论模型并带不确定性 |
| 波形 | `DATA-WAVEFORM` | `acquirable` | 合成梯形/合成 CSV 示例（synthetic） | 真实 V(t)/I(t) 由 CSV 导入；显式单位/极性/周期/插值/异常值策略并记录 SHA256 |
| EEDF | `DATA-EEDF` | `needs_theory` | Maxwell 假设（theoretical） | 时间/分区分辨 EEDF 需要 PlasmaState 升版；测量 EEDF 需来源/不确定度 |
| Berg 表面 | `DATA-BERG-N2-ALN` | `missing` | `al_n2_synthetic_case`（synthetic） | 无已验证完整 N₂/AlN 参数集；legacy O₂ 文献案例仅回归，不构成独立验证 |
| Mode C 观测 | `DATA-OBS-MODEC` | `missing` | Phase 5 合成观测（synthetic） | OES 任意单位标定与噪声均为合成；真实吸收/OES/电学标定缺失 |
| 独立验证基准 | `DATA-LITERATURE-BENCHMARK` | `missing` | — | 见 `literature_benchmark_registry_v0.1.json`，物理验证 BLOCKED |

完整字段（模型范围、单位、used_by、evidence、license_action）见 CSV 与 manifest。

## 3. 显式选择外部物理数据与靶参数

### 3.1 速率数据集

1. 在 `data_local/` 下准备本地摄取 spec 与 CSV（能量 `eV`、截面 `m^2`，表见 `docs/rate_data.md`）；`source_class` 建议显式填写。
2. 运行：

```bash
python -m pvdplasmatwin.cli ingest-rates --spec data_local/ar_spec.json --output-dir data_local/rates
```

3. 通过 CLI/配置/工作台显式选择：
   - CLI `global-steady --manifest data_local/rates/<id>.manifest.json --allow-restricted-local`
   - CLI `metal-steady --ar-manifest ... --metal-manifest ... --target-manifest ... --allow-restricted-local`
   - 配置 `data.ar_rate_manifest` / `data.metal_rate_manifest` / `data.target_manifest` 使用相对 condition 文件的路径或绝对本地路径。

### 3.2 外部靶参数 manifest

`load_target_manifest(path, allow_restricted_local=False)` 支持与内置 `ar_metal_synthetic_targets_v0.1.json` 相同结构（`manifest_version`、`dataset_id`、`origin`、`source_class`、`redistributable`、`license`、`sources`、`targets`）。示例最小元数据：

```json
{
  "manifest_version": "0.1.0",
  "dataset_id": "user_al_targets_v0.1",
  "origin": "external",
  "source_class": "literature",
  "redistributable": false,
  "license": {"name": "user-local-license", "notes": "local use only"},
  "sources": [{"source_id": "your-source", "doi": "...", "access_date": "YYYY-MM-DD"}],
  "targets": {
    "Al": {
      "neutral_species_id": "Al", "ion_species_id": "Al+",
      "ionization_process_id": "al_ionization",
      "molar_mass_kg_mol": 0.0269815,
      "sputter_threshold_eV": 25.0, "sputter_reference_energy_eV": 300.0,
      "sputter_yield_ref": 0.6, "sputter_exponent": 1.0,
      "gamma_see_threshold_eV": 0.0, "gamma_see_reference_energy_eV": 300.0,
      "gamma_see_ref": 0.1, "gamma_see_max": 0.5
    }
  }
}
```

- `redistributable: false` 的 manifest 必须通过 `allow_restricted_local=True`（CLI `--allow-restricted-local`）加载，并应放在 `data_local/`；**禁止提交原始受限数据**。
- 靶 manifest 的 `origin` 需为 `synthetic/external/published_fit`；`source_class` 需为六类之一或 `unclassified_external`；缺失时按旧 origin 保守回退。
- 混合来源（例如 Ar 速率合成 + 靶外部理论/文献）导出的状态自动标记 `mixed_synthetic_external_sources`，不会误标为真实数据支持。

## 4. 公开仓库资产清单与不得伪造规则

当前公开仓库只包含合成基准资产（验证表 `results/phase6/tables/data_asset_inventory.csv`）：

- `ar_synthetic_rate_benchmark_v0.1`：解析合成 Ar 截面，`origin=synthetic`、`source_class=synthetic`、`redistributable=true`；
- `ar_metal_synthetic_rate_benchmark_v0.1`：合成 Al/Cu 电离，显式 synthetic；
- `ar_metal_synthetic_targets_v0.1`：合成 Al/Cu 溅射/SEE 闭合，显式 synthetic；
- 波形示例 `examples/waveforms/hipims_synthetic_waveform_v0.1.csv` 明确为合成（由合成梯形脉冲导出）用于验证导入格式，不是实测波形；
- Phase 5 观测/标定/噪声全部 synthetic。

**红线**：不得把合成/占位数据标为 `evaluated`/`literature`/`experimental`；不得凭记忆填写材料常数/文献表；不得把受限原始数据提交到公开仓库；所有物理常数、来源/许可/哈希必须可追溯。

## 5. Phase 7 实际数据接入与处理状态

Phase 7 在本地 `data_local/` 实际摄取了 5 个真实外部数据集（不提交 raw 文件）：NIFS/IEEJ Ar、LXCat Puech Ar、NIFS ALADDIN Al/Cu I 电离、NIFS ALADDIN Ar I 与 Ar II 电离；公开仓库新增 CC BY 4.0 文献靶拟合资产 `ar_al_cu_literature_targets_v0.1`（Gudmundsson 2020/Anders 2010）。详细来源、哈希、许可与基准见 [phase7_data_and_benchmarks.md](phase7_data_and_benchmarks.md)、[validation_phase7.md](validation_phase7.md) 与联网检索记录 [phase7_web_data_search.md](phase7_web_data_search.md)。项目代码采用 MIT License（所有者 2026-12-30 确认），不覆盖本地受限/第三方数据（见 [THIRD_PARTY_DATA.md](../THIRD_PARTY_DATA.md)）。

27 项需求登记新增字段 `phase7_status`（取值 `acquired_callable` / `source_found_license_pending` / `theoretically_supplemented` / `no_reliable_data`）、`phase7_assets`、`phase7_evidence`，完整逐项证据：`results/phase7/tables/phase7_data_requirement_status.csv`。汇总：`acquired_callable=9`（Ar 弹性/激发/电离、Al/Cu 电离、Al/Cu 溅射与自溅射、标准摩尔质量）、`source_found_license_pending=2`（Al/Cu 表面专属 SEE）、`theoretically_supplemented=6`（壁损失/储气交换/金属损失/IR 交换/稀薄化/Maxwell EEDF 有效闭合或理论假设）、`no_reliable_data=10`（Ar* 步进、Al/Cu 激发/弹性/电荷交换、η_abs、SEE/加热拆分、等离子体势、N₂/AlN 表面参数、真实波形、真实 Mode C 观测、完整器件级基准）。

**Phase 10 当前状态（统一字段 `current_status`，保留 `phase7_status`/`phase8_status` 历史）**：28 项当前计数为 `acquired_callable=8`、`partially_acquired_callable=7`（Al/Cu 激发、Al/Cu SEE、Cu 电离、波形、文献工况）、`theoretically_supplemented=8`、`no_reliable_data=5`、`source_found_license_pending=0`；Phase 7 历史 `acquired_callable=9` 保持不变（拆分出的两项均保留 no_reliable_data 历史，Phase 7 no_reliable_data=11、总数 28）。Ar* 理论电离归入 `DATA-AR-STEPWISE-IONIZATION`（`ar_star_stepwise_beb_v0.1:ar_star_stepwise_ionization`，来源类别 theoretical），猝灭归入 `DATA-AR-QUENCHING`（no_reliable_data）；Cu 电离/激发、波形、文献基准与加热拆分均追加 Phase 10 证据/历史。逐项 `current_status`、`status_history` 与当前 UI/CLI 统计一致。详见 [phase10_self_consistent_closure_and_cu_network.md](phase10_self_consistent_closure_and_cu_network.md) 与 [validation_phase10.md](validation_phase10.md)。

Phase 8–9 历史状态：27 项口径下 Phase 9 当前计数曾为 `acquired_callable=9`、`partially_acquired_callable=5`、`theoretically_supplemented=7`、`no_reliable_data=6`；Phase 10 拆分与数据状态更新后以 28 项登记为准。详见 [phase9_physics_credibility_convergence.md](phase9_physics_credibility_convergence.md) 与 [validation_phase9.md](validation_phase9.md)。

**Phase 11 状态**：数据需求登记仍为 Phase 10 的 28 项，未新增伪造速率或受限原始数据。Phase 11 碰撞网络审计（`results/phase11/tables/collision_network_audit.csv`）确认：Ar 电子弹性/激发/电离在 10 态 IRM 内；Cu 分辨亚稳态/逐级电离与 Cu–Ar⁺ 电荷转移/Ar* Penning 仅为离线约化网络诊断；**Cu 电子弹性动量转移、Cu 重粒子/亚稳态反耦合进 10 态 IRM、Al 弹性/电荷交换/亚稳态分辨、`Ar*` 猝灭（`DATA-AR-QUENCHING`，仍 `no_reliable_data`）为显式缺失/阻塞项**，未生成任何替代速率。Cu 有效域修正为发表区间 1–7 eV（与 Ar 交集 1–5 eV），其余数据来源/许可/状态不变。详见 [phase11_hipims_maintenance_credibility_closure.md](phase11_hipims_maintenance_credibility_closure.md) 与 [validation_phase11.md](validation_phase11.md)。

本地重建步骤：
1. 将合法获得的 raw 文件放入 `data_local/sources/` 对应路径并核对 `src/pvdplasmatwin/data/manifests/local_physical_sources_v0.1.json` 中的 SHA256（raw 不入库）；
2. 运行 `python scripts/ingest_local_physical_data.py` 生成 `data_local/rates/*.manifest.json`（`origin=external`、`source_class=evaluated/literature`、`redistributable=false`）与 `data_local/ingest_report_phase7.json`；
3. CLI/配置/UI 使用 `--allow-restricted-local` 与显式本地 manifest 路径；本地示例配置见 `examples/configs/local_only/`。

## Phase 12 补充状态

- Cu 高激发态（3d9 4s 4p 4P/4D/4F 5.20 eV、5s 5.35 eV、5p/4d 6.17 eV）从 Bogaerts 1998 Fig.2 获取速率表仍缺失；导致 Fig.1 ε_c 残差 −11.9%~−32.8%（不拟合掩盖）。
- Shorifuddoza Cu 弹性 evaluated 数据本地不可得；当前 Cu/Al 弹性由公开理论 screened-Coulomb Born 模型补充（source_class=theoretical，非 evaluated，低能缺极化/交换/共振）。
- Ar* 淬灭（`DATA-AR-QUENCHING`）仍 no_reliable_data；Ar* Penning 仅离线五态动力学可用，IRM 无 Ar* 状态；Al 电荷交换/亚稳态分辨、Al 弹性 evaluated 数据仍缺。
- 现有多源速率有效域：Cu Table1 1–7 eV、Ar 0.03–5 eV、组合 1–5 eV；显式 `low_te_collision_model="cross_section_extension"` 在 0.01–1 eV 使用截面积分/阈值缩放/阶跃混合近似（模型范围，明确标注），published-fit 与扩展 scope 分开报告；低温实测/评价截面、精细结构混合截面仍缺。
