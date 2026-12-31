# W1：Ar 与合成 Al/Cu 速率数据、Manifest 与 Maxwell EEDF 积分器

- 状态：**Phase 1 / W1 已完成；Phase 2 扩展了合成金属速率数据集**
- 代码：[src/pvdplasmatwin/data/rates.py](../src/pvdplasmatwin/data/rates.py)、[ingest.py](../src/pvdplasmatwin/data/ingest.py)
- 内置数据：`src/pvdplasmatwin/data/manifests/` 与 `src/pvdplasmatwin/data/rates/`
- 测试：`tests/data/test_rates.py`、`tests/data/test_ingest.py`、`tests/test_cli.py`

> 本模块只负责“速率数据契约 + Maxwell EEDF 速率积分 + 本地摄取”。**不包含**全局模型粒子/能量平衡求解器，也不提供经过评估的真实 Ar 或 Al/Cu 碰撞数据。Phase 2 新增的 `ar_metal_synthetic_rate_benchmark_v0.1` 是明确标记的合成 Al/Cu 电离基准（`scripts/build_synthetic_metal_rate_dataset.py`，Al/Cu 阈值 5.99/7.73 eV，简单解析截面形状，LF 换行锁定 sha256），**不是真实金属截面**；加载函数 `load_bundled_synthetic_metal_dataset()`，CLI 可通过 `--metal-manifest` 或本地 `data_local/` 摄取替换。真实金属数据须按本文 manifest/许可/哈希规则提供，`species_ids` 使用 `Al, Al+, Cu, Cu+`。

---

## 1. 速率系数定义与单位

对电子碰撞过程 $j$ 的截面 $\sigma_j(E)$（m$^2$，$E$ 以 eV 计），在归一化能量概率密度 $f_E(E)$（eV$^{-1}$，$\int f_E\,dE=1$）下：

$$
k_j(T_e) = \int_0^\infty \sigma_j(E)\,v(E)\,f_E(E)\,dE,\qquad
v(E)=\sqrt{\frac{2eE}{m_e}}\ \ [\text{m/s}]
$$

其中 `ELEMENTARY_CHARGE_C = 1.602176634e-19` C（SI 精确），`ELECTRON_MASS_KG = 9.1093837015e-31` kg（CODATA 2018）。单位核对：m$^2$ · m/s · eV$^{-1}$ · eV = m$^3$/s。

对 Maxwell EEDF（`maxwellian_eedf(Te)`）：

$$
f_E(E)=\frac{2}{\sqrt{\pi}}\frac{\sqrt{E}}{T_e^{3/2}}e^{-E/T_e}
$$

**闭式校验**：若 $\sigma(E)=\sigma_0$（$E\ge E_{\mathrm{th}}$）且以下为 0，则

$$
k(T_e)=\sigma_0\sqrt{\frac{8k_BT_e}{\pi m_e}}\left(1+\frac{E_{\mathrm{th}}}{k_BT_e}\right)e^{-E_{\mathrm{th}}/(k_BT_e)}
$$

代码提供 `maxwell_rate_analytic_step(te_eV, threshold_eV, sigma_constant_m2)` 作为测试参考（不是额外物理模型）。

### 数值实现细节

- 积分在阈值 $E\ge E_{\mathrm{th}}$ 上进行：网格为阈值以上的 EEDF 能量节点、截面表节点（截断到 EEDF 最大能量）及阈值本身的并集；不把阈值以下的区间与阈值以上混在同一梯形规则中，避免把截面阶跃抹平（该细节在 Te=1 eV 时可造成约 1% 偏差）。EEDF 密度线性插值，截面在 `log_log` 模式采用分段幂律插值（端点含 0 时退化为线性），表外与阈值以下截面为 0。
- 梯形积分；速率系数为 m$^3$/s。
- 若截面表上界低于 EEDF 网格上界且超过 0.1% 的 EEDF 概率位于表外，发出 `RateIntegrationWarning`（不静默外推）；门限可在后续 W2 评估时收紧。
- 不静默重归一化 EEDF；`EEDF` 自身已按 §契约 要求以 `1e-6` 容差校验归一化。

---

## 2. 过程定义与能量损失规则

`RateProcess` 字段（数据文件 `processes[]` 条目）：

| 字段 | 类型 | 说明 |
|---|---|---|
| `process_id` | str | 数据集内唯一 |
| `kind` | str | `elastic_momentum_transfer`、`ionization`、`excitation_lumped`、`stepwise_ionization`、`custom` |
| `reaction` | str | 反应式/说明 |
| `threshold_eV` | float ≥ 0 | 阈值能量 |
| `energy_loss_eV` | float ≥ 0 | 每次碰撞的能量损失（eV）；弹性过程为 0 |
| `energy_loss_rule` | str | `elastic_mass_ratio`、`constant`、`none` |
| `interpolation` | str | `log_log`（默认）或 `linear` |
| `energy_eV` | float[] | 严格递增、非负、≥2 点、须延伸超过阈值 |
| `cross_section_m2` | float[] | 非负、有限、与能量等长、阈值以上至少一个正值 |

**一致性校验**：

- `kind == "elastic_momentum_transfer"`：必须 `energy_loss_rule == "elastic_mass_ratio"` 且 `energy_loss_eV == 0`。
- `kind ∈ {ionization, excitation_lumped, stepwise_ionization}`：必须 `energy_loss_rule == "constant"` 且 `energy_loss_eV > 0`。
- `custom`：规则可为任意允许值；W2 消费自定义过程时必须显式处理其能量损失语义。

> 本阶段只定义并校验这些元数据；弹性碰撞的能量损失率（$2m_e/M$ 因子）与具体非弹性通道在 W2 的全局能量平衡中使用。

---

## 3. Manifest 与数据文件布局

内置数据采用 **manifest（元数据 + 文件哈希 + 许可）** 与 **data（过程表）** 分离：

```text
src/pvdplasmatwin/data/
├── manifests/ar_synthetic_rate_benchmark_v0.1.manifest.json
└── rates/ar_synthetic_rate_benchmark_v0.1.data.json
```

Manifest 字段（`manifest_version = 0.1.0`）：

| 字段 | 说明 |
|---|---|
| `dataset_id` | 数据集标识（也用于本地摄取输出文件名） |
| `description` | 说明 |
| `origin` | `synthetic` / `external` / `published_fit` |
| `redistributable` | JSON bool；非再分发数据必须为 `false` |
| `license` | 许可名称与备注（对象） |
| `species_ids` | 规范物种 ID 列表（经 `canonical_species_id` 规范化） |
| `validity` | 建议含 `electron_temperature_eV` 范围与备注 |
| `sources` | 来源、版本、访问日期、DOI/URL/备注等 |
| `files` | `path`（相对 manifest 目录）、`sha256`（64 位十六进制）、`redistributable`（缺省继承数据集）等 |

Data 文件（`data_version = 0.1.0`）：`dataset_id`（若存在须与 manifest 一致）与 `processes[]`（见 §2）。

**加载校验（`load_rate_dataset`）**：

1. manifest JSON 合法、`manifest_version` 匹配、必填字段齐全；
2. `origin` 合法、`redistributable` 为 bool、`license` 为对象、`species_ids` 规范化后非空；
3. `files` 非空、路径相对（拒绝绝对路径）、文件存在；
4. 逐文件校验 sha256（`verify_hash=True` 默认）；不匹配抛 `RateDataHashError`；
5. data 文件 JSON 合法、`data_version` 匹配、`dataset_id` 一致、过程非空且 `process_id` 唯一、逐过程构造 `RateProcess` 触发完整校验；
6. **许可闸门**：只要数据集或任一文件 `redistributable=false`，默认抛 `RateDataLicenseError`；仅本地 `data_local/` 场景可显式传 `allow_restricted_local=True` 加载。公开仓库与 CI 不携带、不加载受限数据。

---

## 4. 内置合成 Ar 基准数据集（非真实原子数据）

`load_bundled_synthetic_dataset()` 加载：

- `dataset_id`: `ar_synthetic_rate_benchmark_v0.1`
- `origin`: `synthetic`，`redistributable`: true，`license.name`: `synthetic-internal`
- `validity.electron_temperature_eV`: `[1.0, 5.0]`（仅合成演示范围）
- 过程（均由 `scripts/build_synthetic_rate_dataset.py` 生成）：

| process_id | kind | 阈值 / 能量损失 | 合成截面形状（m$^2$） | 网格 |
|---|---|---|---|---|
| `ar_elastic_momentum_transfer` | `elastic_momentum_transfer` | 0 / 0（`elastic_mass_ratio`） | $10^{-19}/(1+E/10)$ | 0.01–200 eV，160 点 log |
| `ar_excitation_lumped` | `excitation_lumped` | 11.55 / 11.55 eV（`constant`） | $1.2\times10^{-20}(1-11.55/E)$ | 11.55–200 eV，160 点 |
| `ar_ionization` | `ionization` | 15.76 / 15.76 eV（`constant`） | $3.0\times10^{-20}(1-15.76/E)$ | 15.76–200 eV，160 点 |

> **警告**：阈值选取有物理动机，但截面形状为简单解析合成，**不是**经过评估的 Ar 碰撞截面/速率数据；仅用于 W1 契约、哈希、许可、插值与积分器测试，不得用于真实 Ar 放电预测。真实物理工作需通过 §5 在本地摄取有许可的真实数据；W2 的参考核对另立任务并记录来源/适用域。

数据哈希（manifest 中）：`bbce961b20e9997b9a3adcebaec93ecb592ffe3a80ad1f1d8d8038a784f6c565`（由脚本以 LF 换行生成并随文件一起提交；若重建脚本产生不同字节，须同步更新 manifest。生成器与摄取器均显式写 LF，避免 Windows CRLF 与 Git 规范化后哈希不一致）。

---

## 5. 本地摄取外部/受限数据

受限真实数据（LXCat/McElroy/OPEN-ADAS 等）**不得提交到公开仓库**。流程：

1. 把原始 CSV 与 ingest spec 放在本地（如 `data_local/raw/`）；
2. 运行摄取命令，输出到 `data_local/` 下；
3. 在 W2/W3 的本地验证中显式 `allow_restricted_local=True` 加载；公开 CI 仍只跑 synthetic/可再分发表。

CSV 格式：`energy_eV,cross_section_m2`（UTF-8，可带 BOM；每行两个有限数值）。

Ingest spec（`spec_version = 0.1.0`）示例：

```json
{
  "spec_version": "0.1.0",
  "dataset_id": "ar_local_lxcat_v1",
  "description": "Local ingest of licensed Ar cross sections",
  "origin": "external",
  "redistributable": false,
  "license": {"name": "LXCat-<dataset>-terms", "notes": "local use only; do not redistribute"},
  "species_ids": ["Ar", "Ar+"],
  "validity": {"electron_temperature_eV": [1.0, 5.0], "notes": "..."},
  "sources": [
    {"source_id": "...", "version": "...", "access_date": "2026-12-30", "url": "..."}
  ],
  "processes": [
    {
      "process_id": "ar_ionization",
      "kind": "ionization",
      "reaction": "e + Ar -> Ar+ + 2e",
      "threshold_eV": 15.76,
      "energy_loss_eV": 15.76,
      "energy_loss_rule": "constant",
      "interpolation": "log_log",
      "csv": "ionization.csv"
    }
  ]
}
```

命令：

```bash
python -m pvdplasmatwin.cli ingest-rates \
  --spec data_local/raw/ingest_spec.json \
  --output-dir data_local/rates
```

规则：

- `redistributable=false` 时，输出目录路径必须包含 `data_local` 目录分量，否则抛 `RateDataLicenseError` 并返回非零退出码；如确需写到别处，必须显式加 `--allow-restricted-elsewhere`。
- CSV 路径必须相对 spec 文件；`dataset_id` 只允许字母、数字、`.`、`_`、`-`（防路径穿越）。
- 输出：`<dataset_id>.data.json` 与 `<dataset_id>.manifest.json`，并计算 data 文件 sha256 写入 manifest；`ingest-rates` 命令会用 `allow_restricted_local=True` 自检回读。
- 加载非再分发 manifest 默认失败；本地显式传 `allow_restricted_local=True`（CLI `--allow-restricted-local`）。

完整限制与数据许可清单见 [data_provenance.md](data_provenance.md)。

---

## 6. Public API 与 CLI

```python
from pvdplasmatwin.data import (
    load_bundled_synthetic_dataset, load_rate_dataset, ingest_rate_dataset,
    rate_coefficient_from_eedf, maxwellian_rate_coefficient, maxwell_rate_analytic_step,
    RateProcess, RateDataset, RateDataError, RateDataLicenseError, RateDataHashError,
)

dataset = load_bundled_synthetic_dataset()
rates = dataset.maxwellian_rate_coefficients(3.0, n_points=600)     # dict[process_id, m^3/s]
curves = dataset.maxwellian_rate_curves([1.0, 2.0, 3.0, 4.0, 5.0])  # dict[process_id, ndarray]
k = rate_coefficient_from_eedf(dataset.process("ar_ionization"), eedf)
```

CLI：

```bash
# 默认使用内置合成数据集，在 Te=2,3,4 eV 处输出全部过程速率
python -m pvdplasmatwin.cli rates --te 2 3 4

# 指定本地 manifest（受限数据需加 --allow-restricted-local）
python -m pvdplasmatwin.cli rates --manifest data_local/rates/ar_local_lxcat_v1.manifest.json \
  --te 2 3 --allow-restricted-local
```

`rates` 输出包含 dataset 元信息、过程元数据（阈值/能量损失规则/点数）、各 Te 下的 $k_j$（m$^3$/s）。

---

## 7. 本轮验证证据（W1）

见 [docs/validation.md](validation.md) §1；关键点：

- 内置数据集哈希校验加载通过；修改 data 文件 1 字节即触发 `RateDataHashError`。
- 常数阶跃截面在 Te=1,2,3,5 eV 下与闭式 Maxwell 速率一致（测试判据相对误差 `< 2e-3`；`n_points=2000` 实测最大约 `3.7e-5`，Te=1 eV）；解析式、积分器、EEDF 契约实现自洽。
- 内置数据在 1–5 eV 的速率均为正有限；离子化/集总激发速率随 Te 强上升；弹性 > 非弹性。
- 非再分发数据默认拒绝；`allow_restricted_local=True` 仅用于本地显式加载；摄取到非 `data_local` 目录被拒绝。
- wheel 构建检查确认内置 manifest 与 data JSON 被打包（`tool.setuptools.package-data`）。
- 未包含真实 Ar 速率/截面的物理验证；这是下一阶段 W2/W3 与本地真实数据摄取的任务。

## Phase 6 补充：来源类与靶 manifest

- manifest 新增可选 `source_class`（`synthetic/evaluated/literature/theoretical/experimental/calibrated`）；旧 manifest 缺失时 `synthetic→synthetic`、`published_fit→calibrated`、`external→unclassified_external`（保守，不升级为物理类）。本地 `ingest-rates` spec 同样支持 `source_class`，写出到 manifest。
- 外部靶参数使用 `load_target_manifest(path, allow_restricted_local=...)` 或 CLI `--target-manifest`；结构见 `docs/data_requirements.md` 与 `src/pvdplasmatwin/data/metal_targets.py`。
- 导出状态中 `rates` 记录 `source_class`、license、sources、便携 manifest 引用与文件哈希；混合来源可信度规则见 `docs/data_provenance.md` 与 `docs/data_requirements.md`。

## Phase 7 真实格式解析与本地摄取

`pvdplasmatwin.data.external` 提供真实外部数据格式解析器：LXCat TXT（`parse_lxcat_cross_sections`）、NIFS/IEEJ `Ar.dat`（`parse_ieej_ar_file`）、NIFS ALADDIN HTML（`parse_aladdin_ionization_html`）、多激发截面求和/有效能量损失（`build_lumped_excitation_process`）与标准本地 manifest 写出（`write_local_rate_dataset`）。`scripts/ingest_local_physical_data.py` 在校验 raw SHA256 后生成 `data_local/rates/` 下的标准 `RateDataset`（`origin=external`、`redistributable=false`，需 `allow_restricted_local=True` 加载）。来源、引用、许可与本地路径见 `data/manifests/local_physical_sources_v0.1.json` 与 `docs/phase7_data_and_benchmarks.md`。
