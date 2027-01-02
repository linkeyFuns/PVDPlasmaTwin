# ArSpecTwin CR 输入文件适配规范（`arspec_cr_request` v0.1.0）

- Schema：`arspec_cr_request`
- Schema 版本：`0.1.0`（`pvdplasmatwin.interop.ARSPEC_CR_REQUEST_VERSION`）
- 实现：`src/pvdplasmatwin/interop.py`
- 样例：`docs/interop/sample_arspec_cr_request_v0.1.json`（历史 v0.1 形状；Phase 6 验证脚本仍以 `schema_version="0.1.0"` 生成/校验）；当前 v0.2 样例见 `docs/interop/sample_arspec_cr_request_v0.2.json`，v0.2 严格协议见 `docs/phase16b_pvd_spectral_workbench.md` 与 `docs/interop/arspec_fixed_charge_state_spectrum_v0.2.md`
- 性质：**独立、版本化文件适配规范**；本仓库不导入、不调用、不修改 ArSpecTwin，也不引入运行期依赖。

## 1. 目的与边界

将 `PlasmaState v0.1` 映射为下游碰撞辐射/光谱项目（ArSpecTwin）可消费的版本化 CR 输入 JSON。适配器只做显式单位/字段映射和元数据记录，不做：
- 光谱正演/谱线合成/仪器响应/标定（`spectral_forward.included=false`，`source=null`，`calibration=null`）；
- 从有效参数推导真实激发态能级布居（`ar_excited_level_populations_m3=null`，`Ar*` 明确排除）；
- 自动平均时间/分区状态（逐 `(time_s, zone_id)` 输出记录，由下游显式选择或聚合）。

## 2. 顶层结构

```json
{
  "schema": "arspec_cr_request",
  "schema_version": "0.1.0",
  "request_id": "...",
  "created_utc": "...",
  "producer": "pvdplasmatwin",
  "producer_version": "0.2.0",
  "source_state": {
    "state_id": "...", "schema_version": "0.1.0", "mode": "B",
    "n_times": 201, "n_zones": 2, "zone_ids": ["IR", "bulk"],
    "time_s_range": [0.0, 0.001], "species_ids": ["Ar", "Ar+", "Al", "Al+"]
  },
  "units": {
    "electron_temperature_eV": "eV", "gas_temperature_K": "K",
    "electron_density_m3": "m^-3", "heavy_density_m3": "m^-3",
    "gas_pressure_Pa": "Pa", "voltage_V": "V", "current_A": "A",
    "absorbed_power_W": "W", "time_s": "s",
    "uncertainty": "same unit as corresponding quantity (1-sigma)",
    "eedf_energy": "eV", "eedf_probability": "eV^-1"
  },
  "mapping": {
    "ar_ground_m3": "species_densities_m3['Ar']",
    "ar_ion_m3": "species_densities_m3['Ar+']",
    "total_ar_m3": "sum of all Ar-element species in PlasmaState (Ar + Ar+ + Ar* if present)",
    "ar_star_effective_lumped_m3": "species_densities_m3['Ar*'] if present; effective lumped pool only",
    "ar_star_is_spectroscopic_level": false,
    "ar_excited_level_populations_m3": null,
    "excluded_as_excited_levels": ["Ar*"]
  },
  "handling": {
    "time_zone_policy": "one_record_per_time_zone_no_silent_aggregation",
    "n_records": 1,
    "zone_ids": ["chamber"],
    "time_resolved": false, "multi_zone": false,
    "eedf_policy": "embedded_state_level_reference_eedf",
    "ar_star_policy": "not_present"
  },
  "eedf": {
    "available": true, "source": "maxwellian",
    "description": "...", "energy_unit": "eV", "probability_unit": "eV^-1",
    "normalization": "integral probability_per_eV d(energy_eV) = 1",
    "energy_eV": [0.0, "..."], "probability_per_eV": ["..."],
    "scope": "steady state EEDF"
  },
  "records": [
    {
      "record_index": 0, "time_s": 0.0, "zone_id": "chamber",
      "zone_volume_m3": 0.01,
      "electron_temperature_eV": 2.5,
      "electron_density_m3": 1.0e16,
      "total_ar_m3": 1.0e20, "ar_ground_m3": 1.0e20, "ar_ion_m3": 1.0e16,
      "ar_star_effective_lumped_m3": null,
      "ar_star_present": false, "ar_star_effective_lumped": false,
      "ar_star_is_spectroscopic_level": false,
      "ar_excited_level_populations_m3": null,
      "gas_pressure_Pa": 0.5, "gas_temperature_K": 300.0,
      "voltage_V": -350.0, "current_A": 2.0, "absorbed_power_W": 490.0,
      "eedf": {"available": true, "source": "maxwellian", "note": "..."},
      "uncertainty_1sigma": {
        "electron_temperature_eV": null, "electron_density_m3": null,
        "ar_ground_m3": null, "ar_ion_m3": null,
        "ar_star_effective_lumped_m3": null, "total_ar_m3": null,
        "semantics": "state-supplied direct 1-sigma values only; no spectral uncertainty propagation; missing entries are not fabricated"
      },
      "warnings": []
    }
  ],
  "spectral_forward": {
    "included": false,
    "status": "unavailable_in_adapter",
    "source": null, "calibration": null,
    "reason": "...",
    "required_inputs_for_future_spectral_forward": ["..."],
    "uncertainty_propagation": "not_performed_to_spectra"
  },
  "source_provenance": {
    "model": "...", "model_capability": {}, "data_credibility": {},
    "physical_validation": {}, "uncertainty_status": "...",
    "provenance_keys": ["..."]
  },
  "applicability": { "...": "..." },
  "warnings": ["..."],
  "assumptions": ["..."],
  "limitations": ["..."]
}
```

## 3. 映射规则（强制性）

| 目标字段 | 来源 | 规则 |
|---|---|---|
| `ar_ground_m3` | `species_densities_m3['Ar']` | 基态氩密度，m⁻³ |
| `ar_ion_m3` | `species_densities_m3['Ar+']` | Ar⁺ 密度，m⁻³；缺失 Ar/Ar+ 时适配器报错 |
| `total_ar_m3` | 状态中全部 Ar 元素物种之和 | `Ar + Ar+ (+ Ar* 若存在)`；必须等于各分项之和（校验容差 1e-9 相对/1e-6 绝对） |
| `ar_star_effective_lumped_m3` | `species_densities_m3['Ar*']`（若有） | **仅作为有效集总池单独携带**；`ar_star_is_spectroscopic_level` 恒为 `false`；不得映射为任何真实 Ar 激发能级/光谱布居 |
| `ar_excited_level_populations_m3` | — | 恒为 `null`（适配器不伪造能级布居） |
| `electron_temperature_eV` | 同名状态字段 | eV（不转换为 K） |
| `electron_density_m3` | 同名状态字段 | m⁻³ |
| `eedf` | `state.eedf` | 有 EEDF 时嵌入 `energy_eV`/`probability_per_eV`（归一化 `∫f dE=1`，单位 eV、eV⁻¹）；`state.eedf=None`（时间/分区分辨状态）时 `available=false` 并要求下游显式选择 Maxwell 或外部 EEDF |
| `uncertainty_1sigma` | `state.uncertainty` 直接映射 | 仅传播状态已有直接 1σ；缺失为 `null`，不伪造；`total_ar_m3` 不确定度不自动合成除非显式提供；明确 `no spectral uncertainty propagation` |
| 时间/分区 | `time_s`、`zones` | 每个 `(time_s, zone_id)` 生成一条记录，不静默平均/合并；`handling.time_zone_policy=one_record_per_time_zone_no_silent_aggregation`；下游自行选择或聚合 |
| `mode`/provenance | `source_state`/`source_provenance` | 保留源状态 mode、模型能力、数据可信度与物理验证状态，不升级可信度 |
| 光谱正演 | `spectral_forward` | 本适配器恒 `included=false`、`source=null`、`calibration=null`；未来若实现必须另立版本/规范并给出标定、几何、能级 CR 与不确定度传播来源 |

## 4. 校验与版本规则

- `validate_arspec_cr_request(payload)` / `load_arspec_cr_request(path)` 校验 schema/version、必需单位、必需字段、非负/正值、总 Ar 稠密守恒、`Ar*` 非光谱标记、`ar_excited_level_populations_m3=null`、`spectral_forward.included=false`、记录唯一 `(time, zone)`、EEDF 数组形状/非负、不确定度非负。
- 任何字段语义/结构变更必须递增 `ARSPEC_CR_REQUEST_VERSION` 并保留旧版本拒绝/迁移说明；不静默解释不兼容版本。
- 本适配器不是 ArSpecTwin 运行期依赖；不修改 ArSpecTwin 仓库。下游需要光谱正演/标定时应另行建立受控接口与标定来源，不得把 `Ar*` 当作真实能级。

## 5. 使用方式

```bash
# 从任意 PlasmaState v0.1 manifest 生成请求
python -m pvdplasmatwin.cli arspec-request --input out/dcms/plasma_state.json --output out/arspec_request.json
python -m pvdplasmatwin.cli validate-arspec-request out/arspec_request.json
```

```python
from pvdplasmatwin.interop import build_arspec_cr_request, validate_arspec_cr_request, write_arspec_cr_request
from pvdplasmatwin.state import load_plasma_state

state = load_plasma_state("out/dcms/plasma_state.json")
request = build_arspec_cr_request(state)
validate_arspec_cr_request(request)
write_arspec_cr_request(request, "out/arspec_request.json")
```

测试：`tests/test_interop.py` 覆盖映射、Ar* 排除、时间/分区记录、EEDF 有无、单位/不确定度、校验篡改拒绝与样例文件。

## 6. Phase 7 真实状态闭环样例

Phase 7 额外提供由本地受限真实数据状态生成的样例（不包含原始截面数据）：`docs/interop/sample_arspec_cr_request_real_ar_v0.1.json`（真实 IEEJ Ar 纯 Ar 稳态），以及 `results/phase7/interop/` 下的真实 Ar–Al DCMS 与 Ar–Al HiPIMS（82 条 `(time, zone)` 记录、EEDF 不可用）请求；语义核对见 `docs/validation_phase7.md` 与 `results/phase7/tables/`。文件契约仍为 `0.1.0`，不改变本规范字段；真实数据状态可信度为 `mixed_synthetic_external_sources`（有效闭合参数仍为合成）并随 `source_provenance` 保留。
