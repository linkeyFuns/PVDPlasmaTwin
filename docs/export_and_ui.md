# PlasmaState 导出、CLI 案例与最小工作区（Phase 1 / W4）

- 状态：**W4 已完成**
- 导出层：[src/pvdplasmatwin/export.py](../src/pvdplasmatwin/export.py)
- CLI：[src/pvdplasmatwin/cli.py](../src/pvdplasmatwin/cli.py)（`global-steady`、`global-transient`、`global-scan`、`app`）
- 可视化：[src/pvdplasmatwin/visualization/figures.py](../src/pvdplasmatwin/visualization/figures.py)
- 最小界面：[src/pvdplasmatwin/app/streamlit_app.py](../src/pvdplasmatwin/app/streamlit_app.py)、根入口 [app.py](../app.py)
- 测试：`tests/test_export.py`、`tests/test_cli.py`、`tests/test_app.py`
- 尚未包含：完整验证脚本、Phase 1 图表/`validation_summary.json`、有限域登记与闸门评审（W5）（随后由 W5 完成，见 [validation.md](validation.md)）

> **Phase 2 扩展（2026-12-30）**：新增 `metal_steady_to_plasma_state` / `metal_transient_to_plasma_state` 导出 Ar–金属结果（`Ar, Ar+, M, M+`，`target_area_m2`，模式 B 同时校验 `P_abs=η|V|I` 与 `I=e A_t(1+γ)Γ_t`，provenance 记录合成靶闭合/双数据集/`metal_spectra_or_cr_included=false`；稳态带 Maxwell EEDF，瞬态无 EEDF）。CLI 新增 `metal-steady`、`metal-transient`、`metal-scan`（`--target Al|Cu`、`--mode A|B`、`--voltage-V/--current-A/--efficiency`、`--state-out/--csv-out` 等）。最小 Streamlit 四标签工作区仍为 Phase 1 纯 Ar 案例，Phase 2 不要求 UI；详细映射见 [metal_model.md](metal_model.md)。

> **Phase 3 扩展（2026-12-30）**：新增 `hipims_periodic_to_plasma_state` 导出双区时间分辨 HiPIMS IRM 周期解（`zones=[IR, bulk]`、`Ar/Ar+/M/M+`、`n_times=201`、`eedf=None`、`voltage_V/current_A` 两区广播、`absorbed_power_W` 两区加热功率之和=`P_abs(t)`，mode B；provenance 记录波形/SEE 加热拆分/稀薄化/自溅射/周期收敛与闭合，schema v0.1 不变，ADR-0005）；CLI 新增 `hipims-periodic`（`--target`、`--period-us`、`--pulse-us`、`--on-voltage-V`、`--on-current-A`、闭合/求解参数、`--periods-csv-out`、`--state-out`）。Streamlit 工作区仍为 Phase 1；Phase 3 不要求 UI；详见 [irm_model.md](irm_model.md)。

> **Phase 5 扩展（2026-12-30）**：`EXPORT_MODES` 扩展为 `("A","B","C")`；Mode C 用于同化/模型约束状态，`power_input="mode_C_assimilated_absorbed_power"`。`export_mode_c_state`（`inference/assimilation.py`）在拟合参数处构建物理稳态并以 `mode="C"` 导出：`uncertainty` 含 ne/Te/Al/Al+ 的 1σ 绝对不确定度；`provenance["mode_c_assimilation"]` 记录观测/参数/协方差/秩/条件数/剖面/留出验证/代理与精修；`applicability` 标记 synthetic Mode C；schema 仍为 `0.1.0`（ADR-0007）。无新增 UI 标签；Phase 5 通过 API/验证脚本交付；详见 [data_assimilation.md](data_assimilation.md)。

> 内置默认速率数据为 W1 **合成基准**；以下结果均属 Phase 1 方法/实现验证，不是真实装置定量验证。界面与 CLI 不连接真实设备、不做控制。

---

## 1. 从全局模型到 PlasmaState v0.1 的映射

`steady_to_plasma_state(model, steady, ...)` 与 `transient_to_plasma_state(model, transient, ...)` 把 W2/W3 结果写入已冻结的 `PlasmaState v0.1` 契约（见 [plasma_state_contract.md](plasma_state_contract.md)）：

| PlasmaState 字段 | 来源 / 映射 | 说明 |
|---|---|---|
| `schema_version` | `0.1.0` | 契约版本 |
| `state_id` | 调用方给定或 `ar-global-<steady\|transient>-<UTC时间戳>` | 唯一标识 |
| `mode` | `"A"`（直接吸收功率）或 `"B"`（最小 DC 电学输入） | 大小写归一化为 A/B；其他值报错 |
| `time_s` | 稳态 `[0.0]`；瞬态 `transient.time_s` | 瞬态非负严格递增 |
| `zones` | 单区 `chamber`：体积=`volume_m3`，`wall_loss_area_m2=effective_wall_loss_area_m2` | 描述中记录 `edge_to_center_ratio`；该面积是**有效损失面积**，不是几何表面积 |
| `species_densities_m3["Ar"]` | 基态 Ar 密度 $n_g$ | 形状 `(n_times, 1)` |
| `species_densities_m3["Ar+"]` | 电子密度 $n_e$ | 准中性 $n_i=n_e$（模型不单独演化离子密度） |
| `species_densities_m3["Ar*"]` | 仅当 `include_excited_pool=True` | 有效集总池（`effective_lumped`），**不是光谱能级** |
| `electron_density_m3` | $n_e$ | `(n_times, 1)` |
| `electron_temperature_eV` | $2w_e/(3 n_e e)$ | 逐时间/分区 |
| `mean_electron_energy_eV` | $1.5 T_e$（Maxwell） | 逐时间/分区 |
| `eedf` | 稳态：`maxwellian_eedf(Te)`；瞬态：`None` | v0.1 每个状态仅一个 EEDF；瞬态保留 Te(t)，不伪造单一 EEDF |
| `gas_pressure_Pa` / `gas_temperature_K` | 模型参数常数 | 0D 均匀 |
| `absorbed_power_W` | 模式 A：模型 `absorbed_power_W`；模式 B：$\eta_{\mathrm{abs}}|V|I$ | 逐时间常数数组；模式 B 必须与模型功率一致 |
| `voltage_V` / `current_A` | 稳态来自 DC 参数；瞬态可为标量（广播）或长度 T 序列 | 模式 A 可选且需成对提供；模式 B 必需 |
| `uncertainty` | 可选调用方传入 `Mapping[str, array]` | Phase 1 尚无标定不确定度模型；默认空字典，不把求解残差伪装成不确定度（残差记录在 provenance） |
| `applicability` | 自动生成 + 可选调用方覆盖 | 含 `status`（`synthetic_benchmark` 或 `model_output`）、`model`、`chemistry`、`eedf`、`rates_origin/dataset_id`、`within_rates_validity`、`rates_validity_electron_temperature_eV`、`electron_temperature_eV_range`、`validated_domain=None`、说明 |
| `provenance` | 自动生成 + 可选 `provenance_extra` 覆盖 | 生产者/版本/UTC 时间、模型与闭合说明、功率输入方式、`parameters`（完整 `ArGlobalParameters`）、`rates`（dataset_id/origin/redistributable/manifest_path/files 的 sha256/validity）、`solution`（稳态残差/稳定性或瞬态 nfev/method/rtol/最大闭合误差）、`assumptions`、`data_sources` |

**模式 B 一致性**：`P_abs = eta_abs * |V| * I` 必须与 `model.params.absorbed_power_W` 在相对 `1e-9` 内一致，否则抛 `ValueError`，提示构造模型时使用该功率。这是有意的：模式 B 不是新的功率模型，只约束/记录功率来源。

**导出后可立即用现有契约工具检查与保存**：

```python
from pvdplasmatwin.state import save_plasma_state, load_plasma_state
manifest = save_plasma_state(state, "out/plasma_state.json")
loaded = load_plasma_state(manifest)
```

---

## 2. CLI 案例

通用参数（适用于 `global-steady`/`global-transient`/`global-scan`）：`--manifest PATH [--allow-restricted-local]`、`--mode A|B`、`--power-W`（A）、`--voltage-V/--current-A/--efficiency`（B）、`--pressure-Pa`、`--volume-L`、`--wall-loss-area-cm2`、`--gas-temp-K`、`--gas-exchange-per-s`、`--edge-to-center`、`--wall-kinetic-factor`、`--wall-sheath-eV`、`--include-excited-pool`、`--star-quench-per-s`、`--stepwise-process-id`、`--elastic/ionization/excitation-process-id`、`--te-guesses`、`--state-id`、`--state-out`。

### 2.1 稳态

```bash
python -m pvdplasmatwin.cli global-steady --power-W 200 --state-out out/steady_state.json
python -m pvdplasmatwin.cli global-steady --mode B --voltage-V -300 --current-A 1.0 --efficiency 0.8
python -m pvdplasmatwin.cli validate-state out/steady_state.json
```

输出 JSON 摘要（稳态状态量、功率/粒子通道、残差、稳定性、状态摘要与 manifest 路径）；`--state-out` 写出 `plasma_state.json` + `.npz`。

### 2.2 瞬态（保持或功率阶跃）

```bash
python -m pvdplasmatwin.cli global-transient \
  --power-W 100 --step-to-power-W 400 --duration-s 0.5 --n-times 21 \
  --state-out out/transient_state.json
```

- 先在 `--power-W` 求稳态做初值；若提供 `--step-to-power-W`（仅模式 A），在 t=0 切换到新功率模型并从旧稳态开始积分；
- 默认 `Radau rtol=1e-7`，累计守恒追踪开启（`--no-conservation` 可关闭）；`--method Radau|BDF|LSODA`、`--rtol` 可调；
- 输出终态、Te、nfev、最大粒子/能量闭合误差、状态摘要与可选 manifest 路径；导出的瞬态状态 `eedf=None`。

### 2.3 稳态参数扫描

```bash
python -m pvdplasmatwin.cli global-scan --parameter gas_pressure_Pa \
  --values 0.2 0.5 1.0 2.0 --csv-out out/scan.csv
python -m pvdplasmatwin.cli global-scan --parameter absorbed_power_W --values 0 100 200 400
```

- 输出 JSON 行（含失败行 `success=false` 与原因）与可选 CSV；`--parameter` 必须是 `STEADY_SCAN_PARAMETERS` 中字段；
- 模式 B 固定吸收功率，扫描 `absorbed_power_W` 被拒绝（返回码 2），可扫描气压等其他参数或改用模式 A。

### 2.4 启动最小工作区

```bash
python -m pvdplasmatwin.cli app
# 或 streamlit run app.py
```

错误返回码：参数/求解/加载错误由 `main()` 捕获，向 stderr 输出 `error: ...` 并返回 2；不会静默忽略非法输入。

---

## 3. 最小 Streamlit 工作区

`streamlit run app.py`（或 `python -m pvdplasmatwin.cli app`）提供单页四标签工作区：

1. **速率数据（侧栏）**：内置合成基准或本地 manifest（`data_local/`，非再分发需勾选允许受限本地）；显示数据集 ID/origin/redistributable/适用域。
2. **模型与工况参数**：模式 A/B（B 显示 V/I/η 并实时计算 `P_abs=η|V|I`）；气压、体积(L)、有效壁面损失面积(cm²)、气温、储气交换频率、边心比、壁面动能因子、鞘层能量；可选有效 Ar* 池与淬灭频率；高级过程 ID。
3. **稳态标签**：运行稳态，显示 n_e、Te、稳定性、相对残差、吸收/损失功率密度、速率适用域，稳态明细表。
4. **瞬态标签**：时长、采样点数、积分方法、rtol、模式 A 功率阶跃；显示终态、nfev、最大粒子/能量闭合误差、Plotly 时间演化图（n_e、Te、Ar/Ar* 密度、闭合误差）与数据表。
5. **参数扫描标签**：选择扫描参数与逗号分隔值，运行稳态扫描，显示 Plotly 曲线、明细表与扫描 CSV 下载；失败点单列显示。
6. **导出标签**：最近一次稳态/瞬态结果自动转换为 `PlasmaState v0.1`，展示 state_id、mode、n_times、species、Te/n_e 范围与适用域状态，提供 manifest JSON 与数组 NPZ 下载及摘要查看。

**状态一致性**：模型/数据集/功率模式签名（`_model_signature`）变化时清空旧稳态/瞬态/扫描/导出，避免混用不同参数结果。界面核心调用 `solve_steady` / `simulate_transient` / `run_steady_scan` / `steady_to_plasma_state` / `transient_to_plasma_state`，不重复物理公式。

**AppTest 覆盖**（`tests/test_app.py`）：默认模式 A 稳态→瞬态功率阶跃→扫描→导出；启用有效 Ar* 池后稳态（4 状态、Ar* 物种）；切换模式 B 后稳态/瞬态保持与导出（`power_input=mode_B_dc_eta_abs_V_I`）；全程无未捕获异常/错误横幅、下载按钮存在。

**界面限制**：不显示二维空间、波形/脉冲、金属/分子化学；不连接设备；本地 manifest 路径输入只做加载与错误提示（AppTest 不模拟浏览器文件选择器）。默认值对应 W1 合成基准示例工况。

---

## 4. W4 实际验证证据

```text
python -m pytest tests/test_export.py tests/test_cli.py tests/test_app.py -q
15 passed
```

- 导出契约：模式 A/B 稳态与瞬态字段/形状/单位/来源/适用域/不确定度注入；Ar* 有效池仅启用时出现；稳态 EEDF 为 Maxwell、瞬态 `eedf=None`；JSON+NPZ 往返通过。
- 模式 B：$\eta|V|I$ 与模型功率不一致时明确报错；缺失 V/I、非法模式/电流均报错。
- CLI：模式 A/B 稳态与状态导出、瞬态功率阶跃与闭合误差、气压/功率扫描、失败行、参数错误返回码 2。
- 界面：AppTest 点击稳态/瞬态/扫描/Ar* 池/模式 B 全流程通过（实际运行约数秒；具体输出由 pytest 复现）。

W5 将运行完整验证脚本、生成 Phase 1 图表/表格/`validation_summary.json`、完成有限域登记与 README 报告收口。

## Phase 6 扩展：可信度/能力声明、统一工作台与 ArSpec 文件适配

- **导出元数据**：所有模型导出经 `data/credibility.py` 组合数据/靶/表面组件，写入 `applicability.data_credibility`、`applicability.model_capability`、`applicability.physical_validation`、`applicability.uncertainty_status` 与 `provenance` 便携来源引用；混合来源不会误标 `model_output`，`PlasmaState v0.1` schema 不变（ADR-0008）。
- **统一科研工作台**：`python -m pvdplasmatwin.cli app` 启动；侧栏“工作空间”切换 **Phase 1 兼容页** 与 **Phase 6 统一科研工作台**。统一工作台覆盖纯 Ar、DCMS（模式 A/B、稳态/瞬态/扫描）、HiPIMS（梯形/CSV 波形、周期求解）、Berg（分支/耦合）、时间/物种演化、合成反演/UQ、数据来源与适用域、PlasmaState 导出/回读校验与 ArSpec 请求下载；前端仅编排后端接口。详见 `docs/workbench.md`。
- **ArSpecTwin 文件适配**：`pvdplasmatwin.interop` + `python -m pvdplasmatwin.cli arspec-request` 输出 `arspec_cr_request v0.1.0` JSON 文件；不导入/调用 ArSpecTwin，不包含光谱正演；`Ar*` 明确不作为真实能级。详见 `docs/interop/arspec_cr_request_v0.1.md`。
- **外部数据/靶参数选择**：CLI `--ar-manifest`/`--metal-manifest`/`--target-manifest`/`--allow-restricted-local`、配置 `data.*` 与工作台本地 manifest 输入；受限数据只读本地 `data_local/`，不提交公开仓库。

## Phase 7 补充

- 导出可信度组件新增 `waveform` 与 `effective_closures`（详见 `data/credibility.py`）；`target_source_class` 记录在 Ar–金属/IRM/C 状态 applicability 中。真实数据与合成有效闭合混合时状态为 `mixed_synthetic_external_sources`，不因加载外部数据而标为已验证。
- 统一工作台“本地 manifest”模式已验证可加载真实 Ar/金属速率与文献靶 manifest 并运行纯 Ar/DCMS（`results/phase7/tables/ui_phase7_local_assets.json`）；本地示例配置位于 `examples/configs/local_only/`（需先完成本地受限数据摄取）。
- ArSpec 文件适配新增真实纯 Ar/Ar–Al DCMS/Ar–Al HiPIMS 样例：`docs/interop/sample_arspec_cr_request_real_ar_v0.1.json`、`results/phase7/interop/`；契约不变、无运行期依赖。
