# Phase 6 验证报告：物理可信度与软件可用性收敛

生成时间：2026-12-31T04:43:26Z  
命令：`python scripts/run_phase6_validation.py`  
状态：**PASS_FOR_NUMERICAL_AND_SOFTWARE_SCOPE_PHYSICAL_VALIDATION_BLOCKED**  
运行时间：约 26.0 s

> **范围声明**：Phase 6 验证属于**数值/软件与合成基准范围**；物理验证（独立文献/实验装置定量对比）明确为 **BLOCKED**，未执行且未声称完成。全部内置速率/靶/表面参数仍显式标记为合成基准；未使用真实实验数据、未连接真实设备、未做闭环控制、未修改 ArSpecTwin。

## 1. 阶段架构与物理问题审查报告摘要

- 审查文档：[docs/phase6_audit.md](../docs/phase6_audit.md)；机器可读模型能力声明：`tables/model_capability_matrix.csv` 与 `src/pvdplasmatwin/data/manifests/model_capabilities_v0.1.json`。
- **修复的可信度缺陷**：此前 Ar–金属导出仅检查 Ar/金属速率 origin 而忽略靶闭合 origin，且 IRM 导出硬编码 `synthetic_benchmark`；现在统一经 `data/credibility.py` 组合全部数据/靶/表面组件，任一合成或未分类组件都会保持 `synthetic_benchmark`/`mixed_synthetic_external_sources`，不会误标 `model_output`。
- **数据来源联动**：`RateDataset`/`MetalTarget` 增加 `source_class`、license/sources、便携 manifest 引用（`package://`/`local://`，不再把本机绝对路径写入状态）；外部靶 manifest 支持显式加载与受限本地闸门；本地摄取与加载默认不把 external 升级为真实物理类（fallback 为 `unclassified_external`）。
- **模式 B 电学一致性**：核验 `E_i=max(0,V_p-V_target)`（`V_target<0`）、`Γ_t=I/[eA_t(1+γ)]`、`P_abs=η|V|I`、SEE/溅射闭合及靶通量拆分，误差均 `<1e-9`；明确 `I=eA_t(1+γ)Γ_t` 为输入闭合，而 0D 等离子体态反算的 Bohm 靶电流仅作诊断（记录比值，不强行相等）。
- **双区 IRM 审查**：逐样本核对 `P_elec=P_ion_target+P_see_sheath+P_plasma_pot`、`P_abs=P_see_heat+P_other_heat≤P_elec`、两区加热和与 `P_abs` 一致；周期闭合 `max_closure_relative=1.47e-07`；IR↔bulk 粒子/能量交换、稀薄化通量按体积守恒；Te 低于速率适用域比例 `0.803`（显式标记为外推，求解器冷端下限为 0）。
- **荷电/符号约定**：靶电压采用对地有符号电势（溅射靶 `V_target<0`），`E_i=V_p-V_target`（−350 V 靶/+20 V 等离子体 → 370 eV）；拒绝负 `V_p` 与正靶偏压；等离子体势与靶电压参考点、SEE 加热不重复计数均写入能力声明与状态 provenance/applicability。

## 2. 工作包完成矩阵

| 工作包 | 状态 | 交付 |
|---|---|---|
| W6.1 真实物理数据资产与来源管理 | 完成（接口/登记；真实数据未入库） | 27 项数据/闭合需求登记（`tables/data_requirement_registry.csv`）；六类 source_class + 保守混合可信度；显式外部速率/靶 manifest 加载与许可闸门；内置资产全部显式 synthetic |
| W6.2 物理模型闭合审查 | 完成 | 审查报告 `docs/phase6_audit.md`；机器可读能力/适用域声明；Mode B/IRM 一致性脚本检查；符号约定、余辉外推、重复能量计数检查 |
| W6.3 工况输入与独立验证 | 完成（物理验证 BLOCKED） | 标准化 device/condition 配置与 `run-case`；CSV 波形导入（单位/极性/周期/插值/异常值/重采样）；运行记录/哈希；数值与物理验证体制分离；文献基准阻塞登记 |
| W6.4 统一科研工作台 | 完成 | Streamlit 统一工作台（纯 Ar/DCMS/HiPIMS/Berg/演化/反演 UQ/数据适用域/导出验证）；全部调用后端；AppTest 通过 |
| W6.5 ArSpecTwin 联通准备 | 完成（文件适配规范） | `arspec_cr_request v0.1` 独立文件适配器、规范文档、样例 JSON、映射/多时空/Ar* 排除/不确定度测试；无运行期依赖 |
| W6.6 工程收口 | 完成 | 版本 0.2.0、README/路线图/架构/契约/来源/验证同步、CI Python 3.11–3.13 矩阵 + 代码检查/构建/CLI smoke、许可证建议文档 |

## 3. 数据需求与接入状态清单摘要

登记 **27** 项需求，状态分布：`available`=1，`acquirable`=11，`needs_theory`=8，`missing`=7；其中当前资产为合成的条目 11 项。

| 需求 ID | 模型范围 | 真实数据状态 | 当前资产/来源类 | 许可/接入动作 |
|---|---|---|---|---|
| DATA-AR-MOMENTUM | pure_ar_global, ar_metal_dcms, hipims_irm_periodic | acquirable | ar_nifs_ieej_20261224; ar_lxcat_puech_20260911 / evaluated | local-only ingestion under data_local/; NIFS/LXCat citation required; do not redistribute raw data |
| DATA-AR-EXCITATION | pure_ar_global, ar_metal_dcms, hipims_irm_periodic | acquirable | ar_nifs_ieej_20261224; ar_lxcat_puech_20260911 / evaluated | local-only ingestion under data_local/; NIFS/LXCat citation required; do not redistribute raw data |
| DATA-AR-IONIZATION | pure_ar_global, ar_metal_dcms, hipims_irm_periodic | acquirable | ar_nifs_ieej_20261224; ar_lxcat_puech_20260911; ar_ionization_nifs_aladdin_20261224 / evaluated | local-only ingestion under data_local/; NIFS/LXCat citation required; do not redistribute raw data |
| DATA-AR-STEPWISE | pure_ar_global | needs_theory | — / — | future CR/literature task; keep effective_lumped flag |
| DATA-AL-IONIZATION | ar_metal_dcms, hipims_irm_periodic, berg_coupled | acquirable | ar_metal_nifs_aladdin_20261230 / evaluated | local-only ingestion under data_local/; NIFS/LXCat citation required; do not redistribute raw data |
| DATA-CU-IONIZATION | ar_metal_dcms, hipims_irm_periodic | acquirable | ar_metal_nifs_aladdin_20261230 / evaluated | local-only ingestion under data_local/; NIFS/LXCat citation required; do not redistribute raw data |
| DATA-AL-EXCITATION | ar_metal_dcms, hipims_irm_periodic | missing | — / — | future scope extension; do not fabricate |
| DATA-CU-EXCITATION | ar_metal_dcms, hipims_irm_periodic | missing | — / — | future scope extension |
| DATA-AL-SPUTTER | ar_metal_dcms, hipims_irm_periodic, berg_coupled | acquirable | ar_al_cu_literature_targets_v0.1 / literature | CC BY 4.0 attribution (Gudmundsson 2020 DOI 10.1088/1361-6595/abb7bd); cite Anders 2010 fits |
| DATA-CU-SPUTTER | ar_metal_dcms, hipims_irm_periodic | acquirable | ar_al_cu_literature_targets_v0.1 / literature | CC BY 4.0 attribution (Gudmundsson 2020 DOI 10.1088/1361-6595/abb7bd); cite Anders 2010 fits |
| DATA-AL-SEE | ar_metal_dcms, hipims_irm_periodic, berg_coupled | acquirable | ar_al_cu_literature_targets_v0.1 (generic 0.07 clean / 0.16 contaminated sensitivity) / literature | surface/condition-specific sourced target manifest; otherwise retain synthetic label |
| DATA-CU-SEE | ar_metal_dcms, hipims_irm_periodic | acquirable | ar_al_cu_literature_targets_v0.1 (generic 0.07 clean / 0.16 contaminated sensitivity) / literature | sourced target manifest |
| DATA-MOLAR-MASSES | ar_metal_dcms, hipims_irm_periodic, berg_coupled | available | builtin_constants; ar_al_cu_literature_targets_v0.1 / synthetic | keep as physical constants separate from synthetic yield closures |
| CLOSURE-WALL-LOSS | pure_ar_global, ar_metal_dcms, hipims_irm_periodic | needs_theory | synthetic_case_parameters / synthetic | record device geometry/calibration assumptions; keep effective flag |
| CLOSURE-GAS-EXCHANGE | pure_ar_global, ar_metal_dcms, hipims_irm_periodic | needs_theory | synthetic_case_parameters / synthetic | document closure; calibrate with experimental data if available |
| CLOSURE-METAL-LOSS | ar_metal_dcms, hipims_irm_periodic | needs_theory | synthetic_case_parameters / synthetic | document; calibrate or replace with transport model |
| CLOSURE-ETA-ABS | pure_ar_global, ar_metal_dcms | missing | user_or_assimilation_input / calibrated | treat as calibrated/assumed parameter with uncertainty; never report as measured unless calibrated |
| CLOSURE-IR-EXCHANGE | hipims_irm_periodic | needs_theory | synthetic_case_parameters / synthetic | document effective closure |
| CLOSURE-RAREFACTION | hipims_irm_periodic | needs_theory | synthetic_case_parameters / synthetic | document; calibrate with rarefaction measurements if available |
| CLOSURE-SELF-SPUTTER | hipims_irm_periodic | needs_theory | ar_al_cu_literature_targets_v0.1 / literature | CC BY 4.0 attribution (Gudmundsson 2020 DOI 10.1088/1361-6595/abb7bd); cite Anders 2010 fits |
| CLOSURE-HEATING-SPLIT | hipims_irm_periodic | missing | synthetic_case_parameters / synthetic | treat as effective parameters with explicit assumptions/uncertainty |
| CLOSURE-PLASMA-POTENTIAL | ar_metal_dcms, hipims_irm_periodic | acquirable | assumption_default_zero / synthetic | record explicit value/assumption; no claim of measurement |
| DATA-BERG-N2-ALN | berg_branch, berg_coupled | missing | al_n2_synthetic_case / synthetic | requires sourced surface experiments/theory before real use; keep synthetic label |
| DATA-WAVEFORM | hipims_irm_periodic | acquirable | synthetic_trapezoidal_waveform / synthetic | user-supplied local CSV; record sha256 and import metadata |
| DATA-EEDF | pure_ar_global, ar_metal_dcms, hipims_irm_periodic | needs_theory | maxwellian_eedf_assumption / theoretical | document assumption; future measured EEDF requires source/uncertainty |
| DATA-OBS-MODEC | mode_c_assimilation_synthetic | missing | phase5_synthetic_observation_model / synthetic | real OES/absorption/electrical campaign and calibration required before real assimilation |
| DATA-LITERATURE-BENCHMARK | ar_metal_dcms, hipims_irm_periodic | missing | — / — | user supplies/authorizes dataset; ingest locally, verify license and fields; never substitute synthetic data |

## 4. 验收检查结果（数值/软件范围）

| 检查 ID | 验证类型 | 内容 | 结果 | 判据/证据 |
|---|---|---|---|---|
| P6-DATA-01 | data_governance | Data requirement registry covers model processes/parameters; source classes conservative; explicit external target selection supported; no restricted data tracked | **PASS** | registry>=20; all model process/param tokens covered; bundled assets synthetic/redistributable; no data_local tracked; mixed status conservative; external target loader works；tables/data_requirement_registry.csv; tables/data_asset_inventory.csv; tables/data_requirement_summary.json；value=`{"n_requirements": 27, "status_counts": {"available": 1, "acquirable": 11, "needs_theory": 8, "missing": 7}, "coverage_ok": true, "bundled_synthetic_ok": true, "tracked_data_local": "", "mixed_status": "mixed_synthetic_external_sources", "explicit_target_se...` |
| P6-AUDIT-01 | numerical_closure_audit | Physics/closure audit: Mode B current/flux/SEE/power identities, IRM waveform power partition, periodic closure and afterglow extrapolation flagging | **PASS** | Mode B identities <1e-9; closure <1e-8; IRM power partition <1e-9; periodic closure <=1e-5; P_abs<=P_elec; Te outside validity flagged；tables/physics_audit_checks.csv; tables/physics_audit_details.json; tables/model_capability_matrix.csv；value=`{"mode_b_max_residual": 0.0, "metal_closure_max_residual": 1.6535295446976985e-16, "bohm_to_imposed_current_ratio": 0.9999925264087303, "hipims_electrical_max_residual": 0.0, "hipims_period_max_closure": 1.466281220940032e-07, "below_rates_validity_fraction...` |
| P6-NUM-01 | validation_governance | Numerical and physical validation regimes explicitly separated; physical validation blocked and not claimed | **PASS** | physical status BLOCKED, performed=false, all models declare not_validated; numerical evidence separated；tables/validation_regimes.json; tables/model_capability_matrix.csv；value=`{"numerical_status": "PASS", "physical_status": "BLOCKED", "physical_validation_performed": false, "models_with_not_validated": 6}` |
| P6-WAVEFORM-01 | numerical_format_workflow | Real-format CSV waveform import (time unit/polarity/period/policies) drives periodic HiPIMS solve and PlasmaState export/roundtrip | **PASS** | CSV import deterministic and polarity-aware; periodic solve converges; electrical identities <1e-9; state roundtrip with eedf=None；waveforms/waveform_import_summary.json; waveforms/hipims_synthetic_waveform_v0.1.csv; states/ar_al_hipims_csv_state.json；value=`{"n_samples": 64, "period_s": 0.001, "time_unit": "us", "deterministic_reimport": true, "polarity_invert_ok": true, "converged": true, "n_periods": 20, "max_closure_relative": 1.8343124489156285e-07, "electrical_consistency_passed": true, "roundtrip_ok": true}` |
| P6-CONFIG-01 | numerical_workflow_reproducibility | Standardized device/condition configs run pure Ar, DCMS, HiPIMS and Berg examples with hashes, provenance and run records; explicit external target manifest selection contributes conservatively to mixed credibility | **PASS** | all example configs run/export; run_record config+device SHA256 and state hashes present; external target selection yields mixed_synthetic_external_sources；configs/config_runs_summary.json; configs/*/run_record.json; configs/*/plasma_state.json；value=`{"configs_run": ["pure_ar_steady", "dcms_steady", "dcms_transient", "dcms_scan", "hipims_csv", "berg_coupled", "berg_branch"], "all_state_records_valid": true, "dcms_credibility": "synthetic_benchmark", "hipims_credibility": "synthetic_benchmark", "berg_cou...` |
| P6-LIT-01 | physical_validation_gate | Independent literature/physical benchmark gate: blocked with evidence, synthetic substitution rejected; physical validation not claimed | **PASS** | status=blocked with >=2 blocking reasons; physical_validation_performed=false; synthetic case rejected；tables/literature_benchmark_status.json; tables/literature_benchmark_blockers.csv；value=`{"benchmark_id": "ar_al_dcms_literature_v0.1", "status": "blocked", "physical_validation_performed": false, "n_blocking_reasons": 4, "synthetic_substitution_rejected": true}` |
| P6-INTEROP-01 | interoperability_contract | Versioned PlasmaState->ArSpec CR request adapter: Ar/Ar+/total mapping, Ar* excluded from spectroscopic levels, time/zone records, EEDF/units/uncertainty, no runtime dependency | **PASS** | file schema/version valid; mapping/total/units correct; Ar* not spectroscopic; time/zone records explicit; EEDF flags correct; no ArSpecTwin import；interop/sample_arspec_cr_request_v0.1.json; interop/interop_summary.json; docs/interop/sample_arspec_cr_request_v0.1.json；value=`{"schema_version": "0.1.0", "dcms_n_records": 1, "dcms_eedf_available": true, "hipims_n_records": 122, "hipims_eedf_available": false, "ar_star_excluded": true, "spectral_forward_included": false, "mapping_ok": true, "hipims_time_zone_ok": true, "forbidden_...` |
| P6-UI-01 | software_ui_integration | Unified Streamlit workbench actually runs DCMS steady, HiPIMS periodic and Berg branch/coupling via backend APIs and supports export validation/download | **PASS** | zero exceptions/errors; DCMS/HiPIMS/Berg states and export artifact present; >=3 download buttons；tables/ui_apptest_summary.json；value=`{"events": ["btn_unified_dcms_steady", "btn_unified_hipims_run", "btn_unified_berg_branch", "btn_unified_berg_coupled", "btn_unified_validate_export"], "exceptions": 0, "errors": 0, "download_buttons": 3, "elapsed_s": 7.85}` |
| P6-ENG-01 | software_engineering | Engineering closure: version/docs/CI Python 3.11-3.13 matrix/build checks, CLI smoke, compile and import hygiene, license review present and owner-selected MIT LICENSE/THIRD_PARTY_DATA present | **PASS** | version=0.2.0 consistent; requires-python>=3.11 and CI matrix 3.11/3.12/3.13 with wheel/compileall; docs present; CLI smoke all rc=0; no forbidden imports; license review present；tables/engineering_checks.json；value=`{"version": "0.2.0", "ci_matrix_and_checks_ok": true, "docs_present": true, "compile_ok": true, "cli_smoke_ok": true, "forbidden_import": false, "license_review_present": true, "tracked_data_local_empty": true}` |

## 5. 数值验证与物理验证报告

### 5.1 数值/软件验证（PASS）

- 数据治理：需求登记覆盖 `27` 项；内置资产全部 synthetic/redistributable；未跟踪 `data_local/`；混合来源状态 `mixed_synthetic_external_sources`；显式外部靶选择测试通过（测试用占位物，仅验证代码路径）。
- 物理闭合/一致性：Mode B 输入/诊断/靶通量/SEE/功率一致性最大残差 `0.00e+00`；金属解闭合最大残差 `1.65e-16`；Bohm/输入电流诊断比 `1.0000`（仅诊断，非强制相等）。
- 双区 IRM：逐样本电学/加热分区最大残差 `0.00e+00`；`P_abs≤P_elec` 最大溢出 `0.00e+00 W`；周期最大闭合 `1.47e-07`；低于适用域时间/区比例 `0.803`（外推已标记）。
- CSV 波形导入：单位 `us`，周期 `0.001 s`，样本数 `64`，SHA256 `5d072b4997cb446b…`；重复导入确定性 `True`；极性翻转测试 `True`；周期求解收敛（20 周期，闭合 `1.83e-07`），导出回读 `True`。
- 配置工作流：7 个标准示例配置（纯 Ar/DCMS 稳态+瞬态+扫描/HiPIMS CSV/Berg 耦合）全部运行并写出含配置/设备 SHA256 与状态哈希的 run record；状态可信度均为 `synthetic_benchmark`；外部靶占位测试得到 `mixed_synthetic_external_sources`。
- ArSpec 文件适配：`0.1.0`；DCMS 请求 1 条记录、EEDF 可用；HiPIMS 请求 122 条 (time,zone) 记录、EEDF 不可用并显式警告；Ar* 仅作有效池且 `ar_star_is_spectroscopic_level=false`；`spectral_forward.included=false`；无 ArSpecTwin 导入。
- 统一工作台：AppTest 实际执行 btn_unified_dcms_steady, btn_unified_hipims_run, btn_unified_berg_branch, btn_unified_berg_coupled, btn_unified_validate_export；异常 0、错误 0，下载按钮 3 个，用时 7.85 s。

### 5.2 物理验证（BLOCKED，未执行）

- 基准登记 `ar_al_dcms_literature_v0.1` 状态 **`blocked`**，`physical_validation_performed=False`；阻塞理由 4 条（详见 `tables/literature_benchmark_blockers.csv`）：
  - No open-licensed, device-complete Ar-Al DCMS/HiPIMS dataset with geometry, V/I waveform, pressure and measured plasma observables has been verified and ingested in this repository.
  - Public low-temperature plasma cross-section collections have redistribution/license constraints and must be ingested locally under data_local/ after source verification; they are not bundled.
  - Al sputter/SEE target closures in the repository are explicitly synthetic; substituting synthetic values would violate the no-fake-validation rule.
  - The literature O2 Berg case in Phase 4 is legacy regression-only and does not provide independent plasma/device validation.
- 验收检查确认：当尝试把合成数据组件作为独立物理基准时被明确拒绝（`synthetic_substitution_rejected=True`：synthetic component cannot be used as an independent physical benchmark）。
- 结论：Phase 6 **不构成真实物理/实验验证**；在获得许可且字段完整的独立文献/装置数据前，物理验证保持阻塞。

## 6. 交付物与可复跑命令

```bash
python -m pytest -q
python scripts/run_phase6_validation.py
python -m pvdplasmatwin.cli run-case --config examples/configs/condition_ar_al_dcms_mode_b_v0.1.json --output-dir out/dcms
python -m pvdplasmatwin.cli hipims-periodic --waveform-csv examples/waveforms/hipims_synthetic_waveform_v0.1.csv \
  --waveform-time-column time_us --waveform-voltage-column voltage_V --waveform-current-column current_A --waveform-time-unit us --waveform-period-s 0.001
python -m pvdplasmatwin.cli data-requirements
python -m pvdplasmatwin.cli model-capabilities --model ar_metal_0d_global_model
python -m pvdplasmatwin.cli literature-benchmarks
python -m pvdplasmatwin.cli arspec-request --input out/dcms/plasma_state.json --output out/arspec_request.json
```

关键交付：
- 架构与物理问题审查报告：[docs/phase6_audit.md](../docs/phase6_audit.md)
- 数据需求与接入状态：[docs/data_requirements.md](../docs/data_requirements.md)、`tables/data_requirement_registry.csv`
- 数值/物理验证报告：[docs/validation_phase6.md](../docs/validation_phase6.md)
- 统一工作台：[src/pvdplasmatwin/app/unified_workbench.py](../src/pvdplasmatwin/app/unified_workbench.py)（`python -m pvdplasmatwin.cli app`）
- ArSpec 适配规范：[docs/interop/arspec_cr_request_v0.1.md](../docs/interop/arspec_cr_request_v0.1.md)、[样例](interop/sample_arspec_cr_request_v0.1.json)
- 许可证状态与建议：[docs/license_review.md](../docs/license_review.md)
- 标准化配置与波形样例：`examples/configs/`、`examples/waveforms/`
- 机器可读摘要：`phase6_validation_summary.json`；完整表/状态：`phase6/`

## 7. 剩余阻塞项与后续 Phase 7 建议

- **阻塞项 1（物理验证）**：缺少经许可验证、设备字段完整且可公开展示的独立 Ar–Al/Cu DCMS/HiPIMS 文献/实验基准；需用户提供或授权本地数据后通过 `ingest-rates`/靶 manifest/`run-case` 接入并重新评估，严禁用合成占位数据替代。
- **阻塞项 2（真实材料/表面数据）**：Ar/Al/Cu 真实截面、Al/Cu 溅射产额/SEE 以及 N₂/AlN 表面参数尚未接入；当前全部为合成/有效闭合，需逐项来源、许可与哈希。
- **阻塞项 3（模型闭合限制）**：Mode B 中 Bohm 靶电流仅为诊断；IRM 无空间/PIC 与逐时/逐区 EEDF；余辉低 Te 外推已标记；后续若要收窄需新模型/数据，不宜通过调参掩盖。
- **库许可（已解除）**：项目所有者于 2026-12-30 确认采用 MIT License，根目录已添加 `LICENSE`，`pyproject.toml`/README/`THIRD_PARTY_DATA.md` 已同步；本地受限数据与 CC BY 4.0 归属边界仍独立适用。
- **Phase 7 建议（需用户确认后另立）**：① 在获得许可数据后完成独立物理基准接入与离线验证；② 真实 HiPIMS 波形库与采样异常处理增强；③ 若需要真实光谱对接，另立 ArSpec 光谱正演/标定与不确定度传播任务（保持文件契约、不强行运行期耦合）；④ 数据/模型配置的跨机可复现归档与实验元数据管理。

