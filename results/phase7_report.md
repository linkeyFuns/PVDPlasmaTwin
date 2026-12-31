# Phase 7 验证报告：物理数据接入与独立基准

生成时间：2026-12-31T04:44:41Z  
命令：`python scripts/run_phase7_validation.py`  
状态：**PASS_FOR_NUMERICAL_AND_INDEPENDENT_MODULE_BENCHMARK_SCOPE_DEVICE_VALIDATION_BLOCKED**  
模式：`full_local_physical_data`；运行时间约 72.9 s

> **范围声明**：Phase 7 接入的真实外部物理数据仅保存在本地 `data_local/`（版权/许可限制，不入公开仓库）；本轮完成模块级独立数据/模型基准（截面/速率、纯 Ar 全局模型、Ar–Al/Cu DCMS、HiPIMS 真实数据与开放文献范围、溅射/SEE 文献拟合、独立表面 ODE 程序）。**器件级/完整装置物理验证仍为 BLOCKED**，未声称真实设备验证；有效输运/闭合参数仍未标定，仅作为显式合成的 effective closure 组件。

## 1. 验收检查结果

| 检查 ID | 验证类型 | 内容 | 结果 | 判据/证据 |
|---|---|---|---|---|
| P7-CLOSEOUT-01 | closeout_governance | Phase 6 closeout: nonzero Vp/polarity sign tests, origin/source_class consistency, waveform+effective-closure credibility coverage, CLI/config/export source consistency | **PASS** | ground-referenced E_i=Vp-V_target (V_target<0; -350 V/+20 V -> 370 eV) and Vp<0/positive active target rejected; inconsistent origin/source_class rejected; waveform and effective_closures present; CLI/config/run_record match exported state；tests/discharge/test_phase7_sign_convention.py; results/phase7/configs (and temp CLI/config runs)；value=`{"sign_and_vp_ok": true, "origin_source_class_mismatch_rejected": true, "synthetic_waveform_classes": ["synthetic"], "closure_classes": ["synthetic"], "external_waveform_enters_credibility": true, "cli_export_credibility_match": true, "config_run_record_credibility_match": tru...` |
| P7-DATA-01 | data_physical_ingestion | Real external physical datasets ingested locally with verified raw hashes, explicit citations/local-only license flags, and all 27 requirement registry items updated with Phase 7 processing statuses | **PASS** | 5 local-only datasets hash-verified/loadable; no data_local tracked; all 27 registry items carry valid phase7_status；tables/local_physical_assets.csv; tables/phase7_data_requirement_status.csv; tables/phase7_data_requirement_summary.json; data_local/ingest_report_phase7.json；value=`{"ingested_datasets": ["ar_ionization_nifs_aladdin_20261224", "ar_lxcat_puech_20260911", "ar_metal_nifs_aladdin_20261230", "ar_nifs_ieej_20261224", "ar_plus_ionization_nifs_aladdin_20261224"], "raw_hash_ok": true, "tracked_data_local_files": "", "phase7_status_counts": {"acqui...` |
| P7-RATE-01 | independent_physical_benchmark_numerical_integration | Independent numerical integration matches production Maxwell rate evaluation; real Ar/Al/Cu datasets compared; optional local ArSpecTwin software cross-check | **PASS** | independent analytic-EEDF vs production 600-pt rate integration <5% (<=1% at Te>=2; ~3.5% at Te=1 near-threshold EEDF discretization); real Ar ionization dataset spread quantified; optional ArSpecTwin cross-check median<1%, p95<5%, max<10%；tables/benchmark_rate_integration.csv; benchmark_ionization_dataset_comparison.csv; benchmark_rate_integration_summary.json；value=`{"max_integration_relative_error": 0.03468430592208293, "ar_ionization_max_over_min_ratio": 2.4897470479278914, "ar_ionization_max_relative_spread": 1.4897470479278911, "arspectwin_local_crosscheck": {"available": true, "source_file": "ArSpecTwin/reports/p1-ar-i-lxcat-rates-20...` |
| P7-AR-01 | model_level_independent_physical_benchmark | Pure-Ar global-model reference case using real NIFS/IEEJ and LXCat Puech Ar cross sections; independent direct solver and dataset-spread comparison | **PASS** | production steady states stable/residual<1e-8/roundtrip; independent solver Te/ne relative diff <1%; real-data states mixed credibility；tables/benchmark_pure_ar_global_model.csv; benchmark_pure_ar_independent_solver.json; states/pure_ar_*_state.json；value=`{"production_nifs_ieej": {"Te_eV": 2.760750201109656, "ne_m3": 1.9855950855592982e+17, "ng_m3": 1.2071617526733334e+20, "relative_residual": 5.521744464685888e-15, "stable": true, "credibility_status": "mixed_synthetic_external_sources", "rate_dataset_id": "ar_nifs_ieej_202612...` |
| P7-DCMS-01 | model_level_independent_physical_benchmark | Ar-Al/Cu DCMS reference cases with real Ar (IEEJ/Puech), real Al/Cu ALADDIN ionisation and CC-BY literature sputter/SEE target fits; compared against synthetic baseline | **PASS** | all DCMS cases steady/stable/residual<1e-8, Mode B consistency passed, real cases mixed credibility; literature target formula agreement <1e-12；tables/benchmark_dcms_real_and_synthetic.csv; benchmark_literature_target_closure.json; benchmark_literature_target_sputter.csv; states/dcms_*_state.json；value=`{"cases": {"al_real_ieej_lit_target": {"Te_eV": 2.514509632037916, "ne_m3": 8.293846061053475e+17, "metal_ion_fraction": 0.09359057667516547, "bohm_ratio": 0.8155394449075475, "credibility": "mixed_synthetic_external_sources"}, "al_real_puech_lit_target": {"Te_eV": 2.534903597...` |
| P7-HIPIMS-01 | literature_and_real_data_model_benchmark | HiPIMS real-data baseline (IEEJ/Puech + ALADDIN Al + literature target): low-Te validity coverage, periodic/electrical closure, initial-state sensitivity and Gudmundsson 2020 literature range check | **PASS** | real-data baseline converges, closure<=1e-5, validity fraction>=0.95 (low-Te real data cover 0.03-5 eV), initial-state agreement<1e-3, peak ne in 1e18-1e19 m^-3 and Te in 2-5 eV with condition caveat；tables/benchmark_hipims_baseline.json; benchmark_hipims_literature_check.json; states/ar_al_hipims_real_ieej_lit_target.json；value=`{"baseline_ieej": {"n_periods": 21, "peak_Te_ir_eV": 3.1311149386701453, "peak_ne_ir_m3": 8.567024056114571e+18, "min_Te_ir_eV": 0.07079833690378982, "validity_fraction": 1.0, "max_closure_relative": 2.324541937046206e-07, "credibility": "mixed_synthetic_external_sources"}, "b...` |
| P7-HIPIMS-02 | numerical_stability_and_uncertainty | HiPIMS multi-power/pressure/waveform scan and ±15% key effective-closure uncertainty sweep; cycle residual and validity-domain monitoring | **PASS** | all power/pressure/waveform cases and ±15% closure perturbations converge with closure<=1e-5 and validity fraction>=0.95；tables/benchmark_hipims_cases.csv; benchmark_hipims_cycle_residuals.csv; benchmark_hipims_closure_uncertainty.csv；value=`{"scan_cases": ["power_550V_7A", "baseline_ieej_lit_al", "power_650V_11A", "pressure_1Pa", "pressure_2Pa", "pulse_150us", "pulse_200us"], "all_scan_converged": true, "all_uncertainty_sweep_converged": true, "uncertainty_peak_ne_range_m3": [7.684721605941234e+18, 9.453947429638...` |
| P7-BOHM-01 | diagnostic_distribution_and_closure_audit | Bohm target-current diagnostic vs input current across 6 DCMS voltage/pressure conditions and HiPIMS power/pressure/waveform conditions (imposed-flux limitation documented) | **PASS** | DCMS >=6 and IRM >=5 conditions yield finite positive diagnostic ratios across operating conditions; distribution reported (not forced to unity)；tables/benchmark_bohm_current_distribution.csv; benchmark_dcms_real_and_synthetic.csv; benchmark_hipims_cases.csv；value=`{"dcms_conditions": 6, "dcms_ratio_range": [0.6088835998328115, 0.9580611991252124], "dcms_ratio_median": 0.7765159017397993, "irm_conditions": 7, "irm_median_ratio_range": [0.5193786281265148, 1.5413904289269937], "note": "Target flux is imposed from I/(e A (1+gamma)); Bohm c...` |
| P7-SURFACE-01 | independent_program_benchmark | Independent Radau implementation of Berg equations matches production solver on legacy literature-traceable O2 protocol; independent sputter/SEE formula check | **PASS** | independent vs production state relative error <1e-3; deposition flux formula <1e-9; literature target formula <1e-12; surface parameters legacy-traceable/synthetic-completed noted；tables/benchmark_surface_independent_solver.json; benchmark_literature_target_closure.json；value=`{"protocol": "train_step_up", "independent_success": true, "production_success": true, "max_abs_state_error": 6.7625904875967535e-12, "max_rel_state_error": 3.039815853544157e-11, "collector_compound_flux_relative_error": 0.0, "kappa_used": 2.689192127971118e+22, "final_pressu...` |
| P7-INTEROP-01 | interoperability_contract | ArSpec CR request closed-loop samples for real pure-Ar, Ar-Al DCMS and Ar-Al HiPIMS states: Ar/Ar+/total Ar, ne, Te, EEDF, time/zone semantics verified | **PASS** | mapping values equal source states; EEDF present for steady states and unavailable for time/zone-resolved state; Ar* not spectroscopic; spectral_forward excluded；interop/arspec_request_pure_ar_real_v0.1.json; interop/arspec_request_ar_al_dcms_real_v0.1.json; interop/interop_phase7_summary.json; docs/interop/sample_arspec_cr_request_real_ar_v0.1.json；value=`{"pure_ar_request": {"path": "results/phase7/interop/arspec_request_pure_ar_real_v0.1.json", "records": 1, "eedf_available": true, "source_state": {"state_id": "phase7-pure-ar-nifs_ieej", "schema_version": "0.1.0", "mode": "A", "n_times": 1, "n_zones": 1, "zone_ids": ["chamber...` |
| P7-UI-01 | software_ui_integration | Unified Streamlit workbench loads local real Ar/metal manifests and literature target manifest, runs pure-Ar and DCMS steady cases, and shows consistent mixed credibility | **PASS** | zero exceptions/errors; pure Ar and DCMS states use real local datasets; target source_class literature; preview/state credibility mixed_synthetic_external_sources；tables/ui_phase7_local_assets.json；value=`{"exceptions": [], "errors": [], "preview_credibility": "mixed_synthetic_external_sources", "ar_state_present": true, "ar_dataset_id": "ar_nifs_ieej_20261224", "ar_credibility": "mixed_synthetic_external_sources", "dcms_state_present": true, "dcms_ar_dataset_id": "ar_nifs_ieej...` |

## 2. 实际接入的物理数据与状态

本地实际获取并由 `scripts/ingest_local_physical_data.py` 解析为标准 `RateDataset` manifest 的真实数据（全部 `origin=external`、`redistributable=false`，raw 位于 `data_local/sources/`，不在版本库）：

| 数据集 | 来源类 | 许可/引用 | 过程/处理 |
|---|---|---|---|
| `ar_nifs_ieej_20261224` | evaluated | NIFS/IEEJ Technical Report #853 (2001)，本地研究引用；需许可复核 | 1 elastic + 6 excitation 合并 + ionization（0–120/100 eV；Te 有效域 0.03–5 eV） |
| `ar_lxcat_puech_20260911` | literature | LXCat Puech 数据库，禁止再分发/商业使用；Puech & Torchin 1986 | 1 elastic + 40 excitation 逐级求和合并 + ionization（0–150/200 eV；Te 有效域 0.03–5 eV） |
| `ar_metal_nifs_aladdin_20261230` | evaluated | NIFS ALADDIN（Al BELFAST；Cu LOTZ），免费访问需引用，再分发需复核 | Al I / Cu I 电子碰撞电离（阈值 6.0/7.73 eV，1 MeV 上限；重复阈值点求平均） |
| `ar_ionization_nifs_aladdin_20261224` | evaluated | NIFS ALADDIN Ar I BELFAST | 独立 Ar I 电离基准 |
| `ar_plus_ionization_nifs_aladdin_20261224` | evaluated | NIFS ALADDIN Ar II BELFAST | 独立 Ar II 电离基准（当前求解器未跟踪 Ar II） |

- 公开仓库新增 `ar_al_cu_literature_targets_v0.1`（CC BY 4.0，Gudmundsson 2020 开放获取综述 DOI 10.1088/1361-6595/abb7bd）：Al/Cu Ar+ 溅射拟合 `a E^b`（Al 0.0296/0.512；Cu 0.1421/0.468）、金属离子自溅射拟合（Al+ 0.1042/0.370；Cu+ 0.0691/0.556），SEE 通用清洁/污染金属 400 eV 参考 0.07/0.16（非材料专属）。
- 27 项需求登记的处理状态分布：`acquired_callable`=9，`source_found_license_pending`=2，`theoretically_supplemented`=6，`no_reliable_data`=10；逐项证据见 `phase7/tables/phase7_data_requirement_status.csv`。

## 3. 独立基准与关键结果

- **截面与速率积分**：独立直接数值积分（手工 log-log + 解析 Maxwell EEDF）与生产 `RateDataset`（600 点 EEDF 网格）在 Te=1/2/3/5 eV 的最大相对差为 `3.468e-02`（出现在 Te=1 eV 近阈电离，属 600 点 EEDF 离散误差；Te≥2 eV 时 <1%）；三套真实 Ar 电离数据集在 Te=1–5 eV 的 k_iz 最大/最小比值范围为 `1.37–2.49`，对应最大相对差 `(max-min)/min` 达 `148.97%`（Te=1 eV；真实评估数据差异，非单一真值）。
- **外部软件交叉核验**：本地 ArSpecTwin 预计算 Puech 激发速率与独立积分最大相对差 `5.48e-02`（仅本地参考，不进入公开仓库/运行期依赖）。
- **纯 Ar 全局模型（真实数据）**：NIFS/IEEJ -> Te=`2.7608` eV、ne=`1.986e+17` m^-3；LXCat Puech -> Te=`2.7839` eV、ne=`1.909e+17` m^-3；独立直接求解器与生产结果 Te/ne 相对差 `3.03e-04`/`9.03e-04`。
- **Ar–Al/Cu DCMS（真实数据 + 文献靶闭合）**：Al（IEEJ+ALADDIN+文献靶）Te=`2.5145` eV、ne=`8.294e+17` m^-3、metal ion fraction=`0.0936`；Cu（IEEJ+ALADDIN+文献靶）Te=`2.3656` eV、ne=`1.947e+18` m^-3；靶拟合公式独立核验最大相对差 `0.00e+00`；文献自溅射/Ar+ 产额比 @300 eV：Al `1.566`、Cu `0.803`。
- **HiPIMS IRM（真实数据）**：基线峰值 Te_IR=`3.131` eV、ne_IR=`8.567e+18` m^-3；真实数据有效域内占比 `1.000`（合成基准为 `0.195`，原 80.3% 低于 1 eV 问题通过真实低能截面数据 + 显式 0.03–5 eV 有效域解决，但 Maxwell EEDF 仍为假设）；不同初始态收敛结果最大相对差 `3.01e-04`；多功率/气压/脉宽扫描及 ±15% 闭合参数扫描均收敛（峰值 ne 范围 `7.68e+18–9.45e+18` m^-3）；Gudmundsson 2020 开放综述 IR ne 范围 1e18–1e19 m^-3（对应 1–4 A/cm²，本基线 0.2 A/cm²，工况差异已明确）包含本基线值。
- **Bohm 电流诊断分布**：DCMS 6 个电压/气压工况 ratio 范围 `[0.609, 0.958]`（中位 `0.777`）；HiPIMS 7 个工况活跃期 ratio 中位数范围 `[0.519, 1.541]`（h_t=0.5 诊断；靶通量仍由输入电流施加，非自洽求解）。
- **表面反应独立程序**：独立 Radau 实现与生产 Berg 求解器最大相对状态差 `3.04e-11`，沉积通量公式相对差 `0.00e+00`；legacy literature-traceable O2 参数集仅作迁移/模型基准，不是真实装置验证。
- **ArSpec 接口闭环**：真实纯 Ar 状态 -> 1 条记录（EEDF 可用）；真实 Ar–Al DCMS -> 1 条记录；真实 HiPIMS -> 82 条时间/分区记录（EEDF 不可用、Ar* 排除于能级之外）；物理语义核对通过。
- **UI 本地资产**：统一工作台成功加载本地真实 Ar/金属 manifest 与文献靶 manifest 并运行纯 Ar/DCMS，来源可信度 `mixed_synthetic_external_sources`、目标来源类 `literature`，异常/错误 0。

## 4. 数值验证 / 独立物理验证 / 器件级验证分开统计

- **数值验证**：`PASS`（闭合恒等式、求解器、格式、往返、UI 等）
- **独立物理数据/模型基准（模块级）**：`PASS`（真实截面/速率数据、文献靶拟合、文献范围与独立程序对比；非完整装置验证）
- **器件级物理验证**：`BLOCKED`（未执行：无许可完整装置数据集；明确阻塞）

## 5. 可复现命令

```bash
python scripts/ingest_local_physical_data.py
python -m pvdplasmatwin.cli rates --manifest data_local/rates/ar_nifs_ieej_20261224.manifest.json --allow-restricted-local --te 1 2 3 5
python -m pvdplasmatwin.cli run-case --config examples/configs/local_only/condition_pure_ar_real_nifs_ieej_v0.1.json --output-dir out/phase7_pure_ar
python -m pvdplasmatwin.cli run-case --config examples/configs/local_only/condition_ar_al_dcms_real_local_v0.1.json --output-dir out/phase7_dcms
python -m pvdplasmatwin.cli run-case --config examples/configs/local_only/condition_ar_al_hipims_real_local_v0.1.json --output-dir out/phase7_hipims
python scripts/run_phase7_validation.py --require-local-data
```

## 6. 物理局限与下一轮建议

- Device-level physical validation remains BLOCKED: no complete licensed device dataset; current independent benchmarks are module-level.
- All local-only physical datasets (LXCat Puech, NIFS/IEEJ, NIFS ALADDIN) require citation and license review before redistribution; raw files are not committed.
- Effective transport/closure parameters (wall loss, gas exchange, metal loss, eta_abs, IRM heating split/rarefaction/self-sputter scalar ratio) remain uncalibrated model assumptions (synthetic closure component).
- Al/Cu excitation/elastic/charge-exchange and surface-specific SEE curves are not included; SEE uses generic clean/contaminated metal range 0.07-0.16; no N2/AlN real surface data.
- HiPIMS literature comparison uses open-access Gudmundsson 2020 range with condition mismatch (0.2 vs 1-4 A/cm^2) and no digitized curve; no device validation claim.
- Mode B Bohm target current remains diagnostic only; IRM diagnostic uses approximate h_t; neither is forced equal to input current.
- **下一轮建议（需用户确认另立任务）**：获取许可的 Al/Cu 表面特定 SEE/溅射实验数据、N2/AlN 真实表面参数、完整 HiPIMS 波形与装置诊断数据以完成器件级验证；校准有效输运/闭合参数并传播其不确定度；为 ArSpec 光谱正演/标定另立跨项目任务，保持文件契约与运行期独立。

## 7. 交付物

- 数据摄取：`scripts/ingest_local_physical_data.py`、`src/pvdplasmatwin/data/external.py`、`src/pvdplasmatwin/data/manifests/local_physical_sources_v0.1.json`
- 文献靶闭合：`src/pvdplasmatwin/data/manifests/ar_al_cu_literature_targets_v0.1.json`
- 数据需求 Phase 7 状态：`docs/data_requirements.md`、`results/phase7/tables/phase7_data_requirement_status.csv`
- 基准表：`results/phase7/tables/benchmark_*.csv/json`；状态：`results/phase7/states/`；互操作样例：`results/phase7/interop/`、`docs/interop/sample_arspec_cr_request_real_ar_v0.1.json`
- 报告：`results/phase7_report.md`；摘要：`results/phase7_validation_summary.json`

