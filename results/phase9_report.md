# Phase 9 验证报告（物理可信度收敛、能量损失基准与 Cu-HiPIMS 诊断）

日期：2026-12-31。Gate：`PASS_FOR_PHASE9_MODULE_CREDIBILITY_AND_DIAGNOSTIC_SCOPE_DEVICE_VALIDATION_BLOCKED`（local mode: `full_local_physical_data`）。

> 范围：数值/物理一致性、模块级真实数据与理论基准、Cu-HiPIMS 求解诊断；文献工况为显式假设代理/尝试；器件级物理验证仍 BLOCKED。

## 检查结果

| ID | 状态 | 类型 | 内容 | 判据/证据 |
|---|---|---|---|---|
| P9-POWER-01 | PASS | numerical_physics_consistency | Low-target-voltage power conservation with external/plasma-potential separation | 0 <= P_abs <= P_elec and P_ion_ext+P_see_ext=P_elec, P_ion+P_see=P_elec+P_plasma_pot on all tested low-voltage/high-Vp points |
| P9-DATA-01 | PASS | data_governance | Unified current data-status field with preserved Phase 7/8 status history | current_status present for all 27 requirements; history retained; Phase 7 counts preserved (acquired_callable=9) |
| P9-ARSTAR-01 | PASS | theoretical_atomic_data | Theoretical BEB Ar(3P2) stepwise-ionization dataset and optional Ar* pool contract | BEB source_class=theoretical; cross-section/rate positive; pure-Ar optional Ar* pool steady solve converges with explicit quench rate |
| P9-SEE-01 | PASS | surface_model_consistency | Projectile-species-aware SEE yield and explicit self-ion assumption flag | Ar+ anchor used for Ar+; self-ion yield uses explicit ratio when provided and otherwise is flagged as unverified equal-yield assumption; IRM uses composition-weighted gamma |
| P9-ENERGYLOSS-01 | PASS | independent_physical_benchmark | Independent collisional energy-loss per metal ionization benchmark and missing-channel audit | epsilon_c finite, > E_iz, decreases with Te for Al/Cu; independent recomputation matches model within 1e-12; missing Cu low metastable/elastic channels explicitly recorded |
| P9-ALSEE-01 | PASS | physical_surface_data | Local-only digitized Marcak 2015 Al Ar+ SEE anchors and DCMS integration | local target source_class=experimental with digitized anchors; DCMS converges and consistency passes; no redistribution of AIP figure |
| P9-CUHIPIMS-01 | PASS | numerical_solver_diagnostics | Actual Cu-HiPIMS periodic solve diagnostics, initial-state tests and excitation continuation | Actual periodic solver invoked for 3 initial states + 2 methods + 5 continuation factors; every outcome/error logged; convergence flagged only from solver result |
| P9-BENCH-REPORTED-01 | PASS | literature_condition_attempt | Reported-condition HiPIMS attempt with unresolved geometry/waveform explicitly logged | Both reported-condition attempts actually run and outcomes logged; unresolved geometry/waveform fields explicit; failures not hidden |

## 局限

- Cu periodic IRM with ADF04 excitation and experimental Cu SEE remains a reproducible failure/non-convergence case unless the actual solver log shows convergence; it is not hidden by falling back to old data.
- Cu ADF04 7-level dataset lacks the 1.39/1.64 eV 3d9 4s2 metastable excitation channels used in Gudmundsson 2022; collisional energy-loss comparison with the paper Fig.1 is not completed because full text was not machine-accessible here.
- Al SEE digitization is local-only from the university-archived AIP PDF; ~25% stated uncertainty and Ei<250 eV low-energy limitations apply; no redistribution.
- Self-ion SEE yields (Cu+->Cu, Al+->Al) are not measured in the available experiments; composition-weighted use flags equal-to-Ar+ as an unverified assumption unless an explicit ratio is supplied.
- Ar* BEB stepwise ionization is theoretical; Ar* quenching still requires an explicit effective quench rate and has no traceable acquired dataset.
- Reported-condition HiPIMS attempts use synthetic trapezoidal waveforms and unresolved IR geometry; they are not full literature waveform/geometry reproductions.
