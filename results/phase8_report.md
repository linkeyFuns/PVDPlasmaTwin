# Phase 8 验证报告（物理数据补全、反应网络与文献工况代理基准）

日期：2026-12-31。Gate：`PASS_FOR_PHASE8_MODULE_DATA_AND_LITERATURE_PROXY_SCOPE_DEVICE_VALIDATION_BLOCKED`（local mode: `full_local_physical_data`）。

> 范围：数值/物理一致性、模块级真实数据基准；HiPIMS 文献工况为显式假设的代理基准（不是完整波形数字化或实验验证）；器件级物理验证仍 BLOCKED。

## 检查结果

| ID | 状态 | 类型 | 内容 | 判据/证据 |
|---|---|---|---|---|
| P8-P0-01 | PASS | numerical_physics_consistency | Ground-referenced plasma potential sign convention and sheath power identity | E_i=V_plasma-V_target=370 eV for -350/+20 V; P_ion+P_see=P_elec+V_plasma*I; positive active target bias rejected |
| P8-STATS-01 | PASS | reporting_semantics | Ionization dataset spread semantics separated (max/min ratio vs relative difference) | max/min ratio in 1.37-2.49 and relative spread (max-min)/min up to 149% reported under distinct fields |
| P8-ADF04-01 | PASS | data_physical_ingestion | OPEN-ADAS ADF04 Al I / Cu I excitation parsed into direct Maxwellian rate tables (local-only) | raw hash verified; no data_local tracked; ADF04 excitation rate_model=maxwellian_table; positive rates; thresholds 3.43/3.45 eV; losses 4.09/3.59 eV at 3 eV; reparse matches manifest |
| P8-EXC-01 | PASS | physics_energy_balance | Al/Cu ADF04 excitation enters DCMS electron energy balance and IRM energy sink | with-excitation p_inelastic_metal > without; DCMS convergence/residual<1e-8/consistency pass for Al and Cu; Al IRM periodic converges with excitation; Cu IRM RHS shows extra electron-energy sink |
| P8-SEE-01 | PASS | physical_surface_data | Experimental CC BY 4.0 Cu Ar+ SEE anchor table and DCMS integration | Buschhaus 2022 clean Cu anchors 0.04 below 300 eV and 0.07 at 800 eV; DCMS converges with experimental SEE + ADF04 excitation; target credibility source_class=experimental |
| P8-BENCH-01 | PASS | literature_model_comparison_proxy | Literature-condition proxy HiPIMS benchmarks (Raadu 2011 Al; Gudmundsson 2022 Cu) | Both proxy cases converge with finite outputs and periodic consistency pass; manifest separates abstract-reported vs assumed parameters; no claim of full waveform/experimental validation |

## 局限

- Literature HiPIMS benchmarks are abstract/parameter proxies with explicit assumptions; full waveform digitization and exact geometry were not accessible (publisher paywall / blocked repository full text).
- Cu periodic IRM with OPEN-ADAS ADF04 excitation combined with experimental Cu SEE did not converge under the tested closure; DCMS convergence and IRM RHS energy-sink tests are reported instead.
- Al SEE experimental data (Marcak et al. 2015) found as source but no open numeric table; remains blocked.
- Ar* metastable stepwise ionization/quenching traceable rate dataset not acquired; pure-Ar optional pool contract remains without real data.
- OPEN-ADAS terms restrict redistribution; raw ADF04 and derived full tables remain local-only under data_local/.
