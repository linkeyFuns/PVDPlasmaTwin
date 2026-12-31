# Phase 6 验证与验收（物理可信度与软件可用性收敛）

更新：2026-12-30。**总体状态：数值/软件与合成基准范围通过；独立物理验证 BLOCKED（`PASS_FOR_NUMERICAL_AND_SOFTWARE_SCOPE_PHYSICAL_VALIDATION_BLOCKED`）**。结果报告：[results/phase6_report.md](../results/phase6_report.md)、[results/phase6_validation_summary.json](../results/phase6_validation_summary.json)。复跑：`python scripts/run_phase6_validation.py`（本机约 23 s，9/9 PASS）。

> **范围声明**：Phase 6 不构成真实物理/实验验证。全部内置速率、靶、表面参数、波形示例与同化观测均显式标记为合成基准；独立文献/实验物理基准 `ar_al_dcms_literature_v0.1` 状态为 **`blocked`**（无许可且字段完整的真实数据集入库，严禁用合成/占位数据替代）。本轮未连接真实设备、未做闭环控制、未修改 ArSpecTwin、未擅自决定许可证条款。

## 1. 数值验证 vs 物理验证体制

| 体制 | 状态 | 范围与证据 |
|---|---|---|
| 数值/软件验证 | **PASS** | 方程/量纲/闭合恒等式、Mode B 电流/靶通量/SEE/功率一致性、IRM 功率分配与周期闭合、CSV 波形导入、配置/run record 哈希、PlasmaState 往返、AppTest 工作台、CLI/compile/ruff；`tables/validation_regimes.json` |
| 物理/实验验证 | **BLOCKED（未执行）** | 无独立许可文献/装置数据；`tables/literature_benchmark_status.json`、`tables/literature_benchmark_blockers.csv`；`physical_validation_performed=false`；尝试合成数据替代会被 `validate_literature_benchmark_case` 拒绝 |
| 模型能力声明 | 全部模型 `physical_validation=not_validated` | `tables/model_capability_matrix.csv`、`src/pvdplasmatwin/data/manifests/model_capabilities_v0.1.json` |

## 2. 验收检查（脚本 9/9 PASS，详见实际结果报告）

| ID | 验证类型 | 内容 | 判据 | 证据 |
|---|---|---|---|---|
| P6-DATA-01 | 数据治理 | 27 项需求登记覆盖模型过程/参数；六类来源与保守混合可信度；显式外部靶选择；无受限数据跟踪 | 需求≥20、覆盖全部过程/参数；内置资产 synthetic/redistributable；混合状态保守；外部靶加载成功 | `tables/data_requirement_registry.csv`、`data_asset_inventory.csv`、`data_requirement_summary.json` |
| P6-AUDIT-01 | 数值闭合审查 | Mode B 电学/靶通量/SEE/功率；IRM 功率分区/周期闭合/余辉外推标志；符号约定；无重复能量计数 | 残差阈值 `<1e-9`/`<1e-8`；`P_abs≤P_elec`；低于适用域比例显式标记 | `tables/physics_audit_checks.csv`、`physics_audit_details.json`、`model_capability_matrix.csv` |
| P6-NUM-01 | 验证治理 | 数值验证与物理验证分离；物理验证 BLOCKED 且未声称 | physical BLOCKED、performed=false、所有模型 `not_validated` | `tables/validation_regimes.json` |
| P6-WAVEFORM-01 | 数值格式/工作流 | CSV 波形导入（单位/极性/周期/端点/异常值策略）+ 周期求解 + 导出往返 | 确定性重导、极性可翻转、槽周期收敛、电学一致性、状态 `eedf=None` 往返 | `waveforms/waveform_import_summary.json`、`states/ar_al_hipims_csv_state.json` |
| P6-CONFIG-01 | 数值工作流复现 | 标准配置运行纯 Ar/DCMS（稳态/瞬态/扫描）/HiPIMS CSV/Berg 耦合；run record 哈希；显式外部靶选择 | 当前与运行记录哈希完整；可信度状态正确；外部靶选择得到 `mixed_synthetic_external_sources` | `configs/config_runs_summary.json`、`configs/*/run_record.json` |
| P6-LIT-01 | 物理验证门 | 独立文献基准阻塞登记与合成替代拒绝 | status=blocked、≥2 条理由、performed=false、synthetic 拒绝 | `tables/literature_benchmark_status.json`、`literature_benchmark_blockers.csv` |
| P6-INTEROP-01 | 互操作契约 | `arspec_cr_request v0.1` 映射/Ar* 排除/时间分区逐记录/EEDF/单位/不确定度；无 ArSpecTwin 导入 | schema/version 合法；mapping/total/单位正确；Ar* 非光谱能级；时间分区明确；spectral_forward=false | `interop/sample_arspec_cr_request_v0.1.json`、`interop/interop_summary.json` |
| P6-UI-01 | 软件 UI 集成 | 统一 Streamlit 工作台 AppTest 实际运行 DCMS/HiPIMS/Berg/导出校验 | 无异常/错误；三类状态与导出产物存在；下载按钮≥3 | `tables/ui_apptest_summary.json` |
| P6-ENG-01 | 软件工程 | 版本文档一致、CI 3.11–3.13 矩阵+ruff+compileall+wheel、CLI smoke、导入卫生、许可建议 | 全部通过 | `tables/engineering_checks.json` |

### 实测关键数值（2026-12-30，本机 Python 3.13）

- **数据治理**：27 项需求（available=1、acquirable=11、needs_theory=8、missing=7）；内置资产全部 synthetic/redistributable；混合可信度测试状态 `mixed_synthetic_external_sources`；显式外部靶 manifest 加载（测试占位物）通过，未跟踪 `data_local/`。
- **物理闭合**：Mode B 输入/诊断/靶通量/SEE/功率一致性最大残差 `0.0`；金属解闭合最大残差 `1.65e-16`；Bohm/输入电流诊断比 `0.999993`（仅诊断，非强制相等）；IRM 逐样本电学/加热分区最大残差 `1.52e-16`，`P_abs≤P_elec` 溢出 `≤1e-9 W`；周期闭合 `3.64e-07`；Te 低于合成适用域 `[1,5] eV` 的时间/区比例 `0.803`，已标记为外推。
- **CSV 波形与 HiPIMS**：合成示例 CSV（`time_us/voltage_V/current_A`，`time_unit=us`，周期 `0.001 s`）重复导入确定；极性反转测试通过；周期求解 20 周期收敛，最大闭合 `2.04e-06`；导出状态 `n_zones=2, n_times=61, eedf=None`，回读通过。
- **配置与运行记录**：7 个标准示例配置（纯 Ar、DCMS 稳态/瞬态/扫描、HiPIMS CSV、Berg 耦合/Berg 分支）全部成功；run record 含配置/设备 SHA256 与状态哈希；状态可信度 `synthetic_benchmark`；显式外部靶占位选择得到 `mixed_synthetic_external_sources`。
- **文献/物理验证门**：`ar_al_dcms_literature_v0.1` 状态 `blocked`、`physical_validation_performed=false`、4 条阻塞理由；合成数据组件替代尝试被拒绝（`literature_synthetic_substitution_rejected=true`）。
- **ArSpec 文件适配**：schema `arspec_cr_request v0.1.0`；DCMS 1 条记录、EEDF 可用；HiPIMS CSV 状态 122 条 `(time, zone)` 记录、EEDF 不可用且警告；Ar* 仅有效池且 `ar_star_is_spectroscopic_level=false`；`spectral_forward.included=false`；无 ArSpecTwin 导入。
- **统一工作台**：AppTest 实际执行 DCMS 稳态、HiPIMS、Berg 分支/耦合、导出回读校验；异常/错误 0；下载按钮≥3。
- **工程检查**：软件版本 0.2.0；CI 含 Python 3.11/3.12/3.13 矩阵、ruff、compileall、`pip wheel`；CLI smoke 全部返回 0；无 ArSpecTwin/legacy 导入；许可建议文档存在；Phase 6 当时未添加 LICENSE（Phase 7 所有者确认 MIT 后已添加）。

## 3. 有限域与排除项

- 已验证域（数值/软件/合成）：D1 数据来源与显式选择；D2 数值闭合与 CSV 波形；D3 标准配置与运行记录；D4 统一工作台；D5 ArSpec 文件适配（`tables/phase6_finite_domain_registry.csv`）。
- 排除/阻塞：E1 独立真实物理/文献基准验证（BLOCKED）；E2 合成数据冒充真实数据；E3 光谱正演/标定与 Ar* 伪装为真实能级；E4 PIC-MCC、空间输运、详细 N₂/金属 CR 与真实设备闭环控制。
- 闭合限制：Mode B Bohm 靶电流仅诊断、不强制等于输入电流；IRM 余辉低 Te 低于合成适用域属外推并标记；PlasmaState v0.1 无逐时/逐区 EEDF；N₂/AlN 表面参数与全部内置材料/速率/靶/波形仍为合成。

## 4. 复跑与工程检查

```bash
python -m pytest -q
python -m ruff check src tests scripts
python -m compileall -q src scripts
python -m pip wheel . --no-deps -w dist-wheel
python scripts/run_validation.py
python scripts/run_phase2_validation.py
python scripts/run_phase3_validation.py
python scripts/run_phase4_validation.py
python scripts/run_phase5_validation.py
python scripts/run_phase6_validation.py
```

CI 在 Python 3.11/3.12/3.13 上运行测试、ruff、compileall、wheel build 与 CLI smoke；Phase 1–6 验证脚本在 Python 3.13 job 运行。本机（Windows，Python 3.13）：全量 pytest **224 passed**（既有 192 + Phase 6 新增 32）；Phase 6 验证脚本 9/9 PASS（约 23 s）；Phase 1–5 验证脚本与测试保持通过（实际以 CI 与本地记录为准）。

## 5. 阻塞项与 Phase 7 建议

1. **物理验证阻塞**：缺少许可允许、字段完整的独立 Ar–Al/Cu DCMS/HiPIMS 文献/装置数据集；需用户提供/授权本地接入后重新运行独立基准比较。
2. **真实材料/表面数据缺失**：Ar/Al/Cu 碰撞截面、Al/Cu 溅射/SEE、N₂/AlN 表面参数与诊断标定均未接入真实许可数据。
3. **模型闭合限制**：Mode B Bohm 电流非强制自洽；IRM 余辉外推已标记；无逐时/分区 EEDF；后续扩展需数据与模型决策，不应通过调参掩盖。
4. **许可证（已解除）**：Phase 7 所有者已确认 MIT License，`LICENSE` 已添加；当前第三方数据边界见 `THIRD_PARTY_DATA.md`。
5. **Phase 7 建议（需另行确认）**：许可数据接入与独立物理基准验证；真实 HiPIMS 波形库/异常处理增强；若需要光谱对接，另立 ArSpec 光谱正演/标定与不确定度传播任务（保持文件契约、不强行耦合）；实验元数据与跨机复现归档。
