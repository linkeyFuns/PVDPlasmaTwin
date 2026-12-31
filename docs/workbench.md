# 统一科研工作台（Phase 6 W6.4）

- 入口：`python -m pvdplasmatwin.cli app` 或 `streamlit run app.py`
- 实现：`src/pvdplasmatwin/app/streamlit_app.py`（路由 + Phase 1 兼容页面）、`src/pvdplasmatwin/app/unified_workbench.py`
- 后端：`discharge/`、`surface/`、`workflows.py`、`analysis.py`、`interop.py`、`capabilities.py`、`data/`；前端不复制物理公式。

## 页面与能力

侧栏顶部“工作空间”可在 **纯 Ar 全局模型（Phase 1 兼容）** 与 **统一科研工作台（Phase 6）** 间切换；Phase 1 兼容页面保持既有控件/行为，原 AppTest 回归通过。

统一工作台侧栏：

- 数据资产来源：内置合成基准（显式 synthetic）或本地 manifest（Ar 速率/金属速率/靶参数，路径可选，支持 `allow_restricted_local`）；
- 靶材元素（Al/Cu）、设备几何/工作气压/气温/储气交换/金属损失/边心比等参数（以 SI 输入并转换为内部 SI）；
- 实时显示数据来源与综合可信度状态（如 `synthetic_benchmark` / `mixed_synthetic_external_sources`）。

标签页：

1. **纯 Ar**：模式 A/B 稳态、瞬态保持、功率/气压扫描，调用 `solve_steady`/`simulate_transient`/`run_steady_scan`/导出。
2. **DCMS**：模式 B（V/I/η/等离子体势）或模式 A 稳态、电压扫描与瞬态，调用 `build_mode_b_model`/`solve_steady_metal`/`run_metal_voltage_scan`/`simulate_metal_transient`；显示 Bohm/输入电流诊断比与靶电流闭合说明。
3. **HiPIMS**：波形来源可选参数化梯形脉冲（合成）或 CSV 波形导入（显式时间单位/极性/端点/异常值/重采样策略）；调用 `HipimsIrmModel`/`solve_periodic_hipims`/导出；显示收敛周期、峰值 Te/ne、闭合误差、速率域内比例及时间序列线图。
4. **Berg**：案例/流量/分支/耦合放电参数；计算迟滞分支、折叠与根（`compute_steady_branch`/`find_steady_states`）及双向耦合（`solve_coupled_plasma_surface`）。
5. **时间/物种演化**：调用 `analysis.analyze_state_species_evolution` 对已生成的 PlasmaState 做表格式演化/份额分析。
6. **反演/UQ**：运行 Berg 合成协议参数反演 + 留出验证（`surface.inference`），显示秩/条件数/reduced χ² 与参数表；明确合成基准演示。
7. **数据来源与适用域**：显示数据需求登记摘要/表、模型能力/适用域声明（可切换模型）以及独立文献/物理验证阻塞状态。
8. **导出与验证**：下载最新 PlasmaState JSON/NPZ；执行 `save_plasma_state`→`load_plasma_state` 回读校验；生成并下载 `arspec_cr_request v0.1` 文件（Ar* 明确排除于光谱能级之外）。

## 边界

- 所有内置默认数据为合成基准；没有真实设备连接、自动控制或闭环。
- 不包含金属 CR/光谱正演、详细 N₂ 化学或真实 OES 标定；ArSpec 请求仅文件适配（`spectral_forward.included=false`）。
- AppTest 测试：`tests/test_app.py`（Phase 1 兼容回归）与 `tests/test_app_phase6.py`（统一工作台 DCMS/HiPIMS/Berg/导出校验）。
