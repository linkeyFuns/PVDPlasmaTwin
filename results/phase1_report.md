# Phase 1 简要报告：纯 Ar 0D 全局模型 MVP

生成时间：2026-12-30T17:28:17Z

> 范围声明：Phase 1 的验证为**合成/解析基准**验证，使用 W1 内置合成速率数据与常数阶跃解析参考；未使用真实 Ar 碰撞数据，未进行真实磁控溅射实验或真实装置定量验证。本软件不连接真实设备，不做自动控制。

## 1. 已完成能力（W1–W5）

- **W1 速率数据层**：版本化 manifest + 数据 JSON、sha256 与许可/再分发闸门、`data_local/` 本地摄取、Maxwell EEDF 速率积分（m³/s）、阈值分段避免阶跃抹平、内置合成 Ar 基准。
- **W2 全局模型核心**：Ar/Ar⁺/e（可选有效 Ar* 池）粒子/基态/Ar*/电子能量平衡、Bohm 壁面损失、线性储气层交换、半解析 Jacobian、逐点守恒诊断、DC 功率 `η|V|I`。
- **W3 求解器与扫描**：对数状态有界稳态求解（生成初值/精修、线性稳定性）、功率/气压稳态扫描（续算与失败行）、对数/物理坐标瞬态积分 + 累计粒子/能量闭合诊断、稳态–瞬态一致性与容差/步长敏感性测试。
- **W4 输出与界面**：`PlasmaState v0.1` 导出（模式 A/B、provenance/applicability/可选 uncertainty）、`global-steady/global-transient/global-scan` CLI、最小四标签 Streamlit 工作区、AppTest、JSON/NPZ/CSV 导出。
- **W5 验证与闸门**：本脚本、4 张报告图、验证表、4 个导出状态、有限域登记、`validation_summary.json` 与闸门材料。

## 2. 实测结果

| 检查 | 实际结果 | 判据 | 结果 |
|---|---|---|---|
| 速率积分解析校验（常数阶跃截面，Te=1/2/3/5 eV，n=2000） | 最大相对误差 3.636e-05 | < 2e-3 | PASS |
| 约化稳态（200 W，合成基准） | n_e=2.269330e+17 m⁻³，Te=2.749129 eV，残差 1.27e-14 | 残差 <1e-8，稳定 | PASS |
| Ar* 池稳态（测试常数截面，200 W，ν_q=1e6 s⁻¹） | n_e=2.326075e+17 m⁻³，n*=6.438052e+15 m⁻³，Te=1.985568 eV，残差 5.15e-15 | 残差 <1e-8，稳定 | PASS |
| 功率扫描 20–400 W | 5 点全部成功稳定，最大残差 1.69e-14；n_e 2.269e+16→4.539e+17 m⁻³；Te 恒为 2.749129 eV | 成功/稳定/残差<1e-8/域内 | PASS |
| 气压扫描 0.2–2.0 Pa | 5 点全部成功稳定，最大残差 2.00e-14；Te 3.2708→2.2146 eV | 成功/稳定/残差<1e-8/域内 | PASS |
| 稳态保持 5 s（一致性） | 最大状态相对误差 1.11e-16，Te 偏差 1.78e-15 eV，闭合 0.00e+00/1.46e-16 | 均 <1e-8 | PASS |
| 功率阶跃 100→400 W（0–2 s） | 粒子/能量最大闭合 9.05e-12/3.40e-12，终态相对 400 W 稳态偏差 8.84e-11 | 闭合<1e-8，偏差<1e-5 | PASS |
| Jacobian 对完整 RHS 中心差分 | 约化 1.42e-04，Ar* 池 4.89e-05 | <5e-4 | PASS |
| 求解器容差/步长敏感性（4 变体 vs LSODA 1e-10 参考） | n_e 最大相对误差 2.55e-08，Te 最大相对误差 1.75e-07，闭合 <4.30e-10 | n_e/Te <1e-4，闭合 <1e-8 | PASS |
| PlasmaState 导出/回读 | 稳态/瞬态/模式 B/Ar* 四种状态均校验回读；稳态 n_e/Te 相对误差 0.00e+00/0.00e+00；瞬态 n_times=101、eedf 为空 | 字段/来源/适用域完整，往返一致 | PASS |

全部脚本化检查：**PASS**。pytest、AppTest、CI 与无头服务检查记录见 `docs/validation.md`。

## 3. 图与数据

- [稳态扫描](figures/fig_steady_scans.png)
- [功率阶跃瞬态](figures/fig_transient_step.png)
- [求解器敏感性](figures/fig_solver_sensitivity.png)
- [速率积分校验与合成速率曲线](figures/fig_rate_validation.png)
- 导出状态：[稳态约化](states/ar_global_steady_synthetic.json)、[稳态 Ar* 池](states/ar_global_steady_lumped_pool.json)、[模式 B DC](states/ar_global_steady_mode_b.json)、[瞬态功率阶跃](states/ar_global_transient_step.json)
- 机器可读摘要：`validation_summary.json`；完整表在 `tables/`；有限域登记在 `tables/finite_domain_registry.csv`。

## 4. 有限域与局限

已登记 6 个验证域（详见 `tables/finite_domain_registry.csv`）：稳态功率/气压扫描、Ar* 池单点、功率阶跃瞬态、模式 B DC、求解器容差包络。明确排除：

- No real Ar collision/rate dataset was used in the public validation; W1 bundled dataset is synthetic.
- No real magnetron-sputtering device experiment was performed; no quantitative real-device accuracy is claimed.
- Outside the scanned conditions, Te validity [1,5] eV, or with non-Maxwellian EEDF, results are unverified.
- Spatial/2D/3D transport, gas heating, pulse/AC waveforms, secondary-electron/ohmic power partition, metals, molecular/reactive chemistry and Ar III are outside Phase 1.
- Calibrated parameter uncertainty propagation, data assimilation and closed-loop hardware control are not implemented.

关键模型假设：0D 充分混合；准中性 n_i=n_e；Maxwell EEDF；Bohm 壁面闭合使用**有效损失面积**与 h_l；壁面能量因子默认 2；基态 Ar 线性储气层交换；Ar* 为有效集总池；吸收功率直接进入电子系统；各闭合参数依赖工况/设备，不能当作普适常数。约化模式下 Te 与 P_abs 无关是结构性质，含 Ar* 或中性耗尽时不成立。

## 5. 复算命令

```bash
python -m pip install -e ".[dev]"
python -m pytest -q
python scripts/run_validation.py
python -m pvdplasmatwin.cli app        # 或 streamlit run app.py
```

## 6. 下一阶段建议（Phase 2，尚未开始）

1. 引入有许可的真实 Ar 碰撞数据做本地 W1 摄取与 W5 核对，建立真实-合成差异表（不在公开仓库分发受限数据）。
2. Ar–Al/Cu DCMS 金属溅射/电离、二次电子产额与最小模式 B 电学约束；给出电学单源不可辨识反例与 UQ。
3. 金属光谱/CR 另立独立任务，不在本仓库实现；如与外部光谱项目协作，只通过版本化状态文件接口。
