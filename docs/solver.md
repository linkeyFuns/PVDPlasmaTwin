# 全局模型稳态/瞬态求解器与扫描（Phase 1 / W3）

- 状态：**W3 已完成**（稳态/瞬态求解器、稳态参数扫描、守恒追踪、稳态–瞬态一致性工具、求解器容差/步长敏感性测试）
- 代码：[src/pvdplasmatwin/discharge/solver.py](../src/pvdplasmatwin/discharge/solver.py)
- 测试：[tests/discharge/test_solver.py](../tests/discharge/test_solver.py)
- 依赖：仅 W2 `ArGlobalModel`/参数/诊断 + W1 数据集；不引入新物理闭合，不依赖 ArSpecTwin
- 尚未包含：CLI 案例、`PlasmaState` 导出、最小 Streamlit 工作区（W4）；最终有限域核对与 Phase 1 闸门评审（W5）

> 内置速率数据是 W1 的**合成基准**，以下数值用于方法/实现验证，不是真实 Ar 放电或真实装置预测。

---

## 1. 求解器 API

```python
from pvdplasmatwin.data import load_bundled_synthetic_dataset
from pvdplasmatwin.discharge import (
    ArGlobalModel, ArGlobalParameters,
    solve_steady, simulate_transient, run_steady_scan, steady_transient_consistency,
    SteadySolveError, TransientSolveError,
)

rates = load_bundled_synthetic_dataset()
params = ArGlobalParameters(
    volume_m3=0.01, effective_wall_loss_area_m2=0.05, absorbed_power_W=200.0,
    gas_pressure_Pa=0.5, gas_temperature_K=300.0, gas_exchange_frequency_per_s=10.0,
)
model = ArGlobalModel(rates, params)

steady = solve_steady(model)                         # SteadySolution
traj = simulate_transient(model, steady.state, [0, 1, 5])  # TransientSolution
scan = run_steady_scan(rates, params, "absorbed_power_W", [50, 100, 200, 400])
check = steady_transient_consistency(model, steady, 5.0)
```

### 1.1 `SteadySolution`

字段：`state`（物理状态向量）、`electron_temperature_eV`、`mean_electron_energy_eV`、`absorbed_power_W`、`relative_residual`、`residual_tolerance`、`success`、`message`、`nfev`、`stable`、`eigenvalues`、`max_real_eigenvalue`、`diagnostics`（W2 `GlobalModelDiagnostics`）；`to_row()` 返回可表格化标量字典。稳定性判据：Jacobian 全部特征值实部为负（`max_real_eigenvalue < 0`）。

### 1.2 `TransientSolution`

字段：`time_s`、`states (n_times, n_state)`、`state_names`、`electron_temperature_eV`、`mean_electron_energy_eV`、累计诊断（`cumulative_source_m3`、`cumulative_wall_loss_m3`、`cumulative_energy_in_J_m3`、`cumulative_energy_loss_J_m3`）、闭合误差（`particle_balance_error_m3`、`energy_balance_error_J_m3`、相对闭合误差）、`success/message/nfev/method/rtol/atol/max_step/used_log_state/initial_state`；`to_frame()` 输出 pandas DataFrame（未开启守恒追踪时不含累计列）。

### 1.3 异常

- `SteadySolveError`：在给定初值/生成初值集合上均未达到相对残差容差；`absorbed_power_W == 0` 时明确报错（无正稳态）。
- `TransientSolveError`：`solve_ivp` 失败或 RHS 离开物理域。
- 参数/输入错误（非法 `rtol`、`max_step`、`atol`、时间网格、状态越界、未知扫描参数）抛 `ValueError` / `TypeError`，不静默修正。

---

## 2. 稳态求解策略

1. **对数状态坐标** $z=\ln y$：保证 $n_e,n_g,w_e>0$ 且含 Ar* 时 $n_*>0$；状态范围严格保持在物理域内。
2. **残差行缩放**：各平衡行按物理项量级缩放（粒子源/壁面损失；基态交换/电离/激发/复合；Ar* 源/汇；吸收功率密度/总损失），避免密度与能量行相差数十个数量级导致收敛判据失真。
3. **初值**：
   - 用户提供 `initial_guess` 时先验证其物理有效性并优先使用（无效输入直接报错，不静默替换）。
   - 未提供或未收敛时，在速率数据集适用域 $T_e$ 网格上生成物理初值：
     $n_g^{(0)}=n_{\mathrm{res}}$，由能量平衡估算 $n_e^{(0)}=(P_{\mathrm{abs}}/V)/[n_{\mathrm{res}}e(k_{\mathrm{iz}}E_{\mathrm{iz}}+k_{\mathrm{exc}}E_{\mathrm{exc}})]$（限制在 $[10^{10},10^{23}]$ m$^{-3}$），$w_e^{(0)}=\tfrac32n_e^{(0)}eT_e^{(0)}$；含 Ar* 时由激发源/（步进+淬灭）汇估算 $n_*^{(0)}$。
   - `te_guesses` 可显式覆盖温度初值网格；全部非法时报错。
4. **优化**：`scipy.optimize.least_squares(method="trf", x_scale="jac")` 在 $\ln y_0\pm\text{log\_span}$（默认 8）内有界求解；成功后若相对残差仍大于容差，用新状态处重新缩放的残差再做一次 polished 迭代。
5. **接受条件**：$\max_i |\mathrm{rhs}_i|/\mathrm{scale}_i \le \text{residual\_tolerance}$（默认 `1e-8`）。内部尝试阶段抑制 `RateIntegrationWarning`（避免远离解时的表覆盖警告刷屏），最终结果通过 `diagnostics.within_rates_validity` 显式标记适用域。
6. **多根说明**：Phase 1 纯 Ar 全局模型在已测试正功率域内按唯一正稳态处理；返回首个通过容差的根。若未来扩展出现多稳态，需要显式多初值枚举与分支选择（不在当前承诺）。

**性能**（当前合成数据、本机）：约化稳态单点约 0.15 s、nfev≈38；含 Ar* 约 0.16 s、nfev≈37；残差均为 `~1e-14`。

---

## 3. 瞬态求解策略

- 使用 `scipy.integrate.solve_ivp`，默认 `method="Radau"`、`rtol=1e-7`；支持 `method`、`rtol`、`max_step`、`atol` 覆盖。
- **正性保持**：当初始状态全部分量严格为正（常规情况）时，在对数坐标 $z=\ln y$ 积分：$\dot z_i=\mathrm{rhs}_i(y)/y_i$；物理状态始终为正。若初始 $n_*=0$（仅 Ar* 模式可能），退回物理坐标积分；测试覆盖该分支（$n_*$ 随后增长为正）。
- **守恒追踪（`track_conservation=True` 默认）**：在物理/对数状态之外附加 4 个累计诊断状态：
  $$
  \dot S_e=\text{electron\_source},\quad
  \dot L_e=\text{wall\_loss},\quad
  \dot E_{\mathrm{in}}=P_{\mathrm{abs}}/V,\quad
  \dot E_{\mathrm{loss}}=P_{\mathrm{loss}}
  $$
  初始为 0；输出
  $$
  \varepsilon_N(t)=\frac{(n_e(t)-n_e(0))-(S_e(t)-L_e(t))}{\max(|n_e|,|S_e|,|L_e|,1)},\qquad
  \varepsilon_E(t)=\frac{(w_e(t)-w_e(0))-(E_{\mathrm{in}}(t)-E_{\mathrm{loss}}(t))}{\max(|w_e|,|E_{\mathrm{in}}|,|E_{\mathrm{loss}}|,1)}
  $$
  无需事后梯形积分，闭合误差直接达到求解器精度。
- `track_conservation=False` 时仅积分物理状态，使用 W2 半解析 Jacobian（对数坐标下使用链式变换后的 Jacobian），适合快速瞬态/扫描。
- `time_s` 须非负、严格递增；单点 `[0.0]` 直接返回初态；`t_end=0` 不调用积分器。自动 `atol`：对数状态 `1e-10`、累计粒子态 `1e3` m$^{-3}$、累计能量态 `1e-12` J/m³；用户可传标量（应用于全部积分状态）或与积分维度一致的序列。

---

## 4. 稳态参数扫描

`run_steady_scan(rates, base_params, parameter, values, ...)`：

- 支持参数（`STEADY_SCAN_PARAMETERS`）：`absorbed_power_W`、`gas_pressure_Pa`、`gas_exchange_frequency_per_s`、`effective_wall_loss_area_m2`、`volume_m3`、`edge_to_center_ratio`、`wall_kinetic_energy_factor`、`wall_sheath_energy_eV`、`star_quench_frequency_per_s`。
- 逐点用 `dataclasses.replace` 构造新参数；**续算**：上一点成功解作为下一点 `initial_guess`；失败点记录 `success=False` 与 `message`，不中断扫描（如 $P_{\mathrm{abs}}=0$ 无正稳态）。非法的参数名/非有限/空序列直接报错。
- 返回 `pandas.DataFrame`，含参数名/值/状态/`absorbed_power_W`/功率与粒子通道/Te/nfev/残差/稳定性/适用域标记。

---

## 5. 稳态–瞬态一致性

`steady_transient_consistency(model, steady, duration_s, ...)`：从稳态解出发积分 `[0, duration_s]`，返回各状态最大相对偏差、Te 偏差、终态粒子/能量闭合误差、`nfev`。

---

## 6. 本轮实际验证证据（W3，2026-12-30）

测试：`tests/discharge/test_solver.py` 10 项；全仓库 111 项。

### 6.1 稳态与稳定性

| 模式 | $n_e$ (m$^{-3}$) | $T_e$ (eV) | 相对残差 | 稳定 |
|---|---:|---:|---:|---|
| 约化（内置合成速率，200 W） | 2.269330e17 | 2.749129 | 1.27e-14 | 是（max Re λ<0） |
| Ar* 池（测试常数截面，200 W） | 2.326075e17（$n_*=6.438052e15$） | 1.985568 | 5.15e-15 | 是 |

与 W2 测试内根求解结果一致（Te 在 1e-5 相对内一致）。故意给出较差但仍物理有效的初值（Te=1.2 eV、$n_e=10^{14}$ m⁻³）仍能通过生成初值/精修收敛。

### 6.2 参数扫描（内置合成速率，约化模式）

| 扫描 | 结果 |
|---|---|
| 功率 20/50/100/200/400 W | 全部成功稳定，相对残差 < 2e-14；$n_e$：2.269e16 → 4.539e17 m⁻³；$T_e$ 恒为 2.749129 eV |
| 气压 0.2/0.5/1.0/2.0 Pa | 全部成功稳定，相对残差 < 2e-14；$T_e$：3.2708 → 2.2146 eV；$n_e$：2.2736e17 → 2.1018e17 m⁻³ |

> $T_e$ 与 $P_{\mathrm{abs}}$ 无关是**约化模式**在当前闭合下的结构性结果：粒子平衡 $k_{\mathrm{iz}}(T_e)n_g=\nu_{\mathrm{wall}}(T_e)$ 只依赖 $T_e$（$n_g$ 被储气层固定），功率只决定 $n_e$。这不是普适物理结论；含 Ar* 池或中性耗尽时不再成立。已纳入有限域/模型假设说明。

扫描点 $P_{\mathrm{abs}}=0$ 被记录为 `success=False`（“absorbed_power_W must be > 0…”），后续正值点继续成功。

### 6.3 瞬态、闭合与一致性

- **稳态保持**：约化模式从稳态积分到 5 s，粒子/能量相对闭合误差 `5.5e-20` / `1.8e-16`，终态相对漂移 `< 1e-8`（实际 ~7e-15）；Ar* 模式稳态保持闭合误差 `< 1e-9`、终态漂移 `< 1e-8`。
- **功率阶跃（100 W 稳态 → 400 W 模型）**：粒子/能量闭合误差 `< 1e-9`；约 0.1 s 内达到新稳态（终态相对新稳态 `< 1e-5`，Te 偏差 `< 1e-3` eV）；该时间尺度来自当前 0D 闭合参数，不代表真实装置。
- **Ar* 零初值回退**：$n_*(0)=0$ 时使用物理坐标积分，$n_*$ 增长为正，闭合误差 `< 1e-8`，终态接近 Ar* 稳态。
- **守恒追踪关闭路径与开启路径一致**：$n_e$、$T_e$ 相对差 `< 1e-6`；对数坐标 Jacobian 与有限差分/守恒追踪结果一致。
- **稳态–瞬态一致性工具**：约化模式 5 s 保持的最大状态相对误差、Te 偏差、闭合误差均 `< 1e-8`。

### 6.4 求解器容差/步长敏感性（100 W → 400 W 功率阶跃，$t\in[0,0.5]$ s，参考为 LSODA `rtol=1e-10` + 累计诊断）

| 设置 | $n_e$ 最大相对误差 | $T_e$ 最大相对误差 | 粒子/能量闭合 |
|---|---:|---:|---|
| Radau `rtol=1e-7`（默认） | `< 1e-4`（校验） | `< 1e-5` | `< 1e-8` |
| Radau `rtol=1e-8`, `max_step=0.5` | `< 1e-4` | `< 1e-5` | `< 1e-8` |
| LSODA `rtol=1e-8` | `< 1e-4` | `< 1e-4` | `< 1e-8` |
| LSODA `rtol=1e-6` | `< 1e-4` | `< 1e-4` | `< 1e-8` |

测试同时断言默认/紧 Radau 的 Te 相对参考误差 `< 1e-5`；所有变体闭合误差 `< 1e-8`（前一轮探索实测默认 Radau 对参考 `~1e-9`–`1e-8`、LSODA 1e-6 `~1e-7`）。完整数值由 `pytest tests/discharge/test_solver.py -q` 复现。

### 6.5 错误处理

- $P_{\mathrm{abs}}=0$ 稳态求解明确抛 `SteadySolveError`；扫描记录失败行；
- 非法容差/步长/时间网格/状态/`atol` 维度均报错；瞬态积分失败包装为 `TransientSolveError`。

---

## 7. 已知局限与 W4–W5 交接

- 求解器针对 W2 的纯 Ar 0D 全局模型；尚无真实 Ar 速率数据验证、无金属/反应气体、无非 Maxwell EEDF、无空间/波形。
- 扫描仅限稳态参数；瞬态目前通过不同 `ArGlobalParameters` 模型 + 初态实现阶跃，不提供任意时间依赖功率波形（后续阶段）。
- 唯一正稳态假设适用于当前测试域；多稳态/分岔分析不在 Phase 1。
- 闭合参数（$A_{\mathrm{eff}},h_l,f_{\mathrm{wall}},E_{\mathrm{sheath}},\nu_g,\nu_q$）仍是有效模型参数，必须随结果记录并且只在有限域内使用。
- **W4 剩余工作**：`PlasmaState` 导出（模式 A/B 最小入口，含 provenance/applicability/uncertainty）、真实案例 CLI、最小 Streamlit 工作区与 AppTest、交互产物导出。
- **W5 剩余工作**：运行完整验证脚本生成 Phase 1 图表/表格/`validation_summary.json`、有限域登记、Phase 1 闸门评审与 README/报告收口。
