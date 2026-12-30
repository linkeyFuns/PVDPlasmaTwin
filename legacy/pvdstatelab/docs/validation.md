# 科学验证与验收记录

生成日期：2026-12-29。所有数值来自当前代码实际运行，机器可读版本见 [results/validation_summary.json](../results/validation_summary.json)，完整运行日志见 [results/validation_run.log](../results/validation_run.log)。复算命令：

```bash
.venv/Scripts/python.exe scripts/run_validation.py
.venv/Scripts/python.exe -m pytest -q
```

> 合成数据验证只说明数值实现、反演方法与可辨识性诊断在**已知真值、已知噪声模型**下自洽，不构成真实磁控溅射实验验证。

---

## 1. 验收判据与实际结果（脚本内 12/12 科学判据通过 + 整链路软件验收通过）

| # | 检查 | 实际值 | 判据 | 结果 |
|---|---|---|---|---|
| 1 | 覆盖率处于 [0,1] | 全部模拟 $[\theta_{\min},\theta_{\max}]=[0.03954,\,0.99995]$ | $-10^{-8}\le\theta\le1+10^{-8}$ | PASS |
| 2 | 物理量非负 | 最小 p / θ / 通量 / $\Phi_{\mathrm{rel}}$ = $9.55\times10^{-5}$ | $\ge-10^{-9}$ | PASS |
| 3 | 反应气体分子守恒 | 最大相对闭合误差 $2.01\times10^{-13}$ | $<10^{-8}$ | PASS |
| 4 | 稳态分子平衡 | 最大相对误差 $1.93\times10^{-16}$ | $<10^{-10}$ | PASS |
| 5 | 求解器容差/多方法一致性 | LSODA(1e-8) vs 紧 Radau：$\max|\Delta p|=4.02\times10^{-8}$ Pa，$\max|\Delta\theta_t|=8.68\times10^{-9}$，$\max|\Delta\Phi_{\mathrm{rel}}|=7.72\times10^{-9}$ | 均 $<10^{-5}$ | PASS |
| 6 | 稳态–动态长时间一致性 | 恒定流量保持终态 vs 最近稳态：$\Delta p=7.16\times10^{-6}$ Pa，$\Delta\theta_t=4.73\times10^{-7}$，$\Delta\Phi_{\mathrm{rel}}=4.21\times10^{-7}$ | 均 $<10^{-4}$ | PASS |
| 7 | 有限速率扫描收敛 | 25 s → 400 s：正向滞后 +0.614 → +0.110 sccm；反向滞后 −0.720 → −0.120 sccm | 滞后随慢扫描缩小 >2 倍并趋近折叠点 | PASS |
| 8 | 可辨识合成案例参数恢复 | 最大相对误差 0.48%，最大 $|z|=1.88$ | 成功、<$5\%$、$|z|<3.5$ | PASS |
| 9 | 可辨识性诊断 | 可辨识=True；条件数 15.20；$\max|r|=0.833$；实际秩 3/3；三个轮廓似然 CI 均闭合 | 全部满足 | PASS |
| 10 | 独立工况预测 | 留出验证标准化残差 RMS = 0.987（真值参数 0.975） | $[0.5,1.5]$ | PASS |
| 11 | 多观测量改善精度 | α_t SE $6.61\times10^{-4}\to4.86\times10^{-4}$；Y_c SE $2.59\times10^{-4}\to1.50\times10^{-4}$；仅通量条件数 40.83 → 15.20；仅通量被标强相关 | 全部满足 | PASS |
| 12 | 不可辨识反例 | 两对解 χ²=0；$p^*$ 相同；实际秩 1；条件数 $4.44\times10^{10}$；轮廓 CI $[0.05,0.50]$ 两端不闭合 | 全部满足 | PASS |
| 13 | 整链路与软件验收（不计入 `validation_summary.json` 的 12 项脚本判据） | `run_validation.py` 退出码 0；pytest 35 项通过；Streamlit AppTest 四工作区流程通过；无头服务 `/_stcore/health` 返回 `ok`（见 §7） | 全部通过 | PASS |

---

## 2. 稳态分支、折叠与模式

| 案例 | $Q_{\text{lower}}$ (sccm) | $Q_{\text{upper}}$ (sccm) | 静态宽度 (sccm) | 正向折叠 $(\theta_t,p)$ | 反向折叠 $(\theta_t,p)$ |
|---|---|---|---|---|---|
| `synthetic_lab` | 1.3528 | 1.9032 | 0.5504 | (0.4966, 0.00611 Pa) | (0.8779, 0.04450 Pa) |
| `literature_berg2005` | 4.1827 | 6.2686 | 2.0858 | (0.4100, 0.00161 Pa) | (0.8888, 0.01855 Pa) |

- 双稳窗口内（如合成案例 $Q=1.628$ sccm）`find_steady_states` 找到 3 个根：低 $p$ 稳定、中间不稳定、高 $p$ 稳定；窗口外只有 1 个稳定根。
- 稳定判据（$\max\mathrm{Re}\,\lambda<0$）与 $dQ/dp>0$ 在折叠点以外一致率 > 98%。
- 模式标签：金属态 $\theta_t\le0.1$、过渡态 $0.1<\theta_t<0.9$、化合物态 $\theta_t\ge0.9$。注意在双稳窗口内低分支于 $Q=1.628$ sccm 处 $\theta_t=0.308$，按操作阈值标为“过渡态”，但它属于金属侧稳定分支；这体现了“模式标签”与“分支稳定性”是两件事。

图：[results/figures/fig_hysteresis.png](../results/figures/fig_hysteresis.png)（稳态 S 形分支、不稳定段、正/反向动态路径与跃迁点）。

---

## 3. 动态响应与有限速率路径

合成案例阶跃（$Q_{\mathrm{low}}=0.47$ sccm、$Q_{\mathrm{high}}=3.24$ sccm；阶跃保持约 32 s）：

- 阶跃上升：金属态→化合物态；阶跃下降：化合物态→金属态；$\theta_t$、$\theta_s$ 平滑单调变化（见 [fig_dynamics.png](../results/figures/fig_dynamics.png)），与物理预期一致。
- 长保持终态与稳态偏差见判据 #6。慢扫描实验的**终点**与稳态存在有限速率残差（$Q$ 仍在变化），如 `train_ramp_up` 终态 $\Delta\theta_t=2.21\times10^{-4}$、`val_ramp_down` $\Delta\theta_t=8.75\times10^{-4}$；这些不作为稳态一致性失败，而是扫描滞后本身。

### 3.1 扫描速率收敛（合成案例，$Q\in[0.47,3.24]$ sccm，401 点）

| 时长 (s) | 正向跃迁 Q (sccm) | 反向跃迁 Q (sccm) | 正向滞后 (sccm) | 反向滞后 (sccm) |
|---|---|---|---|---|
| 25 | 2.5173 | 0.6323 | +0.6141 | −0.7205 |
| 50 | 2.3102 | 0.8947 | +0.4070 | −0.4581 |
| 100 | 2.1721 | 1.0604 | +0.2689 | −0.2924 |
| 200 | 2.0754 | 1.1640 | +0.1722 | −0.1888 |
| 400 | 2.0133 | 1.2330 | +0.1101 | −0.1198 |

静态折叠 $Q_{\text{upper}}=1.9032$、$Q_{\text{lower}}=1.3528$ sccm。有限速率下正向跃迁发生在更高流量、反向跃迁发生在更低流量，动态迟滞宽度大于静态宽度；随扫描变慢单调收敛。200 s 扫描的覆盖度跃迁：正向 0.431→0.948，反向 0.852→0.200；相对沉积通量从约 0.62 降至 0.16（正向）或从 0.24 升至 0.82（反向）。

图：[fig_solver_validation.png](../results/figures/fig_solver_validation.png) 右图；数据：[results/tables/scan_rate_convergence.csv](../results/tables/scan_rate_convergence.csv)。

---

## 4. 求解器与守恒验证

### 4.1 求解器/容差/最大步长（协议 `train_step_up`，参考解为 Radau rtol=1e-10、atol=(1e-12,1e-13,1e-13)、max_step=0.25 s）

| 变体 | nfev | $\max|\Delta p|$ (Pa) | $\max|\Delta\theta_t|$ | $\max|\Delta\Phi_{\mathrm{rel}}|$ |
|---|---|---|---|---|
| LSODA 1e-6 | 794 | 4.34e-7 | 1.38e-6 | 1.23e-6 |
| LSODA 1e-8（默认） | 1049 | 4.02e-8 | 8.68e-9 | 7.72e-9 |
| LSODA 1e-10 | 2022 | 2.18e-10 | 1.13e-10 | 1.01e-10 |
| Radau 1e-6 | 1002 | 6.67e-8 | 4.72e-8 | 4.20e-8 |
| Radau 1e-8 | 2865 | 5.48e-10 | 1.75e-9 | 1.56e-9 |
| BDF 1e-8 | 1125 | 9.14e-9 | 8.04e-9 | 7.15e-9 |
| LSODA max_step=2 s | 1049 | 4.02e-8 | 8.68e-9 | 7.72e-9 |
| LSODA max_step=0.5 s | 1047 | 4.02e-8 | 8.68e-9 | 7.72e-9 |
| Radau 1e-8 max_step=0.5 s | 2914 | 5.48e-10 | 1.75e-9 | 1.56e-9 |

默认 LSODA(1e-8) 与紧参考的差异在 $10^{-8}$ 量级（p 为绝对误差，其余为绝对量），远小于观测噪声（p 约 $10^{-4}$ Pa 量级、$\Phi_{\mathrm{rel}}$ 约 $10^{-2}$ 量级），不会污染反演；收紧容差误差继续下降，max_step 在已解析的区间内无显著影响。完整表：[results/tables/solver_sensitivity.csv](../results/tables/solver_sensitivity.csv)。

### 4.2 粒子守恒

- 扩展 6 状态 ODE 同时积分气相、靶/收集面顶层、埋藏、过生长与净输入；对合成与文献案例全部 10 个默认协议（5+5），最大相对闭合误差 **$2.01\times10^{-13}$**。
- 稳态根的气相分子平衡（入口 = 泵抽 + 靶化学吸附 + 收集面化学吸附）最大相对误差 **$1.93\times10^{-16}$**。
- 诊断扩展只用于守恒预算，不反馈影响三状态动力学；非预算运行（如反演）仍为三状态。

---

## 5. 参数影响分析（合成案例，15 点/参数）

| 参数（界面单位） | 扫描范围 | 迟滞宽度范围 (sccm) | 观察 |
|---|---|---|---|
| 抽速 $S_p$ (L/s) | 4.5 – 33.0 | 0.2564 – 0.8864 | 抽速升高单调**变窄**；上下折叠均略向高流量移动 |
| 靶面积 $A_t$ (cm$^2$) | 32 – 160 | 0.2325 – 0.9372 | 靶面积增大单调**变宽**，折叠流量整体上移 |
| 离子电流密度 $J_i$ (mA/cm$^2$) | 1.4 – 8.0 | 0.1927 – 1.101 | 电流密度增大单调**变宽**，折叠流量整体上移 |
| 靶粘附系数 $\alpha_t$ | 0.045 – 0.33 | 0.4554 – 0.5842 | 总趋势随 $\alpha_t$ 增大而变窄，折叠流量下移；低 $\alpha_t$ 端略非单调（0.045→0.086 宽度 0.561→0.584） |

在本参数范围内未出现迟滞完全消失（需更高抽速或更小靶面积）；定性趋势与 Berg 模型物理一致（提高抽速、减小靶面积有利于抑制迟滞）。图：[fig_parameter_effects.png](../results/figures/fig_parameter_effects.png)；数据：[results/tables/parameter_sweeps.csv](../results/tables/parameter_sweeps.csv)。

---

## 6. 反演、单/多观测量与不可辨识性

### 6.1 可辨识合成案例

- 数据：seed=20261229，通道 `p_Pa` + `rel_flux`；训练 3 协议（486 个观测残差），独立验证 2 协议（364 个残差）；噪声 2%/1.5%（+绝对下限）。
- 优化：`trf`，nfev=17、njev=13（3-point 中心差分 Jacobian），χ²=443.61，dof=483，约化 χ²=0.918；训练标准化残差 RMS 0.955，验证 0.987，真值参数验证 0.975（比值 1.013，表明拟合已到噪声水平、无过拟合）。
- 参数表见 README §5；轮廓似然 CI 均包含真值：α_t [0.148352, 0.150215]、α_s [0.079651, 0.080296]、Y_c [0.099431, 0.100005]（α_t、α_s、Y_c 的 95% CI 半宽约 1.96 SE，与 Wald 区间一致）。
- 验证分协议标准化残差 RMS：`val_step_into_window` p=1.0705 / $\Phi_{\mathrm{rel}}$=0.9138；`val_ramp_down` p=1.0791 / $\Phi_{\mathrm{rel}}$=0.8768。验证包含“窗口内阶跃保持”的路径依赖情形与“反向慢扫描”的跃迁，均未参与拟合。

图：[fig_validation_predictions.png](../results/figures/fig_validation_predictions.png)、[fig_identifiability.png](../results/figures/fig_identifiability.png)。

### 6.2 单观测量 vs 多观测量（同参数、同训练工况、同初值）

| 方案 | 通道 | 条件数 | $\max|r|$ | α_t SE | α_s SE | Y_c SE | 可辨识（无轮廓） | 验证残差/噪声 | 验证平均 NRMSE |
|---|---|---|---|---|---|---|---|---|---|
| `single_p` | p(t) | 17.12 | 0.895 | 6.61e-4 | 1.72e-4 | 2.59e-4 | 是 | 1.072 | 0.0249 |
| `single_flux` | $\Phi_{\mathrm{rel}}(t)$ | 40.83 | **0.981** | 2.07e-3 | 9.47e-4 | 3.25e-4 | **否（强相关）** | 1.113 | 0.0198 |
| `multi_p_flux` | p + $\Phi_{\mathrm{rel}}$ | **15.20** | 0.833 | **4.86e-4** | 1.69e-4 | **1.50e-4** | 是 | **0.987** | 0.0209 |
| `multi_all` | p + $\Phi_{\mathrm{rel}}$ + OES | 14.75 | 0.877 | 3.34e-4 | 1.04e-4 | 1.33e-4 | 是 | 1.021 | 0.0203 |

结论：仅用分压即可辨识，但加入相对沉积通量后 α_t 与 Y_c 的标准误分别降低 26% 与 42%，条件数与最大相关性下降，独立验证残差最接近噪声水平 1.0；仅用相对通量时 α_t–α_s 相关系数 0.981 触发强相关告警，三参数标准误显著变大，属于弱可辨识设计。加入 OES 进一步降低标准误，但本案例验证残差略高于 p+通量组合。

### 6.3 不可辨识反例（压力受控稳态靶面 OES）

| 解 | α_t | Y_c | χ² | $p^*$ (Pa) |
|---|---|---|---|---|
| 真值 | 0.15 | 0.10 | — | 0.006189 |
| 解 A（初值 0.30, 0.20） | 0.300 | 0.200 | 0.0 | 0.006189 |
| 解 B（初值 0.075, 0.05） | 0.075 | 0.050 | 0.0 | 0.006189 |

- 实际秩 1/2，条件数 $4.44\times10^{10}$，$|r|=1.000$，轮廓似然 $\Delta\chi^2$ 最大 0.164（阈值 3.84），95% 区间 $[0.05,0.50]$ 两端不闭合；反演器输出 `identifiable=False` 及原因“相对秩亏；病态；强相关；轮廓区间过宽或触界”。
- 该反例无噪声，用于清晰展示**结构性简并**；它对应“压力受控 + 只测稳态靶面覆盖度”的受限实验，不是完整流量控制动态实验。完整反应器动态数据中三参数可辨识（§6.1）。

图：[fig_unidentifiable.png](../results/figures/fig_unidentifiable.png)。

---

## 7. 软件测试与界面运行记录

### 7.1 pytest

```text
35 passed
```

分布：物理 16、求解 8、反演 9、界面 2。全套在当前机器约 2 分钟；最慢项为 `test_inference_workspace_end_to_end_and_exports`（约 42 s，包含生成数据、反演、单/多通道对照、三参数轮廓似然、不可辨识反例与导出检查）。

覆盖：

- `tests/test_physics.py`：sccm 换算、Hertz–Knudsen 系数、离子通量、派生通量定义、稳态闭式解与极限、RHS/Jacobian（对中心差分）、解析稳态平衡、动态有界性与粒子守恒（$<10^{-10}$）、模式阈值、参数校验与序列化。
- `tests/test_solver.py`：两案例迟滞折叠、S 曲线稳定性与 $dQ/dp$ 一致性、双稳三根及稳定性序列、窗口外单根、LSODA/BDF/Radau 容差与步长对比、长保持稳态一致性、双向扫描与扫描速率收敛、参数扫描定性趋势、求解器敏感性表。
- `tests/test_inference.py`：合成数据可复现与留出集、CSV 导出/导入（全通道与单通道）与协议重建、坏表校验、可辨识三参数恢复、轮廓似然区间、独立验证、单/多通道对照、不可辨识反例。
- `tests/test_app.py`：使用 `streamlit.testing.v1.AppTest` 实际点击按钮走通“稳态→动态→双向扫描→参数影响→结果导出”与“生成合成数据→反演→单/多通道对照→轮廓似然→不可辨识反例→结果导出”，检查无未捕获异常/错误横幅与关键导出内容。

### 7.2 Streamlit 界面

- 已实际运行无头 Streamlit 服务（端口 8517）：`GET /_stcore/health` 返回 `ok`，`GET /` 返回 HTTP 200（启动日志含本机网络地址，未纳入版本库）。
- AppTest 与无头启动命令：

```bash
.venv/Scripts/python.exe -m pytest tests/test_app.py -q
.venv/Scripts/python.exe -m streamlit run app.py --server.headless true --server.port 8501
curl -s http://localhost:8501/_stcore/health
```

界面限制：CSV 上传路径通过 `load_observations_csv` / `protocols_from_observations` 的单元测试覆盖，AppTest 不模拟浏览器文件选择器；建议首次使用时先用“生成合成观测数据”导出 CSV 再测试导入。

---

## 8. 图表清单与复算

| 图 | 内容 |
|---|---|
| [fig_hysteresis.png](../results/figures/fig_hysteresis.png) | 稳态 S 形分支（稳定/不稳定）、正反向动态扫描、折叠点与动态跃迁 |
| [fig_dynamics.png](../results/figures/fig_dynamics.png) | 流量阶跃上升/下降的 p、θ_t、θ_s、相对通量与流量输入 |
| [fig_parameter_effects.png](../results/figures/fig_parameter_effects.png) | S_p、A_t、J_i、α_t 对折叠流量与迟滞宽度的影响 |
| [fig_solver_validation.png](../results/figures/fig_solver_validation.png) | 求解器/容差/步长误差与扫描速率收敛 |
| [fig_validation_predictions.png](../results/figures/fig_validation_predictions.png) | 留出验证工况：观测、反演参数预测、真值参数预测 |
| [fig_identifiability.png](../results/figures/fig_identifiability.png) | 单/多通道标准误、相关矩阵、相对奇异值谱、三参数轮廓似然 |
| [fig_unidentifiable.png](../results/figures/fig_unidentifiable.png) | 不可辨识反例：两组解重合、平坦轮廓似然、代价谷 $Y_c/\alpha_t=\text{const}$ |

全部可由 `python scripts/run_validation.py` 重建；表格在 `results/tables/`，机器可读摘要在 `results/validation_summary.json`。
