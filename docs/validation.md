# 验证记录与阶段验收矩阵

更新：2026-12-30。当前阶段：**Phase 0–7 已交付（Phase 1–5 合成基准范围；Phase 6 数值/软件与合成基准范围；Phase 7 模块级真实物理数据与独立基准，本地受限数据 + CC BY 文献靶闭合；器件级物理验证 BLOCKED）：Phase 1 纯 Ar、Phase 2 Ar–Al/Cu DCMS + 模式 B、Phase 3 双区 HiPIMS IRM + 周期波形、Phase 4 Berg 反应溅射迁移与双向耦合、Phase 5 模式 C 合成多观测同化/UQ/受限域代理/工艺窗口、Phase 6 数据可信度/物理审查/标准配置与 CSV 波形/统一科研工作台/ArSpec 文件适配/工程收口；G2/G3/G4 与 Phase 5 验收均为 `PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`；Phase 6 为 `PASS_FOR_NUMERICAL_AND_SOFTWARE_SCOPE_PHYSICAL_VALIDATION_BLOCKED`；无下一阶段自动启动**。

> 本文档记录 Phase 0–1 的实际检查；**Phase 2 验证、有限域与 G2 证据见 [docs/validation_phase2.md](validation_phase2.md) / [results/phase2_report.md](../results/phase2_report.md)；Phase 3 验证、有限域与 G3 证据见 [docs/validation_phase3.md](validation_phase3.md) / [results/phase3_report.md](../results/phase3_report.md)；Phase 4 验证、有限域与 G4 证据见 [docs/validation_phase4.md](validation_phase4.md) / [results/phase4_report.md](../results/phase4_report.md)；Phase 5 验证、有限域与验收见 [docs/validation_phase5.md](validation_phase5.md) / [results/phase5_report.md](../results/phase5_report.md)；Phase 6 验证、数值/物理验证分离与阻塞见 [docs/validation_phase6.md](validation_phase6.md) / [results/phase6_report.md](../results/phase6_report.md)**（Phase 1–4 脚本各 8/8 PASS，Phase 5 脚本 9/9 PASS；Phase 6 脚本 9/9 PASS 但物理验证 BLOCKED；合成/数值/软件基准范围）。Phase 0–1 证据证明仓库规范、PlasmaState v0.1 契约、序列化与 CLI 可用；W1–W5 均有实测记录。它们均**不证明真实磁控溅射实验或真实 Ar/Al/Cu 原子/材料数据正确性**；内置速率/靶参数均为合成基准。

## 1. Phase 0 + Phase 1 / W1–W5 实际验证结果（2026-12-30）

环境：Windows，Python 3.13，包以 editable 模式安装于仓库独立 `.venv`。

```text
python -m pytest -q
224 passed   # Phase 1–5 既有 192 + Phase 6 新增 32（数据可信度/需求能力/波形/工作流/互操作/统一工作台/治理；2026-12-30）
```

测试分布：

| 文件 | 数量 | 覆盖内容 |
|---|---:|---|
| `tests/state/test_species.py` | 14 | 规范物种、别名、未知物种拒绝、`Ar*` 有效集总标记、电子单独存放、Phase 1 物种范围检查 |
| `tests/state/test_eedf.py` | 6 | Maxwell EEDF 归一化与平均能量、非法温度、未归一化/非递增/负值/长度不等/非有限数组拒绝 |
| `tests/state/test_plasma_state.py` | 20 | 标量/一维/二维形状规则、规范物种与氩总密度、非法数值/形状/重复 Zone/mode/schema 拒绝、可选电场字段、EEDF 与 uncertainty |
| `tests/state/test_io.py` | 4 | 瞬态多分区往返（含 EEDF、uncertainty、电学字段）、`allow_pickle=False`、目录/文件路径、错误 kind/schema/缺失 NPZ/非法后缀拒绝 |
| `tests/data/test_rates.py` | 19 | 内置合成数据哈希/许可/元数据、Maxwell 积分解析阶跃校验、任意 EEDF 与 log-log/线性插值、表覆盖不足警告、非法过程定义、哈希篡改/许可闸门/结构校验 |
| `tests/data/test_ingest.py` | 8 | 可再分发与受限数据本地摄取、`data_local` 位置闸门、CLI、坏 CSV/坏 spec/路径穿越与重复过程拒绝 |
| `tests/data/test_metal_data.py` | 5 | Phase 2 合成 Al/Cu 电离数据集哈希/合成标记/阈值/速率单调性；合成靶参数加载、产额/SEE 闭合、边界/非法输入拒绝 |
| `tests/discharge/test_global_ar.py` | 15 | 参数/过程校验、状态量、逐点粒子/氩核/能量守恒（约化与 Ar* 两种模式）、Bohm 壁面闭合、零功率/封闭气体/储气极限、速率适用域标记、Jacobian 对中心差分（两模式）、约化与 Ar* 稳态根解析平衡 |
| `tests/discharge/test_solver.py` | 10 | 约化/Ar* 稳态求解与稳定性、初值回退与非法输入、功率/气压扫描与失败行、稳态保持与功率阶跃瞬态、累计粒子/能量闭合、Ar* 零初值物理坐标回退、无守恒追踪一致性、边界输入、求解器容差/步长敏感性、稳态–瞬态一致性工具 |
| `tests/discharge/test_power.py` | 7 | DC 功率 `η|V|I` 幅值/效率与非法输入拒绝 |
| `tests/discharge/test_global_ar_metal.py` | 7 | 模式 B DC 映射恒等式/非法输入；参数校验；五态模型准中性、电子/Ar/金属/能量逐点闭合；Al/Cu 稳态稳定性；错误数据集/过程/类型拒绝 |
| `tests/discharge/test_metal_solver.py` | 4 | 金属稳态求解参数校验与热启动；模式 B 电压扫描续算与恒等式；Al 瞬态 BDF 累计闭合与弛豫；瞬态输入/无守恒模式检查 |
| `tests/discharge/test_irm.py` | 8 | Phase 3 周期波形构造/延迟/校验；IRM 参数校验；电学/SEE/加热功率拆分恒等式及 Phase 2 退化；模型构建/状态校验；自溅射与体积加权输运/能量/稀薄化守恒；逐点/全局闭合；速率缓存表精度与冷极限 |
| `tests/discharge/test_irm_solver.py` | 3 | 双区 IRM 周期稳态收敛与周期/闭合指标；201 点时间分辨双区导出/往返（`eedf=None`、两区功率和、provenance）；求解器非法输入与非收敛异常 |
| `tests/surface/test_berg_core.py` | 6 | 单位换算/案例/通量系数；参数校验与序列化；派生通量/反馈描述符/N₂ 会计；稳态覆盖率缩放与稀薄化；解析 Jacobian 对 FD、六态预算闭合；模式分类与噪声 |
| `tests/surface/test_berg_solver_inference.py` | 6 | Legacy O₂ 折叠/根与金标准回归；N₂ 迟滞/三根/泵速趋势；动态守恒与稳态一致性；双向扫描跃迁；紧凑反演恢复/留出验证；OES-only 不可辨识回归 |
| `tests/surface/test_coupling.py` | 5 | 双向耦合收敛/反馈/provenance；耦合守恒与恒等式；Phase 2/Phase 3 边界提取与表面响应；显式覆盖与错误输入；耦合求解器参数校验 |
| `tests/inference/test_inference.py` | 7 | 有界 NLS 满秩协方差/相关；秩亏显式报告（秩 1、条件数 inf、标准误 NaN）；轮廓似然平坦 vs 弯曲与区间；单参数与非法输入；局部敏感性与一阶 UQ；电学单源反例与 Te 恢复秩 2；模式 B 单位弹性 |
| `tests/test_export.py` | 5 | 模式 A 稳态导出字段/形状/EEDF/来源/适用域/不确定度/JSON+NPZ 往返、瞬态导出（`eedf=None`、闭合来源）、Ar* 有效池、模式 B DC 电学导出一致性与错误、类型/坏不确定度拒绝 |
| `tests/test_metal_export.py` | 5 | Al/Cu 模式 B 稳态导出往返（物种/准中性/靶面积/EEDF/provenance）、模式 B 功率与靶电流恒等式拒绝、模式 A 导出、类型错误、瞬态导出无 EEDF 与闭合 provenance |
| `tests/test_cli.py` | 13 | Phase 1–4 全部 CLI 用例 + Phase 4 `berg-branch`/`berg-coupled`、耦合状态导出与错误返回码（Phase 5 无新增 CLI） |
| `tests/test_app.py` | 1 | AppTest 全流程：模式 A 稳态→瞬态功率阶跃→扫描→导出、启用 Ar* 池稳态、切换模式 B 稳态/瞬态保持与导出；无异常/错误横幅、下载按钮存在 |
| `tests/surface/test_coupling.py` | 5 | 双向耦合收敛/反馈/provenance；耦合守恒与恒等式；Phase 2/Phase 3 边界提取与表面响应；显式覆盖与错误输入；耦合求解器参数校验 |
| `tests/inference/test_surrogate.py` | 3 | Chebyshev 代理精度/域边界/回退/元数据；log 输出与训练错误；误差报告与前向加速基准 |
| `tests/inference/test_mode_c_assimilation.py` | 5 | 观测模型/作用方向/错误；合成重复与留出工况；渐进融合秩 1/2/3；代理辅助同化/剖面/UQ/留出验证/Mode C 导出；协方差辅助与工艺优化 |
| `tests/test_repository.py` | 7 | 无 ArSpecTwin/legacy 依赖；治理文档与 Phase 2/3/4/5 产物存在；Phase 1 物种范围；Phase 2/3/4/5 验证摘要闸门与 8/8/8/9 项 PASS 记录 |

CLI 实测（与 CI 相同的检查）：

```text
python -m pvdplasmatwin.cli info
→ package=pvdplasmatwin, version=0.1.0, plasma_state_schema=0.1.0,
  phase1_required_species=["Ar","Ar+"], phase1_optional_species=["Ar*"],
  arspec_dependency="none (Phase 1 develops independently)"

python -m pvdplasmatwin.cli demo-state --output out/plasma_state.json
→ 写出 plasma_state.json + plasma_state.npz（demo_only 合成占位）

python -m pvdplasmatwin.cli validate-state out/plasma_state.json
→ 加载并重新校验通过，state_id=demo-synthetic-ar-steady，species=[Ar, Ar+, Ar*]，
  has_eedf=true，applicability.status=demo_only
```

契约/治理文档核对：

- `docs/plasma_state_contract.md` 与实际 `SCHEMA_VERSION=0.1.0`、字段、形状与 NPZ 键一致。
- `AGENTS.md` 明确 Phase 1 不依赖 ArSpecTwin；`pyproject.toml` 中无 ArSpecTwin 依赖。
- `legacy/pvdstatelab/` 不参与根 `pyproject.toml` 打包与 `tests/` 收集；根测试不 import `pvdstatelab`。
- 无受限原子数据进入仓库；`data_local/` 已 gitignore；内置速率数据集为 `origin: synthetic`、`redistributable: true`。
- `.github/workflows/ci.yml` 在 `main` push 与 PR 上执行安装、pytest 与 CLI smoke check（demo-state/validate-state/rates/global-steady/validate-state）。Phase 0 提交 `0bd8df3` CI 成功；W1 首个提交 `e365167` 因 Windows CRLF 写出的速率 JSON 哈希与 Git LF 规范化 blob 不一致而在 CI 失败，已由 `5f11c90`（显式 LF 写入 + 阈值分段积分）修复，CI run `52671136541` 成功；W2 提交 `afe684b` CI run `52672798058` 成功；W3 提交 `cc97fad` CI run `52673951051` 成功；W4 提交 `7660c52` CI run `52675102388` 成功。W5 CI 增加 `scripts/run_validation.py` 步骤并由同一工作流验证（最新运行状态见 GitHub Actions）。

### 1.1 W1 专项实测（2026-12-30）

```text
python -m pytest tests/data -q
27 passed        # test_rates.py 19 + test_ingest.py 8

python -m pvdplasmatwin.cli rates --te 2 3 4 --n-points 600
```

实际速率系数（内置**合成**基准，m³/s；不是真实 Ar 数据）：

| Te (eV) | 弹性动量转移 | 集总激发 | 电离 |
|---:|---:|---:|---:|
| 2 | 6.9980e-14 | 3.4731e-17 | 1.0589e-17 |
| 3 | 7.6814e-14 | 2.9325e-16 | 1.8025e-16 |
| 4 | 8.0700e-14 | 8.8918e-16 | 7.7610e-16 |

- **解析校验**：常数阶跃截面（阈值 15.76 eV，$\sigma_0=3\times10^{-20}$ m²）的数值 Maxwell 积分与闭式解在 Te=1,2,3,5 eV 一致；判据相对误差 `< 2e-3`（`n_points=2000`），实测最大约 `3.7e-5`（Te=1 eV）。
- **哈希与许可**：修改内置 data 文件后加载立即触发 `RateDataHashError`；`redistributable=false` manifest 默认触发 `RateDataLicenseError`，仅 `allow_restricted_local=True` 可本地加载；受限摄取输出到非 `data_local` 目录被拒绝。
- **打包**：`pip wheel . --no-deps` 生成的 wheel 已检查包含 `pvdplasmatwin/data/manifests/*.manifest.json` 与 `pvdplasmatwin/data/rates/*.data.json`。
- **未验证**：真实 Ar 截面/速率数值正确性、真实数据源许可适用性、全局模型物理行为（W2/W3 待做）。

**Phase 0 / W1 / W2 未包含**：生产稳态/瞬态求解器、功率/气压扫描、`PlasmaState` 导出、CLI/UI、求解器容差/步长敏感性与有限域登记（W3–W5）；W2 仅提供模型平衡核心与测试内根求解校验，不得据此宣称已完成可用的稳态/瞬态计算工具。

### 1.2 W2 专项实测（2026-12-30）

```text
python -m pytest tests/discharge -q
22 passed        # test_global_ar.py 15 + test_power.py 7
```

**约化模式稳态根**（内置**合成**速率数据；$P_{\mathrm{abs}}=200$ W，$V=0.01$ m³，$A_{\mathrm{eff}}=0.05$ m²，$p=0.5$ Pa，$T_g=300$ K，$\nu_g=10$ s⁻¹；测试内对数状态有界最小二乘辅助求根）：

| 量 | 数值 |
|---|---:|
| $n_e$ | 2.269330e17 m$^{-3}$ |
| $n_g$ | 1.207162e20 m$^{-3}$ |
| $T_e$ / 平均电子能量 | 2.749129 / 4.123694 eV |
| 吸收功率密度 / 总损失 | 20000 / 20000 W m$^{-3}$ |
| 非弹性 / 弹性 / 壁面损失 | 17386.86 / 37.51 / 2575.63 W m$^{-3}$ |

- 粒子平衡解析条件 $k_{\mathrm{iz}}n_g=\nu_{\mathrm{wall}}$、基态平衡、能量平衡与总氩核平衡相对残差均 `< 1e-9`；$T_e$ 位于合成数据适用域 1–5 eV。
- **Ar* 池稳态根**（测试用常数截面数据；$E_{\mathrm{sw}}=4.21$ eV，$\nu_q=10^6$ s⁻¹）：$n_e=2.326075\times10^{17}$ m$^{-3}$、$n_*=6.438052\times10^{15}$ m$^{-3}$、$T_e=1.985568$ eV；四条平衡方程相对残差 `< 1e-9`；步进电离功率 7.13 W m$^{-3}$。
- **Jacobian 对完整 RHS 中心差分**（样例状态 $n_e=1.5\times10^{16}$、$n_g=1.1\times10^{20}$、$T_e=3$ eV）：约化模式最大行归一化相对误差 `1.42e-4`，含 Ar* 模式 `4.89e-5`（判据 `< 5e-4`）。
- **逐点守恒诊断**：约化与 Ar* 模式的电子粒子、总氩核、电子能量闭合残差相对误差 `< 1e-12`；零功率时 $\dot w_e=-P_{\mathrm{loss}}<0$；封闭气体时 $d(n_e+n_g+n_*)/dt=0$；Bohm 速度/壁面损失频率/壁面能量与显式 $A_{\mathrm{eff}}/V$、$h_l$ 公式一致。
- **未验证**：真实 Ar 速率数据下的定量预测、真实装置标定、非 Maxwell EEDF、空间/气体加热/波形/金属化学；W2 阶段稳态根由测试辅助求解器得到；生产求解器与扫描见 §1.3。

### 1.3 W3 专项实测（2026-12-30）

```text
python -m pytest tests/discharge/test_solver.py -q
10 passed
```

**稳态求解与稳定性**（生产 `solve_steady`，内置合成速率 / 测试常数截面）：

| 模式 | $n_e$ (m$^{-3}$) | $T_e$ (eV) | 相对残差 | nfev | 稳定 |
|---|---:|---:|---:|---:|---|
| 约化，200 W | 2.269330e17 | 2.749129 | 1.27e-14 | 38 | 是 |
| Ar* 池，200 W | 2.326075e17（$n_*=6.438052e15$） | 1.985568 | 5.15e-15 | 37 | 是 |

**稳态扫描**：

- 功率 20/50/100/200/400 W：全部成功稳定，相对残差 < 2e-14；$n_e$ 2.269e16 → 4.539e17 m$^{-3}$；$T_e$ 恒为 2.749129 eV（约化模式结构性结果，已在 `docs/solver.md` 说明该结论不适用于含 Ar* 或中性耗尽）。
- 气压 0.2/0.5/1.0/2.0 Pa：全部成功稳定，相对残差 < 2e-14；$T_e$ 3.2708 → 2.2146 eV，$n_e$ 2.2736e17 → 2.1018e17 m$^{-3}$。
- 扫描含 $P_{\mathrm{abs}}=0$ 时该点记录 `success=False`，后续正值点继续成功。

**瞬态、闭合与一致性**：

- 稳态保持：约化/Ar* 模式终态相对漂移 `< 1e-8`；累计诊断粒子/能量闭合相对误差分别 `< 1e-9`（约化 5 s 保持实测 `5.5e-20` / `1.8e-16`）。
- 功率阶跃（100 W 稳态 → 400 W 模型）：闭合 `< 1e-9`；0.5 s 内达到新稳态（终态相对误差 `< 1e-5`）。
- Ar* 零初值回退（物理坐标积分）：$n_*$ 增长为正，闭合 `< 1e-8`。
- 守恒追踪关闭 vs 开启：$n_e$、$T_e$ 相对差 `< 1e-6`。
- 稳态–瞬态一致性工具：5 s 保持最大状态相对误差、Te 偏差、闭合误差均 `< 1e-8`。
- 求解器容差/步长敏感性（100→400 W 阶跃，$t\in[0,0.5]$ s，参考 LSODA `rtol=1e-10`）：Radau 默认 1e-7、Radau 1e-8/max_step=0.5、LSODA 1e-8、LSODA 1e-6 的 $n_e,T_e$ 最大相对误差均 `< 1e-4`，默认与紧 Radau 的 $T_e$ 误差 `< 1e-5`，全部变体闭合误差 `< 1e-8`。
- **未验证**：真实 Ar 速率数据、真实装置定量预测、非 Maxwell EEDF、空间/波形/金属/分子化学；完整验证脚本与有限域登记见 §1.5。

### 1.4 W4 专项实测（2026-12-30）

```text
python -m pytest tests/test_export.py tests/test_cli.py tests/test_app.py -q
15 passed        # test_export 5 + test_cli 9 + test_app 1
```

- **导出契约**：约化稳态模式 A → PlasmaState v0.1（`species={"Ar","Ar+"}`，`Ar+=n_e`，`eedf` 为 Te 处 Maxwell 分布，`zones=[chamber]`，`applicability.status="synthetic_benchmark"`、`within_rates_validity=true`，`provenance` 含完整参数/速率哈希/求解残差与假设）；`save_plasma_state`→`load_plasma_state` 往返通过。
- **瞬态导出**：功率阶跃 100→400 W（0–0.5 s）导出的 `n_times`/数组形状正确，`eedf=None`，`provenance.solution` 记录 `max_particle_closure_relative ~7.0e-12`、`max_energy_closure_relative ~2.7e-12`；无守恒追踪的瞬态也可导出。
- **Ar* 池**：仅启用时出现 `Ar*`，稳态导出 EEDF 存在，provenance 标明有效集总池非光谱能级。
- **模式 B**：$P_{\mathrm{abs}}=\eta|V|I=240$ W 导出 `voltage_V=-300`、`current_A=1.0`、`absorbed_power_W=240`；与模型功率不一致（200 W vs 240 W）明确报错；缺 V/I、非法模式/负电流均报错。
- **CLI**：`global-steady`（A 与 B）输出状态与 manifest，`validate-state` 可读回；`global-transient --step-to-power-W` 输出闭合误差与 11 点瞬态状态；`global-scan` 气压扫描 4 点 Te 递减并写 CSV，$P=0$ 失败行被记录，模式 B 扫描功率被拒绝；非法参数返回码 2 且 stderr 输出 `error:`。
- **AppTest**：初始加载无异常/错误；点击稳态 → 瞬态功率阶跃 → 扫描，`export_artifact` 依次更新为稳态（n_times=1, EEDF 存在）与瞬态（n_times=21, EEDF 为空）；启用 Ar* 池后稳态为 4 状态且导出物种含 `Ar*`；切换模式 B 后稳态/瞬态保持与导出正常（`power_input=mode_B_dc_eta_abs_V_I`）；Plotly 图与下载按钮存在。
- **未验证**：本地 manifest 路径界面交互（单元测试/CLI 已覆盖加载逻辑，AppTest 不模拟文件选择器）；真实 Ar 速率数据、真实装置定量预测、非 Maxwell EEDF、空间/波形/金属/分子化学；W5 的完整验证脚本、有限域登记与 Phase 1 闸门。

### 1.5 W5 完整验证脚本、有限域与闸门（2026-12-30）

```text
python scripts/run_validation.py      # 约 10 s
exit=0; ALL CHECKS PASSED: True      # 9/9 脚本检查通过
```

产物：`results/validation_summary.json`、`results/phase1_report.md`、`results/figures/{fig_rate_validation,fig_steady_scans,fig_transient_step,fig_solver_sensitivity}.png`、`results/tables/*`（13 个表/JSON）与 `results/states/`（稳态约化、稳态 Ar* 池、模式 B、瞬态功率阶跃四个 PlasmaState 导出）。

| 脚本检查 | 实测值 | 判据 | 结果 |
|---|---|---|---|
| `rate_integration_analytic_check` | 最大相对误差 `3.636e-5` | `< 2e-3` | PASS |
| `steady_power_scan` | 5 点全部成功稳定；最大残差 `1.69e-14`；Te ∈ [2.749129, 2.749129] eV | 残差 `<1e-8`，域内 | PASS |
| `steady_pressure_scan` | 5 点全部成功稳定；最大残差 `2.00e-14`；Te ∈ [2.2146, 3.2708] eV | 残差 `<1e-8`，域内 | PASS |
| `steady_transient_hold_consistency` | 状态相对误差 `1.11e-16`，Te 偏差 `1.78e-15` eV，闭合 `0` / `1.46e-16` | 均 `<1e-8` | PASS |
| `power_step_transient_closure` | 粒子/能量最大闭合 `9.05e-12` / `3.40e-12`；2 s 时相对 400 W 稳态偏差 `8.84e-11` | 闭合 `<1e-8`，偏差 `<1e-5` | PASS |
| `jacobian_vs_finite_difference` | 约化 `1.42e-4`，Ar* 池 `4.89e-5` | `< 5e-4` | PASS |
| `solver_tolerance_step_sensitivity` | 4 变体最大 n_e/Te 相对误差 `2.55e-8` / `1.75e-7`；闭合 `< 4.3e-10` | n_e/Te `<1e-4`，闭合 `<1e-8` | PASS |
| `plasma_state_export_roundtrip` | 四种状态校验回读；稳态 n_e/Te 相对误差 0；瞬态 n_times=101、`eedf=None`；模式 B 功率 240 W | 字段/来源/适用域完整、往返一致 | PASS |
| `finite_domain_registry` | 6 个已验证域 + 5 项排除 | ≥5 域、有证据/边界、有排除项 | PASS |

**有限域登记**（`results/tables/finite_domain_registry.csv`）：稳态功率扫描 20–400 W、稳态气压扫描 0.2–2.0 Pa、Ar* 池单点 200 W（常数阶跃合成数据）、功率阶跃 100→400 W 瞬态（0–2 s）、模式 B DC 240 W、求解器容差包络。全部范围均标注 `synthetic`，并给出证据与边界。

**明确排除**：真实 Ar 碰撞数据（公开验证未使用）；真实装置/实验验证；扫描范围外或 Te 超出 [1,5] eV；非 Maxwell EEDF、空间/2D/3D、气体加热、脉冲/AC 波形、二次电子/欧姆功率分解、金属/分子/反应溅射化学与 Ar III；标定参数不确定度传播、数据同化与硬件闭环控制。

**无头界面健康检查**：`streamlit run app.py --server.headless true --server.port 8517` 后 `GET /_stcore/health` 返回 `ok`，`GET /` 返回 HTTP 200；AppTest 全流程测试通过。

**Phase 1 闸门 G1 结论**：**在合成/解析基准范围内通过**。开放项（不声称完成）：① 有许可的真实 Ar 碰撞/速率数据摄取与核对；② 真实装置定量验证。两项均未在公开仓库中执行；已在 Phase 2 中继续显式限定有限域，并在后续阶段启动前作为独立任务推进。

---

## 2. Phase 1（纯 Ar 0D 全局模型）验收矩阵与 G1 结果

以下为 Phase 1 的进入闸门 G1 判据与实际结果；W1–W5 已完成合成/解析基准范围内的全部条目，开放项见 §1.5。任何未通过项均显式列出；真实数据/装置验证未通过前不得宣称完成对应验证。

| # | 类别 | 判据（暂定） | 证据要求 | G1 状态（合成/解析范围） |
|---|---|---|---|---|
| 1 | 契约 | `PlasmaState` 契约测试、JSON+NPZ 往返、坏输入拒绝全部通过；Phase 1 仅使用 `Ar/Ar+/Ar*` | pytest | PASS |
| 2 | 速率数据 | 每条速率/截面有 manifest、版本、来源/许可/哈希与适用域；公开 CI 不依赖受限数据 | manifest + 审查记录 | PASS（合成基准；真实数据开放） |
| 3 | 粒子守恒 | 增广诊断状态下电子/离子/中性粒子闭合相对误差 `< 1e-8` | 验证脚本数值 | PASS |
| 4 | 电子能量守恒 | `P_abs = dU_e/dt + P_inelastic + P_elastic + P_wall` 闭合相对误差 `< 1e-8` | 验证脚本数值 | PASS（瞬态累计闭合 3.40e-12） |
| 5 | 解法一致性 | 稳态与长时瞬态偏差 `< 1e-5`；默认 LSODA 对紧 Radau 参考偏差 `< 1e-4` | 对照表 | PASS（2 s 偏差 8.84e-11；求解器敏感性表） |
| 6 | 求解器稳健性 | 容差（1e-6/1e-8/1e-10）与 max_step 敏感性表；无非物理负值/NaN | 表格 | PASS |
| 7 | 物理基准 | 至少 3 个来源可追溯 Ar 工况（或明确 `synthetic` 基准）：报告 ne、Te、电离率、壁面损失占比与有限域 | 基准表 + 来源 | PASS（合成基准，有限域表；真实工况开放） |
| 8 | 模式 A/B | 模式 A 吸收功率输入闭合；模式 B 最小 DC 平均 V/I 入口有能量一致性与参数不确定度说明 | 验证记录 | PASS（DC 240 W；η_abs 有效参数说明） |
| 9 | 可运行性 | CLI 可运行真实案例并写出合法 `PlasmaState`；最小 Streamlit 工作区 AppTest 通过 | 命令与输出 | PASS |
| 10 | 边界声明 | 文档明确 Maxwell/集总化学/0D/储气层假设与适用域；不宣称真实设备定量验证 | 文档审查 | PASS |

**真实数据/装置验证（开放项）**：未执行；不得在论文/报告中表述为真实磁控溅射实验验证或真实 OES 标定/测量不确定度。Phase 2–5 均已在用户确认后完成（见 [validation_phase2.md](validation_phase2.md)、[validation_phase3.md](validation_phase3.md)、[validation_phase4.md](validation_phase4.md)、[validation_phase5.md](validation_phase5.md)）；Phase 0–5 主线规划收口，真实数据接入/装置验证/后续扩展需另行确认。

## 3. 后续阶段闸门

- **G2（Phase 2 → Phase 3）**：Ar–Al/Cu 粒子/能量闭合、DCMS 电学能量闭合、模式 B 参数 UQ、电学单源不可辨识反例、有限域表与金属光谱范围声明。**状态：`PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`**（`scripts/run_phase2_validation.py` 8/8；详见 [validation_phase2.md](validation_phase2.md)）；Phase 3/4/5 已在用户确认后完成，Phase 0–5 主线规划在合成基准范围内收口（Phase 5 详见 [validation_phase5.md](validation_phase5.md)）。
- **G3（Phase 3 → Phase 4）**：IRM 周期稳态收敛、脉冲能量闭合、已发表 HiPIMS 工况趋势/量级核对、时间分辨 `PlasmaState` 契约（ADR-0005 复用 v0.1、`eedf=None`）。**状态：`PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`**（`scripts/run_phase3_validation.py` 8/8；详见 [validation_phase3.md](validation_phase3.md)）；Phase 4/5 已在用户确认后完成。
- **G4（Phase 4 → Phase 5）**：Berg 模块迁入 `surface/`、双向耦合收敛与守恒、legacy 回归测试通过与来源标注、Ar–N₂ 降阶化学边界。**状态：`PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`**（`scripts/run_phase4_validation.py` 8/8；详见 [validation_phase4.md](validation_phase4.md)）；Phase 5 已在用户确认后完成。
- **Phase 5 验收（主线收口）**：模式 C 合成多观测同化、真值恢复、留出 DC 工况验证、UQ/可辨识性与不可辨识报告、代理误差/加速证据 + 物理精修、Mode C PlasmaState 导出、仿真层工艺优化。**状态：`PASS_FOR_SYNTHETIC_BENCHMARK_SCOPE`**（`scripts/run_phase5_validation.py` 9/9；详见 [validation_phase5.md](validation_phase5.md)）。
- **Phase 7 验收（模块级真实物理数据与独立基准；器件级验证 BLOCKED）**：本地受限真实数据接入（NIFS/IEEJ、LXCat Puech、NIFS ALADDIN Ar I/II 与 Al/Cu I）、CC BY 文献靶闭合、独立速率/纯 Ar/DCMS/HiPIMS/表面基准、HiPIMS 低 Te 有效域与 Bohm 诊断分布、ArSpec 真实状态闭环。**状态：`PASS_FOR_NUMERICAL_AND_INDEPENDENT_MODULE_BENCHMARK_SCOPE_DEVICE_VALIDATION_BLOCKED`**（`scripts/run_phase7_validation.py` 11/11，本地数据模式；详见 [validation_phase7.md](validation_phase7.md)、[results/phase7_report.md](../results/phase7_report.md)）；器件级物理验证仍 BLOCKED，无下一阶段自动启动。
- **Phase 6 验收（数值/软件范围；物理验证 BLOCKED）**：数据需求/保守混合可信度、物理闭合审查/能力声明、标准化配置与 CSV 波形、统一工作台、ArSpec 文件适配、工程收口。**状态：`PASS_FOR_NUMERICAL_AND_SOFTWARE_SCOPE_PHYSICAL_VALIDATION_BLOCKED`**（`scripts/run_phase6_validation.py` 9/9；详见 [validation_phase6.md](validation_phase6.md) 与 [results/phase6_report.md](../results/phase6_report.md)）；无真实物理验证声明，无下一阶段自动启动。
- **Phase 9 验收（模块/诊断范围；器件级验证 BLOCKED）**：低电压功率闭合修复、Al/Cu ε_c 基准、Cu-HiPIMS 失败/延拓诊断、BEB Ar* 理论数据、本地 Marcak Al SEE、统一数据状态。**状态：`PASS_FOR_PHASE9_MODULE_CREDIBILITY_AND_DIAGNOSTIC_SCOPE_DEVICE_VALIDATION_BLOCKED`**（`scripts/run_phase9_validation.py --require-local-data`；详见 [validation_phase9.md](validation_phase9.md)）。
- **Phase 10 验收（经 Phase 11.1 严格复核；文献不匹配）**：电流闭合/Cu 约化网络/两通道功率沉积/求解稳定性/数据管理 5 项 PASS；v0.4 严格同时间协议下 `P10-LIT-AL-01`、`P10-LIT-CU-01` 改判 FAIL/NOT_MATCHED。**状态：`FAIL`**（`scripts/run_phase10_validation.py --require-local-data`，5/7 PASS；详见 [validation_phase10.md](validation_phase10.md)）。
- **Phase 11 验收（可信度整改/余辉/离线碰撞网络审计/严格文献协议/接口闭合）**：核心检查 9 项 PASS，文献 Al/Cu 为 NOT_MATCHED；Gate `PARTIAL_PASS_LITERATURE_NOT_MATCHED`（脚本退出码 1 表示未全部 PASS）；接口模式 `INTERFACE_ONLY_PASS`。**状态：核心 PASS + 文献 NOT_MATCHED + 器件级验证 BLOCKED**（`scripts/run_phase11_validation.py --require-local-data`；详见 [validation_phase11.md](validation_phase11.md)）。
- **Phase 5**：反演/同化需合成真值恢复、留出工况验证、不确定度与不可辨识性报告；代理模型需给出误差-加速比证据。

所有声明必须以实际命令与数值为依据；未通过判据的工况只能以显式不确定性和有限域标注运行，不得登记为可用。
- **Phase 12 验收（可用磁控溅射物理模型收敛）**：WP0 单位/守恒/比值口径、WP1 碰撞网络/理论弹性/Fig.1 残差/低温审计、WP2 通量加权与闭合恒等式、WP3 单区/两区/分辨对照与周期检查、WP4 三案例 PlasmaState/OES/ArSpec 边界探测、WP5 双容差/闭合检查；文献 Al/Cu 与 v0.5 派生比值均 NOT_MATCHED，严格全周期可信目标 NOT_MET（真实 Case I 供流不足+余辉严格速率域失效；0.15× resolved 仅主相位可信）；Gate `PARTIAL_PASS_LITERATURE_NOT_MATCHED`（显式低温截面扩展模型范围完成 0.15× resolved 全周期可信算例；严格 published-fit 全周期仍未建立）。**状态：核心检查通过 + 文献 NOT_MATCHED + 显式模型范围全周期可信 ESTABLISHED（published-fit scope false）+ ArSpecTwin 消费端 BLOCKED + 器件级 BLOCKED**（`scripts/run_phase12_validation.py --require-local-data`；详见 [validation_phase12.md](validation_phase12.md)）。
- **Phase 13 验收（多物理闭合与 OES 链路）**：WP0 六项审查整改、真正单区 IRM、电压控制串阻预测电流电路算例、Ar 稀化消融、162 组参数扫描、三案例 PlasmaState/ArSpec 请求与消费端探测通过；真实 Case I resolved 全周期第 3 周期失败、ArSpecTwin 消费端无固定价态约束、Ar* 在线动力学/Cu 高激发态/Al 分辨能级/高能电子群仍阻塞；Gate `PARTIAL_PASS_ARSPEC_CONSUMER_AND_RESOLVED_CASE1_BLOCKED_WP3_GAPS`。**状态：核心检查通过 + 两个 BLOCKED + 器件级 BLOCKED**（`scripts/run_phase13_validation.py --require-local-data`；详见 [validation_phase13.md](validation_phase13.md)）。

- **Phase 14 验收（放电物理闭合/有效工况域/跨仓库光谱）**：Gate `PARTIAL_PASS_REAL_CASE_WP3_WP4_AND_WP5_CONSUMER_BLOCKED`（7 PASS / 0 FAIL / 4 BLOCKED）；WP0 审查整改、WP1 诊断、WP2 中性气体守恒闭合、WP3 Ar* 在线 Penning/双群电子、WP5 实际 PVD→Ar I/Ar II 理论光谱（82655 线）通过；真实 1.0× Case I 全周期、WP4 24 组全周期收敛图、WP3 evaluated 数据缺口与多物种消费端 BLOCKED；详见 [validation_phase14.md](validation_phase14.md)。
- **Phase 15 验收（综合放电物理/固定电荷态光谱闭环/自适应有效工况域）**：Gate `PARTIAL_PASS_MODEL_SCOPE_WITH_EXPLICIT_BLOCKED_DATA_AND_MULTISPECIES_GAPS`（11 PASS / 0 FAIL / 2 BLOCKED）；真实 Case I 0.15→1.0 连续延拓与严格目标周期粒子/能量守恒、纯 Ar 固定电荷态 Ar I/Ar II 光谱闭环（粒子数/中性/逐物种线精确校验）、主 IRM 可选中性气体/Ar*+Penning/双群电子、24 组自适应有效工况域（2 个物理有效可靠 Al 锚点）与 CLI/Workbench/能力清单同步通过；金属/Ar* 多物种固定态、evaluated Ar*/Cu 高激发态/Al 分辨数据与器件级验证 BLOCKED；严格 published-fit 全周期可信仍未建立；详见 [validation_phase15.md](validation_phase15.md)。
