# 验证记录与阶段验收矩阵

更新：2026-12-30。当前阶段：**Phase 0 完成；Phase 1 / W1–W2（Ar 速率数据与 Maxwell 积分器、纯 Ar 0D 全局模型核心）完成；W3–W5 待做**。

> 本文档只记录实际运行过的检查。Phase 0 证据证明仓库规范、PlasmaState v0.1 契约、序列化与 CLI 可用；W1 证据证明速率数据 manifest/哈希/许可/摄取与 Maxwell 积分器实现自洽；W2 证据证明全局模型核心的逐点平衡、半解析 Jacobian 与解析极限自洽。它们均**不证明真实磁控溅射实验或真实 Ar 原子数据正确性**；内置速率数据为合成基准。

## 1. Phase 0 + Phase 1 / W1–W2 实际验证结果（2026-12-30）

环境：Windows，Python 3.13，包以 editable 模式安装于仓库独立 `.venv`。

```text
python -m pytest -q
101 passed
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
| `tests/discharge/test_global_ar.py` | 15 | 参数/过程校验、状态量、逐点粒子/氩核/能量守恒（约化与 Ar* 两种模式）、Bohm 壁面闭合、零功率/封闭气体/储气极限、速率适用域标记、Jacobian 对中心差分（两模式）、约化与 Ar* 稳态根解析平衡 |
| `tests/discharge/test_power.py` | 7 | DC 功率 `η|V|I` 幅值/效率与非法输入拒绝 |
| `tests/test_cli.py` | 5 | `info`、`demo-state`→`validate-state` 往返、缺失文件错误码、`rates` 默认合成数据集、版本字段 |
| `tests/test_repository.py` | 3 | 无 ArSpecTwin/legacy 依赖（pyproject + AST 导入检查）、治理文档与归档存在、Phase 1 物种范围 |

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
- `.github/workflows/ci.yml` 在 `main` push 与 PR 上执行安装、pytest 与 CLI smoke check（demo-state/validate-state/rates）。Phase 0 提交 `0bd8df3` CI 成功；W1 首个提交 `e365167` 因 Windows CRLF 写出的速率 JSON 哈希与 Git LF 规范化 blob 不一致而在 CI 失败，已由 `5f11c90`（显式 LF 写入 + 阈值分段积分）修复，CI run `52671136541` 成功；文档提交 `66cf9e8` CI run `52671269779` 成功。W2 核心由同一 CI 工作流验证（pytest 101 项 + CLI smoke check；最新运行状态见 GitHub Actions）。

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
- **未验证**：真实 Ar 速率数据下的定量预测、真实装置标定、非 Maxwell EEDF、空间/气体加热/波形/金属化学；且上述稳态根由测试辅助求解器得到，生产求解器与扫描属于 W3。

---

## 2. Phase 1（纯 Ar 0D 全局模型）验收矩阵（待执行）

以下为 Phase 1 的进入闸门 G1 的暂定判据；W1（速率数据/契约）与 W2（核心平衡/Jacobian/逐点诊断）已完成相应部分，稳态/瞬态求解、扫描、求解器敏感性与有限域登记待 W3–W5。首轮实测后冻结具体数值并写入本文档；任何未通过项必须显式列出，未通过前不进入 Phase 2。

| # | 类别 | 判据（暂定） | 证据要求 |
|---|---|---|---|
| 1 | 契约 | `PlasmaState` 契约测试、JSON+NPZ 往返、坏输入拒绝全部通过；Phase 1 仅使用 `Ar/Ar+/Ar*` | pytest |
| 2 | 速率数据 | 每条速率/截面有 manifest、版本、来源/许可/哈希与适用域；公开 CI 不依赖受限数据 | manifest + 审查记录 |
| 3 | 粒子守恒 | 增广诊断状态下电子/离子/中性粒子闭合相对误差 `< 1e-8` | 验证脚本数值 |
| 4 | 电子能量守恒 | `P_abs = dU_e/dt + P_inelastic + P_elastic + P_wall` 闭合相对误差 `< 1e-8` | 验证脚本数值 |
| 5 | 解法一致性 | 稳态与长时瞬态偏差 `< 1e-5`；默认 LSODA 对紧 Radau 参考偏差 `< 1e-4` | 对照表 |
| 6 | 求解器稳健性 | 容差（1e-6/1e-8/1e-10）与 max_step 敏感性表；无非物理负值/NaN | 表格 |
| 7 | 物理基准 | 至少 3 个来源可追溯 Ar 工况（或明确 `synthetic` 基准）：报告 ne、Te、电离率、壁面损失占比与有限域 | 基准表 + 来源 |
| 8 | 模式 A/B | 模式 A 吸收功率输入闭合；模式 B 最小 DC 平均 V/I 入口有能量一致性与参数不确定度说明 | 验证记录 |
| 9 | 可运行性 | CLI 可运行真实案例并写出合法 `PlasmaState`；最小 Streamlit 工作区 AppTest 通过 | 命令与输出 |
| 10 | 边界声明 | 文档明确 Maxwell/集总化学/0D/储气层假设与适用域；不宣称真实设备定量验证 | 文档审查 |

## 3. 后续阶段闸门

- **G2（Phase 2 → Phase 3）**：Ar–Al/Cu 粒子/能量闭合、DCMS 电学能量积分闭合、模式 B 参数 UQ、电学单源不可辨识反例、有限域表与金属光谱范围声明。
- **G3（Phase 3 → Phase 4）**：IRM 周期稳态收敛、脉冲能量闭合、已发表 HiPIMS 工况趋势/量级核对、时间分辨 `PlasmaState` 契约（必要时升版 + ADR）。
- **G4（Phase 4 → Phase 5）**：Berg 模块迁入 `surface/`、双向耦合收敛与守恒、legacy 回归测试通过与来源标注。
- **Phase 5**：反演/同化需合成真值恢复、留出工况验证、不确定度与不可辨识性报告；代理模型需给出误差-加速比证据。

所有声明必须以实际命令与数值为依据；未通过判据的工况只能以显式不确定性和有限域标注运行，不得登记为可用。
