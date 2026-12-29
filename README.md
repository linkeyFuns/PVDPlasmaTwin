# PVDStateLab

面向反应磁控溅射的**物理约束过程模拟、状态辨识与参数反演**独立工具。项目从零实现，独立于 ArSpecTwin，不重复开发原子光谱、碰撞辐射（CR）求解或粒子输运软件；后续仅通过标准 CSV/JSON 数据接口与其协作。

首版核心链路已经实现并跑通：

> **工艺参数输入 → 动态 Berg 反应溅射动力学 → 虚拟观测信号（含噪声） → 有界非线性最小二乘参数反演 → 灵敏度 / 相关性 / 轮廓似然不确定性分析**

> **科学边界声明**：本项目当前所有反演与“验证”均基于**合成数据**，属于数值与反演方法验证，**不是**真实磁控溅射实验验证。首轮不连接真实设备，也不做实验自动控制。

---

## 1. 安装

推荐 Python 3.11+（本项目在 **Python 3.13.17** 下开发与测试；Python 3.15 当时缺少部分科学计算轮子）。

Git Bash / WSL：

```bash
python -m venv .venv
.venv/Scripts/python.exe -m pip install --upgrade pip
.venv/Scripts/python.exe -m pip install -e ".[dev]"
```

PowerShell：

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -e ".[dev]"
```

Linux / macOS 将 `.venv/Scripts/python.exe` 换成 `.venv/bin/python`。网络较慢时可追加 `-i https://pypi.tuna.tsinghua.edu.cn/simple`。`requirements.txt` 也列出了等价依赖。

已测试版本：numpy 2.6.0、scipy 1.18.1、pandas 3.1.2、plotly 7.3.0、streamlit 1.69.0、matplotlib 3.11.2、pytest 9.2.0。

## 2. 启动交互界面

```bash
.venv/Scripts/python.exe -m streamlit run app.py
```

浏览器打开终端提示的本地地址（默认 `http://localhost:8501`）。无头环境检查：

```bash
.venv/Scripts/python.exe -m streamlit run app.py --server.headless true --server.port 8501
```

也可以运行 `python -m pvdstatelab.cli app`（等价于调用 `streamlit run app.py`）。

### 四个工作区

| 工作区 | 功能 |
|---|---|
| ① 工艺模拟 | 全部参数以界面单位输入并换算 SI；稳态根求解（含多根/双稳提示、稳定性、模式）；动态阶跃/斜坡/预设协议，时间序列与粒子守恒预算 |
| ② 迟滞分析 | 正反向线性扫描；稳态 S 形分支、鞍结折叠点、线性稳定性；动态跃迁与静态折叠点对照；扫描速率收敛检查；抽速/靶面积/离子电流密度/靶粘附系数影响扫描 |
| ③ 参数辨识 | 生成带噪声合成观测或导入 CSV；选择通道与待反演参数/边界/初值；有界非线性最小二乘；灵敏度矩阵 SVD、相关矩阵、轮廓似然、单/多观测量对照、独立工况验证、不可辨识反例 |
| ④ 结果管理 | 自动收集当前会话的 JSON/CSV/交互 HTML 图表；ZIP 打包下载；查看预计算验证摘要与静态图 |

**CSV 观测格式（导入）**：宽表，必需列 `protocol_id, time_s, q_sccm`，以及至少一个观测列 `p_Pa` / `rel_flux` / `oes`；可选 `dataset`（`train` / `validation`）、`q_init_sccm`（初始平衡流量）、`initial_branch`（`low_p` / `high_p` / `auto`）。同一协议内时间必须严格递增；阶跃用 `q_init_sccm` 表示，不要在 CSV 中写重复时间点。示例见 [results/synthetic_observations.csv](results/synthetic_observations.csv)。

## 3. 复算命令

```bash
# 1) 完整科学验证：生成全部图表、表格、日志与 results/validation_summary.json
.venv/Scripts/python.exe scripts/run_validation.py

# 2) 自动测试（物理/求解/反演/界面）
.venv/Scripts/python.exe -m pytest -q

# 3) 命令行示例
.venv/Scripts/python.exe -m pvdstatelab.cli demo --case synthetic_lab
.venv/Scripts/python.exe -m pvdstatelab.cli demo --case literature_berg2005
.venv/Scripts/python.exe -m pvdstatelab.cli scan --case synthetic_lab --duration 200
.venv/Scripts/python.exe -m pvdstatelab.cli infer --case synthetic_lab --seed 20261229
```

完整验证脚本约需 1–2 分钟（主要耗时在 3 个参数的轮廓似然和 4 组单/多通道对照反演）。实际执行的测试与验收结果见 [docs/validation.md](docs/validation.md)、[results/validation_summary.json](results/validation_summary.json) 与 [results/report.md](results/report.md)。

## 4. 参数案例

| 案例 | 来源与标记 |
|---|---|
| `literature_berg2005` | S_p=80 L/s、A_t=150 cm²、A_s=2500 cm²、I_D=0.5 A、Y_MM=1.5、Y_CC=0.3、S_RG=1 取自 Gudmundsson (2020) 图 12/13 说明（转引 Berg & Nyberg 2005）；J_i=I_D/A_t。V=50 L、n=1e19 m⁻²、z=2、T=300 K、O2 为补充设定。 |
| `synthetic_lab` | **全部为明确标注的合成参数**（S_p=15 L/s、V=40 L、A_t=80 cm²、A_s=2000 cm²、J_i=4 mA/cm²、α_t=0.15、α_s=0.08、Y_m=0.9、Y_c=0.10、z=2、n=1e19 m⁻²、T=300 K、O2）。仅用于迟滞/动态/反演方法验证，不代表真实材料或设备。 |

材料常数只采用 SI 精确常数（k_B、e、N_A）与 O₂ 摩尔质量 0.031998 kg/mol；没有伪造材料常数。详见 [docs/model.md](docs/model.md)。

## 5. 首版实际结果摘要

**合成案例（`synthetic_lab`）**

- 稳态折叠流量：Q_lower = 1.3528 sccm，Q_upper = 1.9032 sccm，静态迟滞宽度 0.5504 sccm。
- 200 s 双向扫描：正向动态跃迁 2.0754 sccm（滞后 +0.1722 sccm），反向动态跃迁 1.1640 sccm（滞后 −0.1888 sccm）；扫描时长 25 → 400 s 时，正/反向滞后从 +0.614/−0.720 收缩到 +0.110/−0.120 sccm，收敛于数学折叠点。
- 覆盖度范围 [0.03954, 0.99995]；物理量最小值 9.55×10⁻⁵；**最大相对粒子守恒闭合误差 2.01×10⁻¹³**；稳态分子平衡误差 1.93×10⁻¹⁶。
- 求解器敏感性（LSODA rtol=1e-8 对紧 Radau 参考）：最大 |Δp| = 4.02×10⁻⁸ Pa，最大 |Δθ_t| = 8.68×10⁻⁹，最大 |ΔΦ_rel| = 7.72×10⁻⁹。
- 恒定流量长保持后终态与稳态偏差：p 7.16×10⁻⁶ Pa、θ_t 4.73×10⁻⁷、Φ_rel 4.21×10⁻⁷。

**参数反演（多通道 `p_Pa + rel_flux`，训练工况 3 个、独立验证工况 2 个，随机种子 20261229）**

| 参数 | 真值 | 估计值 ± 1σ（已知噪声） | 相对误差 | z 分数 | 轮廓似然 95% CI |
|---|---|---|---|---|---|
| α_t（靶粘附系数） | 0.150 | 0.149279 ± 0.000486 | −0.48% | −1.48 | [0.148352, 0.150215] |
| α_s（收集面粘附系数） | 0.080 | 0.079972 ± 0.000169 | −0.04% | −0.17 | [0.079651, 0.080296] |
| Y_c（化合物溅射产额） | 0.100 | 0.099718 ± 0.000150 | −0.28% | −1.88 | [0.099431, 0.100005] |

- 相对灵敏度矩阵条件数 15.2，最大 |r| = 0.833，实际秩 3/3，判据：**可辨识**。
- 独立验证工况标准化残差 RMS = **0.987**（真值参数 0.975），训练 = 0.955，达到噪声受限水平。
- 单观测量 vs 多观测量：仅分压时 α_t 标准误 6.61×10⁻⁴、Y_c 标准误 2.59×10⁻⁴；加入相对沉积通量后降至 4.86×10⁻⁴（−26%）与 1.50×10⁻⁴（−42%），条件数 17.1 → 15.2，验证 RMS 1.072 → 0.987。仅相对通量时 α_t 与 α_s 相关系数 0.981，被标记为强相关/弱可辨识（条件数 40.8）。
- **不可辨识反例**：压力受控、仅测靶面稳态 OES 时，θ_t(p)=p/(p+p*)，p*=(z/2)Φ_i Y_c/(α_t κ)。两对解 (α_t, Y_c)=(0.30, 0.20) 与 (0.075, 0.05) 均以 χ²≈0 精确拟合，三者 p*=0.006189 Pa 相同；实际秩 1，相关 |r|=1.000，轮廓似然在全部边界内平坦（95% CI [0.05, 0.50]，上下限均未闭合）。反演器明确报告**不可辨识**。

脚本内 12 项科学验收判据全部通过，整链路软件验收（35 项 pytest、AppTest 四工作区、无头服务健康检查）亦通过，详见 [docs/validation.md](docs/validation.md)。

## 6. 项目结构

```text
PVDStateLab/
├── app.py                          # Streamlit 入口（streamlit run app.py）
├── pyproject.toml / requirements.txt
├── src/pvdstatelab/
│   ├── physics/                    # 物理模型：参数、Berg ODE、解析 Jacobian、守恒预算
│   │   ├── parameters.py
│   │   └── berg.py
│   ├── solver/                     # 数值求解：稳态分支/折叠/稳定性、动态积分、扫描与扫描速率、参数扫描
│   │   ├── steady.py
│   │   ├── dynamic.py
│   │   └── analysis.py
│   ├── data/                       # 案例、协议、合成观测、CSV/JSON I/O
│   │   ├── cases.py
│   │   ├── protocols.py
│   │   ├── synthetic.py
│   │   └── io.py
│   ├── inference/                  # 反演、轮廓似然、可辨识性诊断、实验编排
│   │   ├── least_squares.py
│   │   ├── identifiability.py
│   │   └── experiments.py
│   ├── visualization/              # Plotly 交互图 + Matplotlib 报告图
│   │   ├── plotly_figs.py
│   │   └── static_figs.py
│   ├── app/streamlit_app.py        # 四工作区界面
│   └── cli.py
├── scripts/run_validation.py       # 一键复算全部验证、表格与图
├── tests/                          # pytest：物理、求解、反演、Streamlit AppTest
├── docs/
│   ├── model.md                    # 方程、单位、参数来源、适用条件、反演方法
│   └── validation.md               # 验收判据、实际数值、复算命令
└── results/
    ├── validation_summary.json     # 机器可读验收摘要
    ├── validation_run.log
    ├── report.md                   # 简要报告
    ├── synthetic_observations.csv  # 可直接导入工作区③的合成观测
    ├── cases/cases.json
    ├── tables/*.csv|json
    └── figures/*.png
```

关键调用链：界面与脚本 → `inference/experiments.py` / `solver/analysis.py` → `solver/dynamic.py` / `solver/steady.py` → `physics/berg.py`。前端不重复物理公式。

## 7. 科学边界与局限

- **模型范围**：零维、充分混合、单靶、单一双原子反应气体、固定化学计量比；恒定的有效离子电流密度与溅射产额；收集面把基片与腔壁合并为一个平均面；等温理想气体。
- **未包含的物理**：Ar/工作气体分压与等离子体参数耦合、气相反应、离子注入/敲出注入、亚表面化合物层、再沉积、表面扩散、溅射产额随入射能量/角度的变化、基片离子轰击与薄膜生长微结构、真实泵对不同气体的抽速差异。因此它不是 RSD2013 的替代品，而是经典 Berg 模型的透明、可检验动态实现。
- **模式阈值**（θ_t ≤ 0.1 金属态、≥ 0.9 化合物态、其间过渡态）是报告用操作定义，不是第一性原理相变判据。双稳窗口内低分支在工作流量处也可能处于“过渡态”标签（例如合成案例中间流量低分支 θ_t≈0.31）。
- **反演边界**：不确定度基于已知高斯噪声模型与局部线性化；真实实验中模型结构误差、系统噪声与参数-工况耦合会改变可辨识性。当前没有用真实实验数据标定任何材料参数。
- **未做**：真实设备连接、自动闭环控制、深度学习代理模型、多靶/多反应气体、二维/三维空间分布。

## 8. 下一阶段建议

1. 用真实工况的 `p(t)`、QCM/沉积速率、OES 数据替换合成数据，先做模型结构误差评估，再谈材料参数标定。
2. 扩展为 RSD 类动态模型（离子注入、敲壳注入、亚表面层、再沉积），复用现有观测接口与反演/可辨识性框架。
3. 引入流量/分压闭环控制策略评估（以 p 为控制量的无迟滞工作点），仍保持在仿真与合成数据层面。
4. 与 ArSpecTwin 通过标准 CSV/JSON 观测与参数接口交换数据；不合并代码库、不耦合求解器。
5. 在数据量足够后，再考虑代理模型或贝叶斯推断；首版的有界最小二乘 + 轮廓似然基线应保留为可解释对照。

## 9. 参考文献（已核验元数据）

1. S. Berg, T. Nyberg, *Fundamental understanding and modeling of reactive sputtering processes*, Thin Solid Films **476** (2005) 215–230. DOI: [10.1016/j.tsf.2004.10.051](https://doi.org/10.1016/j.tsf.2004.10.051)。元数据经 Crossref 核验（2026-12-29）；全文受版权限制未直接获取，模型结构与参数案例经综述二次来源核对。
2. J. T. Gudmundsson, *Physics and technology of magnetron sputtering discharges*, Plasma Sources Sci. Technol. **29** (2020) 113001. DOI: [10.1088/1361-6595/abb7bd](https://doi.org/10.1088/1361-6595/abb7bd)。开放获取；2026-12-29 核验，第 5.1 节给出 Berg 模型平衡方程与图 12/13 参数。
3. K. Strijckmans, D. Depla, *A time-dependent model for reactive sputter deposition*, J. Phys. D: Appl. Phys. **47** (2014) 235302. DOI: [10.1088/0022-3727/47/23/235302](https://doi.org/10.1088/0022-3727/47/23/235302)。2026-12-29 核验元数据与摘要；全文受版权限制未获取，仅作为 RSD 模型能力边界与后续扩展参考，本版未实现其注入/亚表面/再沉积机制。

详细方程、参数逐项来源与核验记录见 [docs/model.md](docs/model.md)。
