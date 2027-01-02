# Phase 15 验证与验收（综合放电物理、固定电荷态光谱闭环与自适应有效工况域）

更新：2027-01-02。分支 `feat/phase15-integrated-physics-fixed-state`。Gate：`PARTIAL_PASS_MODEL_SCOPE_WITH_EXPLICIT_BLOCKED_DATA_AND_MULTISPECIES_GAPS`（11 PASS / 0 FAIL / 2 BLOCKED）。官方证据：[results/phase15_report.md](../results/phase15_report.md)、[results/phase15/phase15_validation_summary.json](../results/phase15/phase15_validation_summary.json)。

复现：
```bash
python scripts/run_phase15_validation.py --require-local-data   # 完整本地模式（需 ArSpecTwin 本地只读资产与 data_local 受限数据）
python scripts/run_phase15_validation.py --interface-only
python -m pytest -q
```

## 1. 检查结果（13 项：11 PASS / 0 FAIL / 2 BLOCKED）

| ID | 状态 | 内容与实测 |
|---|---|---|
| P15-WP3-NEUTRAL-GAS-INTEGRATION-01 | PASS | 主 IRM 耦合动态中性气体（state_size=12）：正向交换（IR→bulk，给体温度 IR 900 K，bulk 交换 0.05 W m⁻³）与反向交换（bulk→IR，给体温度 bulk 1200 K，IR 交换 0.9 W m⁻³）均按流向选择上游给体温度；gas 能量平衡残差 IR/bulk=0.0 W m⁻³ |
| P15-WP3-AR-STAR-PENNING-INTEGRATION-01 | PASS | 动态 Ar* 池 + 在线逐级电离/Penning：Ar* 源 1.493e21 m⁻³ s⁻¹、Penning 源 2.1e12 m⁻³ s⁻¹、逐级源 5.0e15 m⁻³ s⁻¹；氩核/电子/金属核全局残差 0/1024/128 s⁻¹（相对源 <1e-9 标度），电子能量残差 −7.1e-15 W；参数为显式未标定有效假设（Penning 4.2e-15 m³/s 文献量级） |
| P15-WP3-TWO-GROUP-INTEGRATION-01 | PASS | 冷/热双群电子（state_size=12）：基态 10 态电子能量 RHS 相对差 0.0；Te_hot=25.0 eV、Te_cold=1.3158 eV、热损失份额 0.34483；`P_inelastic`=4512.36 W m⁻³、loss=5532.67 W m⁻³ 与基态完全一致，无重复计数 |
| P15-WP3-EVALUATED-DATA-GAPS-01 | BLOCKED | evaluated Ar* 猝灭/逐级/Penning、Cu n≥5 高激发态与 Al 分辨能级数据缺失；不伪造速率 |
| P15-WP1-REAL-CASE-CONTINUATION-01 | PASS | 真实 Cu Case I resolved-Cu low-Te 扩展模型范围 0.15→1.0 电流缩放连续延拓（34/33/20/20/23/17 周期）已达 1.0；resume checkpoint 校验 schema/state_names/有限正状态并复用目标状态；`published_fit_scope=false` 如实保留 |
| P15-WP1-REAL-CASE-CONSERVATION-01 | PASS | 目标参数严格求解（BDF `rtol=final_rtol=1e-8`，3 周期）：最终分辨周期最大对数状态变化 4.1040e-5 ≤1e-4；最大闭合残差 6.8231e-8、脉冲能量不平衡 2.8762e-8 ≤1e-5；粒子/能量闭合：电子 1.0387e-8、Ar 核 2.5955e-10、金属核 6.8231e-8、电子能 3.3012e-8；脉冲输入/损失 0.02491588/0.02491588 J；peak Te=2.5776 eV、min Te=0.012544 eV、peak ne=7.8102e19 m⁻³、peak 有效电流 20.586 A、peak Bohm 供给 39.147 A、Ar 耗尽 0.99898；未降低 floor/加热系数 |
| P15-WP1-CHECKPOINT-RECOVERY-01 | PASS | `pvdplasmatwin_continuation_checkpoint 0.1.0` 校验通过；resumed_from_parameter=1.0；记录 6 次延拓尝试历史与 checkpoint 元数据 |
| P15-WP2-FIXED-CHARGE-SPECIES-PRESERVATION-01 | PASS | 固定电荷态光谱输出：输入 ArI 1.2071617527e20、ArII 3.8484475796e17 m⁻³，输出相对误差 2.71e-16/9.98e-16，ArIII=0；Ar I/Ar II 精确物种线数 7422/773、关键线分别含精确 ArI/ArII；`solver_acceptance` 六项全 True；消费端退出码 0 |
| P15-WP2-CHARGE-NEUTRALITY-01 | PASS | 输出电荷密度 3.8484475796e17 m⁻³，输入/输出准中性相对误差 0.0/9.98e-16 ≤1e-6；`solver_acceptance.charge_neutrality_ok=true` |
| P15-WP2-MULTISPECIES-SCOPE-01 | BLOCKED | 固定电荷态消费仅纯 Ar Ar I/Ar II 闭环；Ar/Al/Cu 多物种固定态与 Ar* 光谱映射仍 BLOCKED；未修改 ArSpecTwin 仓库、无运行期依赖 |
| P15-WP4-OPERATING-DOMAIN-ANCHORS-01 | PASS | 24 组 Al/Cu×p(0.5,1.0)×V(−450,−600)×I(2,5,10) 自适应扫描（15/30/60 预算、最近数值收敛锚点热启动、checkpoint）：14 完成、10 显式 `numerical_failure`；完成分类 7 `stable_maintained`、5 `out_of_validity_domain`、2 `periodic_extinction`；物理有效可靠锚点 2 个 `Al_p0.5_V600_I2`（变化 6.0087e-5/闭合 3.3668e-6/能量不平衡 3.3137e-6）与 `Al_p0.5_V600_I5`（3.6601e-5/2.3896e-6/2.1326e-6）；单独列出数值可靠锚点含 `Cu_p0.5_V600_I2`/`Cu_p0.5_V600_I5`（速率有效域外）；三轴 `numerical_convergence/physical_validity/discharge_maintenance` 分列；耗时 257.1 s |
| P15-WP5-DATA-WORKBENCH-SYNC-01 | PASS | 能力清单含 fixed-charge-state/Phase 15 项；CLI `hipims-periodic` 暴露三个耦合开关与 continuation/checkpoint 参数；Workbench 暴露综合耦合面板与 Phase 15 结果；synthetic 与本地真实/文献数据分层记录 |
| P15-WP5-EVIDENCE-PATHS-01 | PASS | `results/phase15` 全部 JSON/CSV 无本机绝对路径 |

## 2. 验收对照与局限

- 已达成（模型范围）：Phase 14 审查缺陷关闭（固定电荷态输出逐物种精确保持、逐物种光谱验收、双向输运上游给体温度、点火/有效域/熄灭分类优先级、WP4 自适应预算与 checkpoint 复用）；真实 Cu Case I 0.15→1.0 连续延拓与目标周期全周期粒子/能量守恒报告（显式 low-Te 截面扩展模型范围）；纯 Ar 工况→状态→固定电荷态 Ar I/Ar II 理论谱闭环（Ar I/Ar II 粒子数相对误差 <1e-15、电荷中性、逐物种线检查）；主 IRM 可选中性气体/动态 Ar*+在线 Penning/双群电子守恒耦合；24 组自适应有效工况域与三轴分离。
- 未达成/阻塞：严格 `published_fit` 全周期可信解仍未建立；Cu 可靠锚点位于速率有效域外（仅列入 `numerically_reliable_anchors`）；WP4 仍有 10 组数值失败（如实保留，不重标为物理熄灭）；金属/Ar* 多物种固定态光谱与 Ar* 光谱映射；evaluated Ar*、Cu 高激发态/Al 分辨数据；器件级验证保持 BLOCKED。
- WP2 光谱为 ArSpecTwin 本地只读资产上的固定态理论谱，属于模型范围结果（`VARIANT_OR_MODEL_HAS_NO_DOMAIN_EVIDENCE` / research-only），非 production/实验验证；完整谱约 34 MB 仅存 gitignored `data_local/phase15/arspec/pvd_pure_ar_fixed_state_spectrum.json`。
- WP3 双群/中性气体/Ar* 猝灭与逐级速率参数为显式未标定有效模型假设，Penning 速率取文献量级，非本器件标定。

## 3. 工程质量记录

- `.venv/Scripts/python.exe -m pytest -o addopts="" -q` → **306 passed, 8 warnings**
- `.venv/Scripts/python.exe -m ruff check src tests scripts` → All checks passed
- `.venv/Scripts/python.exe -m compileall -q src tests scripts` → OK
- `.venv/Scripts/python.exe scripts/run_phase15_validation.py --interface-only` → `INTERFACE_ONLY_PASS`
- Phase 15 public evidence absolute-path scan → 0 hits；完整受限谱与 checkpoint 仅在 gitignored `data_local/phase15/`。
