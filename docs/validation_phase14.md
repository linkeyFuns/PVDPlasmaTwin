# Phase 14 验证与验收（放电物理闭合、有效工况域与跨仓库光谱联动）

更新：2027-01-02。分支 `feat/phase14-physics-closure-valid-domain`。Gate：`PARTIAL_PASS_REAL_CASE_WP3_WP4_AND_WP5_CONSUMER_BLOCKED`（7 PASS / 0 FAIL / 4 BLOCKED）。官方证据：[results/phase14_report.md](../results/phase14_report.md)、[results/phase14/phase14_validation_summary.json](../results/phase14/phase14_validation_summary.json)。

复现：
```bash
python scripts/run_phase14_validation.py --require-local-data   # 完整本地模式（WP1 延拓较长；可用 --reuse-real-case-evidence 复用已生成诊断）
python scripts/run_phase14_validation.py --interface-only
python -m pytest -q
```

## 1. 检查结果（11 项：7 PASS / 4 BLOCKED）

| ID | 状态 | 内容与实测 |
|---|---|---|
| P14-WP0-REVIEW-CLOSURES-01 | PASS | 串联电阻有界 brentq（前序证据 KCL 残差 2.57e-13、电压残差 0 V）；Penning 审计 1 项 blocked 且 equation_used=False；resolved Cu 审计仅 Ar+ CT 计入 online；Phase13 扫描 `numerical_failure_unknown` 生效；Workbench 电路参数已接入 |
| P14-WP1-REAL-CASE-DIAGNOSIS-01 | PASS | 真实 Cu Case I resolved-Cu low-Te：BDF 在 period 3 失败，触发分量 `ir_cu_2d5_density_m3=inf`；Radau 在 period 1 失败，触发 `ir_metal_neutral_density_m3=inf`；有界电流缩放延拓依次在 0.15/0.35/0.55/0.75 收敛（34/33/20/20 周期），达到 0.75 后受 attempt 预算停止；未提高 floor/加热系数 |
| P14-WP1-REAL-CASE-CONVERGENCE-01 | BLOCKED | 真实 1.0× 电流 resolved-Cu 全周期仍未收敛；成功延拓到 0.75× 不冒充 1.0× 解 |
| P14-WP2-NEUTRAL-GAS-CLOSURE-01 | PASS | 两区中性气体 4 态守恒闭合（显式未标定有效参数）：风加热 peak T_g IR=1544.8 K、Ar 耗尽 0.01295；粒子平衡残差 −0.58（相对总粒子 <1e-8）、能量残差 −5.6e-11 J；无风对照 T=300 K、耗尽 0 |
| P14-WP3-AR-STAR-ONLINE-PENNING-01 | PASS | 动态 Ar* 池 + 在线 Cu Penning：peak n_*=1.376e16 m⁻³、积分 Penning 源 3.156e13 m⁻³、Cu 核残差 −256（相对 1e18 <1e-6）；Penning 速率 4.2e-15 m³/s（Gudmundsson Table 1），QSS 对照有限；stepwise=0/猝灭频为显式假设 |
| P14-WP3-TWO-GROUP-ELECTRON-BALANCE-01 | PASS | 冷/热双群 5 态模型（显式假设速率）：peak Te_cold=2.061 eV、Te_hot=11.022 eV；粒子残差 4.18e10（相对源 <1e-3）、能量残差 −1.06e-7 J/m³ |
| P14-WP3-EVALUATED-DATA-GAPS-01 | BLOCKED | Cu 高激发态/evaluated 弹性、Al 分辨能级、evaluated Ar* 猝灭/逐级数据缺失；默认 10/14 态 IRM 尚未内嵌动态 Ar* 状态 |
| P14-WP4-FULL-PERIOD-VALID-DOMAIN-01 | BLOCKED | 24 组全周期 `bohm_limited` lumped 算例（Al/Cu×p 0.5/1 Pa×V −450/−600 V×I 2/5/10 A×1 ms/80 µs，BDF 15 周期预算）全部未在预算内收敛（多数最后 log 状态变化 1e-4~8e-1、closure 约 1e-5），全部按 `numerical_failure` 保留，未建立稳定域/点火受限/周期熄灭等可信区域；不把未收敛当物理不可维持 |
| P14-WP5-PVD-TO-AR-I-II-SPECTRUM-01 | PASS | PVD 纯 Ar 态 Te=2.4733 eV、ne=3.848e17、总 Ar=1.211e20 → 只读 ArSpecTwin R4.11 `cr-research` CLI 最近验证节点 2.5 eV（ΔTe=−0.02666 eV，−1.07%）：82655 条线，solver_acceptance full_matrix/nonnegative/particle 均 True，Ar I/Ar II 线存在；状态 `VARIANT_OR_MODEL_HAS_NO_DOMAIN_EVIDENCE`、research_only=True；完整本地谱（约 34 MB）仅存 gitignored `data_local/phase14/arspec/` |
| P14-WP5-MULTISPECIES-FIXED-STATE-CONSUMER-01 | BLOCKED | ArSpecTwin R4.11 无版本化 `arspec_cr_request` reader 与多物种固定各电荷态布居约束；Ar–Al/Cu 固定态端到端仍未贯通；未修改 ArSpecTwin 仓库 |
| P14-WP0-EVIDENCE-PATHS-01 | PASS | `results/phase14` 全部 JSON/CSV 无本机绝对路径 |

## 2. 验收对照与局限

- 已达成：历史 PR #6→#7→#8 已按顺序合并；电路求解有界残差闭合；真实 Case I 得到分量级失败与延拓证据；中性气体守恒候选闭合；Ar* 在线 Penning 与双群电子方程；一套实际 PVD→Ar I/Ar II 理论光谱结果。
- 未达成/阻塞：真实 Case I 1.0× 分辨 Cu 全周期收敛；WP4 24 组未在 15 周期预算内形成五类可信工况图（需更长周期预算/延拓初值/求解策略，不得降低收敛门禁）；Cu 高激发态/Al 分辨能级/evaluated Ar* 数据；ArSpecTwin 多物种固定电荷态消费端；器件级验证保持 BLOCKED。
- WP2/WP3 参数为显式模型假设，非器件标定；光谱结果为模型范围、无域证据、非 production/experimental validation。

## 3. 工程质量记录
- `.venv/Scripts/python.exe -m pytest -o addopts="" -q` → **288 passed, 8 warnings**
- `.venv/Scripts/python.exe -m ruff check src tests scripts` → All checks passed
- `.venv/Scripts/python.exe -m compileall -q src tests scripts` → OK
- Phase 14 `--interface-only` → `INTERFACE_ONLY_PASS`
- Phase 14 public evidence absolute-path scan → 0 hits；完整受限光谱仅在 gitignored `data_local/phase14/arspec/`。
