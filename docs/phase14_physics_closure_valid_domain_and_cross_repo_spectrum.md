# Phase 14：磁控溅射放电物理闭合、有效工况域与跨仓库光谱联动

更新：2027-01-02。分支：`feat/phase14-physics-closure-valid-domain`，基线 main（含 Phase 11–13 及 PR #8 收尾整改）。范围：WP0 分支收尾与审查整改、WP1 真实 Case I 诊断/电路/延拓、WP2 中性气体输运候选闭合、WP3 Ar* 在线 Penning 与双群电子方程、WP4 24 组代表性全周期可信工况图、WP5 PVD→ArSpecTwin Ar I/Ar II 理论光谱与多物种消费端边界。不伪造速率/收敛、不降低门禁，器件级验证保持 BLOCKED，未修改 ArSpecTwin 仓库。

## 1. WP0 审查整改与分支收口

- 串联电阻电路由 25 次固定点迭代改为有界 `brentq` 括根；逐时刻记录 KVL 电压残差、KCL 相对残差与电路合规极限标志 `circuit_voltage_limited`（极限样本保留未降压电源电压、零电流，避免零压/零流不一致）。
- 碰撞审计将 `cu_penning_ar_metastable` 从 online 使用项中移出；resolved 模式只把 Ar+ 电荷转移计为在线使用，Penning 因缺少在线 Ar* 态单列为阻塞。
- Phase 13 参数扫描将 42 个数值失败单列为 `numerical_failure_unknown`，仅完成且供给不足的 120 组计为物理非维持；Workbench 接入 `control_mode`/`circuit_model`/`series_resistance_ohm`。
- 按 `PR #6 → #7 → #8` 顺序合并历史阶段分支（若仍待合并需先完成 CI）；Phase 14 独立分支基于 main 开发。

## 2. WP1 稳定放电与外电路求解

- 电路求解残差：KCL 相对残差与 KVL 电压残差进入周期 summary；边界求解标注合规极限样本数。
- 真实 Case I resolved-Cu low-Te 诊断：BDF 与 Radau 方法对比；输出错误周期及具体非有限变量（`ir_cu_2d5_density_m3=inf` 等）；多方法失败不伪造收敛。
- 有界电流缩放连续延拓（起始 0.15× → 目标 1.0×）：记录每步收敛状态与到达参数；完整真实电流周期解仍以实际收敛为准，不降低门禁。

## 3. WP2 中性气体与靶材输运

新增 `discharge/neutral_gas.py` 两个控制体 4 态候选闭合：`[n_g_IR, n_g_bulk, E_g_IR, E_g_bulk]`。
- 粒子方程：储气补充、压力驱动 IR–bulk 交换（体积流导 × 等效密度差）；交换项在总粒子账本中严格抵消。
- 能量方程：气体热源/电子-离子能量沉积输入、溅射风动能热化源、粒子交换携带内能、壁能量交换；输出粒子/能量平衡残差。
- 采用理想气体 T=2E/(3 n k_B)；所有输运/风耦合参数显式声明为未标定有效模型假设，不声称替代器件的真实气体动力学。WP2 通过消融/守恒验证，尚不作为默认 IRM 稀化闭合强制替换。

## 4. WP3 碰撞网络与双电子群

显式新增两个 reduced 模型模块（均不依赖未获取的原子数据）：
- `discharge/ar_star_pool.py`：动态有效 Ar* 池 `n_*` + Cu 中性/一价离子，包含电子激发源、逐级电离（参数）、电子/壁/有效猝灭损失、在线 Penning `k_pen n_* n_Cu` 与 QSS 对照；记录 Cu 核守恒与 Ar* 平衡残差。默认 10/14 态 IRM 仍未内嵌动态 Ar* 状态；有效猝灭/逐级速率缺 evaluated 数据，显式阻塞。
- `discharge/two_group.py`：冷/热双群电子 5 态 `[n_g, n_c, n_h, W_c, W_h]`，冷热电子电离/激发能损、群间弹性能量交换、外功率分配、可选壁损失；仅用显式假设速率做模型范围守恒验证，不伪造 Ar/Cu 截面。
- Cu 高激发态（4P/4D/4F/5s/5p4d）、evaluated 弹性、Al 分辨能级网络、evaluated Ar* 猝灭/逐级数据继续作为显式 BLOCKED 缺口。

## 5. WP4 可信工况域

24 组代表性 Al/Cu 全周期算例（目标 × 气压 × 电压 × 电流 × 固定周期/脉宽），使用 `bohm_limited` lumped IRM；按实际结果分为五类：
`stable_maintained`、`ignition_limited`、`periodic_extinction`、`out_of_validity_domain`、`numerical_failure`。
输出 CSV 与分类计数；不把数值失败混作物理不可维持，也不把未收敛算例当稳定域。

## 6. WP5 PVD—CR—OES 联动

- PVD 生成纯 Ar 基准 PlasmaState（Te≈2.47 eV、ne≈3.85e17 m⁻³）并构建/校验版本化 ArSpec 请求。
- 通过**只读**调用 ArSpecTwin R4.11 `cr-research` CLI，在最近已验证 McElroy 温度节点 2.5 eV（ΔTe≈0.027 eV）计算 300–900 nm 理论源谱；提取 key/main Ar I/Ar II 线摘要、求解器接受度、适用状态与本地全谱哈希。完整受限派生谱保存在 gitignored `data_local/phase14/arspec/`，仅摘要入库。
- ArSpecTwin R4.11 当前仍无版本化 `arspec_cr_request` reader 与多物种固定各电荷态布居约束；Ar–Al/Cu 多物种固定态消费端阻塞，未修改 ArSpecTwin 仓库。
- 光谱结果状态为 `VARIANT_OR_MODEL_HAS_NO_DOMAIN_EVIDENCE`、`research_only=True`、`production_admission=False`，仅作为模型范围理论光谱证据，不构建设备验证。

## 7. 验收与阻塞

Phase 14 检查与 gate 见 [validation_phase14.md](validation_phase14.md) 与 [results/phase14_report.md](../results/phase14_report.md)。真实 Cu resolved 全周期（若无真实收敛）、WP3 evaluated 数据缺口、ArSpecTwin 多物种固定电荷态消费端与器件级验证均保持显式 BLOCKED；不伪造 PASS。
