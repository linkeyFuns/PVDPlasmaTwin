# ADR-0016: Phase 14 放电物理闭合、有效工况域与跨仓库光谱联动

日期：2027-01-02。状态：已采纳。

## 背景

Phase 13 交付后审查确认：真实 Cu Case I 分辨能级全周期仍失败，串联电阻外电路固定点迭代缺少有界性/残差检查，42 个数值失败被混入物理非维持，Ar 稀化仅由经验耦合项支配，Ar*/Penning 与双电子群尚未实现，PVD 到理论光谱仅停留在请求文件与消费端边界探测。Phase 14 在合并 PR #6→#7→#8 后，围绕放电物理闭合、有效工况域与 PVD—ArSpecTwin 联动推进。

## 决策

1. **WP0 审查整改与分支收口**
   - 串联电阻电路改为有界 `brentq` 求解；输出 KCL 相对残差、KVL 电压残差与 `circuit_voltage_limited` 合规极限标志，极限样本保留未降压电源电压/零电流而非伪造零压零流。
   - 碰撞审计将 online Ar+ CT 与离线/阻塞 Ar* Penning 严格分离；数值求解失败独立标记 `numerical_failure_unknown`，不与物理非维持混合。
   - 按依赖顺序合并历史 PR 链，Phase 14 使用独立分支。

2. **WP1 真实 Case I 诊断/外电路**
   - 保留 BDF/Radau 与有界电流缩放延拓尝试；错误信息携带非有限分量名称（如 `ir_cu_2d5_density_m3=inf`），记录失败周期与触发变量。
   - 不通过提高密度/Te 下限或加热系数制造收敛；若未真实收敛，保持 BLOCKED 并保留定量诊断证据。

3. **WP2 中性气体输运候选闭合**
   - 新增 `discharge/neutral_gas.py`：两区中性 Ar 密度与气体内能 4 态方程，显式储气补充、压力驱动 IR–bulk 交换、溅射风动量/能量沉积与壁能量交换。
   - 粒子/能量账本守恒通过残差检查；所有有效输运/风耦合参数声明为未标定模型假设，暂不强制替换 IRM 默认经验稀化项。

4. **WP3 碰撞与电子动力学**
   - 新增 `discharge/ar_star_pool.py`：有效 Ar* 池 + Cu 中性/一价离子，在线 Penning 反耦合与 QSS 对照，Cu 核粒子守恒。
   - 新增 `discharge/two_group.py`：冷/热双群电子粒子与能量方程，显式电离/激发能损、群间弹性能量交换、功率分配与壁损失。
   - 两模块速率参数由调用方显式给出；未获取的 evaluated 数据（Cu 高激发态、Al 分辨能级、Ar* 猝灭/逐级）保持显式 BLOCKED，不伪造速率。

5. **WP4 有效工况域**
   - 24 组代表性 Al/Cu 全周期 `bohm_limited` lumped 算例，按实际结果五分类：稳定维持、点火受限、周期熄灭、超出有效域、数值求解失败；输出 CSV 与计数，不将数值失败等同于物理不可维持。

6. **WP5 PVD—CR—OES 联动**
   - PVD 纯 Ar PlasmaState/ArSpec 请求通过契约校验；通过只读调用 ArSpecTwin R4.11 `cr-research` CLI 在最近已验证 McElroy 温度节点 2.5 eV（相对 PVD Te 2.473 eV 节点投影，显式记录 ΔTe）计算 300–900 nm 理论源谱，保存完整本地谱到 gitignored `data_local/phase14/arspec/`，公开摘要入库。
   - 不修改 ArSpecTwin 仓库；多物种固定电荷态 reader/约束仍缺，保持显式 BLOCKED。光谱结果保留 `VARIANT_OR_MODEL_HAS_NO_DOMAIN_EVIDENCE`/`research_only=True`，不构成器件验证。

## 后果

- 正向：电路求解有界且带逐时刻残差；真实 Case I 失败机制具备分量级定量证据；新增有守恒约束的中性气体、Ar* 在线 Penning 与双群电子候选模型；获得一套实际 PVD→Ar I/Ar II 理论光谱结果与本地证据哈希；PR #6–#8 合并后主线结束长分支链。
- 负向/未闭合：真实 Case I 分辨 Cu 全周期可能仍不收敛（保持 BLOCKED）；WP2 参数未标定且未强制耦合默认 IRM；WP3 为 reduced/模型范围且 evaluated 数据缺口仍在；ArSpecTwin 多物种固定电荷态消费端阻塞；器件级验证保持 BLOCKED。
