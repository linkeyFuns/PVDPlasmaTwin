# ADR-0018: Phase 16A 集成 PVD 物理引擎、完整周期扩展耦合、检查点指纹与 B 线状态交接

日期：2027-01-02。状态：已采纳。

## 背景

Phase 15 已为双区 HiPIMS IRM 增加可选中性气体、动态 Ar*+在线 Penning 与冷热双群电子方程，并完成低 Te 扩展模型范围内真实 Cu Case I 0.15→1.0 连续延拓与固定电荷态纯 Ar 光谱闭环。但 Phase 15 的扩展态只做了单点/短周期耦合验证，未逐项/联合纳入完整周期收敛与守恒审计；双群热电子能量边界使用简单分数拆分，无法保证求解过程中严格 `0 < E_hot < E_total`；检查点缺少完整模型/波形/配置/数据哈希/版本指纹；真实 Cu Case I 目标电流仍未解释 99.898% IR Ar 耗尽的物理机制；WP4 22/24 工况仍为数值失败且 Cu 无物理有效锚点；Phase 16B 工作台需要真实周期状态与动态扩展变量交接契约。

## 决策

1. **混合求解坐标与严格群界（WP3）**
   - 扩展态求解变换 `phase16a_hybrid_solver_state_transform`：正密度/能量使用对数坐标，Ar* 使用 `log(n_Ar* + 1e-6 m^-3)` 允许零边界，双群热电子能量使用两组分别对总电子热能和对气体内能的可逆 logistic 分数坐标（`TWO_GROUP_FRACTION_EPS=1e-12`），保证 `0 < E_hot < E_total` 严格成立且与原始状态互为可逆变换。
   - 求解器签名显式标记 `two_group_group_resolved_collision_rates=true`；群分辨碰撞速率按冷/热群密度加权得到有效速率，同时回写主反应网络与电子能量损失，不重复计总损失。
   - 保留对非法域（零热群、热群等于总能量、负 Ar* 等）的显式拒绝；不降低密度/Te 下限或加热系数。

2. **动态气体与 Ar* 完整周期集成与消融（WP1）**
   - 在 Al 锚点工况上依次求解 `base`、`gas`、`ar_star`、`two_group`、`gas_ar_star`、`all` 六种配置；每种配置记录模型/配置指纹、逐周期状态变化、闭合残差、脉冲能量不平衡、稀化度、气体温度、Ar* 密度、Penning/逐级电离源、双群温度与群平均速率比。
   - 完整周期守恒用独立 0.25 µs 密集网格积分实际气体能量源项，与全周期气体内能变化对账；不接受仅由 `gas_energy_balance_residual=0` 构造恒等式代替独立账本。门禁以非相消标度（绝对分量积分与气体总内能库存）归一化残差并保持 1e-5 阈值；净变化归一化比值因周期状态下近相消仅作为诊断保留，不放宽阈值。
   - 热启动仅在同靶材、同模型、状态名/维度兼容且来自本阶段当前配置链的状态时使用；不跨靶材/模型混用热启动。

3. **真实 Cu Case I 目标电流耗尽诊断（WP2）**
   - 使用本地受限 digitized 波形与 resolved-Cu 低 Te 截面扩展模型，从已验证目标状态积分完整周期，显式记录 IR/bulk 氩密度、靶通量、自溅射份额、有效溅射产额、金属离子份额、Bohm 供给电流、回流/交换项与余辉恢复。
   - 守恒口径必须按液体库/库存归一化：由于 IR/bulk 大库存项积分相消，净变化相对误差单独作为诊断保留，闭合门禁采用库存归一化后的全周期粒子/能量残差；不得以改变门禁阈值或调参掩盖异常。
   - 结论限定在模型范围（`published_fit_scope=false`、`device_validation_eligible=false`）；低 Te 扩展与有效参数不冒充 evaluated 数据或器件验证。

4. **检查点内容寻址指纹（WP5）**
   - 新模块 `pvdplasmatwin.discharge.checkpoint` 定义 `pvdplasmatwin_checkpoint_fingerprint 1.0.0`，覆盖包版本、PlasmaState schema 版本、模型类、状态名/维度、扩展态切片、全部 `IrmParameters`、波形数组哈希与元数据、靶参数、Ar/Cu/低 Te 数据集 manifest 哈希与文件实际字节哈希、模型内部系数元数据、求解变换签名及扩展角色元数据。
   - 连续延拓 checkpoint 升级为 `pvdplasmatwin_continuation_checkpoint 0.2.0`；Phase 15 WP4 检查点升级为 `pvdplasmatwin_operating_domain_checkpoint 0.2.0`；Phase 16A WP4 扫描检查点使用 `pvdplasmatwin_phase16a_operating_checkpoint 0.2.0`。旧版/无指纹/摘要不符/任意字段或数据字节不匹配的检查点一律拒绝，不作为已收敛结果复用。
   - 文件实际字节哈希路径解析兼容 Windows 反斜杠相对路径；检查点状态校验允许 Ar* 零值但其余状态严格为正且有限；收敛门禁记录迭代周期变化与最终密集分辨周期变化，后者保留为一致性与回退检查。

5. **扩展扫参与 Cu 锚点证据（WP4）**
   - 36 组 `Al/Cu × p{0.5,1,2} Pa × V{-600,-700} V × I{1,2,5} A` 工况，按距中心工况距离排序；热启动池按靶材分离并校验状态名/维度/模型兼容性；检查点写盘前按 `pvdplasmatwin_phase16a_operating_checkpoint 0.2.0` 校验，失败保留密集失败分量证据与显式分类。
   - 数值收敛、速率有效域与放电维持三轴分列；物理有效锚点需同时满足数值收敛与 `stable_maintained`，Cu 锚点若处于速率有效域外则只列数值可靠，不冒充物理有效。

6. **数据分层补充（WP6）**
   - 公开可再分发理论层：Ar* BEB 逐级电离截面数据集经 Maxwell 积分的速率表（`source_class=theoretical`，显式适用域与哈希），不冒充 evaluated/实验数据。
   - 本地受限层：Cu 高激发态能级方案/跃迁清单与 Al ADF04 本地资产清单仅在 gitignored `data_local/phase16a/` 记录，公开仓库仅保留摘要/哈希/阻塞状态；缺失的 evaluated Ar* 猝灭/逐级/Penning、Cu 高能级完整速率与 Al 分辨网络继续显式 BLOCKED。

7. **B 线交接契约（WP7）**
   - `pvdplasmatwin.discharge.state_handoff` 生成只读协商产物 `pvdplasmatwin_phase16a_periodic_state_handoff 0.1.0`，包含周期时间网格、完整状态、扩展切片、分区动态气体密度/温度/内能/能量残差、Ar* 有效池密度、双群冷热电子密度/温度/能量、派生物种总量与 resolved-Cu 能级布居（仅显式 Cu 能级）、闭合/可信度指标、语义守卫与完整模型指纹。
   - 与 B 线 `PlasmaState v0.2 additive fields (read-only negotiation)` 字段语义只读对齐；`Ar*` 永不写入 `level_populations_m3`；`device_validation_eligible=false`、published-fit 全周期范围不声称、本分支 `PlasmaState v0.1` schema 不变；不修改 B 线工作台 UI、不修改 ArSpecTwin、不引入跨项目运行期依赖。

## 后果

- 正向：动态气体与 Ar* / Penning 可在完整周期求解中联合启用并通过独立能量账本、粒子/能量闭合和消融对照；双群热电子边界严格有界且群分辨速率进入主网络；检查点可证明与当前模型/波形/配置/数据一致；Cu 目标电流耗尽获得定量归因；WP4 扩展至 36 组并给出 Cu 锚点或精确失败证据；B 线获得可验证的只读交接产物。
- 负向/未闭合：动态气体/Ar* 猝灭/逐级/Penning/双群群间交换参数仍为显式未标定有效假设；evaluated Ar* 与 Cu 高能级/Al 分辨数据缺口仍 BLOCKED；严格 published-fit 全周期可信仍未建立；器件级验证保持 BLOCKED；本阶段不修改 B 线应用界面、不合并 PR。
