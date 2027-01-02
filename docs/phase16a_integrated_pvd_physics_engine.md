# Phase 16A：集成 PVD 物理引擎（完整周期扩展耦合、真实 Cu Case I 耗尽诊断、双群群分辨速率、扩展扫参与 B 线交接）

更新：2027-01-02。分支：`feat/phase16a-physics`（基线 `3a0c5f0`，独立 Git worktree）。范围：WP1 动态中性气体与 Ar*/Penning 完整周期集成与消融，WP2 完整目标电流 Cu Case I 99.898% Ar 耗尽定量诊断，WP3 双群电子热能严格边界与群分辨速率回写主网络，WP4 扩展 36 工况扫描/兼容热启动/检查点与 Cu 锚点，WP5 内容寻址检查点指纹，WP6 Ar*/Cu 高能级/Al 分辨数据分层补充与阻塞边界，WP7 B 线周期状态与动态扩展变量只读交接。遵守数据许可与守恒纪律；不修改 B 线工作台 UI、不修改 ArSpecTwin、不引入运行期依赖；不降低密度/Te 下限、加热系数或门禁；`PlasmaState v0.1` schema 不变；器件级验证保持 BLOCKED。

## 1. WP3 双群电子热能边界、群分辨碰撞速率与主反应网络反馈

- **混合求解坐标（`phase16a_hybrid_solver_state_transform 1.0.0`）**：基态/扩展正状态仍用对数坐标；Ar* 用 `log(n_Ar* + 1e-6 m^-3)` 允许物理零边界；每区热电子能量不再直接作为自由正变量，而是对总电子热能（IR 分量 4、bulk 分量 9）使用可逆 logistic 分数
  `z_hot = log(frac/(1-frac))`，`frac = clip(E_hot/E_total, eps, 1-eps)`，`eps=1e-12`。
  解码严格保证 `0 < E_hot < E_total`，死区外不存在越界/负热群状态；解析导数 `dz_hot = (f_hot - frac*f_total)/(E_total*frac*(1-frac))` 与链式变换一致。非法物理状态（零/满热群、负 Ar*、负热群）仍在 `_unpack` 显式拒绝而不是静默裁剪。
- **严格边界修复**：此前的简单分数拆分在刚性求解器试探步中可能给出等于总量或非正热群；Phase 16A 由坐标构造保证边界严格成立，求解器签名显式记录 `two_group_logistic_fraction=true` 与 `two_group_group_resolved_collision_rates=true`。
- **群分辨碰撞速率与主网络反馈**：按密度份额 `f_h=n_h/n_e` 拆分为冷/热群密度 `n_c=(1-f_h)n_e`、`n_h=f_h n_e`，由群能量得到 `T_e,h/c`，分别对速率数据集求值；回写主反应网络的有效速率
  `k_eff = (n_c k_c + n_h k_h) / n_e`（Ar 弹性/电离/激发、金属电离/激发及 resolved Cu 过程均使用该有效速率），源项与电子能量损失按同一 `k_eff` 计算，避免重复计数；诊断记录冷热温度、热损失份额、群间交换、跨区热群输运、`group_averaged_rate_ratio_ir/bulk` 与 `group_averaged_to_hot_rate_ratio_ir`。跨区热群输运在 IR 热方程中为 `-p_ex_hot_ir`、在 bulk 热方程中为 `+p_ex_hot_b`（`p_ex_hot_b = (V_ir/V_bulk) p_ex_hot_ir`），体积加权净交换为零；集总金属能损按冷/热群分别求值并求和（与热群损失份额一致）；速率有效性检查同时覆盖平均温度与启用双群时的冷/热群全部温度（求解器 published-fit 有效性标志同样检查群温度）。当冷热温度退化相等时，群分辨模型精确退化为单群（用于守恒回归测试）。
- 所有双群分数/群间交换频率/群参数仍为显式未标定有效模型假设，不冒充 EEDF 自洽动力学。

## 2. WP1 动态中性气体与 Ar*/Penning 完整周期集成与消融

- 基线/扩展全部在本地受限真实 Al 锚点（`Al_p0.5_V600_I2` 同源本地资产；IrmParameters 显式有效耦合参数）上求解完整周期；六种配置 `base`、`gas`、`ar_star`、`two_group`、`gas_ar_star`、`all` 逐项与联合启用，全部使用同一套 BDF 容差与闭合门禁（|周期对数状态变化| ≤1e-4、闭合/脉冲能量不平衡 ≤1e-5），不因扩展态放宽容差。
- 动态气体能量账本：除实现内恒等式 `gas_energy_balance_residual_*` 外，验证脚本在 4001 区间 0.25 µs 密集网格上积分全部显式气体能量源项（弹性加热、溅射风热化、储气补充、压力交换、稀化输运、反应转换、壁损失），与第一/末状态气体内能变化独立对账；IR/bulk 交换严格按流向选择上游给体温度。由于周期状态下气体内能净变化很小而各分量积分近相消（净变化约 2.7e-6 J、绝对分量积分约 5.5e-4 J、气体总内能库存约 2.9e-2 J，绝对残差 2.2e-10–3.5e-9 J），门禁按非相消标度 `max(绝对分量积分, 气体总内能库存)`（本次由库存主导）归一化残差：`gas`/`gas_ar_star`/`all` 分别为 4.92e-8/7.54e-9/1.18e-7，保持阈值 1e-5；净变化归一化比值 5.10e-4/8.11e-5/1.28e-3 因近相消仅作为数值对账诊断保留，不通过放宽容差掩盖残差。
- Ar* 池：电子激发源、有效猝灭、壁损失、逐级电离与在线 Penning（消耗金属中性并产生金属离子/电子源）均显式记录峰值与全周期行为，同时保持 Ar 核/金属核/电子/电子能量闭合。
- 热启动仅在同靶材、同模型、状态名/维度兼容且来自当前阶段已验证状态链时映射；每配置模型/参数/数据指纹写入结果。消融对照给出相对 `base` 的关键可观测量变化（Te、ne、耗尽、Bohm 供给、金属离子份额、自溅射份额、吸收加热能等）。
- 周期求解门禁以迭代末周期 `last_iteration_max_log_state_change` 判定（求解器收敛判据），同时保留更紧最终密集分辨周期变化 `final_resolved_max_log_state_change` 为诊断与一致性回退界（≤10×容差）；二者均写入结果，不回退或重标未收敛结果。

## 3. WP2 完整目标电流 Cu Case I 与 99.898% Ar 耗尽诊断

- 模型为本地受限真实 Cu Case I：数字化周期波形（560 Hz、1/560 s）、`metal_level_model="resolved_cu"`、`low_te_collision_model="cross_section_extension"`、本地 `cu_real` 数据集、目标电流缩放 1.0、目标状态取自本地已验证严格目标状态（`data_local/phase15/case1_target_state.npy`）。不修改任何参数/阈值来规避异常。
- 验证脚本从目标状态积分完整周期（状态+累积器等价的预算系统，BDF 严格容差），输出全周期/峰值/峰值后/余辉分段的 IR/bulk 氩密度、靶 Ar+/Cu+ 通量、自溅射份额、有效溅射产额、金属离子份额、Bohm 供给电流、有效电流、电子/气体温度及回流/压力交换/储气补充粒子流。
- 守恒口径：全局与分区账本按储库库存归一化（因为 IR/bulk 大库存项积分相消，净变化本身很小）；同时保留净变化相对误差作为诊断。闭合门禁使用库存归一化残差 ≤1e-5，不降低阈值。
- 诊断结论（详见验证报告）：99.898% IR Ar 耗尽来自强自溅射靶通量驱动的 IR 局部稀化/压力交换再分配周期，并伴随余辉阶段 bulk 回流恢复；全周期全局 Ar 变化与 bulk 储气补充闭合。`published_fit_scope=false`、`device_validation_eligible=false`；低 Te 扩展模型范围不冒充 evaluated 数据或器件验证。

## 4. WP4 扩展 36 工况扫描、兼容热启动与 Cu 锚点

- 36 组 `Al/Cu × p{0.5,1,2} Pa × V{-600,-700} V × I{1,2,5} A`，周期 1 ms、脉宽 80 µs、上升/下降 5 µs、延迟 2 µs、`n_uniform=31`；Al 使用本地真实 Ar/Al 数据；Cu 使用与 reduced/lumped 模型兼容的本地 Cu 数据（非 resolved_cu Case I 模型）；所有模型与参数记录在案。
- 按距中心工况 `(p=1.0 Pa, V=-600 V, I=2 A)` 归一化距离排序；每个靶材独立热启动池，仅当来源模型状态名/维度/靶材匹配才映射状态，其余用初始猜测并显式记录 `warm_start_from`。
- 检查点 schema `pvdplasmatwin_phase16a_operating_checkpoint 0.2.0`（行 schema `1.0.0`），写入完整内容寻址指纹（模型/参数/波形/靶/数据字节/版本/求解变换/角色）；读取与写盘均严格校验 schema/version/收敛标记/指纹/状态名与维度/有限与正性（Ar* 可为零）/收敛指标（依配置容差与最终分辨界），拒绝陈旧、篡改或版本不符的结果。检查点仅保存在 gitignored `data_local/phase16a/wp4_checkpoints/`。
- 失败保留密集失败分量证据（非有限/负值/事件/峰值分量与最后有限状态字段）；分类继续沿用数值收敛/速率有效域/放电维持三轴分离；物理有效可靠锚点要求数值收敛且 `stable_maintained`，Cu 有效域外锚点单列数值可靠，不伪造有效域内 Cu 锚点。
- 实际运行结果（完整本地模式）：36 组全部执行，33 完成（Al 16 组 `stable_maintained` + 2 组数值失败；Cu 17 组完成且全部 `out_of_validity_domain` + 1 组数值失败），3 组数值失败均保留明确 error/失败周期；`cu_valid_stable_maintained_anchor_ids=[]`。17 组完成 Cu 全部保留密集主相位证据：bulk 最低 Te 0.3128–0.3683 eV（低于 Cu 有效域下限 1 eV）、低于 1 eV 时间占比 4.97%–10.26%（3.50–7.50 µs）、有效域内占比 0.8907–0.9437；峰值 ne 1.876e18–4.121e18 m⁻³、峰值耗尽 0.645–0.988、有效电流 1.000–2.457 A、Bohm 供给 1.214–2.457 A、active 供流不足比例 0.0026–0.7818。跨靶热启动 0，阈值/参数未调整。

## 5. WP5 检查点完整指纹

- 模块 `pvdplasmatwin.discharge.checkpoint`：`pvdplasmatwin_checkpoint_fingerprint 1.0.0`，涵盖包版本、PlasmaState schema、模型类、状态名/维度、扩展切片、全部 `IrmParameters`、波形周期/采样/数组 SHA-256/元数据、靶参数、Ar/Cu/低 Te 数据集 manifest 与实际数据文件字节 SHA-256、模型内部能量损失/辐射/低温混合元数据、求解变换签名与角色额外字段。
- 集成：连续延拓 checkpoint `pvdplasmatwin_continuation_checkpoint 0.2.0`、Phase 15 WP4 检查点 `pvdplasmatwin_operating_domain_checkpoint 0.2.0`、Phase 16A WP4 检查点 `pvdplasmatwin_phase16a_operating_checkpoint 0.2.0`；旧版/缺失指纹/摘要不符/任一字段或数据字节不匹配一律拒绝。
- 兼容 Windows 反斜杠相对数据路径的实际字节哈希解析；验证脚本审计确定性摘要、参数/扩展开关/波形/额外元数据敏感性、实际文件字节变化敏感性、legacy/tampered/stale 拒绝。

## 6. WP6 数据分层补充与阻塞边界

- **理论层（公开可再分发）**：Ali & Stone (2008) BEB Ar(3P2) 逐级电离截面数据集（`source_class=theoretical`、`redistributable=true`、适用域 Te 0.05–5 eV），通过 Maxwell 积分生成速率表 `results/phase16a/tables/wp6_ar_star_beb_maxwellian_rates.csv`，显式标注非 evaluated/实验数据；不生成 Ar* 猝灭速率。
- **本地 evaluated/能级方案层（受限，不入公开仓库）**：Bogaerts 1998 Table 1 Cu 有效能级 6–8 能级方案（仅能量/权重，无跃迁速率）；OPEN-ADAS Al I ADF04 本地资产 14 束缚能级/24 基态项跃迁清单与哈希核对；本地清单写入 `data_local/phase16a/data_supplement/`，公开结果仅记录摘要与阻塞状态。
- **仍 BLOCKED 的缺口**：evaluated Ar* 猝灭/逐级/Penning 截面或速率、Cu 高激发态完整跃迁速率、Al 分辨能级网络尚无本地许可机器可读数据；不伪造速率/来源，生产模型保持显式有效/未标定参数。

## 7. WP7 B 线周期状态与动态扩展变量交接

- 新模块 `pvdplasmatwin.discharge.state_handoff` 生成 schema `pvdplasmatwin_phase16a_periodic_state_handoff 0.1.0`：来源与语义守卫、完整周期时间网格与全部状态、扩展切片、IR/bulk 动态气体密度/温度/内能/能量残差、Ar* 有效池密度、冷热双群电子密度/温度/能量、派生物种总量、resolved-Cu 能级布居（仅显式 Cu 能级）、闭合/可信度指标、完整模型指纹与 SHA-256。
- 与 B 线 `PlasmaState v0.2 additive fields (read-only negotiation)` 字段名语义只读对齐（`gas_density_m3`、`gas_temperature_K`、`ar_star_density_m3`、`electron_groups` 等）；`Ar*` 永不进入 `level_populations_m3`；`device_validation_eligible=false`、published-fit 全周期范围不声称、本分支 v0.1 schema 不变；不修改 B 线 `app/unified_workbench.py`，不修改 ArSpecTwin，无运行期依赖。协商说明见 [docs/interop/phase16a_b_line_handoff.md](interop/phase16a_b_line_handoff.md)。
