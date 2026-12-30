# ADR-0002：PlasmaState v0.1 契约（JSON manifest + NPZ，统一形状与规范物种）

- 日期：2026-12-30
- 状态：已接受

## 背景

项目内此前没有统一等离子体状态对象；不同模型容易各自定义 ne/Te、物种名、单位与时间轴，导致后续表面模型、反演和跨项目协作产生口径冲突。ArSpecTwin 现有字段命名也不统一（`te_eV` vs `electron_temperature_eV`，`Ar I` vs `ArI`），因此新项目必须先冻结自己的状态契约。

## 决策

1. 定义 `PlasmaState v0.1`：
   - JSON manifest（元数据、zones、字段目录、来源/适用域）+ NPZ 数组（`allow_pickle=False`）。
   - 随时间/分区变化的数组统一形状 `(n_times, n_zones)`；稳态为 `(1,1)`。
   - 单位：SI 为主；电子温度/平均能量/EEDF 能量用 eV，气体温度用 K。
2. 规范物种注册表：`Ar, Ar+, Ar*, Al, Al+, Cu, Cu+`；内部只用规范 ID，别名仅限导入/导出边界。
3. `Ar*` 标记为 `effective_lumped=true`，定位为全局模型有效池，不得作为光谱能级传给 CR/光谱模块。
4. EEDF：`energy_eV` 严格递增非负；`probability_per_eV` 满足梯形积分等于 1（容差 1e-6），不静默重归一化；Maxwell 构造为 `maxwellian_eedf(Te)`。
5. `mode` 取 `A/B/C/unspecified`；携带 `applicability`、`provenance`、可选 `uncertainty` 与电学字段（电压/电流/吸收功率）。
6. 契约变更必须更新 `docs/plasma_state_contract.md`、递增 `SCHEMA_VERSION`、写 ADR 并更新契约测试。

## 影响

- `state/` 成为只依赖 numpy 的共享叶子模块；`discharge/` 通过它输出结果，`app/` 和未来 `inference/` 只读/写出该状态。
- 当前每个状态只容纳一个 EEDF；Phase 3 若需逐时间/逐分区 EEDF，需要 schema 升版。
- 当前不定义 ArSpecTwin 适配器；未来导出映射另立任务。
