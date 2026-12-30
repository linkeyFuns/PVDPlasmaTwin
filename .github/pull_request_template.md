## 变更内容 / What

<!-- 说明改了什么、为什么改。一个 PR 只做一个可验收纵切。 -->

## 阶段与范围 / Phase & scope

- 所属阶段（Phase 0–5）：
- 是否改变 `PlasmaState` 契约：是 / 否
- 若改变契约：`schema_version` 与 ADR 编号：

## 自检清单 / Checklist

- [ ] 未引入 ArSpecTwin 运行期依赖（Phase 1 独立开发约定）
- [ ] 未修改 `legacy/`（除非任务明确要求）
- [ ] 共享文件（`state/`、`AGENTS.md`、`pyproject.toml`、路线图/架构文档）改动范围已在 PR 中说明
- [ ] 新增/修改了对应测试，且本地 `python -m pytest -q` 通过
- [ ] 更新了相关文档（模型方程、单位、参数来源、验证证据）
- [ ] 没有提交 `.venv`、缓存、密钥、受限原始数据或本机绝对路径

## 验证证据 / Evidence

<!-- 贴出实际命令与关键数值；不能只写“已测试”。 -->

```text
python -m pytest -q
...
```

## 物理与数据边界 / Physics & data boundary

- 数据/参数来源与许可：
- 合成 / 文献 / 实验数据标记：
- 已知局限、未闭合项、未覆盖工况：
