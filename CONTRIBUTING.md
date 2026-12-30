# 贡献指南（人类与 Agent）

感谢参与 PVDPlasmaTwin。开始前请先阅读：

1. [AGENTS.md](AGENTS.md) — 多 Agent/开发者共同遵守的工程与物理红线
2. [docs/architecture.md](docs/architecture.md)
3. [docs/roadmap.md](docs/roadmap.md) 与 [docs/plasma_state_contract.md](docs/plasma_state_contract.md)

## 开发环境

```bash
python -m venv .venv
.venv/Scripts/python.exe -m pip install --upgrade pip      # Linux/macOS 用 .venv/bin/python
.venv/Scripts/python.exe -m pip install -e ".[dev]"
.venv/Scripts/python.exe -m pytest -q
```

Windows 下 `.venv/Scripts/python.exe` 可替换为 PowerShell 的 `.\.venv\Scripts\python.exe`；Linux/macOS 用 `.venv/bin/python`。

## 分支与提交

- 从 `main` 建分支：`feat/<phase>-<topic>`、`fix/<topic>`、`docs/<topic>`、`chore/<topic>`。
- 一个 PR/合并请求只做一个可验收纵切；不要混入无关格式化或重构。
- 提交信息建议采用 `feat:`、`fix:`、`docs:`、`test:`、`chore:` 前缀；说明“为什么”和阶段范围。
- 只暂存自己修改的文件；不要提交 `.venv/`、缓存、`data_local/`、密钥或受限原始数据；不要 force-push 或改写已发布历史。
- 默认不直接推送共享主分支；按任务/分支提交，经负责人合并。

## 代码与物理约定

- 统一 SI；eV（电子温度/平均能量/EEDF）与 K（气体温度）是显式例外。每个函数/字段在文档中写明单位。
- 规范物种 ID 只来自 `state/species.py`；`Ar*` 是有效集总池，不得当作光谱能级。
- 物理模型代码不得依赖 Streamlit；核心应可通过 CLI/脚本独立运行。
- 新增参数/速率/截面必须有来源、版本、适用域、许可与（必要时）哈希；区分 synthetic/literature/experimental。
- 不伪造材料常数、文献结果或实验验证结论。
- 新增模型/求解器需提供：方程与假设、粒子/能量守恒检查、稳态–瞬态一致性、求解器容差/步长敏感性、至少一个独立工况验证。

## 接口契约变更

`src/pvdplasmatwin/state/` 是共享契约。修改它时：

1. 先开 ADR（`docs/decisions/ADR-XXXX-*.md`）；
2. 更新 `docs/plasma_state_contract.md` 并递增 `SCHEMA_VERSION`（语义化版本）；
3. 保留旧 manifest 的迁移路径或明确不兼容说明；
4. 增加契约测试（往返、拒绝坏输入、形状/单位检查）。

## 数据治理

- 公开仓库只允许：manifest、元数据、可再分发的小表、明确标记的 synthetic 数据、本地摄取/校验脚本。
- 受限数据（如 LXCat Puech/NGFSRDW、McElroy、OPEN-ADAS）只放本地 `data_local/`，不得提交；提交前检查 `git status` 与 `git diff --cached`。
- 详见 [docs/data_provenance.md](docs/data_provenance.md)。

## PR 检查清单

使用 [.github/pull_request_template.md](.github/pull_request_template.md)，重点包括：

- [ ] 阶段与范围明确；未越级实现后续阶段
- [ ] 未引入 ArSpecTwin 运行期依赖
- [ ] 未修改 `legacy/` 或已明确说明
- [ ] `python -m pytest -q` 实际通过并贴出结果
- [ ] 契约/模型/数据文档同步更新
- [ ] 无密钥、受限数据、本机绝对路径

## 发布与标签

- 阶段收口时由负责人创建语义化标签（如 `v0.1.0`、`v0.2.0`）。
- 旧项目快照标签：`pvdstatelab-v0.1.0`。
- 发布说明需列出：新增能力、实际验证数值、已知局限、未覆盖工况。

## 许可

仓库许可证尚未声明；在负责人确定前，默认仅限项目内部协作使用。第三方数据/代码许可独立适用。
