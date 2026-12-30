# PVDStateLab v0.1.0 归档（只读）

本目录是原 **PVDStateLab** 项目的完整快照，随仓库改名保留，供历史查阅与 Phase 4 迁移参考。

- 归档标签：`pvdstatelab-v0.1.0`
- 原项目内容：零维动态 Berg 反应溅射模型、稳态/动态/迟滞扫描、合成数据有界最小二乘反演、灵敏度/相关性/轮廓似然可辨识性、Streamlit 四工作区界面、35 项 pytest、科学验证图表与报告。
- 原验证与报告：见 [pvdstatelab/results/report.md](pvdstatelab/results/report.md)、[pvdstatelab/docs/validation.md](pvdstatelab/docs/validation.md)、[pvdstatelab/README.md](pvdstatelab/README.md)。

## 使用约定

1. **不参与新主线**：根目录 `pyproject.toml` 只打包 `src/pvdplasmatwin`；新代码、测试、CI 不得 import `legacy/` 或 `pvdstatelab`。
2. **不在此处新增功能**：除非任务明确要求维护归档，否则不要修改 `legacy/pvdstatelab/`。
3. **Phase 4 迁移**：Berg 表面模型将在 Phase 4 重新迁入 `src/pvdplasmatwin/surface/`，以通用离子通量/能量/气体密度输入替代原常数离子通量，并保留原守恒/折叠/反演测试作为回归参考。

## 单独复算归档（可选）

```bash
cd legacy/pvdstatelab
python -m venv .venv
.venv/Scripts/python.exe -m pip install -e ".[dev]"      # Linux/macOS: .venv/bin/python
.venv/Scripts/python.exe -m pytest -q
.venv/Scripts/python.exe scripts/run_validation.py
```

归档使用独立虚拟环境；不要把它装进 `PVDPlasmaTwin` 的主环境以免包名混淆。
