# GateWizard：膜蛋白分子动力学模拟的自动化准备与分析工具

膜蛋白的分子动力学（molecular dynamics, MD）模拟需要系统性的结构准备，并协调多个计算工具；这类工作流往往耗时且难以复现。GateWizard 是一个开源的 Python 库与跨平台桌面应用，覆盖膜蛋白系统的准备、平衡与分析。它整合了结构准备、膜蛋白嵌入、体系搭建、输入生成、计算执行与监控、结构分析等环节常用的一系列工具：桌面界面提供完整的分子可视化环境供交互使用，Python API 则用于接入自动化流程。GateWizard 基于 AMBER 力场生成完全参数化的体系，支持 NAMD、GROMACS、AMBER 与 OpenMM 四个引擎，并提供面向 NVT、NPT、NPAT 与 NPγT 集合的预配置多阶段平衡协议；作者报告这些协议在一个 STP 型膜转运蛋白上跨四个引擎完成了校准与测试。

## 1. 背景与工具定位

- 膜蛋白 MD 模拟的准备工作包括结构清理、质子化处理、膜嵌入与体系搭建等步骤，通常需要串联多个工具，导致流程耗时、难以复现。
- GateWizard 的定位是把这些环节整合到一个开源工具中，同时提供图形界面与可编程接口：图形界面面向交互式操作，Python API 面向自动化管线。
- 作者报告，GateWizard 的平衡协议在一个 STP 型膜转运蛋白上跨 NAMD、GROMACS、AMBER 与 OpenMM 四个引擎进行了校准与测试，结果展示了效率与可复现性。

## 2. 功能模块

- 结构准备：清理结构；基于 PROPKA 计算 pKa；处理质子化状态；加封末端（termini capping）。
- 膜构建：定向蛋白、填充脂质与溶剂、进行 Amber 参数化；仓库文档提供可用脂质目录。
- 体系搭建：生成完全参数化的膜蛋白体系；支持 AMBER 蛋白力场（如 ff14SB、ff19SB）以及常见的水与脂质组合。
- 平衡设置：为四个计算引擎生成平衡输入，并提供 NVT、NPT、NPAT 与 NPγT 的预配置多阶段协议。
- 分析：轨迹指标计算、结构分析与绘图辅助函数。
- 两个仓库的分工：`gatewizard` 是 Python 库（API），`gatewizard-gui` 是桌面应用；桌面应用通过 pip 安装该库。

## 3. 支持的引擎与平衡协议

- 四个引擎：NAMD、GROMACS、AMBER、OpenMM。
- 四个集合：NVT、NPT、NPAT、NPγT；作者说明这些多阶段平衡协议为预配置，并在 STP 型膜转运蛋白上跨四个引擎完成校准与测试。
- 力场：体系基于 AMBER 力场生成；官方仓库列出 AMBER 蛋白模型（如 ff14SB、ff19SB）与常见水、脂质设置。

## 4. 安装与获取

- 安装（Linux 或带 NVIDIA 驱动的 WSL）：创建 conda 环境，安装 `python`、`sqlite`、`ambertools=26`、`parmed=4.3.0`、`openmm`、`cudatoolkit`、`gromacs`，再通过 conda-forge/bioconda 安装 `reduce`，最后执行 `pip install "gatewizard[full]"`；macOS 上不安装 `cudatoolkit`。
- 仅安装库时可执行 `pip install gatewizard`；`[full]` 额外包含膜构建与 OpenMM 相关依赖；AmberTools、`reduce` 与 GROMACS 由 conda 提供。
- 桌面应用：`gatewizard-gui` 通过 pip 安装该库；图形界面用于交互式操作，API 用于自动化流程。
- 代码与文档：库仓库 https://github.com/maurobedoya/gatewizard，桌面应用仓库 https://github.com/franciscoadasme/gatewizard-gui，文档站 https://maurobedoya.github.io/gatewizard/；软件采用 MIT 许可证。
- 软件归档：Zenodo DOI 10.5281/zenodo.18264074；论文为 González-Villagra 等，*J. Chem. Inf. Model.*，2026，DOI 10.1021/acs.jcim.6c03857。
