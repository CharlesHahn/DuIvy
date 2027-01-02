# JCIM | GateWizard：膜蛋白分子动力学模拟的自动化准备与分析工具

**题目**：GateWizard：一个用于自动准备与分析膜蛋白分子动力学模拟的开源应用（*GateWizard: An Open-Source Application for Automated Preparation and Analysis of Membrane Protein Molecular Dynamics Simulations*）
**期刊**：Journal of Chemical Information and Modeling，2026
**发表时间**：2026 年 12 月 28 日（在线发表）
**作者信息**：第一作者 Constanza González-Villagra（Universidad de Talca，智利）；通讯作者 Janin Riedelsberger（Universidad de Talca）、Mauricio Bedoya（Universidad Católica del Maule）
**DOI**：10.1021/acs.jcim.6c03857（PMID：43245046）
**代码**：https://github.com/maurobedoya/gatewizard ｜ https://github.com/franciscoadasme/gatewizard-gui

膜蛋白的分子动力学（molecular dynamics, MD）模拟需要系统性的结构准备，并协调多个计算工具；这类工作流往往耗时且难以复现[1]。GateWizard 是一个开源的 Python 库与跨平台桌面应用，提供膜蛋白系统的准备、平衡与分析功能[1]。它整合了结构准备、膜蛋白嵌入、体系搭建、输入生成、计算执行与监控、结构分析等环节常用的一系列工具；图形界面提供完整的分子可视化环境供交互使用，Python API 则用于接入自动化流程[1]。GateWizard 基于 AMBER 力场生成完全参数化的体系，支持 NAMD、GROMACS、AMBER 与 OpenMM 四个引擎，并提供面向 NVT、NPT、NPAT 与 NPγT 集合的预配置多阶段平衡协议；作者报告这些协议在一个 STP 型膜转运蛋白上跨四个引擎完成了校准与测试，结果展示了效率与可复现性[1]。

## 1. 功能模块

GateWizard 的功能按膜蛋白 MD 的流程组织[2]。结构准备环节包括清理结构、基于 PROPKA 计算 pKa、处理质子化状态以及加封末端（termini capping）；膜构建环节包括定向蛋白、填充脂质与溶剂并进行 Amber 参数化；体系搭建环节生成完全参数化的膜蛋白体系；平衡设置环节为四个计算引擎生成平衡输入；分析环节提供轨迹指标计算、结构分析与绘图辅助函数[2]。力场方面，体系基于 AMBER 力场生成，官方仓库列出 AMBER 蛋白模型（如 ff14SB、ff19SB）与常见的水、脂质设置[1][2]。

GateWizard 的代码分为两个仓库：`gatewizard` 是 Python 库（API），`gatewizard-gui` 是桌面应用；桌面应用通过 pip 安装该库[2][3]。库仓库面向自动化流程与脚本调用，图形界面面向交互式操作，两者共享同一套库功能[2][3]。

## 2. 支持的引擎与平衡协议

GateWizard 支持 NAMD、GROMACS、AMBER 与 OpenMM 四个 MD 引擎[1]。平衡协议覆盖 NVT、NPT、NPAT 与 NPγT 四个集合；作者说明这些多阶段平衡协议为预配置，并在 STP 型膜转运蛋白上跨四个引擎完成校准与测试[1]。力场方面，体系基于 AMBER 力场生成；官方仓库列出 AMBER 蛋白模型（如 ff14SB、ff19SB）以及常见的水与脂质设置[1][2]。

## 3. 安装与获取

在 Linux 或带 NVIDIA 驱动的 WSL 上，官方文档给出的安装步骤为创建 conda 环境，安装 `python`、`sqlite`、`ambertools=26`、`parmed=4.3.0`、`openmm`、`cudatoolkit` 与 `gromacs`，再通过 conda-forge/bioconda 安装 `reduce`，最后执行 `pip install "gatewizard[full]"`；macOS 上不安装 `cudatoolkit`[2]。仅安装库时可执行 `pip install gatewizard`；`[full]` 额外包含膜构建与 OpenMM 相关依赖；AmberTools、`reduce` 与 GROMACS 由 conda 提供[2]。桌面应用 `gatewizard-gui` 通过 pip 安装该库[3]。

GateWizard 采用 MIT 许可证，代码与文档公开于两个 GitHub 仓库与文档站[2][3]。软件归档于 Zenodo DOI 10.5281/zenodo.18264074[2]。论文为 González-Villagra 等，*J. Chem. Inf. Model.*，2026，DOI 10.1021/acs.jcim.6c03857[1]。

## 参考资料

[1] González-Villagra C, Adasme-Carreño F, González-Reyes M F, Riedelsberger J, Bedoya M. GateWizard: An Open-Source Application for Automated Preparation and Analysis of Membrane Protein Molecular Dynamics Simulations. Journal of Chemical Information and Modeling, 2026. https://doi.org/10.1021/acs.jcim.6c03857

[2] GateWizard (API). GitHub. https://github.com/maurobedoya/gatewizard

[3] gatewizard-gui. GitHub. https://github.com/franciscoadasme/gatewizard-gui

## Others

祝好~