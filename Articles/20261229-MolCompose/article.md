# JCIM | MolCompose：面向蛋白质界面分析的 ChimeraX 插件

**题目**：MolCompose：面向蛋白质界面可组合分析的 Agent-Ready UCSF ChimeraX 插件（*MolCompose: An Agent-Ready UCSF ChimeraX Plug-In for Composable Analysis of Protein Interfaces*）
**期刊**：Journal of Chemical Information and Modeling，2026
**发表时间**：2026 年 12 月 28 日（在线发表）
**作者信息**：第一作者 Jiajun Li（China Agricultural University）；通讯作者 Wenyu Shi、Zhuocheng Hou、Ziding Zhang（China Agricultural University）
**DOI**：10.1021/acs.jcim.6c03759（PMID：43244440）
**代码**：https://github.com/ChiaChunL/MolCompose

深度学习方法加速了蛋白质结构预测与分子设计，生物信息学分析的瓶颈因此从生成蛋白质复合物模型转向解释其界面、评估相互作用可靠性以及为功能相关的候选排序[1]。MolCompose 是一个轻量的 UCSF ChimeraX[2] 插件，把界面的几何、化学、能量、动力学与预测置信度组织在同一个残基框架中，并通过图形面板、可记录的 ChimeraX 命令以及由 MCP/skill 引导的大语言模型 agent 提供同一套分析层[1]。该插件以 BSD-3-Clause 许可证开源，代码公开于 GitHub 仓库[1][3]。

## 1. 分析内容与残基框架

MolCompose 的分析对象包括已解析结构与预测复合物：官方文档说明预测置信度可在 AlphaFold 3 模型上显示，导入的数值则对应各自的结构[3]。界面分析包括界面残基、埋藏表面积（buried surface area）与化学相互作用；默认接触判据为跨链非氢原子对距离在 4.5 Å 以内，可通过命令调整判据与参数[3]。能量与置信度方面提供 PRODIGY 亲和力估计、预测置信度与基于参考结构的 DockQ；动力学与外部证据方面可导入 Pythia-PPI 的 $\Delta\Delta G$、MM/PBSA 或 MM/GBSA 贡献以及 RMSF[3]。

上述界面几何、化学、能量、动力学与预测置信度信息在同一个残基框架下组织，便于在残基层面查看与比较[1]。可视化与导出包括残基标签、基于指标的着色与图像导出；官方示例按界面成员关系、埋藏面积、预测置信度、$\Delta\Delta G$、MM/PBSA 与 RMSF 对 barnase–barstar 界面进行残基级着色[3]。无法计算或无法映射的指标保持为不可用状态[3]。

## 2. 三种使用入口

图形面板是交互式入口：在 ChimeraX 的 Interface 标签中选择链并执行界面表征，查看结果，选择 Compose 中的样式，再通过 Export 导出图像[3]。同一分析也可通过 ChimeraX 命令执行，例如 `molcompose characterise A D distance 4.5`；已解析的命令记录在 ChimeraX 日志中[3]。

Agent 入口通过 `molcompose-mcp` 提供 MCP 服务，由大语言模型 agent 调用同一套分析层；官方文档列出七个 MCP 工具：`open_structure`、`inspect_session`、`analyse_interface`、`compose_figure`、`render_preview`、`export_artifact` 与 `load_external_evidence`；ChimeraX 的 Agent 标签可选择已安装并登录的 Codex 或 Claude Code CLI[3]。

## 3. 安装与获取

在 ChimeraX 中通过 Tools → More Tools… 安装，或执行 `toolshed install ChimeraX_MolCompose`；重启 ChimeraX 后从 Tools → Structure Analysis → MolCompose 打开[3]。Agent 桥接在终端执行 `python -m pip install --upgrade molcompose-mcp`；独立的 MCP 进程需要 Python 3.11 或更高版本[3]。安装说明对应插件 0.1.4 与 MCP 0.1.2，测试环境为 macOS 与 ChimeraX 1.12；插件要求 ChimeraX 1.12 及以上[3]。

代码采用 BSD-3-Clause 许可证；示例数据、回放脚本与完整示例数据集归档于 Zenodo DOI 10.5281/zenodo.22047283[3]。示例包括 1BRS 的 barnase–barstar 演示，以及 Der f 7–binder2 手稿案例；后者包含设计与 9HAE 参考结构、AlphaFold 3 输入与预测、Pythia-PPI 结果、MD 分析参数与结果、数值源表与回放脚本[3]。回放脚本从存储的输入与结果复现 MolCompose 分析，不重新运行 AlphaFold 3 或 MD 模拟[3]。

## 参考资料

[1] Li J, Zhang S, Yin Z, Shi W, Hou Z, Zhang Z. MolCompose: An Agent-Ready UCSF ChimeraX Plug-In for Composable Analysis of Protein Interfaces. Journal of Chemical Information and Modeling, 2026. https://doi.org/10.1021/acs.jcim.6c03759

[2] Pettersen E F, Goddard T D, Huang C C, et al. UCSF ChimeraX: Structure visualization for researchers, educators, and developers. Protein Science, 2021, 30(1): 70-82. https://doi.org/10.1002/pro.3943

[3] MolCompose. GitHub. https://github.com/ChiaChunL/MolCompose

## Others

祝好~