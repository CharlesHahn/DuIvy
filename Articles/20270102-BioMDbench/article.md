# JCIM | BioMDbench：以 SPONGE 为案例的生物分子模拟 LLM 智能体基准

**题目**：BioMDbench：以 SPONGE 为案例评估生物分子模拟中的大语言模型智能体（*BioMDbench: A Benchmark for Evaluating Large Language Model Agents in Biomolecular Simulation with SPONGE as a Case Study*）
**期刊**：*Journal of Chemical Information and Modeling*（J. Chem. Inf. Model.），2026 年；在线先发，卷期与页码尚未分配
**发表时间**：2026 年 12 月 31 日在线发表（2026 年 9 月 28 日收稿，2026 年 11 月 18 日接受）
**作者信息**：第一作者 Jinyuan Hu（北京大学化学与分子工程学院、北京星使智算科技有限公司、西湖大学化学系）；通讯作者 Zhenyu Chen（chemzyc@stu.pku.edu.cn；北京大学、北京星使智算科技有限公司、西湖大学）、Yijie Xia（yijiexia@pku.edu.cn；北京星使智算科技有限公司、西湖大学）、Yi Qin Gao（gaoyq@pku.edu.cn；北京大学、西湖大学）
**DOI**：10.1021/acs.jcim.6c03446（PMID：43262209）
**代码**：https://github.com/hjy-1001/BioMDbench（Apache-2.0）

## 摘要

大语言模型（LLM）正在从对话式助手快速演变为能够规划和执行科学工作流程的自主智能体。对这类智能体而言，分子动力学（MD）模拟是一个特别有价值但也颇具挑战性的领域，因为实际的 MD 任务需要长程决策、针对具体体系的建模、错误恢复、计算资源管理，以及具有科学依据的模拟后分析。为了定量评估 LLM 在 MD 中的能力，本文提出 BioMDbench，一个包含 96 个精选生物分子模拟任务的基准，其难度分数由专家偏好校准。BioMDbench 将 MD 工作流程分解为拓扑构建、计算环境装配、模拟执行和分析。它同时通过基于 LLM 的评委与确定性的硬编码检查来评估任务是否成功。

本文还提出 SPONGE Agent，一个基于 ADAM Tool Protocol（ATP）和 SPONGE 模拟引擎构建的、面向生物分子 MD 模拟的 LLM 智能体框架。SPONGE Agent 在可云端访问的高性能计算环境中，整合了规划、系统构建、模拟执行、轨迹分析、多模态结果检查、幻觉检测、错误恢复和人在回路干预。基准测试结果表明，由 Qwen3-Max 驱动的 SPONGE Agent 能够完成复杂的 MD 工作流程，包括涉及蛋白–配体结合稳定性分析和非标准残基的模拟。本文还在同样的 96 个任务上评估了 Codex，一个由 GPT-6.1 Sol 驱动的通用编码运行框架（harness）。

Codex 使用 SPONGE 和 GROMACS 时的总体成功率分别为 84.4% 和 74.0%，而由 Qwen3-Max 驱动的 SPONGE Agent 为 59.4%；在中等至高等难度任务上提升最大。本文对失败任务的分析显示，端到端完成 MD 工作流程并产生科学上可靠的结果，对这两个运行框架而言仍是主要挑战。这些结果既展示了自主 MD 智能体的前景，也展示了其当前边界，并强调基准驱动的运行框架工程是迈向更可靠的 LLM 辅助生物分子模拟的关键一步。

![graphical_abstract](figures/graphical_abstract.png)

**图摘要｜** BioMDbench 基准、SPONGE Agent 工作流程与评测结果示意。左侧示意经专家校准的 96 个任务与 L0–L6 难度等级；中间示意 SPONGE Agent 围绕 LLM 进行的 Plan、Build、Simulate、Analyze、Report 循环，以及 HPC 集群与结果返回；右侧给出三组任务成功率：SPONGE Agent（Qwen3-Max）59.4%、Codex SPONGE（GPT-6.1 Sol）84.4%、Codex GROMACS（GPT-6.1 Sol）74.0%。

BioMDbench 是一个用于评测 LLM 智能体完成生物分子模拟流程的基准，包含 96 个难度经专家偏好校准的任务，分为 L0–L6 七级[1][2]。该基准将 MD 流程分解为拓扑构建、计算环境装配、模拟执行和分析四个阶段，并以 LLM 评委与确定性的硬编码检查共同判定任务是否成功[1]。SPONGE Agent 基于 ADAM Tool Protocol（ATP）与 SPONGE 模拟引擎构建，整合规划、系统构建、模拟执行、轨迹分析、多模态结果检查、幻觉检测、错误恢复和人在回路干预，运行在可云端访问的高性能计算环境中[1]。

## 评测方式

官方仓库的任务说明按 L0–L6 列出建模、模拟与分析任务，L6 包含 QM/MM 反应、铁蛋白自组装与多尺度构象面任务[2]。评测使用 GPT-5.4 和 Qwen3-Max 两个 LLM 评委，结果表中每个单元格为同时通过指定评委与硬编码检查的任务数及占比[2]。Codex 的评测使用 Codex CLI 0.165.0-alpha.1.2（gpt-6.1-sol，reasoning effort high）；Pass@1 以模型实际启动的第一次尝试计，任务通过需评委与硬编码检查都接受[2]。Supporting Information 另列出评委分歧案例，以及 SPONGE Agent 在平衡判断与生产模拟时长选择上的原始推理摘录[3]。

## 结果概览

官方仓库 README 给出五种配置在两个 LLM 评委下的总体通过率（表 1）[2]。

**表 1｜** 五种配置在两个 LLM 评委下的总体通过率；每个单元格为通过指定评委与文件检查器（硬编码检查）的任务数及占比，数据来自仓库 README[2]。

| 配置 | GPT-5.4 评委 | Qwen3-Max 评委 |
|---|---|---|
| SPONGE Agent（Qwen3-32B，SPONGE） | 12/96（12.5%） | 17/96（17.7%） |
| SPONGE Agent（Qwen3-235B，SPONGE） | 14/96（14.6%） | 24/96（25.0%） |
| SPONGE Agent（Qwen3-Max，SPONGE） | 57/96（59.4%） | 66/96（68.8%） |
| Codex（GPT-6.1 Sol，high；SPONGE） | 81/96（84.4%） | 83/96（86.5%） |
| Codex（GPT-6.1 Sol，high；GROMACS） | 71/96（74.0%） | 75/96（78.1%） |

## 官方仓库与复现

仓库以 Apache-2.0 许可发布，包含 96 个任务、任务级结果、脚本与复现说明[2]。README 说明，在 Python 3.10 下运行随附命令可离线核对结果表并重绘结果图，无需账号、API key、GPU 或重跑模拟[2]。任务说明见 Supplementary Data 2 的 `task.md`，结果见 `server_results/main_benchmark/`[2]。

## 参考资料

[1] Hu J, Lin X, Yang L, Zhao Z, Chen Z, Xia Y, Gao Y Q. BioMDbench: A Benchmark for Evaluating Large Language Model Agents in Biomolecular Simulation with SPONGE as a Case Study. Journal of Chemical Information and Modeling, 2026. https://doi.org/10.1021/acs.jcim.6c03446

[2] BioMDbench: Benchmarking LLM Agents for Biomolecular MD Simulation. GitHub. https://github.com/hjy-1001/BioMDbench（Apache-2.0；访问日期 2027-01-02）

[3] Hu J, Lin X, Yang L, Zhao Z, Chen Z, Xia Y, Gao Y Q. BioMDbench: A Benchmark for Evaluating Large Language Model Agents in Biomolecular Simulation with SPONGE as a Case Study. Supporting Information. American Chemical Society, 2026. https://doi.org/10.1021/acs.jcim.6c03446.s001

## Others

祝好~