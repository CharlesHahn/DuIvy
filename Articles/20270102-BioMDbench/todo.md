# BioMDbench · 待写

- **类型初判**：工具解读（基准 + 开源代码；执行工具解读 SOP，并继承文献解读 SOP 基础流程）
- **标题**：BioMDbench: A Benchmark for Evaluating Large Language Model Agents in Biomolecular Simulation with SPONGE as a Case Study
- **来源**：Journal of Chemical Information and Modeling（JCIM），2026-12-31 在线 · DOI：https://doi.org/10.1021/acs.jcim.6c03446
- **作者**：Jinyuan Hu, Xiaohan Lin, Li Yang, Zhiqiang Zhao, Zhenyu Chen, Yijie Xia, Yi Qin Gao
- **代码**：https://github.com/hjy-1001/BioMDbench（报告记录为 Apache-2.0）
- **入选**：2027-01-02（老杜：留着 ✅）

## 是什么

- 给 LLM agent 做生物分子模拟的基准：96 个精选任务，难度按专家偏好校准为 L0–L6。
- 把 MD 流程拆成拓扑构建、环境装配、模拟执行、结果分析四段；LLM 评委 + 硬编码检查双轨判成功。
- 配套 SPONGE Agent 基于 ADAM Tool Protocol（ATP）与 SPONGE 引擎，包含规划、系统构建、执行、轨迹分析、多模态结果检查、幻觉检测、报错恢复和 human-in-the-loop，跑在云端 HPC。
- SPONGE 是国内组开发的 MD 引擎，论文以它作为案例。

## 选题报告给出的关键数字（写之前逐项对原文核实）

- Codex（GPT-6.1 Sol）配 SPONGE 84.4%、配 GROMACS 74.0%。
- Qwen3-Max 驱动的 SPONGE Agent 59.4%；Qwen3-32B 12.5%、Qwen3-235B 14.6%。
- 96 个任务，L0–L6；GPT-5.4 评委。

## 可写的角度（仅选题意见，不写进正文）

1. 工具 + 基准，代码与任务级结果可查、可复现；测的是长流程里的报错恢复、资源管理、幻觉检测，不是聊天。
2. 可写成工具/基准解读，也可接到“AI 科学家”话题。
3. SPONGE 是国内组开发的 MD 引擎，作为论文案例有故事。

## 写之前要核实

- [ ] 论文正式题录信息：期刊卷期/页码/文章编号、在线发表日、作者单位、第一作者与通讯作者、DOI。
- [ ] 96 个任务数与 L0–L6 难度定义；四个 MD 流程阶段；LLM 评委与硬编码检查的具体方式。
- [ ] 全部数字与模型名称、SPONGE Agent 架构与 ATP 的准确表述；GPT-5.4 评委、GPT-6.1 Sol 等字样必须来自原文。
- [ ] 代码仓库 URL、许可证（Apache-2.0）、README 与任务级结果表；必要时查看官方仓库资料，但不 clone、不运行代码。
- [ ] 原文是否存在真正的 Graphical Abstract / Visual Abstract / TOC Graphic；有且可用再按可选图摘要规则处理。
- [ ] `Others` 的素材要点只放内部记录，不写入 `article.md`。
