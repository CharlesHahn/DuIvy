# MolCompose · 待写

- **标题**：MolCompose: An Agent-Ready UCSF ChimeraX Plug-In for Composable Analysis of Protein Interfaces
- **期刊**：JCIM，2026 Dec 28 ｜ **DOI**：10.1021/acs.jcim.6c03759
- **作者**：Li, Zhang, Yin, Shi, Hou
- **代码**：https://github.com/ChiaChunL/MolCompose
- **入选**：2026-12-29（老杜：留着 ✅）

## 是什么
深度学习加速了结构预测和分子设计之后，**瓶颈从"生成复合物模型"转到"解释界面"**——评估相互作用可靠性、给功能相关的候选排序。

MolCompose 是一个**轻量 UCSF ChimeraX 插件**：
- 把界面的**几何、化学、能量、动力学、预测置信度**放进**同一个残基框架**里
- 提供同一套分析层的**三种入口**：
  1. **图形面板**
  2. **可记录的 commands**
  3. **MCP / skill 引导的大语言模型 agent**
- 作者定位：为 solved 和 predicted 复合物提供界面分析与出版级配图

## 可写的角度
1. **"Agent-ready" 是关键词**——不是又一个分析 GUI，而是给 LLM agent 留了标准接口（MCP/skill）
2. **"同一个残基框架"**：几何、化学、能量、动力学、置信度放在一张表里，把"界面分析"做成可组合组件，而不是一堆分散脚本
3. **正好卡在你的兴趣点**：生成模型之后的**动态分析**——动力学信息就在它的输入里
4. 工具类、有代码、有明确场景
5. **可以串成一条线**：AlphaSurf（表面表示）+ IDPFold2（构象系综）+ MolCompose（界面分析）——"预测之后怎么办"

## 写之前要核实
- [ ] 代码仓库是否完整（安装方式、依赖、许可证）
- [ ] 三类入口的实际差别（GUI / 命令 / MCP skill）
- [ ] "动力学"输入具体指什么（MD 轨迹？NMA？还是别的）
- [ ] 与 ChimeraX 自带界面分析功能（接触图、氢键等）的差异
- [ ] 出版级配图能做到什么程度
- [ ] 是否支持预测复合物的置信度（pLDDT/PAE）直接接入
