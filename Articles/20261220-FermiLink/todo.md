# FermiLink · 待写

- **标题**：FermiLink: An Agent Harness for Multidomain Scientific Simulations
- **期刊**：J. Chem. Theory Comput. **2026, 22(22), 11765–11772**
- **DOI**：10.1021/acs.jctc.6c01808
- **开源**：github.com/TaoELi/FermiLink（AGPL-3.0）
- **arXiv**：2604.03460v3（全文已存 `~/.dsh/im/duivy-topics/papers/FermiLink-arXiv-2604.03460.md`，42,839 字）
- **作者**：Meng G, Bocanegra Vargas A, Ji X, ... Nikolić B K, Li T
- **入选**：2026-12-08（老杜：留着 ✅）

## 核心设计
**知识库与工作流分离**——四层渐进披露：
1. 按请求动态加载最合适的软件包知识库
2. 推理时先加载 **agent skills 层**（高度压缩的教程 + 源码树的信息化文件地图）
3. 按文件地图精准加载源码树里最相关的文件
4. 论文里的模拟流程可用**一条命令行**追加进 skills 层 → 不只能跑演示，还能跑发表级生产计算

名字：**F**idelity-**E**nhanced **R**etrieval for **M**odular **I**ntegration

## 硬数据
- 内置知识库：**150+ 个包**；测试范围：约 **50 个包、9 个领域**
- 基准：**132 个**真实图级复现任务（44 个包）
  - 复现 **74 个（56.1%）**
  - 其中 **30 个（22.7%）** 高保真
  - 35 个定性一致
- 专家引导基准（10 个包）：显著提升保真度 → **人的位置还在**
- 单盲研究：能产出研究级的极化激元问题结果

## 三个模式
`exec`（短时）｜ `loop`（长任务，监控 PID/SLURM）｜ `research`/`reproduce`（整篇论文规模）

## 真正的卖点
裸的 coding agent 提交 HPC 作业后，要么直接不推理了，要么疯狂轮询 SLURM。FermiLink 干的是**接管作业监控**，把跑完或失败的模拟交回给 agent 继续推理。支持 Codex / Claude Code / Gemini CLI / OpenCode，不绑死；可用 Telegram 遥控 HPC；带统一短期/长期记忆。

## 可写的角度
1. **「AI 能不能替我做模拟」的正面回答**——56.1% 这个诚实数字比"全成功"的故事可信
2. **「专家引导还能提高保真度」说明什么**——人的位置在哪
3. **架构思路**：「知识库/工作流分离」正是做工具的核心难题
