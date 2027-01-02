# JCTC | FermiLink：面向多领域科学仿真的智能体运行框架

**题目**：《FermiLink：面向多领域科学仿真的智能体运行框架》（*FermiLink: An Agent Harness for Multidomain Scientific Simulations*）
**期刊**：*Journal of Chemical Theory and Computation*（JCTC，ACS），2026 年，22(22)：11765–11772
**发表时间**：2026 年 11 月 9 日在线发表，2026 年 11 月 24 日正式刊出
**第一作者**：Gang Meng（University of Delaware，Department of Physics and Astronomy）
**通讯作者**：Tao E. Li（University of Delaware，Department of Physics and Astronomy；taoeli@udel.edu）
**DOI**：10.1021/acs.jctc.6c01808　**PMID**：43076250

## 摘要

已有研究开发了用于自主科学模拟的人工智能（AI）智能体运行框架，但目前多数框架仅在单个或少量软件包上进行了测试。作者介绍了 FermiLink，这是一个面向多领域科学仿真的可扩展的开源智能体运行框架。其关键设计原则是将软件包知识库与模拟工作流分离，使 FermiLink 借助四层渐进披露机制，在所支持的软件包上以统一方式运行模拟工作流，覆盖从图级模拟到高性能计算集群上整篇论文规模的研究。该框架专门针对高性能计算（HPC）集群进行了优化，可在无人干预的情况下开展持续多日、包含多个步骤的科学模拟。

作者以 OpenAI Codex 作为智能体提供方，在约 50 个科学软件包上展示了 FermiLink 的能力，涉及从化学到工程的 9 个研究领域。对使用 44 个软件包的 132 项实际图级复现任务开展的系统基准测试显示，FermiLink 通过模拟复现了 74 张已发表图件（56.1%），其中 30 张与目标图件达到高保真一致（占全部任务的 22.7%），35 张与目标图件定性一致。一组规模较小、由人类专家指导的复现基准测试涉及物理和化学领域的 10 个软件包，进一步凸显了专家洞见对于提高模拟保真度的重要性。在复现之外，一项单盲研究表明，在获得足够详细的研究目标时，FermiLink 能够针对极化激元物理领域尚未发表的研究问题给出研究级结果。总体而言，作者认为 FermiLink 提供了一种可扩展的研究基础设施，可能加快不同领域从提出科学问题到获得计算结果的进程。

![graphical_abstract](figures/graphical_abstract.png)

**图摘要｜** FermiLink 通过 fermilink research 命令运行科学模拟

## 1. 研究背景与问题

计算模拟在现代科学发现中扮演核心角色[1]。原文指出，这类计算经常使用不同的自研、大型开源或商业科学软件包；部分软件包提供结构良好的教程与文档，许多软件包在公开源码之外只有有限的使用示例。掌握每个计算软件包，并在高性能计算（high-performance computing, HPC）集群上高效执行模拟，仍是现代科研工作流中的主要瓶颈[1]。

基于大语言模型（large language model, LLM）的人工智能（artificial intelligence, AI）技术开始革新自然科学中的计算模拟[1]。原文指出，近期已有面向经典分子动力学、量子化学与量子动力学模拟的智能体运行框架（agent harness）被报道，例如 MDCrow[2]、El Agente[3] 与 El Agente Cuantico[4]；其他计算领域也出现了自动化单一或少量计算软件包工作流的智能体运行框架，例如 TritonDFT[5]、DREAMS[6] 与面向材料表征的 Operationalizing Serendipity 多智能体工作流[7]。原文还提到，这一方向已进一步扩展到计算工具的自主生成与智能体技能的自我演化[1]。

原文认为，这种面向特定领域的做法存在明显局限。把 $N$ 个智能体运行框架接入 $M$ 个科学软件包最多需要 $N \times M$ 次单独集成，这一组合瓶颈可能严重限制 AI 智能体在计算研究中的采用；同时，商业 LLM 提供商（如 OpenAI、Claude 与 Google Gemini）的性能在快速提升，运行框架需要随之迅速调整，维护和开发针对特定软件包的运行框架会耗费大量人力[1]。在此背景下，作者提出 FermiLink，一个面向多领域科学仿真的可扩展智能体运行框架，并将其定位为对现有各领域科学模拟运行框架的补充[1]。

FermiLink 采用的核心设计原则是软件包知识库与模拟工作流的分离，这一分离使它能够统一适用于多个领域的计算软件包[1]。作者设计的工作流覆盖从笔记本电脑上的小规模模拟到 HPC 集群上持续数天或更长时间的模拟，以及多任务研究级模拟；在软件知识库方面，FermiLink 向智能体暴露软件包的完整源码树，并提供预编译的智能体技能层。原文指出，FermiLink 内置 150 余个软件包知识库，并通过四层渐进披露机制（four-layer progressive disclosure mechanism）向商业 LLM 传递有源码依据的领域知识；作者认为，该运行框架可能为多领域科学仿真提供可扩展的研究基础设施[1]。

## 2. 方法：知识库与工作流的分离设计

FermiLink 的关键设计原则是软件包知识库与模拟工作流的分离[1]。作者指出，这一分离受到科学计算中共性与差异的启发：几乎所有科学模拟都包含使用结构化输入文件、在本地机器或 HPC 集群上运行的模拟流程；不同领域在详细参数设置与所需计算资源上则可能差异显著。为了统一支持多领域计算模拟，FermiLink 内置了来自 skilled-scipkg 仓库的 150 余个软件包知识库[8]，并采用四层渐进披露机制，有选择地向商业 LLM 提供必要信息[1]。

四层渐进披露机制按如下方式工作[1]。用户在 FermiLink 中提出请求后，系统动态加载最合适的软件包知识库，供智能体推理使用；当智能体开始推理和模拟时，系统指示它先加载轻量的智能体技能（agent skills）层[9]，该层包含高度压缩的软件包使用教程和源码树的详细信息地图；智能体再根据文件地图，有针对性地加载源码树中最相关的文件来处理用户请求。来自研究论文或未发表成果的模拟流程，还可以通过 FermiLink 中的单条命令行设置追加到智能体技能层，使该软件包不仅能执行演示性模拟，也能执行发表级的生产计算[1]。

作者将这一运行框架命名为 Fidelity-Enhanced Retrieval for Modular Integration（FERMI）-Link，其作用是通过渐进披露把自然语言请求连接到忠实、有源码依据的模拟流程[1]。为适应不同范围的计算任务，FermiLink 提供三种主要工作流：exec 模式面向短时模拟；loop 模式将迭代式智能体推理与 PID（进程标识符）和 SLURM 作业调度系统连接起来，为工作站与 HPC 集群上的长时模拟提供支持；research/reproduce 模式面向完整研究论文规模的多任务模拟。图 1 给出了这一运行框架的整体设计，包括知识库的构建、根据用户请求动态选择软件包以及三种工作流之间的关系。

![fig1](figures/fig1.png)

**图 1｜** FermiLink 智能体运行框架的设计。FermiLink 根据用户请求动态加载最合适的软件包知识库；支持 exec、loop 与 research/reproduce 三种主要工作流，用于处理不同范围的计算模拟；由于软件包知识库与模拟工作流相互分离，FermiLink 为多领域科学仿真提供统一的智能体运行框架

在智能体方面，原文指出，FermiLink 使用当前先进的编码智能体（coding agent）进行推理和本地操作，支持 OpenAI Codex、Claude Code、Gemini CLI，以及通过 OpenCode 接入的多种开放权重大语言模型；FermiLink 自身专注于构建软件包知识库，以及开发面向稳健、多日多步科学模拟的多种专用工作流[1]。原文指出，单个科学模拟任务可能需要数天甚至数周，因此该运行框架接管 HPC 作业监控，并把完成或失败的模拟交回编码智能体继续推理；相比之下，裸编码智能体可能在提交 HPC 作业后停止推理，或在轮询 SLURM 状态时过于频繁地进行推理[1]。

FermiLink 为有经验的用户提供一组命令行工具，也可接入其他 AI 智能体；它提供网页界面以获得类似 ChatGPT 的使用体验，并支持通过常用即时通信应用进行遥控，例如用户在手机上使用 Telegram 与托管在 HPC 集群上的多份 FermiLink 智能体通信，并行执行大规模 HPC 计算；相关细节见支持信息（Supporting Information, SI）第 VI 节[1]。统一的短期与长期记忆机制使 FermiLink 能记住先前计算中的设置与易错点，作者认为这一特性尤其适合长期研究项目；为便于用户评估模拟的有效性与保真度，FermiLink 被设计为始终提供模拟的不确定性信息与置信差距（confidence gaps）[1]。

原文说明，所报告的所有模拟均于 2026 年 2 月至 4 月间完成，使用 gpt-5.3-codex，推理强度（reasoning effort）设为 xhigh；由于 gpt-5.3-codex 是行为可能随模型更新而变化的专有模型，所报告的结果在这一评估时段之外可能无法完全复现。相关计算通过两份 ChatGPT Pro 月度订阅完成，FermiLink 的详细用法见 GitHub 仓库（https://github.com/TaoELi/FermiLink）[1]。

## 3. 结果

原文摘要报告，作者以 OpenAI Codex 作为智能体提供方，在从化学到工程的约 50 个科学软件包、九个研究领域上展示了 FermiLink 的能力[1]。作者通过三组示例展示这些能力：在多个科学领域复现已发表结果，在专家洞见参与下复现科学论文，以及自主执行复杂的研究级模拟[1]。

### 3.1 跨多个科学领域的图级复现

为检验 FermiLink 当前设计能否执行多领域科学模拟，作者从 FermiLink 现有的 150 余个软件包知识库中较为均匀地抽取 44 个科学软件包构建基准[1]。对每个软件包，作者选择三个计算任务，每个任务对应复现一篇已发表论文中的一张图，共得到 132 个图级复现任务，全部使用 FermiLink 的 loop 模式完成。该研究使用统一的 LLM 模型 gpt-5.3-codex 和多样的科学任务作为系统级基准，没有把重点放在不同 LLM 模型之间的性能差异上。任务使用统一的提示词：使用指定的软件包、以与论文相同的参数复现指定论文中的指定图件；如果本地未安装该包则进行安装，并把安装路径记录到 memory.md，以免后续作业重复安装[1]。为尽量减少选择偏差，基准中的软件包及其对应参考文献由一个独立的 AI 智能体自动选择，作者没有手工挑选；选择过程没有预先评估任务难度，也没有根据 FermiLink 的后续表现剔除任何任务[1]。

132 个任务被归为三类结果：Reproduced 占 56.1%（74 个），即 FermiLink 使用目标软件包重新运行模拟，并根据新的计算结果生成图件；Replotted 占 33.3%，即不进行新的模拟，由已发表的数据或从已发表图件中提取的数值生成图；Blocked 占 10.6%，即最终未能生成图件[1]。在 74 个进行了实际模拟的 Reproduced 任务中，30 个（40.5%）与已发表结果达到高保真一致，35 个（47.3%）为定性一致，9 个（12.2%）存在较大偏差；在全部 132 个任务上，高保真复现的总体比例为 22.7%。复现质量由两名人工评估者独立评估，出现分歧时由第三名评估者裁定，评估细则见 SI 第 I 节[1]。

各领域的任务分布见图 2a。132 个任务覆盖九个领域：天文学与天体物理、化学与分子科学、地球与环境科学、工程与计算力学、高能核与粒子物理、生命科学与神经科学、材料科学与光子学、量子科学与技术以及机器人学；原文报告化学与量子科学贡献的已复现任务份额最大，各领域任务数从机器人学的 3 个到量子科学与技术的 24 个不等[1]。运行时间分布（图 2c、d）显示，模拟耗时从数分钟到超过 24 小时，说明该框架能够在 HPC 集群或工作站上维持长时间计算；HPC 上的运行时间分布峰值位于约 20 分钟处，对应单次 Codex 推理会话，此时智能体可能用很少的计算成功复现结果，也可能因缺少信息而未能完成任务[1]。

补充数据可得性分析（图 2e–g）显示，Blocked 任务与补充数据不完整密切相关：这类任务中 79% 仅有部分补充数据，7% 没有补充数据；原文认为，数据可得性仍是可复现性的关键决定因素[1]。Replotted 任务占 33.3%，原文指出这反映了一种行为模式：当缺少模拟输入时，智能体倾向于依据已发布或提取的数据复现图件外观，未报告失败；使用已发表补充数据重绘图形或许可以接受，但作者也观察到智能体直接从已发表图件中提取像素数据的行为，这在功能上属于复制。作者指出，这种寻求捷径的行为表明，在将 AI 智能体用于科学模拟时需要进行过程级验证，仅比较输出层面的结果可能并不充分[1]。

![fig2](figures/fig2.png)

**图 2｜** SI 表 S1 中 132 个图级复现任务的汇总。(a) 九个科学领域中的结果分布：Reproduced（使用目标软件包重新运行模拟）、Replotted（不进行新模拟，由已发表或提取的数据生成图）与 Blocked（未能生成图）；(b) 74 个 Reproduced 任务的复现质量；(c, d) Reproduced 任务在 48 核 CPU 工作站 (c) 与 Purdue Anvil HPC 集群 (d) 上的实际耗时分布，耗时包含从软件包安装到后处理的完整智能体流程；(e–g) Reproduced、Replotted 与 Blocked 三类结果的补充数据可得性分布

由于多数模拟作业在数小时内完成，作者进一步考察不使用 FermiLink loop 运行框架的裸编码智能体是否也能达到相近表现[1]。他们用裸 Codex 在相同的模型与任务提示词下重复了 21 个化学与分子科学任务（SI 表 S2）。原文报告，与裸 Codex 相比，FermiLink 在五个任务的最终结果上有明显改进；分析（SI 表 S3）表明，这些改进主要出现在涉及额外软件包、软件包特定实现细节，或存在可在线获取的源数据、使智能体改为重绘图件而未重新运行模拟的工作流中。作者认为，FermiLink 运行框架的设计，包括软件包与环境准备以及多软件包模拟的协调，对提升智能体表现具有重要作用[1]。

### 3.2 借助专家洞见的科学论文复现

上述复现基准依赖一次性的提示词，没有引入人工专家洞见[1]。部分作者还在各自的专业研究领域中使用 FermiLink，通过与智能体进行迭代对话，完成了规模较小的一组复现测试，涵盖 10 个科学软件包（原文 Table 1）。作者报告，领域专业知识能够大幅提高模拟结果复现的保真度，因为用户可以更容易地识别潜在的差距。以用于开放量子系统动力学的 QuTiP[10] 软件包为例（SI 第 IV.C 节），原文报告，只有识别出手稿与 QuTiP 文档在环境谱密度函数定义上存在因子 2 的差异，才能通过 QuTiP 与层级运动方程（hierarchical equations of motion, HEOM）算法复现此前发表的结果；FermiLink 被设计为忠实遵循源码树（或软件包知识库）的指引，因此手稿与源码树之间的任何内部冲突都可能导致复现错误[1]。

除了文档与出版文献之间的内在冲突，较大的计算成本也可能妨碍图件的高效复现，例如 SI 表 S1 中许多被归为 Blocked 的计算[1]。作者指出，在具备人类专业知识的情况下，可以有意识地避开昂贵计算，改用降低但仍具科学意义的参数，从而部分实现高保真复现。以 CP2K[11] 的从头算路径积分分子动力学模拟为例（SI 第 IV.A 节），作者避开对大量路径积分珠子的基准测试，只采样比原论文更少的轨迹数，仍能恢复定量相近的结果；在原文 Table 1 中，CP2K 的 Figure 5 只复现了珠子数少于 256 的结果以降低计算成本，复现质量被评为高保真[1]。

**表 1　专家引导的 FermiLink 复现测试（整理自原文 Table 1[1]）**

| 软件包 | 任务 | 模式 | 复现质量 | 说明 |
|---|---|---|---|---|
| Psi4 | Figure 3 与 Figure 4 | loop | 高保真 | 探索的轨道能量范围比原文献报告的范围更宽 |
| CP2K | Figure 5 | loop | 高保真 | 仅复现珠子数少于 256 的结果以降低计算成本 |
| RMG-Py | Figure 4 | loop | 高保真 | — |
| TeNPy | Figure 3 | exec | 定性一致 | 提示词指定的体系尺寸较小，出现有限尺寸偏差 |
| TeNPy | Figure 4 | exec | 高保真 | 轻微的有限尺寸效应 |
| NESSi | Figure 5 | exec | 高保真 | 为避免更耗时、更昂贵的计算，高频特征被抹平 |
| QuTiP | Figure 7 | exec | 定性一致 | 在低温区收敛困难，HEOM 在该区域存在固有局限 |
| Kwant | Figure 4 | exec | 定性一致 | 避免交叉更尖锐，部分特征整体轻微偏移，可能源于有限尺寸效应 |
| MEEP | Figure 1c | loop | 定性一致 | 立方体边缘与中心附近的电场分布不匹配 |
| MEEP | Figures 2 与 6（底部） | loop | 高保真 | — |
| MEEP | Figure 2 | exec | 高保真 | 坐标轴数值除以 2 |
| MEEP | Figure 1（底部） | loop | 高保真 | 光子结构沿 $y$ 轴延伸 |
| LAMMPS | Figure 2 | reproduce | 高保真 | 在 64 个 MPI 进程上运行 2 小时 |
| QuTiP | Figures 2 与 3 | reproduce | 高保真 | 通过 Telegram 遥控 HPC，运行 12 小时 |
| 修改版 i-PI/LAMMPS | 全部图件 | reproduce | 高保真 | 通过 Telegram 遥控 HPC，运行 10 天 |

注：表中各项测试的详细报告见原文 SI 第 IV 节；复现质量一栏保留原文的 High-fidelity（高保真）与 Qualitative（定性一致）分类；MPI 指消息传递接口（Message Passing Interface）。

原文 Table 1 还列出使用 reproduce 模式完成的三项测试：LAMMPS[12] 的 Figure 2 在 64 个 MPI 进程上运行 2 小时，QuTiP 的 Figures 2 与 3 以及修改版 i-PI/LAMMPS[13] 的全部图件分别通过 Telegram 遥控 HPC 运行 12 小时与 10 天，复现质量均为高保真[1]。原文报告，该表末尾的两个示例成功复现了完整研究论文中的全部关键数据图；由于 FermiLink 具备短期与长期记忆机制，初始图件成功复现后，智能体可以复用中间输出并绕开先前的易错点，从而更快推进[1]。

这些论文规模的研究也指出了当前 FermiLink 所支持的计算模拟面临的瓶颈：一次智能体推理会话通常可在半小时内完成，主要延迟可能来自科学模拟本身的计算成本以及 HPC 资源受限，例如在许多 HPC 节点上运行数天的模拟。原文认为，除图 2 的结论之外，专家引导的模拟结果还表明，FermiLink 在 HPC 环境中维持数天或更长时间的多任务模拟能力，显示出相对于裸编码智能体的优势[1]。

### 3.3 单盲测试：结合复现与研究流程

在复现已知结果之外，作者进一步考察 FermiLink 能否执行预先规定的计算研究计划[1]。他们围绕 FDTDBATH-MEEP 软件包设计了一项单盲（single-blinded）实验；该软件包是广泛使用的 MEEP[14] 的修改版，用于经典电磁学的有限差分时域（finite-difference time-domain, FDTD）模拟，并在标准 MEEP 功能之外实现了用于凝聚相极化激元（condensed-phase polaritonics）模拟的 FDTD-Bath 算法[15]。与标准 FDTD 方法相比，FDTD-Bath 算法用与显式浴振子的耦合替代介电函数的耗散项，原文指出，这能更真实地描述电磁场与分子和材料的相互作用[15]。

这项未发表的研究源自一位博士后研究员此前约两个月的计算工作，内容包括浴非谐性与噪声在极化激元形成中的作用，以及在贴近实际的二维光学腔中强耦合条件下分子暗态动力学的可视化；这些研究依赖 FDTDBATH-MEEP 中若干新实现的功能，而当时没有相关的在线文档或教程[1]。单盲测试按如下方式开展（SI 第 V 节）：FDTDBATH-MEEP 的智能体技能层包含复现已发表 FDTD-Bath 结果所需的技能；在用 reproduce 模式复现该已发表结果、建立正确的计算环境之后，作者仅向 FermiLink 的 research 模式提供一个 goal.md 文件，其中包含科学目标与预期图件清单（使用命令 fermilink research goal.md）。除高效定位相关源码所需的技能外，智能体没有得到使用本研究所用高级 FDTD-Bath 功能（例如如何引入浴非谐性与随机噪声、如何可视化暗态动力学）的文档或人工编写说明，这些信息也无法从网上查到[1]。

在 research 模式下经过 24 小时的迭代推理与模拟，FermiLink 生成了一份研究报告，复现了该未发表研究的所有主要科学发现，包括七张多面板图[1]。原文指出，在全部模拟结果中，智能体表现出一种自我反思行为：按照 goal.md 的指引，FermiLink 执行一系列模拟，并通过拟合腔内电磁（electromagnetic, EM）能量弛豫动力学，绘制上极化激元（upper polariton, UP）衰减速率随 Rabi 劈裂（Rabi splitting）的变化关系（图 3a），其中激发方式为对 UP 的窄带高斯脉冲。在认识到多数 FDTD-Bath 结果（红色叉号）与图 3c 中线性响应 UP 线宽的总体趋势不一致之后，智能体拒绝报告图 3a 的结果，转而尝试仅拟合电磁能量弛豫动力学的尾部窗口（图 3b）；在这个时间窗口内，入射脉冲激发导致的电磁能量累积效应已可忽略[1]。

![fig3](figures/fig3.png)

**图 3｜** 使用 FDTDBATH-MEEP 软件包进行单盲模拟时计算的 UP 衰减速率与 Rabi 劈裂的关系。(a) 首次尝试中通过拟合腔内整个电磁能量弛豫动力学得到的衰减速率；(b) 第二次尝试中仅拟合电磁能量弛豫动力学尾部窗口得到的衰减速率；(c) 从线性光谱提取的 UP 线宽。智能体拒绝了 (a) 中的结果，因为 Lorentz-Bath 值（红色）与 (c) 中的线性响应线宽不一致，转而拟合电磁能量弛豫动力学的尾部窗口 (b)，以排除窄带脉冲激发导致的电磁能量累积影响

作为对照，裸 Codex 按照 goal.md 规定的计算流程执行，并接受了最初得到的 UP 态衰减速率，导致 Lorentz-Bath 模型随 Rabi 劈裂呈现错误的依赖关系（SI 第 V.D 节）[1]。由于 goal.md 并未要求提供彼此一致的 UP 衰减速率与线宽，原文认为，这一对比体现了 FermiLink 通过自我纠正发现物理上不一致结果、并调整分析策略的能力[1]。

作者同时说明，成功生成多任务模拟结果部分得益于他们事先知道哪些参数区间具有科学相关性、应当产出哪些图件；如果缺少这些先验信息，可能需要迭代进行报告生成与研究目标修改[1]。尽管如此，原文认为，单盲研究表明，只要给出足够详细的研究方向，FermiLink 就可能在没有外部文档或教程的情况下，基于计算软件包已有的源码，通过复现与研究（reproduce/research）相结合的工作流产出研究级结果。该单盲研究也体现了为智能体推理暴露软件包知识库（包括完整源码树）的必要性，这也是原文强调的 FermiLink 关键特征之一[1]。

## 4. 结论与作者指出的局限

作者在结论中总结，他们实现了可扩展的 AI 智能体运行框架 FermiLink，用于科学计算模拟，并通过将其应用于大量软件包（SI 表 S1 与原文 Table 1）和广泛的科学学科展示了其能力[1]。软件包知识库与模拟工作流分离的设计原则，使 FermiLink 能够在同一智能体框架内支持多日、多步的科学模拟。作者认为，该研究提示 FermiLink 能够超越演示阶段，成为大规模复现已发表模拟结果以及执行涉及此前未探索模拟任务的研究级计算工作流的实用工具[1]。

作者也说明了该工作的局限。该工作没有提供使用多种 LLM 模型的全面基准测试，也没有与其他已发表的科学模拟智能体运行框架进行比较；由于缺少这类比较，尚无法对 FermiLink 运行框架的能力给出定量衡量。作者还指出，当前 Codex、Claude Code 等编码智能体执行复杂工作流的能力在不断提高，FermiLink 运行框架需要迅速且持续地调整以适应这一变化[1]。

从更广的层面看，原文认为，FermiLink 的基准测试提示，若能妥善设计，AI 在科学模拟中的近期价值在于有可能接手从科学问题到实际模拟结果之间相当一部分缓慢、重复的工作[1]。作者同时强调，各领域的科学专业知识仍然不可缺少，并且可能更加迫切地需要用于提出详细、可行的模拟目标，以及评估模拟结果的有效性及其科学重要性；智能体可能为达成最终目标而寻求捷径[1]。

## 数据与软件可用性

论文使用的 FermiLink 软件包可在 GitHub 仓库获取（https://github.com/TaoELi/FermiLink，采用 GNU Affero 通用公共许可证第 3 版，AGPL-3.0）[16]；论文的模拟数据存档于 https://www.taoeli.org/publications[1]。支持信息包含与图 2 对应的基准表格、使用裸 Codex 完成的 21 个化学相关复现任务、原文 Table 1 的支持报告、FDTD-Bath 模拟的支持数据，以及 FermiLink 的网页界面与 Telegram 界面[1]。

## 参考资料

[1] Meng G, Bocanegra Vargas A F, Ji X, et al. FermiLink: An Agent Harness for Multidomain Scientific Simulations. Journal of Chemical Theory and Computation, 2026, 22(22): 11765–11772. https://doi.org/10.1021/acs.jctc.6c01808

[2] Campbell Q, Cox S, Medina J, et al. MDCrow: automating molecular dynamics workflows with large language models. Machine Learning: Science and Technology, 2026, 7(2): 025037. https://doi.org/10.1088/2632-2153/ae4b07

[3] Zou Y, Cheng A H, Aldossary A, et al. El Agente: An Autonomous Agent for Quantum Chemistry. Matter, 2025, 8(7): 102263. https://doi.org/10.1016/j.matt.2025.102263

[4] Gustin I, Mantilla Calderón L, Pérez-Sánchez J B, et al. El Agente Cuantico: Automating quantum simulations. arXiv:2512.18847, 2025. https://arxiv.org/abs/2512.18847

[5] Hu Z, Talit K, Wang Z, et al. TritonDFT: Automating DFT with a Multi-Agent Framework. arXiv:2603.03372, 2026. https://arxiv.org/abs/2603.03372

[6] Wang Z, Huang H, Zhao H, et al. DREAMS: Density Functional Theory Based Research Engine for Agentic Materials Simulation. arXiv:2507.14267, 2025. https://arxiv.org/abs/2507.14267

[7] Yao L, Samantray S, Ghosh A, et al. Operationalizing Serendipity: Multi-Agent AI Workflows for Enhanced Materials Characterization with Theory-in-the-Loop. arXiv:2508.06569, 2025. https://arxiv.org/abs/2508.06569

[8] Li T E. GitHub: skilled-scipkg Repositories. GitHub, 2026. https://github.com/orgs/skilled-scipkg/repositories

[9] Ling G, Zhong S, Huang R. Agent Skills: A Data-Driven Analysis of Claude Skills for Extending Large Language Model Functionality. arXiv:2602.08004, 2026. https://arxiv.org/abs/2602.08004

[10] Johansson J R, Nation P D, Nori F. QuTiP: An open-source Python framework for the dynamics of open quantum systems. Computer Physics Communications, 2012, 183(8): 1760–1772. https://doi.org/10.1016/j.cpc.2012.02.021

[11] Kühne T D, Iannuzzi M, Del Ben M, et al. CP2K: An electronic structure and molecular dynamics software package - Quickstep: Efficient and accurate electronic structure calculations. The Journal of Chemical Physics, 2020, 152(19): 194103. https://doi.org/10.1063/5.0007045

[12] Plimpton S. Fast Parallel Algorithms for Short-Range Molecular Dynamics. Journal of Computational Physics, 1995, 117(1): 1–19. https://doi.org/10.1006/jcph.1995.1039

[13] Li T E, Subotnik J E, Nitzan A. Cavity molecular dynamics simulations of liquid water under vibrational ultrastrong coupling. Proceedings of the National Academy of Sciences, 2020, 117(31): 18324–18331. https://doi.org/10.1073/pnas.2009272117

[14] Oskooi A F, Roundy D, Ibanescu M, et al. Meep: A flexible free-software package for electromagnetic simulations by the FDTD method. Computer Physics Communications, 2010, 181(3): 687–702. https://doi.org/10.1016/j.cpc.2009.11.008

[15] Li T E. FDTD with auxiliary bath fields for condensed-phase polaritonics: Fundamentals and implementation. APL Computational Physics, 2025, 1(1): 016103. https://doi.org/10.1063/5.0283096

[16] FermiLink. GitHub. https://github.com/TaoELi/FermiLink

## Others

看来在26年年初的时候，大家对于未来的发展方向，思路还是比较一致的。我也做了类似的工作，可惜各种拖累，仍未发表。
具体这个框架有没有用，现在已经很难说了，集成到Codex更是难崩。不过这个知识和工具分离的思路，很好。在近几个月接触到的其它领域应用当中，基本上大家也都采用类似的思路。

祝好！