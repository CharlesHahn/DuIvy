# JCIM | MolScrub：生成构象并质子化类药分子的开源工具

**题目**：《MolScrub：生成构象并质子化类药分子的开源工具》（*MolScrub: An Open-Source Tool to Generate Conformers and Protonate Drug-like Molecules*）
**期刊**：*Journal of Chemical Information and Modeling*（JCIM，ACS），2026 年
**发表时间**：2026 年 12 月 17 日在线发表（2026 年 8 月 17 日收稿，2026 年 12 月 14 日接受；暂无卷期页码）
**第一作者**：Joani Mato（Scripps Research，Department of Integrative Structural & Computational Biology，La Jolla, CA, USA）；共同第一作者：Diogo Santos-Martins（同单位；原文标注 J.M. 与 D.S.-M. 贡献同等）
**通讯作者**：Stefano Forli（Scripps Research，Department of Integrative Structural & Computational Biology；forli@scripps.edu）
**DOI**：10.1021/acs.jcim.6c02799　**PMID**：43202368
**代码**：https://github.com/forlilab/molscrub（GPL-3.0 许可；PyPI 包名 molscrub，论文基准使用 v0.3.2）

## 摘要

作者介绍了一种基于 Python 的开源工具 MolScrub，用于为基于结构的模拟准备类药分子。MolScrub 接受 SMILES 等常用的分子输入表示，预测质子化状态并生成三维结构。该工具支持高通量处理，平均运行时间为每个分子每个 CPU 核 0.3–0.5 秒。MolScrub 在合理范围内尽量少地返回质子化体与构象，以避免将高能状态作为下游模拟的输入。

质子化状态的确定包括酸碱对的 pKa 预测和互变异构体枚举。生成三维坐标时，MolScrub 枚举六元环构象，以确保最终结构接近全局能量最低点。这些改进后的输入几何结构有利于不改变小环内部状态的对接程序。MolScrub 的主要开发目标是生成高质量的配体结构，以支持基于对接的虚拟筛选；其各模块（pKa 预测、互变异构体枚举和环几何结构修正）也可独立使用和配置，以支持其他应用。

（引自期刊发表版摘要[1]）

![graphical_abstract](figures/graphical_abstract.png)

**图摘要｜** MolScrub 枚举酸碱状态、互变异构体和环构象，并通过几何优化生成三维分子结构。

## 1. 引言

配体准备（ligand preparation）是分子对接（molecular docking）与虚拟筛选（virtual screening）流程的关键环节，MolScrub 即针对这类流程准备类药小分子（drug-like molecules）[1]。药物发现所用的化学库通常以 SMILES（Simplified Molecular Input Line Entry System）等一维表示分发，缺少三维信息；例如 ZINC-22 数据库中多数结构只以 SMILES 字符串提供[2]。多数基于结构的模拟在运行前，尤其是分子对接，需要生成具有正确构象状态（conformational state）、质子化状态（protonation state）与互变异构状态（tautomeric state）的三维几何结构[1]。

错误的质子化状态会影响对接结果。静电相互作用是结合亲和力的重要贡献，既影响结合状态下的受体—配体相互作用，也影响未结合状态下的溶剂相互作用；以不稳定或不存在的质子化状态建模配体可能降低准确性[1]。误差可能很大，因为分子净电荷取决于酸性、碱性基团的质子化状态；原文指出，不含静电项的评分函数（scoring function，如 AutoDock Vina[3]）虽可能不那么敏感，但仍受氢原子决定的原子类型与氢键影响[1]。蛋白环境也会影响配体的 pKa（酸解离常数的负对数）；例如 Shoichet 实验室的 AmpC 结合分子含通常 pKa 约为 10、主要以中性形式存在的酚基，但吸电子基团稳定了带负电的酚氧负离子，后者在结合口袋中形成多个氢键[4]。互变异构同样影响对接：它不改变分子或基团的净电荷，却改变配体形成氢键的模式，并可能通过分子内相互作用影响有利构象的集合[1]。

枚举全部构象状态需要探索巨大的多维空间，酸碱与互变异构变换使过程更复杂；已有多种构象枚举方法，其性能也有系统评估[5][6]。多数对接程序把采样限制在较少的自由度上，通常集中在可旋转键，例如 rDock[7]、DOCK 6[8] 与 FlexX[9]；这使计算集中在对接软件不处理的键长、键角以及影响基团平面性的非正常扭转（improper torsion）上[1]。小环在对接程序中通常被当作刚性处理，因此作为输入的构象需要准确[1]。

AutoDock 系列程序（AutoDock4[10]、AutoDock Vina 1.2.0[11] 与 AutoDock-GPU[12]）一直缺少专门生成准确配体输入结构的开源工具[1]。现有开源工具会生成大量构象或质子化状态，用户往往需基于 RDKit[13] 或 Open Babel[14] 自行编写脚本[1]。为此，原文提出基于 Python 的质子化体（protomer）与构象生成程序 MolScrub；它虽以 AutoDock 为设计出发点，也可接入其他对接或结构建模流程，其 pKa 预测、质子化状态枚举、互变异构枚举与小环构象修正等模块可独立使用[1]。

## 2. 设计与实现

### 2.1 流程概述

MolScrub 从 SMILES 或 SDF 输入生成一个或多个分子的三维结构，目标是得到用于对接的最小代表性最优三维结构与质子化状态集合[1]。它并不枚举全部构象、互变异构或质子化状态；每个中间步骤依据 pKa 估计、能量有利性与启发式模型做出决策，只保留最优结构[1]。原文指出，MolScrub 针对精确率（precision）优化，尽量减少不稳定（高能量）状态，即使这意味着漏掉更多稳定状态（较低的召回率，recall）；与 Gypsum-DL[15] 等其他工具不同，它对多数分子只返回一个质子化体和一个构象[1]。

图 1 给出从输入到完整输出的流程：程序使用常规 RDKit Mol 对象，用户选项保存在自定义 Scrub() 对象中，最终三维结构数量取决于酸碱、互变异构与环枚举步骤[1]。

![fig1](figures/fig1.png)

**图 1｜** 从输入到完整输出的 MolScrub 流程。程序使用常规 RDKit Mol 对象，构象生成过程中的所有改动都通过 RDKit Mol 对象传递；全部用户输入选项保存在自定义的 Scrub() 对象中，作为流程的起点；最终生成的三维结构数量取决于酸碱、互变异构与环枚举步骤

MolScrub 可作命令行界面（command line interface, CLI）程序或 Python 应用程序接口（API）使用，图形用户界面（graphical user interface, GUI）仍在开发中[1]。输入可为 SMILES 字符串（或列表）以及带或不带三维结构的 .sdf/.mol 文件；命令行选项涵盖 pH、并行进程数、部分电荷模型、pKa 模型（rules 或 etr1）、力场、构象数、环构象选择与能量阈值等[1]。

MolScrub 的多数功能依赖 RDKit[13] 的 Python 绑定：SMILES 或分子文件先转为 RDKit Mol 对象，并在后续枚举中保持为主要表示[1]。初始三维坐标由 RDKit 实现的 ETKDGv3（基于距离几何与实验扭转角偏好的方法）[16]生成，结构优化与能量决策使用 RDKit 实现的 UFF（Universal Force Field，通用力场）[17]或 MMFF94s（Merck Molecular Force Field 94s）[18]；若可用，Espaloma[19] 也可优化结构，但速度较慢[1]。

### 2.2 酸碱枚举

原文指出，生物化学过程发生在溶液中，因此关键一步是为每个可质子化位点选择合适的质子化状态，并用基于规则或机器学习的方法估计其 pKa[1]。

#### 2.2.1 基于规则的 pKa 预测

潜在类药分子的化学空间极为庞大，但最常见的酸碱反应可归入少数几类并给出适当的 pKa 估计，如羧酸根、胺与吡啶等[1]。这些 pKa 值代表某一官能团的“平均”pKa，并不追求逐分子精确值。作者整理了 31 条代表性酸碱反应，以 SMARTS（SMILES Arbitrary Target Specification）字符串存储，覆盖药物发现中最相关的场景，完整文件为仓库中的 pka_reactions.txt，图 2 给出部分示例[1]。

![fig2](figures/fig2.png)

**图 2｜** 用于确定各类官能团 pKa 的预定义 SMARTS 模式示例（仅展示一部分）。酸式与碱式状态分别位于“<<>>”分隔符的左、右两侧；化学结构图示用代表性分子展示了 MolScrub 0.3.2 版中可用的全部变换；pKa 相同的相似化学基团（如磺酸与亚磺酸）放在一起，尽管它们由不同 SMARTS 表示

原文指出，基于规则的方法高效、可解释、简单且具有位点特异性（site-specificity）；位点特异性尤为关键，因为它使 pKa 可按化学基团分别指定，无需为整个分子只预测一个 pKa，半胱氨酸的三个质子化位点都会被识别，并依据规则 pKa 与用户指定的 pH（默认 7.4）质子化或去质子化[1]。规则可随信息积累更新，用户可通过 --pka_fname 提供额外规则或覆盖既有规则[1]。

作者指出，基于规则方法不可避免的缺点是准确性：一个官能团只有一个 pKa 值（共 31 个），无法反映局部分子环境造成的偏差；对含多个酸性或碱性位点的分子，独立处理各位点的局限尤为明显：相同位点被独立地质子化或去质子化，净电荷绝对值可能很大，能量上不利[1]。原文说明，该问题由下文的机器学习模型处理[1]。

#### 2.2.2 基于机器学习的 pKa 预测

已有多个机器学习模型可预测有机分子 pKa[1]。原文以 QupKake[20] 为例：图神经网络（graph neural network, GNN）模型以准确性著称，但依赖半经验量子力学方法，带来不可忽略的计算开销，使高通量应用复杂化[1]。GNN 计算成本可能较高，也会失去较简单模型的可解释性；原文认为树模型（随机森林、梯度提升等）是不错的折中，能表示数据中的复杂关系，又保留一定可解释性，且速度快、通用性强，可从较小数据集学习关键特征[1]。

为兼顾两类方法，作者将基于规则的方法与 ExtraTrees（极端随机树）[21]模型结合，该模型由 scikit-learn 库[22]提供[1]。输入特征包括标准 RDKit 描述符、以独热编码类别表示的反应规则、基于规则的 pKa 值，以及可质子化原子的形式电荷与分子总电荷之差[1]。规则提供了良好起始近似与位点特异性，形式电荷差则用于区分相似质子化状态并惩罚过量形式电荷[1]。

![fig3](figures/fig3.png)

**图 3｜** 结合预定义规则与机器学习的 pKa 预测工作流程示意图

#### 2.2.3 质子化状态的枚举

选择质子化状态的过程因方法而异[1]。基于规则时，各位点独立线性枚举：全部 31 条规则与分子匹配，每个位点按用户指定的 pH 独立地质子化或去质子化[1]。基于机器学习时，程序考虑全部 $2^N$ 个状态（$N$ 为质子化位点数），因为一个位点的状态会影响其他位点的预测 pKa；它遍历所有状态的各位点，共进行 $N \times 2^N$ 次 pKa 评估[1]。作者说明，该实现采用直接枚举，成本高于基于规则的方法；基于树的搜索可提高效率，但 $N$ 通常较小，实际中不构成主要问题[1]。模型对同一分子的质子化与去质子化状态可能给出略有差异的 pKa，程序将这两个等价状态的 pKa 取平均[1]。

#### 2.2.4 互变异构体枚举

互变异构变换以反应 SMARTS 指定，并由 RDKit 的化学反应执行；所有反应双向应用，即反向应用时把产物视为反应物[1]。这些 SMARTS 基于 Dhaked 等的工作[23]：该工作为全面描述互变异构，为 CACTVS 工具包[24]定义了 86 条反应[1]。原文选取 PT_06_00、PT_07_00 与 PT_09_00 三条，分别描述 1,3-杂原子氢迁移以及 1,5/1,7-芳香杂原子氢迁移；它们只占 CACTVS 反应的一小部分，却覆盖了 NIH 互变异构体数据库[25]中 3158 个变换里的 2285 个（72%），使用 Release 3（2021 年访问）[1]。所选模式从 CACTVS 语法翻译为 RDKit SMARTS 并人工调整，以处理芳香键与高级 SMARTS 特性差异，尽量复现数据库中的变换[1]。

所有反应应用两次：先作用于输入分子，再作用于第一轮生成的每个互变异构体[1]。所得互变异构体（tautomer）池被过滤，统计稳定化学基团（芳香原子、酰胺）或不稳定化学基团（苯胺鎓离子、芳香亚胺、烯胺、烯醇）的数量；各过滤器依次应用，仅保留在某一标准上得分最高者进入下一标准，其余丢弃[1]。作者说明，这种严格的算法有利于得到最少的代表性互变异构体；过滤器是过去数年多次应用中经验性推导和微调的，以避免生成含已知不稳定基团的互变异构体[1]。完整过滤器集在 NIH 互变异构体数据库上测试，且未为提高该数据库表现而修改，即该数据库充当过滤器的测试集[1]。

### 2.3 三维结构生成与环枚举

初始三维坐标可由 RDKit 的 ETKDG 生成，或由用户通过 .sdf/.mol 文件提供[1]。由于 ETKDG 偶尔生成高能张力构象，默认执行 3 次随机生成并保留能量最低者，用户可通过 numconfs 控制[1]。若分子不含环，则保留 ETKDG 结构并仅用用户指定的力场（默认 MMFF94s）优化；若含脂肪环（aliphatic ring），则进入 ringfix 模块处理[1]。原文指出，ETKDG 虽能为大量分子生成合理结构，但脂肪环建模往往较差，常生成椅式与船式各半、或平伏与直立取代基各半的混合结果，而不顾空间位阻；作者还常观察到环结构处于既非椅式也非船式的高能张力状态，几何优化只能解决一部分[1]。为此，MolScrub 识别脂肪环片段（目前仅限六元环），并考虑取代基以确保生成合理构象[1]。

#### 2.3.1 船式构象转换为椅式构象

对于具有六个可旋转键的六元环，程序把船式构象转换为椅式，稠环或桥环等少数情况例外[1]。转换时选择环上六个原子之一翻转至环平面另一侧；与翻转原子及其相邻环原子相连的取代基都旋转和平移，以保持键合几何（图 4）[1]。因只需翻转一个原子，选择依据是最大化平伏位取代基数量并最小化模拟端基异构效应的惩罚项，相应指标 axial_likeliness 与 anomeric_penalty 见下文[1]。翻转引入的畸变随后由环枚举的最终能量最小化修正（图 1）[1]。

![fig4](figures/fig4.png)

**图 4｜** 船式构象向椅式构象的转换。ETKDG 生成船式构象（上）；通过翻转一个原子（绕相邻两个环原子定义的轴旋转）将其转换为椅式构象（中），与翻转原子相连的取代基也随之旋转；最后修正与翻转原子相邻环原子上的取代基，得到最终构象（下）

#### 2.3.2 直立与平伏取代基位置

环取代基的位置可由启发式评分（默认）或力场能量差确定[1]。启发式评分由 axial_likeliness 与 anomeric_penalty 驱动：前者在取代基处于直立（axial）位置时增大，并给原子数更多的取代基更高权重，多数分子中平伏（equatorial）取向明显更有利，故作为惩罚项使用[1]。后者考虑端基异构效应（anomeric effect）[26]的直立偏好，以环上 COCY 片段的二面角 $\theta$ 为变量（Y 为电负性取代基，O 为环杂原子）；作者表示该评分与其准原子轨道分析（quasi-atomic orbital analysis, QUAO）的初步数据一致[1]。另一途径是比较两个环翻转状态的能量：差值大于用户阈值时选较低者，小于阈值时两者都保留[1]。

#### 2.3.3 从一种椅式构象转换为另一种椅式构象

对于具有六个可旋转键的六元环，程序生成两种椅式构象，并选择取代基位置更好者；若环中只有五个可旋转键，椅式构象略微扭曲，但仍枚举两种椅式；若两者取代基位置同样好（原文称不太可能），则都返回[1]。

#### 2.3.4 胺的锥形反转

脂肪环内氮 sp³ 原子（即环胺）上的取代基位置独立于环翻转，程序考虑直立与平伏位置的所有组合，并按力场能量保留最有利的构象[1]。

## 3. 基准测试

原文报告，以下测试均针对 MolScrub 0.3.2 版，即写作时的当前版本[1]。

### 3.1 酸碱枚举

#### 3.1.1 数据集

为拟合和测试 pKa 模型，原文使用 Baltruschat 与 Czodrowski 整理的数据集[27]，实验 pKa 主要来自 ChEMBL25 与 DataWarrior[1]。该数据集只含单质子分子，每个分子只有一个 pKa 值，分子多样但不一定针对药物发现；作者筛选出酸碱反应规则能与给定分子及指定质子化原子匹配的结构，得到约 3300 个分子，80% 用于训练机器学习模型，其余用于测试[1]。

#### 3.1.2 基于规则的 pKa 预测

图 5 比较基于规则的预测 pKa 与测试集真实 pKa[1]。原文指出，规则 pKa 落入离散数值，误差相对较大（$\mathrm{RMSE} = 2.1$，图 5a）；但规则 pKa 的分布在平均意义上随真实 pKa 变化，按规则 pKa 分桶后，各桶中位数与实验值的相关系数为 0.71（图 5b）[1]。

![fig5](figures/fig5.png)

**图 5｜** 数据集中真实 pKa 与 MolScrub 规则所定义 pKa 的关系。左：原始数据；右：箱线图，表示预测 pKa 的中位数及其分布

#### 3.1.3 基于机器学习的 pKa 预测

作者测试了 scikit-learn 中的随机森林、XGBoost、LightGBM 与 Extra Trees 等树模型，它们都表现良好，其中 Extra Trees 结果最好；Extra Trees 与随机森林相似，但在单棵决策树分裂点选择上引入更多随机性，最终模型命名为 ETR1，作者预计随数据增加会训练更多模型[1]。图 6 汇总 ETR1 在测试数据上的评估：$\mathrm{RMSE}$ 为 0.78，$R^2$ 为 0.9，作者称拟合非常好、与更复杂的神经网络方法相当；按 pH 阈值分类酸性与碱性的 AUC 也接近 1[1]。

![fig6](figures/fig6.png)

**图 6｜** ETR1 模型在测试数据上的性能评估。（a）真实与预测 pKa 的相关性；（b）残差图与预测 pKa 的关系；（c）pH 阈值 7.4 下酸性与碱性预测的混淆矩阵；（d）若干 pH 阈值下的 ROC 曲线与 AUC 值

计算 ROC 曲线时，预测概率由标准逻辑函数给出，横轴按 pH 阈值平移，使 pKa 小于阈值的概率落在 0 与 0.5 之间（酸性、去质子化），大于阈值的概率落在 0.5 与 1 之间（碱性、质子化）[1]。作者提醒，这些指标看起来很有前景，但训练集与测试集来自同一数据集，且主要由单质子分子组成[1]。ETR1 起初难以处理一个基团的质子化显著影响相邻基团 pKa 的情形，作者认为这并不意外，因为此类分子不在训练集中且数据难以获得[1]。例如在哌嗪（图 7）中，两个胺基在未质子化时都为碱性，但一个被质子化后另一个变成酸性；中性 pH 下更有利的状态只有一个胺被质子化，而 ETR1 对两个胺预测出相同 pKa[1]。

![fig7](figures/fig7.png)

**图 7｜** 类哌嗪分子的质子化状态枚举

经过反复尝试，作者在训练集中加入少量类哌嗪分子便纠正了这一不足，使模型能区分两个胺基（预测的 pKa 见图 7）[1]；作者提出，未来版本应纳入更多多元质子（polyprotic）数据，并随边界情况持续更新[1]。

#### 3.1.4 互变异构

为评估互变异构枚举，原文使用 Dhaked、Guasch 与 Nicklaus 的 NIH 互变异构体数据库（Release 3，2021 年访问）[25]。每行包含一组相关互变异构体（多为成对），并按出现率由 0（未观察到）到 4（仅观察到）分类，1–3 为中间程度且数值越大越常见[1]。程序分别以组内每个互变异构体为输入运行枚举；输出互变异构体的出现率类别不低于 2 时视为命中[1]。以每个互变异构体为输入保证 SMARTS 反应在两个方向上都被测试；受化学基团过滤器影响，输入互变异构体可能包含也可能不包含在输出中；比较时忽略手性[1]。性能用精确率（命中数/生成互变异构体数）与召回率（命中数/出现率不低于 2 的互变异构体数）量化，见表 1[1]。

**表 1　MolScrub 在 NIH 互变异构体数据库上的枚举表现（以 RDKit 为基线）**

| 方法 | 化学基团过滤器 | 精确率 | 召回率 |
|---|---|---:|---:|
| RDKit（基线） | — | 0.10 | 0.82 |
| MolScrub（无过滤器） | — | 0.15 | 0.81 |
| MolScrub | 芳香原子、脂肪酰胺、丙酮（acetone）最多 | 0.32 | 0.50 |
| MolScrub | 芳香原子、脂肪酰胺、丙酮最多；苯胺鎓离子最少 | 0.33 | 0.50 |
| MolScrub | 芳香原子、脂肪酰胺最多；苯胺鎓离子最少；芳香酰胺最多；与芳香碳相连的亚胺、烯胺、烯醇最少 | 0.39 | 0.50 |

原文指出，化学基团过滤器以召回率为代价换取精确率：不使用过滤器时召回率与 RDKit 相近（0.82 对 0.81），精确率也更高（0.15 对 0.10）；采用最终的 6 个过滤器后，召回率为 0.50，精确率为 0.39[1]。作者说明，最终召回率相对较低，但在没有模型考虑互变异构体相对能量时，对接不稳定互变异构体不利，因为对接评分不考虑其较低的相对布居；每个互变异构体作为独立对接处理，数量增大会增加运行时间[1]。因此，作者开发化学基团过滤器以尽量减少不稳定互变异构体的枚举，在 NIH 数据库上获得了更高精确率[1]。

### 3.2 环构象生成

#### 3.2.1 数据集

为评估 MolScrub 生成准确三维结构的能力，原文使用 Mansimov 等[28]从结晶学开放数据库（Crystallographic Open Database, COD）整理的分子几何结构数据集；由于 MolScrub 只修改六元饱和环，数据集被筛选为含六元脂肪环的结构，共约 7,500 个[1]。

#### 3.2.2 与 ETKDG 的 RMSD 比较

图 8 给出 MolScrub 与经最小化的 ETKDG 构象生成方法[29]所生成三维结构的 RMSD（root-mean-square deviation，均方根偏差）差值分布，RMSD 相对晶体结构计算；负值表示 MolScrub 更接近晶体真实结构，正值表示 ETKDG 更准确[1]。计算时考虑可旋转单键的柔性：两者输出沿可旋转单键做旋转、平移与构象对齐；由于这些自由度通常也是对接（如 AutoDock）采样的自由度，该 RMSD 是使用这些结构作输入时对接可达到的最小 RMSD[1]。结果显示，对含六元环的分子，MolScrub 的 RMSD 更小，平均差值在启发式方法下为 −0.09 Å，在力场方法下为 −0.11 Å（图 8a、8c）[1]；相对均值差 0 Å 的单侧单样本 $t$ 检验 $p$ 值接近 0，原文据此认为差异显著[1]。

![fig8](figures/fig8.png)

**图 8｜** MolScrub 与 ETKDG 相对晶体结构的 RMSD 比较基准。左列（a、c）为原始 RMSD 差值，右列（b、d）为每次 100 个样本自举均值的分布；均值与 $p$ 值（单样本 $t$ 检验）由原始 RMSD 差值计算；上排（a、b）为采用启发式决策的 MolScrub，下排（c、d）为采用 MMFF94s 选择环构象的 MolScrub

#### 3.2.3 饱和环的正确性

原文指出，RMSD 比较结果很有前景，但比较三维结构正确性时 RMSD 可能有误导性[1]。较大有机分子若含许多柔性可旋转基团，可能发生“自我修正”而得到较低 RMSD（如带大柔性取代基的椅式环与船式环）；但在对接情境下，这种由对齐算法实现的自我修正在拥挤的结合口袋中可能无法实现[1]。因此作者认为有必要明确比较每种方法生成正确与错误构象的情况，不依赖平均指标[1]；图 9 给出 MolScrub“修正”ETKDG 错误环结构的例子[1]。

![fig9](figures/fig9.png)

**图 9｜** ETKDG 生成的环结构示例，包含 UFF 几何优化（左），以及同一结构经 MolScrub 处理后的结果（右）

图 10 直接比较数据集中约 400 个分子的子集：人工目检 ETKDG 或 MolScrub 生成的饱和环构象，检查取代基位置（直立对平伏）与环构象（椅式对船式），与晶体参考一致记为“1”，否则记为“0”[1]。图 10a 显示，ETKDG 约一半时间生成错误环构象；原文推测这是因为 ETKDG 以相近概率生成船式或椅式，未考虑椅式的有利程度大得多；原文报告 MolScrub 表现明显更好[1]。取代基位置也呈类似趋势（图 10b），MolScrub 生成正确结构的比例高于 ETKDG[1]。按取代基正确性查看 RMSD 分布（图 10c、10d），识别出正确结构时分布偏向零；ETKDG 预测错误结构时分布更均匀[1]。

![fig10](figures/fig10.png)

**图 10｜** 环结构相对晶体学参考的正确性。“0”表示预测错误，“1”表示预测正确；图 c 与 d 显示按取代基位置正确性（平伏/直立）划分的 RMSD 分布

#### 3.2.4 力场基准

原文还比较两种 RDKit 力场（UFF 与 MMFF94s）以及半经验扩展紧束缚（extended tight-binding, xTB）方法 GFn-xTB 基于能量差确定正确构象的准确性[1]。基准先计算环结构能量，再对同一结构做环翻转（平伏取代基全翻为直立，反之亦然）后计算能量；简化起见仅考虑单环结构[1]。比较方式为原始结构能量减去翻转结构能量，因此负能量差偏向原始构象（即晶体参考）；结果见图 11（MMFF94s）与图 12（UFF）[1]。图 11a 显示，多数情况下 xTB 与 MMFF94s 预测出相同有利结构，两者负能量差次数大致相同，xTB 略有优势；UFF 表现相似，对多数分子给出负能量差，甚至小幅超过 xTB（图 12）[1]。原文据此认为，UFF 与 MMFF94s 在区分有利与不利环构象上同样可靠，xTB 等半经验方法没有显著改进，与力场相当；作者指出仍有改进空间，但这些结果提示两者都是生成模拟输入三维坐标的良好选择，且 MolScrub 的模块化便于集成更多力场[1]。

![fig11](figures/fig11.png)

**图 11｜** 在选定晶体结构上评估 MMFF94s 力场相对 xTB 性能的基准。原始结构与“环翻转”结构之间的负能量差表示对原始结构的偏好（因而与实验一致）

![fig12](figures/fig12.png)

**图 12｜** 在选定晶体结构上评估 UFF 力场相对 xTB 性能的基准。原始结构与“环翻转”结构之间的负能量差表示对原始结构的偏好（因而与实验一致）

### 3.3 OpenBind EV-A71 2A 数据集上的位姿预测表现

为说明 MolScrub 构象相对纯 RDKit ETKDG 构象的好处，原文使用 OpenBind 联盟[30]的肠道病毒 2A 蛋白酶（enteroviral 2A protease, EV-A71 2A）位姿预测数据集，比较分别以 MolScrub 与 RDKit 准备输入配体的位姿预测[1]。纯 RDKit 流程为 ETKDGv3 后接 UFF 或 MMFF94s 最小化；MolScrub 同样使用 ETKDGv3 与 RDKit 最小化，但额外执行上述六元环修正[1]。数据集中许多配体在分子中心含脂肪六元环；错误的环构象会使 AutoDock Vina 难以或无法将多个取代基放到结合口袋中的正确位置[1]。作者还评估了最小化力场（UFF 与 MMFF94s）以及使用全部五个输入构象（OpenBind 作者的方式）[1]。

仅使用一个输入构象时（图 13 左面板），原文报告 MolScrub 相对纯 RDKit 有明显收益：MMFF94s 在两种准备方式下都优于 UFF，但使用 UFF 的 MolScrub 仍优于 ETKDG 加 MMFF94s 最小化[1]。使用全部五个输入构象并考虑其中 top-1 位姿（评分最高者）时（图 13 右面板），MolScrub 加 MMFF94s 仍最好，2 Å RMSD 截断值下成功率 67%；ETKDG 加 MMFF94s 最小化为 65%，紧随其后[1]。

数据集含 802 个蛋白—配体复合物，由 OpenBind 作者从 925 个初始晶体学结合事件中选出；一个受体（x4753）用 Meeko[31] 准备失败，留下 801 个[1]。配体从 SMILES 用 MolScrub v0.3.2 在 pH 7.4 下准备，输出五个构象并跳过互变异构体枚举；ETKDG 构象集由相同 SMILES 用 ETKDGv3 生成（同为五个构象）并最小化，使主要差别来自 MolScrub 的环修正[1]。受体用 reduce 质子化，以 Meeko 准备[1]。每个构象用 AutoDock Vina 1.2.7 对接到以晶体配体为中心的 25 Å 立方盒中，位姿合并后按 Vina 评分排序，与晶体配体的 RMSD 用 OpenStructure[32] 计算[1]。

![fig13](figures/fig13.png)

**图 13｜** Top-1 位姿预测成功率随 RMSD 截断值的变化。左面板中，5 个输入构象各自作为一个重复，绘出全部 5 个重复（各曲线高度重叠）；右面板中，Top-1 位姿从全部 5 个输入构象的对接输出中选出

### 3.4 运行时性能

原文报告，MolScrub 平均每分子每 CPU 核耗时 0.3 至 0.5 秒，最耗时的是构象生成；命令行脚本会利用可用 CPU 核对输入配体自动并行[1]。互变异构体枚举模块每分子每 CPU 核约耗时 0.02 秒，比近期开发的 MolTaut[33] 与 sPhysNet[34] 约快 300 倍[1]。原文同时说明，这些方法未针对批处理优化，测试在一台没有独立 GPU 的笔记本电脑上进行（GPU 可能加速其机器学习部分），且需要先生成三维构象[1]。作者认为更公平的比较是同样生成三维构象的完整 MolScrub 流程；在该比较下，MolScrub 在同一台笔记本、单个 CPU 上约快 20 倍，高通量能力使处理大型化学库成为可能[1]。

## 4. 结论

原文在结论中指出，该文介绍了新的开源三维构象生成工具 MolScrub；其目标是基于可靠的物理与化学原理，为对接或其他分子建模生成合理起点，不试图枚举全部可能低能构象与质子化状态[1]。效率、易用性与准确性是开发过程中的关键设计原则；MolScrub 可用于任何需要三维结构的应用，主要用于药物发现中的分子对接、虚拟筛选或分子动力学（molecular dynamics, MD）流程，并且是扩展并现代化 AutoDock 对接软件套件这一更大工作的一部分，该工作由基于结构的计算药物发现与设计资源（RCSD3）支持[1]。

MolScrub 可作 CLI 应用或通过 API 作 Python 模块使用，图形界面也在开发中；它在很大程度上依赖 RDKit 及其 ETKDG 构象生成实现，并在其上扩展了酸碱、互变异构与六元饱和环结构枚举，还包含若干启发式、算法以及一个新的 pKa 预测机器学习模型[1]。作者表示，基准测试显示生成的结构很有前景，MolScrub 在统计显著的意义上改进了 ETKDG 生成的初始结构，其 pKa 模型在训练集存在局限时也表现出很高准确性[1]。

作者说明，初期工作集中在提供快速且合理准确的 pKa 模型（ETR1）、可靠的饱和六元环几何结构与合理的互变异构状态；MolScrub 由其团队持续开发并已在内部使用多年[1]。作者提出，后续将回应社区反馈，处理诸如为边界情况与困难的多质子分子提供更好 pKa 模型、改进互变异构状态预测（基于力场、启发式或机器学习）等挑战，并探索更多力场以改进困难与非常规环构象的生成、更好地描述端基异构效应[1]。作者预计，MolScrub 将顺利集成到各种需要三维构象生成与质子化状态枚举的计算化学流程中，尤其是受益于少量枚举状态的应用[1]。

## 参考资料

[1] Mato J, Santos-Martins D, Llanos M, Hall P R, Forli S. MolScrub: An Open-Source Tool to Generate Conformers and Protonate Drug-like Molecules. Journal of Chemical Information and Modeling, 2026. https://doi.org/10.1021/acs.jcim.6c02799

[2] Tingle B I, et al. ZINC-22—A Free Multi-Billion-Scale Database of Tangible Compounds for Ligand Discovery. Journal of Chemical Information and Modeling, 2023, 63(4): 1166–1176. https://doi.org/10.1021/acs.jcim.2c01253

[3] Trott O, Olson A J. AutoDock Vina: Improving the Speed and Accuracy of Docking with a New Scoring Function, Efficient Optimization, and Multithreading. Journal of Computational Chemistry, 2010, 31(2): 455–461. https://doi.org/10.1002/jcc.21334

[4] Lyu J, et al. Ultra-Large Library Docking for Discovering New Chemotypes. Nature, 2019, 566(7743): 224–229. https://doi.org/10.1038/s41586-019-0917-9

[5] Wang Z, et al. Small-Molecule Conformer Generators: Evaluation of Traditional Methods and AI Models on High-Quality Data Sets. Journal of Chemical Information and Modeling, 2023, 63(21): 6525–6536. https://doi.org/10.1021/acs.jcim.3c01519

[6] McNutt A T, et al. Conformer Generation for Structure-Based Drug Design: How Many and How Good? Journal of Chemical Information and Modeling, 2023, 63(21): 6598–6607. https://doi.org/10.1021/acs.jcim.3c01245

[7] Ruiz-Carmona S, et al. rDock: A Fast, Versatile and Open Source Program for Docking Ligands to Proteins and Nucleic Acids. PLoS Computational Biology, 2014, 10(4): e1003571. https://doi.org/10.1371/journal.pcbi.1003571

[8] Allen W J, et al. DOCK 6: Impact of New Features and Current Docking Performance. Journal of Computational Chemistry, 2015, 36(15): 1132–1156. https://doi.org/10.1002/jcc.23905

[9] Rarey M, Kramer B, Lengauer T, Klebe G. A Fast Flexible Docking Method Using an Incremental Construction Algorithm. Journal of Molecular Biology, 1996, 261(3): 470–489. https://doi.org/10.1006/jmbi.1996.0477

[10] Huey R, Morris G M, Olson A J, Goodsell D S. A Semiempirical Free Energy Force Field with Charge-Based Desolvation. Journal of Computational Chemistry, 2007, 28(6): 1145–1152. https://doi.org/10.1002/jcc.20634

[11] Eberhardt J, Santos-Martins D, Tillack A F, Forli S. AutoDock Vina 1.2.0: New Docking Methods, Expanded Force Field, and Python Bindings. Journal of Chemical Information and Modeling, 2021, 61(8): 3891–3898. https://doi.org/10.1021/acs.jcim.1c00203

[12] Santos-Martins D, et al. Accelerating AutoDock 4 with GPUs and Gradient-Based Local Search. Journal of Chemical Theory and Computation, 2021, 17(2): 1060–1073. https://doi.org/10.1021/acs.jctc.0c01006

[13] Landrum G, et al. RDKit: 2025_09_6 (Q3 2025) Release. Zenodo, 2026. https://doi.org/10.5281/zenodo.591637

[14] O'Boyle N M, et al. Open Babel: An Open Chemical Toolbox. Journal of Cheminformatics, 2011, 3(1): 33. https://doi.org/10.1186/1758-2946-3-33

[15] Ropp P J, et al. Gypsum-DL: An Open-Source Program for Preparing Small-Molecule Libraries for Structure-Based Virtual Screening. Journal of Cheminformatics, 2019, 11(1): 34. https://doi.org/10.1186/s13321-019-0358-3

[16] Wang S, Witek J, Landrum G A, Riniker S. Improving Conformer Generation for Small Rings and Macrocycles Based on Distance Geometry and Experimental Torsional-Angle Preferences. Journal of Chemical Information and Modeling, 2020, 60(4): 2044–2058. https://doi.org/10.1021/acs.jcim.0c00025

[17] Rappe A K, Casewit C J, Colwell K S, Goddard W A, Skiff W M. UFF, a Full Periodic Table Force Field for Molecular Mechanics and Molecular Dynamics Simulations. Journal of the American Chemical Society, 1992, 114(25): 10024–10035. https://doi.org/10.1021/ja00051a040

[18] Halgren T A. MMFF VI. MMFF94s Option for Energy Minimization Studies. Journal of Computational Chemistry, 1999, 20(7): 720–729. https://doi.org/10.1002/(SICI)1096-987X(199905)20:7%3C720::AID-JCC7%3E3.0.CO;2-X

[19] Wang Y, et al. End-to-End Differentiable Construction of Molecular Mechanics Force Fields. Chemical Science, 2022, 13(41): 12016–12033. https://doi.org/10.1039/D2SC02739A

[20] Abarbanel O D, Hutchison G R. QupKake: Integrating Machine Learning and Quantum Chemistry for Micro-pKa Predictions. Journal of Chemical Theory and Computation, 2024, 20(15): 6946–6956. https://doi.org/10.1021/acs.jctc.4c00328

[21] Geurts P, Ernst D, Wehenkel L. Extremely Randomized Trees. Machine Learning, 2006, 63(1): 3–42. https://doi.org/10.1007/s10994-006-6226-1

[22] Pedregosa F, et al. Scikit-learn: Machine Learning in Python. Journal of Machine Learning Research, 2011, 12: 2825–2830. https://jmlr.org/papers/v12/pedregosa11a.html

[23] Dhaked D K, Ihlenfeldt W-D, Patel H, Delannée V, Nicklaus M C. Toward a Comprehensive Treatment of Tautomerism in Chemoinformatics Including in InChI V2. Journal of Chemical Information and Modeling, 2020, 60(3): 1253–1275. https://doi.org/10.1021/acs.jcim.9b01080

[24] Ihlenfeldt W D, Takahashi Y, Abe H, Sasaki S. Computation and Management of Chemical Properties in CACTVS: An Extensible Networked Approach Toward Modularity and Compatibility. Journal of Chemical Information and Computer Sciences, 1994, 34(1): 109–116. https://doi.org/10.1021/ci00017a013

[25] Dhaked D K, Guasch L, Nicklaus M C. Tautomer Database: A Comprehensive Resource for Tautomerism Analyses. Journal of Chemical Information and Modeling, 2020, 60(3): 1090–1100. https://doi.org/10.1021/acs.jcim.9b01156

[26] Wiberg K B, Bailey W F, Lambert K M, Stempel Z D. The Anomeric Effect: It's Complicated. The Journal of Organic Chemistry, 2018, 83(9): 5242–5255. https://doi.org/10.1021/acs.joc.8b00707

[27] Baltruschat M, Czodrowski P. Machine Learning Meets pKa. F1000Research, 2020, 9: 113. https://doi.org/10.12688/f1000research.22090.2

[28] Mansimov E, Mahmood O, Kang S, Cho K. Molecular Geometry Prediction Using a Deep Generative Graph Neural Network. Scientific Reports, 2019, 9(1): 20381. https://doi.org/10.1038/s41598-019-56773-5

[29] Riniker S, Landrum G A. Better Informed Distance Geometry: Using What We Know To Improve Conformation Generation. Journal of Chemical Information and Modeling, 2015, 55(12): 2562–2574. https://doi.org/10.1021/acs.jcim.5b00654

[30] Nelen J, et al. The First OpenBind Release: An Open Experimental Structure–Affinity Dataset and Benchmark for Structure-Based AI. 2026. https://doi.org/10.64898/2026.08.27.747600

[31] Santos-Martins D, et al. Meeko: Molecule Parametrization and Software Interoperability for Docking and Beyond. Journal of Chemical Information and Modeling, 2025, 65(24): 13045–13050. https://doi.org/10.1021/acs.jcim.5c02271

[32] Biasini M, et al. OpenStructure: An Integrated Software Framework for Computational Structural Biology. Acta Crystallographica Section D: Biological Crystallography, 2013, 69(5): 701–709. https://doi.org/10.1107/S0907444913007051

[33] Pan X, et al. MolTaut: A Tool for the Rapid Generation of Favorable Tautomer in Aqueous Solution. Journal of Chemical Information and Modeling, 2023, 63(7): 1833–1840. https://doi.org/10.1021/acs.jcim.2c01393

[34] Pan X, Zhang X, Xia S, Zhang Y. Fast and Accurate Prediction of Tautomer Ratios in Aqueous Solution via a Siamese Neural Network. Journal of Chemical Theory and Computation, 2025, 21(6): 3132–3141. https://doi.org/10.1021/acs.jctc.5c00041

## Others

祝好~