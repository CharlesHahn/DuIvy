# JCTC | MCSwell：结合位点水合的热力学表征

**题目**：《MCSwell：结合位点水合的热力学表征》（*MCSwell: Thermodynamic Characterization of Binding Site Hydration*）
**期刊**：*Journal of Chemical Theory and Computation*（JCTC，ACS），2026 年
**发表时间**：2026 年 12 月 24 日在线发表（暂无卷期页码）
**第一作者**：Niccolò Bruciaferri（Department of Integrative Structural and Computational Biology, The Scripps Research Institute, La Jolla, California, USA）
**通讯作者**：Manuel A. Llanos（The Scripps Research Institute；mllanos@scripps.edu）、Stefano Forli（The Scripps Research Institute；forli@scripps.edu）
**DOI**：10.1021/acs.jctc.6c01511　**PMID**：43240056

## 摘要

蛋白质结合位点中的水分子在配体识别中发挥核心作用：它们介导具有稳定效应的相互作用，并在被置换时带来去溶剂化罚分。由于实验确定的水分子位置往往存在不确定性，且尚无单个水分子自由能的直接实验测量，可靠识别水合位点并量化其热力学贡献仍然困难。分子动力学（MD）模拟常用于表征结合位点水合，但动力学势垒和高昂的计算成本限制了这类模拟对埋藏或部分遮蔽位点的采样能力。作者提出了 GPU 加速的巨正则蒙特卡洛（GCMC）方法 MCSwell，用于高效采样蛋白质结合位点中的水分子。借助快速的插入和删除移动，MCSwell 能够稳健地识别溶剂暴露和埋藏的水合位点，并在严格的统计力学框架下估计这些位点的热力学有利程度。该方法高度可配置，并提供轻量的 Python 接口，便于接入基于结构的药物发现流程。

作者在多个蛋白质体系中评估了 MCSwell，将其结果与 MD 模拟所得的水合模式及此前报道的蒙特卡洛（MC）方法 WaterKit 所得结果进行比较。MCSwell 达到了相当的精度，同时将计算耗时从数小时缩短至数分钟，使快速、系统地分析水合位点成为可能。作者指出，这些结果表明，MCSwell 可作为一种高效工具，用于分子设计中的结合位点水合建模。

![graphical_abstract](figures/graphical_abstract.png)

**图摘要｜** MCSwell 采用巨正则蒙特卡洛方法对蛋白质结合位点中的水分子进行采样

## 1. 结合位点水合与现有计算方法

论文开篇指出，蛋白质结合位点中的水分子通过介导稳定相互作用并在被置换时贡献去溶剂化罚分，在配体识别中发挥核心作用：部分水分子形成稳定的氢键网络，在配体与受体之间桥接相互作用，另一些则必须被置换才能让配体结合[1][2][3]。移除紧密结合的水分子会带来显著的去溶剂化罚分，保留桥接水分子则能够稳定配体结合，并在配体优化过程中拓展可及的化学空间[1][2][3]。作者据此认为，准确识别水合位点并量化其热力学贡献是理性药物设计的基础[1][3]。

实验测定的水位置往往存在较大不确定性。作者提到，X 射线晶体学中观测到的水分子会受晶体堆积效应、分辨率限制、低温条件和精修方案的影响，冷冻电子显微镜（cryo-electron microscopy, cryo-EM）则通常不能直接分辨单个水分子[1][4]。作者还指出，尽管水合位点的热力学是结合能量学的核心内容，目前却没有实验技术能够测量蛋白质结合位点中单个水分子的自由能[1][5]。

过去十年，研究者发展了大量计算方法来预测紧密结合水分子的位置与热力学性质。使用最广的计算途径是分子动力学（molecular dynamics, MD）模拟：分析长轨迹识别持久存在的水分子，再对模拟帧中的水位置聚类来推断水合位点（hydration site），高密度区域对应有利的水结合位置；一种常见做法是用网格非均匀溶剂化理论（Grid Inhomogeneous Solvation Theory, GIST）估计高密度区域中水的热力学性质[1][6][7]。作者指出，这一策略对溶剂暴露区域有效，但在埋藏或部分遮蔽的位点常常失效，因为常规 MD 在可及的模拟时间尺度内很少能越过动力学势垒，使水分子进入疏水空腔[1][7][8]。

为应对这些限制，研究者发展了将 MD 与蒙特卡洛（Monte Carlo, MC）采样结合的杂化方法，通常能够得到改善的水合模式；这些方法的计算需求仍然较高，完全水合一个靶标可能需要数小时模拟时间[1][7][8][9]。另一条途径是巨正则蒙特卡洛（Grand Canonical Monte Carlo, GCMC），该框架用于巨正则系综采样已有四十余年[10][11]；将其应用于生物分子体系，能够显著提高配体结合自由能计算的精度，尤其是在常规模拟对结合位点水分子的置换缓慢或不完全、从而带来较大误差的情形下[9][12][8]。

作者提出了基于 GCMC、面向 GPU 高效运行的水合位点刻画方法 MCSwell。它借助快速的插入与删除移动，稳健地识别溶剂暴露与埋藏两类水合位点，并在严格的统计力学框架内估计其热力学有利程度；方法可通过配置文件高度定制，并提供轻量 Python 接口，用于接入基于结构的药物发现流程[1]。作者将 MCSwell 与 MD 导出的水合模式以及 WaterKit 进行比较；WaterKit 是此前报道的另一种基于 MC 的方法，利用 GIST 估计水的自由能[1][13]。作者报告，MCSwell 达到与这些方法相当的精度，同时把计算成本从数小时降至数分钟[1]。

## 2. 巨正则蒙特卡洛的理论框架

GCMC 在巨正则系综中采样：化学势（chemical potential, $\mu$）、体积 $V$ 与温度 $T$ 保持恒定，粒子数 $N$ 可以涨落[1][10][11]。粒子数为 $N$、坐标为 $\mathbf{R}^N$ 的构型，其平衡概率为 $\pi(N, \mathbf{R}^N) \propto [\frac{1}{N!\Lambda^{3N}}]\cdot\exp[\beta(\mu N - U(\mathbf{R}^N))]$，其中 $U(\mathbf{R}^N)$ 为体系势能，$\Lambda$ 为热德布罗意波长，$\beta = 1/(k_{\mathrm{B}} T)$，$k_{\mathrm{B}}$ 为玻尔兹曼常数[1]。

GCMC 通过三类移动产生构型：粒子平移（位移）、粒子插入与粒子删除；试探移动按 Metropolis–Hastings 准则接受或拒绝，以保证对巨正则分布的详细平衡[1][9]。在采样体积 $V$ 内随机位置插入粒子时，接受概率为 $\min[1, (\frac{1}{N+1})\cdot e^B\cdot e^{-\beta\Delta U}]$，其中 $N$ 为尝试移动前的粒子数，$\Delta U$ 为插入引起的势能变化；删除随机选中的粒子时，接受概率为 $\min[1, N\cdot e^{-B}\cdot e^{-\beta\Delta U}]$，$\Delta U$ 为删除引起的势能变化[1]。位移移动把随机选中的粒子移到新位置，接受概率为 $\min[1, e^{-\beta\Delta E}]$，$\Delta E$ 为粒子位移前后的能量差[1]。

插入与删除概率中的 $B$ 为 Adams 参数（Adams parameter）[10][11]，定义为 $B = \beta\mu + \ln(\frac{V_{\mathrm{GCMC}}}{\Lambda^3})$，其中 $\mu$ 为化学势，$V_{\mathrm{GCMC}}$ 为尝试 GCMC 移动的区域体积[1]。当模拟与本体水处于平衡的水时，对应的 Adams 参数为 $B_{\mathrm{equil}} = \beta\mu'_{\mathrm{sol}} + \ln(\frac{V_{\mathrm{GCMC}}}{V_0})$，其中 $\mu'_{\mathrm{sol}}$ 为水的超额化学势（excess chemical potential），$V_0$ 为水的标准态体积；作者采用此前报道的数值：$\mu'_{\mathrm{sol}} = -6.09$ kcal/mol，$V_0 = 30.345$ Å³[1][8][14]。超额化学势表示单个水分子的水合自由能；这些参数依赖所用水模型，默认水模型为 TIP3P[1][15][16]。

## 3. MCSwell 的工作流程与采样

模拟开始前，输入结构先经 PDBFixer 清理，以保证原子命名一致、质子化状态合理以及整体结构完整；所有原子随后使用 OpenMM 力场参数化[1][17]。存在小分子配体时，用户可以显式指定其力场；默认情况下，蛋白质原子采用 Amber ff14SB 力场[18]，小分子采用 espaloma 力场[19]，水模型为 TIP3P[1][15][16]。MCSwell 是在用户定义的矩形盒子内运行的模块化流程，盒子的中心与 $x$、$y$、$z$ 方向尺寸由配置文件指定；流程包含采样（Sampling）与热力学分析（Thermodynamic Analysis）两个主要部分[1]。

采样阶段使用前述 GCMC 算法，包含水分子插入、删除与位移三类移动，位移包括已有水分子的平移与转动；每类移动以相同概率（33.3%）被选中[1]。模拟过程中受体保持刚性；插入移动仅限在距蛋白质表面一定截断距离以内的区域，默认截断为 9 Å，所报告的模拟即采用该默认值；删除与位移移动可在模拟盒内任意位置发生[1]。每个化学势独立模拟用户设定的 epoch 数，每个 epoch 对应一次 MC 移动；在初始平衡阶段之后，生产阶段周期性保存体系快照，平衡 epoch 数与快照保存频率均由用户控制[1]。作者根据测试指出，生产阶段较合适的 MC 步数在千万量级[1]。

## 4. 热力学分析：水合位点识别与自由能估计

水合位点自由能用巨正则积分（Grand Canonical Integration, GCI）估计[1][12]。为进行 GCI 分析，需要在一系列化学势 $\mu$ 下分别运行独立的 GCMC 模拟，$\mu$ 的取值由配置文件指定；默认设置包含 41 个化学势，覆盖 −38.0 至 2.0 kcal/mol，作者报告的结果在该范围下以 1.0 kcal/mol 为步长生成[1]。每次模拟中，采样得到的水氧位置被累加到体素（voxel）间距为 0.375 Å 的三维网格上，形成空间水密度图。离散水合位点的识别按如下步骤进行：先用高斯滤波（Gaussian filter）对密度图平滑[20]，再丢弃低于指定百分位阈值（默认第 90 百分位）的体素；在超过阈值的体素中，若其密度值高于 3×3×3 邻域内其余体素，则取为密度极大值；为避免网格离散化与平滑造成的重复识别，相距 1.4 Å 以内的邻近峰用基于距离的并查集（union-find）聚类合并，每个簇的位点位置定义为组成峰按密度加权的质心，使最终位点中心反映水合区域内最可能的氧位置[1][20]。

对每个识别出的位点，按 ProtoMS 的独立位点约定（independent-site convention）计算占据概率随化学势的变化：对于给定 $\mu$，分析全部对应模拟快照，把每个观测到的水氧分配到 2.4 Å 截断内最近的位点中心[1][21]。为满足每个水合位点在每帧至多被一个水分子占据的物理约束，当多个水落入同一位点的截断范围时只保留最近的一个，从而使位点占据率不超过 100%[1]。位点 $s$ 在化学势 $\mu_i$ 下的占据概率定义为该位点被占据的帧所占比例：$p(s, \mu_i) = (\frac{1}{N_i}) \sum_f I(s, f, \mu_i)$，其中 $N_i$ 为该 $\mu_i$ 下分析的帧数，若位点 $s$ 在第 $f$ 帧被占据则指示函数 $I(s, f, \mu_i)$ 取 1，否则取 0[1]。

每个水合位点的自由能参数 $\varepsilon$ 由理想独立位点巨正则关系反推：$\text{n̄}(\mu) = \exp[\beta(\mu - \varepsilon)]$，其中 $\text{n̄}(\mu)$ 为化学势 $\mu$ 下的平均位点占据数[1]。对每个位点，$\varepsilon$ 只在占据数超过下限阈值 $p_{\mathrm{low}}$ 的化学势下计算，以避免低占据时的数值不稳定；最终水合位点自由能报告为满足该阈值的各化学势结果的平均值：$\langle\varepsilon\rangle = (\frac{1}{N}) \sum [\mu - k_{\mathrm{B}} T \ln \text{n̄}(\mu)]$，其中求和遍历所有满足 $\text{n̄}(\mu) > p_{\mathrm{low}}$ 的化学势，$N$ 为这些化学势的个数[1]。

![fig1](figures/fig1.png)

**图 1｜** MCSwell 工作流程概览。采样阶段对一系列不同化学势运行 GCMC 模拟，包含插入、删除与位移三种移动，按设定 epoch 数运行并保存快照；热力学分析阶段通过密度峰聚类识别水合位点，再构建跨化学势的滴定曲线，并用 GCI 估计自由能

## 5. GPU 实现

MCSwell 的采样模块用 C++ 编写，并使用 CUDA 在 GPU 上加速[1]。MCSwell 提供统一的 Atom 抽象，在 Python 接口与 C++ 接口之间建立一一对应关系，使完整参数化的体系能从 Python 前端传递到 C++ 后端[1]。在 GPU 上，程序构造模拟盒子，并为每个化学势 $\mu$ 启动一个独立的 GCMC 模拟；每个模拟被分配到一个独立的计算块（block），因此不同化学势的采样可以同时进行且彼此完全解耦[1]。

能量计算是 MC 模拟的主要计算瓶颈之一，因为每次试探移动都需要计算能量以判断接受或拒绝。为降低这一开销，每个计算块内的能量计算在 512 个线程（thread）间并行：每个线程计算单个原子与体系其余部分的相互作用能贡献，再通过并行规约得到总能量；这种细粒度并行显著降低了单次 MC 步的挂钟时间[1]。生产阶段中，模拟快照直接写入 GPU 全局内存；全部模拟结束后，累积数据传回主机端，每个快照序列化为一帧并保存，用于后续分析[1]。

![fig2](figures/fig2.png)

**图 2｜** 采样模块的 GPU 实现示意。每个 block 对应一个不同的化学势 $\mu$（$1\ldots M$），同一 block 内的线程（$1\ldots N$）按体系中的原子数并行计算能量

## 6. 基准体系与模拟设置

作者在两个互补的任务上评估 MCSwell：水合位点放置（water placement）与水合自由能估计（hydration free-energy estimation），两个任务使用独立的数据集，分别评估位置识别与自由能估计的表现[1]。放置基准比较 MCSwell 与 WaterKit 预测的水合位点，参比来自 MD 模拟：先运行受约束的 MD，再对轨迹做 GIST 分析，随后用 WaterKit 的水合位点分析协议从 GIST 密度图中识别水合位点；WaterKit 的预测按其原始文献的标准流程生成[1][6][13]。

放置基准使用四个蛋白–配体系统，其结合位点含有在结构与功能上保守的水分子：热休克蛋白 90（heat shock protein 90, HSP90；PDB ID：1UYG）、HIV-1 蛋白酶（HIV-1 protease；PDB ID：2ZYE）、小柱孢酮脱水酶（scytalone dehydratase；PDB ID：5STD）与链霉亲和素（streptavidin；PDB ID：1STP）[1]。只考虑距结合配体 5 Å 以内的水，四个靶标合计 139 个水；预测位点与 MD 参比位点的匹配截断为 1.5 Å，性能用精确率（positive predictive value, PPV）与召回率（true positive rate, TPR）衡量，即 $\frac{\mathrm{TP}}{\mathrm{TP}+\mathrm{FP}}$ 与 $\frac{\mathrm{TP}}{\mathrm{TP}+\mathrm{FN}}$[1]。由于 MD 与 WaterKit 共用同一位点识别步骤，而 MCSwell 使用另一套流程，作者指出该基准评估的是端到端流程的表现，并未单独分离采样或位点识别等环节[1]。

参比 MD 模拟使用 OpenMM 8.2[17]，蛋白质采用 Amber ff14SB 力场[18]，配体采用 Espaloma 0.3.2 力场[19]，水模型为 TIP3P[15][16]；长程静电用粒子网格 Ewald（Particle Mesh Ewald, PME）方法计算，实空间截断为 10 Å[22]，Langevin 动力学使用 Langevin 中间积分器，摩擦系数为 1 ps⁻¹[23]。结构先经 Reduce 质子化并人工检查，保留全部晶体水，去除辅因子与离子；HIV-1 蛋白酶 Asp25 以中性形式（ASH）建模[1]。平衡之后进行三次 100 ns 的定容定温（NVT）生产模拟，每 2 ps 保存一帧，每个重复丢弃前 20% 的帧作为预烧（burn-in），处理剩余 40,000 帧；GIST 计算使用 AmberTools24 中的 CUDA 实现，网格为 48×48×48 点，以配体中心或质心为中心[1][24]。

WaterKit 模拟采用原始文献的默认设置，从平衡 MD 轨迹提取初始结构，以配体和结合位点为中心设置 65×65×65 个网格点、间距 0.375 Å 的立方盒子（边长约 24 Å），共生成 10,000 帧，随后用 OpenMM 做能量最小化；最小化中蛋白质非氢原子被 2.5 kcal mol⁻¹ Å⁻² 的谐振力常数约束，水分子可自由移动，共进行 100 步，非键截断为 9 Å，不使用周期性边界条件；这些模拟在第 13 代 Intel Core i9-13900 CPU 上运行[1][13]。

自由能基准的数据来自 Barillari 等整理的复制交换热力学积分（replica exchange thermodynamic integration, RETI）结果；作者最初从中选取 47 个数据点进行比较，涵盖 HIV-1 蛋白酶、神经氨酸酶（neuraminidase）、凝血因子 Xa（factor Xa）、小柱孢酮脱水酶、胰蛋白酶（trypsin）与 OppA 六个蛋白体系，每个体系包含多个晶体结构中的能量相关水合位点[1][25]。排除神经氨酸酶中因 X 射线晶体学缺少电子密度且 RETI 自由能为正的 Water B，以及 OppA 1JEV 结构中的 Water I 后，最终数据集保留 45 个数据点[1]。作者沿用 Barillari 等的水命名约定，并额外加入牛胰蛋白酶抑制剂（bovine pancreatic trypsin inhibitor, BPTI）作为测试体系，其中的水命名为 Wat X[1][25]。

MCSwell 的自由能基准沿用 Barillari 等的准备流程，配体质子化状态与总电荷按原研究设定；蛋白质原子采用 Amber ff14SB[18] 取代 Amber 99 力场（作者指出前者改进了主链二面角与侧链的处理），小分子采用通用 Amber 力场（General Amber Force Field, GAFF2）[26]，部分电荷用 AM1-BCC 方法计算[27][28]。作者测试了 TIP3P 与 TIP4P 两种水模型，确认了此前报道的二者性能差异[29]，并因 TIP3P 与基准数据集的相关性更好（补充材料 Figure S1）而选用该模型[1][15][16]。

采样参数方面，默认插入截断为距目标原子 9 Å，允许水放置到第三水合层；平衡化学势设为 −6.09 kcal/mol[8][14]。每个体系在 NVIDIA RTX 5000 Ada GPU 上运行总计 5500 万个 MC epoch，前 500 万个用于平衡，后 5000 万个用于生产；生产阶段每个模拟保存 1000 个快照[1]。化学势范围为 −38.0 至 2.0 kcal/mol（含端点），步长 1.0 kcal/mol，共 41 个；模拟盒围绕配体原子坐标定义，各方向外加 ±10 Å 缓冲；每个靶标做三次重复[1]。放置基准的数据集在无配体条件下模拟，初始结构来自平衡的 MD 模拟，使用 32×32×32 Å 的立方盒、Amber ff14SB 与 TIP3P，同样以三次重复运行 5500 万 epoch，并使用相同的平衡/生产方案与化学势范围[1]。

## 7. 水合位点放置表现

作者报告，MCSwell 与 WaterKit 在四个体系上的总体表现相当，差异反映两者底层物理模型的不同[1]。在 HIV-1 蛋白酶与 HSP90 中，两种方法的召回率接近：HIV-1 蛋白酶均为 0.746，HSP90 均为 0.708；MCSwell 的精确率更高，在 HIV-1 蛋白酶为 0.771（WaterKit 为 0.627），在 HSP90 为 0.840（WaterKit 为 0.642）[1]。作者认为，这两个靶标具有边界清晰、水合结构有序的结合口袋，两种方法都能可靠地捕获这些位点，而 MCSwell 倾向于保留其中最稳定的水合位点[1]。

![fig3](figures/fig3.png)

**图 3｜** WaterKit（红）与 MCSwell（蓝）回收 MD 水合位点的成功率。误差棒表示每个体系三次重复计算的标准误

**表 1　MCSwell 与 WaterKit 在四个基准蛋白体系上的水合位点预测精确率与召回率**

| 靶标 | PPV（MCSwell） | TPR（MCSwell） | PPV（WaterKit） | TPR（WaterKit） |
|---|---:|---:|---:|---:|
| HIV-1 蛋白酶 | 0.771 ± 0.025 | 0.746 ± 0.016 | 0.627 ± 0.030 | 0.746 ± 0.027 |
| HSP90 | 0.840 ± 0.089 | 0.708 ± 0.090 | 0.642 ± 0.027 | 0.708 ± 0.018 |
| 小柱孢酮脱水酶 | 0.778 ± 0.003 | 0.700 ± 0.075 | 0.569 ± 0.049 | 0.442 ± 0.052 |
| 链霉亲和素 | 0.817 ± 0.060 | 0.717 ± 0.058 | 0.729 ± 0.047 | 0.850 ± 0.050 |

注：共考虑距结合配体 5 Å 以内的 139 个水，匹配截断为 1.5 Å；表中数值为作者报告的均值 ± 误差，图 3 误差棒为三次重复计算的标准误[1]。

作者将小柱孢酮脱水酶视为更具挑战的情形：MCSwell 的召回率与精确率均高于 WaterKit，分别为 0.700 与 0.778，WaterKit 则为 0.442 与 0.569[1]。在无配体条件下，两种方法都找回了对配体结合必不可少的两个晶体水；其余差异反映两者对内部水网络组织方式的预测不同[1]。作者解释，WaterKit 依赖没有温度的能量最小化，限制了水的移动性与重排，从而给出更刚性的水合模式；MCSwell 则采样更广的构型系综，并选择性地稳定能量上有利的位点[1]。

作者指出，两种方法差异最大的体系是链霉亲和素，其结合口袋高度暴露于溶剂。在该体系中，WaterKit 的召回率更高（0.850），精确率更低（0.729）；MCSwell 的召回率为 0.717，精确率为 0.817[1]。作者认为，WaterKit 较高的召回率反映它能够重现 MD 水合系综中更大比例的水，包括与本体溶剂强耦合的弱结合水；MCSwell 则选择性保留与有利结合自由能相关的水，得到较低的召回率与始终较高的精确率[1]。

作者进一步讨论了如何理解 MD 参比。WaterKit 的水合位点分析较为宽松，MD 水合模式同时包含紧密结合、具有功能相关性的水以及大量瞬态或类本体（bulk-like）水，在溶剂暴露区域尤为明显；对于以识别紧密结合水为目标的方法，与 MD 完全一致既不符合预期，也未必可取[1]。MCSwell 明确以识别紧密结合水合位点为目标，并用 GCI 估计其溶剂化自由能；类本体水被赋予不利或接近零的结合自由能，因此较少被保留为稳定位点[1]。作者认为，所有体系上较高的精确率表明 MCSwell 预测的水倾向于对应物理上真实的水合位点，并未停留在瞬态的 MD 涨落上[1]。

作者结合图 4，将 MCSwell 与 MD 识别的水合位点同晶体结构中的关键水合位置进行了对照。MCSwell 能够匹配全部关键结构水，包括晶体学确定的水以及已知参与配体结合的水：在链霉亲和素中，水合位点重现了被生物素双环核心置换的五元环状结构（图 4d）；在小柱孢酮脱水酶中，晶体水 537 可被 cyanocinnoline 类抑制剂置换（图 4c）；在 HIV-1 蛋白酶中，水 301 以及配体酰胺氧附近起桥接作用的水被识别，同时预测到一簇弱结合水会被配体的氨基叔丁基置换（图 4a）；在 HSP90 结合位点中，紧密结合的晶体水以及会被配体腺嘌呤核心或疏水链置换的水也得到体现（图 4b）[1]。

![fig4](figures/fig4.png)

**图 4｜** MD（绿色）与 MCSwell（青色）识别的水合位点与晶体结构中关键水合位置的对照。(a) HIV-1 蛋白酶（PDB: 2ZYE）中的晶体水 301（棒状表示）与 MD（绿色）、MCSwell（青色）结果的比较；(b) HSP90（PDB: 1UYG）中 4 个晶体水（nb-sphere 表示，红色），已知其对配体结合必不可少；(c) 小柱孢酮脱水酶（PDB: 5STD）由两个晶体水（红色）表征，它们配位并稳定配体与蛋白质之间的相互作用；(d) MD 模拟与 MCSwell 重现链霉亲和素配体结合位点（PDB: 1STP）中五元环状结构（由水合位点构成）的能力

## 8. 水合自由能与 RETI 的比较

图 5 展示 MCSwell 预测的水合自由能（$\Delta G$）与 RETI 参比值在水合位点一对一匹配下的相关性；比较只纳入以 90% 密度峰截断识别出的位点，最终在多个蛋白体系中分析 45 个匹配水合位点[1]。作者报告，预测的水合自由能与 RETI 参比值呈中等强度但具有统计显著性的相关：Pearson 相关系数 $r = 0.753$，决定系数 $R^2 = 0.57$，均方根误差（root-mean-square error, RMSE）为 2.23 kcal/mol，平均绝对误差（mean absolute error, MAE）为 1.83 kcal/mol；图 5 同时给出 Kendall $\tau$ 系数为 0.544（$n = 45$）[1]。作者认为，考虑到两种协议的根本差异，相关性不完美并不意外[1]。

![fig5](figures/fig5.png)

**图 5｜** MCSwell 预测的水合自由能与 RETI 参比值的相关性。散点比较全部靶标中一对一匹配的水合位点，仅纳入以 90% 密度峰截断识别的位点；黑色实线为理想 $y = x$ 对应，阴影带表示 ±1 与 ±2 kcal/mol 的偏差；纵向误差棒为三次 MCSwell 重复模拟所得 $\Delta G$ 的标准差，横向误差棒为文献报道的 RETI 不确定度；全数据集（$n = 45$）的 Pearson 相关系数 $r$、Kendall $\tau$ 系数、决定系数 $R^2$、RMSE 与 MAE 标注于图中

作者将相关性不完美归因于两类原因。第一类差异来自柔性处理：RETI 在自由能估计过程中显式包含受体与配体柔性，允许蛋白质主链与侧链重排以及配体构象变化来响应水的移除；MCSwell 将受体视为刚性，忽略了水结合与局部构象重排之间的耦合。作者指出，这种耦合对于邻近柔性侧链或有序程度较低的骨架区域的水合位点可能尤为突出，忽略它可能使 MCSwell 相对 RETI 出现系统性偏差[1]。

另一类差异来自水合位点的热力学定义方式。RETI 用半径为 1.4 Å 的硬壁势将水分子限制在平衡位置附近，在整个解耦过程中强制其保持单一、空间局域化的位点；作者说明，这一限制对于定义良态的自由能计算是必要的，但会抑制平动熵，并阻止水与邻近密度峰或其他微观状态交换[1]。MCSwell 允许水分子在位点之间自由交换，探索更广的构型空间，包含位置离域与多位点占据效应；因此 MCSwell 给出的水合自由能反映的是水合的系综平均描述，没有对应严格局域化水分子的解耦过程[1]。作者据此指出，RETI 与 MCSwell 探测的是相关但不同的物理量：RETI 给出从柔性的蛋白–配体环境中移除一个特定、空间受约束水分子的自由能，MCSwell 估计的是在受体固定的巨正则系综中水占据的热力学有利程度；两种方法之间的一致性应当在趋势层面理解，不能期望严格的一一对应[1]。

## 9. 计算成本与作者结论

作者报告，GPU 优化使 MCSwell 的计算在很短时间内完成。例如，在牛胰蛋白酶抑制剂（BPTI，PDB: 5PTI）上，将体系水合至第三水合层、区域为 32×32×32 Å、包含约 5500 万个 MC epoch 的一次 MCSwell 模拟，在单块 GPU（NVIDIA Ada 5000）上约 4 分钟即可完成[1]。作者指出，若在单次运行中同时刻画大量水合位点，使用 RETI 或 MD 模拟需要数小时至数天，使用 WaterKit 也需要数小时[1]。各靶标体系的执行时间对比，以及 BPTI 上 MCSwell 执行时间随 GCMC 步数的变化，见下图。

![fig6](figures/fig6.png)

**执行时间对比｜** (a) MD（绿色）、WaterKit（粉色、红色与栗色）与 MCSwell（蓝色）的执行时间（小时）；WaterKit 的执行时间拆分为采样（sampling）、轨迹生成（trajectory creation）与最小化（minimization）三个主要步骤，各自的柱上标注相对 MD 时间的加速倍数。(b) MCSwell 在牛胰蛋白酶抑制剂（BPTI，PDB: 5PTI）上、不同 GCMC 步数（epoch 数）下的执行时间（秒）。

作者认为，MCSwell 扩展并改进了其此前 WaterKit 的工作，其基础是更稳健的热力学框架以及更快、更高效的 GPU 加速架构；MCSwell 的设计目标是提供一种能够快速刻画大分子与小分子水合位点及溶剂化模式的方法，在精度与更昂贵方法相当的同时，把计算成本降到其一小部分[1][13]。作者指出，把显式 GCMC 采样与 GCI 结合，可以在数分钟内同时完成水分子放置与位点特异性水合自由能估计，为常规 MD 与计算密集的炼金术（alchemical）方法提供一种有竞争力的替代方案[1]。

作者同时说明了不同方法的定位：RETI 为建模全柔性靶标提供了严格且基于物理的自由能估计框架，能对单个水分子给出精度较高的自由能估计，但计算成本很高，且需要聚焦于人工挑选的单个水合位点；GIST 等 MD 方法比 RETI 更快，也能对完整靶标结构进行更广的采样，但要获得充分采样仍需大量模拟时间；MCSwell 被设计为在区域特异性采样与单个位点高效刻画之间做出折中[1][6][25]。

作者称，与已有方法和成熟数据集进行的水合位点放置及热力学刻画基准测试表明，MCSwell 能重现 MD 方法观测到的水合模式，并捕捉与更昂贵的热力学方法一致的热力学趋势；作者指出，该工作是其持续改进水合位点刻画、面向虚拟筛选等大规模药物设计与发现工作的一部分，由于计算需求有限且并行效率高，单个现代 GPU 上每个靶标不到 5 分钟的计算成本使 MCSwell 非常适合高通量应用[1]。

## 10. 数据与软件可用性

作者说明，MCSwell 的详细文档与源代码公开于 GitHub（https://github.com/forlilab/mcswell_cpp），模拟结果存放于 Zenodo 开放获取仓库（https://doi.org/10.5281/zenodo.21521369）[1]。

## 参考资料

[1] Bruciaferri N, Santos-Martins D, Holcomb M, Llanos M A, Forli S. MCSwell: Thermodynamic Characterization of Binding Site Hydration. Journal of Chemical Theory and Computation, 2026. https://doi.org/10.1021/acs.jctc.6c01511

[2] Ge Y, Baumann H M, Mobley D L. Absolute Binding Free Energy Calculations for Buried Water Molecules. Journal of Chemical Theory and Computation, 2022, 18: 6482–6499. https://doi.org/10.1021/acs.jctc.2c00658

[3] Forli S, Olson A J. A Force Field with Discrete Displaceable Waters and Desolvation Entropy for Hydrated Ligand Docking. Journal of Medicinal Chemistry, 2012, 55: 623–638. https://doi.org/10.1021/jm2005145

[4] Seffernick J T, Fischer M. An experimental proxy of water displaceability for ligand discovery. Nature Methods, 2025, 22: 1476–1485. https://doi.org/10.1038/s41592-025-02724-0

[5] Bruce Macdonald H E, Cave-Ayland C, Ross G A, Essex J W. Ligand Binding Free Energies with Adaptive Water Networks: Two-Dimensional Grand Canonical Alchemical Perturbations. Journal of Chemical Theory and Computation, 2018, 14: 6586–6597. https://doi.org/10.1021/acs.jctc.8b00614

[6] Nguyen C N, Kurtzman Young T, Gilson M K. Grid inhomogeneous solvation theory: Hydration structure and thermodynamics of the miniature receptor cucurbit[7]uril. The Journal of Chemical Physics, 2012, 137: 044101. https://doi.org/10.1063/1.4733951

[7] Ekberg V, Samways M L, Misini Ignjatović M, Essex J W, Ryde U. Comparison of Grand Canonical and Conventional Molecular Dynamics Simulation Methods for Protein-Bound Water Networks. ACS Physical Chemistry Au, 2022, 2: 247–259. https://doi.org/10.1021/acsphyschemau.1c00052

[8] Melling O J, Samways M L, Ge Y, Mobley D L, Essex J W. Enhanced Grand Canonical Sampling of Occluded Water Sites Using Nonequilibrium Candidate Monte Carlo. Journal of Chemical Theory and Computation, 2023, 19: 1050–1062. https://doi.org/10.1021/acs.jctc.2c00823

[9] Ross G A, Bodnarchuk M S, Essex J W. Water Sites, Networks, And Free Energies with Grand Canonical Monte Carlo. Journal of the American Chemical Society, 2015, 137: 14930–14943. https://doi.org/10.1021/jacs.5b07940

[10] Adams D J. Chemical potential of hard-sphere fluids by Monte Carlo methods. Molecular Physics, 1974, 28: 1241–1252. https://doi.org/10.1080/00268977400102551

[11] Adams D J. Grand canonical ensemble Monte Carlo for a Lennard-Jones fluid. Molecular Physics, 1975, 29: 307–311. https://doi.org/10.1080/00268977500100221

[12] Ross G A, Bruce Macdonald H E, Cave-Ayland C, Cabedo Martinez A I, Essex J W. Replica-Exchange and Standard State Binding Free Energies with Grand Canonical Monte Carlo. Journal of Chemical Theory and Computation, 2017, 13: 6373–6381. https://doi.org/10.1021/acs.jctc.7b00738

[13] Eberhardt J, Forli S. WaterKit: Thermodynamic Profiling of Protein Hydration Sites. Journal of Chemical Theory and Computation, 2023, 19: 2535–2556. https://doi.org/10.1021/acs.jctc.2c01087

[14] Samways M L, Bruce Macdonald H E, Essex J W. grand: A Python Module for Grand Canonical Water Sampling in OpenMM. Journal of Chemical Information and Modeling, 2020, 60: 4436–4441. https://doi.org/10.1021/acs.jcim.0c00648

[15] Jorgensen W L, Chandrasekhar J, Madura J D, Impey R W, Klein M L. Comparison of simple potential functions for simulating liquid water. The Journal of Chemical Physics, 1983, 79: 926–935. https://doi.org/10.1063/1.445869

[16] Wang L-P, Martinez T J, Pande V S. Building Force Fields: An Automatic, Systematic, and Reproducible Approach. The Journal of Physical Chemistry Letters, 2014, 5: 1885–1891. https://doi.org/10.1021/jz500737m

[17] Eastman P, Galvelis R, Peláez R P, et al. OpenMM 8: Molecular Dynamics Simulation with Machine Learning Potentials. The Journal of Physical Chemistry B, 2024, 128: 109–116. https://doi.org/10.1021/acs.jpcb.3c06662

[18] Maier J A, Martinez C, Kasavajhala K, Wickstrom L, Hauser K E, Simmerling C. ff14SB: Improving the Accuracy of Protein Side Chain and Backbone Parameters from ff99SB. Journal of Chemical Theory and Computation, 2015, 11: 3696–3713. https://doi.org/10.1021/acs.jctc.5b00255

[19] Wang Y, Fass J, Kaminow B, Herr J E, Rufa D, Zhang I, Pulido I, Henry M, Chodera J D. End-to-End Differentiable Molecular Mechanics Force Field Construction. arXiv:2010.01196, 2022. https://arxiv.org/abs/2010.01196

[20] Getreuer P. A Survey of Gaussian Convolution Algorithms. Image Processing On Line, 2013, 3: 286–310. https://doi.org/10.5201/ipol.2013.87

[21] Bodnarchuk M, Bradshaw R, Cave-Ayland A, Genheden S, Martinez A C, Michel J, Ross G A, Woods C J. ProtoMS - Monte Carlo Biomolecular Free Energy Simulation Program. http://www.protoms.org/

[22] Essmann U, Perera L, Berkowitz M L, Darden T, Lee H, Pedersen L G. A smooth particle mesh Ewald method. The Journal of Chemical Physics, 1995, 103: 8577–8593. https://doi.org/10.1063/1.470117

[23] Zhang Z, Liu X, Yan K, Tuckerman M E, Liu J. Unified Efficient Thermostat Scheme for the Canonical Ensemble with Holonomic or Isokinetic Constraints via Molecular Dynamics. The Journal of Physical Chemistry A, 2019, 123: 6056–6079. https://doi.org/10.1021/acs.jpca.9b02771

[24] Case D A, Cheatham T E 3rd, Darden T, et al. The Amber biomolecular simulation programs. Journal of Computational Chemistry, 2005, 26: 1668–1688. https://doi.org/10.1002/jcc.20290

[25] Barillari C, Taylor J, Viner R, Essex J W. Classification of Water Molecules in Protein Binding Sites. Journal of the American Chemical Society, 2007, 129: 2577–2587. https://doi.org/10.1021/ja066980q

[26] Wang J, Wolf R M, Caldwell J W, Kollman P A, Case D A. Development and testing of a general amber force field. Journal of Computational Chemistry, 2004, 25: 1157–1174. https://doi.org/10.1002/jcc.20035

[27] Jakalian A, Bush B L, Jack D B, Bayly C I. Fast, efficient generation of high-quality atomic charges. AM1-BCC model: I. Method. Journal of Computational Chemistry, 2000, 21: 132–146. https://doi.org/10.1002/%28SICI%291096-987X%2820000130%2921%3A2%3C132%3A%3AAID-JCC5%3E3.0.CO%3B2-P

[28] Jakalian A, Jack D B, Bayly C I. Fast, efficient generation of high-quality atomic charges. AM1-BCC model: II. Parameterization and validation. Journal of Computational Chemistry, 2002, 23: 1623–1641. https://doi.org/10.1002/jcc.10128

[29] Fischer A-L M, Tichy A, Kokot J, et al. The Role of Force Fields and Water Models in Protein Folding and Unfolding Dynamics. Journal of Chemical Theory and Computation, 2024, 20: 2321–2333. https://doi.org/10.1021/acs.jctc.3c01106

## Others

祝好~