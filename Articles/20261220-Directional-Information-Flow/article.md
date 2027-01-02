# JCTC | 定向信息流：一种分析蛋白质别构的工具

**题目**：《定向信息流：一种分析蛋白质别构的工具》（*Directional Information Flow as a Tool for Analyzing Protein Allostery*）
**期刊**：*Journal of Chemical Theory and Computation*（JCTC，ACS），2026 年，22(24)：13003–13013
**发表时间**：2026 年 12 月 10 日在线发表；2026 年 12 月 22 日刊于第 22 卷第 24 期
**第一作者**：Remy A. Yovanno（Department of Biophysics and Biophysical Chemistry, Johns Hopkins University School of Medicine；现地址：NIH；remy.yovanno@nih.gov）
**通讯作者**：Albert Y. Lau（Department of Biophysics and Biophysical Chemistry, Johns Hopkins University School of Medicine；T.C. Jenkins Department of Biophysics, Johns Hopkins University；alau@jhmi.edu）
**DOI**：10.1021/acs.jctc.6c01256　**PMID**：43166546

## 摘要

调节性配体的结合使蛋白质功能可调，从而可以开发治疗手段，引导生物系统远离构成疾病基础的功能失调状态。别构配体通过何种动态机制改变蛋白质功能，仍是一个重要的未解问题。动力网络模型可以量化蛋白质功能位点之间的信息流。然而，现有网络模型使用时间对称度量，从分子动力学（MD）模拟所提取的残基相关运动中计算信息，因此无法充分捕捉位点间的定向信息流。

作者开发了 Python 库 TEntroPy 及相应的分析工作流，利用转移熵（TE）从平衡 MD 轨迹生成有向蛋白网络。作者将该工作流用于具有已知别构配体的蛋白质，在别构与正构（主要）结合位点均识别出充当信息广播者和接收者的残基。随后，作者计算了结合位点之间定向信息流的最优路径。在无配体态（apo）的模拟中识别出的残基耦合时间不对称性，提示定向信息流编码于蛋白质的内在动力学中。为检验这一点，作者扰动了结合位点的关键残基，并表明以 TE 加权的网络能够捕捉结合位点间通信路径上由扰动引起的动力学变化。作者指出，转移熵可作为一种补充工具，帮助理解驱动别构通信动态机制的柔性与刚性变化。

## 1. 研究背景与问题

通过结合调节性配体来调控蛋白质功能，为开发引导生物系统远离疾病相关功能失调状态的治疗手段提供了可能[1]。蛋白质别构（allostery）通常被理解为功能位点之间的信息流。配体结合会扰动蛋白质动力学，改变远处位点的行为；结合位点动力学的改变又会影响配体结合的亲和力。配体结合与蛋白质动力学之间的这种相互作用构成别构的基础，它依赖贯穿蛋白质的通信路径，使一个位点的变化能够在另一个位点被“感知”[1]。理解别构配体改变蛋白质功能的动态机制，仍是别构研究中的未解问题[1]。

已有多种方法从蛋白质结构或动力学轨迹中刻画这类通信网络。简正模式分析（normal mode analysis, NMA）与高斯网络模型（Gaussian network model, GNM）可以由静态结构预测蛋白质的动态性质[2][3]。分子动力学（molecular dynamics, MD）模拟计算代价更高，却能在时间分辨的层面上采样蛋白质动力学[1]。动力网络模型（dynamical network model）利用 MD 轨迹构建相互作用残基的接触图（contact map），并用残基涨落之间的关联程度量化相互作用强度[4][5]；由此可以计算社团、介数、特征向量中心性与最优路径等图属性[4][5]。此类模型中，残基间的关联代表信息传递的概率：最初的实现用皮尔逊相关系数（Pearson correlation coefficient）量化残基间耦合，较新的实现则用互信息（mutual information）捕捉残基运动的非线性关系[1][4][5]。

互信息虽能用于量化蛋白质中的信息流，但基于互信息的关联只捕捉变量之间时间对称的关系，无法提供信息流方向的信息[1]。转移熵（transfer entropy, TE）是由 Schreiber 提出的含时信息度量[6]，已被用于 MD 模拟[7][8]与高斯网络模型[9]以分析残基间耦合，也被用于天然接触分析中的方向性关系判断与聚糖构象动力学研究[1]。与 TE 相关的统计方法格兰杰因果（Granger causality）[10]也被用于分子时间序列，从原子间的线性耦合量化时间关系[1]。这些方法借助方向性信息流，对蛋白质动力学形成因果层面的理解。由 MD 模拟计算的 TE 还可与实验测量蛋白质信息流的方法相比较，例如紫外共振拉曼光谱[11]、时间分辨红外光谱[12]与核磁共振弛豫色散实验[13]。

此前把 TE 用于 MD 轨迹的研究提示，这类时间关系是蛋白质动力学的固有属性[8]。另一项基于 GNM 的调查显示，已知受别构调控的蛋白质中，别构配体结合位点与正构配体结合位点（orthosteric site）的运动高度相关[14]。作者据此提出，把上述认识与动力网络结合，有助于判断由无配体（apo）状态的蛋白质动力学涌现出的定向信息流网络能否预测药物结合的影响；这样的网络可以说明哪些残基传递别构信号，以及连接关键功能位点的信息流路径。回答这类因果问题，需要把 TE 纳入动力网络工作流，并从有向蛋白网络中提取关键性质的新工具[1]。

针对这一需求，作者开发了 Python 库 TEntroPy 及配套分析流程，用 TE 量化残基对之间的定向信息流，并从 MD 模拟构建作者所称的因果蛋白质网络（causal protein network）[1]。由该有向网络，作者识别传递别构信号的残基，并计算结合位点之间的最优路径，以考察这些残基在网络中的相互关系；这些结果随后被用作网络如何响应扰动的预测[1]。作者在检查点激酶 1（checkpoint kinase 1, Chk1）、TEM-1 β-内酰胺酶（TEM-1 β-lactamase, TEM）与周期蛋白依赖性激酶 2（cyclin-dependent kinase 2, CDK2）三个体系中检验了该流程，并认为该分析表明转移熵可作为辅助药物发现的工具[1]。

## 2. 方法

### 2.1 有向蛋白网络的构建与转移熵计算

TEntroPy 的输入为一条 MD 轨迹与一个蛋白接触图：接触的残基对记为 1，未接触的记为 0。接触图可以用多种方式生成；在本研究中，作者用动力网络分析 Python 包 dynetan 生成接触图，步长为 100 ps（1 μs 轨迹得到 10 个窗口，500 ns 轨迹得到 5 个窗口）[1][5]。按该协议，若残基的重原子在轨迹的 75% 时间内距离不超过 4.5 Å，则认为二者接触[1]。残基涨落定义为 $\Delta R_i(t) = R_i(t) - \langle R_i(t) \rangle$，参考帧 $\langle R_i(t) \rangle$ 取轨迹的第一帧；涨落幅度随后被分箱（bin）[1]。原文指出，最优分箱数 n_bins 与网络中节点数 $N$ 的对数成正比，可由 n_bins = ⟨ΔRᵢ(t)⟩ × (1 + log₁₀N) 计算，这一关系来自球状蛋白涨落幅度的普适特征[1][15]。

从分箱后的时间序列，作者计算残基对之间的转移熵 $\mathrm{TE}_{i\rightarrow j}(\tau)$；它衡量在已知残基 $j$ 当前运动的基础上再加入残基 $i$ 当前运动后，对残基 $j$ 未来涨落的不确定性所减少的量[1]。由于每条时间序列带有各自的噪声，作者通过打乱残基 $i$ 的分箱数值并重复计算 TE 来估计噪声，试验次数取 100；从原始 TE 中减去打乱后的平均值，得到有效转移熵[1]。有效转移熵再除以熵率 $h_j$（时间序列 $j$ 所含的最大信息量）进行归一化，得到归一化转移熵（normalized TE, nTE）；为判断信息流的净方向，作者计算正向与反向 nTE 之差，即净转移熵 $D_{i\rightarrow j} = \mathrm{nTE}_{i\rightarrow j} - \mathrm{nTE}_{j\rightarrow i}$[1]。由于概率计算存在浮点舍入误差，原文设置了 0.00001 的容差，低于该值的转移熵结果记为 0；计算用 Numba 加速[1][16]。

原文指出，按文献写法，$\tau$ 需要把长度为 $\tau$ 的窗口沿轨迹滑动，而轨迹的输出频率通常被假定小于 $\tau$；若 MD 每 2 ps 输出一帧，长轨迹上的计算不可行[1]。作者关注小时间尺度，因为残基对之间的信息在约 5 ps 处达到最大[17]；文献中已有 2 ps 至 5 ns 的 $\tau^{*}$ 取值[8][17]。为处理这一矛盾，作者引入变量 $\tau^{*}$，令 $\tau^{*}$ 等于输出频率且 $\tau = 1$，从而可在更宽的时间尺度上考察含时滞的关联[1]。$\tau^{*}$ 可根据由 MD 轨迹计算的总体与逐残基自相关时间选择，以覆盖感兴趣动力学发生的时间尺度；主文图采用 $\tau^{*} = 100$ ps，补充材料也展示了不同 $\tau^{*}$ 下的结果[1]。计算结果存储为 NetworkX 图对象，`construct_causal_network` 函数输出双向图 `G_causal` 与有向图 `G_causal_net`，后者对每对残基保留一条边，记录净转移熵的数值与方向[1]。

### 2.2 平衡分子动力学模拟

作者对 Chk1（PDB ID：1IA8）、TEM-1 β-内酰胺酶（PDB ID：1ZG4）与 CDK2（PDB ID：3PXR）进行了全原子平衡 MD 模拟[1][18][19][20]。缺失残基由 MODELLER 补齐；模拟体系用 CHARMM-GUI 构建，含 150 mM NaCl，蛋白置于溶剂盒中，Chk1、TEM 与 CDK2 的盒子尺寸分别为 103 Å × 103 Å × 103 Å、92 Å × 92 Å × 92 Å 与 98 Å × 98 Å × 98 Å[1]。模拟在 300 K、2 fs 时间步下进行，使用 TIP3P 水模型与 CHARMM36 力场；先在 NVT 系综下用逐步松弛的主链与侧链约束平衡，再进行 315,000 步 NPT 平衡，期间对三个残基的 Cα 原子施加 0.5 kcal mol⁻¹ Å⁻² 的弱位置约束以减小蛋白质的平动，随后进行 5 ns 无约束预生产模拟[1]。所有平衡、预生产与生产模拟均使用 NAMD 完成[1]。

为在感兴趣的时间尺度上保证转移熵计算的收敛，Chk1 与 CDK2 各模拟 500 ns，TEM 模拟 1000 ns；原文以平均网络 nTE 与逐边 nTE 随轨迹长度的变化展示收敛性[1]。作者还为 Chk1 与 CDK2 各增加了一条独立重复轨迹，长度分别为 400 ns 与 300 ns；对 TEM，则把自行模拟的轨迹与八条已发表的 apo TEM 模拟合并，以在较多数量的独立重复上评估 TE 网络的变异性[1][21]。用于 TEntroPy 分析前，所有轨迹都去除水与离子，并对齐到主链原子；作者说明，对齐对于避免残基涨落幅度被平动主导具有关键作用[1]。

### 2.3 TE 流、最优路径与扰动分析

作者把每个残基的转移熵流（TE flux）定义为其向接触网络中的邻居传递与从邻居接收的归一化转移熵之和；这等价于对残基 $i$ 与所有邻居之间的归一化净转移熵 $D_{i\rightarrow j}$ 求和[1]。在 `NodesFlux` 类中，用户定义的参数 `frac_max` 用于控制强广播者与强接收者的划分；该类还会输出可由 PyMOL 读取的文件，按强广播者（蓝色）、弱广播者（浅蓝）、弱接收者（浅红）与强接收者（红色）对残基着色[1]。作者在补充材料中展示了基于 TE 流的残基排序对 $\tau^{*}$ 选择的稳健性[1]。

最优路径用 Floyd–Warshall 算法计算，并借助 NetworkX 中的 `floyd_warshall_predecessor_and_distance` 与 `reconstruct_path` 函数重构，以便比较 `G_causal` 与 dynetan 基于互信息的网络所给出的路径[1]。沿路径的总熵传递由路径上所有残基对的净转移熵求和得到；作者以正向与反向路径和之差定义参数 $\Delta$，用 $\Delta$ 捕捉每条路径上的净熵传递，具有高 $\Delta$ 值的路径被视为位点之间定向信息流的主导通道[1]。原文说明，由于 CDK2 中同时接触别构配体与正构配体的残基存在重叠，CDK2 未用于最优路径及后续扰动分析[1]。

为模拟配体结合导致的残基涨落下降，作者在生产模拟进行到 200 ns 后，对别构与正构结合位点中选定残基的重原子施加力常数为 10 kcal mol⁻¹ Å⁻² 的约束，从第 200 ns 帧的坐标与速度分支出一条 50 ns 轨迹，从而与无约束轨迹直接比较[1][22]。Chk1 的额外重复通过第二条独立 MD 轨迹产生，分支点取第 100 ns 与第 200 ns 帧；TEM 的额外重复则从第 300 ns 帧分支[1]。作者通过比较逐残基涨落幅度 $|\Delta R_i(t)|$ 与逐边关联（$|\Delta R_i(t)|$ 与 $|\Delta R_j(t)|$ 之间的 Pearson $r$）评估重复之间的相似性，并展示每条 50 ns 轨迹前、后两半（各 25 ns）之间逐边关联的合理收敛[1]。作者指出，这种约束扰动方法可以避免直接结合模拟；直接结合模拟需要精确参数化的配体、长时间采样与大量计算资源，而约束扰动可直接考察药物结合如何影响蛋白质网络[1][22]。

作者对别构与正构位点的选定残基进行了单点扰动模拟，每条 50 ns，并从每个扰动残基到另一结合位点全部残基生成短路径集合[1]。对每个扰动残基，作者用 NetworkX 的 `shortest_simple_paths` 函数直接从 `G_causal` 计算路径集合，每个扰动残基与其对侧位点全部残基之间取 $N = 10$ 条路径；随后在扰动与未扰动轨迹中比较路径集合内正向 TE 不对称性（$\mathrm{TE}_{\mathrm{forward}} - \mathrm{TE}_{\mathrm{reverse}}$）最高 25% 与接近零不对称性（$|\mathrm{TE}_{\mathrm{forward}} - \mathrm{TE}_{\mathrm{reverse}}| \approx 0$）最低 25% 残基对的逐残基涨落与两两涨落相关[1]。

## 3. 结果

### 3.1 转移熵流识别产生别构信号的残基

作者把该流程应用于具有已知别构与正构结合位点的蛋白质的无配体 MD 轨迹（图 1A）。原文把结合位点残基定义为与共结晶配体接触的残基[1]。利用由这些轨迹计算的接触图，作者生成有向蛋白网络，边权为归一化转移熵，并由该网络计算每条边的净转移熵（图 1B，$D_{i\rightarrow j} = 0.15\mathrm{–}0.50$ 以紫色显示，0.5–1 以棕色显示）[1]。作者为 Chk1、TEM 与 CDK2 构建了 TE 加权网络，以揭示由残基涨落之间的时间不对称性所涌现的定向信息流；这些蛋白的无配体态与配体结合态之间的结构相似性，与“无构象变化的别构（allostery without conformational change）”范式一致，即别构机制由信息流驱动，未伴随大规模构象变化[1][23]。

![fig1](figures/fig1.png)

**图 1｜** 用 TEntroPy Python 包生成有向蛋白网络。（A）用 TEntroPy 生成有向蛋白网络的工作流程示意；（B）按归一化净转移熵加权的最强有向边可视化（$D_{i\rightarrow j} = 0.15\mathrm{–}0.50$ 为紫色，0.5–1 为棕色）；（C）由有向蛋白网络计算每个残基的转移熵流，强熵供体产生别构信号并位于关键结合位点附近；该分析流程在 Chk1、TEM 与 CDK2 上进行了测试

对每个残基计算 TE 流后，作者按 outgoing 与 incoming 归一化 TE 的高低把残基标为广播者或接收者，并将全部残基分为强广播者、弱广播者、弱接收者与强接收者（图 1C）[1]。在测试蛋白中，强广播者与强接收者出现在关键的结合位点残基中，且这些残基与共结晶配体接触[1]。对 Chk1，别构位点的 Ile96、Arg95、Pro98 与正构位点的 Cys87、Val68、Leu137 属于最强的熵广播者，别构位点残基 Gly204 与正构位点残基 Ser147 则是最强的接收者[1][24]；TEM 的别构位点残基 Ile263、Leu221 在最强熵广播者中排名靠前，Val261 属于别构位点的主要接收者，正构位点则有广播者 Glu240、Ser70 与接收者 Met69[1][25][26]；CDK2 中，别构位点的 Leu78 与 Phe80 是别构配体可结合的疏水口袋中最强的接收者之一，Ile35 表现为中等强度的广播者，其柔性高于疏水口袋残基，正构位点中接触 ATP 的 Lys129 为强广播者、Leu134 为强接收者[1][20]。

作者认为，别构位点与正构位点同时出现强熵广播者与强接收者，提示结合位点之间存在双向信息流；有些蛋白只在别构位点到正构位点一个方向上表现出更强的定向信息流，另一些蛋白则在两个方向上都表现出强耦合[1]。在独立模拟重复中，由 TE 流识别出的广播者与接收者总体一致[1]。除把定向信息流映射到具体结构元素外，TE 网络也被用于识别与信息量及方向性相关的普遍动力学特征：作者比较了 incoming 与 outgoing TE 最低与最高残基的 Cα 涨落（图 2A–C），高 incoming TE 残基的平均涨落更低，方差明显减小，作者据此认为这些残基在动力学上更均匀、更刚性；高 outgoing TE 残基的动力学则更易变、更柔性[1]。作者进一步计算每对相连残基之间 Cα 涨落的相关系数，并与每条边的总 TE（$\mathrm{forward}\,\mathrm{TE} + \mathrm{reverse}\,\mathrm{TE}$）比较（图 2D–F）；总 TE 较高的边对应更强的残基间两两相关，原文据此认为 TE 捕捉到了残基之间的机械耦合[1]。

![fig2](figures/fig2.png)

**图 2｜** 定向信息流反映残基动力学与成对耦合。（A–C）比较 incoming（红色）与 outgoing（蓝色）平均归一化 TE（nTE）最高（前 25%）与最低（后 25%）的残基，展示 Chk1、TEM、CDK2 的平均涨落幅度分布；每组 $N$ 分别为 69、66、75 个残基。原文给出的均值与方差为：Chk1 incoming 低 TE 均值 1.68 Å、方差 7.85 Å²，高 TE 均值 0.97 Å、方差 0.11 Å²；outgoing 低 TE 均值 0.73 Å、方差 0.05 Å²，高 TE 均值 1.60 Å、方差 3.75 Å²；TEM incoming 低 TE 均值 0.95 Å、方差 0.11 Å²，高 TE 均值 0.76 Å、方差 0.06 Å²；outgoing 低 TE 均值 0.81 Å、方差 0.07 Å²，高 TE 均值 1.09 Å、方差 0.38 Å²；CDK2 incoming 低 TE 均值 1.47 Å、方差 0.97 Å²，高 TE 均值 1.20 Å、方差 0.42 Å²；outgoing 低 TE 均值 0.97 Å、方差 0.38 Å²，高 TE 均值 1.44 Å、方差 0.57 Å²。（D–F）耦合强度对残基对之间总信息流（$\mathrm{forward}\,\mathrm{TE} + \mathrm{reverse}\,\mathrm{TE}$）的依赖：全部边分为 10 个区间，误差棒为区间内的均值标准误（SEM），逐区间给出平均两两相关（Pearson $r$）随区间均值处 TE 值的变化，依次为 Chk1、TEM、CDK2

### 3.2 最优路径揭示位点之间的定向信息流

在识别出运动变化会传给邻近残基的残基后，作者用最优路径分析寻找结合位点之间的定向信息流路径[1]。根据由归一化转移熵导出的“距离”，作者计算一个位点中关键广播者残基到另一个结合位点全部残基的路径（图 3 与图 S10），再按正向与反向路径和之差最大对这些最优路径排序[1]。参数 $\Delta$ 用来刻画每条路径上的净熵传递；高 $\Delta$ 路径代表位点之间定向信息流的主要通道，作者分别考察了从别构位点出发与从正构位点出发的路径集合（图 3、图 S10），完整的 $\Delta$ 列表见补充数据集[1]。

![fig3](figures/fig3.png)

**图 3｜** 最优路径促进结合位点之间的通信。（A–B）由别构位点到正构位点残基计算的最优路径，分别为 Chk1（A）与 TEM（B）；对别构位点中的每个广播残基，按最大化正向与反向路径和之差（$\Delta$）对最优路径排序，并用 PyMOL 可视化排名靠前的路径；高 $\Delta$ 路径是位点之间定向信息流的主要通道。Chk1 中排名靠前的路径为 Arg95→Ser147（$\Delta = 0.29$）、Ile96→Ser147（$\Delta = 0.22$）与 Pro98→Ser147（$\Delta = 0.22$）；TEM 中为 Ile263→Lys73（$\Delta = 0.07$）与 Leu221→Met69（$\Delta = 0.05$）。完整 $\Delta$ 列表见补充数据集

对 Chk1，来自别构位点 Ile96、Arg95 与 Pro98 的信息流向正构位点残基 Ser147（图 3A）；正构位点残基 Glu91、Leu84、Glu85 与 Leu137 是接收别构信号的额外汇集处[1]。在别构位点，残基 Tyr173、Leu206、Glu205 与 Pro133 从正构位点的强广播者接收信号（图 S10A）；原文指出，Leu137 似乎同时参与信号的产生与接收[1]。对 TEM，来自广播者残基的最优路径把信息传递至 Lys73 与 Met69（图 3B）；来自正构位点广播者的路径终止于别构位点残基 Leu286、Val261 与 Ile263（图 S10B）[1]。作者观察到，来自别构位点供体残基的路径集合穿过并终止于更为多样的残基集合[1]。

### 3.3 扰动下的定向信息流

由平衡 MD 轨迹计算的 TE 加权网络能够识别残基对之间的不对称耦合，以及连接关键功能位点的长程通信通路；但该网络能否预测网络受到扰动时的信息流，例如药物结合到关键功能位点时的情况，仍是一个未解决的问题[1]。为研究扰动下别构与正构位点之间的信息流，作者施加 10 kcal mol⁻¹ Å⁻² 的简谐约束来模拟药物结合时残基运动的减弱，并测量扰动与未扰动轨迹中的逐残基涨落（图 4A）[1][22]。单点扰动模拟覆盖 Chk1 的 9 个残基（4 个别构位点、5 个正构位点）与 TEM 的 6 个残基（3 个别构位点、3 个正构位点），每条 50 ns（图 4B、C）[1]。

作者用 TE 加权网络生成从每个扰动残基到另一结合位点全部残基的短路径集合（有向最短路径），并计算扰动与未扰动轨迹中路径上每个残基的涨落，以及每条有向路径边上残基涨落之间的 Pearson 相关[1]。按沿路径的净正向 TE（$\mathrm{TE}_{\mathrm{forward}} - \mathrm{TE}_{\mathrm{reverse}}$）对残基对排序，以识别具有高定向信息流向对侧结合位点的残基；也按该差值的绝对值排序，以识别位点间定向信息流较低的残基对（$|\mathrm{TE}_{\mathrm{forward}} - \mathrm{TE}_{\mathrm{reverse}}| \approx 0$）[1]。原文报告，对于模拟捕获的时间尺度以及计算 TE 加权网络所用的时间滞后，TE 对称与 TE 不对称的残基对都反映了扰动引起的变化（图 4D、E）[1]。

在 Chk1 与 TEM 中，沿最优路径且具有高 incoming TE 的残基表现出更高的刚性（图 4F、G）[1]。来自邻近残基的信息在平均涨落较低的残基中更容易被检测到，因此这些残基能够反映更可靠的 TE 信号；作者认为这一结果与图 2 在网络整体水平上得到的一般趋势一致，并提示定向信息流可用于识别参与刚性与柔性相互作用的残基，而这种相互作用是蛋白质别构通信的基础[1]。

路径残基响应与传递扰动的方式在两种蛋白间存在差异，原文认为这为理解各自潜在的别构机制提供了信息[1]。对 Chk1，扰动约束总体上降低了最优路径上残基的平均涨落（图 4D、F 与图 S11A、C）；扰动别构位点残基会降低通往正构位点最优路径上的两两相关（图 4D）[1]。作者据此推测，Chk1 中信号通过机械刚性从别构位点传递到正构位点，这与周期蛋白依赖性激酶（cyclin-dependent kinase, CDK）家族其他激酶以及人蛋白酪氨酸磷酸酶 1E（human protein tyrosine phosphatase 1E, hPTP1E）第二个 PDZ 结构域中报道的别构机制相似[1][27][28]。相反，扰动 TEM 的关键残基会增强最优路径上的平均逐残基涨落与平均两两相关（图 4E、G 与图 S11B、D）[1]。作者指出，扰动状态下增强的涨落与先前 TEM 研究一致：抑制剂结合态的平衡模拟与无配体态的非平衡扰动模拟都显示更强的两两相关与更大的逐残基涨落[1][29]。

![fig4](figures/fig4.png)

**图 4｜** 通过直接残基扰动研究结合位点之间的定向信息流。（A）在存在与缺少扰动时，沿别构位点到正构位点路径的逐残基涨落幅度与两两涨落相关的分析流程；对每个扰动残基生成其与对侧结合位点全部残基之间的 10 条路径集合，并在扰动与未扰动条件下分析正向 TE 不对称性最高（top 25%）与接近零（$|\mathrm{TE}_{\mathrm{forward}} - \mathrm{TE}_{\mathrm{reverse}}| \approx 0$，bottom 25%）的残基对。（B–C）用 10 kcal mol⁻¹ Å⁻² 的重原子约束分别扰动 Chk1（B）的 9 个残基（4 个别构位点、5 个正构位点）与 TEM（C）的 6 个残基（3 个别构位点、3 个正构位点）。（D–E）Chk1 与 TEM 中具有高正向不对称性（fwd asym）与近零不对称性（sym）边的两两涨落相关；误差棒为组内残基对跨重复的样本标准差（sample SD）；黑圈为未扰动均值，黑方块为扰动均值，比较两者的跨重复均值差异；每个区间的平均相关按重复 rep 1（蓝）、rep 2（橙）、rep 3（绿）显示。（F–G）Chk1 与 TEM 中沿路径高 TE（前 25%）与低 TE（后 25%）残基在未扰动与扰动轨迹中的平均涨落幅度；误差棒为跨重复的样本标准差；区间内平均涨落显示 rep 1（蓝）与 rep 2（橙）

## 4. 讨论

作者在讨论中总结，该研究用 TEntroPy Python 包从 MD 轨迹构建有向蛋白网络，并追踪信息从第一个结合位点的信号产生残基流向另一个结合位点的残基[1]。作者认为，识别别构触发残基有助于设计能最好地把信号传递到正构位点并改变功能的别构调节剂药物，也有助于识别对位点间通信产生不对称影响的突变[1]。作者同时指出，单残基扰动所测得的响应较为温和；若同时扰动多个位点的残基，可能产生与药物结合时相当的响应，因为药物会同时与多个残基结合[1]。作者认为，利用有向网络研究扰动响应所获得的认识，进一步表明该有向网络可用于研究药物结合的别构效应[1]。

原文指出，将 TE 加权网络与扰动模拟结合，有助于阐明信息论度量与机械信号传递之间的联系；该工作把信息流的方向与大小同逐残基动态可变性、残基对的机械耦合联系起来，强调了蛋白质别构所需信号传递中刚性与柔性的相互作用[1]。作者提出，未来工作可把信息度量与现有研究扰动下蛋白质机械响应的工具整合，例如扰动响应扫描（perturbation response scanning, PRS）[30]与应变分析（strain analysis）[31]。

在直接分析 TE 加权网络之外，作者提出未来研究可以探索用 TE 网络约束生成式动力学模型，例如循环神经网络（recurrent neural network, RNN）[1]。此前使用长短期记忆（long short-term memory, LSTM）等循环架构的工作已展示路径熵与动力学之间的联系[32]；转移熵本身也被用于向前馈深度神经网络施加反馈连接以改善模型表现[33]。作者认为，由多个时间滞后的成对 TE 约束的 RNN 可能揭示跨多个时间尺度的协同动力学，类似用于识别蛋白质中慢构象动力学的时间滞后独立成分分析（time-lagged independent component analysis, tICA）[34]；对这些 RNN 的动力系统分析还可能揭示关于蛋白质动态稳定性的机制性认识[1]。作者在结尾总结，通过利用时间不对称的定向信息流、动力网络模型与扰动分析，该工作提供了一套完整的蛋白质别构信号传递研究流程，并认为该流程在新型治疗手段的开发与表征方面具有广泛应用[1]。

## 5. 代码与数据可用性

论文的代码与数据可用性说明指出，TEntroPy Python 包的源代码存放在 GitHub 仓库[1][35]，MD 模拟轨迹存档于 Zenodo（DOI：10.5281/zenodo.20777461）[1][36]。仓库 README 说明，使用时可克隆仓库并把 `src/` 目录加入路径（`sys.path.append('src')`），随后通过 `import TEntroPy as te` 导入；涉及有向边的可视化需要 PyMOL 的 `cgo_arrow.py`[35]。仓库还提供以 Chk1 为例的工作流教程 notebook，可参照该示例将流程用于其他模拟数据[35]。Zenodo 数据存档记录的许可为 CC-BY-4.0[36]。


## 参考资料

[1] Yovanno R A, Lau A Y. Directional Information Flow as a Tool for Analyzing Protein Allostery. Journal of Chemical Theory and Computation, 2026, 22(24): 13003–13013. https://doi.org/10.1021/acs.jctc.6c01256

[2] Bahar I, Lezon T R, Bakan A, Shrivastava I H. Normal Mode Analysis of Biomolecular Structures: Functional Mechanisms of Membrane Proteins. Chemical Reviews, 2010, 110(3): 1463–1497. https://doi.org/10.1021/cr900095e

[3] Bahar I, Atilgan A R, Erman B. Direct Evaluation of Thermal Fluctuations in Proteins Using a Single-Parameter Harmonic Potential. Folding and Design, 1997, 2(3): 173–181. https://doi.org/10.1016/S1359-0278(97)00024-2

[4] Sethi A, Eargle J, Black A A, Luthey-Schulten Z. Dynamical Networks in tRNA:Protein Complexes. Proceedings of the National Academy of Sciences, 2009, 106(16): 6620–6625. https://doi.org/10.1073/pnas.0810961106

[5] Melo M C R, Bernardi R C, de la Fuente-Nunez C, Luthey-Schulten Z. Generalized Correlation-Based Dynamical Network Analysis: A New High-Performance Approach for Identifying Allosteric Communications in Molecular Dynamics Trajectories. The Journal of Chemical Physics, 2020, 153(13): 134104. https://doi.org/10.1063/5.0018980

[6] Schreiber T. Measuring Information Transfer. Physical Review Letters, 2000, 85(2): 461–464. https://doi.org/10.1103/PhysRevLett.85.461

[7] Kamberaj H, van der Vaart A. Extracting the Causality of Correlated Motions from Molecular Dynamics Simulations. Biophysical Journal, 2009, 97(6): 1747–1755. https://doi.org/10.1016/j.bpj.2009.07.019

[8] Hacisuleyman A, Erman B. Entropy Transfer between Residue Pairs and Allostery in Proteins: Quantifying Allosteric Communication in Ubiquitin. PLoS Computational Biology, 2017, 13(1): e1005319. https://doi.org/10.1371/journal.pcbi.1005319

[9] Hacisuleyman A, Erman B. Causality, Transfer Entropy, and Allosteric Communication Landscapes in Proteins with Harmonic Interactions. Proteins: Structure, Function, and Bioinformatics, 2017, 85(6): 1056–1064. https://doi.org/10.1002/prot.25272

[10] Granger C W J. Investigating Causal Relations by Econometric Models and Cross-Spectral Methods. Econometrica, 1969, 37(3): 424–438. https://doi.org/10.2307/1912791

[11] Fujii N, Mizuno M, Ishikawa H, Mizutani Y. Observing Vibrational Energy Flow in a Protein with the Spatial Resolution of a Single Amino Acid Residue. The Journal of Physical Chemistry Letters, 2014, 5(18): 3269–3273. https://doi.org/10.1021/jz501882h

[12] Bozovic O, Ruf J, Zanobini C, Jankovic B, Buhrke D, Johnson P J M, Hamm P. The Speed of Allosteric Signaling Within a Single-Domain Protein. The Journal of Physical Chemistry Letters, 2021, 12(17): 4262–4267. https://doi.org/10.1021/acs.jpclett.1c00915

[13] Smith C A, Ban D, Pratihar S, Giller K, Paulat M, Becker S, Griesinger C, Lee D, de Groot B L. Allosteric Switch Regulates Protein–Protein Binding through Collective Motion. Proceedings of the National Academy of Sciences, 2016, 113(12): 3269–3274. https://doi.org/10.1073/pnas.1519609113

[14] Ma X, Meng H, Lai L. Motions of Allosteric and Orthosteric Ligand-Binding Sites in Proteins Are Highly Correlated. Journal of Chemical Information and Modeling, 2016, 56(9): 1725–1733. https://doi.org/10.1021/acs.jcim.6b00039

[15] Erman B. Universal Features of Fluctuations in Globular Proteins. Proteins: Structure, Function, and Bioinformatics, 2016, 84(6): 721–725. https://doi.org/10.1002/prot.25032

[16] Lam S K, Pitrou A, Seibert S. Numba: A LLVM-Based Python JIT Compiler. In: Proceedings of the Second Workshop on the LLVM Compiler Infrastructure in HPC, 2015: 1–6. https://doi.org/10.1145/2833157.2833162

[17] Hacisuleyman A, Erman B. Information Flow and Allosteric Communication in Proteins. The Journal of Chemical Physics, 2022, 156(18): 185101. https://doi.org/10.1063/5.0088522

[18] Chen P, Luo C, Deng Y, et al. Implications for Chk1 Regulation: The 1.7 Å Crystal Structure of Human Cell Cycle Checkpoint Kinase Chk1. Cell, 2000, 100(6): 681–692. https://doi.org/10.1016/S0092-8674(00)80704-7

[19] Stec B, Holtz K M, Wojciechowski C L, Kantrowitz E R. Structure of the Wild-Type TEM-1 β-Lactamase at 1.55 Å and the Mutant Enzyme Ser70Ala at 2.1 Å Suggest the Mode of Noncovalent Catalysis for the Mutant Enzyme. Acta Crystallographica Section D: Biological Crystallography, 2005, 61(8): 1072–1079. https://doi.org/10.1107/S0907444905014356

[20] Betzi S, Alam R, Martin M P, et al. Discovery of a Potential Allosteric Ligand Binding Site in CDK2. ACS Chemical Biology, 2011, 6(5): 492–501. https://doi.org/10.1021/cb100410m

[21] Avery C, Baker L, Jacobs D J. Functional Dynamics of Substrate Recognition in TEM Beta-Lactamase. Entropy, 2022, 24(5): 729. https://doi.org/10.3390/e24050729

[22] Shan Y, Mysore V P, Leffler A E, et al. How Does a Small Molecule Bind at a Cryptic Binding Site? PLoS Computational Biology, 2022, 18(3): e1009817. https://doi.org/10.1371/journal.pcbi.1009817

[23] Cooper A, Dryden D T F. Allostery without Conformational Change: A Plausible Model. European Biophysics Journal, 1984, 11(2): 103–109. https://doi.org/10.1007/BF00276625

[24] Vanderpool D, Johnson T O, Ping C, et al. Characterization of the CHK1 Allosteric Inhibitor Binding Site. Biochemistry, 2009, 48(41): 9823–9830. https://doi.org/10.1021/bi900258v

[25] Horn J R, Shoichet B K. Allosteric Inhibition Through Core Disruption. Journal of Molecular Biology, 2004, 336(5): 1283–1291. https://doi.org/10.1016/j.jmb.2003.12.068

[26] Maveyraud L, Pratt R F, Samama J-P. Crystal Structure of an Acylation Transition-State Analog of the TEM-1 β-Lactamase. Mechanistic Implications for Class A β-Lactamases. Biochemistry, 1998, 37(8): 2622–2628. https://doi.org/10.1021/bi972501b

[27] Stetz G, Tse A, Verkhivker G M. Ensemble-Based Modeling and Rigidity Decomposition of Allosteric Interaction Networks and Communication Pathways in Cyclin-Dependent Kinases: Differentiating Kinase Clients of the Hsp90-Cdc37 Chaperone. PLoS ONE, 2017, 12(11): e0186089. https://doi.org/10.1371/journal.pone.0186089

[28] Kalescky R J B, Zhou H-Y, Liu J, Tao P. Rigid Residue Scan Simulations Systematically Reveal Residue Entropic Roles in Protein Allostery. PLoS Computational Biology, 2016, 12(4): e1004893. https://doi.org/10.1371/journal.pcbi.1004893

[29] Galdadas I, Qu S, Oliveira A S F, et al. Allosteric Communication in Class A β-Lactamases Occurs via Cooperative Coupling of Loop Dynamics. eLife, 2021, 10: e66567. https://doi.org/10.7554/eLife.66567

[30] Atilgan C, Atilgan A R. Perturbation-Response Scanning Reveals Ligand Entry-Exit Mechanisms of Ferric Binding Protein. PLoS Computational Biology, 2009, 5(10): e1000544. https://doi.org/10.1371/journal.pcbi.1000544

[31] Mitchell M R, Tlusty T, Leibler S. Strain Analysis of Protein Structures and Low Dimensionality of Mechanical Allosteric Couplings. Proceedings of the National Academy of Sciences, 2016, 113(40): E5847–E5855. https://doi.org/10.1073/pnas.1609462113

[32] Tsai S-T, Kuo E-J, Tiwary P. Learning Molecular Dynamics with Simple Language Model Built upon Long Short-Term Memory Neural Network. Nature Communications, 2020, 11(1): 5115. https://doi.org/10.1038/s41467-020-18959-8

[33] Herzog S, Tetzlaff C, Wörgötter F. Transfer Entropy-Based Feedback Improves Performance in Artificial Neural Networks. arXiv:1706.04265, 2017. https://doi.org/10.48550/arXiv.1706.04265

[34] Pérez-Hernández G, Paul F, Giorgino T, De Fabritiis G, Noé F. Identification of Slow Molecular Order Parameters for Markov Model Construction. The Journal of Chemical Physics, 2013, 139(1): 015102. https://doi.org/10.1063/1.4811489

[35] TEntroPy: A Transfer Entropy Python Package for Analyzing Molecular Dynamics Simulations. GitHub. https://github.com/ryovanno/TEntroPy

[36] Yovanno R, Lau A. Data for "Directional information flow as a tool for analyzing protein allostery". Zenodo, 2026. https://doi.org/10.5281/zenodo.20777461


## Others

祝好~