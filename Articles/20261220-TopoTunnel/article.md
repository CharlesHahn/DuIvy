# JCTC | TopoTunnel：跨异构分子动力学系综的酶隧道对应拓扑引导框架

**题目**：《TopoTunnel：跨异构分子动力学系综的酶隧道对应拓扑引导框架》（*TopoTunnel: A Topology-Guided Framework for Enzyme Tunnel Correspondence across Heterogeneous Molecular Dynamics Ensembles*）
**期刊**：*Journal of Chemical Theory and Computation*（JCTC，ACS），2026 年，22(24)：13685–13699
**发表时间**：2026 年 12 月 7 日在线发表；2026 年 12 月 22 日刊出于第 22 卷第 24 期
**第一作者**：Yapeng Liu（School of Artificial Intelligence (School of Software), Yanshan University, Qinhuangdao 066004）
**通讯作者**：Dongliang Guo（School of Artificial Intelligence (School of Software), Yanshan University；The Key Laboratory for Software Engineering of Hebei Province；dongliangguo@ysu.edu.cn）
**DOI**：10.1021/acs.jctc.6c01587　**PMID**：43147193

## 摘要

蛋白隧道分析对于阐明底物进入、产物释放和分子输运路径的动态变化至关重要。然而，在分子动力学模拟中，持续的构象运动会移动隧道坐标、重塑瓶颈并重新分配路径群体。异构分子动力学系综由涵盖不同构象态、采样方案或相关蛋白变体的独立轨迹构成；由于隧道观测分散在不同帧与空间簇中，隧道身份难以辨认，跨系综的隧道对应关系与突变引起的隧道重塑也难以厘清。

作者提出了拓扑引导框架 TopoTunnel，用局部结构上下文替代原始坐标来表征路径，从而建立异构分子动力学系综间的蛋白隧道对应关系。每个隧道路径点均用按表面间隙排序得到的四原子描述符编码，完整路径则投影到共享参考构象。随后，基于约束的匹配根据残基组成、出口位置与路径长度检索对应的路径集合。为辅助解读，协同视觉分析将这些路径的动态变化与瓶颈残基及网络组织联系起来。实验结果显示，TopoTunnel 具有刚体变换不变性；相比于作为对照的主导重叠 CAVER 簇，它检索到的跨状态路径集合与源集合的一致性更高；它还揭示了单残基统计所掩盖的突变相关残基网络重组。

![graphical_abstract](figures/graphical_abstract.png)

**图摘要｜** TopoTunnel 以四原子描述符表征隧道路径点，并对照内衬残基组成；示例中野生型（WT）与变体 A 的隧道匹配，与变体 B 的隧道不匹配

## 1. 引言

蛋白隧道是底物进入、产物释放与分子输运的通道，原文将其视为决定酶功能与配体输运动力学的结构因素[1][2][3]。隧道几何与理化组成调控分子的可达性、输运选择性以及底物进入或产物释放相关的动力学步骤[4][5]；这些性质由内衬残基与构象动力学共同塑造，内衬或门控残基因位点突变等改变时，隧道性质与输运能力随之重塑[1][6]。分子动力学（molecular dynamics, MD）模拟常用于采样构象柔性[7]。在覆盖不同构象态、采样方案或相关蛋白变体的异构 MD 系综中，持续构象运动会移动隧道坐标、重塑瓶颈并重新分配路径群体[8][9]；同一条输运路线可能以碎片化观测分散在多个帧与空间簇中，使跨系综对应与突变相关路径重塑的表征变得困难[1]。

原文把基于坐标的聚类在跨系综对应中的失效归结为两类（图 1）：空间邻近可把来自相关蛋白变体、坐标重叠但周围残基环境不同的路径错误合并（假合并，false merge）；构象或采样依赖的位移可把保留相似局部结构上下文的对应路径错误拆开（假分裂，false split）[1]。

![fig1](figures/fig1.png)

**图 1｜** 异构 MD 系综间隧道对应失效的示意：空间聚类可在来自相关蛋白变体的路径坐标重叠但周围残基环境不同时将其错误合并（左，假合并）；构象或采样依赖的位移也可把保留相似局部结构上下文的对应路径错误拆分到不同簇（右，假分裂）。图中基线、突变体与修饰体系代表仅凭空间邻近无法可靠确定隧道身份的相关数据集

已有方法分别处理对应问题的不同侧面。HOLE、MOLE、MolAxis、SLITHER 与 POVME 等静态检测器用于识别、追踪或量化单个结构中的孔道、隧道、空腔与配体进入路线[10][11][12][13][14]；CAVER、AQUA-DUCT、trj_cavity、EPOCK 与 MoMA-LigPath 等轨迹方法通过逐帧几何检测、口袋体积跟踪、分子输运事件或模拟配体解离刻画路径动力学[15][16][17][18][19][20]。其中 HOLE 沿通道轴优化探针球半径，MOLE、MolAxis 与 CAVER 借助图、Voronoi 或探针可达几何表示识别内部路线[10][11][12][15][16]；AQUA-DUCT 追踪溶剂或配体分子，空腔类轨迹工具汇总口袋体积与形状的时序波动[17][18][19]。

在非刚性构象变化下，基于空间相似性的聚类仍可能把同一功能隧道的路径分散到多个簇，或在依赖原始坐标时合并不同局部环境的路径[1]。MDpocket 与 PocketSCP 等口袋方法以密度聚合或参考构象投影缓解运动不稳定性[21][22]，其对象仍为紧凑体积区域，覆盖不到延伸输运路径。蛋白隧道是有方向、连续的路径状结构，其身份取决于局部结构上下文、沿路径连续性、瓶颈顺序、出口位置与残基组成[1][2][3]；原文认为，现有方法尚未给出能在异构 MD 系综间保持隧道身份的稳定、拓扑感知表示[1]。

跨异构 MD 系综的比较可视化同样受限于隧道身份难以保持。VMD、UCSF Chimera 与 NGL Viewer 等通用查看器提供结构渲染与交互检查[23][24][25]；面向隧道的工具主要服务于单结构检查、单轨迹探索与主导路径局部分析[26]，AnimoAminoMiner 提供隧道几何、宽度剖面与内衬氨基酸的协同表示[27]，TRAPP 与 VAPPD 等口袋系统则刻画瞬态结合口袋及动态口袋的时间演化与残基组成[28][29]。这些工具多局限于孤立数据集，跨变体或状态比较往往依赖重复的数据转换、人工路径选择与跨数据集核对[1]。原文指出，仅凭视觉比较无法确定不同数据集的路径是否代表同一隧道，因为空间邻近或外观相似不保证周围结构上下文得到保留；需要拓扑引导框架检索源相关跨状态路径，再以协同视觉分析检查对应关系[1]。

针对上述问题，作者提出 TopoTunnel，以局部结构上下文表征隧道路径的身份：每个路径点由经表面间隙排序的四原子描述符编码，完整路径投影到共享参考构象；源条件约束匹配按残基组成、出口位置与路径长度，跨轨迹、构象态、采样方案与相关蛋白变体检索对应路径集合。建立对应后，协同视觉分析连接路径与瓶颈、内衬残基、残基对、残基组合及空间簇[1]。原文报告，实验与案例研究表明 TopoTunnel 对刚性变换不变，检索到的跨状态路径集合比主导重叠的 CAVER 聚类比较对象具有更高来源一致性，并揭示单残基统计无法刻画的突变相关瓶颈网络重组[1]。

## 2. 方法

TopoTunnel 通过拓扑引导流程建立异构 MD 系综间的蛋白隧道对应。如图 2 所示，框架包含四个环节：每条隧道表示为有序路径点序列，每个点由经表面间隙排序的局部锚点四元组编码，得到残基感知的拓扑描述符；从源数据集按最小均方根偏差（root-mean-square deviation, RMSD）准则选取代表性构象作为统一参考；目标数据集的路径按拓扑锚点映射到该参考构象；TopoTunnel 再以约束路径匹配，联合考虑残基组成、出口位置与路径长度检索拓扑兼容候选；所得路径集合通过协同视图检查路径分布、内衬残基变化与局部残基构型[1]。

![fig2](figures/fig2.png)

**图 2｜** TopoTunnel 工作流程总览：(a) 每条隧道路径被分解为有序路径点序列，每个点由按表面间隙排序选出的局部锚点四元组编码；(b) 按最小均方根偏差（RMSD）准则从源数据集选取代表性参考构象；(c) 目标数据集的隧道路径依据拓扑锚点映射到参考构象；(d) 约束匹配得到的路径通过协同视觉视图检查，展示路径分布、残基水平差异与局部结构上下文

### 2.1 隧道的拓扑表示

蛋白隧道的几何与理化性质由周围壁原子、内衬残基与局部瓶颈区域共同塑造，这些要素变化会影响底物输运、产物释放与整体酶功能[1][2][3][5]。TopoTunnel 沿每条隧道路径引入局部拓扑表示，刻画每个路径点与周围蛋白原子环境的结构关系，避免只依据空间坐标判定隧道身份[1]。该表示受内部空腔与隧道的 Voronoi 建模启发[30][31]：Voronoi 顶点或 alpha-shape 元素通常由局部接触原子确定，而实际相关原子数有时超过四个；为构造统一表示，作者用表面间隙排序选出的四个蛋白原子定义固定长度描述符[1][31]。

对路径点 $P_i$ 与候选原子 $a$，表面间隙定义为 $g(P_i, a) = \lVert \mathbf{x}(P_i) - \mathbf{x}(a) \rVert_2 - r(P_i) - r(a)$，其中 $\mathbf{x}$ 与 $r$ 分别为坐标、隧道点半径或原子半径。表面间隙最小的四个原子被保留为锚点，在维持下游映射所需稳定维度的同时保留主要局部几何上下文；作者由此构造锚点四元组 $A(P_i) = \langle a_{i1}, a_{i2}, a_{i3}, a_{i4} \rangle$，作为该点局部结构环境的原子级描述符[1]。原文说明，这里的“拓扑”指路径点与锚原子身份之间的离散关联关系，并未采用数学拓扑中的形式不变量；保留原子身份而另行映射坐标使描述符对刚体旋转与平移不变，且比原始坐标更不敏感于隧道漂移[1]。

### 2.2 参考构象构建与路径映射

为在不同数据集与构象态间比较隧道路径，TopoTunnel 把所有路径映射到共同的参考构象空间，以降低刚体运动与局部路径漂移的影响[1]。参考构象构建从源数据集开始：作者计算构象间的 RMSD 值[32]，把总体 RMSD 最小的构象选为典范参考构象 $C_{\mathrm{ref}}$。对于涉及残基替换的数据集，作者构建突变感知参考构象：将突变数据集全部构象与 $C_{\mathrm{ref}}$ 比较，仅用主链原子 N、Cα 与 C 计算 RMSD，选主链 RMSD 最小的构象作为模板，将其刚性对齐到 $C_{\mathrm{ref}}$ 坐标框架，再把被替换残基的原子坐标替换进 $C_{\mathrm{ref}}$；该参考只用于拓扑引导的坐标映射，不用于能量评估或分子模拟[1]。

路径映射时，对路径点 $P_i$ 及其锚点四元组，算法在 $C_{\mathrm{ref}}$ 中找到对应四个锚原子，以其质心作为 $P_i$ 的映射位置，对路径所有点重复即得映射路径；涉及残基替换时，映射前按替换残基定义调整对应锚原子身份，其余保持不变。由此，跨构象隧道比较转化为共同结构上下文下映射路径几何的比较[1]。

### 2.3 基于约束的路径匹配

完成参考映射后，目标路径与选定参考路径集合的直接比较仍可能受空间异质隧道群体干扰。为把后续分析限制在拓扑兼容候选上，作者引入基于残基组成与几何统计的约束匹配策略（图 3）[1]。设初始源路径簇为 $P_{\mathrm{initial}}$，$R(p)$ 为路径 $p$ 的内衬残基集合；为避免瞬态几何离群点扩大参考边界，作者引入保留参数 $K \in (0, 1]$，称为保留比例（keep ratio），参考残基集合取完整源簇所有路径内衬残基的并集 $R_{\mathrm{ref}}$。出口约束保留距初始出口质心最近的 $\lceil K|P_{\mathrm{initial}}| \rceil$ 条路径，并重新计算容许中心 $\mathbf{e}_{\mathrm{ref}}$ 与半径 $r_{\mathrm{ref}}$；路径长度约束从排序后长度分布两端各移除 $\lfloor |P_{\mathrm{initial}}|(1 - K)/2 \rfloor$ 个观测值，定义 $[L_{\mathrm{min}}, L_{\mathrm{max}}]$。减小 $K$ 只收紧几何约束，仍保留完整源簇的残基集合[1]。

设 $P_{\mathrm{target}}$ 为目标数据集的候选路径集合。候选路径 $q \in P_{\mathrm{target}}$ 被视为拓扑兼容并匹配成功，当且仅当同时满足 $R(q) \subseteq R_{\mathrm{ref}}$、$\lVert \mathbf{e}(q) - \mathbf{e}_{\mathrm{ref}} \rVert_2 \le r_{\mathrm{ref}}$ 与 $L_{\mathrm{min}} \le L(q) \le L_{\mathrm{max}}$；满足全部约束的路径构成匹配集合 $M_{\mathrm{source}\to\mathrm{target}}$，供后续比较分析使用[1]。

![fig3](figures/fig3.png)

**图 3｜** 基于约束的路径匹配策略：数据集 $A$ 中的完整源路径集合定义参考残基集合，经 $K$ 保留的出口观测与修剪后的源路径长度分布分别定义出口边界与长度边界（示意图以下标 $A$ 标记这些源派生量）；数据集 $B$ 中的候选路径依次经过残基集合包含、出口位置一致性与路径长度兼容性筛选，同时满足三项约束的路径构成匹配集合 $M_{\mathrm{source}\to\mathrm{target}}$，用于后续比较分析

### 2.4 拓扑对应的可视化支持

建立对应后，匹配集合 $M_{\mathrm{source}\to\mathrm{target}}$ 用作后续残基水平、瓶颈水平与路径剖面比较的路径集合。作者说明，界面设计旨在让对应过程可被视觉检查，未引入额外匹配准则[1]。残基水平比较面板汇总所选路径集合之间的残基与残基组合变化；隧道集合视图在蛋白上下文中显示拓扑映射后的路径；残基视图把选定残基与帧分辨的局部结构联系起来（图 4）。这些协同视图便于检查匹配路径及其内衬残基如何跨数据集重组[1]。

![fig4](figures/fig4.png)

**图 4｜** 拓扑引导隧道对应的可视化支持：(a) 残基水平比较面板汇总所选路径集合之间的残基与残基组合差异；(b) 隧道集合可视化视图在共享蛋白上下文中显示拓扑映射后的路径；(c) 残基视图将选定残基与路径连接到帧分辨的局部结构构型

## 3. 实验评估

作者开展三类互补评估：检验拓扑引导路径表示的刚体不变性与构象稳定性；比较基于约束的对应检索与主导重叠 CAVER 空间聚类的源一致性，并检查结构对应在何种能量条件下保持或丧失；分析 LinB 变体间的残基对与高阶瓶颈模体重组[1]。

### 3.1 实验数据集

数据集按三项标准选取：有文献记录的隧道特征、覆盖不止一个蛋白体系、具备长时间尺度或多副本 MD 轨迹；这些标准提供结构语境，并使方法面对瞬态隧道重排、门控事件与局部涨落[1]。据此，作者选取细胞色素 P450 3A4（cytochrome P450 3A4, CYP3A4）与卤代烷脱卤酶 LinB 的 WT、Closed、Open 变体，后者分别对应 PDB ID 1MJ5、4WDQ 与 5LKA[8][9][33][34]；CYP3A4 有多条记录路径与较大构象可塑性，LinB 具有跨突变态的明显隧道重塑[1]。

MD 轨迹取自公开文献。CYP3A4 数据来自 Ackad 等人的系综，含 16 条独立副本，聚合采样约 4.4 µs[8]；作者去除水与脂质原子，保留蛋白与催化血红素基团，选取一个连续片段并均匀采样 500 帧[1]。LinB 数据来自 Mandal 等人，含三个变体的常规分子动力学（conventional molecular dynamics, cMD）与高斯加速分子动力学（Gaussian accelerated molecular dynamics, GaMD）轨迹[9][35]；每种方案与变体生成 5 条独立 5 µs 生产轨迹，每 200 ps 保存一帧，合计 150 µs。隧道由 CAVER 3.0 计算，起始区域与参数按对应研究调整（Supporting Information S1）[9][16]。

### 3.2 拓扑表示的稳定性

作者先在刚性变换下评估表示：将 CYP3A4 构象按 Cα 原子叠合后计算隧道，对结构与相应隧道坐标施加随机旋转（各轴在 [−180°, 180°] 内采样）与随机平移（各轴在 [−10, 10] Å 内采样）；所有路径转换为拓扑表示并映射到同一参考构象，比较变换前后的映射点坐标[1]。变换后的隧道在原始坐标系中发生位移，其拓扑映射表示却在共享参考构象内精确重合（图 5）：变换前后的映射点坐标完全一致，逐点坐标偏差均为零，验证了表示对所测试刚性变换的不变性[1]。

![fig5](figures/fig5.png)

**图 5｜** 拓扑映射对刚体变换的稳健性：上排为输入坐标空间中的原始隧道路径及其在共享参考构象中的映射表示，下排为同一批路径在随机旋转与平移后的情形及其映射表示；变换后的路径在输入坐标空间中发生位移，但其映射点坐标与原始路径相同，因而在共享参考构象中精确重叠

为评估非刚性构象变化下的稳定性，作者按锚原子集合的 Jaccard 相似度选择路径对（阈值 0.6 至 1.0、步长 0.05）；该准则仅用于按局部锚环境相似度分层，未被当作完整匹配的输出[1]。在每个阈值下比较配对路径在天然坐标系与共享参考空间中的逐点距离，无有效路径对的阈值略去，差异用双侧配对 Wilcoxon 符号秩检验评估[1]。映射在多数设定下降低相似路径距离，且映射后距离随阈值升高进一步减小，说明锚原子环境更相似的路径在参考空间更接近；该效应在 CYP3A4 中尤为明显，在原子集 Jaccard 阈值为 1.0 时，若干 LinB Open 与 Closed 比较的映射路径距离达到零（图 6）[1]。

![fig6](figures/fig6.png)

**图 6｜** 拓扑映射在不同 Jaccard 相似度阈值下对相似隧道路径空间分歧的定量影响：在每个相似度条件下，比较匹配路径投影到统一参考构象前后的成对空间距离；箱线图须为 $P_0$–$P_{99.99}$，\* 表示 $p < 0.05$，\*\* 表示 $p < 0.001$

作者还分析了 LinB WT 的离群案例（图 7）：两条路径在天然坐标中重叠较高，映射距离却仍然较大；目视检查显示两者出口区域残基环境相似，但活性位点附近锚原子组成不同，拓扑引导映射因而使共享隧道段保持接近，同时分开局部原子环境不同的区域[1]。

![fig7](figures/fig7.png)

**图 7｜** LinB WT 路径对的离群分析：虽然两条路径在天然坐标中重叠，拓扑引导映射仍将近活性位点处局部原子环境不同的区段分开；(a) 为原始空间坐标，(b) 为拓扑映射坐标，图中标出高相似度的一致区域与低相似度的分歧区域

### 3.3 基于约束的跨状态匹配评估

为检验约束匹配能否在少数选定隧道家族之外改进跨状态对应，作者把分析扩展到 LinB WT、Open 与 Closed 的全部隧道簇。每个有向状态比较以每个源空间簇为独立源集合，匹配结果为满足源簇残基包含、出口区域与路径长度约束的全部目标状态路径；空间基线定义为 CAVER 3.0 默认层次聚类[16]中贡献匹配路径数最多的单个目标簇，实验未采用 top-$k$ 截断、bootstrap 重采样或人工家族预选。300 个可能比较中，$K$ 为 0.6、0.7、0.8、0.9 与 1.0 时分别有 274、278、284、286 与 294 个非空目标集合[1]。

与主导重叠空间簇相比，匹配子集更好地保持了源隧道的残基环境（图 8）：差异在每个 $K$ 下经 Holm 校正后均显著（$p < 0.001$），平均相关性差值从 0.117（$K = 0.6$）增至 0.197（$K = 1.0$）；作者据此指出，共享源残基上下文的路径可分布在多个空间簇中，只选重叠最强的 CAVER 簇会丢弃部分对应关系[1]。形状结果则显示放松约束的代价：$K$ 为 0.6 至 0.9 时，匹配子集比主导重叠簇更接近源中心线（所有 $p < 0.001$），但平均距离减少量从 0.473 Å 降至 0.296 Å；$K = 1.0$ 时几何差异几乎消失（3.424 Å 对 3.485 Å，$p = 0.118$），不受限的源范围最终会纳入几何弥散的候选[1]。

![fig8](figures/fig8.png)

**图 8｜** 有向 LinB 状态比较中约束匹配的全簇评估：对每个源簇，将匹配子集与其主导重叠的目标 CAVER 簇比较；面板分别显示相对源的残基组成相似度、匹配子集中代表的 CAVER 簇数、到源的拓扑映射形状距离，以及各 $K$ 下由主导重叠簇贡献的比例。统计符号表示匹配子集与主导重叠簇之间的双侧配对 Wilcoxon 符号秩检验；图中 10 项检验按 Holm 程序统一校正，\* 表示 $p < 0.05$，\*\* 表示 $p < 0.001$

簇分布统计解释了这一权衡：$K$ 从 0.6 增至 1.0 时，匹配子集内平均主导簇比例从 0.774 降至 0.571，代表 CAVER 簇数中位数从 4 升至 11[16]。$K = 0.8$ 下，300 个比较中 284 个得到非空集合，中位路径数为 372；匹配子集保持 0.130 的残基相关性差值，并在平均 4 个簇范围内把平均形状距离降低 0.335 Å。作者据此把 $K = 0.8$ 作为来源一致性、几何特异性与数据覆盖的折中操作点，未把它当作经验过拟合或普遍最优的取值[1]。

在结构评估基础上，作者用 Mandal 等人的 LinB 各变体 CaverDock v1.1 隧道能量剖面[9][36]检查结构对应是否伴随能量一致性：上界能量剖面以归一化路径进度参数化并线性插值到 200 个等距位置，每个路径集合取平均；三项度量为平均曲线 RMSE、峰高差与过渡态 Wasserstein 距离，对 2-溴乙醇（BE）、溴离子（BR）、1,2-二溴乙烷（DBE）与水（H2O）评估，数值越低表示能量一致性越高，单位为 kcal mol⁻¹；配对比较用双侧 Wilcoxon 符号秩检验，以配体水平案例为分析单元，Holm 校正在四个预设假设族内分别进行[1]。四种物种分别代表卤代烷底物、醇产物、释放卤离子及小极性溶剂与水解反应物[1]。

作者先用 WT 隧道家族的异构混合池建立基准：每次划分以某一家族 50 条路径为源，候选池含同家族 50 条留出路径与另两个家族等量采样的 50 条负样本。$K = 0.8$ 时，60 个检索案例的精确率为 1.000、召回率为 0.634、$F_1$ 分数为 0.772、富集因子为 2.000[1]；相对规模匹配随机子集，平均曲线 RMSE、峰高差与过渡态 Wasserstein 距离分别降低 66.7%、79.4% 与 72.7%（均 $p < 0.001$；图 9a）。保留集合无跨家族假阳性，召回率不完整说明策略偏向特异性[1]。同质 50/50 负对照（Supporting Information S2）中，三项差值仅 0.010–0.012 kcal mol⁻¹ 且方向不一致，虽可被统计检出（3600 个配体水平比较），但无一致或实际可见的能量差异，说明策略用于从异构池过滤无关备选，不能为已同质家族优化能量[1]。

随后评估 WT、Open 与 Closed 间全部六个有向比较：三个家族、六种状态转移与四种配体在 $K = 0.8$ 时共 72 个配体水平案例。全局平均显示匹配子集未优于完整目标家族系综：平均曲线 RMSE 由 0.664 升至 0.706（$p = 0.0259$），峰高差与过渡态 Wasserstein 距离升高经校正后不显著（$p = 0.0637$ 与 0.955），说明结构对应并不蕴含突变态间能量等价[1]。全局平均还掩盖了 P1B、P3 与 ST 的可重复差异（图 9b）：P1B 三项平均距离均降低，其中峰高差与过渡态 Wasserstein 距离显著、RMSE 不显著；P3 三项均变差且全部显著；ST 居中，仅 RMSE 显著变差。约束匹配因此只在部分家族中保持能量学，家族平均会掩盖成功对应与局部重塑下的失效[1]。

家族特异性与突变残基参与度变化相关：WT 到 Closed 时，Leu177 在 P1B（98.6% 至 100.0%）与 ST（98.5% 至 96.6%）保持较高频率，在 P3 中由 23.9% 增至 64.2%；WT 到 Open 的 P3 中，Trp140 由 38.8% 增至 73.7%，残基 177 由 23.9% 增至 100.0%[1]。这些观察推动后续局部化学检查，本身尚不能解释能量差异；参数扫描（Supporting Information S3）显示三项均值都较低的转移—家族组合数在 $K = 0.7$ 与 0.8 时最高（5/18），$K = 1.0$ 时降至 3 个，且参数调整未消除与广泛局部重塑相关的能量差异[1]。作者总结，结构对应不必然意味着能量等价；TopoTunnel 能在蛋白变体间追踪结构对应的隧道集合，同时保留突变相关局部重塑引入的能量差异[1]。

![fig9](figures/fig9.png)

**图 9｜** 约束隧道匹配的关键能量验证结果：(a) WT 内混合池比较，各能量距离指标按规模匹配随机混合子集的均值归一化，低于 1 的数值表示比随机选择与源系综更一致，横轴下方百分数报告匹配子集优于随机子集的配对案例比例；(b) $K = 0.8$ 时匹配子集相对完整目标系综的平均差值，定义为完整目标距离减去匹配子集距离，正值表示距离减小、负值表示距离增大；统计符号为双侧配对 Wilcoxon 符号秩检验，$p$ 值在预设的混合池与隧道家族特异假设族内按 Holm 校正，\* 表示 $p < 0.05$，\*\* 表示 $p < 0.001$

### 3.4 LinB 变体间的残基对网络重构

单残基频率可说明某残基是否参与瓶颈，却不能说明它是否保持相同的瓶颈共现关系；作者因此把分析扩展到瓶颈残基对与高阶模体[1]。P1B 与 P3 分别由 WT-cMD1 的簇 1 与簇 10 初始化，在 $K = 0.8$ 时与 WT、Closed、Open 各五个 cMD 副本匹配，瓶颈残基由最小半径路径点处的锚点四元组定义。对残基对 $(i, j)$，$f_{ij} = N_{ij}/N$，$c_{j\mid i} = N_{ij}/N_i$；状态水平数值先在各副本分别计算再等权平均。本节残基使用蛋白序列编号，对应的 MD 轨迹索引整体小一位[1]。

所得网络的功能相关性得到早期研究支持：必要运动分析表明功能相关构象变化集中在调节特异性的帽结构域，并影响与埋藏活性位点的溶剂交换[37]；定量底物特异性分析把 Asp108、Phe143、Phe151、Phe169、Trp207、Pro208、Ile211、Leu248 与 His272 定为第一壳层特异性决定残基，并把 Pro144、Asp147、Leu177 与 Ala247 列为适合调节特异性的隧道残基[38]。这些位置与 P1B、P3 瓶颈网络中回收的残基对应，本次分析新识别出其协同关系如何跨变体变化[1]。

P1B 结果显示 L177W 与瓶颈网络替换相关，并未简单强化 WT 门控（图 10a）：WT 中 108–272 与 169–272 对分别出现在 31.5% 与 25.9% 的匹配路径中，Closed 中降至 13.2% 与 3.2%，而 177–272 由 0.4% 增至 38.6%，177–248 由 6.3% 增至 24.7%[1]。条件分析确认这不能仅由残基 177 瓶颈频率升高解释：给定残基 177 形成瓶颈，其与残基 147 配对的条件概率由 64.9% 降至 9.9%，与残基 272 由 1.4% 升至 47.0%；给定残基 272 形成瓶颈，其与残基 177 配对由 0.8% 升至 75.9%，与残基 108、169 配对分别由 72.6% 降至 31.6%、由 59.7% 降至 7.5%；这些方向在全部五个 WT 到 Closed 比较中重现[1]。高阶模体进一步定位替换：WT 模体 38–108–169–272 由 6.77% 降至 0.69%，177–248–272 由 0.06% 增至 19.08%，两项变化均见于五个副本，表明 L177W 把 P1B 收缩区域围绕新的 Trp177–Leu248–His272 模块重组，同时削弱原有催化侧瓶颈排列[1]。

该解释与独立的动力学和配体释放计算一致：Biedermannová 等人报告，合并 p1 路径出现率由 WT 的 80% 降至 L177W 的 44%，p1b 由 73% 降至 44%，p1a 不再被检出；溴离子约 2.8 ns 内通过 p1b 离开 WT，L177W 中 10 ns 内未观察到释放，释放由一步变为两步；L177W 中 His272 对溴离子吸引更强、Asp108 排斥更强，并与 Trp177 存在反应坐标依赖相互作用[6]。作者指出，文献未直接验证新测得的残基对频率，但隧道出现率、动力学行为、配体—残基能量学与瓶颈网络替换的一致性支持当前解释的机制合理性[1]。

P3 显示出涉及 Open 变体三个额外替换的协调网络重连（图 10b）：Closed 与 Open 之间，残基 211 的边缘参与度几乎不变（39.2% 对 37.5%），但与残基 143 的关联减弱，与残基 208、248 的关联增强；残基 140 与 143 发生互补伙伴交换，140 与 Arg155 的条件关联由 51.7% 降至 2.2%，与 143 的关联由 7.4% 升至 69.8%，143 的偏好伙伴由 211 转向 213；这些方向在全部五个 Closed 到 Open 比较中重现[1]。Closed 主导模体 140–155–213 几乎消失（14.41% 至 0.05%），Open 中以 140–143–213 和 151–208–211 为中心的模体富集；作者指出，即使单残基频率稳定或下降，Open 替换仍会重组耦合瓶颈网络，Pro208、Ile211 与 Leu248 的参与进一步支持网络的功能相关性[38]。

![fig10](figures/fig10.png)

**图 10｜** $K = 0.8$ 时 LinB 瓶颈残基网络的突变相关重连：(a) WT、Closed 与 Open 中若干 P1B 瓶颈残基对的出现频率，数值为五个 cMD 副本的等权平均；(b) P3 中的条件共现概率，$P(j \mid i)$ 表示包含突变位点残基 $i$ 的瓶颈中同时包含残基 $j$ 的百分比；(c) Closed 到 Open 的 P3 丰度与瓶颈模体浓度联合变化，每条灰线连接一次 Closed 到 Open 的副本比较，较大的彩色点表示副本等权平均；主导模体比例由每个状态和副本各 5,000 个含 100 条路径的无放回子样本估计，以控制 Open 路径群体更大的影响；所有残基编号使用蛋白序列编号，对应的 MD 轨迹索引小一位

一个可交互复现的查询以 Closed-cMD2 簇 10 为源、在 $K = 0.8$ 下查询 Open-cMD2，恢复相同模体替换并显示对应路径集合（图 11a）；帧索引 17187 处的代表性比较显示 Closed 的 140–155–213 与 Open 的 140–143–213 瓶颈的局部构型（图 11b）。界面示例用于可视化系综分析识别的重组，定量结论仍基于全部五副本[1]。

![fig11](figures/fig11.png)

**图 11｜** P3 瓶颈模体替换的可交互复现可视化：(a) 原生 Residue Combination Compare 工作区以 Closed-cMD2 簇 10 为源、在 $K = 0.8$ 下查询 Open-cMD2，1,478 条源路径检索到 2,490 条 Open-cMD2 路径；插图为共享蛋白上下文中的 Closed 源路径（蓝色）与检索到的 Open 路径（橙色），瓶颈约束的三残基表显示 140–155–213 减少，同时 140–143–213、138–143–213 与 151–208–211 增加，表中差值按 Open 减 Closed 计算；(b) 帧索引 17187 处的代表性局部构型显示 Closed 的 140–155–213 瓶颈与 Open 的 140–143–213 瓶颈；Closed-cMD2 与 Open-cMD2 是独立轨迹，共享的帧索引仅用于配对可视化，不表示时间对应；该代表性界面视图展示模体替换，状态水平定量结论基于五副本分析

伙伴重新分配伴随 P3 丰度与模体浓度变化：匹配 P3 路径平均数从 Closed 的 446.2 增至 Open 的 2284.8，趋势在全部五副本中一致[1]。为控制样本量偏差，作者从每个状态—副本集合无放回抽取 5,000 个含 100 条路径的子样本；稀释后平均主导模体比例在全部五副本中由 17.2% 降至 13.0%（图 10c）。稀释后的 Shannon 多样性未在每个副本中一致升高，但主导模体比例降低稳健表明瓶颈分散化；Open 的 P3 出现率增强因此不能归因于单个新主导门控，三个替换协同重塑收缩区域：W140A 去除原有 Trp140–Arg155 结构限制，F143L 把残基 143 从 211 改向 213，I211L 参与涉及 Pro208 与 Leu248 的替代局部构型，共同产生更宽、更容许的可行输运排列[1]。

已有研究显示，W140A/F143L/I211L 促进 α5 螺旋运动、加宽 P3、减少亲脂相互作用并增加配体与水转移，L177W 与 I211L 的协同表明集体突变效应[39][40]；Mandal 等人也观察到 Open 中更频繁、更宽的 P3 开放[9]。作者指出，这些研究未直接显示对应 P3 路径的瓶颈残基关系如何跨变体重组，这正是 TopoTunnel 解释的层次：跨变体匹配建立可比 P3 集合，残基对与模体分析揭示残基 211 在边缘频率相近时切换伙伴并参与更不集中的瓶颈网络；框架把已知 P3 开放表型与路径分辨的结构假说联系起来，即 Open 替换重新分配协同瓶颈约束，并未简单移除主导门控，并为定向突变与后续模拟提供方向[1]。

作者进一步总结，框架识别出稳定边缘频率掩盖伙伴切换（残基 211）、参与度降低与特定替代模体形成共存（残基 140）、非突变残基变化掩盖结构伙伴替换（His272）等网络重组形式；这些模式与已有动力学趋势的一致性不能替代独立实验验证，但支持所得解释的机制相关性，识别出的残基对与模体为定向突变、回复突变模拟与隧道工程研究提供了以计算为基础的具体靶点[1]。

## 4. 局限与未来工作

作者指出，尽管 TopoTunnel 为跨构象态追踪对应隧道提供了基于拓扑的框架，仍存在若干方法学边界：四原子描述符可能在局部涨落使表面间隙值几乎相同的原子重新排序时变化，在映射路径中引入局部拓扑噪声；框架分析由 CAVER 3.0 等上游工具生成的隧道集合，因采样不完整或检测设置而遗漏的隧道无法在下游恢复；基于约束的匹配属于参考引导的检索，未采用无监督的从头发现方式，适合追踪与源相关的路径，检测拓扑无关的辅助路径则需要互补的无参考策略[1]。

未来工作将在表示、发现与能量分析三个层面处理这些边界。作者提出，概率化、密度加权的邻域表示可显式建模近并列锚原子之间的不确定性，提高对局部结构呼吸的稳健性；与基于密度的无监督聚类结合后，可支持完整动态隧道景观的无参考组织，同时保留拓扑感知的跨数据集比较；匹配路径集合还可与互补能量协议结合，例如用分子力学/广义玻尔兹曼表面积（molecular mechanics/generalized Born surface area, MM/GBSA）表征状态依赖的相互作用能量学，用平均力势计算量化配体输运自由能垒。作者认为，这些扩展会把隧道重塑与能量后果更直接地联系，并拓宽 TopoTunnel 在机理分析、隧道工程与配体输运研究中的用途[1]。

## 5. 结论

在该工作中，作者提出 TopoTunnel，一个在异构 MD 系综间建立蛋白隧道对应的拓扑引导框架。该框架以表面间隙排序四原子描述符表示路径点局部结构上下文，把完整路径投影到共享参考构象，并按残基组成、出口位置与路径长度执行源条件约束检索[1]。在 CYP3A4 与 LinB 上，实验显示框架对测试的刚性变换精确不变，跨状态路径集合比主导重叠 CAVER 聚类比较对象保留更高源一致性；结构对应并不必然意味着能量等价，当突变重塑局部理化环境时尤其如此；残基对与瓶颈模体分析揭示了单残基频率无法分辨的突变相关网络重组[1]。作者总结，通过重新连接分散在帧、构象态、采样方案与空间簇中的路径观测，TopoTunnel 使持续输运路径可在异构 MD 系综间追踪，为跨系综隧道比较以及蛋白动力学与突变相关瓶颈重组调控分子输运的研究提供基础[1]。

## 6. 代码与数据

原文在 Supporting Information 列出源代码位置（https://github.com/TowlGol/TopoTunnel）与数据记录（https://zenodo.org/records/21287445；DOI：10.5281/zenodo.21287445）[1]。

## 参考资料

[1] Liu Y, Guo D, Xue T, Wang Y. TopoTunnel: A Topology-Guided Framework for Enzyme Tunnel Correspondence across Heterogeneous Molecular Dynamics Ensembles. Journal of Chemical Theory and Computation, 2026, 22(24): 13685–13699. https://doi.org/10.1021/acs.jctc.6c01587. PMID: 43147193

[2] Góra A, Brezovsky J, Damborsky J. Gates of Enzymes. Chemical Reviews, 2013, 113(8): 5871–5923. https://doi.org/10.1021/cr300384w

[3] Kingsley L J, Lill M A. Substrate Tunnels in Enzymes: Structure-Function Relationships and Computational Methodology. Proteins: Structure, Function, and Bioinformatics, 2015, 83(4): 599–611. https://doi.org/10.1002/prot.24772

[4] Kokkonen P, Bednar D, Pinto G, Prokop Z, Damborsky J. Engineering Enzyme Access Tunnels. Biotechnology Advances, 2019, 37(6): 107386. https://doi.org/10.1016/j.biotechadv.2019.04.008

[5] Marques S M, Daniel L, Buryska T, et al. Enzyme Tunnels and Gates As Relevant Targets in Drug Design. Medicinal Research Reviews, 2017, 37(5): 1095–1139. https://doi.org/10.1002/med.21430

[6] Biedermannová L, Prokop Z, Góra A, et al. A Single Mutation in a Tunnel to the Active Site Changes the Mechanism and Kinetics of Product Release in Haloalkane Dehalogenase LinB. Journal of Biological Chemistry, 2012, 287(34): 29062–29074. https://doi.org/10.1074/jbc.M112.377853

[7] Karplus M, McCammon J A. Molecular Dynamics Simulations of Biomolecules. Nature Structural Biology, 2002, 9(9): 646–652. https://doi.org/10.1038/nsb0902-646

[8] Ackad E, Biggers L M, Meister M, Kontoyianni M. Equilibrium Landscape of Ingress/Egress Channels and Gating Residues of the Cytochrome P450 3A4. PLoS ONE, 2024, 19(3): e0298424. https://doi.org/10.1371/journal.pone.0298424

[9] Mandal N, Surpeta B, Brezovsky J. Reinforcing Tunnel Network Exploration in Proteins Using Gaussian Accelerated Molecular Dynamics. Journal of Chemical Information and Modeling, 2024, 64(16): 6623–6635. https://doi.org/10.1021/acs.jcim.4c00966

[10] Smart O S, Neduvelil J G, Wang X, Wallace B A, Sansom M S P. HOLE: A Program for the Analysis of the Pore Dimensions of Ion Channel Structural Models. Journal of Molecular Graphics, 1996, 14(6): 354–360. https://doi.org/10.1016/S0263-7855(97)00009-X

[11] Sehnal D, Svobodová Vařeková R, Berka K, et al. MOLE 2.0: Advanced Approach for Analysis of Biomacromolecular Channels. Journal of Cheminformatics, 2013, 5: 39. https://doi.org/10.1186/1758-2946-5-39

[12] Yaffe E, Fishelovitch D, Wolfson H J, Halperin D, Nussinov R. MolAxis: A Server for Identification of Channels in Macromolecules. Nucleic Acids Research, 2008, 36(suppl 2): W210–W215. https://doi.org/10.1093/nar/gkn223

[13] Lee P-H, Kuo K-L, Chu P-Y, Liu E M, Lin J-H. SLITHER: A Web Server for Generating Contiguous Conformations of Substrate Molecules Entering into Deep Active Sites of Proteins or Migrating through Channels in Membrane Transporters. Nucleic Acids Research, 2009, 37(suppl 2): W559–W564. https://doi.org/10.1093/nar/gkp359

[14] Durrant J D, de Oliveira C A F, McCammon J A. POVME: An Algorithm for Measuring Binding-Pocket Volumes. Journal of Molecular Graphics and Modelling, 2011, 29(5): 773–776. https://doi.org/10.1016/j.jmgm.2010.10.007

[15] Petřek M, Otyepka M, Banáš P, et al. CAVER: A New Tool to Explore Routes from Protein Clefts, Pockets and Cavities. BMC Bioinformatics, 2006, 7: 316. https://doi.org/10.1186/1471-2105-7-316

[16] Chovancová E, Pavelka A, Beneš P, et al. CAVER 3.0: A Tool for the Analysis of Transport Pathways in Dynamic Protein Structures. PLoS Computational Biology, 2012, 8(10): e1002708. https://doi.org/10.1371/journal.pcbi.1002708

[17] Magdziarz T, Mitusińska K, Gołdowska S, et al. AQUA-DUCT: A Ligands Tracking Tool. Bioinformatics, 2017, 33(13): 2045–2046. https://doi.org/10.1093/bioinformatics/btx125

[18] Páramo T, East A, Garzón D, Ulmschneider M B, Bond P J. Efficient Characterization of Protein Cavities within Molecular Simulation Trajectories: trj_cavity. Journal of Chemical Theory and Computation, 2014, 10(5): 2151–2164. https://doi.org/10.1021/ct401098b

[19] Laurent B, Chavent M, Cragnolini T, et al. Epock: Rapid Analysis of Protein Pocket Dynamics. Bioinformatics, 2015, 31(9): 1478–1480. https://doi.org/10.1093/bioinformatics/btu822

[20] Devaurs D, Bouard L, Vaisset M, et al. MoMA-LigPath: A Web Server to Simulate Protein-Ligand Unbinding. Nucleic Acids Research, 2013, 41(W1): W297–W302. https://doi.org/10.1093/nar/gkt380

[21] Schmidtke P, Bidon-Chanal A, Luque F J, Barril X. MDpocket: Open-Source Cavity Detection and Characterization on Molecular Dynamics Trajectories. Bioinformatics, 2011, 27(23): 3276–3285. https://doi.org/10.1093/bioinformatics/btr550

[22] Guo D, Zhao H, Huang J, et al. PocketSCP: A Method for Spatiotemporal Topological Visualization and Analysis of Protein Pocket Dynamics. Journal of Chemical Information and Modeling, 2025, 65(10): 5231–5241. https://doi.org/10.1021/acs.jcim.5c00728

[23] Humphrey W, Dalke A, Schulten K. VMD: Visual Molecular Dynamics. Journal of Molecular Graphics, 1996, 14(1): 33–38. https://doi.org/10.1016/0263-7855(96)00018-5

[24] Pettersen E F, Goddard T D, Huang C C, et al. UCSF Chimera—A Visualization System for Exploratory Research and Analysis. Journal of Computational Chemistry, 2004, 25(13): 1605–1612. https://doi.org/10.1002/jcc.20084

[25] Rose A S, Bradley A R, Valasatava Y, et al. NGL Viewer: Web-Based Molecular Graphics for Large Complexes. Bioinformatics, 2018, 34(21): 3755–3758. https://doi.org/10.1093/bioinformatics/bty419

[26] Jurčík A, Bednář D, Byška J, et al. CAVER Analyst 2.0: Analysis and Visualization of Channels and Tunnels in Protein Structures and Molecular Dynamics Trajectories. Bioinformatics, 2018, 34(20): 3586–3588. https://doi.org/10.1093/bioinformatics/bty386

[27] Byška J, Le Muzic M, Gröller M E, Viola I, Kozlíková B. AnimoAminoMiner: Exploration of Protein Tunnels and Their Properties in Molecular Dynamics. IEEE Transactions on Visualization and Computer Graphics, 2016, 22(1): 747–756. https://doi.org/10.1109/TVCG.2015.2467434

[28] Kokh D B, Richter S, Henrich S, et al. TRAPP: A Tool for Analysis of Transient Binding Pockets in Proteins. Journal of Chemical Information and Modeling, 2013, 53(5): 1235–1252. https://doi.org/10.1021/ci4000294

[29] Guo D, Feng L, Shi C, et al. VAPPD: Visual Analysis of Protein Pocket Dynamics. Applied Sciences, 2022, 12(20): 10465. https://doi.org/10.3390/app122010465

[30] Poupon A. Voronoi and Voronoi-Related Tessellations in Studies of Protein Structure and Interaction. Current Opinion in Structural Biology, 2004, 14(2): 233–241. https://doi.org/10.1016/j.sbi.2004.03.010

[31] Edelsbrunner H, Mücke E P. Three-Dimensional Alpha Shapes. ACM Transactions on Graphics, 1994, 13(1): 43–72. https://doi.org/10.1145/174462.156635

[32] Kabsch W. A Solution for the Best Rotation to Relate Two Sets of Vectors. Acta Crystallographica Section A, 1976, 32(5): 922–923. https://doi.org/10.1107/S0567739476001873

[33] Williams P A, Cosme J, Vinković D M, et al. Crystal Structures of Human Cytochrome P450 3A4 Bound to Metyrapone and Progesterone. Science, 2004, 305(5684): 683–686. https://doi.org/10.1126/science.1099736

[34] Marek J, Vévodová J, Smatanová I K, et al. Crystal Structure of the Haloalkane Dehalogenase from Sphingomonas paucimobilis UT26. Biochemistry, 2000, 39(46): 14082–14086. https://doi.org/10.1021/bi001539c

[35] Miao Y, Feher V A, McCammon J A. Gaussian Accelerated Molecular Dynamics: Unconstrained Enhanced Sampling and Free Energy Calculation. Journal of Chemical Theory and Computation, 2015, 11(8): 3584–3595. https://doi.org/10.1021/acs.jctc.5b00436

[36] Filipovič J, Vávra O, Plhák J, et al. CaverDock: A Novel Method for the Fast Analysis of Ligand Transport. IEEE/ACM Transactions on Computational Biology and Bioinformatics, 2020, 17(5): 1625–1638. https://doi.org/10.1109/TCBB.2019.2907492

[37] Otyepka M, Damborský J. Functionally Relevant Motions of Haloalkane Dehalogenases Occur in the Specificity-Modulating Cap Domains. Protein Science, 2002, 11(5): 1206–1217. https://doi.org/10.1110/ps3830102

[38] Kmunícek J, Hynková K, Jedlicka T, et al. Quantitative Analysis of Substrate Specificity of Haloalkane Dehalogenase LinB from Sphingomonas paucimobilis UT26. Biochemistry, 2005, 44(9): 3390–3401. https://doi.org/10.1021/bi047912o

[39] Kokkonen P, Beier A, Mazurenko S, et al. Substrate Inhibition by the Blockage of Product Release and Its Control by Tunnel Engineering. RSC Chemical Biology, 2021, 2(2): 645–655. https://doi.org/10.1039/D0CB00171F

[40] Kokkonen P, Slanska M, Dockalova V, et al. The Impact of Tunnel Mutations on Enzymatic Catalysis Depends on the Tunnel-Substrate Complementarity and the Rate-Limiting Step. Computational and Structural Biotechnology Journal, 2020, 18: 805–813. https://doi.org/10.1016/j.csbj.2020.03.017

## Others

非常有意思的工作！

祝好~