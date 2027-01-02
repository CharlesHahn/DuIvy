# arXiv | LQ-Molecule：建模全原子生物分子动力学

**题目**：《LQ-Molecule：建模全原子生物分子动力学》（*LQ-Molecule: Modeling all-atom biomolecular dynamics*）
**平台**：arXiv 预印本（arXiv:2612.11317v1 [q-bio.BM]）；未经同行评审，暂无期刊卷期信息
**发表时间**：2026 年 12 月 7 日提交（v1）
**第一作者**：Yi Wang、Xincheng Zeng（原文标注共同第一作者；LingQiong AI Lab, Shanghai Smart Logic Technology, Shanghai, China）
**通讯作者**：Zhixiang Ren（LingQiong AI Lab, Shanghai Smart Logic Technology, Shanghai, China；jason.zhixiang.ren@outlook.com）
**DOI / 编号**：arXiv:2612.11317v1；暂无期刊 DOI 与 PMID

## 摘要

生物分子结构预测的进展改变了结构生物学，但阐明分子识别、构象转变和生物功能背后的有限温度动力学仍是一项核心挑战。作者提出了 LQ-Molecule，一种用于建模蛋白质、非共价蛋白–配体复合物和核酸全原子动力学的非马尔可夫生成模型。受积分消去溶剂自由度所产生的历史依赖性启发，LQ-Molecule 将多尺度记忆机制纳入双轨时空扩散架构。LQ-Molecule 以显式溶剂模拟中的溶质轨迹为训练数据，可从单个结构（无需外部平衡，也无需用户提供多序列比对）或多个时间滞后对应的构象出发，生成时间跨度为数百纳秒的轨迹。

作者报告，在五个匹配基准（共 262 个体系）上，与领先的轨迹模型、采样模型和结构预测模型相比，LQ-Molecule 在构象分布、时间相关性和局部几何方面的总体表现达到当前最先进水平。在涵盖 22 个模型的单 GPU 基准测试中，LQ-Molecule 相对显式溶剂增强采样获得了超过 100 倍的加速。相较于静态结构，生成的系综与实验可观测量更加吻合。除前向模拟外，统一的时间条件化还支持无需集体变量的转变路径生成、稀疏轨迹重建以及无需速度输入的回溯。作者将该模型用于隐蔽口袋、瞬态中间体、结合动力学和突变依赖性功能响应的研究，从而把生物分子动力学与生物功能联系起来。

## 1. 引言

LQ-Molecule 讨论的出发点是生物分子在有限温度下的动力学与其静态结构之间的落差[1]。结构预测已为许多蛋白质提供准确的三维模型[2]，并把共折叠扩展到包含核酸与小分子的复合物[3]。静态结构本身很少说明分子如何在功能状态之间移动：皮秒至纳秒的涨落促进较慢的催化运动，瞬态重排暴露隐蔽口袋或门控配体进入，解离能垒决定药物–靶标停留时间，群体移动传递变构与突变对抑制剂敏感性或酶活性的影响。时间分辨晶体学与冷冻电镜能提供离散快照，却不指定连接它们的路径或历史；生物分子如何在功能状态之间移动、稀疏快照留下的转变路径与前体状态如何确定，构成原文提出的问题[1]。

显式溶剂分子动力学（molecular dynamics, MD）能解析原子级跃迁[1]，飞秒积分步却使长轨迹的计算代价很高；粒子网格 Ewald（particle-mesh Ewald, PME）方法加速静电计算[4]，高斯加速 MD（Gaussian accelerated MD, GaMD）通过平滑能量面增强采样[5]。引导 MD 依赖用户定义的拉动坐标，转变路径采样需要在指定状态间迭代射击搜索[1]。重复结构预测可恢复替代构象，独立生成的结构却不携带经过校准的时间，AlphaFlow、BioEmu、BioEmu2 平衡模式与 OriDynamics 等生成式平衡采样器同样如此[6][7][8][9]。

轨迹模型方面，MDGen 在四肽上展示条件轨迹生成、转变路径与上采样[10]，ConfRover 自回归建模单体蛋白动力学[11]，BioKinema 与 PVB 把轨迹生成扩展到蛋白–配体体系[12][13]，BioEmu2 支持指定时间滞后下的马尔可夫传播[8]；单一全原子模型能否生成数百纳秒前向轨迹、在无预定义集体变量下连接实验端点，并从稀疏坐标历史推断更早的前体状态，仍是开放问题[1]。

消除显式溶剂坐标会把记忆与涨落力引入保留的溶质自由度动力学，Mori–Zwanzig 形式体系描述了这一历史依赖[14][15]。受此启发，作者提出面向蛋白、非共价蛋白–配体复合物与核酸全原子动力学的非马尔可夫时空扩散模型 LQ-Molecule[1]。训练语料组合了 mdCATH[16]、ATLAS[17]、MISATO[18]、DESRES[19] 与 RNADynBench[20]，以及在天穹超级计算机上基于 PDBbind[21] 起始结构生成的 8,796 条私有蛋白–配体轨迹，每个复合物模拟 100–500 ns。模型对每个体系只编码一次化学拓扑，并把多尺度 Prony 记忆[22]与利用力场信息精修局部立体化学的去噪网络耦合；生成可从多滞后构象或单个结构开始，无需用户提供多序列比对（multiple sequence alignment, MSA）或外部 MD 平衡，并可迭代超过 200 ns。冻结骨干上的非因果时间注意力与轻量条件模块统一了前向模拟、端点桥接、稀疏轨迹重建与无速度回溯[1]。

## 2. 结果

### 2.1 统一的非马尔可夫全原子动力学架构

LQ-Molecule 在连续物理时间上生成单体蛋白、非共价蛋白–配体复合物与核酸的全原子轨迹（图 1a）[1]。氨基酸与核苷酸表示为单个 token（词元），在局部坐标系中承载至多 24 个重原子；小分子配体采用每个重原子一个 token，在 $\mathrm{SE}(3)$ 等变（旋转与平移等变）图编码器[23]中保留元素身份、形式电荷、芳香性、立体化学与键级。每个轨迹展开（rollout）窗口由起始锚点与 20 个生成帧组成，帧间隔由用户指定在 80 ps 至 10 ns 之间。带历史启动以起点前 1、2、4、8、16 与 24 个间隔的六个非均匀滞后为条件；冷启动可仅由单个实验结构出发，无需 MSA、结构模板、原子速度或外部 MD 平衡，通过短辅助生成过程或 0.02–0.48 ns 的合成微滞后提供坐标历史，初始有限差分速度为零。沿连续窗口推进参考帧，可支持从皮秒热化到 1 ns 与 10 ns 间隔、覆盖 200–500 ns 的多间隔调度。

双轨训练架构约 568M 参数：166M 的静态编码器对每个体系只计算一次化学拓扑，窗口条件缓存跨去噪步复用几何上下文，使 402M 参数骨干接收前的去噪浮点运算量（FLOPs）减少 4.7 倍；该骨干交错排布 24 个空间块与 8 个时间块，并进行力场引导的局部几何精修（图 1a）[1]。六个先前构象填充以 Mori–Zwanzig 为动机的 Prony 级数记忆，在四个骨干块中读取，覆盖 0.08–240 ns 滞后，并由多时间尺度显式水 MD 语料监督，从 80 ps 的 MISATO 蛋白–配体采样到最长达 500 ns 的自有轨迹。冻结骨干上的非因果时间注意力与轻量条件模块支持无集体变量的端点桥接[24]、50 倍稀疏轨迹重建与无速度条件回溯。

作者报告，在五个匹配测试集共 262 个体系上，LQ-Molecule 按点估计在表 1 的全部十项指标中排名第一（图 1b），并把在构象分布、时间相关性与局部几何上的总体表现称为 state-of-the-art[1]。在另一项单 GPU 基准中，其骨干柔性与 200 ns 显式水 MD 参考的 Pearson 相关系数为 $r = 0.86$（图 1d）。从单个起始结构生成 20 帧，带局部松弛需要 18.9 s，纯神经采样需要 2.6 s（$r = 0.85$）。在从闭合 KRAS G12D 出发的 500 ns rollout 中，Switch-II 口袋由 0 ns 的 339 Å³ 扩张到 473 ns 的 462 Å³，超过 holo（结合配体）晶体参考（PDB 7RPZ）的 385 Å³（图 1c）。

![fig1](figures/fig1.png)

**图 1｜** LQ-Molecule 概览。a，支持的生物分子体系（蛋白、蛋白–配体、核酸）与两种初始化模式（仅由 $x_0$ 的冷启动，或由六个滞后构象 $-24\Delta t$ 至 $-1\Delta t$ 的带历史启动）驱动 21 帧 rollout（$x_0$ 加 20 个未来步 $\tau_1 \ldots \tau_{20}$，$\Delta t = 0.08\text{–}10$ ns，每窗口至多 200 ns，迭代可更长）；双轨训练架构约 568M 参数，包括 166M 静态 Pairformer、每 21 帧窗口计算一次的条件缓存（FLOPs 减少 4.7 倍）、覆盖 0.08–240 ns 的 Prony 记忆 $\mathbf{M}$ 与 402M 的 32 块 4D 骨干；并统一前向模拟（$+t$）、状态桥接与 50 倍稀疏同化（$x_A \leftrightarrow x_B$）以及无需显式原子速度输入的条件回溯（$-t$）。b，五个匹配测试集（262 个体系）的系综保真度：mdCATH（$n = 86$）与 ATLAS（$n = 82$）的跨蛋白 Cα 均方根涨落（RMSF）Spearman $\rho$（↑）；MISATO（$n = 32$）与 PDBbind（$n = 32$）的中位配体重原子 RMWD（根均方 Wasserstein 距离，Å，↓）；RNADynBench 子集（$n = 30$）的 RNA 内 C1′ RMSF MAE（平均绝对误差）与参考主成分（PC）$W_2$（Å，↓）；粗体为各列最优，破折号表示不支持该模态。c，500 ns rollout 捕捉 KRAS G12D Switch-II 口袋开放（0 ns 时关闭态 339 Å³，473 ns 时开放态 462 Å³；超过晶体 holo 参考 PDB 7RPZ 的 385 Å³）。d，单张 NVIDIA GPU 上 22 个模型与显式水 MD 的吞吐–保真度比较（rollout/h，对数轴；LQ-Molecule 1,385/h［2.6 s，$r = 0.85$］，带局部松弛 190/h［18.9 s，$r = 0.86$］；相对 18–100 ns OpenMM GaMD 吞吐高 132–585 倍）

### 2.2 蛋白、复合物与核酸的构象系综、局部几何与时间相关性

LQ-Molecule 在两个单体测试集上恢复了蛋白的相对柔性，集合覆盖 14 种轨迹、系综与结构预测方法（图 2a 与表 1）[1]。按平均 Cα 均方根涨落（root-mean-square fluctuation, RMSF）排序，与参考 MD 的 Spearman $\rho$ 在 86 个 mdCATH 蛋白上为 0.860（BioKinema 为 0.852），在 82 个 ATLAS 蛋白上为 0.838（BioKinema 为 0.811）；与 BioKinema 的差异在 10,000 次配对 bootstrap 下的 95% 区间于两个队列均包含零（−0.048 至 0.066 与 −0.025 至 0.087）。

在全部 262 个体系上，LQ-Molecule 在八个完全覆盖的预测方法中总体局部几何警示率最接近参考 MD（图 2b 与表 2）[1]。其队列平衡警示率为 5.32%（95% bootstrap 置信区间 2.77–8.43%），比参考 MD 的 3.67%（1.35–6.57%）高 1.65 个百分点；仅手性（5.27%）与键角（0.05%）触发警示。RNADynBench 子集中，LQ-Molecule 总体为 15.83%，参考 MD 为 6.71%，其警示全部涉及核糖手性；图 2c 给出匹配位点的个别示例。

在 32 个 MISATO 与 32 个 PDBbind 复合物上，作者将配体分布与结合态占据和 11 种方法进行比较（图 2d,e）[1]。MISATO 上 LQ-Molecule 三项指标误差最低：中位配体根均方 Wasserstein 距离（root-mean-Wasserstein distance, RMWD）2.06 Å、联合 PCA 2-Wasserstein 距离（$W_2$）2.02 Å、平均结合态占据总变差（total variation, TV）0.087（排除 1BKY 后 0.058），优于 BioKinema 的 2.36 Å、2.22 Å 与 0.118。PDBbind 上其 RMWD 为 2.15 Å、联合 PCA $W_2$ 为 2.13 Å（BioEmu2 propagation 为 2.23 与 2.30 Å）、平均占据 TV 为 0.093（BioKinema 为 0.096）。

在 RNADynBench 的 30 个结构化 RNA 上，LQ-Molecule 把 C1′ RMSF 平均绝对误差降至 1.25 Å（BioEmu2 propagation 为 2.97 Å），参考 MD 主成分（principal component, PC）$W_2$ 从 5.09 Å 降至 3.70 Å，并在 28/30 个 RNA 的涨落幅度与 20/30 个 RNA 的集体构象展宽上优于 BioEmu2 propagation（图 2f 与表 1）。

时间动力学方面，作者比较了多滞后均方位移（mean-square displacement, MSD）标度与主成分自相关函数（autocorrelation function, ACF）衰减（图 3a,b 与表 3）[1]。在与 BioEmu2 propagation 共享的 262 个体系上，LQ-Molecule 的汇总平均 MSD 误差更低（0.495 对 35.89），ACF 误差也更低（0.2392 对 0.2519）；在五个队列中的四个队列里，LQ-Molecule 在 MSD 与 ACF 上均排在校准轨迹方法首位（MSD：mdCATH 0.484、ATLAS 0.495、RNADynBench 0.372、MISATO 0.542，PDBbind 0.591，BioEmu2 propagation 为 0.415；ACF 除 ATLAS 外的队列为 0.2358 对 0.2189）。

在 80 ps 的 MISATO 队列上，该间隔低于 BioEmu2 propagation 推荐的 1–1,000 ns 滞后范围，三个离群复合物把其平均 MSD 误差抬到 289，而 LQ-Molecule 的中位 MSD 误差仍更低（0.551 对 0.644）。在轨迹案例研究中，calpain 结构域 VI（1ALW）的整蛋白 Cα MSD 与 ACF 误差较低（0.125 与 0.147），可动 EF5 基序的局部 MSD 误差则较大（0.501）；daunomycin 结合的 LmrR（3F8F）中，参考 MD 与 LQ-Molecule 都捕捉到 45–68 ns 与 215–238 ns 之间的口袋口扩张，中位宽度分别增加 12.8 与 9.7 Å（图 3c,d）。

![fig2](figures/fig2.png)

**图 2｜** 五个测试集上的构象系综。a，86 个 mdCATH 与 82 个 ATLAS 蛋白上预测与 MD 平均 Cα RMSF 的跨蛋白 Spearman 相关。b，带有任一适用局部几何警示的输出百分比；在覆盖全部 262 个体系的八种预测方法中，LQ-Molecule 最接近参考 MD（5.32% 对 3.67%），表 2 给出六类单独警示率。c，每类警示各一个位点，每张卡片依次比较参考 MD、LQ-Molecule 与所示方法，分数为受影响帧数或抽样数占该位点全部输出的比例。d,e，配体 RMWD 与联合 PCA $W_2$ 给出中位数与四分位距；堆叠条给出各占据总变差（TV）区间的复合物比例；三项指标各覆盖数据集内 32 个复合物。f，两张误差图使用相同的 30 个 RNADynBench 体系子集与共同对数刻度，分别给出 C1′ RMSF MAE 与参考 PCA $W_2$ 的均值

![fig3](figures/fig3.png)

**图 3｜** 五个匹配测试集上的运动与相关性。a,b，条形给出五个测试集的汇总均值（每个具备完整多滞后 MSD 误差或前三个参考主成分归一化 ACF 面积误差的体系等权）；MSD 轴为平方根刻度，ACF 轴为线性刻度；表 3 按测试集给出均值；ACF 滞后对校准轨迹按经过时间计，对独立抽样与 ATLAS PVB 按保存输出计；参考 MD 间隔在 MISATO 为 80 ps、其余为 1 ns。c，calpain 结构域 VI（1ALW）的整蛋白 Cα MSD 与平均 PC ACF；下方曲线跟踪 25–499 ns 间 EF5（残基 240–260）与核心（110–225）质心距离，标记给出 70、163 与 266 ns 的配对视图，绿色为 MD，橙色为 LQ-Molecule。d，daunomycin 结合的 LmrR（3F8F）口袋宽度，测量口袋口两个三残基片段的 Cα 质心距离；阴影标出 45–68 与 215–238 ns，其间 MD 与 LQ-Molecule 的中位宽度分别增加 12.8 与 9.7 Å，标签给出 57、169 与 224 ns 快照的宽度

### 2.3 构象采样与实验可观测量

除匹配模拟基准外，作者评估了 LQ-Molecule 探索留出构象盆地的效率，以及生成系综与实验可观测量的符合程度（图 4）[1]。在 16 个复合物上以匹配的平均参考网格覆盖率比较（图 4a），16 个 LQ-Molecule 种子（320 个构象，由已有 MD 历史初始化）在 3.25 min 中位时间内覆盖 60.94% 的留出 MD 网格单元；三次显式水 PME 运行共 70 ns（600 个构象，含体系准备共 144.72 min）覆盖 61.14%，平均覆盖率差为 −0.20 个百分点（95% bootstrap 区间 −11.99 至 +10.50）。配对 PME 与 LQ-Molecule 运行时间比的中位数为 43.47（95% bootstrap 区间 38.50–49.78），作者指出两者的作业硬件与准备范围存在差异。

作者报告，在 15 个留出复合物上的多步口袋尺寸转变测试显示出动力学适用范围限制：只有六个复合物对两种方法都表现出至少五次双向转变，有序 LQ-Molecule 轨迹在闭合误差上未优于分段内 shuffle（3 ns 平均误差 0.347，shuffle 为 0.279，参考 MD 为 0.276）；在 13 个复合物上，口袋涨落剖面与显式水 MD 相关较强（$r = 0.78$，两段参考 MD 之间为 0.83）[1]。在蛋白–配体界面上，生成系综在 23 个复合物的 471 个化学匹配对上改善了端点极性原子对间距（复合物内中位 1-Wasserstein 距离 $W_1$ 变化 −0.080 Å，95% bootstrap 区间 −0.161 至 −0.007；相对 Amber19/TIP4P-Ew 为 +0.014 Å）；种子从 1 增至 8 使 31 个复合物上的联合口袋半径/配体位移 TV 从 0.719 降至 0.656（图 4b,c）。

作者指出，溶质端点距离不能单独证明显式水桥：1IK4 的晶体水 W177 处，显式水 PME 运行几乎没有记录到持续的规范水桥（每 100 个保存帧分别为 1、0、0 帧）[1]。与溶液核磁共振（nuclear magnetic resonance, NMR）测量的比较区分了主链摆动与二面角平均（图 4d）：在 24 个蛋白的 30 份 BioMagResBank（BMRB）列表[25]上，LQ-Molecule 的主链 N–H 序参数（$S^2$）平均绝对误差为 0.125，优于隐式溶剂 OBC2 的 0.146，落后于显式水 PME 的 0.102；在 22 个蛋白的 1,159 个 ${}^{3}J_{\mathrm{HN}\alpha}$ 耦合上，其相对静态结构降低了均方根误差（root-mean-square error, RMSE），中位配对差为 −0.249 Hz（95% bootstrap 区间 −0.421 至 −0.039 Hz），并与 PME 相当（11/22 个蛋白误差更低；中位差 +0.004 Hz）。

从构象 A 初始化到 60 个晶体（689 个位点；图 4e），200 个样本在中位 63.64% 的位点上接近留出构象 B（1 Å 以内）；Start2Fold[26] 的原生强/弱氢交换判别的受试者工作特征曲线下面积（AUROC）与静态结构相当（中位 0.593 对 0.587，PME 为 0.626）。作者认为这些比较标定了生成系综优于静态结构的方面，以及离散水合需要显式溶剂分析的情形。

![fig4](figures/fig4.png)

**图 4｜** 构象采样与实验可观测量的比较。a，16 个复合物上的单 GPU 运行时间与留出覆盖率（LQ-Molecule 1–32 个种子；200 ns 参考覆盖 57.91% 的留出单元，阴影为一个配对标准误）；转变曲线给出六个复合物上两类口袋闭合 $L_1$ 误差的均值与标准误，每复合物与滞后做 512 次分段内 shuffle；矩阵给出 13 个复合物中口袋 RMSF（上三角）与动态互相关矩阵（DCCM，下三角）的 Pearson 相关 $r$，M1、M2 为参考 MD 窗口，A19 为 Amber19/TIP4P-Ew。b，116 个 MISATO 复合物的候选极性原子对距离（阴影窗 3.6–5.5 Å）、23 个复合物 471 个化学匹配对相对 PME 的 $W_1$ 误差（虚线为起始姿态中位数），以及 32 个复合物 1,106 对原子在 4.5 Å 内的接触分数（橙色起始距离 <4.5 Å，灰色 ≥4.5 Å，实线为分箱中位数；GB1 与 GB2 的 OBC 溶质/溶剂介电常数分别为 1/78.5 与 2/80）。c，1IK4 晶体水位点（F:Arg150、水 A:W177 与配体 A:PGH；显式水 PME 三次 100 帧运行的桥计数）、31 个复合物相对参考 MD 的二维口袋–配体占据 TV 距离及 5L8A 与 4DO4 两个示例景观（每体系每条件叠绘 40 个 MD、40 个单种子与 320 个八种子帧；绿星为参考 MD 起始坐标）；右侧三柱统计具有晶体桥几何的水桥复合物（64 个晶体水 $\mathrm{RSCC} \geq 0.8$）、显式水 MD 快照中的桥与快照中选定候选对成桥的复合物数。d，泛素主链 N–H 序参数 $S^2$（BMRB 6470；空心圆为两份沉积列表，脯氨酸与未指认酰胺处留空）、24 个蛋白 30 份列表的主链 $S^2$ 平均绝对误差，以及 22 个蛋白 1,159 个位点的 ${}^{3}J_{\mathrm{HN}\alpha}$ 标量耦合（实线为分箱中位数）。e，689 个位点中距 Alt B 1 Å 以内的交替晶体位置恢复率、60 个晶体的 B 因子 Pearson 相关，以及每个位点到 Alt B 的最近 LQ-Molecule 距离随 A–B 间距的变化。f，六个 BMRB 蛋白的沉积氢交换保护因子 Spearman 相关、泛素原生氢交换保护百分位（空心圆标出 13 个 Start2Fold 强保护酰胺）、七个 Start2Fold 蛋白（八种条件）强/弱保护 AUROC，以及按保护层级统计的平均氢交换百分位（均值 ± 95% 蛋白 bootstrap 区间）

### 2.4 生物分子动力学的跨时间条件推断

通过在冻结骨干上以残差桥接模块同时条件化 rollout 窗口的两个端点，LQ-Molecule 可在不改变前向动力学的情况下生成无集体变量的全原子转变路径[1]。在 10 个两态蛋白（每种方法 $K = 5$ 条路径）与 36 个蛋白–配体桥接案例（$K = 1$）上，LQ-Molecule 达到 97.4% 的无冲突帧，ConfRover-Interp 则存在频繁重原子冲突（图 5a 左）；其平均结合口袋路径误差为 0.95 Å（BioKinema 为 1.10 Å），配体协同运动误差为 1.66 Å（BioKinema 为 1.87 Å，Cα 引导 MD 为 1.90 Å；图 5a 中）。生成的桥接路径恢复了 AdK（PDB 1E4Y，均方根偏差［root-mean-square deviation, RMSD］0.95 Å）与 MBP（PDB 9PGN，1.83 Å）的留出晶体中间体。传统引导 MD 只拉蛋白 Cα 时未引导配体滞后中位为 1.71 Å，联合引导则压制路径异质性；LQ-Molecule 保持协同运动并给出更高的中点多样性（0.91 对 0.50 Å；图 5b 左）。

将端点桥接依次应用于 5–50 倍下采样轨迹，在 50 ns 观测间隔下恢复残基级 RMSF 的 $r = 0.91$，在 36 条留出轨迹上恢复峰值瞬态构象偏移的 $r = 0.89$，并把段间接缝不连续从 3.2 倍降至 1.5 倍（图 5b）[1]。AdK 开放到闭合桥接（4AKE → 1AKE）投影到独立的 OpenMM[27] AMBER14/GBn2 势能面上，沿低能谷行进，冲突率 0.09%（ConfRover-Interp 为 6.0%），解析出 1.6–200 ns 视界内 LID 闭合先于 K57–E170 盐桥形成与 NMP 闭合的异步序列；ABL1 的 DFG 翻转桥接让 Phe382 绕过 Thr315 看门残基壁，避免直接插值的立体冲突并恢复催化盐桥（图 5c）。

把稀疏观测的 LIV 结合蛋白轨迹上采样到 1 ns 分辨率（511 帧），揭示 1,842 ns 处的瞬态异亮氨酸暴露态（溶剂可及表面积 $\mathrm{SASA} = 97.6$ Å²），在匹配全局闭合度下产生至多 2.27 倍的配体 SASA 差异[1]。相互作用分析显示 Ser79、Ala100 与 Thr102 的持续 D2 锚定与打断 Glu226–配体氢键的瞬时 D1 呼吸；从该亚态启动的四次无约束 5 ns 显式水 PME 模拟保留结合配体，并使 Glu226 从 6.36 Å 自发重新闭合到 2.68 Å（图 5d）。

以锚点之后的多滞后坐标为条件，可实现无速度前体回溯（图 5e,f）[1]。单帧在 54 个激活跃迁上给出对称的前向与后向误差（1.80 对 1.79 Å）；六滞后条件化把 200 ns 前体误差降至 1.66 Å，优于平衡先验（1.76 Å）、单步 Markov 模型（1.89 Å）、前向显式溶剂 MD（1.91 Å）与反向 Langevin 积分（3.13 Å），保持 99% 立体化学有效帧，并在 144 个窗口上达到 0.80 的跃迁残基 AUROC。在 24 个蛋白–配体复合物上，LQ-Molecule 在 19 个案例中优于 Markov 与前向基线，把中位配体 RMSD 从 2.64 Å 降至 1.70 Å（口袋中位 0.99 Å），并以 0.87 Å 口袋误差与 0.61 Å 配体误差重建 6PI5 提前 20 ns 的状态（图 5f）。

![fig5](figures/fig5.png)

**图 5｜** 两端点状态桥接、稀疏轨迹同化与条件回溯。a，10 个两态蛋白上七种方法的无冲突帧比例（$K = 5$，左）、36 个复合物桥接案例的口袋与配体路径误差（$K = 1$，中），以及到留出 AdK 1E4Y 与 MBP 9PGN 中间体的 RMSD（$K = 5$，右）。b，受控的 Holo 集体变量（CV）不匹配、5–50 倍稀疏同化，以及留出 MD 内部构象偏移恢复（$n = 36$）。c，独立 289 点 OpenMM 势能面上的 AdK 拉链式闭合（$\tau = 1.6\text{–}200$ ns 转变管不变性）与 ABL1 绕 Thr315 的 DFG 翻转。d，LIV 的 1 ns 上采样，显示 2.27 倍 SASA 差异、8 × 51 接触 kymograph（时空图）与四次独立 5 ns 显式溶剂 PME 模拟。e，无显式原子速度输入、跨 200 ns 的匹配 $K$（$K = 4$）条件回溯，历史依赖方向信息的消融，以及未过滤的 144/144 幅度缩放。f，未过滤的 24/24 Holo 前体恢复、6PI5（−20 ns）叠合与 15 位点门控误差谱；口袋比较把单帧条件化标为 1F，六滞后条件化标为 6L

### 2.5 轨迹生成揭示配体可及的构象

从闭合 apo（无配体）结构出发，在 zero-MSA（省略比对特征）设置下，生成的受体构象在八个复合物中的六个以负 AutoDock Vina[28] 分数容纳了晶体配体姿态，并在五个复合物子集上实现 Top-1 RMSD 为 0.35–1.10 Å 的盲对接（图 6a,b）[1]。耦合的受体–配体入口 rollout 进一步解析 KRAS G12D–MRTX1133、HSP90 与 HIV-1 蛋白酶的联合口袋门控与配体容纳（图 6c,e）：在八个靶点的入口比较中，排名第一的 HSP90 候选配体 RMSD 为 1.37 Å（闭合 apo 对接为 3.93 Å，MD 均值为 6.84 Å），HIV-1 蛋白酶轨迹跟踪了朝向结合参考的瓣门（flap gate）开放（图 6d,e）。

生成的运动还提供了与实验动力学和溶液 NMR 系综一致的读数（图 6f,g）[1]。在 1,380 个候选姿态的存档集中，300 K rollout 与静态置信度共同给出判别读数（AUROC 0.882，界面预测 TM 置信度 ipTM 为 0.776），约 71% 的过度自信诱饵被标记。在 42 个 HSP90 抑制剂的独立表面等离子共振（surface plasmon resonance, SPR）数据集中，轨迹分数与 $\log_{10} k_{\mathrm{off}}$（解离速率常数）相关（平衡解离常数 $K_d$ 调整前 $\rho = 0.445$，调整后 0.380）。在 apo MBP 的溶液 NMR 数据[29][30]中，一个含 198.8 Å³ 空腔的残余偶极耦合（residual dipolar coupling, RDC）可接受中间体，在 84:16 混合协议下把跨域顺磁弛豫增强（paramagnetic relaxation enhancement, PRE）RMSE 相对溶液 NMR 中间体 9PGN[30] 降低 29.2%，并在全部九次延续中重现。

![fig6](figures/fig6.png)

**图 6｜** 口袋可及性、配体进入与实验读数。a，八个复合物上 zero-MSA 生成与结构基线的参考姿态 Vina 分数。b，五个复合物的盲对接 RMSD；绿色阴影标出 <2 Å。c，KRAS G12D–MRTX1133 的 apo、MD 与生成结构。d，八个靶点按 Top-5 最小 RMSD 排序的姿态比较：橙色圆点为 Top-5 最小，绿色菱形为 Top-1，方块为 apo 对接，三角形为 MD 均值 ± 标准差；绿色阴影标出 <2.5 Å，箭头标出超出坐标轴的标准差端点；相邻柱给出平均门控–药物超前/滞后指数。e，HSP90 配体 RMSD 与 HIV-1 蛋白酶门高度，分别以模型重复（每个体系 $n = 12$）与 MD 重复（分别为 $n = 3$ 与 5）的均值 ± 标准差给出。f，1,380 个姿态的姿态判别汇总、3B50 结构示例与 HSP90 SPR 关联：全队列的原始与 $K_d$ 调整相关，以及非 loop 子集的 $K_d$ 调整与组合模型相关；BioEmu2 在全队列与非 loop 队列分别有 41 与 33 个完整案例，LQ-Molecule 与 Boltz-2 分别为 42 与 34 个；姿态图中的虚线边界标出 $\mathrm{ipTM} = 0.8$ 与 $S_{\mathrm{dyn}} = 0.65$。g，MBP 的一个空腔（198.8 Å³）、用共同 84:16 开放/中间体混合与 9PGN 比较的 PRE，以及 RDC 读数；PRE RMSE 降低 29.2%，在来自共同起始历史的九次局部延续的 90 个抽样帧中，有 65 帧检测到匹配空腔，且每次延续至少检测到一次

### 2.6 构象响应连接序列变异与功能

作者进一步检验生成的响应能否区分序列变异的功能后果（图 7）[1]。KRAS H95D 提供了严格比较：同一替换对 adagrasib 的参考耐药性为 150 倍，对 sotorasib 为 1 倍[31]。LQ-Molecule 对这两个组合给出相反的分数偏移（相对对应野生型为 +0.72 与 −0.08），分别置于分类阈值的耐药侧与敏感侧；在全部 16 个 KRAS–药物组合中，轨迹分数变化与 14 个耐药分类一致，并与耐药幅度相关（$\rho = 0.849$；图 7a,c,d）。无需提供初始速度的反向生成用于评分 PDZ3 与 KRAS 中距参考位点超过 8 Å 的远端位点，分别达到 AUROC 0.711 与 0.742（图 7b）。

功能关联还扩展到酶活性与配体亲和力[1]。PETase[32] 中，以负配体 RMSD 度量的底物保留与解聚活性相关（$\rho = 0.524$），纳入对接分数的复合读数给出 $\rho = 0.833$（图 7e,f）。MBP 中，I329Y 与 A96W 具有更高的实测亲和力[33]，其平均配体 RMSD 分别比野生型低 35.5% 与 20.8%，六个变体间的关联为 $\rho = 0.714$（图 7g）。在更广的 43 个复合物集合中，汇总轨迹分数与参考响应的相关为 $\rho = 0.537$，静态 Vina 为 0.297，MD RMSD 读数为 0.340（图 7f）。跨范式审计覆盖 4,535 次运行，量化单窗口位移限制与三区间任务选择，并包含留出跨靶点姿态评分与 MM/GBSA 帧过滤对照，进一步界定这些读数的适用范围[1]。

![fig7](figures/fig7.png)

**图 7｜** 突变响应与功能关联。a，结合 adagrasib 或 sotorasib 的 KRAS 结构；标签给出参考折叠耐药倍数。b，PDZ3 与 KRAS 的远端位点 AUROC（>8 Å），比较无显式原子速度输入的反向推断、前向生成、MD 与静态对照。c，16 个 KRAS–药物组合的实验耐药性、轨迹分数变化与 Boltz-2 亲和力变化；耐药阈值为实验 ≥10 倍与模型 $\Delta S > 0.35$。d，轨迹分数变化与 $\log_{10}$ 折叠耐药倍数的关系。e，PETase 底物保留（−M1 配体 RMSD）与相对野生型的 $\log_{10}$ 活性。f，全部 43 个复合物及各单一体系的 Spearman 相关；橙色柱（response score）使用 d/e 中的 KRAS/PETase 读数，玫红柱（alternative score）使用替代复合分数；两个 KRAS 读数都含初始姿态能量 $E_0$，EGFR 分数含相对野生型的变化 $\Delta E_0$；汇总 43 复合物的分数与 pan-KRAS 分数改用配体 RMSD 与窗口级能量变化，且两个系列取值相同。g，六个变体的 MBP 负配体 RMSD 与 $\log_{10}(K_{d,\mathrm{WT}}/K_{d,\mathrm{variant}})$ 的关系；每个 MBP 重复汇总 200 个未来帧；d、e、g 的点与横向误差棒分别为五次、五次与三次重复的均值 ± 样本标准误（SEM），d 使用重复匹配的野生型分数差；直线为对变体/组合均值的未加权线性拟合，$\rho$ 为 Spearman 相关

## 3. 讨论与作者说明的边界

作者在讨论中总结，静态共折叠模型能以高精度预测单个生物分子结构，而生物调控与药理学在有限温度的构象景观与连续时间上展开；LQ-Molecule 在显式水模拟的溶质轨迹上训练，把静态结构预测、系综采样与原子级 MD 连接在单一框架内（图 1–3；表 1–3）[1]。在 262 个匹配体系上，作者认为它追平或略超过专门面向单体的基线：相对 BioKinema 的单体排名相关增益有限（mdCATH 0.008、ATLAS 0.027，配对 95% 置信区间含零），同时直接扩展到非共价复合物与结构化 RNA，并相对显式溶剂增强采样实现超过 100 倍的加速。

作者把设计概括为在每个体系上摊销一次静态化学图条件化（去噪 FLOPs 减少 4.7 倍），并将非因果时空去噪骨干与连续物理时钟及多尺度 Prony 记忆耦合，使平衡采样、转变路径搜索、轨迹上采样与远端响应定位可以在同一表示下处理；把轻量任务专用条件模块与冻结骨干配对，统一了前向模拟、状态桥接、稀疏轨迹重建与条件回溯，且不改变前向 rollout[1]。

Mori–Zwanzig 形式体系为通过记忆捕捉被积掉的溶剂自由度影响提供了动机[14][15]。作者指出，在化学匹配的极性原子对上，生成系综比固定起始姿态更接近端点间距，说明溶质几何保留了解溶剂的间接特征；解析水占据或水桥寿命则需要显式水坐标。小型留出跃迁测试（$n = 6$ 个复合物）未能把时间顺序与 shuffle 对照区分开（图 4a）。在条件回溯中，单帧给出对称的前向与后向误差（1.80 对 1.79 Å），多滞后坐标差在无显式原子速度时提供了方向信息，使前体估计与远端位点定位成为可能（图 5e,f 与图 7b）[1]。

作者认为生成动力学模型与显式水物理引擎互补：LQ-Molecule 快速探索构象景观、桥接远距离状态并重建稀疏轨迹，显式溶剂 PME MD 与自由能微扰提供下游原子验证与显式水网络热力学[1]。跨范式审计把这种互补关系映射到三个区间：局部门控环与侧链开关（0.5–2.6 Å）上，秒级的 LQ-Molecule rollout 匹配 50 ns 显式水 MD；大幅结构域铰链（>4 Å）上，多窗口 rollout 或两端点桥接克服约 1.44 Å 的单窗口位移上限；TEM-1 β-内酰胺酶等溶剂楔入的隐蔽裂隙在开放需要离散水嵌入时，显式水 MD 仍是首选。

作者列出若干表示与动力学边界（第 4.4 与 4.10 节；补充图 7c,d）[1]。核酸验证目前覆盖 RNADynBench 子集中等大小的结构化 RNA（$n = 30$），带窗口末端几何修正，不含显式二价 Mg²⁺ 离子；兆道尔顿组装体与显式脂双层不在当前训练范围内。小分子按重原子分辨率 token 化，配体内部构象跃迁依赖全原子去噪器，未采用刚体帧更新；连续介质分子力学/广义 Born 表面积（MM/GBSA）后处理需要冲突帧过滤与中位数聚合。在药理学应用中，18 Å 口袋包络内的相遇壳 rollout 捕捉相遇后门控（$k_2$）与同系物系列间的相对解离能垒（$\Delta G^{‡}_{\mathrm{off}}$），不覆盖体相扩散结合（$k_1$）或绝对速率，下游轨迹分数仍随体系而异。LQ-Molecule 在固定共价图上运行，刻画非共价预反应复合物，不描述共价键形成、质子转移或酶催化。

作者在展望中提出，把数百纳秒的全原子探索、路径桥接与条件回溯压缩到单 GPU 的数秒，打开了生成动力学模型与实验生物物理之间闭环主动学习的前景；与高通量 SPR 动力学阵列、自动氢–氘交换质谱、顺磁溶液 NMR 和时间分辨冷冻电镜耦合，可迭代精修稀有中间体与隐蔽变构空腔；用显式共扩散的水与离子 token、脂双层以及反应性机器学习原子间势扩展这一非马尔可夫框架，有望把构象动力学与化学反应性统一起来[1]。

## 4. 方法

### 4.1 显式水轨迹来源与基准划分

动力学训练仅监督于显式水 MD 轨迹的溶质坐标，覆盖单体蛋白、非共价蛋白–配体复合物与结构化 RNA[1]。六个轨迹来源在统一的重原子规范化流程下整理：天穹超级计算机上为 PDBbind 的 8,796 个复合物生成的私有 MD 轨迹（每个 100–500 ns，1.0 ns 帧间隔，累计 2.31 ms；TIP3P 显式水、生理抗衡离子与 AMBER 参数）、MISATO（10 ns 生产、末 8 ns 按 80 ps 保存，14,800 个复合物，0.12 ms）、mdCATH（320–450 K 多温度，每条至多 500 ns，10.8 ms）、ATLAS（300 K、100 ns 单体，0.42 ms）、DESRES 的微秒至毫秒长时标折叠与构象交换轨迹，以及 RNADynBench 的显式水 RNA 轨迹；RNA 训练提取了 1,515 个窗口，覆盖 0.05–0.50 ns、1–5 ns 与 90 ns 平衡间隔。

原始轨迹解开周期性边界、剥离体相水与未结合离子，保留大分子与结合配体重原子，并按 PDB 化学组分字典验证共价键表。匹配蛋白基准采用 Clean-OOD 过滤，要求与动力学训练序列的序列同一性低于 30%；作者说明序列同一性本身不能确定结合口袋或配体骨架未在训练中出现，且静态拓扑骨干的预训练已包含沉积静态结构与比对特征。匹配评估使用 262 个体系的端点特定子集（86 个 mdCATH 蛋白、82 个 ATLAS 蛋白、30 个 RNA、32 个 MISATO 与 32 个 PDBbind 复合物）。

### 4.2 多模态全原子图表示与 SE(3) 等变局部坐标框架

训练使用 MSA 派生特征；推理时的单序列配置只接受化学拓扑与三维重原子坐标，无需用户提供 MSA 或额外结构模板，作者把省略比对特征的推理评估称为 zero-MSA[1]。标准氨基酸残基与核酸核苷酸按每个残基或核苷酸一个 token 表示（每 token 至多 24 个重原子，蛋白锚定 Cα，核酸锚定 C1′/C3′）；小分子配体按每个重原子一个 token 表示，携带原子序数（$Z \in [1, 117]$）、形式电荷、芳香性、四面体立体中心宇称、PDB 化学组分字典（CCD）参考构象坐标与显式键级。

动态三维条件坐标（当前锚点、结构参考构象与至多 6 个历史坐标帧）由基于 TorchMD-ET[23] 的共享权重 $\mathrm{SE}(3)$ 等变向量–标量图 Transformer 编码；动态对表示通过带 $\alpha_z = 0.05$ 的 detached RMS 归一化注入静态对表示。输出端把笛卡尔去噪残差与无奇点的 $\mathrm{SE}(3)$ 局部刚体组和子 token 扭转头结合，在 EDM（Elucidating the Design Space of Diffusion-Based Generative Models）预处理[34]下以 token 质心为支点，经球投影范数钳制与泰勒稳定的 Rodrigues 展开求值，保持共价键长、肽平面性与糖环褶皱。

### 4.3 窗口缓存 4D 去噪骨干、连续物理时间时钟与多尺度 Prony 记忆

完整训练架构约 568M 参数（约 166M 静态轨与约 402M 四维骨干）；用于任务专用条件化的冻结骨干为 566,309,564 参数，独立单序列推理模型保留 558.1M 参数[1]。缓存静态拓扑编码器（151.9M）在 $t = 0$ 计算一次并跨窗口与扩散步缓存，使每个 21 帧窗口的去噪 FLOPs 摊销 4.7 倍；活跃 4D 骨干（406.2M）在 32 个块中交错排布 24 个对偏置时空扩散 Transformer 块、8 个零初始化门控时间块与 16 个动态外和配对更新层，全部 38 个时间注意力层以非因果方式运行。

连续物理时间通过目标视界与参考年龄的对数特征、每 token 的六个本征松弛时间（0.01–600 ns）与拉伸指数，以及每个注意力头的连续时间间隔偏置注入。受 Mori–Zwanzig 启发的记忆机制包含局部坐标运动学历史适配器、六槽快–慢坐标记忆与 Prony 指数松弛偏置：在 $H = 24$、$s = 1$ 时，六槽退化为规范滞后 $[1, 2, 4, 8, 16, 24]\Delta t$，在 $\Delta t \in [0.08, 10]$ ns 上覆盖 0.08–240 ns；四个 MemoryReader 位于块 0、8、16 与 24，块 16 的 4 头 HistoryCrossAttention 使用 8 模态 Prony 指数基（初始时间 0.08–300 ns，有界可学习的对数偏移）。训练从预训练共折叠权重初始化静态拓扑骨干，在多节奏显式水窗口上优化由 EDM 坐标误差、平滑全原子局部距离差检验（LDDT）、键长 Smooth-L1、涨落与速度匹配、物理滞后 ACF 匹配及两步半群一致性损失组成的加权目标。

### 4.4 轨迹初始化、采样与局部立体化学松弛

匹配基准从初始结构 $x_0$ 以固定间隔（MISATO 为 80 ps，其余为 1 ns）生成轨迹，共用同一检查点[1]。基准运行尝试向后 rollout 以初始化坐标历史：通过向后检查时，从 $x_0$ 生成至多 24 个辅助帧（两个窗口分别保留 20 与 4 帧），赋给时间 $-k\Delta t$ 并排除标记为 HELD（占位）的帧；前向从 $x_0$ 重新开始，使用至多六个滞后 1–24 个间隔的可用坐标，只有前向轨迹计入报告时长与分数。若没有有效历史，则以 0.02–0.48 ns 的合成微滞后填充六槽，初始有限差分速度为零。

长时程协议分三阶段改变采样间隔：80 ps 的 S80、1 ns 的 M1（两个 20 步窗口与 $24\Delta t$ 滑动参考）和 10 ns 的 L10（每窗口 200 ns）；每个窗口由 1 个锚点与至多 20 个新帧组成，采用步长缩放的预测–校正 EDM 随机采样器。蛋白与复合物还耦合两阶段局部立体化学松弛：第一阶段在晚期去噪步做可微内部边界引导，第二阶段按键应变、价角、空间下限、Lennard–Jones 排斥、手性与肽平面性等八项力场信息立体化学与 OpenMM[27]（AMBER ff14SB + GAFF2）准则投影并审计，随后补氢与约束最小化；对照消融显示，去掉松弛的纯神经 rollout 在湿实验 NMR $S^2$、极性对端点距离与姿态判别读数上达到相当结果。

### 4.5 状态桥接、稀疏轨迹重建与条件回溯

前向模拟、两端点状态桥接（$x_A \leftrightarrow x_B$）、稀疏轨迹同化与条件回溯（$-t$）通过把任务解耦的专用插件热插拔到 100% SHA-256 冻结的四维骨架（566,309,564 参数）上统一，彼此没有梯度干扰；每个辅助残差投影的最终线性层初始化为零，前向模式下立即短路，保证前向坐标逐位一致（$\max |\Delta x| = 0.0000$ Å）[1]。专用桥接插件 DedicatedBridgePlugin 含 15,769,037 个可训练参数（占冻结骨干的 2.78%），经 Kabsch 叠加固定窗口端点、把 64 个径向基函数距离适配器注入对表示，并在四个 MemoryReader 与 9 个 DiffusionTransformer 块上挂载受布朗桥包络 $4u_f(1 - u_f)$ 调制的零初始化残差门；该形式近似无集体变量的 Doob h-变换[24]，转变管在 $\tau = 1.6\text{–}200$ ns 上保持不变。

条件回溯插件 DedicatedReversePlugin 含 7,757,912 个可训练参数（占冻结骨干的 1.37%），把 $t_0$ 后的坐标快照映射到镜像滞后槽，注入 24 个径向基函数质心距离偏移适配器，并附加 8 头 Prony 交叉注意力；在局部 $\mathrm{SE}(3)$ 不变框架中，有限差分 $\mathbf{v}_{\mathrm{loc},k} \approx -\mathbf{ċ}_{\mathrm{loc}}(t_0)$ 的符号反映推断方向，单帧时置零。两个插件各独立训练 3,000 次单任务更新，训练前后 SHA-256 摘要确认冻结骨干无漂移。

### 4.6 评测指标与实验对照

匹配系综评估（图 2；表 1）在有效预测输出上排除第 0 帧与 HELD 占位帧，并以 10,000 次配对蛋白 bootstrap 估计方法差异的 95% 置信区间[1]。局部几何在全部 262 个体系上检查键长（落在匹配 MD 中位数的 0.8–1.2 倍之外）、价角（偏离中位数超过 0.35 rad）、域内/域间重原子距离（小于 1.0 Å，排除三键以内）、手性反转与肽平面性（$\omega$ 距顺式与反式均超过 45°）；计算总体率时先在各队列内对体系平均，再对合格队列等权平均，排除 Lennard–Jones 排斥。运动与相关性（图 3；表 3）在连续有效段上用多滞后 MSD 的相对均方根误差与前三个主成分的归一化 ACF 面积误差度量；独立抽样按保存输出顺序计滞后，校准轨迹按物理时间计滞后。实验对照包括 BMRB 的溶液 NMR 主链 $S^2$ 与 ${}^{3}J_{\mathrm{HN}\alpha}$ 耦合、60 个晶体的交替位置原子与 B 因子、BMRB 与 Start2Fold 的氢交换保护，以及独立的 OpenMM 势能面与显式水 PME 验证。

## 参考资料

[1] Wang Y, Zeng X, Yuan S, Li S, Zhao T, Han Y, Ren Z. LQ-Molecule: Modeling all-atom biomolecular dynamics. arXiv:2612.11317v1, 2026. https://arxiv.org/abs/2612.11317

[2] Jumper J, Evans R, Pritzel A, Green T, Figurnov M, Ronneberger O, et al. Highly accurate protein structure prediction with AlphaFold. Nature, 2021, 596(7873): 583–589. https://doi.org/10.1038/s41586-021-03819-2

[3] Abramson J, Adler J, Dunger J, Evans R, Green T, Pritzel A, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. Nature, 2024, 630(8016): 493–500. https://doi.org/10.1038/s41586-024-07487-w

[4] Darden T, York D, Pedersen L. Particle mesh Ewald: An N·log(N) method for Ewald sums in large systems. The Journal of Chemical Physics, 1993, 98(12): 10089–10092. https://doi.org/10.1063/1.464397

[5] Miao Y, Feher V A, McCammon J A. Gaussian Accelerated Molecular Dynamics: Unconstrained Enhanced Sampling and Free Energy Calculation. Journal of Chemical Theory and Computation, 2015, 11(8): 3584–3595. https://doi.org/10.1021/acs.jctc.5b00436

[6] Jing B, Berger B, Jaakkola T. AlphaFold Meets Flow Matching for Generating Protein Ensembles. In: Proceedings of the 41st International Conference on Machine Learning (ICML), 2024, PMLR 235: 22277–22303. https://arxiv.org/abs/2402.04845

[7] Lewis S, Hempel T, Jiménez-Luna J, Gastegger M, Xie Y, Foong A Y K, et al. Scalable emulation of protein equilibrium ensembles with generative deep learning. Science, 2025, 389(6761): eadv9817. https://doi.org/10.1126/science.adv9817

[8] Gastegger M, Foster A E, Jiménez-Luna J, et al. BioEmu2: Scalable Emulation of Biomolecular Dynamics. arXiv:2611.27924, 2026. https://arxiv.org/abs/2611.27924

[9] Yang J, Liu D, Li H, et al. OriDynamics: Towards a World Model for Biomolecular Dynamics. arXiv:2611.11958, 2026. https://arxiv.org/abs/2611.11958

[10] Jing B, Stärk H, Jaakkola T, Berger B. Generative Modeling of Molecular Dynamics Trajectories. In: Advances in Neural Information Processing Systems (NeurIPS), 2024, 37: 40534–40564. https://doi.org/10.52202/079017-1282

[11] Shen Y, Wang L, Yuan H, Wang Y, Yang B, Gu Q. Simultaneous Modeling of Protein Conformation and Dynamics via Autoregression. In: Advances in Neural Information Processing Systems (NeurIPS), 2025, 38: 121641–121681. https://doi.org/10.52202/085713-3666

[12] Feng B, Zhang J, Zhang X, He C, Zhang M, Barth P, et al. Physically Grounded Generative Modeling of All-Atom Biomolecular Dynamics. bioRxiv, 2026. https://doi.org/10.64898/2026.02.15.705956

[13] Yu Z, Huang W, Liu Y. Unified Biomolecular Trajectory Generation via Pretrained Variational Bridge. In: International Conference on Learning Representations (ICLR), 2026. https://arxiv.org/abs/2602.07588

[14] Mori H. Transport, Collective Motion, and Brownian Motion. Progress of Theoretical Physics, 1965, 33(3): 423–455. https://doi.org/10.1143/PTP.33.423

[15] Zwanzig R. Nonlinear generalized Langevin equations. Journal of Statistical Physics, 1973, 9(3): 215–220. https://doi.org/10.1007/BF01008729

[16] Mirarchi A, Giorgino T, De Fabritiis G. mdCATH: A Large-Scale MD Dataset for Data-Driven Computational Biophysics. Scientific Data, 2024, 11: 1299. https://doi.org/10.1038/s41597-024-04140-z

[17] Vander Meersche Y, Cretin G, Gheeraert A, Gelly J-C, Galochkina T. ATLAS: protein flexibility description from atomistic molecular dynamics simulations. Nucleic Acids Research, 2024, 52(D1): D384–D392. https://doi.org/10.1093/nar/gkad1084

[18] Siebenmorgen T, Menezes F, Benassou S, Merdivan E, Didi K, Mourão A S D, et al. MISATO: machine learning dataset of protein–ligand complexes for structure-based drug discovery. Nature Computational Science, 2024, 4(5): 367–378. https://doi.org/10.1038/s43588-024-00627-2

[19] Lindorff-Larsen K, Piana S, Dror R O, Shaw D E. How Fast-Folding Proteins Fold. Science, 2011, 334(6055): 517–520. https://doi.org/10.1126/science.1208351

[20] Huang Y, Bastian L, Cao H, Vollmers L, Birdal T. RNADyn: A Benchmark for Generating and Understanding RNA Dynamics. arXiv:2610.03712, 2026. https://arxiv.org/abs/2610.03712

[21] Wang R, Fang X, Lu Y, Wang S. The PDBbind Database: Collection of Binding Affinities for Protein−Ligand Complexes with Known Three-Dimensional Structures. Journal of Medicinal Chemistry, 2004, 47(12): 2977–2980. https://doi.org/10.1021/jm030580l

[22] Baczewski A D, Bond S D. Numerical integration of the extended variable generalized Langevin equation with a positive Prony representable memory kernel. The Journal of Chemical Physics, 2013, 139(4): 044107. https://doi.org/10.1063/1.4815917

[23] Thölke P, De Fabritiis G. TorchMD-NET: Equivariant Transformers for Neural Network based Molecular Potentials. In: International Conference on Learning Representations (ICLR), 2022. https://arxiv.org/abs/2202.02541

[24] Doob J L. Conditional Brownian motion and the boundary limits of harmonic functions. Bulletin de la Société Mathématique de France, 1957, 85: 431–458. https://doi.org/10.24033/bsmf.1494

[25] Ulrich E L, Akutsu H, Doreleijers J F, Harano Y, Ioannidis Y E, Lin J, et al. BioMagResBank. Nucleic Acids Research, 2008, 36(Database issue): D402–D408. https://doi.org/10.1093/nar/gkm957

[26] Pancsa R, Váradi M, Tompa P, Vranken W F. Start2Fold: a database of hydrogen/deuterium exchange data on protein folding and stability. Nucleic Acids Research, 2016, 44(D1): D429–D434. https://doi.org/10.1093/nar/gkv1185

[27] Eastman P, Swails J, Chodera J D, McGibbon R T, Zhao Y, Beauchamp K A, et al. OpenMM 7: Rapid development of high performance algorithms for molecular dynamics. PLoS Computational Biology, 2017, 13(7): e1005659. https://doi.org/10.1371/journal.pcbi.1005659

[28] Trott O, Olson A J. AutoDock Vina: Improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading. Journal of Computational Chemistry, 2010, 31(2): 455–461. https://doi.org/10.1002/jcc.21334

[29] Tang C, Schwieters C D, Clore G M. Open-to-closed transition in apo maltose-binding protein observed by paramagnetic NMR. Nature, 2007, 449(7165): 1078–1082. https://doi.org/10.1038/nature06232

[30] Shen Y, Bax A. Two-conformer equilibrium of maltose-binding protein in the absence of ligand from residual dipolar coupling analysis. Protein Science, 2026, 35(1): e70425. https://doi.org/10.1002/pro.70425

[31] Awad M M, Liu S, Rybkin I I, Arbour K C, Dilly J, Zhu V W, et al. Acquired Resistance to KRAS G12C Inhibition in Cancer. The New England Journal of Medicine, 2021, 384(25): 2382–2393. https://doi.org/10.1056/NEJMoa2105281

[32] Lu H, Diaz D J, Czarnecki N J, Zhu C, Kim W, Shroff R, et al. Machine learning-aided engineering of hydrolases for PET depolymerization. Nature, 2022, 604(7907): 662–667. https://doi.org/10.1038/s41586-022-04599-z

[33] Seo M-H, Park J, Kim E, Hohng S, Kim H-S. Protein conformational dynamics dictate the binding affinity for a ligand. Nature Communications, 2014, 5: 3724. https://doi.org/10.1038/ncomms4724

[34] Karras T, Aittala M, Aila T, Laine S. Elucidating the Design Space of Diffusion-Based Generative Models. In: Advances in Neural Information Processing Systems (NeurIPS), 2022, 35: 26565–26577. https://doi.org/10.52202/068431-1926

## Others

祝好！