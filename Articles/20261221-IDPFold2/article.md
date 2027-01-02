# Nature | IDPFold2：面向多结构域蛋白与复合物的构象系综预测

**题目**：《IDPFold2：面向多结构域蛋白与复合物的构象系综预测》（*Conformational ensemble prediction for multidomain proteins and complexes*）
**期刊**：*Nature*（Open Access；CC BY-NC-ND 4.0），2026 年
**发表时间**：2026 年 12 月 16 日在线发表（在线先发，暂无卷期与文章编号）
**第一作者**：Junjie Zhu（上海交通大学生命科学技术学院、微生物代谢国家重点实验室等）
**通讯作者**：Hai-Feng Chen（上海交通大学生命科学技术学院、微生物代谢国家重点实验室等；haifengchen@sjtu.edu.cn）
**DOI**：10.1038/s41586-026-11440-4
**代码与数据**：训练、推理与评估代码见 https://github.com/Junjie-Zhu/IDPFold2（MIT License）；训练数据、模型检查点、生成系综与主文图生成代码存档于 https://doi.org/10.5281/zenodo.18239595（CC-BY-4.0）

## 摘要

蛋白质通过一个结构连续谱执行细胞功能，该连续谱从稳定折叠结构域延伸到高度动态的内在无序区（IDR）。构象系综是蛋白质在一组特定条件下所呈现的三维结构集合，构成从催化到复杂信号转导网络等关键过程的基础。尽管深度学习已革新结构预测，捕捉折叠区与无序区各异的构象多样性仍是一项根本性挑战，在多结构域蛋白和大型组装体中尤其如此。

作者提出了 IDPFold2，这一生成式框架将混合专家架构整合到流匹配框架中，用于建模蛋白质的构象异质性。IDPFold2 将不同区域的残基路由到专用的专家网络，从而准确预测折叠结构域、内在无序区和多结构域蛋白的构象系综。作者报告，在捕获关键功能态以及拟合局部和全局尺度的实验观测方面，IDPFold2 优于当前最先进的方法。作者还介绍了 IDPFold2 向蛋白质组装体的扩展，并借此解析了大型大分子复合物中 IDR 的复杂结合模式，为探索动态蛋白质组提供了可泛化的工具。

## 1. 研究背景与问题

蛋白质通过从稳定折叠结构域到高度动态的内在无序区（intrinsically disordered region, IDR）的结构连续谱执行细胞功能，其序列多样性与构象柔性支持细胞对内部信号与外部刺激作出快速响应[1]。原文指出，无序残基约占人类蛋白质组的三分之一，对传统的结构—功能范式构成挑战；低能垒与较大的溶剂化面积使 IDR 能够充当调控枢纽，介导长程别构与多价结合，在信号转导中发挥关键作用。因此，解析折叠结构域与 IDR 之间的相互作用，是理解细胞生理与开发复杂靶点疗法的前提[1]。

在实验层面，核磁共振（nuclear magnetic resonance, NMR）、小角 X 射线散射（small-angle X-ray scattering, SAXS）与荧光共振能量转移（fluorescence resonance energy transfer, FRET）提供了重要信息，但分辨率较低或存在系综解卷积问题；冷冻电镜（cryogenic electron microscopy, cryo-EM）带来了结构生物学的变革，但从颗粒图像或密度图解析异质构象仍然困难[1]。分子动力学（molecular dynamics, MD）模拟通过力场迭代更新体系的速度与位置来弥合这一缺口；早期全原子力场主要在折叠蛋白上检验，对 IDR 动态区域重参数化后的力场与实验观测更为吻合[1]。

深度学习提供了另一条途径，能够以低于 MD 的成本生成更高的构象多样性。原文回顾，Distributional Graphormer[2]与 AlphaFlow[3]开创了对折叠结构域运动的建模；BioEmu 可预测折叠蛋白的多种运动与折叠能量，但在全局 IDR 特征上表现不佳[4]；IDPFold[5]、IDPForge[6]与 IDP-o[7]建模 IDR 的构象变化，在系综平均的局部与全局特征上与 MD 一致[1]。

同时处理折叠结构域与 IDR 的构象多样性仍具挑战。原文指出，在多结构域蛋白（multidomain protein, MDP）与组装体中，针对折叠蛋白优化的方法无法采样 IDR 介导的运动，而 IDR 专用方法难以保持天然二级结构[1]。近期策略通过区室化动力学来弥合差距：CALVADOS 3 使用质心表示与弹性网络稳定折叠结构域[8]；AFflecto[9]与 IDPForge[6]通过手动掩码将采样限制在无序区，并把折叠结构域视为刚体；bAIes 在贝叶斯框架中把无规卷曲模型与 AlphaFold2 预测结合[10]。原文指出，这类方法需要先验结构域边界或人为刚性，限制了对结构域运动及耦合折叠—结合事件的建模[1]。在此背景下，作者提出 IDPFold2，一个在统一框架中建模折叠区与无序区构象异质性与动态的生成式深度学习系统[1]。

## 2. IDPFold2 框架概览

IDPFold2 的目标是在单一模型中预测折叠结构域、IDR 与 MDP 的构象系综，并扩展到蛋白组装体[1]。原文概述，模型以复合数据集训练：静态单链结构来自蛋白质数据库（Protein Data Bank, PDB），全原子与粗粒化模拟轨迹覆盖折叠结构域、IDR 与 MDP，包括 mdCATH[11]、IDRome-o（由 IDP-o 片段组装生成[7]）与 AF-CALVADOS[12]；来自 SASBDB 与 BMRB 的独立实验数据仅用于前瞻性评估（图 1b）[1]。作者指出，训练中将静态单链结构重组为多聚体，使模型学习单链系综数据中不存在的链间相互作用与空间位阻约束[1]。

模型采用混合专家（mixture-of-experts, MoE）架构与流匹配（flow matching）生成框架，以处理折叠结构域与 IDR 不同的运动尺度[1]。原文说明，IDPFold2 基于 AlphaFold3 的扩散模块[13]，将标准 transition layers 替换为稀疏 MoE 层，使结构 token 能够根据上下文路由到专用 expert 网络（图 1c）[1]。IDPFold2 在 Cα 轨迹上操作，不直接生成全原子坐标，以降低计算开销并最大化系综多样性；在流匹配框架中，模型以 ESM2-650M[14]序列特征为条件，从高斯分布逐步去噪生成结构[1]。

为说明 MoE 的作用，作者分析了无序肽 Hst5 与人 TRF1 DNA 结合域的 expert 使用情况（图 1d）[1]。两者均表现出非均匀激活，特定 expert 优先被无序或折叠拓扑招募；原文认为，这种差异化激活反映了路由层如何处理不同的结构类别，从而对层级化的蛋白质运动进行专门处理[1]。

![fig1](figures/fig1.png)

**图 1｜** IDPFold2 框架概览。a，蛋白质在从局部残基涨落到大尺度全局重排的宽时间尺度连续谱上表现出显著的结构与时间变化。b，数据整合策略：IDPFold2 以静态结构（PDB）和覆盖折叠结构域、IDR、MDP 与多聚体的模拟轨迹训练；来自 SASBDB 与 BMRB 的独立实验数据仅用于前瞻性评估，图中示意 SAXS 散射强度 $I(q)$ 对散射矢量 $q$ 的曲线与 Cα 二级化学位移。c，IDPFold2 架构示意，突出 token 级结构表示（repr.）与专用路由模块的整合；注意力计算前施加层归一化（LN）。d，依赖拓扑的 expert 使用模式：无序肽 Hst5（左）与人 TRF1 DNA 结合域（右）的激活模式显示，不同结构拓扑会招募不同的 expert

## 3. 数据、模型与训练方法

训练集整合了实验结构与模拟系综。实验部分取自 PDB 中 X 射线衍射或冷冻电镜条目，筛选分辨率 ≤5.0 Å、长度小于 1,000 个残基的单链，并按 40% 序列同一性聚类，得到 644,821 条链、32,642 个非冗余簇[1]。模拟部分包括 mdCATH（5,398 条折叠 CATH 结构域模拟，每个体系 100 个构象，共 539,800 个结构）[1][11]、IDRome-o（22,400 个 IDR 系综，每个体系 50 个构象，共 112 万个结构）[1][7]与 AF-CALVADOS（11,446 个长度小于 1,000 个残基的体系、每个体系 50 个构象，共 572,300 个结构）[1][12]。

四个来源整合后得到 71,885 个簇、约 288 万个结构，训练时从这些簇中随机采样[1]。为捕获链间相互作用，作者以 60% 的概率将 PDB 中同一父条目内的链动态组装为二元多聚体，链对间至少有一个 Cα 距离 ≤10.0 Å 的接触点即选入，以最大化界面多样性并纳入瞬时或低亲和力相互作用；共得到 792,894 个二元多聚体对、559,075 条独特蛋白链[1]。去除与测试序列同一性超过 40% 的序列后，最终训练集包含 280 万条序列、70,558 个簇；测试集包含 1,253 个单体和 174 个多聚体[1]。

生成过程采用流匹配框架，将简单噪声到蛋白结构数据分布的变换建模为时间依赖过程[1]。训练时带噪结构为 $x_t = (1 - t)x_0 + t x_1$（$t \in [0, 1]$），$x_0$ 为真实结构、$x_1$ 为采样自标准高斯分布 $N(0, I)$ 的噪声；网络学习连接两者的向量场 $\mathbf{v}_t^{\theta}(x_t, t)$，推断时通过常微分方程 $\mathrm{d}x_t = \mathbf{v}_t^{\theta}(x_t, t)\mathrm{d}t$ 建模条件概率流[1]。实现中采用离散时间线性插值，相邻时间步间隔 0.005，共 200 个去噪步；坐标输入与网络预测均在纳米尺度处理[1]。

网络以受 AlphaFold3 启发的非等变 Transformer 为骨干，每个模块处理单表示（single representation）、条件表示（condition representation）与配对表示（pair representation）：单表示先经成对偏置注意力，再经前馈网络更新[1]。MoE 模块加入路由器，线性层以单表示为输入输出各 expert 的 softmax 权重；每个 token 选取权重最高的两个路由 expert，并与一个共享 expert 的输出共同更新单表示[1]。实现中使用 1 个共享 expert 与 5 个路由 expert，每个 token 激活 2 个路由 expert；模型总参数为 3.3 亿，每个 token 约激活 9,000 万个参数[1]。初始单表示拼接 ESM2-650M 最后一层嵌入、残基类型、带噪坐标与 chain-break 位置，时间步经正弦—余弦编码构成条件表示[1]。

训练目标由流匹配损失与负载均衡损失组成，负载均衡项权重为 0.1，MoE 层数为 10；时间步 $t$ 从 $p(t) = 0.02U(0, 1) + 0.98B(1.9, 1.0)$ 采样[1]。评估时，生成的 Cα 结构经 cg2all 反向映射为全原子构型[1][15]；对 MD 轨迹，将系综投影到前两个最慢的时间滞后独立成分（time-lagged independent component, TIC）空间，在 100 × 100 网格上计算自由能、自由能差的平均绝对误差（mean absolute error, MAE）与覆盖度，并以 k-means（$k = 3$）识别亚稳态后计算总变差距离（total variation distance, TVD）；实验可观测量按 PeptoneBench 协议计算[1]。

## 4. 有序—无序连续谱上的全局致密化

作者在包含 1,253 个单链蛋白的测试集上评估 IDPFold2，这些蛋白覆盖从球状折叠态到完全伸展无规卷曲的连续谱，参考结构来自 PDB、MD 模拟与 SASBDB、BMRB 实验数据[1]。原文报告，IDPFold2 再现了支配蛋白质尺寸的聚合物标度律，采样系综覆盖了完整的有序—无序连续谱（图 2a）[1]。在 CALVADOS 3 基准的 70 个 IDR 与 7 个 MDP 上[8][16]，预测的系综平均回转半径（radius of gyration, $R_{\mathrm{g}}$）与实验 $R_{\mathrm{g}}$ 强相关，相对误差较低（图 2b；图中 $r^2$ 分别为 0.856 与 0.871）；原文指出，IDPFold2 与 CALVADOS 3 结果相当，并优于其他深度学习方法对 IDR 膨胀与 MDP 结构域姿态的预测（Supplementary Figs. 1 and 2）[1]。

除系综平均性质外，IDPFold2 还捕获了构象系综的分布异质性：复现了 IDR 上较宽的 $R_{\mathrm{g}}$ 分布，并捕获了 MDP 中模拟观察到的 $R_{\mathrm{g}}$ 与端到端距离（end-to-end distance, $R_{\mathrm{e2e}}$）的耦合分布（图 2c,d；Supplementary Fig. 3）[1]。原文据此认为，这不仅说明平均尺寸正确，也说明模型有效采样了多样的结构域排列[1]。

为识别驱动预测误差的序列特征，作者按中位误差把 70 个 IDR 的 $R_{\mathrm{g}}$ 误差分为高低两组，比较两组在残基组成与疏水、电荷图案上的差异[1]。高误差序列的酸性残基较少、芳香族残基较多，同时每个残基净电荷（net charge per residue, NCPR）与序列疏水性装饰（sequence hydropathy decoration, SHD）值升高、带电残基比例（fraction of charged residues, FCR）降低（Extended Data Fig. 1a）[1]。原文认为，这提示模型在电荷驱动的构象景观中表现较好，而在疏水性主导的区域仍存在局限[1]。NARDINI 图案分析进一步支持了这一推测：多数图案与误差仅弱相关，极性残基、甘氨酸以及甘氨酸—疏水残基对的分离是明显例外（Extended Data Fig. 1b,c）[1][17]。作者据此推测，高估的疏水相互作用会把预测系综推向人为致密、类折叠的状态，造成疏水性主导 IDR 的误差[1]。

## 5. 折叠结构域中的构象变化

作者使用 BioEmu 基准[4]评估折叠结构域中精细的亚稳态[1]。对 11 个快速折叠蛋白，原文采用既有工作中总计 8.2 ms 的模拟轨迹作为参考[18]，将系综投影到两个最慢的 TIC 上构建自由能面，并以自由能差的 MAE 与自由能面覆盖度分别量化准确度与多样性[1]。原文报告，IDPFold2 表现出稳健的零样本泛化，覆盖度与 MAE 接近留一交叉验证微调的 BioEmu（图 2e；Supplementary Fig. 4）[1]。

在按每个体系 100 μs 模拟的稳定 CATH 结构域上，IDPFold2 的自由能面覆盖度高于 BioEmu（图 2f）[1]。原文说明，这些参考 MD 模拟比快速折叠蛋白的模拟更短且在 300 K 下运行，去折叠事件很少被采样；IDPFold2 探索了更广的构象空间，包括部分去折叠态（Supplementary Fig. 5），同时以与 BioEmu 相近的 MAE 保持天然盆地[1]。

为评估局部运动，作者以长时间 MD 轨迹为基准，计算快速折叠蛋白与 CATH 结构域的残基均方根涨落（root-mean-squared fluctuation, RMSF），并用 Spearman 秩相关量化残基级柔性的保真度[1]。在快速折叠蛋白上，微调 BioEmu 相对 IDPFold2 呈现边际且不显著的优势（$\rho_{\mathrm{s}} = 0.77$ 对 $\rho_{\mathrm{s}} = 0.72$，$P = 0.16$，双侧配对 t 检验）；在 CATH 结构域上，两种方法表现几乎相同（$\rho_{\mathrm{s}}$ 均为 0.63；$P = 0.97$）[1]。原文指出，这种相当的表现与 TIC 分析投影中观察到的结构重叠高度一致[1]。

作者进一步检查了具有实验解析关键构象的较大体系的局部去折叠，计算天然接触分数，其中 >0.7 表示良好折叠、<0.3 表示局部去折叠（图 2g）[1]。CaM 激酶 ID（UniProt: Q8IU85）中的钙调蛋白结合基序在基态下受邻近调控结构域自抑制；钙调蛋白结合会把调控结构域拉离，使该基序作为环暴露。IDPFold2 采样了该基序从折叠到去折叠的完整范围，以主要基态与相对罕见的去折叠态匹配较高的基态稳定性，未观察到中间亚态[1]。RhoA 的 switch II 区域也观察到类似结果[1]。在 18 个发生局部去折叠的候选蛋白中，IDPFold2 预测出 16 个的天然态，并持续采样从天然到去折叠的宽接触比例范围（Supplementary Fig. 8）[1]。

BioEmu 基准还关注与蛋白功能相关的大尺度结构域运动（图 2h）[1]。L-阿拉伯糖结合蛋白（LAO-binding protein，UniProt: P02911）的两个球状结构域在无配体时被宽裂隙分开、结合配体后闭合[1]。锰依赖的无机焦磷酸酶（PPase，UniProt: P37487）在 holo 态呈闭合构象、apo 态呈开放构象[1]。钙调蛋白（UniProt: P0DP23）在水中主要呈伸展状态，在反胶束中发生压缩[1]。IDPFold2 采样到覆盖两种状态的大范围构象；在全部 16 个案例中，IDPFold2 在 10 个中预测出两个参考状态、5 个中预测出一个（Supplementary Fig. 9）[1]。

为严格评估未见体系，作者以 CASP16 系综靶标构建外部测试集，包含 8 个具有多个参考结构的体系[19]；对每个体系计算生成构象相对所有可用参考结构的均方根偏差（root-mean-squared deviation, RMSD），沿用结构域运动靶标的评估流程[1]。IDPFold2 在 3 个案例中成功采样到与参考构象匹配的结构，而在其余 5 个案例中 BioEmu 与 IDPFold2 均未达到；采样剖面呈现明显的权衡：BioEmu 优先局部准确度，单个结构保真度更高但全局多样性有限，IDPFold2 则覆盖了更宽的构象景观（Supplementary Fig. 10）[1]。

![fig2](figures/fig2.png)

**图 2｜** 跨越有序—无序连续谱的构象系综预测。a，1,253 个测试蛋白的预测系综平均 $R_{\mathrm{g}}$；虚线与实线分别为折叠蛋白与完全无序蛋白的标度律。b，70 个 IDR 体系与 7 个 MDP 体系中预测与实验 $R_{\mathrm{g}}$ 的相关性；灰色阴影区表示相对实验值的固定 $R_{\mathrm{g}}$ 误差小于 10%。c，8 个 IDR 的 $R_{\mathrm{g}}$ 分布，比较 IDPFold2（彩色）与 CALVADOS 3 模拟（黑色）；虚线为相应颜色的系综平均 $R_{\mathrm{g}}$，灰色实线为实验值。d，4 个 MDP 在耦合 $R_{\mathrm{g}}$–$R_{\mathrm{e2e}}$ 空间中的自由能面，模拟分布以白色等高线表示。e，在 DESRES 快速折叠蛋白上于前两个 TIC 空间评估自由能面；左：自由能差 MAE 与总自由能面覆盖度，比较 IDPFold2（蓝色）与微调 BioEmu（灰色），带星号的蛋白展示于右侧；右：投影到前两个 TIC 空间的自由能面，亚稳态由 k-means 聚类识别并按簇大小降序编号。f，在 CATH 结构域上于前两个 TIC 空间评估自由能面（指标同 e）。g，局部去折叠表征：左为预测的天然接触分数，右为采样到的局部折叠/去折叠结构，发生局部转变的区域以橙色标出。h，解析大尺度结构域运动：左为相对参考 PDB 结构的 r.m.s.d.，虚线为 3 Å 阈值（天然态覆盖度定义），右为采样结构捕获开放与关闭态，参考结构为灰色

## 6. 与 SAXS 和 NMR 测量的一致性

长时间 MD 模拟与关键功能态提供了参考，但原文指出，它们可能使评估产生偏差，不能代表生理条件下的完整蛋白动态；SAXS 与 NMR 报告实验导出的系综平均量，长期被视为金标准[1]。作者因此使用 PeptoneBench，该基准基于 439 个具有 SASBDB 来源 SAXS 曲线的蛋白与 659 个具有 BMRB 来源 NMR 化学位移（chemical shift, CS）的蛋白，在数据规模与体系多样性上均有提升[1][7]。使用 4 块华为昇腾 910B 加速卡，作者为每个体系生成 1,000 个构象，耗时约 3.3 min[1]。

原文报告，IDPFold2 在两个基准上均优于当前深度学习方法[1]。PeptoneBench 按平均 $G$ score（0 为完全有序，1 为完全无序）对蛋白分类，$G$ score 由二级化学位移计算，缺失时由 ADOPT2 预测[1]。在 SAXS 基准上，idpGAN 与 IDPFold 偏好内在无序蛋白（intrinsically disordered protein, IDP），AlphaFold2、ESMFold 与 ESMFlow 偏好折叠蛋白，BioEmu 较为均衡，而原文称 IDPFold2 跨越连续谱超过所有模型（图 3a；Supplementary Fig. 11）[1]。

原文还报告，AF-CALVADOS 的 plain 系综精度更高，但重加权后的表现略低于 IDPFold2；AF-CALVADOS 以谐振约束几乎刚性化折叠结构域，因此来自 IDPFold2 的折叠构象在重加权时更有效[1]。PeptoneDB-CS 基准的分析同样显示出较高准确度（图 3b；Supplementary Fig. 12）[1]。

作者还分析了无序靶标（$G\text{ score} > 0.5$，共 59 个体系）的组成与图案，发现所分析的序列特征与 SAXS 误差无显著相关（Extended Data Fig. 1d–f）[1]。

作者重点展示了 SAXS 基准中的三个 MDP：多聚(rC)结合蛋白 2（Q15366）含三个 KH 结构域；RAD23（P54727）含 N 端类泛素结构域与两个货物结合 UBA 结构域；UPAR（Q03405）含三个连续的 UPAR/Ly6 重复，围绕参与 uPA 结合的中央锥形空腔排列[1]。IDPFold2 的系综紧密拟合 SAXS 强度曲线与对距离分布，采样到紧凑与伸展两类构象（图 3c）[1]。对 RAD23，IDPFold2 采样到的极度伸展构象比例偏低并低估了 $R_{\mathrm{g}}$；最大熵重加权纠正了该偏差并进一步降低误差（图 3a）[1]。SAXS 主要反映整体致密化与结构域排列，CS 则主要描述二级结构等局部特征；两个案例的 Cα 二级化学位移估计良好（图 3d）[1]。

尽管重加权显著降低误差，原文指出，它存在使系综对单一可观测量过拟合的风险[1]。作者随后用具有 SAXS、顺磁弛豫增强（paramagnetic relaxation enhancement, PRE）、CS 与残余偶极耦合（residual dipolar coupling, RDC）多源注释的蛋白基准检验这一风险[1]。对 CS 或 SAXS 重加权均保留了独立的 RDC/PRE 准确度（图 3e），且 IDPFold2 比所测试的其他深度学习模型更准确（图 3f；Supplementary Fig. 13）[1]。

作者还评估了模板方法 IDP-o：它由 AlphaFold Database 片段组装全长构象，通过片段比对保持局部连贯与全局柔性，在四个可观测量上优于此前深度学习方法[7][1]。IDP-o 在重加权前后均略优于 IDPFold2，但配对 t 检验显示差异不显著（Supplementary Table 1）；两者都显著超过了更早的深度学习模型[1]。原文总结，IDPFold2 在三个基准上均有所改进，表明其系综平均性质预测准确[1]。

![fig3](figures/fig3.png)

**图 3｜** 利用全局与局部实验数据验证生成系综。a，SAXS 基准（439 个体系）：左为归一化 r.m.s.e. 对基于序列的无序比例（$G$ score），趋势用 LOWESS 回归拟合，曲线下积分面积（AUC）量化整体表现，阴影带为 200 次 bootstrap 重采样估计的 95% 置信区间；右为不同系综大小下的 AUC 与平均 r.m.s.e.，并与 BioEmu 预测比较，每个蛋白体系生成 1,000 个构象。b，CS 基准（659 个蛋白体系；指标、置信区间与系综大小同 a）。c，SAXS 基准中的 MDP 案例：从上到下依次为结构域边界指认、$G$ score、回算与实验 SAXS 曲线（$I(q)$ 对 $q$）、由间接傅里叶变换得到的实空间对距离分布 $P(r)$，以及代表性结构；灰色阴影表示 $G\text{ score} < 0.5$（该区域残基为折叠状态）；a.u. 为任意单位，Ubq-like 为类泛素。d，CS 基准中折叠/无序混合蛋白案例：上为 Cα 二级化学位移，阴影为实验化学位移的不确定度；下为生成结构。e，整合基准：上为 CS 数据 r.m.s.e. 与衡量 RDC 一致性的 $Q$ 因子，给出 plain 与 CS 重加权系综结果；下为 SAXS 与 PRE 数据 r.m.s.e.，给出 plain 与 SAXS 重加权系综结果；每个体系 1,000 个构象。f，在整合基准上与三个生成模型（ESMFlow、idpGAN、BioEmu）及一个模板方法（IDP-o）的性能比较

## 7. MoE 模块的消融研究

为分离 MoE 架构在结构与表示上的贡献，作者开展了对照消融，训练了一个省略 MoE 模块的基线变体（−MoE），其他架构相同，参数量 9,000 万[1]。在 PeptoneBench 上，−MoE 变体表现出系统性退化，均方根误差（root-mean-squared error, r.m.s.e.）持续升高（Extended Data Fig. 2a）[1]。对原始与重加权输出的配对 t 检验显示，在 PeptoneDB-SAXS 上，未重加权的 r.m.s.e. 差异不显著（$P = 0.48$），而完整 MoE 模型在迭代重加权后显著更优（$P < 0.0001$）；在 PeptoneDB-CS 上，MoE 带来了直接增益，完整模型在未重加权输出上显著优于 −MoE（$P = 0.01$），重加权后进一步拉开差距（$P < 0.0001$）[1]。

原文据此认为，−MoE 的骨干在结构上可行，但出现了熵坍缩，生成冗余或受限的状态，无法覆盖更广泛的正确构象系综[1]。为验证多样性降低的假设，作者将快速折叠蛋白与 CATH 结构域的 −MoE 轨迹映射到 TIC 空间：−MoE 变体的自由能 MAE 仅略高且差异不显著（Supplementary Tables 2 and 3），但显著低估了自由能空间覆盖度，证实 MoE 对崎岖自由能面的覆盖不可或缺（Extended Data Fig. 2b,d）[1]。在 TIC 空间中以 k-means 识别前三个亚稳态后，作者用 TVD 衡量预测与参考状态布居的差异：BioEmu 略优于 IDPFold2，−MoE 表现最差，但所有配对 t 检验均不显著[1]。原文指出，这凸显了一个普遍挑战：即使设计良好的架构与全面的数据实现了较宽的自由能覆盖，准确预测自由能分布仍需进一步改进[1]。

## 8. 蛋白复合物的构象

作者通过引入 chain break 与相对位置编码，将 IDPFold2 扩展到多聚体系综（图 4a）；训练中链间界面数据仅来自 PDB[1]。模型在两组测试集上评估泛化能力：一组是来自 SASBDB 的 88 个异源多聚体，代表实验溶液系综；另一组是 PDB 中具有解析静态结构的 86 个含 IDR 复合物，并与训练集去重[1]。在 SAXS 测试集上，作者按 PeptoneDB-SAXS 的方式计算强度曲线的归一化 r.m.s.e.；plain IDPFold2 系综达到静态结构预测的准确度；在将每个靶标的结构数匹配为 100 的条件下，重加权后的 IDPFold2 明显优于 AlphaFold3，作者将其归因于更高的结构多样性（图 4b）[1]。

由于 SAXS 数据几乎不能提供界面正确性的证据，作者分析了两个具有解析结构的案例[1]。SASDTZ8 是蛋白 ADP-核糖水解酶（SpyMacro）与甘氨酸裂解系统 H 样蛋白（SpyGcvH-L）的二元多聚体，相互作用主要发生在 SpyMacro 的锌依赖 macrodomain 与载体之间[1]。IDPFold2 较好地预测了 SAXS 曲线与对距离分布，但天然构象比例很低，与局部去折叠单体的观察相反（图 4c）[1]。SASDUZ6 对应 alarmin 释放抑制剂与 IL-33 的结合：尽管恢复了正确界面，IDPFold2 仍采样到许多部分或完全不同的界面，表明对精确蛋白—蛋白相互作用（protein–protein interaction, PPI）稳定性的估计较差（图 4d）[1]。另外 8 个 SAXS 案例同样偏离天然界面（Supplementary Fig. 14）[1]。

对 PDB 中收集的含结合 IDR 的多聚体结构，作者计算了生成构象中保留的天然链间接触比例（Supplementary Fig. 15）[1]。IDPFold2 在 86 个体系中的 48 个恢复了大部分天然接触，但只有 7 个预测与天然结构匹配、组装体 $\mathrm{RMSD} < 5$ Å[1]。为区分界面误差与单体动态，作者计算了逐链 RMSD：在 48 个体系上得到平均链 $\mathrm{RMSD} < 5$ Å，表明较大的组装体 RMSD 主要反映有偏的界面；对其余 38 个体系，较大的组装体 RMSD 来自较高的单体多样性或预测误差[1]。原文据此指出，IDPFold2 能够采样界面，但动态多聚体数据的稀缺限制了对界面稳定性的准确估计[1]。

作者随后使用既有 IDR 复合物参考基准[20]，将其分为 $R_{\mathrm{g}}$ 过滤（$R_{\mathrm{g}}$-filt）、IDRBind 与 FuzDB（Fuzzy）三个子集，把最大 DockQ 分数[21]与 AlphaFold-Multimer（AF-Multimer）[22]、Protenix v1/v2 及 AlphaFold3[13]比较（图 4e）[1]。$R_{\mathrm{g}}$-filt 主要捕获将折叠与结合耦合为明确构象的 IDR；IDRBind 与 Fuzzy 是不同的 IDR/模糊结合集合，IDRBind 比 Fuzzy 更无序（Supplementary Fig. 16）[1]。在 $R_{\mathrm{g}}$-filt 上，AlphaFold3 与 Protenix 的最大 DockQ 通常高于 IDPFold2；它们在 IDRBind 与 Fuzzy 上的表现相对 $R_{\mathrm{g}}$-filt 有所下降，但在 IDRBind 上仍超过 IDPFold2；只有在 Fuzzy 上，IDPFold2 超过了 Protenix 与 AlphaFold3[1]。

AlphaFold-Multimer 在不同数据集间表现相对一致[1]。原文还指出，Protenix、AlphaFold3 与 IDPFold2 所依赖的生成式框架容易“幻觉”出不存在的蛋白—蛋白相互作用与结构假象，可能需要额外对齐来消除[1]。

## 9. IDR 结合中的构象变化

预测 IDR 复合物的构象系综具有挑战性，因为结合状态下这些区域仍具显著柔性：部分 IDR 在结合时稳定折叠，许多则形成保留残余柔性的模糊复合物[1]。横跨结合后折叠到完全无序相互作用，$R_{\mathrm{g}}$-filt、IDRBind 与 Fuzzy 数据集[20]为评估结合模式提供了基准（Supplementary Fig. 16）[1]。为评估生成构象是否复现天然无序，作者使用 DSSP 为参考结构以及 AlphaFold3 与 IDPFold2 预测的系综计算无序比例[1]。将无序比例 >0.5 的参考靶标定义为无序靶标后，IDPFold2 与 AlphaFold3 在分类上相当，二者的受试者工作特征曲线下面积与精确率—召回率曲线下面积均 >0.9（图 4f）[1]。在各单独数据集上，IDPFold2 持续捕获结合态 IDR 的无序程度，在结合后折叠与模糊复合物两类情形中均表现稳健（图 4g）[1]。

作者进一步评估了 6 个单体状态经 Cα 化学位移确认无序的案例（图 4h）[1]。IDPFold2 准确捕获了无序到有序的转变：对 integrin β1 胞质尾，模型正确预测了结合 talin-2 F3 结构域时形成稳定螺旋；对病毒蛋白 HBZ，模型复现了围绕 KIX 结构域缠绕的长螺旋，并区分了 integrin 的短信号螺旋与 HBZ 的广泛抑制性界面；在模糊复合物中，整体无序性得以保留[1]。对 E3 泛素连接酶 MDM2 与核糖体蛋白 L11 的结合，IDPFold2 维持了无序的 RNA 模拟界面，同时正确形成必需的锌指基序[1]。IDPFold2 还解析了淀粉样 β 肽的背景依赖行为：Aβ42 与治疗肽 D3 结合时形成螺旋，而 Aβ40 在抗体—脂质运载蛋白复合物中保持无序；对十聚体 Aβ40 组装体，模型生成了纤维状结构，表明其可泛化到多种 IDR 结合模式[1]。

![fig4](figures/fig4.png)

**图 4｜** 蛋白组装体的构象系综与无序区的结合模式。a，多聚体建模策略；Cond. 为条件，emb. 为嵌入，idx 为索引，MLP 为多层感知机，PLM 为蛋白质语言模型，pos. 为位置，seq. 为序列，sin. enc. 为正弦编码。b，多聚体 SAXS 数据集筛选（上）与预测和实验 SAXS 曲线的归一化 r.m.s.e.（下）；每个蛋白体系生成 100 个样本；res 为残基，rew. 为 reweighted。c，SASDTZ8：SAXS 曲线与对距离分布（左）；保留的界面接触及参考/预测接触矩阵（中）；预测构象（彩色）叠合到参考结构（灰色；右）；阴影为实验 SAXS 不确定度；天然接触分数面板中的竖线为 $\mathrm{FNC} = 0.7$，是良好预测天然界面的阈值。d，同 c，但为 SASDUZ6。e，在既有研究整理的基准上，与已有多聚体预测方法比较最大 DockQ 分数：$R_{\mathrm{g}}$-filt（67 个复合物）、Fuzzy（39 个）与 IDRBind（63 个）；灰色区域 $\mathrm{DockQ} < 0.23$，表示界面预测不正确。f，三个数据集合并的结合态无序预测精确率—召回率曲线与 ROC 曲线，标注 AUC 值。g，各数据集中预测与参考无序比例的对比。h，从结合后折叠（integrin β1）到模糊相互作用（MDM2）的结合模式：上为单体 Cα 二级化学位移，实验曲线为灰色并标注 r.m.s.e.，integrin β1 无实验化学位移，浅灰阴影 $|\delta\text{Cα}| < 0.5$（视为无序残基），深灰阴影为实验化学位移不确定度；中为单体（黑色）与复合物（彩色）中的螺旋与无规卷曲倾向；下为预测与参考组装体，PDB 3G9W、6DNQ、4XXB 按受体（灰色）对齐，预测与参考 IDR 链分别为蓝色与红色，括号内为预测的天然链间接触分数。b 与 e 的箱体表示第 25–75 百分位数，中线为中位数，须延伸至最小值与最大值，均值与离群点标记省略；$P$ 值由双侧配对 t 检验计算，\*$P < 0.05$、\*\*$P < 0.01$、\*\*\*$P < 0.001$，NS 表示不显著（$P \ge 0.05$）；Holm 校正前后的精确 $P$ 值见 Supplementary Table 4

## 10. 讨论与作者指出的局限

作者总结，IDPFold2 推进了折叠结构域与 IDR 统一建模这一长期问题[1]。通过整合 MoE 架构，模型有效学习了不同结构上下文的热力学特征，从而对 MDP 与组装体进行准确的系综预测；MoE 的贡献得到消融实验及多项既有研究支持，作者因此认为整合 MoE 是一个有价值的设计选择[1]。作者表示，在涵盖静态结构、MD 模拟与系综平均实验可观测量的基准上，IDPFold2 在预测单链蛋白构象系综方面优于现有方法，为探索动态蛋白质组提供了工具[1]。

作者强调的关键设计选择是 Cα 表示，它带来更高的生成构象多样性，并避免了此前工作报告的潜在手性错误[1][23]。原文指出，原子细节虽对功能分析不可或缺，cg2all 的简单几何反向映射即可高保真恢复局部特征，NMR 化学位移的准确预测即为证据（图 3b）[1][15]。作者认为，这种先生成、再反向映射的流程在兼顾采样多样性与计算效率的同时保留局部结构建模能力[1]。

作者指出的第一个局限是生成的构象系综不含动力学路径：与通过能量函数积分得到时间依赖轨迹的 MD 模拟不同，IDPFold2 生成独立的平衡快照，因此缺乏关于转变路径或动力学的时序信息；已有深度学习工作尝试预测时间依赖的蛋白动态，但 MD 数据规模有限且存在不确定性，限制了其应用[1]。作者还指出，模型虽能采样多样构象，但对部分体系仍需最大熵重加权才能在误差范围内匹配实验数据，这表明原始预测分布可能仍有残余偏差；作者因此提出，可用 IDPFold2 高效绘制构象景观并识别亚稳态，再以这些状态启动带偏置的 MD 模拟，以解析转变势垒与动力学[1]。

在蛋白组装体方面，作者指出，将生成建模扩展到组装体既揭示了能力，也暴露了当前局限：模型能够区分结合后折叠与模糊结合的 IDR（图 4f–h），这一区分对信号转导具有关键意义，因为模糊相互作用支持多价结合与亲和力梯度调节[1]。然而，尽管模型捕获了整体组装体形状，IDPFold2 在预测天然链间接触方面仍无法与 AF-Multimer 及其他结构预测方法竞争；稀少的多聚体训练数据限制了稳定界面堆积的学习（图 4b,e）[1]。作者认为可能仍需要大规模多聚体模拟数据来提高界面精度，并指出新提出的多聚体 SAXS 基准有助于评估未来模型[1]。

作者指出，将注意力架构应用于兆道尔顿级组装体受限于二次方计算成本，突破该障碍可能需要线性复杂度架构或状态空间模型；细胞功能很少仅由蛋白质完成，将化学范围扩展到核酸与小分子是捕捉调控与代谢动态的必要步骤，但同样受限于数据集规模与质量[1]。作者还认为，IDR 及其结合剂设计具有潜力，IDPFold2 可用于计算评估与筛选设计的 IDR 体系，或反演生成架构以生成具有可调熵力、特定模糊结合特征的合成 IDR[1]。

作者在结尾总结，IDPFold2 确立了 MoE 框架作为建模结构异质性的通用范式；通过将多种构象异质性机制整合到单一模型中，为未来算法进展提供了基础[1]。

## 参考资料

[1] Zhu J, von Bülow S, Liu H, Lindorff-Larsen K, Chen H-F. Conformational ensemble prediction for multidomain proteins and complexes. Nature, 2026. https://doi.org/10.1038/s41586-026-11440-4

[2] Zheng S, He J, Liu C, et al. Predicting equilibrium distributions for molecular systems with deep learning. Nature Machine Intelligence, 2024, 6(5): 558–567. https://doi.org/10.1038/s42256-024-00837-3

[3] Jing B, Berger B, Jaakkola T S. AlphaFold Meets Flow Matching for Generating Protein Ensembles. In: Proceedings of the 41st International Conference on Machine Learning (ICML), 2024: 22277–22303. https://doi.org/10.48550/arXiv.2402.04845

[4] Lewis S, Hempel T, Jiménez-Luna J, et al. Scalable emulation of protein equilibrium ensembles with generative deep learning. Science, 2025, 389(6761): eadv9817. https://doi.org/10.1126/science.adv9817

[5] Zhu J, Li Z, Zheng Z, et al. Accurate Generation of Conformational Ensembles for Intrinsically Disordered Proteins with IDPFold. Advanced Science, 2025, 12(48): e11636. https://doi.org/10.1002/advs.202511636

[6] De Castro S, Zhang O, Liu Z H, Forman-Kay J D, Head-Gordon T. IDPForge: deep learning of proteins with global and local regions of disorder. Nature Communications, 2026, 17: 12146. https://doi.org/10.1038/s41467-026-79191-4

[7] Invernizzi M, Bottaro S, Streit J O, et al. Advancing Protein Ensemble Predictions Across the Order–Disorder Continuum. bioRxiv, 2025. https://doi.org/10.1101/2025.10.18.680935

[8] Cao F, von Bülow S, Tesei G, Lindorff-Larsen K. A coarse-grained model for disordered and multi-domain proteins. Protein Science, 2024, 33(11): e5172. https://doi.org/10.1002/pro.5172

[9] Pajkos M, Clerc I, Zanon C, Bernadó P, Cortés J. AFflecto: A web server to generate conformational ensembles of flexible proteins from AlphaFold models. Journal of Molecular Biology, 2025, 437(15): 169003. https://doi.org/10.1016/j.jmb.2025.169003

[10] Schnapka V, Morozova T I, Sen S, Bonomi M. Atomic resolution ensembles of intrinsically disordered proteins with Alphafold. Nature Communications, 2026, 17: 2399. https://doi.org/10.1038/s41467-026-69172-y

[11] Mirarchi A, Giorgino T, De Fabritiis G. mdCATH: A Large-Scale MD Dataset for Data-Driven Computational Biophysics. Scientific Data, 2024, 11: 1299. https://doi.org/10.1038/s41597-024-04140-z

[12] von Bülow S, Johansson K E, Lindorff-Larsen K. AF-CALVADOS: AlphaFold-guided simulations of multi-domain proteins at the proteome level. Protein Science, 2026, 35(8): e70694. https://doi.org/10.1002/pro.70694

[13] Abramson J, Adler J, Dunger J, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. Nature, 2024, 630(8016): 493–500. https://doi.org/10.1038/s41586-024-07487-w

[14] Lin Z, Akin H, Rao R, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. Science, 2023, 379(6637): 1123–1130. https://doi.org/10.1126/science.ade2574

[15] Heo L, Feig M. One bead per residue can describe all-atom protein structures. Structure, 2024, 32(1): 97–111.e6. https://doi.org/10.1016/j.str.2023.10.013

[16] Tesei G, Trolle A I, Jonsson N, et al. Conformational ensembles of the human intrinsically disordered proteome. Nature, 2024, 626(8000): 897–904. https://doi.org/10.1038/s41586-023-07004-5

[17] Cohan M C, Shinn M K, Lalmansingh J M, Pappu R V. Uncovering Non-random Binary Patterns Within Sequences of Intrinsically Disordered Proteins. Journal of Molecular Biology, 2022, 434(2): 167373. https://doi.org/10.1016/j.jmb.2021.167373

[18] Lindorff-Larsen K, Piana S, Dror R O, Shaw D E. How fast-folding proteins fold. Science, 2011, 334(6055): 517–520. https://doi.org/10.1126/science.1208351

[19] Dube N, Ramelot T A, Benavides T L, et al. Modeling Alternative Conformational States in CASP16. Proteins, 2026, 94(1): 330–347. https://doi.org/10.1002/prot.70065

[20] Omidi A, Møller M H, Malhis N, Bui J M, Gsponer J. AlphaFold-Multimer accurately captures interactions and dynamics of intrinsically disordered protein regions. Proceedings of the National Academy of Sciences of the United States of America, 2024, 121(44): e2406407121. https://doi.org/10.1073/pnas.2406407121

[21] Basu S, Wallner B. DockQ: A Quality Measure for Protein-Protein Docking Models. PLoS ONE, 2016, 11(8): e0161879. https://doi.org/10.1371/journal.pone.0161879

[22] Evans R, O'Neill M, Pritzel A, et al. Protein complex prediction with AlphaFold-Multimer. bioRxiv, 2021. https://doi.org/10.1101/2021.10.04.463034

[23] Xu S, Feng Q, Qiao L, et al. Benchmarking all-atom biomolecular structure prediction with FoldBench. Nature Communications, 2025, 17: 442. https://doi.org/10.1038/s41467-025-67127-3

## Others

厉害！祝好~