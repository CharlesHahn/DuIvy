# 自回归三维分子生成中的等变性破缺

**题目**：《自回归三维分子生成中的等变性破缺》（*Breaking Equivariance in Autoregressive 3D Molecule Generation*）
**期刊**：*Journal of Chemical Information and Modeling*（JCIM，ACS），2026 年
**发表时间**：2026 年 12 月 10 日在线发表（ahead of print，暂无卷期页码；收稿 2026 年 7 月 15 日，修回 2026 年 11 月 24 日，接收 2026 年 12 月 4 日）
**第一作者**：Natasha Sanjrani（GSK, Department of Cheminformatics；University of Strathclyde, Department of Pure and Applied Chemistry）
**通讯作者**：Natasha Sanjrani（GSK, Department of Cheminformatics；University of Strathclyde, Department of Pure and Applied Chemistry；natasha.sanjrani@strath.ac.uk）、David S. Palmer（University of Strathclyde, Department of Pure and Applied Chemistry；david.palmer@strath.ac.uk）
**DOI**：10.1021/acs.jcim.6c02369　**PMID**：43165245

## 摘要

当前的分子生成器普遍采用等变神经网络，这类网络通过设计引入归纳偏置。研究发现，这类网络的效用取决于所采用的架构；无条件自回归模型会向较低维空间塌缩，这一现象取决于所用输入向量的秩，正如不变量理论基本定理所述。作者对 Pocket2Mol、PocketFlow 和张量场网络进行采样，以实际示例说明这一现象。这些发现影响药物发现早期采用的分子生成器类型，也凸显了所用训练方案的重要性。作者建议实践者考虑在三维分子生成中使用等变架构的影响，并探索通过设计保证等变性的其他表示方式或架构，或通过添加噪声破坏对称性。

## 1. 引言

对化学空间（chemical space）的探索以寻找优良候选药物，是药物发现中的一个基础研究领域；原文引言指出，化学空间中潜在分子的数量据称可能超过宇宙中的原子数[1][2][3]。从头设计（de novo design）策略从起始原子或片段出发，借助组合方法或深度学习生成器构建分子[1][4]，在命中化合物识别（hit identification）等药物发现早期阶段具有重要意义，因为此时作用机制与构效关系仍在探索，需要化学上多样的思路[1][5]。随着深度学习在药物发现中的应用，研究者最初探索二维简化分子线性输入规范（Simplified Molecular Input Line Entry System, SMILES）与基于图的生成器，随后引入三维（three-dimensional, 3D）信息以直接优化量子力学性质[1]。近年来，领域转向以蛋白质为条件的分子生成器，希望直接在蛋白质活性位点内优化候选分子的三维结构；自回归（autoregressive）与一次性（one-shot）生成方法均有探索，并普遍采用等变（equivariant）神经网络架构[1]。

等变网络把对称性直接写入网络架构，以确保任何预测都遵从定义化学结构的几何规律，无需依赖将输入分子以不同旋转呈现等昂贵的数据增强策略。通过约束可学习的函数空间，等变架构能够在降低模型容量的同时改善泛化与数据效率[1]。论文给出的直观解释是，生成模型应当对分子坐标的全局平移与旋转具有等变性：例如，下一个预测的原子位置应当在与当前子图相同的坐标系中作相应的平移或旋转[1]。平移通常通过把坐标中心化到原点并预测相对距离来处理。理想情况下，网络不应具有反射等变性，因为光学异构体属于不同的化学实体；但现有数据集中光学异构体数量较少，这一点常被忽略。不变性（invariance）则指无论对输入特征施加何种旋转，预测结果都保持不变。对称群（symmetry group）用于定义导致等变性的操作集合，分子生成中等变架构常用的群包括 $\mathrm{E}(3)$（三维欧氏群）、$\mathrm{SE}(3)$（特殊欧氏群）与 $\mathrm{SO}(3)$（特殊正交群），如图 1 所示[1]。

![fig1](figures/fig1.png)

**图 1｜** 在所示三维坐标系中，以四面体分子为例展示 $\mathrm{E}(3)$、$\mathrm{SE}(3)$ 与 $\mathrm{SO}(3)$ 对称群；对原始分子（a）分别施加置换（b）、平移（c）、反射（d）与旋转（e）操作，各操作对应相应的对称群

论文还回顾了相关的等变架构。具有旋转不变性的 SchNet 最初用于能量与力预测，后来被纳入 G-SchNet 以生成三维结构[1][6][7]。张量场网络（Tensor Field Network, TFN）通过缩放球谐函数上的 Clebsch–Gordan 张量积保证旋转等变性；E(n) 等变图神经网络（E(n) Equivariant Graph Neural Network, EGNN）则通过在图中定义特定的消息传递（message passing）更新来实现等变性[1][8][9]。TFN 借助张量积能够产生高阶几何特征，但计算代价可能较高。上述研究主要关注自回归生成，变分自编码器（variational autoencoder, VAE）与扩散模型（diffusion model）则被用于一次性生成[1][10]。当前向三维蛋白条件生成的转变，同样依托这些架构来保证等变性[1]。

多项基准测试与评估显示，即使采用等变网络，生成化学上有效的分子仍然困难[1]。作者在先前的一项基准研究中观察到，从头深度学习方法倾向于生成键长、键角和扭转角异常的三维分子，而传统组合方法在这些方面表现较好；深度学习生成器则在重现决定药效的关键活性位点相互作用方面具有优势[1][11]。原文认为，改进上述问题可能为探索化学空间、寻找新候选药物提供新的技术手段。此前的模型采用条件化或配体预训练与微调策略来缓解构象问题[1]；然而，在这项工作中，作者报告，无条件的（unconditioned，指不使用蛋白口袋上下文）自回归等变生成器在设计上无法从有限数量的原子或平面子图出发生成分子，并且即使在蛋白质口袋上微调之后，等变网络仍倾向于生成比非等变对应物更简单的几何结构[1]。他们同时指出，这类网络的效用取决于所采用的架构（the utility of these networks depends on the architecture employed），并强调所用训练方案的重要性；作者认为，这一发现对于需要决定未来三维分子生成器训练架构的实践者具有重要参考意义[1]。

## 2. 方法

### 2.1 数据集

方法部分使用与 PocketFlow 研究相同的经过滤的类药 ZINC3D 数据集进行预训练[1]。该数据集包含 800 万个化合物，分子量在 300 至 600 之间，类药性定量估计（quantitative estimate of drug-likeness, QED）高于 0.6，最小环集合（smallest set of smallest rings, SSSR）的数量少于 6，且不含 8 元或更大的环[1]。用于在蛋白质上微调的数据集是 PocketFlow 与 Pocket2Mol 研究所用的 CrossDocked2020 蛋白—配体结构数据集[1]。

### 2.2 训练与推理

作者选取基于向量神经元（vector neuron）架构的两种自回归三维蛋白条件分子生成器，即 $\mathrm{E}(3)$ 等变的 Pocket2Mol 与 $\mathrm{SE}(3)$ 等变的 PocketFlow，并加入一个张量场网络[1][8]。训练时，Pocket2Mol 的编码器网络接收蛋白质与配体原子作为输入，形式为 k 近邻（k-nearest neighbor, kNN）图，再送入后续网络生成新的配体原子位置、类型与化学键[1][12]。为将其转化为仅配体生成器，作者不使用蛋白质原子作为分子上下文，并从编码器中移除蛋白质特征，仅依赖当前配体环境，做法与 PocketFlow 的方案一致；PocketFlow 则采用其预训练模型定义[1][13]。作者还使用 e3nn 库构建 TFN，以评估无条件（unconditioned）的等变生成[1][8][14]。原文指出，以有限上下文（最少 1 个起始原子）训练在自回归三维分子生成器中很常见[1][12][13]。预训练与微调的损失曲线见补充材料图 S1–S4，损失均趋于平稳；训练损失较高是因为向原子坐标添加了少量噪声，验证时不添加则损失较小[1]。

推理时，作者对每个预训练模型采样 10,000 个分子，起始上下文分别为 1 个原子（单个碳原子）、2 个原子（乙基）、3 个原子（丙基）和 4 个原子（异丙基），并生成至总共 5 个原子[1]。为评估以平面与非平面片段作为起始点的影响，作者使用平面芳香环苯、呋喃、咪唑、噻吩，以及非平面环环己烷、四氢呋喃（tetrahydrofuran, THF）、吡咯烷与四氢噻吩（tetrahydrothiophene, THT）作为起始点[1]。对于微调后的 Pocket2Mol 与 PocketFlow 网络，作者使用原始研究确定的 10 个测试集蛋白对生成进行条件化，在无起始点的条件下生成 10,000 个化合物，这与原始模型的研究情形一致[1][12][13]。所有生成原子的平面性、键长与键角使用 NumPy 标准库计算，分子复杂度则用 RDKit 中实现的归一化空间分数（normalized spacial score, nSPS）衡量[1][15]。

## 3. 结果

### 3.1 修正等变性

作者在配体预训练中观察到等变性方面的问题。为评估预训练是否改善三维配体构象，他们从 1 个初始原子开始采样分子，结果出现键长为 0 Å 的维度塌缩（dimensional collapse），随后逐步增加上下文原子数才生成三维配体；使用 e3nn 构建的 TFN 示例网络也呈现相同限制[1][8][14]。原文指出，生成式神经网络学习概率分布，原子、键与位置的采样在设计上具有随机性，但导致几何塌缩的环节是等变约束网络对位置向量的自回归采样。以 Pocket2Mol 的位置预测器为例，它同时预测均值与方差，二者都是同一网络与上下文原子输出的等变向量；按后文讨论的命题 4，这些向量受限于输入位置向量的秩（rank），预测因而落在塌缩的子空间内[1]。原文同时说明，原子坐标以原点为中心，并预测相对距离，以保证平移不变性。

原文指出，输入向量特征（例如笛卡尔坐标）对训练中施加的矩阵变换很敏感，等变网络的设计目标是让输入所经历的变换在输出中得到匹配[1]。Pocket2Mol 与 PocketFlow 使用向量神经元以保证等变性，但其线性层含有偏置项（bias term），交互块中还应用了层归一化（LayerNorm），这些都会破坏等变性；作者以命题 1 至 3 加以说明[1]。命题 1 指出，对于 Pocket2Mol 与 PocketFlow 向量神经元线性层中的向量特征（例如笛卡尔坐标），旋转矩阵 $\mathbf{R}$ 与权重矩阵 $\mathbf{W}$ 可交换[1]。命题 2 指出，向网络中加入向量偏置 $\mathbf{b}$ 会破坏等变性：证明将网络定义为 $f(\mathbf{X}) = \mathbf{W}\mathbf{X} + \mathbf{b}$，先旋转再通过网络得到 $\mathbf{R}(f(\mathbf{X})) = \mathbf{R}(\mathbf{W}\mathbf{X}) + \mathbf{R}\mathbf{b}$，而先通过网络再旋转得到 $f(\mathbf{R}(\mathbf{X})) = \mathbf{W}(\mathbf{R}\mathbf{X}) + \mathbf{b} = \mathbf{R}(\mathbf{W}\mathbf{X}) + \mathbf{b}$，其中用到 $\mathbf{R}$ 与 $\mathbf{W}$ 可交换；由于 $\mathbf{R}\mathbf{b} \neq \mathbf{b}$，两种顺序的结果不相等[1]。

在层归一化方面，原文说明每个数据样本在隐藏层中使用 LayerNorm 对输入特征做归一化，以避免梯度消失或爆炸；命题 3 指出，LayerNorm 依赖输入特征跨维度的均值与标准差，对三维坐标特征会破坏等变性。证明比较了归一化后再旋转与旋转后再归一化两种顺序，指出二者一般并不相等[1]。在从 PocketFlow 与 Pocket2Mol 网络中移除偏置项、层归一化以及蛋白质特征之后，作者将网络在 ZINC3D 上预训练，并在 CrossDocked2020 的蛋白质上微调[1]。经过这样修正的网络即原文所称的修正等变（corrected equivariant）网络。

### 3.2 采样分子评估：预训练分析

作者对修正后的等变网络 Pocket2Mol、PocketFlow 与 TFN 各采样 10,000 个分子，起始上下文从 1 到 4 个原子（位于原点的单个碳原子、乙基、丙基与异丙基），并要求网络最多生成至总共 5 个原子[1]。等变网络与各自非等变对应物所生成分子的键长、键角分布以及平面化合物比例，分别见图 2 与补充材料图 S5。对等变网络而言，从 1 个上下文原子出发会得到 0 Å 的键长，原子直接生成在彼此上方；从 2 个上下文原子出发缓解了键长约束，但生成键角为 180° 的共线分子；从 3 个上下文原子出发有所改善，但仍生成平面分子；从 4 个上下文原子出发则得到非平面分子[1]。原文指出，生成化合物原子位置所定义的张成空间（span）取决于输入位置向量的秩；在对 Pocket2Mol 与 PocketFlow 的非等变变体采样时，没有观察到这一效应[1]。

![fig2](figures/fig2.png)

**图 2｜** （a）修正后的等变网络 PocketFlow、Pocket2Mol 与 e3nn 张量场网络采样得到的键长（上）与键角（下）分布；（b）平面（1.0）与非平面（<1.0）化合物的比例，颜色表示采样所用的起始上下文原子数

为进一步说明秩的问题是否会影响基于片段的三维生成器，作者考察了从平面与非平面片段出发的生成；平面性的定义仅基于生成的原子[1]。图 3 显示，等变网络从平面片段出发时只生成平面分子，非等变网络则没有表现出这一现象[1]。

![fig3](figures/fig3.png)

**图 3｜** 预训练的 PocketFlow（上）与 Pocket2Mol（下）模型从特定片段出发生成平面化合物的比例；THF 为四氢呋喃，THT 为四氢噻吩；等变网络以蓝色表示，非等变网络以橙色表示

### 3.3 采样分子评估：微调分析

作者使用 CrossDocked2020 的 10 个测试集蛋白，对等变与非等变的 PocketFlow 和 Pocket2Mol 网络均以蛋白质上下文进行采样。采样以从头方式进行，不使用任何起始配体上下文原子，这是条件化网络预期被使用的方式[1][12][13]。图 4 显示，生成平面化合物的比例不受网络在预训练阶段是否等变的影响；作者解释，这是因为蛋白质上下文提供了秩高于 3 的坐标，从而打破了此前在仅配体预训练网络中观察到的塌缩（命题 4）[1]。

![fig4](figures/fig4.png)

**图 4｜** 微调后的 PocketFlow 与 Pocket2Mol 模型生成平面化合物的比例；等变网络以蓝色表示，非等变网络以橙色表示

为进一步了解这可能对下游从头生成化合物产生的影响，作者计算了 PocketFlow 生成分子中原子的平均杂化（hybridization）状态。补充材料图 S6 显示，等变网络对 sp³ 杂化原子的生成不足，非等变网络对 sp 杂化原子的生成不足[1]。更高的杂化状态意味着更复杂的几何结构，因此作者对 CrossDocked2020 微调数据集、等变 PocketFlow 与非等变 PocketFlow 网络计算了 RDKit 中实现的 nSPS[1][15]。

图 5 显示，与 CrossDocked2020 和由非等变网络采样的化合物相比，等变网络倾向于更低的 nSPS 分数；等变分布到 CrossDocked2020 数据集的 Wasserstein 距离为 5.36，非等变分布的 Wasserstein 距离较小，为 3.09[1]。作者认为，这些结果进一步表明，使用等变架构可能对生成分子的几何与复杂度产生下游影响。原文同时提醒，这些发现虽然提示生成能力会因等变性而受到影响，但所研究的网络最初是以等变性为前提发表的，将它们与该研究中的修正等变对应物比较，可能并不适合用来评估三维蛋白条件分子等变与非等变生成的差异[1]。

![fig5](figures/fig5.png)

**图 5｜** CrossDocked2020 数据集、等变 PocketFlow 与非等变 PocketFlow 采样化合物的 nSPS 分数概率密度分布（蓝：CrossDocked2020；绿：等变 PocketFlow；红：非等变 PocketFlow）

## 4. 讨论

### 4.1 命题 4：输入秩与生成空间

讨论部分指出，命题 4 描述了下一个原子的输出向量（即坐标）如何依赖输入上下文原子的线性组合，其中每个上下文原子乘以一个标量权重。若从 2 个上下文原子出发，成键向量的秩为 1，由于单个向量无法通过线性组合产生秩 2，接下来生成的原子被限制在一维；若从 3 个上下文原子（自原点出发的 2 个向量）出发，最大秩为 2，张成空间为二维平面；若从 4 个上下文原子出发，最大秩为 3，张成空间为三维，从而生成三维化合物[1]。图 6 进一步展示了这一点。

![fig6](figures/fig6.png)

**图 6｜** 秩为 0 至 3 的示例输入上下文原子、其对应的张成空间，以及可在该张成空间内预测的下一个原子示例

命题 4 的表述为：至少需要 4 个原子且秩为 3，才能定义开始生成三维分子的输入空间[1]。其证明依据等变向量神经元线性层中权重矩阵与输入坐标可交换。设生成从 $i$ 个上下文原子开始，网络有 $o$ 个隐藏单元，记原子坐标矩阵为 $\mathbf{V}$（$3 \times i$），权重矩阵为 $\mathbf{W}$（$o \times i$），则单次前向传播给出 $\mathbf{V}' = \mathbf{V}\mathbf{W}^{\mathrm{T}}$；展开乘积后，每个输出坐标都是输入坐标的标量权重线性组合[1]。因此输出位置落在输入向量张成的空间内。原文进一步指出，当上下文原子有限或分子为平面时，位置的输出张量积成为输入向量—标量操作的线性组合，这些发现由不变量理论基本定理（Fundamental Theorem of Invariant Theory）具体界定[1][16]。

### 4.2 张量场网络与不变量理论

原文把同一论证推广到 TFN。TFN 的输入与输出由角动量 $l$ 与宇称 $p$ 定义，二者是旋转对称群的不可约表示（irreducible representation）；例如原子类型属于 0e（$l = 0$ 且偶宇称），因为它们是标量，在反演下不变；三维坐标或方向属于 1o（$l = 1$ 且奇宇称），因为它们是向量，在反演下变号[1]。层 $k+1$ 中节点 $i$ 从邻域 $j$ 接收的更新，由径向函数 $R(r_{ij})$ 乘以隐藏节点表示与球谐函数（spherical harmonics）之间的 Clebsch–Gordan 张量积并求和得到；其中 $\mathbf{u}$ 与 $\mathbf{v}$ 分别是当前边嵌入与球谐函数，权重由针对 $\mathrm{SO}(3)$ 群推导的 Clebsch–Gordan 系数给出，球谐函数用于嵌入邻居间方向的角向分量[1][8]。

当 $l_1 = l_2 = 1$（即向量）时，张量积可以产生与原始输入向量垂直的叉积项，该叉积项可能成为新的第三维。按 e3nn 库的定义，提取输出位置需要 1o 类型；而叉积项由于奇宇称相乘得到偶宇称，只产生 1e 类型（$l = 1$ 且偶宇称）。要把它转为 1o，需要第三方向（1o）或手性（0o，$l = 0$ 且奇宇称）等信息，这在从 1 个或 2 个原子出发、从 3 个原子（2 个方向）出发或从平面分子（如苯这类子图）出发时无法提供[1][14]。原文以向量 $\mathbf{v}$ 与 $\mathbf{u}$ 为例说明：它们的叉积 $\mathbf{w} = \mathbf{u} \times \mathbf{v}$ 垂直于 $\mathbf{v}$ 与 $\mathbf{u}$，属于 1e；为了恢复 1o，将 $\mathbf{w}$ 与 1o 向量 $\mathbf{v}$ 相乘，由向量三重积得到 $\mathbf{o} = \mathbf{v} \times (\mathbf{u} \times \mathbf{v}) = \mathbf{u}(\mathbf{v} \cdot \mathbf{v}) - \mathbf{v}(\mathbf{v} \cdot \mathbf{u})$，结果落在 $\mathbf{v}$ 与 $\mathbf{u}$ 所定义的张成空间内，受输入向量的秩限制[1]。

### 4.3 预训练的含义、相关研究与建议

作者据此指出，尽管预训练有用，但对从头无条件生成使用等变网络进行预训练，会受到所提供输入上下文原子秩的限制，可能不是缓解当前生成器构象与结构有效性问题的最佳方法[1]。他们观察到，预训练网络在从少量原子与平面片段出发时存在秩限制；然而，这些预训练方案对微调模型的影响仍需进一步评估才能下结论[1]。作者解释，这主要是因为所研究的网络几乎是完全等变的，LayerNorm 与偏置项在该研究实施修正之前破坏了这种等变性，因此该研究中的比较实际上是完全等变网络与接近等变（nearly equivariant）网络之间的比较[1]。至于这是否影响基于结构设计的下游指标，例如对接分数（docking score）与构象有效性（pose validity），作者指出需要使用定制构建的网络进一步研究，这超出该研究的范围[1]。

原文还讨论了选择等变网络这一问题：理解其影响仍是一个活跃的研究方向，现有实证研究尚无定论[1][17]。AlphaFold3 的作者为了简化架构选择不使用等变网络，但结果是模型并不总能正确保持手性（chirality）[1][18]。已有工作构建了一个非等变分子构象生成器，并显示其对旋转变换敏感、性能随之下降；但若增加同一网络的容量，性能可以恢复[1][19]，这与 Qualcomm AI Research 的发现相似[1][20]。作者认为，等变性、模型容量与数据集规模在三维基于结构分子生成中的相互作用仍需进一步研究[1]。

基于上述发现，作者建议预训练至少使用 4 个原子或秩至少为 3 的输入向量，同时考虑所研究问题是否真的需要完全等变性；如果选择等变网络，建议与对应的非等变网络进行系统比较。原文提到，TFN 论文在掩码原子预测任务中说明了使用足够数量起始原子的重要性：随着训练时输入上下文原子数增加，网络的准确率也随之提高[1][8]。

## 5. 结论

作者在结论中总结，一些等变自回归三维分子生成器在实践中并不真正等变；他们通过实际例子与数学证明表明，在自回归模型采样下，从少于 4 个原子或输入秩小于 3 出发进行从头分子生成，对等变神经网络架构而言是不可能的[1]。基于输入向量秩的输出分子张成空间限制，使得早期生长在没有额外约束（例如更高秩的蛋白质或片段，或通过加噪破坏对称性）时无法实现。通过在蛋白质口袋上约束生成，作者显示生成分子的几何与复杂度会因是否施加等变性而存在差异[1]。

作者认为，如果生成方法不必是自回归的，就应探索一次性方法，尽管这些方法也有其自身的局限[1][10]。扩散模型最初从各向同性噪声分布中为所有原子同时采样位置，若采样 4 个或更多原子，几乎必然产生秩 3，从而在等变网络开始对位置去噪之前绕过了命题 4 中的秩限制。扩散模型从学习到的分布采样，确定性映射因而发生变化，以确保分布对旋转不变；用于采样噪声的各向同性分布在旋转 $\mathbf{R}$ 下不变，等变神经网络函数在每一步扩散中保持这种不变性，进一步的证明见 Hoogeboom 等人的工作[1][10]。原文同时说明，这并不意味着扩散模型不会遇到几何塌缩，只是相关评估超出这篇聚焦自回归生成的研究范围。

如果改用自回归网络，对称性可以通过三种方式处理：从等变的位置分布中采样以破坏对称性[1][21]；探索能提高秩的条件，例如引入非平面片段或蛋白质上下文；以及通过研究体系自身的局部或全局规范化（canonicalization）来强制对称性[1][17]。作者给出了一种局部规范化的具体流程，即构造 Z 矩阵（Z-matrix）：在每个生成步骤，把将接受下一个键的原子置于原点，将第一个键与 $z$ 轴对齐，并约束前两个键位于 $yz$ 平面内。这样每一步都固定了一致的参考坐标系，模型在规范坐标系中学习与预测，从而得到一种内在等变的自回归表述，无需显式等变网络架构[1]。

作者同时强调，这项分析指出的是等变自回归架构的数学局限，并未严格论证其对下游基于结构药物设计性能的影响[1]。图 4 显示，在引入蛋白质上下文后，平面化合物的比例不受预训练方案影响；图 5 显示等变网络生成更简单、sp³ 特征更少的分子[1]。非等变性或早期预训练中的秩塌缩对下游对接分数或构象有效性的影响，仍是一个开放的实证问题，需要专门比较等变网络与其非等变对应物[1]。

作者在结语中还指出，纯等变性并不是训练高性能分子生成器的必要条件，预训练仍然可能有用[1][8]；这项工作的目的是强调，自回归等变网络在没有额外考虑的情况下，无法克服从少量上下文原子或平面片段开始的从头生成局限，实践者应评估其使用场景是否真的需要等变架构[1]。

## 参考资料

[1] Sanjrani N, Pogány P, Coupry D E, Palmer D S. Breaking Equivariance in Autoregressive 3D Molecule Generation. Journal of Chemical Information and Modeling, 2026. https://doi.org/10.1021/acs.jcim.6c02369

[2] Polishchuk P G, Madzhidov T I, Varnek A. Estimation of the size of drug-like chemical space based on GDB-17 data. Journal of Computer-Aided Molecular Design, 2013, 27(8): 675–679. https://doi.org/10.1007/s10822-013-9672-4

[3] Vopson M M. Estimation of the information contained in the visible matter of the universe. AIP Advances, 2021, 11(10): 105317. https://doi.org/10.1063/5.0064475

[4] Du Y, Fu T, Sun J, Liu S. MolGenSurvey: A Systematic Survey in Machine Learning Models for Molecule Design. arXiv:2203.14500, 2022. https://arxiv.org/abs/2203.14500

[5] Hughes J P, Rees S, Kalindjian S B, Philpott K L. Principles of early drug discovery. British Journal of Pharmacology, 2011, 162(6): 1239–1249. https://doi.org/10.1111/j.1476-5381.2010.01127.x

[6] Schütt K T, Kindermans P-J, Sauceda H E, Chmiela S, Tkatchenko A, Müller K-R. SchNet: A continuous-filter convolutional neural network for modeling quantum interactions. In: Advances in Neural Information Processing Systems 30 (NeurIPS), 2017: 992–1002. https://arxiv.org/abs/1706.08566

[7] Gebauer N W A, Gastegger M, Schütt K T. Symmetry-adapted generation of 3d point sets for the targeted discovery of molecules. In: Advances in Neural Information Processing Systems 32 (NeurIPS), 2019: 7566–7578. https://arxiv.org/abs/1906.00957

[8] Thomas N, Smidt T, Kearnes S, Yang L, Li L, Kohlhoff K, Riley P. Tensor field networks: Rotation- and translation-equivariant neural networks for 3D point clouds. arXiv:1802.08219, 2018. https://arxiv.org/abs/1802.08219

[9] Satorras V G, Hoogeboom E, Welling M. E(n) Equivariant Graph Neural Networks. In: Proceedings of the 38th International Conference on Machine Learning (ICML), 2021: 9323–9332. https://arxiv.org/abs/2102.09844

[10] Hoogeboom E, Satorras V G, Vignac C, Welling M. Equivariant Diffusion for Molecule Generation in 3D. In: Proceedings of the 39th International Conference on Machine Learning (ICML), 2022: 8867–8887. https://arxiv.org/abs/2203.17003

[11] Sanjrani N, Coupry D E, Pogány P, Palmer D S, Pickett S D. Benchmarking 3D Structure-Based Molecule Generators. Journal of Chemical Information and Modeling, 2025, 65: 8006–8021. https://doi.org/10.1021/acs.jcim.5c01020

[12] Peng X, Luo S, Guan J, Xie Q, Peng J, Ma J. Pocket2Mol: Efficient Molecular Sampling Based on 3D Protein Pockets. In: Proceedings of the 39th International Conference on Machine Learning (ICML), 2022: 17644–17655. https://arxiv.org/abs/2205.07249

[13] Jiang Y, Zhang G, You J, Zhang H, Yao R, Xie H, Zhang L, Xia Z, Dai M, Wu Y, Li L, Yang S. PocketFlow is a data-and-knowledge-driven structure-based molecular generative model. Nature Machine Intelligence, 2024, 6: 326–337. https://doi.org/10.1038/s42256-024-00808-8

[14] Geiger M, Smidt T. e3nn: Euclidean Neural Networks. arXiv:2207.09453, 2022. https://arxiv.org/abs/2207.09453

[15] Krzyzanowski A, Pahl A, Grigalunas M, Waldmann H. Spacial Score—A Comprehensive Topological Indicator for Small-Molecule Complexity. Journal of Medicinal Chemistry, 2023, 66(18): 12739–12750. https://doi.org/10.1021/acs.jmedchem.3c00689

[16] Weyl H. The Classical Groups: Their Invariants and Representations. Princeton: Princeton University Press, 1997. https://doi.org/10.2307/j.ctv3hh48t

[17] Lippmann P, Hamprecht F A. Rotational Equivariance in Machine Learning: A Comprehensive Tutorial. arXiv:2608.31045, 2026. https://arxiv.org/abs/2608.31045

[18] Abramson J, Adler J, Dunger J, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. Nature, 2024, 630(8016): 493–500. https://doi.org/10.1038/s41586-024-07487-w

[19] Wang Y, Elhag A A, Jaitly N, Susskind J M, Bautista M A. Swallowing the Bitter Pill: Simplified Scalable Conformer Generation. arXiv:2311.17932, 2023. https://arxiv.org/abs/2311.17932

[20] Brehmer J, Behrends S, de Haan P, Cohen T. Does Equivariance Matter at Scale? arXiv:2410.23179, 2024. https://arxiv.org/abs/2410.23179

[21] Daigavane A, Kim S, Geiger M, Smidt T. Symphony: Symmetry-Equivariant Point-Centered Spherical Harmonics for 3D Molecule Generation. arXiv:2311.16199, 2023. https://arxiv.org/abs/2311.16199

## Others

祝好~