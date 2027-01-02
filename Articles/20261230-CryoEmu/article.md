# arXiv | CryoEmu：从原始冷冻电镜颗粒到全原子生物分子系综

**题目**：CryoEmu：通过 pair representation 混合模型从原始冷冻电镜颗粒到全原子生物分子系综（*CryoEmu: From Raw Cryo-EM Particles to All-Atom Biomolecular Ensembles via Pair-Representation Mixtures*）
**平台**：arXiv 预印本，arXiv:2612.44996v1
**发表时间**：2026 年 12 月 28 日（提交）
**作者信息**：第一作者 James M. Krieger（Visual Biochemistry Laboratory, Francis Crick Institute，伦敦）；通讯作者 Radoslav I. Enchev（Visual Biochemistry Laboratory, Francis Crick Institute；radoslav.enchev@crick.ac.uk）、Frank Noé（AI for Science, Microsoft Research；franknoe@microsoft.com）
**arXiv**：2612.44996（v1，2026-12-28；尚未经同行评审）

## 摘要

冷冻电镜（cryo-EM）能够捕捉处于功能周期许多不同阶段的单个分子机器拷贝。在常规单颗粒分析中，所需的专家工时与计算资源往往使原子建模局限于少数高占据状态。作者开发了 CryoEmu，以直接利用颗粒图像对更广范围的构象建模，无需先为每个状态重建密度图。CryoEmu 在预训练生物分子扩散模型（Boltz2 或 BioEmu2）的成对表示（pair representation）空间中，将系综表示为混合模型。作者以最大后验估计训练系综，对未知的颗粒姿态进行边缘化，并利用分裂–合并（split–merge）期望最大化自适应调整混合分量数。对于细菌的 DNA 损伤感知蛋白 UvrA，CryoEmu 恢复了两种活化构象，其中一种在两个基础模型的采样中均未出现。对于 ABC 转运蛋白 MsbA，该方法恢复了内向开放和外向开放状态，这要求构象相对于未经引导的基础模型输出发生显著的大尺度变化。CryoEmu 从一组异质且无标签的 MsbA 颗粒中识别出 PDB 收录的已知状态，也提示存在一种此前未表征的中间态。

冷冻电镜（cryo-EM）能够捕捉分子机器在功能周期不同阶段的单个拷贝，但常规单颗粒分析受专家时间与计算资源限制，原子建模通常只覆盖少数高占据状态[1]。CryoEmu 尝试直接从颗粒图像建模更广泛的构象范围，而不先为每个状态重建密度图[1]。该方法把构象系综表示为预训练生物分子扩散模型（Boltz2 或 BioEmu2）pair representation 空间中的混合模型，通过最大后验估计训练系综，对未知颗粒姿态做边缘化，并用 split–merge 期望最大化自适应混合分量数[1]。该工作以 arXiv 预印本（arXiv:2612.44996）形式发布，尚未经同行评审。

## 1. 引言：从少数高占据态到更广的构象系综

冷冻电镜可以分辨不同状态与连续变化，但在常规流程中，专家仍需检查连续的重建结果、决定尝试多少类、选择颗粒子集进一步精修；每次细分都会减少每张图的颗粒数，并增加精修、建模与验证的时间与计算成本，因此原子模型往往只描述少数高占据状态[1]。另一类思路是利用蛋白质结构先验提出原子模型，再判断图像支持哪些模型；自 AlphaFold 3[2] 以来，多数先进生物分子结构模型（如 Boltz2[3]）基于扩散采样，理论上可采样广泛构象，但实践中往往欠采样构象景观、把概率质量集中在主导模态[1]。已有工作通过大规模 MD 数据训练（如 BioEmu2[4]）或在推理时扰动模型（如 MSA 扰动、增强采样与 steering）来提高多样性[1]。

用实验数据引导生成模型可以揭示基模型遗漏的状态，例如 ROCKET[5] 依据冷冻电镜密度编辑 AlphaFold 2 的 MSA 输入，恢复了 AlphaFold 2 只预测内向开放模型时的外向开放转运蛋白状态[1]。但单一密度图会把希望分辨的差异平均掉，而且获得该密度图本身需要大量原始冷冻电镜处理流程；CryoEmu 因此回到单个颗粒图像[1]。每个类代表一个原子结构系综，类由各自的 pair representation 条件化预训练扩散模型，整体系综为 $\sum_k \pi_k p(x \mid z_k)$；方法通过最大后验估计拟合系综，在 pair representation 空间做梯度下降，并在每次计算似然时对未知姿态做完全边缘化，再用 split–merge 期望最大化调整类数[1]。与同期 Fold'EM[6] 相比，Fold'EM 每类一个原子结构、类数预先设定；CryoEmu 把每个分量表示为原子结构系综，对未知姿态做边缘化，并在推理时自适应分量数，从而同时探索离散与连续构象异质性[1]。

![fig1](figures/fig1.png)

**图 1｜** CryoEmu 方法示意：以从序列主干输出优化的 pair representation 嵌入为条件，结合图像似然梯度，从结构预测扩散模型采样得到多个结构系综。

## 2. 背景：冷冻电镜图像重建与结构扩散模型

单颗粒冷冻电镜数据由电子束穿过玻璃化样品形成，包含 $10^4$–$10^6$ 个颗粒图像；给定原子构型 $x_i$，电子束通过其隐含电荷密度 $V_i$ 观察结构，颗粒图像满足统计模型 $Y_i \sim p(Y \mid V_i, \psi_i)$，其中 $\psi_i$ 表示包括姿态在内的未观测变量[1]。均质重建假设所有颗粒共享同一密度 $V$，通过最大后验估计在体素网格上优化 $V$ 并对 $\psi$ 边缘化；扩展到离散异质性时得到 $K$ 个密度与权重 $\pi_1,\ldots,\pi_K$，其 MAP 目标为各密度的先验与各颗粒混合似然的乘积[1]。基于密度的方法面临挑战：网格表示表达力过强，优化容易受偏好取向、低信号等问题影响，使部分密度约束不足；工作流因此需要迭代与正则化，且仍需把原子模型建入密度[1]。

生物分子结构扩散模型通常包含两个子模块：序列主干（sequence trunk）处理序列信息并产生 pair representation $z_{\mathrm{trunk}}$；结构模块（structure module）以 $z_{\mathrm{trunk}}$ 为条件，通过逐步去噪生成原子结构样本；通过从噪声扩散结构，可为同一 $z_{\mathrm{trunk}}$ 采样多种结构预测[1][2]。扩散模型理论上可采样广泛构象状态，但大规模模型往往集中在狭窄模态；Boltz2[3] 使用公开 MD 数据、BioEmu2[4] 使用大规模自有 MD 数据来拓宽采样，其他方法在推理时通过 MSA 扰动、增强采样与 steering 拓宽[1]。

## 3. CryoEmu 的方法

CryoEmu 的总体思路是让数据信号通过颗粒图像似然进入，直接从数据到原子模型，跳过密度重建，并把大型生成模型作为更好的分析起点与向合理结构空间的正则化[1]。在均质原子重建中，颗粒图像似然为 $p(Y_i \mid x) = \int p(Y_i \mid V(x), \psi)\,\mathrm{d}\psi$，其中 $V(x)$ 把原子结构映射为电荷密度；图像似然来自 CryoLike[7]，并在每次调用时对未知姿态 $\psi$ 做完全边缘化[1]。CryoEmu 不在原子结构空间做贝叶斯后验的 steering，而是在生成模型的 pair representation 空间求 MAP：$\begin{aligned}z^{\mathrm{MAP}} &= \mathrm{argmax}_z p(z \mid z_{\mathrm{trunk}}) \\ &\quad \prod_i \mathrm{E}_{p_{\theta}(x \mid z)}[p(Y_i \mid x)]\end{aligned}$，其中 $p(z \mid z_{\mathrm{trunk}})$ 使 $z$ 保持在序列主干原始输出附近；由于 $p_{\theta}(x \mid z)$ 的样本不是 $z$ 的可微函数，优化通过一步去噪器输出近似进行[1]。

已知模态数的异质重建用 $K$ 个 pair representation $z_1,\ldots,z_K$ 与权重 $\pi_1,\ldots,\pi_K$ 定义混合系综 $\sum_k \pi_k p_{\theta}(x \mid z_k)$；MAP 目标为各分量先验项与各颗粒混合似然的乘积（对数形式求和）；优化仍基于一步去噪器输出的边缘似然，边缘化同时对 $k$ 与 $x$ 进行；固定 $z_k$ 时可用于跨分量分类[1]。未知模态数时，方法对类数施加几何先验 $K \sim \mathrm{Geom}(p_K)$，完整概率模型的图模型见图 2；固定 $K$ 时对 $z_{1:K}$ 做多轮 SGD 并在每轮重新拟合 $\pi_{1:K}$；用 split–merge 期望最大化优化 $K$[1][8]。

split 提议对第 $k$ 个簇的 $J$ 个结构样本做均值中心化、叠加并投影到第一主成分；当主成分值呈双峰（Sarle 系数至少 0.6）、两半分离良好（silhouette 至少 0.5）且两半 medoid 的 RMSD 至少 2 Å 时提议分裂；多个簇满足条件时分裂 silhouette 最高者[1]。merge 提议用同样中心化并叠加的样本，按两簇 medoid 的 RMSD 与两簇平均 spread 之比给簇对打分，比值不超过 2 时合格；多个合格时合并分离度最小者；合并簇的 $z$ 取两簇 $z$ 的均值；merge 在 split 之后选择，因此 split 的子簇可与其他簇合并[1]。每次 split 或 merge 后只重新优化参与簇的参数，保留两套并行混合：proposal（含子簇）与 comparator（保留原簇）；用留出验证集上的边缘似然比较二者，当增益超过 $\lambda\,\Delta K$ 时接受，$\lambda = -\log(1 - p_K)$，$\Delta K$ 为提议带来的 $K$ 变化；merge 的代价为负，因此可接受损失少量似然[1][8]。

![fig2](figures/fig2.png)

**图 2｜** CryoEmu 的概率图模型：圆圈为随机变量，阴影圆圈为观测到的颗粒图像；系统有 $K$ 个分量，每个分量有 pair representation $z_k$；虚线箭头表示 $K$ 设定 $K$ 板块的大小而非条件依赖；对颗粒 $i$，标签 $k_i$ 以概率 $\pi$ 抽取，结构 $x_i$ 由冻结的扩散模型以 $z_{k_i}$ 为条件生成，图像 $Y_i$ 由图像形成模型在姿态边缘化后得到。

## 4. 相关工作

增强采样 MD 利用物理先验生成构象系综；AlphaFold 相关方法通过扰动输入、用实验数据引导扩散或优化表示嵌入来产生构象；也有方法把 MD 与结构预测结合[1]。冷冻电镜方法多从图像到体积：离散分类或连续方法（如 PCA 与神经网络）；基于自编码器的方法（如 CryoDRGN[9]）把图像映射到隐向量再由解码器映射到体积；CryoSPHERE[10] 学习结构的分段划分与运动；CryoJAX 系综优化（CryoJAX-EO）[11] 通过自动微分与 MD 力场先验直接精修原子坐标与系综权重[1]。

把 AlphaFold 类模型用于颗粒图像的工作包括 CoCoFold（微调 AlphaFold-Multimer 结构模块）、CoCoFold2（优化 Protenix 嵌入扰动，各给出单个结构）、CryoARC 与 CoCoFlex（编码每张图像对 pair representation 或嵌入的改动，给出每颗粒结构）；Fold'EM[6] 同时优化姿态、每类一个嵌入与结构，并对嵌入插值以表示连续运动[1]。CryoEmu 学习混合系综与分量数，对姿态做边缘化，且不依赖先验分类[1]。

## 5. 结果：UvrA–DNA 的单类与混合

UvrA 在 DNA 损伤位点两侧以二聚体结合；ADP 或无核苷酸的基底状态为 9GXP，AMP-PNP 使其进入两种构象 9GXQ（构象 1）与 9GXR（构象 2），伴随亚基旋转与 DNA 弯曲；数据为 EMPIAR[12] 的 EMPIAR-13396 的 image sets 3 与 4[1][13]。CryoEmu 使用 Boltz2[3] 与 BioEmu2[4] 作为基础模型，按 9GXQ 加入四个 AMP-PNP、两个镁离子与两个锌离子建模；脱碱基损伤位点按完整腺嘌呤（A）或按实验中的未知核苷酸（N）建模[1]。未引导基模型方面，Boltz2 采样到接近 9GXR、DNA 较直的单一构象；BioEmu2 范围更广，接近三种构象，但距 9GXQ 更远[1]。

在单类结果中，完整 A 建模下 Boltz2 CryoEmu 的单类运行把样本移向各自目标；到 9GXQ 与 9GXR 的最低 RMSD 分别为 1.96 与 1.68 Å，Fold'EM[6] 在 ab initio 姿态下为 2.87 与 1.54 Å[1]。在 50:50 混合上，Boltz2 CryoEmu 的两分量分离了两种构象，一个分量到 9GXQ 的最低 RMSD 为 1.57 Å，另一个到 9GXR 为 2.14 Å；Fold'EM 的 ab initio 混合对应为 3.72 与 1.66 Å；CryoEmu 使用的颗粒更少，更多轮次可改善 9GXQ 的 RMSD 并保持接近 9GXR[1]。BioEmu2 CryoEmu 的两分量对构象的分离较弱（与其更宽的先验一致），但其中一个分量采样到两种构象，到 9GXQ 与 9GXR 的最佳 Cα RMSD 分别为 1.43 与 2.08 Å；DNA 结果较差，原文将其作为不同模型适合不同使用场景的说明；仅保留 DNA 双链完整且弯曲 10–40° 的样本时，最佳 RMSD 为 2.08 与 2.16 Å[1]。

![fig3](figures/fig3.png)

**图 3｜** Boltz2 CryoEmu 在 UvrA–DNA 上的结果。(a–c) 9GXQ 颗粒的单类；(d–f) 50:50 混合上的两个分量（9GXQ 紫色，9GXR 深红）。(a, d, e) 到运行自身目标的 TM-score；(b) Cα RMSD，横轴为消耗的颗粒数、上方横轴为轮次：线为该轮样本中位数，带为分布范围，叉号为 Fold'EM 在所用颗粒数处的值；高 TM-score 的最佳样本用大圆环标出，最低 RMSD 的独立样本用点标出。(c, f) 激活旋转对构象 1 旋转：小点为每轮、随轮次加深，大圆圈标出带环样本所在轮次，菱形与空心圆为已沉积结构；(c) 中的箭头表示行进方向。

## 6. 结果：MsbA 的单类与两类混合

MsbA 是 ABC 外排泵，利用 ATP 把脂质类分子运出细胞；底物结合于内向开放状态，ATP 结合关闭核苷酸结合域（NBD）并进入外向开放状态，水解后复位[1][14]。对 40 多个已沉积结构做 PCA 可分离两种运动：PC1 为内向开放（胞内臂与 NBD 的大尺度运动），PC3 为外向开放（跨膜螺旋局部重排、在胞外环或“尖端”之间打开腔体）[1]。EMPIAR-12507 来自冻结前用 ATP 孵育的 MsbA，包含四个内向开放子状态（窄 8tsp、8tsq；宽 8tss、8tsr）与一个外向开放状态（8tso）[1][14]。

未引导基模型中，默认 Boltz2 采样到单一闭合状态；把 MSA 子采样到 128 条序列并零次 recycle 可到达中间态，但仅对少数子采样 MSA 成立，部分样本还恢复了天然结构域交换；BioEmu2 在结构预测与 MD 模式中都覆盖中间态，改变 MSA 子采样、样本数、步长尺度或扩散步数并未拓宽；Boltz2 与 BioEmu2 最宽 NBD 分离分别为 35.5 与 39.1 Å，而 8tsp 与 8tsq 为 67.9 与 76.9 Å，两者都未到达完全内向或外向开放状态[1]。

按原文对应发表流程处理 MsbA 数据，取一次 3D 分类（job 25）的两类作为单类与受控混合：外向开放类（class 1）92,232 个颗粒，窄内向开放类（class 2）211,952 个颗粒；class 2 的体积接近 8tsq，但预期也包含 8tsp[1]。在 class 2 单类上，CryoEmu 用两种基础模型都打开了 NBD（Boltz2 经 MSA 子采样、BioEmu2），BioEmu2 的许多样本落在任一窄内向参考结构 4 Å 以内；CryoEmu 编辑的 BioEmu2 轨迹在三个 PC 上跟随已沉积结构，编辑的 Boltz2 轨迹最初沿 PC1 上升、仅在末尾调整方向，并同样存在尖端开放偏置[1]。对照方法中，CryoJAX-EO[11] 与 CryoSPHERE[10] 也能到达内向开放状态，但更依赖起始结构；CryoJAX-EO 难以打开较闭合的起始结构，但从 BioEmu2 的中间态出发成功，其隐式溶剂 MD 扮演生成模型，可沿合理路径并接近沉积结构（末尾存在一定 TMD 畸变）；CryoSPHERE 更依赖起始结构，从 BioEmu2 中间态出发难以打开（中位 $d_{\mathrm{NBD}}$ 41.0 Å，700 个 epoch 内无改善），少数样本达到 8tsp 与 8tsq 之间的值；从更开放的 9fur（44.3 Å）出发中位 69.3 Å，从 9fva（62.8 Å）出发中位 71.3 Å，覆盖 8tsp 与 8tsq[1]。在外向开放类上，四种方法都捕捉到正确构象；CryoEmu 编辑的 Boltz2 在约 10 轮后超出目标，其他方法更稳定；编辑的 BioEmu2 在约 30 轮后才超出，并更接近 8tso（3.8 对 6.1 Å），因此原文后续聚焦 BioEmu2[1]。

CryoEmu 能为内向开放状态产生有意义的系综；CryoJAX-EO 每次运行只有一个或少数结构，CryoSPHERE 的输出高度依赖起始结构[1]。CryoEmu BioEmu2 与从 9fur 出发的 CryoSPHERE 覆盖了 $d_{\mathrm{NBD}}$ 50–55 Å 的宽中间态，以及接近 8tsp 与 8tsq 的窄内向开放状态；CryoSPHERE 从 9fur 显示这些中间态、从 9fva 则没有；CryoEmu 与 CryoSPHERE 还从外向开放颗粒中揭示 $d_{\mathrm{NBD}}$ 35–47 Å 的更窄中间态[1]。在 50:50 混合上，两个 CryoEmu 分量分离了两类，一个达到中位 $d_{\mathrm{NBD}}$ 62.4 Å、到 8tsp 的 Cα RMSD 5.4 Å，另一个打开尖端、到 8tso 为 5.5 Å；两个分量认领的颗粒图像与 RELION 原始类分配的一致性为 78%[1]。从 9fur 出发的 CryoSPHERE 也在 100 个 epoch 内分离两类，达到 70.4 与 33.8 Å，其隐空间分离与 RELION 类分配一致（高斯混合拟合），100 个 epoch 达到相同精度、500 个 epoch 达到 95%[1]。CryoEmu 与 CryoSPHERE 都再次显示存在更窄与更宽的中间态；CryoEmu 与 CryoSPHERE 揭示的变异性促使作者进一步运行 RELION 3D 分类，RELION 给出覆盖四个已沉积子构象范围的多个内向开放类，以及与 CryoEmu 结果一致的低声占据率窄内向开放中间态[1]。

![fig4](figures/fig4.png)

**图 4｜** MsbA 已沉积结构与基模型。(a) 简化的转运循环，展示 EMPIAR-12507 中每个状态的两种相差 90° 的视图，以及四个内向开放结构。(b) 已沉积结构在 PC1（内向开放）与 PC3（外向开放）上的分布，以及 Boltz2（MSA 子采样至 128 条序列）与 BioEmu2 的基模型系综；五个 EMPIAR-12507 条目为实心并按状态着色，其他已沉积条目为空心。

![fig5](figures/fig5.png)

**图 5｜** MsbA 窄内向开放类上的运行。每个方法取 class 2，均位于 Fig. 4b 的坐标系：(a) Boltz2 CryoEmu，(b) BioEmu2 CryoEmu，(c) CryoJAX-EO，(d) 从 9fur 出发的 CryoSPHERE。

![fig6](figures/fig6.png)

**图 6｜** MsbA 两类 50:50 混合上的运行。(a) 两分量的 BioEmu2 CryoEmu；(b) 从 9fur 出发的 CryoSPHERE。每行显示 PC1/PC3 坐标系中的样本、到 8tso 与 8tsq 的 Cα RMSD，以及与 RELION 类分配的一致性；每条 RMSD 线为样本中位数，带为全部样本的范围。

## 7. 结果：未处理 MsbA 数据与 SMEM 发现的更多状态

传统图像处理难以确定数据需要多少类、每类覆盖多少运动；常规做法是反复以不同类数、掩码与正则化设置分类，并在层次间调整局部与全局特征的平衡；CryoSPHERE、CryoEmu 与 RELION 的结果都指向 EMPIAR-12507 原作者未报告、且只有在知道要运行何种分类时才能捕获的中间态[1]。作者对基本未处理的数据集（CryoSPARC job J63 的非垃圾 2D 类，共 193,405 个颗粒；blob picking，无 3D 分类）应用 CryoEmu 与 SMEM；从单分量开始，每次运行都增长到 5–8 个分量，每次 split 与 merge 都由基于留出验证集边缘似然与 $K$ 先验的判据接受或拒绝；分量覆盖内向开放、中间与外向开放状态[1]。宽中间态的 $d_{\mathrm{NBD}}$ 为 41.5–54.2 Å，涵盖并超过最宽的已沉积中间态 9fur（44.9 Å），并延伸到最窄内向开放状态 9fva（62.8 Å）之前的间隙[1]。

CryoEmu 还可在另一模式下分类颗粒：不优化 pair representation，而是固定 pair representation 并把结构分量拟合到全部 193,405 个颗粒；对一次运行得到的八个分量做这种分类，可得到可由传统图像处理方法验证的颗粒划分，而不要求传统方法自行找到划分[1]。对每个结构分量类做 2D 分类与多类 ab initio 3D 重建，支持存在宽中间态以及主导的内向开放与外向开放状态；宽中间态分量给出 9fur 拟合良好的宽中间态体积（$d_{\mathrm{NBD}}$ 41.5–54.2 Å）；内向开放分量给出匹配 8tsp 与 8tsq 的体积（约 6–7 万颗粒），2D 类也显示内向开放范围；外向开放分量有多个（每个约 1.6–2 万颗粒，合计约 5.5 万），在 NBD 位置上不同，并经受 ChimeraX[15] 中 map–model 相关性与原子包含度指标验证；更窄的中间态不够清晰，但受到进一步 RELION 分类的支持[1]。作者总结，SMEM 使数据中不同构象能够以自动化方式被采样，无需预先设定分量数或类数；它捕获了此前实验中提示、但在该 DDM 胶束增溶的 MsbA 数据中未观察到的窄与宽中间态[1]。

![fig7](figures/fig7.png)

**图 7｜** J63 集合上的 SMEM：一次移动如何被提议、裁定与判断，以及留下的分量包含什么。(a) 移动循环：每一列为一轮、每一面板为一个混合，在 PC1/PC3 平面中以每个分量一个示意椭圆表示，按双墨 $d_{\mathrm{NBD}}$ 与 PC3 色标着色；一次移动通过运行 proposal 与 comparator 判定（第 3.3 节），跨中线的箭头把保留的一支带入下一轮；第 49 轮为运行得到的混合（$K = 8$），编号与表 5 一致。(b) 第 49 轮代表性分量颗粒的五十个 2D 类平均中的两个（CryoSPARC 自身结果，NBD 朝下）；列上方的标签与编号为该分量的编号，旁边为中位 $d_{\mathrm{NBD}}$；分量 8 拥有多数颗粒，占双宽列并并排显示两个平均。(c) 同一分量的 ab initio 体积及其中刚性拟合的最佳结构（第 4.2 节与表 6），在各瓦片下方命名并按状态着色：蓝色外向开放、橙色中间、深红内向开放；每个瓦片按自身盒缩放，瓦片之间没有共同尺度；分量 8 显示 8tsp 与 8tsq 两个体积。(b) 中类平均上的点标出下方体积所站的视图并携带该模型的颜色；两行使用同一批颗粒，因此一个点配的是同一组颗粒的两个视图，而不是一个平均与一个体积；分量 8 的两个平均均带点，两个平均与两个体积是同一视图在不同内向开放程度下的结果。

## 8. 作者提出的开放问题

作者指出，传统冷冻电镜密度重建非常关注分析是否过拟合噪声，以及如何确定能把发现归因于数据信号的分辨率（例如使用傅里叶壳相关 FSC）；在 pair representation 空间优化时，即使没有任何似然信号，模型仍会生成物理上合理的原子结构；把数据对半分开分别运行 CryoEmu，很可能得到高度相关的输出，因为基础模型的偏置很强[1]。作者因此把“如何量化似然信号相对于基础模型影响的贡献”列为重要开放问题，并认为在冷冻电镜数据与强生成模型结合成为主流结果来源的方向下，该问题会持续存在[1]。作者还提出 CryoEmu 未来可能在实验引导的自蒸馏中发挥作用：用 BioEmu2 等生成模型改进冷冻电镜数据分析，再把改进后的分析反馈为下一代模型的训练数据[1]。

## 参考资料

[1] Krieger J M, Foster A, Lewis S, Popescu A N, Tang W S, Noé F, Enchev R I. CryoEmu: From Raw Cryo-EM Particles to All-Atom Biomolecular Ensembles via Pair-Representation Mixtures. arXiv:2612.44996, 2026. https://arxiv.org/abs/2612.44996

[2] Abramson J, Adler J, Dunger J, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. Nature, 2024, 630(8016): 493-500. https://doi.org/10.1038/s41586-024-07487-w

[3] Passaro S, Corso G, Wohlwend J, et al. Boltz-2: Towards Accurate and Efficient Binding Affinity Prediction. bioRxiv, 2025. https://doi.org/10.1101/2025.06.14.659707

[4] Gastegger M, Foster A E, Jiménez-Luna J, et al. BioEmu2: Scalable Emulation of Biomolecular Dynamics. arXiv:2611.27924, 2026. https://arxiv.org/abs/2611.27924

[5] Fadini A, Li M, McCoy A J, et al. AlphaFold as a Prior: Experimental Structure Determination Conditioned on a Pretrained Neural Network. Nature Methods, 2026, 23(4): 785-795. https://doi.org/10.1038/s41592-026-03047-4

[6] Maddipatla A, Mäeots M E, Pegoraro M, et al. Fold'EM: Direct Atomic Structure Inference from Cryo-EM Particles. arXiv:2610.01358, 2026. https://arxiv.org/abs/2610.01358

[7] Tang W S, Soules J, Rangan A, Cossio P. CryoLike: a Python package for cryo-electron microscopy image-to-structure likelihood calculations. Acta Crystallographica Section D: Structural Biology, 2025, 81(12): 660-667. https://doi.org/10.1107/S2059798325009350

[8] Ueda N, Nakano R, Ghahramani Z, Hinton G E. SMEM Algorithm for Mixture Models. Neural Computation, 2000, 12(9): 2109-2128. https://doi.org/10.1162/089976600300015088

[9] Zhong E D, Bepler T, Berger B, Davis J H. CryoDRGN: reconstruction of heterogeneous cryo-EM structures using neural networks. Nature Methods, 2021, 18(2): 176-185. https://doi.org/10.1038/s41592-020-01049-4

[10] Ducrocq G, Grunewald L, Westenhoff S, Lindsten F. cryoSPHERE: Single-particle heterogeneous reconstruction from cryo EM. In: International Conference on Learning Representations (ICLR), 2025. https://arxiv.org/abs/2407.01574

[11] Silva-Sánchez D, Berezuk A M, Zhu X, et al. Cryo-Electron Microscopy Structural Ensemble Optimization Using Individual Particles. Journal of Chemical Theory and Computation, 2026, 22(10): 4922-4938. https://doi.org/10.1021/acs.jctc.6c00053

[12] Iudin A, Korir P K, Salavert-Torres J, Kleywegt G J, Patwardhan A. EMPIAR: a public archive for raw electron microscopy image data. Nature Methods, 2016, 13(5): 387-388. https://doi.org/10.1038/nmeth.3806

[13] Nirwal S, Czarnocki-Cieciura M, Zajko W, et al. Structural snapshots of the mechanism of ATP-dependent DNA damage recognition by UvrA. Nature Communications, 2025, 17(1). https://doi.org/10.1038/s41467-025-67075-y

[14] Zhang T, Lyu J, Yang B, et al. Native mass spectrometry and structural studies reveal modulation of MsbA–nucleotide interactions by lipids. Nature Communications, 2024, 15: 5946. https://doi.org/10.1038/s41467-024-50350-9

[15] Pettersen E F, Goddard T D, Huang C C, et al. UCSF ChimeraX: Structure visualization for researchers, educators, and developers. Protein Science, 2021, 30(1): 70-82. https://doi.org/10.1002/pro.3943

## Others

祝好~