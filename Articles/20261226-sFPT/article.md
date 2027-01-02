# JCTC | sFPT：以瞬时副本系综输运加速自由能采样

**题目**：《子空间 Fokker–Planck Transformer：一个基于系综的加速自由能采样框架》（*Subspace Fokker–Planck Transformer: An Ensemble-Based Framework for Accelerated Free-Energy Sampling*）
**期刊**：*Journal of Chemical Theory and Computation*（JCTC，ACS），2026 年
**发表时间**：2026 年 12 月 25 日在线发表（ASAP 状态，暂无卷期页码）
**第一作者**：Zichen Sun、Xiaoxuan Yu（共同第一作者；单位 1、3）
**通讯作者**：Yi Qin Gao（单位 1、2、3；gaoyq@pku.edu.cn）、Jun Zhang（单位 4；justinzhang@pku.edu.cn）
**单位**：1. New Cornerstone Science Laboratory, College of Chemistry and Molecular Engineering, Peking University, Beijing 100871, China；2. Beijing National Laboratory for Molecular Sciences, Beijing 100871, China；3. Department of Chemistry, School of Science, Westlake University, Hangzhou 310030, China；4. Changping Laboratory, Beijing 102200, China
**DOI**：10.1021/acs.jctc.6c01814　**PMID**：43240923

## 摘要

亚稳态之间的稀有跃迁限制了分子自由能计算的收敛。作者提出了子空间 Fokker–Planck Transformer（sFPT），这是一种基于系综的增强采样方法，在选定的集体变量（CV）子空间中输运瞬时副本分布。sFPT 利用副本系综的核表示估计随时间演化的 CV 分布的 score，通过 CV 雅可比将由此得到的熵力映射到原子坐标，并将该力纳入欠阻尼 Langevin 动力学。作者表明，自洽稳态 CV 分布满足 $P_{\infty}^{\mathrm{CV}}(\mathbf{s}) \propto [P_{\mathrm{phys}}^{\mathrm{CV}}(\mathbf{s})]^{\lambda/(1+\lambda)}$，相应自由能面的压平程度可控；作者还利用非增的 Lyapunov 泛函证明了理想平均场动力学的收敛性。可累积收敛后的轨迹，以提高自由能重构的统计精度。

作者用真空和显式水中的丙氨酸二肽、三维 CV 空间中的丙氨酸四肽，以及显式水中用机器学习/分子力学（ML/MM）势描述的 Claisen 重排评估了 sFPT。重构的自由能景观与伞形采样、副本交换和调温元动力学（WT-MetaD）得到的参照结果一致。对于真空和显式水中的丙氨酸二肽，在 walker 数相同的条件下进行的比较表明，两种方法均可从并行采样中获益。对于 Claisen 重排，sFPT 在每副本约 24 ps 后所得的盆地自由能差与参照值持续吻合，而所选的 64-walker WT-MetaD 计算在每个 walker 的 400 ps 内仍存在缓慢变化的偏差。计入所有副本的积分步数后，这一优势依然可见。作者指出，这些结果表明，瞬时系综输运为从多条并行短轨迹获得稳定的自由能估计提供了一条实用途径。

![graphical_abstract](figures/graphical_abstract.png)

**图摘要｜** sFPT 由瞬时副本系综构造偏置力，并由偏置分布重构物理分布

## 1. 研究背景与问题

从 Boltzmann 分布中采样并刻画其相关边缘分布，是计算化学与分子模拟的核心问题之一[1]。平衡分布定义在完整的原子构型空间上，而多数分子问题最终由少量粗粒状态描述，例如折叠与去折叠构象、结合与未结合状态、反应物与产物盆地；对这些过程，主要关心的是各状态的相对布居、分隔它们的自由能垒以及连接它们的跃迁路径[1]。这类状态通常用一组集体变量（collective variable, CV）描述，CV 是分子坐标的低维函数 $\mathbf{s} = \mathbf{s}(\mathbf{x})$：$ℝ^{3n} \to ℝ^d$，$d \ll 3n$，其中 $\mathbf{x}$ 为原子坐标，$n$ 为原子数；CV 向量可由原子间距离、二面角、配位数、序参量或由分子描述符学习得到的非线性组合构成，它定义了嵌入高维构型空间的低维子空间[1]。

在势能 $U(\mathbf{x})$ 下，所选子空间的平衡边缘分布为 $P_{\mathrm{phys}}^{\mathrm{CV}}(\mathbf{s}) = \frac{1}{Z}\int \exp[-\beta U(\mathbf{x})]\delta[\mathbf{s} - \mathbf{s}(\mathbf{x})]\,\mathrm{d}\mathbf{x}$，其中 $\beta = 1/(k_{\mathrm{B}} T)$ 为逆热能，$Z$ 为构型配分函数；相应的自由能面（free-energy surface, FES）即势平均力（potential of mean force, PMF）定义为 $F_{\mathrm{phys}}(\mathbf{s}) = -\beta^{-1} \ln P_{\mathrm{phys}}^{\mathrm{CV}}(\mathbf{s}) + C$，$C$ 为任意加性常数[1]。PMF 的局部极小对应高布居亚稳态，其间的高自由能区域决定阻碍跃迁的能垒[1]。

由于常规分子动力学轨迹在单个自由能盆地内往往很快平衡，却很少发生盆地之间的跃迁，直接估计 $P_{\mathrm{phys}}^{\mathrm{CV}}(\mathbf{s})$ 通常效率不高[1]。基于 CV 的偏置方法通过修改采样分布或构造自适应偏置来降低亚稳态之间的有效能垒，包括伞形采样（umbrella sampling, US）[2]、元动力学（metadynamics）及其调温形式（well-tempered metadynamics, WT-MetaD）[3][4]、自适应偏置力（adaptive biasing force, ABF）[5]、变分增强采样（variationally enhanced sampling, VES）[6]与实时概率增强采样（on-the-fly probability enhanced sampling, OPES）[7]；相关综述见文献[8]。

近期工作还涉及信息量更高的 CV 识别，例如时间滞后独立成分分析（time-lagged independent component analysis, TICA）、谱隙优化序参量（spectral gap optimization of order parameters, SGOOP）、VAMPnets、DeepLDA、DeepTICA 与重加权自编码变分贝叶斯（RAVE）[9][10][11][12][13][14]，以及神经网络变分偏置[15]、强化动力学[16][17]等自适应采样方法；在自由能估计方面，Sobolev 采样结合采样频率与广义力估计构建 CV 空间的自由能模型[18]，Fokker–Planck Score Learning 则在周期性边界下的非平衡轨迹上训练 score 模型以重构 PMF[19]。

在并行轨迹的耦合方式上，论文按偏置或相互作用是否保留过去构型的信息区分两类耦合[1]。多 walker（步行者）元动力学（multi-walker metadynamics）中，各轨迹贡献于共享的、依赖历史的偏置[20]；缓和自适应偏置势由沿轨迹累积的平滑重加权估计构造偏置力[21]；多副本（replica）排斥在瞬时构型之间引入相互作用[22]；Flying Gaussian 方法以当前 walker 为中心的高斯构造不依赖历史的偏置[23]；并行自适应动力学的 ABF 表述也使用瞬时系综估计条件平均力[24]。

论文将子空间 Fokker–Planck Transformer（subspace Fokker–Planck Transformer, sFPT）归入后一类：副本通过当前系综耦合，不依赖累积的历史相关偏置[1]。作者从 Fokker–Planck 输运的角度构造这种耦合，该表述建立在 Fokker–Planck 方程与相互作用粒子变分输运方法之上[25][26][27][28]。作者提到，在同期并行工作中，他们提出了坐标空间 Fokker–Planck Transformer（coordinate-space FPT, CS-FPT），以确定性方式将完整坐标系综输运至物理 Boltzmann 分布；sFPT 是互补的子空间表述，保留随机分子动力学，估计所选子空间中瞬时副本分布的 score（对数概率密度的梯度），并通过 CV 雅可比把熵力映射回原子坐标[1]。

该力被加入动量方程，使 sFPT 可与常规欠阻尼 Langevin 动力学及既有分子动力学积分器兼容；sFPT 在 CV 定义的子空间中促进系综输运，在 CV 雅可比零空间的坐标方向上不施加显式偏置，这些自由度仍可通过与受偏置坐标的物理耦合响应[1]。在固定熵力强度下，作者表明 sFPT 的自洽平衡边缘分布是物理 CV 分布的幂变换，与具有可控压平程度的调温系综等价[1]。系综分布收敛后，继续演化的轨迹提供来自稳态分布的新样本，可累积用于提高自由能重建的统计精度[1]。

作者在丙氨酸二肽（真空与显式水）、丙氨酸四肽（真空）和显式水中的 Claisen 重排上评估 sFPT，以验证理论预测的平衡分布，并考察瞬时系综输运从短序列轨迹（通常在数十皮秒内）发现亚稳态构象、获得收敛自由能面的能力；这些体系也展示了 sFPT 可与从经验力场到机器学习原子间势（machine-learning interatomic potential, MLIP）的不同势能模型结合[1]。作者指出，与多 walker 元动力学的比较在考虑 walker 数与 hill 高度（高斯沉积高度）的前提下考察自由能精度、每副本轨迹长度与总积分量；sFPT 能用大量并行短轨迹产生稳定的自由能估计，在论文考虑的高能垒反应上，sFPT 相对于 WT-MetaD 的差别表现得最为清楚[1]。

## 2. 方法与理论

图 1 给出 sFPT 的总体流程：面板 (a) 是从基于轨迹的采样到基于系综的采样的转变；面板 (b) 显示瞬时 CV 系综如何定义核密度，其 score 给出 CV 偏置力，再由 CV 雅可比映射为原子偏置力；面板 (c) 概括生产采样与自由能重构，即对多个时间分离的系综密度取平均，再按稳态标度关系恢复物理分布[1]。

![fig1](figures/fig1.png)

**图 1｜** sFPT 中的系综输运、偏置力构造与自由能重构。(a) 初始聚集在一个区域的系综通过集体分布演化在选定 CV 空间中展开；(b) 当前副本的 CV 值定义核估计 $\text{P̂}_t^{\mathrm{CV}}$，其负 score $-\nabla_{\mathbf{s}} \ln \text{P̂}_t^{\mathrm{CV}}$ 指向布居较少的区域并驱动系综探索，乘以熵力系数与 CV 雅可比转置后给出原子偏置力 $\mathbf{F}_j^{\mathrm{FPT}} = -\beta_{\mathrm{e}}^{-1}(\partial\mathbf{s}_j/\partial\mathbf{x}_j)^{\mathrm{T}}\nabla_{\mathbf{s}_j} \ln \text{P̂}_t^{\mathrm{CV}}$，该力在模拟中加到物理原子力上；(c) 生产阶段在固定熵力强度下对 $M$ 帧（每帧含 $N$ 个副本）的瞬时密度估计取平均以降低统计噪声，物理 CV 分布按 $P_{\mathrm{phys}}^{\mathrm{CV}} \propto [\text{P̂}_M^{\mathrm{CV}}]^{(1+\lambda)/\lambda}$ 重构后再归一化

### 2.1 瞬时系综依赖的偏置力与动力学

设 $\rho_t(\mathbf{x}, \mathbf{p})$ 为 $t$ 时刻副本系综的相空间分布，其在 CV 子空间中的边缘分布为 $P_t^{\mathrm{CV}}(\mathbf{s}) = \int \rho_t(\mathbf{x}, \mathbf{p})\delta[\mathbf{s} - \mathbf{s}(\mathbf{x})]\,\mathrm{d}\mathbf{x}\,\mathrm{d}\mathbf{p}$[1]。作者定义依赖于瞬时系综的偏置势 $V_t(\mathbf{s}) = \beta_{\mathrm{e}}^{-1} \ln P_t^{\mathrm{CV}}(\mathbf{s})$，其中 $P_t^{\mathrm{CV}}$ 为当前副本系综的边缘分布；对其取负梯度并用 CV 雅可比表达，得到原子偏置力[1]：

$$\mathbf{F}_t^{\mathrm{bias}}(\mathbf{x}) = -\nabla_{\mathbf{x}} V_t(\mathbf{s}(\mathbf{x})) = -\beta_{\mathrm{e}}^{-1}(\nabla_{\mathbf{x}} \mathbf{s}(\mathbf{x}))^{\mathrm{T}} \nabla_{\mathbf{s}} \ln P_t^{\mathrm{CV}}(\mathbf{s})|_{\mathbf{s}=\mathbf{s}(\mathbf{x})}$$

这一由 score 驱动的熵力把副本推向 CV 空间中采样不足的区域，可并入不同的分子动力学格式；论文采用标准欠阻尼 Langevin 动力学[1]。相应的 sFPT 动力学中，位置方程为 $\mathrm{d}\mathbf{x} = \mathbf{M}^{-1}\mathbf{p}\,\mathrm{d}t$，动量方程为[1]：

$$\mathrm{d}\mathbf{p} = [-\nabla_{\mathbf{x}} U(\mathbf{x}) - \beta_{\mathrm{e}}^{-1}\nabla_{\mathbf{x}} \ln P_t^{\mathrm{CV}}(\mathbf{s}(\mathbf{x}))]\,\mathrm{d}t - \gamma\mathbf{p}\,\mathrm{d}t + \sqrt{2\gamma\mathbf{M}/\beta_0}\,\mathrm{d}\mathbf{W}_t$$

其中 $\mathbf{x}$ 与 $\mathbf{p}$ 分别为原子位置与动量，$\mathbf{M}$ 为质量矩阵，$U(\mathbf{x})$ 为势能，$\gamma$ 为摩擦系数，$\beta_0 = 1/(k_{\mathrm{B}} T_0)$ 为物理热浴的逆温度；$\beta_0$ 决定底层分子动力学的热涨落，$\beta_{\mathrm{e}}$ 控制所选 CV 空间中 score 驱动熵力的强度[1]。由于附加项以偏置力的形式进入动量方程，所得动力学可用既有 Langevin 积分格式（如 BAOAB 积分器）推进[1][29]。sFPT 沿所选 CV 有选择地加速系综输运，与所选 CV 空间正交的自由度不受直接的 score 偏置，仍在原有分子力与热浴下演化；由此保留了坐标空间 FPT 的核心原则，即由瞬时系综分布驱动集体演化，同时通过低维、对 CV 有选择性的输运适用于真实分子体系[1]。

### 2.2 稳态分布与自由能面压平

与上述动力学对应的非线性 Kramers 方程所描述的分布，由于附加的 score 驱动熵力，不会直接收敛到物理 Boltzmann 分布[1]。记稳态相空间分布为 $\rho_{\infty}(\mathbf{x}, \mathbf{p})$，其 CV 边缘分布为 $P_{\infty}^{\mathrm{CV}}(\mathbf{s})$，稳态解为：

$$\rho_{\infty}(\mathbf{x}, \mathbf{p}) \propto \exp\{-\beta_0[\frac{1}{2}\mathbf{p}^{\mathrm{T}}\mathbf{M}^{-1}\mathbf{p} + U(\mathbf{x})]\} \cdot [P_{\infty}^{\mathrm{CV}}(\mathbf{s}(\mathbf{x}))]^{-1/\lambda}$$

其中 $\lambda = \beta_{\mathrm{e}}/\beta_0$[1]。对该解取 CV 边缘得 $P_{\infty}^{\mathrm{CV}}(\mathbf{s}) \propto P_{\mathrm{phys}}^{\mathrm{CV}}(\mathbf{s})[P_{\infty}^{\mathrm{CV}}(\mathbf{s})]^{-1/\lambda}$，因此自洽稳态 CV 分布满足 $P_{\infty}^{\mathrm{CV}}(\mathbf{s}) \propto [P_{\mathrm{phys}}^{\mathrm{CV}}(\mathbf{s})]^{\lambda/(1+\lambda)}$[1]。作者指出，在 sFPT 的自洽条件下，采样的 CV 分布是物理平衡分布的幂变换[1]。

为建立收敛性，作者构造了非增的 Lyapunov 泛函 $L[\rho_t] = D_{\mathrm{KL}}(\rho_t\|\rho_{\infty}) + \frac{1}{\lambda}D_{\mathrm{KL}}(P_t^{\mathrm{CV}}\|P_{\infty}^{\mathrm{CV}})$，其中 $D_{\mathrm{KL}}$ 为 Kullback–Leibler 散度；其时间导数为[1]：

$$\frac{\mathrm{d}L}{\mathrm{d}t} = -\frac{\gamma}{\beta_0}\int \rho_t[\nabla_{\mathbf{p}} \ln(\rho_t/\rho_{\infty})]^{\mathrm{T}} \mathbf{M}[\nabla_{\mathbf{p}} \ln(\rho_t/\rho_{\infty})]\,\mathrm{d}\mathbf{x}\,\mathrm{d}\mathbf{p} \le 0$$

耗散仅在 $\nabla_{\mathbf{p}} \ln(\rho_t/\rho_{\infty}) = 0$ 时消失；在欠阻尼 Langevin 动力学的常规光滑性、束缚性、不可约性与遍历性假设下，对完整动力学的不变性进而要求 $\rho_t(\mathbf{x}, \mathbf{p}) = \rho_{\infty}(\mathbf{x}, \mathbf{p})$ 且 $P_t^{\mathrm{CV}}(\mathbf{s}) = P_{\infty}^{\mathrm{CV}}(\mathbf{s})$[1]。作者说明，该结果适用于以精确瞬时边缘分布 $P_t^{\mathrm{CV}}$ 计算 score 的理想化平均场动力学；有限副本实现用核估计 $\text{P̂}_t^{\mathrm{CV}}$ 替代 $P_t^{\mathrm{CV}}$，其精度还取决于副本数与核带宽，补充材料对此作了考察[1]。

作者进一步给出 sFPT 的有效自由能面 $F_{\mathrm{eff}}(\mathbf{s}) = -\beta_0^{-1} \ln P_{\infty}^{\mathrm{CV}}(\mathbf{s}) = \alpha F_{\mathrm{phys}}(\mathbf{s}) + \text{C̃}$，其中 $\alpha = \lambda/(1+\lambda)$，$\text{C̃}$ 为任意加性常数[1]。作者指出，该稳态分布与 WT-MetaD 采样的调温分布形式相同，后者的压平程度由偏置因子的倒数控制；在绝热、强耦合极限下，温度加速分子动力学（TAMD）与绝热自由能动力学（d-AFED）也在辅助温度 $T_s = T_0/\alpha$ 下给出相同的边缘分布，统一自由能动力学（UFED）则将辅助变量加热与自适应泛洪结合起来[1][30][31][32]。在 sFPT 中，这种压平由瞬时系综依赖的偏置力产生[1]。当 $\lambda$ 较小时，$\alpha = \lambda/(1+\lambda)$ 趋近于 0，采样到的 CV 分布比物理分布明显更平坦，并逐渐趋近于可达 CV 区域上的均匀分布；相应的有效自由能垒被大幅降低，使体系更容易在亚稳态盆地之间穿越，从而加速构型空间的探索[1]。

### 2.3 核密度估计与 score 力

实际计算中 $P_t^{\mathrm{CV}}(\mathbf{s})$ 未知，需要由粒子系综估计。给定 $N$ 个副本的 CV 值 $\{\mathbf{s}_i^{(t)}\}$，作者采用核密度估计（kernel density estimation, KDE）$\text{P̂}_t^{\mathrm{CV}}(\mathbf{s}) = \frac{1}{N}\sum_i K(\mathbf{s}, \mathbf{s}_i^{(t)})$，其中 $K$ 为核函数[1]。计算使用高斯核，并为每个副本分配单独的带宽 $\sigma_i$；对 $d$ 维 CV 向量 $\mathbf{s}$，以 $\mathbf{s}_i$ 为中心的核写为[1]：

$$K(\mathbf{s}, \mathbf{s}_i^{(t)}; \sigma_i^{(t)}) = [2\pi(\sigma_i^{(t)})^2]^{-d/2} \exp[-\frac{\|\mathbf{s} - \mathbf{s}_i^{(t)}\|^2}{2(\sigma_i^{(t)})^2}]$$

将这一估计代入熵力项，作用在副本 $j$ 上的 score 力为[1]：

$$\mathbf{F}_j^{\mathrm{FPT}} = -\beta_{\mathrm{e}}^{-1}\nabla_{\mathbf{x}_j} \ln \text{P̂}_t^{\mathrm{CV}}(\mathbf{s}(\mathbf{x}_j)) = -\beta_{\mathrm{e}}^{-1}(\partial\mathbf{s}_j/\partial\mathbf{x}_j)^{\mathrm{T}} \frac{\sum_i \nabla_{\mathbf{s}_j}K(\mathbf{s}_j, \mathbf{s}_i; \sigma_i)}{\sum_i K(\mathbf{s}_j, \mathbf{s}_i; \sigma_i)}$$

该熵力把体系推离 CV 分布已经高度布居的区域，鼓励在所选 CV 空间内探索，并避免体系被困在少数亚稳态盆地中[1]。

### 2.4 收敛后轨迹平均

系综分布收敛后，模拟可作为生产运行继续。每个保存的轨迹帧都提供一个由 $N$ 个副本从稳态分布采样得到的新系综；为降低相邻样本之间的时间相关性，作者根据体系每隔 100–1000 个 MD 步保存一次系综构型[1]。合并 $M$ 个收敛后帧，稳态分布估计为 $\text{P̂}_M^{\mathrm{CV}}(\mathbf{s}) = \frac{1}{NM}\sum_{m=1}^{M}\sum_{i=1}^{N} K(\mathbf{s}, \mathbf{s}_i^{(m)}; \sigma_i^{(m)})$，其中 $\mathbf{s}_i^{(m)}$ 与 $\sigma_i^{(m)}$ 分别为第 $m$ 帧中第 $i$ 个副本的 CV 值与核带宽[1]。作者指出，这种轨迹平均估计比单一系综快照构造的估计平滑得多；累积时间上分离的收敛后帧可增大有效样本量，并逐步降低重构自由能面的统计不确定度[1]。该性质使 sFPT 区别于坐标空间 FPT 等确定性粒子输运方法，也减少了获得平滑自由能面所需的副本数，并便于应用于包含大量原子的显式溶剂分子体系[1]。

### 2.5 计算设置

计算中，高斯核用于估计所选 CV 空间的瞬时系综密度及其 score；每个副本的带宽根据局部系综密度作局部自适应分配，并依据核矩阵的行和动态更新[1]。作者说明，所有测试体系使用相同的基于占据数的更新规则，其初始化、边界与更新参数见补充材料 S3.1[1]。动力学用 BAOAB Langevin 积分器推进[29]。参照的增强采样方法包括伞形采样[2]、副本交换分子动力学（replica-exchange molecular dynamics, REMD）[33]与多 walker WT-MetaD[4][20]；伞形采样数据用多态 Bennett 接受比（multistate Bennett acceptance ratio, MBAR）分析，细节见补充材料[1][34]。共享动力学参数与各体系的模拟设置见补充材料 S3.2，误差度量、时间窗与总积分量的定义见 S3.3，性能细节见 S3.4[1]。

## 3. 验证体系与结果

### 3.1 真空与显式水中的丙氨酸二肽

作者在丙氨酸二肽（alanine dipeptide）的真空与显式水体系中评估 sFPT，这是构象增强采样的标准基准[1]。主链二面角 $\phi$ 与 $\psi$ 被选为 CV，即 $\mathbf{s} = (\phi, \psi)$；为处理周期性，CV 空间中的距离使用环面距离[1]：

$$\|\mathbf{s} - \mathbf{s}_i\|_{\mathrm{T}}^2 = \|\sin(\mathbf{s}) - \sin(\mathbf{s}_i)\|^2 + \|\cos(\mathbf{s}) - \cos(\mathbf{s}_i)\|^2$$

真空体系使用 Amber ff14SB 力场[35]，显式水体系对溶质使用 ff14SB、对溶剂使用 TIP3P[36]；在主要的二肽比较中，多 walker WT-MetaD 采用与 sFPT 匹配的副本数，真空为 256、水为 320；两种方法的副本或 walker 均由一条从单一结构出发的短常规 MD 轨迹所生成的构型初始化[1]。

图 2(a,b) 比较真空自由能面：sFPT 重现了 WT-MetaD 给出的主要亚稳态盆地的位置、相对深度与形状，对 $\psi$ 作 Boltzmann 边缘化得到的一维剖面 $F(\phi)$ 也密切吻合（图 2(c)）；两者的静态估计均使用相同的 25–50 ps 区间，因此在共同的生产窗口上比较[1]。为监测两个宽构象区域的相对布居，作者计算 $\Delta G = G_{\phi>0} - G_{\phi<0} = k_{\mathrm{B}} T \ln(P_{\phi<0}/P_{\phi>0})$，其中每个概率由重构的物理分布在相应区域积分得到；独立伞形采样给出真空 $\Delta G_{\mathrm{US}} = 2.09$ kcal/mol、水中 4.38 kcal/mol[1]。图 2(d) 显示，两种方法都在较短的每副本轨迹内接近真空参照：sFPT 在约 10–20 ps 时已接近参照并保持在同一范围，WT-MetaD 的表现类似[1]。

补充材料图 S1 的真空扫描进一步考察了 $\Delta G$ 与 $F(\phi)$ 的 RMSE 随副本数的变化：在 $R = 64$ 时，两种方法都不能持续把盆地误差保持在 0.5 kcal/mol 以下；$R \ge 128$ 时，两者都在约 10–20 ps 内快速收敛到参照附近，WT-MetaD 在前 10 ps 内的瞬态变化更大，而 sFPT 在该区间的估计更平滑[1]。显式水的结果见图 2(e–h)：在两种方法各 320 个副本或 walker 时，两者都在 100–200 ps 内恢复出相似的自由能面与边缘化剖面；盆地自由能差在最初几十皮秒内接近伞形采样参照，sFPT 的估计保持在稳定均值附近，而 WT-MetaD 在更接近参照之前保留了较慢的变化[1]。

![fig2](figures/fig2.png)

**图 2｜** 副本数匹配时 sFPT 与 WT-MetaD 在真空与显式水中丙氨酸二肽上的比较。(a,b) 真空 $(\phi, \psi)$ 二维自由能面，两种方法均使用 $R = 256$ 与三次独立运行；(c) 对 $\psi$ 作 Boltzmann 边缘化得到的一维 $F(\phi)$；(a–c) 的静态自由能估计均使用 25–50 ps 生产区间，WT-MetaD 剖面由该区间的累积偏置重构；(d) 盆地自由能差 $\Delta G = k_{\mathrm{B}} T \ln[P(\phi < 0)/P(\phi > 0)]$ 随每副本生产时间的变化，sFPT 使用互不重叠的 5 ps 密度窗，WT-MetaD 使用 1 ps 检查点的累积偏置；(e–h) 显式水结果，两种方法均使用 $R = 320$；(e–g) 的静态估计使用 100–200 ps，(h) 中 sFPT 使用互不重叠的 10 ps 窗；(d,h) 中的点线为独立 US–MBAR 参照（分别为 2.09 与 4.38 kcal/mol），绿色带表示 ±0.5 kcal/mol 引导线，不构成参照置信区间；一维剖面与收敛曲线中的色带为独立运行之间的标准差；二维自由能面在赋予共同零点后对运行取平均，一维剖面则先对各次运行作边缘化再平均；模拟与偏置参数见补充材料 S3.2

### 3.2 副本数的影响

作者进一步改变水中丙氨酸二肽的 sFPT 副本数与 WT-MetaD walker 数，取 $R = 64$、128、320、512、1024，并在每个 $R$ 下对两种方法使用相同的副本数[1]。图 3 比较了 $\Delta G$ 的种子均方根误差（seed-RMS error）与 $F(\phi)$ 的均方根误差，两者都相对于同一独立伞形采样参照计算[1]。对 sFPT，熵力强度与 10 ps 密度窗保持不变；对 WT-MetaD，初始 hill 高度 $h$ 随 $R$ 增大而降低，并满足 $Rh = 1.28$ eV、沉积间隔固定，因此增加 walker 并未同时提高名义初始总 hill 沉积速率[1]。sFPT 在 $R = 64$ 时涨落最大、残余误差也更大；$R \ge 128$ 时，估计在每副本约 20 ps 内接近参照区域，随后围绕一个稳定范围涨落[1]。对 sFPT 而言，更大的系综改进了盆地布居估计，$R = 1024$ 给出最小的后期 $\Delta G$ 误差；一维自由能面 RMSE 在几百个副本之后变化较小，表明中等系综规模已能较好地描述主要自由能剖面[1]。作者提醒，仍存在的涨落（尤其是 $R = 128$ 时）应区别于每个检查点都精确吻合[1]。

作者报告，WT-MetaD 同样从更多 walker 中受益，其后期 $\Delta G$ 误差总体上随 $R$ 增大而减小；但在所有考察的 walker 数下，初始收敛阶段仍存在慢变化，即使最终误差可以小于 sFPT[1]。补充材料表 S5 列出 $\Delta G$ 的种子均方根误差与一维自由能面 RMSE 降到 1 kcal/mol 或以下、并在所展示区间内保持在该限度内的检查点：sFPT 在真空中 10 ps、水中 $R \ge 128$ 时 20 ps 内满足这两项标准，水中 $R = 64$ 的盆地误差标准则在 100 ps 达到[1]。作者还说明了 hill 高度的标度关系：在共享偏置与沉积间隔 $\tau_{\mathrm{G}}$ 下，名义初始沉积速率正比于 $Rh/\tau_{\mathrm{G}}$；固定 $h$ 并增加 $R$ 会同时改变并行样本数与偏置增长速率，快速的初始沉积可能超过被采样布居的弛豫，从而在推断的盆地权重中产生长瞬态[1]。保持 $Rh$ 固定可以在初始化阶段分离这两种效应；实际后续沉积速率还取决于调温衰减与 walker 位置；3.5 节对 Claisen 重排分别考察了副本数与 hill 高度[1]。

作者认为，上述副本数扫描表明，在这两个二维 CV 空间中，有限的、中等规模的系综已足以让 sFPT 给出稳定估计；补充材料图 S1 的真空扫描也显示，系综规模增大带来整体改善，而 sFPT 的剖面误差在 $R = 256$ 之后变化相对较小[1]。一旦主要区域被表示出来，额外副本主要提高系综估计的精度；同时，WT-MetaD 的最终误差虽可小于 sFPT，其由偏置导出的盆地权重仍可能保留瞬态变化[1]。

![fig3](figures/fig3.png)

**图 3｜** 显式水中丙氨酸二肽自由能收敛对副本数 $R$ 的依赖。各列依次为 $R = 64$、128、320、512、1024，同列两种方法使用相同的 $R$；橙色与蓝色曲线分别表示 sFPT 与 WT-MetaD。上排为 $\{N_{\mathrm{s}}^{-1}\sum_j [\Delta G_j(t) - \Delta G_{\mathrm{US}}]^2\}^{1/2}$，其中 $j$ 标记独立运行，$\phi < 0$ 与 $\phi > 0$ 划分对应的 $\Delta G_{\mathrm{US}} = 4.3843$ kcal/mol；下排为固定有限 US 分箱上 $F(\phi)$ 的空间与种子均方根误差，分箱条件为 $F_{\mathrm{US}}(\phi) \le 8$ kcal/mol，并在同一掩模上为每个估计剖面单独拟合一个加性自由能常数；sFPT 估计使用互不重叠的 10 ps 窗，先平均联合 CV 密度并转换为物理概率再作边缘化，WT-MetaD 估计使用每 1 ps 评估的累积偏置；每个 $R$ 有两次 sFPT 运行，$R \le 512$ 有三次 WT-MetaD 运行，$R = 1024$ 有两次；绿色虚线为 1 kcal/mol 误差引导线，不构成置信区间或拟合的收敛阈值；名义初始 WT-MetaD 沉积速率由 $Rh = 1.28$ eV 保持固定，熵力强度与其余参数见补充材料 S3.2；横轴为每副本生产时间，不代表墙钟时间或总模拟量

### 3.3 熵力强度的影响

为考察熵力强度对自由能估计的影响，作者在真空中的丙氨酸二肽上测试了 $\lambda = 0.02$、0.1、0.2 与 0.3，每个设置比较三次独立的 50 ps 运行，每次使用 512 个副本[1]。较小的 $\lambda$ 对应更强的偏置力与更快的探索，但在有限窗口的布居估计中带来更大的涨落；较大的 $\lambda$ 给出较弱的压平，可能减慢盆地之间的重新分布[1]。在所测试的设置中，$\lambda = 0.2$ 给出最低的后期盆地平均绝对误差[1]。作者据此指出，需要在快速探索与稳定的自由能估计之间取得平衡，并提到当 CV 不能描述所有慢运动时也存在类似平衡[1]。

### 3.4 真空中的丙氨酸四肽

作者用真空中的丙氨酸四肽（alanine tetrapeptide）考察三维 CV 空间，三个主链二面角 $\mathbf{s} = [\phi_1, \phi_2, \phi_3]$ 被选为 CV[1]。sFPT 使用 2048 个副本、$\lambda = 0.075$，WT-MetaD 使用 64 个 walker；每种方法分析三次独立运行，并另用独立的温度副本交换计算作为比较[1]。投影到 $(\phi_2, \phi_3)$ 的自由能面（图 4(a,b)）显示，两种方法的主要盆地及其相对自由能密切吻合；沿 $\phi_3$ 的边缘化剖面 $F(\phi_3)$ 与 REMD 比较（图 4(c)），sFPT 由 450–500 ps 得到的剖面重现了 10 ns WT-MetaD 与每个温度 80 ns 的 REMD 估计的主要极小与能垒，三对两两投影及相应一维剖面见补充材料图 S6，支持同样的吻合[1]。

作者还监测宏观态自由能差 $\Delta G = G_{\mathrm{B}} - G_{\mathrm{A}} = k_{\mathrm{B}} T \ln(P_{\mathrm{A}}/P_{\mathrm{B}})$，其中区域 $\mathrm{A}$ 由三个角均为负定义，区域 $\mathrm{B}$ 为其补集[1]。图 4(d) 显示，sFPT 在约 40–60 ps 内接近 REMD 参照（$\Delta G_{\mathrm{REMD}} = 0.3014$ kcal/mol），随后到 500 ps 保持稳定估计；近乎水平的曲线与各独立运行之间有限的差异表明，在三维空间中选定的盆地布居得到了稳定估计[1]。WT-MetaD 在该时间尺度上也接近参照，但其曲线表现出更大的中间变化[1]。

![fig4](figures/fig4.png)

**图 4｜** 真空中丙氨酸四肽的自由能面与布居收敛。(a,b) 分别由 2048 个副本的 sFPT 与 64 个 walker 的 WT-MetaD 投影到 $(\phi_2, \phi_3)$ 的自由能面，偏置 CV 空间为三维联合空间 $(\phi_1, \phi_2, \phi_3)$；sFPT 静态密度使用 450–500 ps，WT-MetaD 曲面由每 walker 10 ns 的偏置重构；各自归一化的物理概率在二维投影前以等权重合并三次独立运行；(c) 沿 $\phi_3$ 的一维剖面，含独立 REMD 估计（每个温度 80 ns），各剖面平移至最小值为零，色带为三次独立重构剖面的标准差；(d) $\Delta G = k_{\mathrm{B}} T \ln(P_{\mathrm{A}}/P_{\mathrm{B}})$ 随每副本生产时间（ns）的变化，区域 $\mathrm{A}$ 满足 $\phi_1 < 0$、$\phi_2 < 0$、$\phi_3 < 0$，区域 $\mathrm{B}$ 为其补集；sFPT 使用互不重叠的 20 ps 联合密度窗，WT-MetaD 在相同检查点使用三维累积偏置；曲线为三次运行的均值，色带为样本标准差；绿色虚线为独立 REMD 估计 $\Delta G_{\mathrm{REMD}} = 0.3014$ kcal/mol，绿色带为 ±0.5 kcal/mol 引导线；完整模拟设置与 REMD 协议见补充材料 S3.2

### 3.5 显式水中的 Claisen 重排

机器学习原子间势（MLIP）能在接近电子结构参考方法精度的同时大幅降低能量与力评估的成本[1][37]。由于 sFPT 只需要底层哈密顿量的力与所选 CV 的导数，它可直接与经典势、机器学习势及混合机器学习/分子力学（machine learning/molecular mechanics, ML/MM）势兼容[1]。作者把 sFPT 与 ML/MM 势结合，应用于显式水中同时涉及键断裂与键生成的 Claisen 重排；作者指出，这一结合为利用自由能面与热力学布居评估候选 ML 哈密顿量提供了途径，评估范围超出逐点能量与力误差，sFPT 生成的多样构型还可能支持后续主动学习循环，但该可能性未在文中考察[1]。

如图 5(a) 所示，断裂与生成的键长 $d_1$、$d_2$ 被选为 CV[1]。反应溶质烯丙基苯基醚（allyl phenyl ether）作为 ML 区用预训练的 MACE-MH-0 模型处理，溶剂用 TIP3P 水模型；采用减除式机械嵌入 ML/MM 方案，ML 与 MM 区之间的相互作用由经典静电与范德华项表示[1][38][39]。该反应的自由能垒超过 45 kcal/mol，是高能垒反应采样的困难测试[1]。在选择 WT-MetaD 对照之前，作者考察了 walker 数与 hill 高度（补充材料图 S7）：先固定 $Rh = 1.28$ eV 改变 $R = 64$、256、512，再固定 $R = 256$ 改变 $h = 0.00125$、0.0025、0.005、0.01 eV，沉积间隔与其他偏置参数保持不变[1]。这两组扫描都没有使反应物–产物自由能差的收敛产生清楚、持续的改善；某些设置在早期越过参照，随后又偏离，固定 $R$ 下较大的 hill 高度还造成明显的早期偏离，说明在 hill 高度不变时增加 walker 数不能理解为纯粹的并行采样收益[1]。

因此，作者为图 5 选择了较省的 64 个 walker、$h = 0.02$ eV 设置；与更大 walker 数设置相比，它在总积分量显著更少的情况下给出相当的后期精度；sFPT 计算使用 512 个副本、$\lambda = 0.025$[1]。图 5(c,d) 显示 $(d_1, d_2)$ 上相似的二维自由能景观，包括反应物与产物盆地以及连接两者的 L 形反应区域；sFPT 曲面由末段 79–83 ps 的密度窗重构，WT-MetaD 的静态曲面与剖面取自扩展参照计算，而收敛曲线使用独立重复的 walker 扫描运行[1]。沿 $\xi = d_2 - d_1$ 的独立伞形采样提供一维参照；sFPT、WT-MetaD 与伞形采样的剖面在极小位置与约 50 kcal/mol 的能垒上密切吻合（图 5(e)），作者认为这表明 sFPT 的快速布居重新分布保留了主要反应自由能景观[1]。

图 5(f) 比较 $\Delta G = k_{\mathrm{B}} T \ln(P_1/P_2)$，其中 $P_1$ 为 $\xi < 0$ 的产物布居，$P_2$ 为 $\xi > 0$ 的反应物布居[1]。sFPT 在每副本约 24 ps 后达到伞形采样的引导区间，并在随后至 80 ps 的每个 4 ps 检查点上都保持在参照的 1 kcal/mol 以内；WT-MetaD 初期越过该区间，但在所示的 400 ps 内仍有较慢的变化与残余负偏移[1]。作者认为，稳定的短窗口 sFPT 估计比单次越过参照更能表明布居的持续一致[1]。计入总积分量后这一差别仍然存在（图 5(g)）：在共同 1 fs 时间步下，所有副本的总积分步数为 $N_{\mathrm{MD}} = Rt/\Delta t$；24 ps 的 sFPT 检查点对应 512 个副本合计 $1.23\times 10^7$ 步，而完整的 400 ps WT-MetaD 轨迹需要 64 个 walker 合计 $2.56\times 10^7$ 步，且仍不能在同一引导区间内保持吻合[1]。作者指出，对共同力模型与积分器，该步数与物理力评估总次数成正比；当物理力评估是主要开销时，步数可度量总计算成本，这对使用 MLIP 等昂贵力模型的多副本模拟尤其有用[1]。作者据此认为，该反应是一个清楚的例子，表明 sFPT 同时改善了持续保持盆地布居精度所需的轨迹深度与总 MD 计算量[1]。

![fig5](figures/fig5.png)

**图 5｜** 显式水中 Claisen 重排的自由能采样。(a) 反应示意以及作为两个偏置 CV 的断键与成键距离 $d_1$、$d_2$；(b) ML 溶质与邻近水的过渡区代表构型；(c,d) sFPT 与扩展 WT-MetaD 参照的二维自由能面，sFPT 使用 512 个副本，其物理联合密度由 79–83 ps 重构，三次独立运行以等归一化概率权重合并；(e) 沿 $\xi = d_2 - d_1$ 的 Boltzmann 边缘化剖面，来自 sFPT、WT-MetaD 与独立一维伞形采样，色带为重构剖面跨运行的标准差；保留的 WT-MetaD 静态自由能面与剖面取自扩展参照数据集，与 (f,g) 中的扫描轨迹不同；(f) 盆地自由能差 $\Delta G = k_{\mathrm{B}} T \ln(P_1/P_2)$ 随每副本生产时间的变化，$P_1 = P(\xi < 0)$ 为产物布居，$P_2 = P(\xi > 0)$ 为反应物布居；橙色曲线为 512 副本 sFPT，使用互不重叠的 4 ps 联合密度窗，蓝色曲线为 64 walker WT-MetaD 的累积偏置，初始 hill 高度 $h = 0.02$ eV；两条曲线均为三次独立运行的均值与样本标准差，末尾不完整的 sFPT 窗被省略；(g) 同一收敛数据对 $N_{\mathrm{MD}} = Rt/\Delta t$（全部副本总积分步数）作图，该轴不把核计算计为额外的物理力评估；绿色虚线为 US–MBAR 参照 $\Delta G_{\mathrm{US}} = -6.31$ kcal/mol，绿色带为 ±1 kcal/mol 引导线；模型、偏置与对照选择扫描见补充材料 S3.2 与图 S7

## 4. 讨论

作者在讨论中总结，各基准表明 sFPT 能通过并行运行大量短副本轨迹获得稳定的自由能估计[1]。在副本数匹配的二肽比较中，sFPT 与 WT-MetaD 表现相近；最清楚的差别出现在 Claisen 重排中，sFPT 在每副本约 24 ps 后保持参照的盆地自由能差，而所选的 64-walker WT-MetaD 运行在 400 ps 内仍有慢偏差[1]。计入总积分步数后这一差别仍然保留，作者据此认为在该体系中 sFPT 相对于所选 WT-MetaD 运行显示出更高的采样效率[1]。作者还报告了水中丙氨酸二肽与 Claisen 重排的实测吞吐量（补充材料 S3.4）；两种方法都用 PyTorch 实现，未做大量性能优化[1]。对使用昂贵 MLIP 或显式溶剂力评估的多副本模拟，总力评估次数可作为总计算成本的有用量度，较低的积分量因而也对应较低的计算成本[1]。

在三维四肽体系中，sFPT 在约 50 ps 内给出稳定的宏观态估计；作者认为，这一结果支持将瞬时 CV 输运推广到二维以上，也反映了 sFPT 的采样效率[1]。作者指出，sFPT 表现背后的可能原因可通过它与粒子变分输运、自适应偏置及 OPES 的联系理解（补充材料 S2）：sFPT 产生的平衡 CV 分布与 OPES 常用的调温目标属于同一幂律族，但两者构造压平分布的方式不同，OPES 从沿轨迹累积的概率估计构建依赖历史的偏置，sFPT 则从同时演化的副本系综计算瞬时 score[1]。

作者也说明了 sFPT 的若干限制[1]。与 WT-MetaD、OPES 等基于 CV 的增强采样方法一样，sFPT 的表现强烈依赖于 CV 的选择，其收敛最终可能受限于未明确纳入输运子空间的其他自由度的内在弛豫[1]。把 sFPT 推广到高维 CV 空间也仍有困难：核密度估计随维数升高而变得更难，可靠的带宽选择相应更困难；更高维的输运空间通常需要更多副本来维持足够覆盖并准确估计 score[1]。瞬时成对核计算对 $R$ 个副本、$d$ 个 CV 的标度为 $O(R^2 d)$，物理力评估另有近似线性的副本成本；完整成对核矩阵还需要 $O(R^2)$ 存储[1]。作者指出，提高 CV 维度会同时增加采样需求与系综表示的成本[1]。

对于 chignolin、环肽、抗体环区与金属表面催化反应等体系，作者提出一种可能策略：先用常规模拟或探索性增强采样方法生成的初步轨迹学习相关慢模式的紧凑表示，再把 sFPT 用于学习到的低维空间，以获得更快、更稳定的收敛[1]。作者认为，sFPT 与元动力学可以构成互补流程：元动力学或相关增强采样方法帮助生成多样训练构型并识别相关过渡坐标，sFPT 随后加速系综输运并改善自由能估计的收敛[1]。

另一可能方向是把 sFPT 与选择性集成回火采样（selective integrated tempering sampling, SITS）或溶质副本交换（replica-exchange solute tempering, REST）方法结合[40][41]：sFPT 主要加速所选 CV 子空间内的输运，这些温度方法可促进正交的溶质与溶剂自由度弛豫；当构象转变与慢溶剂重组或集体环境涨落强耦合时，这种混合方法可能特别有用[1]。作者还提出，sFPT 对多样构型的快速探索可便于与 MLIP 高效结合：它提供了从自由能与统计角度评估 MLIP 的快速途径，把评估从微观单点能量与力误差扩展到热力学布居及其他系综观测量；sFPT 还能为微调基础原子间势模型或构建主动学习数据集提供结构多样、热力学相关的构型，因为基于核的熵力会抑制副本在已充分采样区域过度集中[1]。

## 5. 结论

作者总结，该工作提出了基于系综的增强采样方法 sFPT，它利用瞬时副本分布在选定的 CV 子空间中加速采样[1]。不断演化的 CV 分布的 score 由系综估计，并作为熵力映射到原子坐标，进入欠阻尼 Langevin 动力学；这一构造在保留完整系统随机分子动力学的同时，直接促进沿所选 CV 的概率输运[1]。作者导出了 sFPT 的自洽稳态分布，表明它是物理 CV 分布的幂变换，有效自由能面按 $\alpha = \lambda/(1+\lambda)$ 缩放，因此参数 $\lambda$ 直接控制压平程度；作者又用非增 Lyapunov 泛函建立了收敛性[1]。系综分布收敛后，sFPT 与其他随机采样方法一样继续产生随机轨迹，因此时间上分离的收敛后帧可被累积，以增大有效样本量并降低重构自由能面的不确定度[1]。

在所考察的体系中，sFPT 重现了由伞形采样、REMD 与扩展 WT-MetaD 得到的参照自由能景观[1]。副本数匹配的二肽测试显示，中等系综已能给出准确的剖面，更大的系综改善盆地布居估计；三维四肽计算中，主要投影与参照一致，宏观态自由能差在测试的生产区间内保持稳定；对于能垒约 50 kcal/mol 的 Claisen 重排，sFPT 以明显更短的每副本轨迹和更少的总积分步数，给出与所选 WT-MetaD 对照相比持续一致的布居[1]。作者指出，其实际核心在于有效利用大量短的耦合轨迹；当物理力评估主导计算时，降低的总积分量也意味着计算成本的降低[1]。作者认为，这些结果把瞬时系综密度输运确立为基于轨迹历史的增强采样的实用补充；当前限制主要与核密度估计、带宽选择、副本需求及高维 CV 识别有关，而结合学习得到的低维 CV、正交自由度的温度化与机器学习原子间势，为走向更复杂的生物分子与反应体系提供了可能路径[1]。

## 6. 数据与代码可用性

源代码见 https://github.com/SunZichen-2004/fp_transformer_torch，复现结果所需的模拟数据与协议见 https://github.com/SunZichen-2004/sFPT-paper[1]。

## 参考资料

[1] Sun Z, Yu X, Gao Y Q, Zhang J. Subspace Fokker–Planck Transformer: An Ensemble-Based Framework for Accelerated Free-Energy Sampling. Journal of Chemical Theory and Computation, 2026. https://doi.org/10.1021/acs.jctc.6c01814. PMID: 43240923.

[2] Torrie G M, Valleau J P. Nonphysical sampling distributions in Monte Carlo free-energy estimation: Umbrella sampling. Journal of Computational Physics, 1977, 23(2): 187–199. https://doi.org/10.1016/0021-9991(77)90121-8

[3] Laio A, Parrinello M. Escaping free-energy minima. Proceedings of the National Academy of Sciences, 2002, 99(20): 12562–12566. https://doi.org/10.1073/pnas.202427399

[4] Barducci A, Bussi G, Parrinello M. Well-Tempered Metadynamics: A Smoothly Converging and Tunable Free-Energy Method. Physical Review Letters, 2008, 100(2): 020603. https://doi.org/10.1103/PhysRevLett.100.020603

[5] Darve E, Pohorille A. Calculating free energies using average force. The Journal of Chemical Physics, 2001, 115(20): 9169–9183. https://doi.org/10.1063/1.1410978

[6] Valsson O, Parrinello M. Variational Approach to Enhanced Sampling and Free Energy Calculations. Physical Review Letters, 2014, 113(9): 090601. https://doi.org/10.1103/PhysRevLett.113.090601

[7] Invernizzi M, Parrinello M. Rethinking Metadynamics: From Bias Potentials to Probability Distributions. The Journal of Physical Chemistry Letters, 2020, 11(7): 2731–2736. https://doi.org/10.1021/acs.jpclett.0c00497

[8] Yang Y I, Shao Q, Zhang J, Yang L, Gao Y Q. Enhanced sampling in molecular dynamics. The Journal of Chemical Physics, 2019, 151(7): 070902. https://doi.org/10.1063/1.5109531

[9] Pérez-Hernández G, Paul F, Giorgino T, De Fabritiis G, Noé F. Identification of slow molecular order parameters for Markov model construction. The Journal of Chemical Physics, 2013, 139(1): 015102. https://doi.org/10.1063/1.4811489

[10] Tiwary P, Berne B J. Spectral gap optimization of order parameters for sampling complex molecular systems. Proceedings of the National Academy of Sciences, 2016, 113(11): 2839–2844. https://doi.org/10.1073/pnas.1600917113

[11] Mardt A, Pasquali L, Wu H, Noé F. VAMPnets for deep learning of molecular kinetics. Nature Communications, 2018, 9(1): 5. https://doi.org/10.1038/s41467-017-02388-1

[12] Bonati L, Rizzi V, Parrinello M. Data-Driven Collective Variables for Enhanced Sampling. The Journal of Physical Chemistry Letters, 2020, 11(8): 2998–3004. https://doi.org/10.1021/acs.jpclett.0c00535

[13] Bonati L, Piccini G, Parrinello M. Deep learning the slow modes for rare events sampling. Proceedings of the National Academy of Sciences, 2021, 118(44): e2113533118. https://doi.org/10.1073/pnas.2113533118

[14] Ribeiro J M L, Bravo P, Wang Y, Tiwary P. Reweighted autoencoded variational Bayes for enhanced sampling (RAVE). The Journal of Chemical Physics, 2018, 149(7): 072301. https://doi.org/10.1063/1.5025487

[15] Bonati L, Zhang Y-Y, Parrinello M. Neural networks-based variationally enhanced sampling. Proceedings of the National Academy of Sciences, 2019, 116(36): 17641–17647. https://doi.org/10.1073/pnas.1907975116

[16] Zhang L, Wang H, E W. Reinforced dynamics for enhanced sampling in large atomic and molecular systems. The Journal of Chemical Physics, 2018, 148(12): 124113. https://doi.org/10.1063/1.5019675

[17] Wang D, Wang Y, Chang J, Zhang L, Wang H, E W. Efficient sampling of high-dimensional free energy landscapes using adaptive reinforced dynamics. Nature Computational Science, 2022, 2(1): 20–29. https://doi.org/10.1038/s43588-021-00173-1

[18] Zubieta Rico P F, Pérez-Lemus G R, de Pablo J J. Efficient sampling of free energy landscapes with functions in Sobolev spaces. The Journal of Chemical Physics, 2025, 162(8): 084109. https://doi.org/10.1063/5.0221263

[19] Nagel D, Bereau T. Fokker–Planck Score Learning: Efficient Free-Energy Estimation under Periodic Boundary Conditions. The Journal of Physical Chemistry B, 2025, 129(45): 11780–11790. https://doi.org/10.1021/acs.jpcb.5c04579

[20] Raiteri P, Laio A, Gervasio F L, Micheletti C, Parrinello M. Efficient Reconstruction of Complex Free Energy Landscapes by Multiple Walkers Metadynamics. The Journal of Physical Chemistry B, 2006, 110(8): 3533–3539. https://doi.org/10.1021/jp054359r

[21] Dickson B M, Legoll F, Lelièvre T, Stoltz G, Fleurat-Lessard P. Free Energy Calculations: An Efficient Adaptive Biasing Potential Method. The Journal of Physical Chemistry B, 2010, 114(17): 5823–5830. https://doi.org/10.1021/jp100926h

[22] Malevanets A, Wodak S J. Multiple Replica Repulsion Technique for Efficient Conformational Sampling of Biological Systems. Biophysical Journal, 2011, 101(4): 951–960. https://doi.org/10.1016/j.bpj.2011.06.043

[23] Šućur Z, Spiwok V. Sampling Enhancement and Free Energy Prediction by the Flying Gaussian Method. Journal of Chemical Theory and Computation, 2016, 12(9): 4644–4650. https://doi.org/10.1021/acs.jctc.6b00551

[24] Lelièvre T, Rousset M, Stoltz G. Computation of free energy profiles with parallel adaptive dynamics. The Journal of Chemical Physics, 2007, 126(13): 134111. https://doi.org/10.1063/1.2711185

[25] Jordan R, Kinderlehrer D, Otto F. The Variational Formulation of the Fokker–Planck Equation. SIAM Journal on Mathematical Analysis, 1998, 29(1): 1–17. https://doi.org/10.1137/S0036141096303359

[26] Liu Q, Wang D. Stein Variational Gradient Descent: A General Purpose Bayesian Inference Algorithm. In: Advances in Neural Information Processing Systems (NeurIPS), 2016. https://arxiv.org/abs/1608.04471

[27] Liu Q. Stein Variational Gradient Descent as Gradient Flow. In: Advances in Neural Information Processing Systems (NeurIPS), 2017. https://arxiv.org/abs/1704.07520

[28] Carrillo J A, Craig K, Patacchini F S. A blob method for diffusion. Calculus of Variations and Partial Differential Equations, 2019, 58(2): 53. https://doi.org/10.1007/s00526-019-1486-3

[29] Leimkuhler B, Matthews C. Robust and efficient configurational molecular sampling via Langevin dynamics. The Journal of Chemical Physics, 2013, 138(17): 174102. https://doi.org/10.1063/1.4802990

[30] Maragliano L, Vanden-Eijnden E. A temperature accelerated method for sampling free energy and determining reaction pathways in rare events simulations. Chemical Physics Letters, 2006, 426(1–3): 168–175. https://doi.org/10.1016/j.cplett.2006.05.062

[31] Abrams J B, Tuckerman M E. Efficient and Direct Generation of Multidimensional Free Energy Surfaces via Adiabatic Dynamics without Coordinate Transformations. The Journal of Physical Chemistry B, 2008, 112(49): 15742–15757. https://doi.org/10.1021/jp805039u

[32] Chen M, Cuendet M A, Tuckerman M E. Heating and flooding: A unified approach for rapid generation of free energy surfaces. The Journal of Chemical Physics, 2012, 137(2): 024102. https://doi.org/10.1063/1.4733389

[33] Sugita Y, Okamoto Y. Replica-exchange molecular dynamics method for protein folding. Chemical Physics Letters, 1999, 314(1–2): 141–151. https://doi.org/10.1016/S0009-2614(99)01123-9

[34] Shirts M R, Chodera J D. Statistically optimal analysis of samples from multiple equilibrium states. The Journal of Chemical Physics, 2008, 129(12): 124105. https://doi.org/10.1063/1.2978177

[35] Maier J A, Martinez C, Kasavajhala K, Wickstrom L, Hauser K E, Simmerling C. ff14SB: Improving the Accuracy of Protein Side Chain and Backbone Parameters from ff99SB. Journal of Chemical Theory and Computation, 2015, 11(8): 3696–3713. https://doi.org/10.1021/acs.jctc.5b00255

[36] Jorgensen W L, Chandrasekhar J, Madura J D, Impey R W, Klein M L. Comparison of simple potential functions for simulating liquid water. The Journal of Chemical Physics, 1983, 79(2): 926–935. https://doi.org/10.1063/1.445869

[37] Batatia I, Kovács D P, Simm G N C, Ortner C, Csányi G. MACE: Higher Order Equivariant Message Passing Neural Networks for Fast and Accurate Force Fields. In: Advances in Neural Information Processing Systems (NeurIPS), 2022: 11423–11436. https://doi.org/10.52202/068431-0830

[38] Warshel A, Levitt M. Theoretical studies of enzymic reactions: Dielectric, electrostatic and steric stabilization of the carbonium ion in the reaction of lysozyme. Journal of Molecular Biology, 1976, 103(2): 227–249. https://doi.org/10.1016/0022-2836(76)90311-9

[39] Svensson M, Humbel S, Froese R D J, Matsubara T, Sieber S, Morokuma K. ONIOM: A Multilayered Integrated MO + MM Method for Geometry Optimizations and Single Point Energy Predictions. A Test for Diels−Alder Reactions and Pt(P(t-Bu)₃)₂ + H₂ Oxidative Addition. The Journal of Physical Chemistry, 1996, 100(50): 19357–19363. https://doi.org/10.1021/jp962071j

[40] Yang L, Gao Y Q. A selective integrated tempering method. The Journal of Chemical Physics, 2009, 131(21): 214109. https://doi.org/10.1063/1.3266563

[41] Liu P, Kim B, Friesner R A, Berne B J. Replica exchange with solute tempering: A method for sampling biological systems in explicit water. Proceedings of the National Academy of Sciences, 2005, 102(39): 13749–13754. https://doi.org/10.1073/pnas.0506346102

## Others

祝好~