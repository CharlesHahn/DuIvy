# arXiv | UHFM：跨化学空间的通用哈密顿流映射分子动力学

**题目**：跨化学空间的通用哈密顿流映射分子动力学（*Molecular Dynamics with Universal Hamiltonian Flow Maps Across Chemical Space*）
**平台**：arXiv 预印本，arXiv:2612.45361v1
**发表时间**：2026 年 12 月 28 日（提交）
**作者信息**：第一作者 Winfried Ripken（柏林工业大学；BIFOLD Berlin），与 Michael Plainer、Gregor Lied 为共同第一作者；通讯作者 Frank Noé（柏林自由大学；Microsoft Research AI4Science；Rice University；franknoe@microsoft.com）、Klaus-Robert Müller（柏林工业大学；BIFOLD Berlin；Google Research；Korea University；MPI for Informatics；klaus-robert.mueller@tu-berlin.de）、Stefan Chmiela（柏林工业大学；BIFOLD Berlin；stefan@chmiela.com）
**arXiv**：2612.45361（v1，2026-12-28；尚未经同行评审）

## 摘要

机器学习力场（MLFF）已大幅降低预测量子力学作用力的成本，但分子动力学仍受限于必须按顺序执行的飞秒级积分步。研究表明，训练通用 MLFF 所用的同一批静态数据集也足以训练可迁移的大时间步分子传播器，无需生成参考轨迹。该方法结合瞬时力匹配与跨积分时间步的时间自洽性，学习通用哈密顿流映射（UHFM）。经近 400 万个静态结构及其基于量子力学计算的力标签训练后，单个 UHFM 无需逐体系微调，即可泛化到不同分子体系、不同构象以及连续范围内的积分时间步。使用 25 fs 的时间步时，该模型给出的构象布居和跃迁统计都与常规 MLFF 模拟的结果十分接近；在含 192,000 个原子的体系中，其吞吐量达到一种当前领先 MLFF 的 27 倍。同一 UHFM 模型还能捕捉包括蛋白—配体解离在内的复杂生物分子过程。通过改变时间步，模拟可以自动加快在亚稳态内的推进，并放慢推进以更细致地解析所关注的分子事件。因此，利用 UHFM 可以学习可迁移的有限时间动力学。该方法为加速长时间尺度分子模拟提供了一条可扩展的途径。

分子动力学（MD）能够揭示原子运动如何产生分子结构、动力学与功能，但其可及的时间尺度受限于模拟需要分辨的飞秒级过程与所关注的微秒至秒级过程之间高达十五个数量级的差距[1]。机器学习力场（MLFF）显著降低了单步力计算的成本，但顺序积分的步数仍是独立瓶颈[1]。UHFM（universal Hamiltonian flow map）把可迁移学习从瞬时力预测扩展到有限时间的动力学演化：它以静态构象与瞬时力标签为训练数据，学习可在连续时间步范围内进行大幅推进的传播器[1]。该工作以 arXiv 预印本（arXiv:2612.45361）形式发布，尚未经同行评审。

## 1. 引言：从更快的力到更大的时间步

常规 MD 以飞秒级时间步积分运动方程以分辨最快的分子振动，而构象转变、配体结合与蛋白质折叠等过程可发生在微秒至秒级，两者相差最多十五个数量级；跨越这一尺度需要准确且高效的大量顺序积分步[1]。MLFF 以接近从头算的精度替代昂贵的量子化学力计算，把力的计算成本大幅降低，但并未消除对飞秒级时间分辨率的需求，顺序积分的步数仍是独立计算限制[1]。一类方法预测多次常规积分的累计效果，在一次更新中推进较长时间；确定性传播器近似哈密顿动力学，可与标准热浴结合，区别于直接建模跃迁概率或采样热力学平衡分布的概率方法[1]。

多数基于机器学习的传播器从成对的时间有序状态学习有限时间演化，把生成小时间步轨迹的计算负担转移到训练数据生成，限制了化学覆盖；现有工作常局限于单个体系，扩展到从头算质量时覆盖范围有限（如仅 80 个化合物），用预训练 MLFF 生成参考轨迹则带来教师偏置与可观计算成本（原文举例指出，仅 10,000 个起始结构就需 20,000 GPU 小时）[1]。UHFM 的做法是在哈密顿流映射的表述上[2]引入无轨迹目标，把瞬时力匹配与跨时间步自蒸馏结合；力匹配把无穷小演化锚定到哈密顿方程，自蒸馏利用动力学的时间复合性，使一次大步推进与两次小步推进的结果一致，从而让模型为有限时间传播提供自身监督[1]。

数据与范围方面，UHFM 使用近四百万个量子力学标注的分子构型（SO3LR 数据集）[3]训练单一模型，使其跨化学空间、构象空间与积分时间步泛化[1]。在 40 个分子（7 个化学类别，其中 28 个未出现在训练集中）上建立化学可迁移性；使用 50 倍大的积分时间步时，构象布居与跃迁统计的平均偏差仍小于两个常规 MLFF 之间的差异；在 192,000 原子的水体系上相对通用 MLFF 获得 27 倍吞吐；连续时间步条件使模拟可快进亚稳态并放慢解析单个质子转移与构象转变[1]。UHFM 还可与温度副本交换[4]等增强采样技术结合，并展示了对封端 Ala₁₅ 螺旋形成、蛋白—配体解离与显式溶剂中分子输运的迁移能力[1]。

![fig1](figures/fig1.png)

**图 1｜** 通用哈密顿流映射及其能力。(a) 单个 UHFM 在 SO3LR 数据集的去相关分子构型与瞬时力标签上训练，无需逐体系微调即可应用于未见体系。(b) 常规积分在力评估与小积分步之间交替；UHFM 在一次前向传播中跨较大时间间隔 $\Delta t$ 推进位置与动量；$\Delta t = 0$ 处的力匹配锚定瞬时动力学，$\Delta t > 0$ 处的自洽性要求一次更新与两次更短更新一致，使训练不需要时间配对状态；额外的时间反演损失鼓励模型在动量反向后回溯每一步。(c) 时间步是运行时输入，可超过经典积分限制，并可在模拟中保持固定或变化；自适应推进在亚稳态内使用大步、在跃迁附近使用小步。

## 2. 方法：通用哈密顿流映射

UHFM 在给定原子位置 $\mathbf{r}_t$、动量 $\mathbf{p}_t$ 与任意时间步 $\Delta t \in (0, \Delta t_{\mathrm{max}}]$ 时，在一次前向传播中预测 $\begin{aligned}&(\mathbf{r}_{t+\Delta t}, \mathbf{p}_{t+\Delta t}) = (\mathbf{r}_t, \mathbf{p}_t) \\ &\quad + \Delta t \cdot F_{\theta}(\mathbf{r}_t, \mathbf{p}_t, \Delta t)\end{aligned}$，其中神经网络 $F_{\theta}$ 预测在 $\Delta t$ 区间内平均的速度与力；由于 $\Delta t$ 是连续输入，同一模型可在不超过 $\Delta t_{\mathrm{max}}$ 的任意时间步使用，既可为高吞吐采样固定时间步，也可沿轨迹变化时间步；在 Langevin 模拟中，UHFM 替换分裂积分器的确定性传播步骤[1]。

训练只需标准从头算 MLFF 数据集中的静态构象 $\mathbf{r}$ 与瞬时力标签 $\mathbf{f}$，动量 $\mathbf{p}$ 从跨温度的 Maxwell–Boltzmann 分布采样，$\Delta t$ 与子步 $s$ 不依赖任何参考轨迹[1]。总损失包含三项：切线匹配项使 $F_{\theta}(\mathbf{r}, \mathbf{p}, 0)$ 匹配 $\mathbf{p}/\mathbf{m}$ 与 $\mathbf{f}$，等价于在 $\Delta t = 0$ 处嵌入直接力 MLFF；自洽项惩罚一次长度 $\Delta t$ 的更新与两次连续更短更新（长度 $s$ 与 $\Delta t - s$）之间的差异，其中第二项使用 stop-gradient；时间反演一致性（TRC）把两次短步预测的终点（stop-gradient）作为起点、反向动量后要求一次长度为 $\Delta t$ 的更新回到初始状态（动量反向），利用哈密顿动力学的时间可逆性约束系统性误差[1]。TRC 仅对 $0 < \Delta t \le 20$ fs 应用，且只对返回步反向传播；总损失为 $L = \lambda_{\mathrm{TM}} L_{\mathrm{TM}} + \lambda_{\mathrm{SD}} (L_{\mathrm{SD}} + L_{\mathrm{TRC}})$，其中 $\lambda_{\mathrm{TM}} = 0.75$、$\lambda_{\mathrm{SD}} = 0.25$[1]。与 TrajCast 等现有学习传播器相比，UHFM 的目标不依赖时间配对状态[1][5]。

训练数据使用 SO3LR 数据集，共 3,856,645 个 PBE0+MBD 量子力学结构，覆盖蛋白片段、小有机分子与非共价复合物[1][3]。训练中温度 $T$ 从截断于 $T \ge 0$ 的 $\mathrm{N}(500\,\mathrm{K}, (150\,\mathrm{K})^2)$ 采样；一致性目标中的 $\Delta t = \tau \cdot \Delta t_{\mathrm{max}}$，$\tau$ 从 $(2/3)\cdot\mathrm{B}(1,2) + (1/3)\cdot\mathrm{U}(0,1)$ 的混合分布采样，以覆盖全部 $(0, \Delta t_{\mathrm{max}}]$ 并偏向较小时间步；第一个子步 $s = \eta\Delta t$，$\eta \sim \mathrm{U}(0.3, 0.7)$；前 10% 训练步内把最大时间步从 1 fs 几何增长到 $\Delta t_{\mathrm{max}} = 25$ fs[1]。

模型架构采用 Point Edge Transformer（PET）[6]；每个原子的初始特征包含原子种类、动量与电荷嵌入；成对特征编码相对位移向量与距离；局部相互作用在 4.5 Å 径向截断内计算；三个消息传递层，每层含两个局部 transformer 层与八个注意力头；节点与边特征维度分别为 1024 与 256；归一化时间步 $\Delta t/\Delta t_{\mathrm{max}}$ 用固定高斯随机 Fourier 特征嵌入，经两层 MLP 后加到每个原子的初始特征；两个独立输出头分别预测时间平均相空间速度的速度与力分量；相对位置保证平移不变性，训练时对位置、动量与力标签施加相同随机旋转以鼓励近似旋转等变，推理时也可每步随机旋转输入、评估后再旋转回来以平均旋转等变性的小违背[1]。

训练采用批大小至多每 GPU 128 个图，训练 400 个 epoch（约 157 万梯度步），在 8 块 NVIDIA H200 上共 36 小时；优化器为 Adam（$\beta_1 = 0.9$、$\beta_2 = 0.95$），前 1% 步线性预热学习率从 $10^{-6}$ 到 $10^{-4}$，随后余弦衰减到 $10^{-8}$，全局梯度范数裁剪为 15[1]。推理时通过迭代应用 rollout 步 $\Phi_{\theta}(\mathbf{r}_t, \mathbf{p}_t, \Delta t)$ 进行恒能（NVE）模拟，时间步通常取 $\Delta t_{\mathrm{max}}$，也可取更小或自适应时间步以解析跃迁路径或反应事件；UHFM 还可与热浴、压浴通过对称分裂格式结合，把一步 UHFM 放在两半步热浴更新之间；本文主要使用 Langevin 热浴进行恒温（NVT）模拟，热浴特征时间为 100 fs（Ac-Ala₁₅-NMe 为 500 fs），采用 OBABO 分裂格式；可选地在推理时施加轻量过滤器以保持总线性动量守恒与质心匀速运动，避免飞冰立方不稳定性[1]。

## 3. 结果：化学与构象迁移

以在同一数据上以相同 PET 架构训练的力场（PET FF）为主要参考，同时比较原始 SO3LR MLFF[3]；在 40 个中性闭壳层有机分子（七个在 SO3LR 数据集中充分代表的化学类别）上不做逐体系微调地应用 UHFM；其中 28 个分子按精确分子图匹配不在训练集中（图 2 展示的五个分子全部属于留出集），因此主要检验对新化学环境组合的迁移[1]。每个分子、每种方法运行五个 2 ns 的 OBABO Langevin 动力学副本，温度 500 K，热浴阻尼 100 fs；两个力场使用 0.5 fs 固定时间步的速度 Verlet 积分；UHFM 时间步在模拟中从 1 到 25 fs 变化；全部 40 个分子在所有测试时间步上都通过数值稳定性与重原子键检查[1]。

即使一个 UHFM 步替代 50 个力场步，投影自由能面仍与 PET FF 接近；用两个分子坐标联合分布的 Jensen–Shannon 散度（JSD）量化一致性，平均 JSD 随时间步变化很小；在 25 fs 时，UHFM 与 PET FF 的平均 JSD 为 0.0188 bits，更接近重复 PET FF 模拟之间的差异（0.0136 bits），而非 PET FF 与 SO3LR 之间的差异（0.0333 bits）；仅在 28 个留出分子上比较时为 0.0171 bits[1]。

为评估盆地间跃迁是否在正确的时间尺度上发生，对 35 个具有多盆地的分子，计算相隔 lag $\tau$ 的两帧处于不同盆地的概率；在 0.3–300 ps 的 lag 范围内，25 fs 时 UHFM 与 PET FF 的平均绝对差为 2.48 个百分点，重复 PET FF 模拟之间为 1.52，PET FF 与 SO3LR 之间为 3.41；虽然差异在最大的两个时间步、尤其是短 lag 处增大，但在所有测试时间步上仍小于两个常规力场之间的差异[1]。为考察单步推进单个原子的精度，每个分子用 0.5 fs 速度 Verlet 与 FHI-aims[7] 的 DFT 力生成三条 25 fs 微正则参考轨迹；从每个初始状态，UHFM 一步预测各经过时间 $\Delta t$ 的位置，两个力场则用 0.5 fs 步覆盖同一区间；到 25 fs 时，UHFM 相对 DFT 的平均位置误差为 7.95 mÅ，是 PET FF（2.37 mÅ）的三倍多，但低于 SO3LR（9.56 mÅ）[1]。对图 2 中的五个留出分子，每 25 fs 采样的归一化质量加权振动谱在 0–600 cm⁻¹ 范围内捕捉到 PET FF 谱的主要特征；但每 25 fs 采样限制了最高可分辨波数，C–H 伸缩等快振动在两种谱中都可能出现在较低频率，因此谱的一致不能证明 UHFM 在真实频率上复现快振动；从共同初始状态以更短间隔查询同一 UHFM 时，预测的 C–H 键长在两个振动周期内紧密跟随 DFT 参考，说明连续时间步条件允许按所关注运动选择时间分辨率[1]。

![fig2](figures/fig2.png)

**图 2｜** UHFM 在有机分子上的迁移性。(a) 五个留出分子的投影自由能面，比较 PET FF（0.5 fs）与 UHFM（25 fs）。(b) 投影分布之间的 Jensen–Shannon 散度（JSD）。(c) 0.3–300 ps lag 上盆地切换概率的平均绝对误差（百分点，pp）；(b,c) 中灰线为 PET FF 与 SO3LR 及同种子重跑的比较。(d) 一步长度 $\Delta t$ 的 UHFM 或连续 0.5 fs 力场步之后相对 DFT 的笛卡尔 RMSD；带为标准误差，分子数为 (b,d) 40 个、(c) 35 个。(e) 每 25 fs 采样的质量加权振动谱（上）与从共同初始状态出发的单步 C–H 键预测（下）。

## 4. 结果：自适应控制时间分辨率

大步可减少模型评估次数，但所关注的事件（如化学反应与构象转变）相对于在亚稳态中度过的时间通常很短；已有学习传播器在固定时间步网格上训练，而 UHFM 允许时间步自由变化，可对单个跃迁使用任意细的时间分辨率，同时对其余模拟部分快进[1]。在丙二醛质子转移中，质子可在两个氧原子之间停留数百飞秒，转移本身仅需几十飞秒；用 $\delta = d(\mathrm{O}_1\mathrm{H}) - d(\mathrm{O}_2\mathrm{H})$ 跟踪质子；质子结合在任一氧上时取 10 fs 步；当两个 O–H 距离接近（$|\delta| < 0.4$ Å 或 $\delta$ 改变符号）时切换为 0.5 fs 步以解析转移；当 $|\delta| > 0.6$ Å 且在细分辨率下已过至少 15 fs 后回到大步[1]。在 300 K 的五条 2 ns 轨迹中，仅 6.7% 的模拟时间需要细分辨率，模型评估次数相对固定 0.5 fs 积分减少 8.8 倍；大步内的跨越只能在事后检测，在 1,533 次观测到的质子转移中，有 1,390 次 $\delta = 0$ 的每次跨越都发生在细分辨率下；扩大细步区域可解析更多转移，但需要更多模型评估[1]。

对乙酰氨基酚在 $(\varphi,\psi)$ 平面的四个极小值之间选择时间步：盆地内取 25 fs 步，距最近极小值超过 0.8 rad 时切换为 0.5 fs 步，进入任一极小值 0.65 rad 范围内后恢复大步；为估计自由能面，无论积分时间步如何，轨迹都按 25 fs 的均匀间隔采样；回到盆地时选择第一个大步覆盖到下一个网格点的剩余时间，再恢复完整 25 fs 步，从而既保留单个过渡路径的细时间分辨率，又不在自由能估计中过度代表某些区域[1]。在 500 K 的三条 3 ns 轨迹中，只有 30% 的模拟时间处于细分辨率，却把 95% 的模型评估用在这些区域；同一批模拟同时得到自由能面与数百条完全在 0.5 fs 下解析的过渡路径，模型评估次数相对 $\Delta t = 0.5$ fs 减少 3.2 倍[1]。

![fig3](figures/fig3.png)

**图 3｜** 以自适应时间步解析分子跃迁。(a) 丙二醛中的质子转移：UHFM 在束缚阱中取 10 fs 步，在转移附近切换为 0.5 fs 步；每个标记代表一个积分步，虚线为两个 O–H 距离差 $\delta$ 的切换阈值。(b) 300 K 下 $(\delta, d_{\mathrm{OO}})$ 平面中已解析质子转移的分布（左）与三条单独转移路径（右）；虚线为用 SO3LR 经微动弹性带（NEB）方法得到的 0 K 最小能量路径。(c) 对乙酰氨基酚在 $(\varphi,\psi)$ 中的自由能面（每 25 fs 采样）与同一模拟中在 0.5 fs 下解析的四条过渡路径；时间线说明一个 17.5 fs 步如何使轨迹回到均匀 25 fs 采样网格（黑方块）；自适应时间步相对均匀 0.5 fs 积分把模型评估次数分别减少 8.8 倍（丙二醛）与 3.2 倍（对乙酰氨基酚）。

## 5. 结果：与温度副本交换结合

在真空中模拟丙氨酸二肽，八个温度从 300 到 700 K 几何分布，使用同一 UHFM、25 fs 时间步与 Langevin 热浴；每 30 步（0.75 ps）在相邻温度之间提议交换，使用 SO3LR 评估的势能[1][3]。相邻温度的势能分布重叠充分，提议交换的接受率为 64%[1]。300 K 下丙氨酸二肽多数时间处于少数紧密相连的构象，一个较少访问的盆地（$0.3 < \varphi < 2.0$ rad）被自由能垒分隔；比较六条有/无交换的独立模拟，分析前 25 ns、丢弃初始 2.5 ns burn-in；在 300 K，无交换的六条模拟均未访问该稀有盆地，六条 REMD 模拟均访问；更高温度下即使无交换该盆地也变得更易访问，但其估计布居在不同独立模拟间通常变化更大[1][4]。

![fig4](figures/fig4.png)

**图 4｜** 大步推进与温度副本交换的结合。(a) 温度副本交换示意：彩色线追踪两个构型通过接受的交换在温度间移动；相邻温度的交替对每隔 30 个 UHFM 步（0.75 ps）提议一次交换。(b) 丙氨酸二肽在 300 到 700 K 八个温度下的势能分布，相邻分布的重叠有利于交换；插图为骨架二面角 $\varphi$ 与 $\psi$。(c) 300 K 下 $(\varphi,\psi)$ 平面的自由能面，无副本交换（左）与有副本交换（右）；两者均使用 25 fs 的 UHFM，白色区域未被访问，6 个并行副本漏掉了低概率模态。(d) 轴向盆地布居随温度的变化，含/不含副本交换；阴影区域为一个均值标准误；对 (c,d) 分析 2.5 到 25 ns 区间、每种条件六次独立重复。

## 6. 结果：封端 Ala₁₅ 的螺旋形成

折叠为 α-螺旋需要连续残基主链扭转角的协同变化；模拟气相中封端 Ala₁₅（Ac-Ala₁₅-NMe，162 个原子）的折叠，使用与前述实验相同的预训练 UHFM，不做肽特异性微调或显式长程相互作用；从完全伸展结构出发，在 300 K 下用 Langevin 热浴与 25 fs 时间步模拟 1 ns，仅需 40,000 个积分步，而三个参考 MLFF 在 0.5 fs 下需 200 万步[1]。与 SO3LR[3]、MACE-OFF24(M)[8] 与 PET FF 观察到的折叠动力学一致，UHFM 以“波浪形”中间态折叠为螺旋形态，并在 α-螺旋与 3₁₀-螺旋之间振荡，所用时间步为三个参考模拟的 50 倍；但四个方法的具体折叠时间与振荡次数均不同；SO3LR 观察到比其他三个纯局部模型更多的 α 与 3₁₀ 螺旋间振荡，原文将其归因于显式长程相互作用，并把把长程相互作用整合进 UHFM 作为未来方向[1]。

![fig5](figures/fig5.png)

**图 5｜** 封端 Ala₁₅（Ac-Ala₁₅-NMe）在 300 K 气相中的折叠。每条轨迹 1 ns 中处于转角、无规卷曲、α-螺旋与 3₁₀-螺旋的残基比例，比较 SO3LR、MACE-OFF24(M)、0.5 fs 的 PET FF 与 25 fs 的 UHFM；下方为示例结构；二级结构用 STRIDE 算法[9]分配。

## 7. 结果：显式溶剂中的大体系

在 300 K、密度 1.004 g/cm³ 下模拟含 1,536 到 192,000 个原子的周期性液态水盒子，与 OpenMM[10] 中的经典力场 AMBER14SB[11]/TIP3P[12] 以及两个 MLFF（MACE-OFF23(S)[8] 与 SO3LR[3]）比较，全部计时在单块 NVIDIA H200 GPU 上完成；UHFM 每步墙钟时间随原子数近似线性增长，且把时间步从 0.5 fs 增至 25 fs 时几乎不变；因此 50 倍的时间步提升直接转化为 50 倍的轨迹吞吐；最大水盒中，UHFM 每步成本约为 SO3LR 的 1.9 倍，但每一步推进 50 倍远，达到 2.72 ns/day，约为 0.5 fs 下 SO3LR 吞吐的 27 倍；经典力场仍明显更快，最大水盒达到 252 ns/day[1]。

显式溶剂中的蛋白方面，模拟结合二甲亚砜（DMSO）的 FKBP12，体系含 8,844 个水分子、共 28,206 个原子；DMSO 与 FKBP12 结合较弱，实验测得的解离常数为 20 mM，此前无偏 MD 曾在纳秒尺度观察到自发解离；从结合复合物出发，在 310 K、15 fs 时间步下运行两条 25 ns 模拟，单块 H200 上吞吐为 10.3 ns/day；两条轨迹中原始配体原子分别在 2.8 与 20.75 ns 后离开结合口袋并在剩余模拟中保持在外，均观察到完整 DMSO 配体的解离，与此前 MD 模拟一致[1]。

分子腔中的水输运方面，β-环糊精由七个葡萄糖单元组成环形，中央腔体允许水分子通过；在 300 K 下模拟该分子与 1,056 个水分子（共 3,315 个原子）；四条 100 ns 轨迹各包含 400 万个 25 fs 的连续 UHFM 步；四条轨迹共观察到 1,183 次水分子穿过中央腔体的完整通道（仅统计水分子保留两个氢且环满足几何完整性判据的通道）；腔体平均容纳 4.2 个水分子，与先前 MD 模拟报道的 4.6 接近；水分子穿过腔体时平均氢键数从进入前的 3.45 降至腔体中平面的 2.75，离开后恢复到 3.44，与受限水的氢键减少一致[1]。

![fig6](figures/fig6.png)

**图 6｜** 显式溶剂中大分子体系的扩展性。(a) 周期水盒每积分步的墙钟时间（左）与轨迹吞吐（右），水盒含 1,536 到 192,000 个原子，在单块 NVIDIA H200 GPU 上测试；UHFM 时间步从 0.5 增至 25 fs 时吞吐增加 50 倍而每步计算成本几乎不变；插图为最小水盒。(b) 两个独立模拟中原始二甲亚砜（DMSO）原子从 FKBP12 结合口袋中的分离；快照沿蓝色高亮轨迹，圆圈标出对应时间；水平虚线为 15 Å 距离阈值，超过该阈值即认为配体解离。

## 8. 作者的讨论：方法边界与后续方向

作者指出，本工作的核心认识是：物理动力学的可迁移模型可以在没有时间有序训练数据的情况下学习；其做法借鉴生成建模中的一致性学习，即让模型学会用一次较大步长替代一系列小去噪步，但这里的目标不是复现目标分布，而是捕捉物理时间上的系统演化[1]。作者认为，该学习原则不局限于分子模拟，时间复合性是自治动力系统的一般性质，原则上其他物理系统的可迁移传播器也可从瞬时动力学信息学习[1]。

关于训练目标，自洽性与时间可逆性目标没有显式保证能量守恒与辛结构；作者提出补充显式的能量守恒与辛性保证、引入显式长程相互作用以及更多样化的训练数据，可能进一步改善长期稳定性并扩展 UHFM 在更复杂环境中的适用范围[1]。关于适用范围，文中化学可迁移性测试集中在训练数据中充分代表的七个化学类别；气相 Ala₁₅ 折叠中四个方法的折叠时间与振荡次数存在差异；作者把显式长程相互作用的整合列为未来工作方向[1]。作者认为，通用 MLFF 把量子化学进展带到跨化学空间的分子模拟，UHFM 把这种可迁移性延伸到可研究的更长时间尺度，并在复杂生物分子过程中展示了能力；通过结合化学可迁移性与时间可扩展性，框架把现有量子力学数据集的用途从预测瞬时相互作用扩展到理解决定分子性质与功能的累积动力学[1]。

## 参考资料

[1] Ripken W, Plainer M, Lied G, Frank J T, Eissler M, Unke O T, Noé F, Müller K R, Chmiela S. Molecular Dynamics with Universal Hamiltonian Flow Maps Across Chemical Space. arXiv:2612.45361, 2026. https://arxiv.org/abs/2612.45361

[2] Ripken W, Plainer M, Lied G, Frank J T, Unke O T, Chmiela S, Noé F, Müller K R. Learning Hamiltonian Flow Maps: Mean Flow Consistency for Large-Timestep Molecular Dynamics. In: Proceedings of the 43rd International Conference on Machine Learning (ICML), 2026. https://arxiv.org/abs/2601.22123

[3] Kabylda A, Frank J T, Suárez-Dou S, et al. Molecular simulations with a pretrained neural network and universal pairwise force fields. Journal of the American Chemical Society, 2025, 147(37): 33723-33734. https://doi.org/10.1021/jacs.5c09558

[4] Sugita Y, Okamoto Y. Replica-exchange molecular dynamics method for protein folding. Chemical Physics Letters, 1999, 314(1-2): 141-151. https://doi.org/10.1016/S0009-2614(99)01123-9

[5] Thiemann F L, Reschützegger T, Esposito M, et al. Force-free molecular dynamics through autoregressive equivariant networks. Nature Machine Intelligence, 2026, 8(5): 764-776. https://doi.org/10.1038/s42256-026-01227-7

[6] Pozdnyakov S, Ceriotti M. Smooth, exact rotational symmetrization for deep learning on point clouds. In: Advances in Neural Information Processing Systems 36 (NeurIPS), 2023. https://arxiv.org/abs/2305.19302

[7] Blum V, Gehrke R, Hanke F, et al. Ab initio molecular simulations with numeric atom-centered orbitals. Computer Physics Communications, 2009, 180(11): 2175-2196. https://doi.org/10.1016/j.cpc.2009.06.022

[8] Kovács D P, Moore J H, Browning N J, et al. MACE-OFF: Short-range transferable machine learning force fields for organic molecules. Journal of the American Chemical Society, 2025, 147(21): 17598-17611. https://doi.org/10.1021/jacs.4c07099

[9] Heinig M, Frishman D. STRIDE: a web server for secondary structure assignment from known atomic coordinates of proteins. Nucleic Acids Research, 2004, 32(Web Server issue): W500-W502. https://doi.org/10.1093/nar/gkh429

[10] Eastman P, Swails J, Chodera J D, et al. OpenMM 7: Rapid development of high performance algorithms for molecular dynamics. PLOS Computational Biology, 2017, 13(7): e1005659. https://doi.org/10.1371/journal.pcbi.1005659

[11] Maier J A, Martinez C, Kasavajhala K, et al. ff14SB: Improving the accuracy of protein side chain and backbone parameters from ff99SB. Journal of Chemical Theory and Computation, 2015, 11(8): 3696-3713. https://doi.org/10.1021/acs.jctc.5b00255

[12] Jorgensen W L, Chandrasekhar J, Madura J D, Impey R W, Klein M L. Comparison of simple potential functions for simulating liquid water. The Journal of Chemical Physics, 1983, 79(2): 926-935. https://doi.org/10.1063/1.445869

## Others

祝好~