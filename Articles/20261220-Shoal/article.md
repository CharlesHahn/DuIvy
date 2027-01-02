# arXiv | Shoal：在单块 GPU 上每秒对接数百个配体

**题目**：《Shoal：在单块 GPU 上每秒对接数百个配体》（*Shoal: Hundreds of docked ligands per second on a single GPU*）
**平台**：arXiv 预印本（q-bio.BM），arXiv:2612.07960v1，28 页，11 幅图，13 张表
**发表时间**：2026 年 12 月 4 日提交并公布（PDF 内日期为 2026 年 12 月 7 日）
**第一作者**：AkshatKumar Nigam（原文未标注其单位）
**通讯作者**：AkshatKumar Nigam（akshatkumarnigam@gmail.com）、Christoph Gorgulla（Center of Excellence for Data Driven Discovery, Department of Structural Biology, St. Jude Children's Research Hospital, Memphis, Tennessee 38105, USA；christoph.gorgulla@stjude.org）
**DOI**：10.48550/arXiv.2612.07960
**arXiv 编号**：arXiv:2612.07960v1
**代码**：https://github.com/QuantumAI4Bio/Shoal（GNU GPL v2；发布版本 v0.1.2）

## 摘要

分子对接预测小分子如何与蛋白质结合，有助于确定哪些化合物应优先进入实验测试。在超大规模虚拟筛选中，需要对数十亿个化合物重复执行这一计算，因而计算时间和成本成为主要制约因素。图形处理器（GPU）加速提高了对接吞吐量，但维持大量搜索并行运行所需的显存可能限制硬件的有效利用。作者介绍了 Shoal，这是一个具有 OpenCL 和 CUDA 后端的 Python 对接引擎，能在较低的显存占用下快速探索位姿。协作的 GPU 线程使用基于梯度的自适应优化器精修每个候选位姿，默认使用 Vina 打分函数。具有潜力且几何上彼此不同的位姿作为后续搜索轮次的种子；可复用的受体相互作用网格和较小的活跃配体批次可限制显存用量。

作者报告，在 102 个 DUD-E 靶点上，Shoal 的平均早期富集与 Uni-Dock detailed 相近，在 CASF-2016 和 Astex 上的首位位姿恢复表现也与其相当。在另外的筛选基准测试中，采用针对吞吐量优化的配置时，Shoal 在三种 GPU 型号上每秒处理的配体数为 Uni-Dock fast 的 5.3–10.1 倍；Uni-Dock fast 是所测设置中最快的基线。在单块 NVIDIA RTX 4090 上，Shoal 的 CUDA 后端达到了每秒处理 463 个配体的吞吐量。Shoal 还可通过联合优化配体位姿和所选受体侧链来支持柔性对接；在所测试的 Abl1 和 CDK2 体系中，当受体柔性较高时，其 Vina 打分的优化效果优于 QuickVina。作者据此指出，协调搜索与 GPU 执行可以减少对接所需的计算资源，从而有可能在固定的计算预算下筛选更大的化合物库并探索更多受体构象。

## 1. 引言：超大规模虚拟筛选中的对接计算

分子对接通过预测小分子如何结合到蛋白质的结合位点，帮助为实验测试优先选择化合物[1]。原文指出，可购买与易合成化合物库的增长把基于结构的虚拟筛选从数百万个化合物扩展到数十亿个[1]；超大规模筛选已发现具有新化学骨架且经实验确认的配体[2]，基于合成子的 V-SYNTHES 进一步扩展了可探索的化学空间[3]，VirtualFlow 则使大型对接任务能够分布到计算集群上执行[4]。原文同时指出，超大规模虚拟筛选（ultralarge virtual screening, ULVS）在云基础设施上仍带来可观的成本；在保持位姿预测与筛选性能的前提下降低每次对接计算所需的工作量，可以大幅减少筛选所需资源[1]。

对每个化合物，对接引擎需要在结合位点内探索配体的位置、取向与构象，再精修候选位姿以提高其相互作用打分。AutoDock Vina 将这种探索与基于 Broyden–Fletcher–Goldfarb–Shanno（BFGS）方法的局域精修结合[5][6]。BFGS 利用打分对位姿变化的梯度估计局部曲率，无需显式计算二阶导数；由于局域精修在整个搜索中反复进行，它可以占对接运行时间的相当比例。QuickVina 保留 BFGS 局域精修，同时利用已评估构象的信息判断哪些候选位姿值得精修[7][8]。

图形处理器（graphics processing unit, GPU）对接引擎通过同时运行大量搜索来加速这些计算：Vina-GPU 并行化位姿搜索[9]，Uni-Dock 将并行搜索与按可用 GPU 显存决定大小的配体批次结合[10]。保持大量搜索同时进行需要为配体坐标、中间计算与优化器状态分配显存；完整 BFGS 矩阵的曲率近似存储随位姿变量数二次增长，有限内存 BFGS（limited-memory BFGS, L-BFGS）通过保留有限的更新历史，使存储需求在历史长度固定时随变量数线性增长[11]。Vina-GPU 2.1 降低了 BFGS 精修成本并改进受体网格缓存[12]，Vina-CUDA 优化了 GPU 执行与显存访问[13]，AutoDock-GPU 将每个位姿内的工作分配给协作线程，并把种群搜索与自适应梯度精修结合[14]。

当受体柔性纳入考虑时，搜索努力与计算成本之间的平衡更为困难。允许部分侧链运动可以容纳刚性受体排除的结合位姿，同时引入需要与配体一起探索的额外扭转角；AutoDockFR 与 GWOVina 显式处理这种配体—受体联合搜索[15][16]，VirtualFlow 也集成了 GWOVina 以在分布式 CPU 集群上进行柔性受体筛选[4]。在此背景下，原文提出 Shoal，一个具有 OpenCL 与 CUDA 后端的 Python 对接引擎：它为每个配体维护候选位姿种群，把每个位姿的精修分配到协作的 GPU 线程上，使用受 Adam 优化器[17]启发的自适应梯度优化器更新位姿，并以低打分且几何上不同的位姿为后续搜索种群提供种子；可复用的受体相互作用网格与小规模活跃配体批次用于限制 GPU 显存，相同框架通过把所选受体侧链与配体联合优化来支持柔性对接，同时保持受体主链固定[1]。

## 2. Shoal 对接引擎

Shoal 为每个配体搜索一组候选位姿，并由协作的 GPU 线程沿各自的精修轨迹推进每个位姿。与经典粒子群优化（particle swarm optimization, PSO）不同，Shoal 的受 Adam 启发的优化器只依据每个位姿自身的局部打分梯度更新该位姿，并在轮次之间由低打分且几何上不同的位姿播种下一轮（图 1B）[18][1]。引擎复用按配体原子类型构建的相互作用网格，并只保留有界批次的活跃配体；--scoring 默认使用 Vina，原文报告的全部 Shoal 实验均采用该打分函数[1]。

![fig1](figures/fig1.png)

**图 1｜** Shoal 将种群搜索与协作式 GPU 精修结合。(A) Shoal 在 GPU 上构建受体相互作用网格，并在不同配体批次之间复用；面板展示使用私有网格的工作进程的图构建过程。(B) GPU 在受体网格上精修初始的 --starts 个位姿；从精修后的种群出发，Shoal 默认运行三轮重播种与精修，每轮选择低打分且几何上不同的父代，再构建并精修由保留父代、扰动副本与新随机位姿组成的种群；选出的位姿在 GPU 上经过最终精修，随后由 CPU 聚类与排序。(C) 一个 32 线程的 GPU 工作组精修一个配体批次中的每个候选位姿；线程合并原子级贡献以计算精修能量 $E$ 及其对平移、旋转与扭转角的梯度 $\mathbf{g}$；对每个位姿变量，受 Adam 启发的优化器跟踪其梯度分量的滑动平均 $m$ 与平方分量的滑动平均 $v$，两者都更重视近期步；工作流展示固定精修、Vina 打分与刚性受体。

一次对接会话从受体、配体与围绕结合位点的三维搜索盒开始。PDBQT 输入给出原子坐标、打分原子类型与配体可旋转键。CPU 将搜索盒附近区域划分为空间瓦片，并为每个瓦片找出邻近的受体原子；GPU 据此按需为每种所需的配体原子类型构建一个网格，每个网格点存储受体与该类型原子在该位置的相互作用能。网格编码 Vina 的打分项，并在构建后保留在 GPU 上，供后续位姿种群与配体批次复用（图 1A）[1]。对每个配体，CPU 采样 --starts 个初始位姿（默认 2,048 个；每配体伪随机流由 --seed 初始化，默认 42）。精修时 GPU 在网格点之间做三线性插值，估计每个原子的受体相互作用能及其随原子移动的变化。搜索目标把网格能量、配体内部相互作用以及配体原子位于网格边界外的二次惩罚相加，并偏好取值更低的位姿[1]。

精修一个位姿需要反复计算上述目标及其梯度。Shoal 为每个位姿分配一个 32 线程的 GPU 工作组（图 1C）：线程并行计算原子坐标与相互作用项，汇总各自贡献后更新位姿变量；在 NVIDIA GPU 上，32 个线程构成一个线程束（warp）。每个工作组使用受 Adam 启发的优化器：对每个位姿变量，优化器维护梯度分量的一阶滑动平均 $m$ 与梯度平方的滑动平均 $v$，两者都更重视近期步，更新时用 $m$ 确定方向、用 $v$ 缩放幅度；每个位姿变量只需两个值，使优化器存储随变量数线性增长。在固定精修中，每个候选在每个基于网格的阶段获得 --steps 次更新（默认 60 次），工作组返回其访问过的最佳位姿；2,048 starts 的重对接配置与 DUD-E 基准采用每阶段 120 步[1]。

第一次精修阶段为 --rounds 个额外循环（默认 3 个，图 1B）提供候选。每个循环开始时，Shoal 保留至多 --finalists 个低打分位姿作为父代（默认 48 个），并以配体对应重原子均方根偏差（root-mean-square deviation, RMSD）的 1.6 Å 阈值保持父代在几何上不同；CPU 有放回地抽样父代以生成扰动副本，并加入少量新的随机位姿；对这些位姿与保留的父代进行网格精修。网格搜索后，Shoal 以 1.25 Å 分离阈值选出最终精修候选，每个候选获得 --refine-steps 次更新（默认 54 次）；GPU 直接施加完整的 Vina 碰撞与搜索盒惩罚，CPU 再以 1.0 Å 阈值聚类并按打分写出至多 --num-modes 个位姿（默认 9 个）[1]。

在柔性对接中，每个位姿除配体的位置、取向与扭转角外，还包括所选受体侧链的扭转角。用户提供固定受体（--receptor）与柔性残基（--flex）的互补 PDBQT 文件，主链与侧链锚点保持固定。Shoal 在初始位姿中混合已提供与新采样的侧链构象，并在后续轮次中连同配体变量一起扰动继承的侧链角。由于网格描述受体的固定部分，侧链移动时网格仍可复用；GPU 直接计算柔性侧链与配体或固定受体之间的接触，以及柔性残基内部与彼此之间随距离变化的相互作用，所得梯度引导配体与受体变量的联合更新。配体输入限制为至多 128 个原子与 32 个扭转角；柔性受体对接时，GPU 可容纳配体与柔性残基合计至多 256 个原子与 96 个扭转角[1]。

在筛选配体库时，Shoal 将配体分组为批次，以共享 GPU 启动开销并复用同一受体网格（图 1C）。对每个批次，Shoal 选择能容纳其最大原子数与扭转角数的最小内核，使较小配体的批次可在每个工作组使用更少显存。--batch 设置一个工作进程批次中的最大配体数，Shoal 可在需要时进一步拆分批次以适配估计的设备显存预算。多个工作进程共享一块 GPU 时，命令行接口把配体库划分给各进程，使每个配体只进入一个工作进程；每个进程维护自己的 GPU 上下文、命令队列与搜索缓冲，兼容硬件上的 OpenCL 工作进程可共享受体图。--workers 默认把并发进程数上限设为 7；GPU 处理下一批次时，CPU 线程写出上一批次的位姿[1]。

分阶段精修（--staged）先让每个候选用约四分之一的 --steps 预算在受体网格上做短程精修，再把剩余步数分配给大约一半的候选；对大型种群，这种策略使用的梯度更新次数约为固定精修的八分之五。自动分阶段（--auto-stage）根据搜索步数、初始位姿数与有效首批次大小选择固定或分阶段精修；原文称这些阈值是经验选择的[1]。

## 3. 位姿恢复与早期富集的比较

在 102 个配对的 DUD-E 靶点库上[19]，Shoal 的 top 1% 平均富集因子（enrichment factor, EF）为 8.10，Uni-Dock detailed 为 7.97，平均配对差为 +0.13（95% bootstrap 区间 −0.09 至 0.33）；top 20% 的平均 EF 为 2.30 与 2.23，配对差为 +0.06（95% 区间 +0.03 至 +0.10，图 2A）[1]。富集因子用于比较排名靠前子集中已知结合物所占比例与完整库中的该比例。原文把结果概括为 Shoal 的平均早期富集与 Uni-Dock detailed 相近：top 1% 的区间跨过 0，top 20% 的区间为正。作者还指出，诱饵构建会影响测得的富集，因此这些指标在配对 DUD-E 库的语境下解读；每个靶点对均值贡献相同，区间来自 10,000 次配对靶点 bootstrap 重采样[1]。

位姿预测通过在 CASF-2016 核心集[20]与 Astex Diverse Set[21]中把每个晶体配体重新对接进各自受体来评估。在 2,048 starts 与 120 步下，Shoal 以首位、2 Å 内对称校正重原子 RMSD 恢复晶体位姿的比率与 Uni-Dock detailed 以及穷举度（exhaustiveness，$E$）10 的 QuickVina 2.1 相近：CASF-2016 上 Shoal 为 66.4%，Uni-Dock detailed 为 67.3%，QuickVina 为 66.2%；Astex 上分别为 66.3%、67.5% 与 67.5%（图 2B）[1]。

原文同时指出，Uni-Dock detailed 与 QuickVina 在更多 Astex 试验的 top-3 中找到近天然位姿；在推荐的 8,000 lanes 下，Windows 版 Vina-GPU 2.2 在 CASF-2016 与 Astex 的首位恢复率分别为 16.2% 与 17.6%。把 Shoal 的 starts 增至 2,048 以上收益有限，因此 DUD-E 筛选采用 2,048 starts[1]。

按原文报告的中位耗时，Shoal 相对 Uni-Dock detailed 使 CASF-2016 上每个配体的墙钟时间减少 30%，在 Astex 上减少 37%；在配对计时子集中，单 CPU 线程上穷举度 10 的 QuickVina 在这两项基准上的耗时分别约为 Shoal 的 21 倍与 24 倍（图 10 与附录 D 表 V）[1]。

![fig2](figures/fig2.png)

**图 2｜** 早期富集与晶体位姿恢复。(A) Shoal 与 Uni-Dock detailed 在 DUD-E 各排名前 1% 与前 20% 的富集因子逐靶点差值（Shoal 减 Uni-Dock detailed）；每个点代表 102 个靶点之一，菱形为未加权均值，须线为配对 95% bootstrap 区间。(B) 首位位姿与实验位姿对称校正重原子 RMSD 在 2 Å 内的试验百分比；分析包括 852 次 CASF-2016 试验与 255 次 Astex 试验（每个复合物三个种子），没有可用位姿的试验计为失败；Shoal 使用每轮 120 步与固定精修；$E$ 表示穷举度，Uni-Dock fast 使用 20 个搜索步，balanced 与 detailed 预设使用 40 个，Vina-GPU 2.2 使用 8,000 lanes 与启发式搜索深度，QuickVina2-GPU 使用其默认值。

## 4. 不同 GPU 上的筛选时间与显存

在配对的 DUD-E 筛选中，Shoal 在 L4 上（81 个靶点）每秒处理的已准备配体数是 Uni-Dock detailed 的 6.38 倍，在 RTX 4090 上（21 个靶点）为 7.93 倍；每个比较在同一 GPU 与同一靶点队列内对墙钟时间求和（附录 C 表 III）。按队列平均，Shoal 与 Uni-Dock detailed 在 L4 上分别为 38.4 与 6.0 ligands/s，在 RTX 4090 上分别为 85.7 与 10.8 ligands/s。原文指出，合并两个队列的比值为 6.56，但该合并值描述的是该基准中特定的靶点与 GPU 组合[1]。

为比较硬件与搜索努力对同一工作负载的影响，作者在 T4、L4 与 A100 上用准备好的 ZINC250k 随机配体集[22]筛选人 β-II 类胰蛋白酶（human β-II tryptase，PDB 2BM2；蛋白质数据库，Protein Data Bank），覆盖五种 Shoal 设置与四种 Uni-Dock 设置；每次计时测量在单块 GPU 上使用一个被测引擎实例。原文报告，对每种被测 Uni-Dock 设置，同一 GPU 上至少有一种 Shoal 设置耗时更少且中位 Vina 打分更低（同一实现重打分；图 3B）；作者认为这表明 Shoal 的搜索与精修在该工作负载上能更有效地优化 Vina 打分函数[1]。

在 512 starts 与 60 步下，Shoal 在三种 GPU 上每秒处理的配体数是 Uni-Dock fast 的 2.7–6.0 倍，并把中位打分降低约 0.22 kcal/mol；把预算提高到 2,048 starts 与 120 步进一步降低中位打分，同时每秒处理的配体数仍高于 Uni-Dock fast。在 120 步下把 starts 从 2,048 提高到 8,192，大约使对接时间增至三倍，并改善了 62% 匹配配体的打分，但中位打分的改变有限。自动分阶段在 60 步时选择固定精修，在 120 步时选择分阶段精修（附录 E）[1]。

显存方面，Shoal 在批次上限为 32 个配体、所测各设置下峰值 GPU 显存低于 0.6 GiB 的条件下达到图 3A 的吞吐。Uni-Dock 使用按可用显存决定批次大小的默认策略，其峰值 GPU 显存在所测设备与搜索设置上为 8.6 至 26.9 GiB（图 3C）。附录 F 用单实例吞吐投影云端计算成本（表 VII）[1]。

![fig3](figures/fig3.png)

**图 3｜** 不同搜索设置下的筛选吞吐、Vina 打分与 GPU 显存。两种引擎在 T4、L4 与 A100 上对 2BM2 筛选准备好的 ZINC250k 库；每次计时运行在单块 GPU 上使用一个 Shoal 或 Uni-Dock 实例。(A) 各搜索设置下每秒处理的配体数。(B) 整个库的总对接时间与中位 Vina 打分；两种引擎的 top 位姿用同一 Vina 实现重打分，并在每种配置下均有可用位姿的配体上计算中位数；点标注给出 Shoal 的 starts/steps 与 Uni-Dock 的 exhaustiveness/steps。(C) A 中筛选运行的峰值总 GPU 显存（MiB）；设备容量以 GB 标出。

## 5. 单 GPU 上的并发工作进程调度

单个 Shoal 实例较低的峰值显存为在同一块 NVIDIA GeForce RTX 4090 上运行多个工作进程留下了空间。作者在两个搜索预算下改变工作进程数与批次上限，在 280 次计时运行中对相同的 10,000 个配体进行筛选（图 4；附录 A）。使用 1 个工作进程与批次上限 32 时，GPU 平均利用率在较轻预算下为 34%，在较深预算下为 41%，峰值显存分别为 0.42 与 0.43 GiB。7 个工作进程与批次上限 16 在较轻预算下给出最高吞吐，在较深预算下与最高吞吐相差不超过 1.5%；该扫描中相对 1 个工作进程、批次上限 32 的加速为 2.03 倍与 1.46 倍（图 4A）。GPU 平均利用率升至 96% 与 98%，两个预算下的峰值显存均约为 2.6 GiB[1]。

在每个预算的三对后续运行中，作者比较了 7 个工作进程、批次上限 16 与 1 个工作进程、批次上限 32：较轻预算下配对加速的中位数为 1.40 倍（范围 1.39–2.62），较深预算下为 1.78 倍（范围 1.78–1.85）。7 个独立工作进程可以在对接不同配体的同时读取同一份受体图分配，并维护各自的搜索缓冲；与私有图布局相比，共享图在 Windows RTX 4090 与 Linux L4、两个预算下每对运行节省 120–270 MiB 峰值设备显存，吞吐中位数的变化不超过 2.3%（表 X）。兼容 NVIDIA GPU 的 OpenCL 后端在 Windows 与 Linux 上默认启用图共享。原文还测试了晚期打分改善能否指导额外搜索努力的分配，结果对位姿恢复或早期富集几乎没有显示收益（附录 H 表 XI）[1]。

![fig4](figures/fig4.png)

**图 4｜** 单块 RTX 4090 上的工作进程数与批次上限。每次运行在 2BM2 上筛选相同的 10,000 个准备好的 ZINC250k 配体，每个配体分配给一个 Shoal 工作进程。(A) 加速比，为每种配置两次运行中位墙钟时间之比，以每个搜索预算下 1 个工作进程、批次上限 32 为基线。(B) 峰值总 GPU 显存（GiB）。(C) 平均 GPU 利用率（%）；显存与利用率取两次运行的中位数。轮廓标出在两个预算下共同选定的配置：7 个工作进程，每个工作进程每批最多 16 个配体。

## 6. 受体柔性增加时的位姿优化

小分子有时需要邻近的蛋白质侧链先移动才能进入结合口袋。在柔性对接中，所选受体残基被允许在程序搜索配体结合位姿时移动；可动键增加了需要搜索的角度组合。原文提到，在 p38α 交叉对接中，允许所选残基运动改善了位姿恢复，而把搜索开放到更多受体运动在某些模型中降低了精度[23][1]。Shoal 在 GPU 上联合打分并精修配体与周围侧链；用于刚性受体筛选的 Uni-Dock 1.2.0 在 GPU 模式下支持至多一个柔性受体扭转角。为考察更大的可动残基集合，作者在 RTX 4090 上运行 Shoal，并与 CPU 上的 QuickVina 2.1 在两个激酶 Abl1 与 CDK2 上比较[1]。

Abl1 实验使用两套人类 Abl1 受体制备物，分别最接近 6XR7 非活性态-1 核磁共振（nuclear magnetic resonance, NMR）系综中的模型 12 与模型 1[24]，并把同一测试配体对接进两套制备物；该测试配体有十个活性扭转角；作者另把伊马替尼重对接进小鼠 Abl1 晶体结构（1IEP），逐步增加可动残基。最大残基集分别包含 11、13 与 20 个残基，对应 32、40 与 46 个侧链扭转角；两种引擎的首位位姿由同一 Vina 实现重打分[1]。

在最大柔性下，穷举度 30 的 QuickVina 在三个案例中的打分都差于其刚性受体结果（图 5A–C）。在固定模式下以 8,192 starts 与 240 步运行，Shoal 在两个 6XR7 测试案例中的打分优于其刚性受体结果；伊马替尼的分数比刚性受体配对中位数升高 0.69 kcal/mol，但在最大残基集下，Shoal 在三个案例的全部 15 对配对运行中打分优于 QuickVina，差值中位数为 1.76 kcal/mol。在刚性受体下，两种引擎在五次运行中都把与晶体位姿相距 2 Å 内的位姿排在第一；在 13 与 20 个可动残基下，Shoal 分别在五次运行中的三次与一次恢复该位姿，QuickVina 均未恢复[1]。

在更大的配体集合上，作者把 AutoDockFR 基准中的 52 个配体[15]对接进无配体的 CDK2（PDB 4EK3），允许 0、4、10 或 12 个残基移动；12 残基设置引入 27 个侧链扭转角。在 32,768 starts 下，Shoal 的中位 Vina 打分在每个测试柔性水平上都更有利，从刚性受体的 −8.35 kcal/mol 变为 12 个可动残基时的 −10.02 kcal/mol（图 5D）。柔性从 10 个残基增至 12 个残基时，中位打分进一步改善 0.15 kcal/mol，而 top-10 中存在 2 Å 内位姿的配体数从 52 个中的 27 个降至 20 个（图 5E）。穷举度 30 的 QuickVina 在 4 个可动残基时给出最有利的中位打分；其 top-10 恢复数在 10 到 12 个残基之间从 52 个中的 12 个降至 4 个。在 12 个残基下，Shoal 有 4 个首位位姿、QuickVina 没有首位位姿位于实验位姿 2 Å 内[1]。

Abl1 基准还测试了增加搜索预算对打分与运行时间的影响。在最大柔性下，调优后的 32,768 starts 搜索在全部九组留出比较中降低了相对 8,192 starts 固定搜索的 Vina 打分，配对中位数为 0.43 kcal/mol；进一步增加预算使运行时间约为原来的 2.6 倍，并在 60 对运行中的 29 对中给出更低打分；在该预算下，Shoal 只在受体固定时恢复了伊马替尼晶体位姿。在最大残基集下，三个 Abl1 案例的中位对接时间在 Shoal 8,192 starts 时为 1.48–3.88 s，在穷举度 30 的 QuickVina 时为 278–453 s（图 5F）；对 12 个可动残基的 CDK2，Shoal 在 8,192 与 32,768 starts 下的中位时间分别为 1.30 与 9.75 s，QuickVina 在穷举度 30 下为 92.88 s[1]。作者在结论中指出，CDK2 的结果显示搜索可以在近天然位姿恢复下降的同时找到 Vina 打分更有利的位姿，因此作者把实验位姿恢复视为与对接打分并列的指标[1]。

![fig5](figures/fig5.png)

**图 5｜** Abl1 与 CDK2 中随受体柔性增加的对接。(A–C) 每个 Abl1 案例五个 seed 下首位位姿的中位 Vina 打分；两种引擎的位姿用同一 Vina 实现重打分，分数越低越有利。A 与 B 使用同一个柔性测试配体，C 为伊马替尼重对接；A、B、C 的最大残基集分别增加 32、40、46 个侧链扭转角。(D, E) 52 个配体对接进无配体的 CDK2（4EK3），每个条件一个 seed；D 为首位位姿的中位 Vina 打分，E 为 top-10 中存在与实验位姿对称校正重原子 RMSD 在 2 Å 内位姿的配体百分比。(F) A–C 最大残基集下每次对接的中位墙钟时间；Shoal 在 RTX 4090 上运行，QuickVina 2.1 每个任务用一个 CPU 线程；须线为五次运行的四分位距。两条线性时间轴跳过 15–25 s。设置给出 Shoal 的 starts/steps 与 QuickVina 2.1 的 exhaustiveness $E$。

## 7. 七种 GPU 对接引擎的筛选吞吐与打分比较

作者把相同的 10,000 个准备好的 ZINC 配体随机样本对接进 KRAS G12V（9YMQ）、人 β-II 类胰蛋白酶（2BM2）与小鼠 c-Abl 激酶结构域（1IEP），在 T4、L4 与 A100 上比较 Shoal 与 Uni-Dock fast、QuickVina2-GPU、Vina-GPU 2.1、Vina-GPU+、Vina-CUDA 与 AutoDock-GPU。使用 CUDA 后端且每个 GPU 四个工作进程时，Shoal 在 512 starts 与 60 步下于全部九个靶点—GPU 组合中吞吐最高，每秒处理的配体数是 Uni-Dock fast 的 5.29–10.09 倍（原文摘要中写为 5.3–10.1 倍；几何平均 6.76 倍，图 6）[1]。在单块 RTX 4090 上对 2BM2 筛选 10,000 个配体、两种后端各用七个工作进程的独立实验中，中位吞吐从 OpenCL 的 316 ligands/s 升至 CUDA 的 463 ligands/s，增幅 47%（表 I 的 A 部分）[1]。

作者也测试了同一 GPU 上并发运行多个 Uni-Dock 进程的情况：最佳双进程配置在 L4 与 A100 上分别使吞吐降低 5% 与 20%，T4 上的差别约为 1%，因此在比较中每个 GPU 保留一个 Uni-Dock 进程。为比较打分，作者用 Vina 1.2.7 对每个引擎的 top 位姿重打分，并在每个靶点上对在所有配置中都成功重打分的配体取中位数。Shoal 的中位 Vina 打分在全部九个比较中比 Uni-Dock fast 低 0.22–0.27 kcal/mol，在全部九个比较中低于 QuickVina2-GPU 与 AutoDock-GPU，并与每个比较中打分最低的引擎相差约 0.25 kcal/mol 以内（图 7 见第 9.1 节）[1]。第 9.1 节的图 7 给出全部七种引擎的中位数与四分位距，其中包括先用 AD4 选出 top 位姿、再做共同重打分的 AutoDock-GPU[1]。

![fig6](figures/fig6.png)

**图 6｜** 七种对接引擎的单 GPU 筛选吞吐。每个点表示一个靶点的吞吐（每秒配体数，对数轴）。吞吐定义为产生可用 top 位姿的配体数除以对接时间，适用时对分片求和。Shoal 使用 CUDA；各引擎名下方给出搜索设置，完整配置见论文附录 A。

## 8. 结论与作者指出的后续工作

作者在结论中表示，Shoal 表明高筛选吞吐与低 GPU 显存占用可以与有竞争力的位姿预测和虚拟筛选富集同时实现；其设计结合了每个配体的候选位姿种群、协作精修与种群重播种、可复用受体网格与小规模活跃配体批次。在配对 DUD-E 筛选中，Shoal 在两个 GPU 队列上都比 Uni-Dock detailed 更快且平均早期富集相近；在 CASF-2016 与 Astex 上，首位位姿恢复与 Uni-Dock detailed 及穷举度 10 的单线程 QuickVina 相近，所测配置中对接时间更短。跨三种 GPU 模型的筛选用例在多种搜索预算下显示出较小的设备显存占用；在七引擎比较中，使用 CUDA 的 Shoal 每秒处理的配体数为 Uni-Dock fast 的 5.3–10.1 倍，并得到更低的 Vina 中位打分。作者把这些结果概括为联合设计位姿探索、GPU 执行与显存使用对大型筛选的价值[1]。

较小的 GPU 工作集也为硬件使用方式提供了灵活性：并发工作进程提高了单 GPU 吞吐，跨工作进程共享受体图在筛选吞吐变化很小的情况下减少了显存使用。使用 CUDA 时，Shoal 在单块 NVIDIA RTX 4090 上的中位吞吐为 463 ligands/s。作者按 L4 上单独的 CUDA 筛选所测吞吐投影，十亿次对接在 100 块 L4 上约需 8.2 小时，GPU 与宿主机虚拟机的计算成本约为 419 美元（附录 F 表 VIII）；该估算假设在所报 Spot 价格下吞吐持续，未计入配体制备、存储与数据传输。作者指出，合适的搜索预算与由此产生的成本取决于靶点与应用，但计算节省可以投入到更大的化合物库、更多受体构象或对困难复合物更广泛的搜索中[1]。

作者进一步指出，开放实现为把 Shoal 集成进筛选流程以及评估替代的搜索、打分与受体柔性策略提供了基础；跨蛋白家族与配体化学空间的更广泛基准将有助于确定这些结果的适用范围，带实验测试的前瞻性筛选是判断计算收益如何转化为活性化合物发现与可靠结构假设的下一步。作者还声明使用 Claude（Anthropic）与 Codex（OpenAI）辅助软件开发以及稿件起草与修订，并审阅核实了最终代码与稿件（包括所报告的结果），对工作承担全部责任。Shoal 的源代码与用法示例位于 https://github.com/QuantumAI4Bio/Shoal，代码以 GNU GPL v2 发布；官方仓库说明默认使用 OpenCL，当前 main 分支提供面向 NVIDIA GPU 的实验性 CUDA 后端与批处理自动调优，最新标记发布版本 v0.1.2 提供预编译的 OpenCL 包[25]。

## 9. 附录：补充结果、方法与运行参数

### 9.1 共同 Vina 重打分与七引擎打分比较（图 7）

共同重打分保留每个引擎 top 位姿的原始配体原子类型与扭转树，并用 Vina 1.2.7 在不做局域精修的情况下评估；每个靶点的汇总只使用在该靶点所有引擎—GPU 配置中都成功重打分的配体。AutoDock-GPU 在共同重打分之前用 AD4 选择其 top 位姿。图 7 给出三种靶点上七种引擎的中位分数与四分位距；在 Vina 下分数越低越有利[1]。

![fig7](figures/fig7.png)

**图 7｜** GPU 引擎基准中的共同 Vina 打分。柱与相邻数字给出用 Vina 1.2.7 对每个引擎的 top 位姿重打分后的中位分数；须线覆盖第 25 至第 75 百分位数；在 Vina 下分数越低越有利。AutoDock-GPU 在共同重打分前使用 AD4 选择其 top 位姿。

### 9.2 精修进度与位姿恢复（图 8）

附录 B 给出优化器与 GPU 实现细节：每个位姿由平移、单位四元数与扭转角表示，搜索梯度来自受体图的三线性插值；受 Adam 启发的优化器对每个位姿变量维护一阶与二阶滑动平均，并用随步数衰减的步长缩放。作者从 CASF-2016 与 Astex 各取 16 个复合物，使用三个随机种子（42、101、7），对每个复合物与种子在 CPU 上生成 2,048 个初始位姿，并记录任意位姿在各检查点达到的最低网格搜索能量。到第 120 步最佳能量的中位差距从精修前的 13.23 kcal/mol 降至第 60 步的 0.11 kcal/mol（图 8A）[1]。

作者随后在单块 RTX 4090 上比较每次搜索阶段 30、60、120 与 240 次固定网格更新：首位位姿落在晶体位姿 2 Å 内的试验数分别为 96 次中的 66、69、70 与 71 次；从 60 步增至 240 步时，已加载受体图后的中位热启动对接时间从 20.1 ms 升至 29.0 ms，而 top-1 恢复率提高 2.1 个百分点（配对 95% bootstrap 区间 −3.1 至 9.4 个百分点）。作者据此表示，更长的阶段在该样本上收益递减，但单个复合物仍有提升空间（图 8B）[1]。

![fig8](figures/fig8.png)

**图 8｜** 2,048 starts 下的精修进度与位姿恢复。(A) 各检查点所见最佳网格搜索能量与 120 次更新后所见最佳能量之差；折线与带为各复合物对三个 seed 取中位数后的中位数与四分位距；虚线标出第 60 步；能量轴在 0.01 kcal/mol 以下为线性，以上为对数。(B) 完整对接运行中首位位姿与晶体位姿对称校正配体重原子 RMSD 在 2 Å 内的比例；须线为 95% bootstrap 区间，对每个数据集内的复合物重采样 10,000 次，并保留各步数预算下的配对试验。

### 9.3 DUD-E 按靶点类别富集（图 9）

按靶点类别汇总的 DUD-E 富集结果见图 9。类别划分遵循 Vieira 与 Sousa[26]，金属酶单独作为一类，FGFR1 归入 Other；展示方式遵循 Uni-Dock 研究[10]。图中柱子为 top 1% 与 20% 的未加权平均富集因子，须线为一个靶点间标准差（在零处截断），虚线表示随机排名。

原文还说明，FGFR1 的活性化合物比例最高（32.9%），其发布的三维文件含 242 条活性记录与 494 条诱饵记录，且全部通过准备；随附的简化分子线性输入规范（SMILES）目录列出 8,700 个诱饵。三维库中的活性比例给其富集因子设下 3.04 的上界；去掉 FGFR1 后，平均配对 $\mathrm{EF}_{1\%}$ 差值从 +0.126 变为 +0.135，$\mathrm{EF}_{20\%}$、受试者工作特征曲线下面积（area under the receiver operating characteristic curve, ROC-AUC）与 Boltzmann 增强的 ROC 判别（Boltzmann-enhanced discrimination of ROC, BEDROC）的平均配对差值的绝对变化小于 0.001[1]。

![fig9](figures/fig9.png)

**图 9｜** 按靶点类别汇总的 DUD-E 富集。柱给出 top 1%（A）与 top 20%（B）的未加权平均富集因子，须线为一个靶点间标准差（在零处截断）；虚线表示随机排名。类别遵循 Vieira 与 Sousa，金属酶单独计为一类，FGFR1 归入 Other；展示方式遵循 Uni-Dock 研究。

### 9.4 单配体重对接的墙钟时间（图 10）

图 10 给出单配体重对接的新进程墙钟时间，包括启动与位姿输出；每个设置使用 24 个 CASF-2016 与 24 个 Astex 试验（seed 42，同一数据集内各设置使用相同复合物），点为中位数、须线为四分位距；GPU 引擎在单块 NVIDIA RTX 4090 上一次运行一个进程（Vina-GPU 2.2 使用 8,000 lanes），QuickVina CPU 另外在单 CPU 线程上运行，横轴为对数坐标。

按中位数，CASF-2016 上 Shoal 2,048 starts 为 0.63 s，Uni-Dock detailed 为 0.90 s，QuickVina 穷举度 10 为 12.86 s；Astex 上分别为 0.57、0.91 与 13.72 s。原文方法部分说明，重对接的主分析在 CASF-2016 中使用 285 个复合物中的 284 个，因为 3AG9 的准备配体超出 Shoal 的输入限制；Astex 分析包含全部 85 个复合物，所有引擎都拒绝 1YV3 准备受体的钒原子类型，其三次试验在该分析中计为失败。重原子 RMSD 用 RDKit 的 CalcRMS 在受体坐标系中计算，允许来自沉积配体图的化学等价原子指派；没有可用位姿的试验计为失败[1][27]。

![fig10](figures/fig10.png)

**图 10｜** 单配体重对接的新进程墙钟时间。点表示中位数，须线为 24 个 CASF-2016（A）与 24 个 Astex（B）试验在每个设置下的四分位距；墙钟时间包括启动与位姿输出。GPU 引擎在单块 NVIDIA RTX 4090 上一次运行一个进程，Vina-GPU 2.2 使用 8,000 lanes；QuickVina CPU 另外在单 CPU 线程上运行；$E$ 表示穷举度；横轴为对数坐标。

### 9.5 分阶段精修与搜索分配（图 11）

附录 E 比较固定与分阶段精修。在 2,048 starts 下把步数从 60 增至 120，CASF-2016 上中位热启动墙钟时间从 12.6 ms 增至 15.0 ms，Astex 上从 12.3 ms 增至 14.8 ms；top-1 恢复率分别从 63.8% 升至 66.4% 与从 65.5% 升至 67.1%。在 256 starts 与 60 步下，分阶段精修使中位热启动时间增加 8–9%，并使 CASF-2016 的 top-3 恢复率降低 3.8 个百分点（95% 区间 −6.2 至 −1.5）；在 2,048 starts 与 120 步下，单配体运行耗时约多 2%，在 8,192 starts 时节省 13–14%（均为 120 步）；在 8,192 starts 下，CASF-2016 的 top-1 恢复率变化 +0.2 个百分点（区间 −1.1 至 1.5），Astex 变化 −0.8 个百分点（区间 −2.4 至 0.8）；图 11 给出全部六个预算。

在端到端筛选中，自动分阶段为三个 DUD-E 子集（共 11,106 个输入）都选择了分阶段路径，在 2,048 starts 与 120 步下节省 16–17% 端到端时间与 30–36 MiB 采样峰值显存（表 VI）；$\mathrm{EF}_{1\%}$ 在 ADRB2 上从 3.40 降到 2.95，在 CDK2 与 THRB 上升高。作者表示，单配体与库级实验合起来解释了自动规则为何同时考虑搜索预算与有效批次大小[1]。

作者还测试了在短时松弛后段出现较大打分改善的位姿是否值得继续精修。在重对接中，这种进度感知策略在五个搜索预算上使中位热启动时间增加约 3–4%，位姿恢复的变化不一；在 2,048 starts 与 120 步下，CASF-2016 与 Astex 的 top-1 恢复变化分别为 −0.5 与 −0.4 个百分点，8,192 starts 下两种策略相同。在三个 DUD-E 子集上，把首轮打分最高的 15% 配体推进到更深搜索相对对所有配体做深搜索节省了 37–44% 时间，但 $\mathrm{EF}_{1\%}$ 在 ADRB2 与 THRB 上较低、在 CDK2 上不变；进度感知短名单在每个靶点上替换了 23–33 个配体，三个靶点上的 $\mathrm{EF}_{1\%}$ 与仅按打分排序的短名单相同。作者据此表示，晚期改善对两类分配决策都没有提供多少收益证据（附录 H 表 XI）[1]。

![fig11](figures/fig11.png)

**图 11｜** 各名义搜索预算下相同复合物与 seed 列表上的分阶段与固定精修比较。(a) 分阶段精修节省的中位热启动单配体墙钟时间百分比；负值表示耗时更长。(b) top-1 位姿恢复在 2 Å 内的配对变化，单位为百分点（pp）；误差线为 95% bootstrap 区间，CASF-2016 按蛋白组重采样，Astex 按复合物重采样。

### 9.6 云端成本、运行参数与多进程扩展

附录 F 按每块 GPU 的实测吞吐与 Google Cloud Spot 价格投影十亿次对接成本。表 VII 使用 2,048 starts、120 步的分阶段 Shoal 与穷举度 128、20 步的 Uni-Dock fast：在 T4、L4 与 A100 上，Shoal 的每十亿次成本分别为 3,285、2,302 与 8,438 美元，Uni-Dock fast 分别为 6,820、3,046 与 11,798 美元；Shoal 的投影计算成本比 Uni-Dock fast 低 24–52%，其中 L4 的投影成本最低。以 L4 上 256 starts、60 步配置的 149.7 ligands/s 计算，100 块 L4 上十亿次对接约需 18.6 小时与 948 美元。作者指出这些估算未计入配体制备、存储与数据传输，实际周转取决于 Spot 容量与中断；直接的 CPU–GPU 对比需要相同受体、相同库与可比的筛选质量。

表 VIII 进一步给出单 GPU CUDA 设置：在 L4 上 256 starts、4 个工作进程时吞吐为 339.0 ligands/s，100 块 GPU 约需 8.2 小时、成本约 419 美元[1]。

附录 G 的操作指导（表 IX）给出单配体重对接的主操作点为 2,048 starts、120 步固定模式；如需更深搜索，可在 RTX 4090 上使用 8,192 starts 与自动分阶段。库筛选保持每个进程内受体与搜索盒固定，以便批次复用亲和力网格；DUD-E 筛选与 ZINC250k 单实例扫描使用批次上限 32，而更大的上限 64 与 128 在三个 GPU 上增加显存且未提高吞吐。在 RTX 4090 上，7 个工作进程与批次上限 16 在两个预算下接近峰值；兼容 NVIDIA GPU 的 OpenCL 后端默认共享图分配；原文还说明，DUD-E 配体用 Open Babel 转为 PDBQT，受体用 Uni-Dock 的准备流程标注原子类型（以 Open Babel 作为回退）；ZINC250k 库用 RDKit 与 Meeko 准备，准备流程保留了 67.3% 的源记录[1][28][29]。

附录 I 显示，在单块 GPU 上用两个 Uni-Dock fast 进程时，最高吞吐配置在 T4、L4 与 A100 上都不如单进程。

附录 J 报告在完整 249,445 个配体库上的 CUDA 多进程扩展：在 NVIDIA H100 80GB 上，单进程、批次 64 时为 197.2 ligands/s；使用 CUDA Multi-Process Service（MPS）时，7 个工作进程、批次 64 为 716.8，24 个工作进程、批次 64 为 797.0 ligands/s。在 NVIDIA RTX PRO 6000 Blackwell 上，7 个工作进程、批次 16 的共享模式为 410.9，CUDA MPS 模式为 403.0 ligands/s；表注说明，RTX PRO 6000 所用 LSF 调度器的间歇性 GPU 资源预留故障使高于约 7 个工作进程的 CPU 资源无法可靠匹配，该 GPU 的可靠测试限于 workers=7；H100 在 SLURM 下测试到 24 个工作进程，故 workers=7 以上无法做调度条件匹配的 GPU 间比较[1]。

## 参考资料

[1] Nigam A, Setiadi J, Gorgulla C. Shoal: Hundreds of docked ligands per second on a single GPU. arXiv:2612.07960, 2026. https://doi.org/10.48550/arXiv.2612.07960

[2] Lyu J, Wang S, Balius T E, et al. Ultra-large library docking for discovering new chemotypes. Nature, 2019, 566(7743): 224-229. https://doi.org/10.1038/s41586-019-0917-9

[3] Sadybekov A A, Sadybekov A V, Liu Y, et al. Synthon-based ligand discovery in virtual libraries of over 11 billion compounds. Nature, 2022, 601(7893): 452-459. https://doi.org/10.1038/s41586-021-04220-9

[4] Gorgulla C, Boeszoermenyi A, Wang Z-F, et al. An open-source drug discovery platform enables ultra-large virtual screens. Nature, 2020, 580(7805): 663-668. https://doi.org/10.1038/s41586-020-2117-z

[5] Trott O, Olson A J. AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading. Journal of Computational Chemistry, 2010, 31(2): 455-461. https://doi.org/10.1002/jcc.21334

[6] Eberhardt J, Santos-Martins D, Tillack A F, Forli S. AutoDock Vina 1.2.0: New Docking Methods, Expanded Force Field, and Python Bindings. Journal of Chemical Information and Modeling, 2021, 61(8): 3891-3898. https://doi.org/10.1021/acs.jcim.1c00203

[7] Handoko S D, Ouyang X, Su C T T, Kwoh C K, Ong Y S. QuickVina: Accelerating AutoDock Vina Using Gradient-Based Heuristics for Global Optimization. IEEE/ACM Transactions on Computational Biology and Bioinformatics, 2012, 9(5): 1266-1272. https://doi.org/10.1109/TCBB.2012.82

[8] Alhossary A, Handoko S D, Mu Y, Kwoh C-K. Fast, accurate, and reliable molecular docking with QuickVina 2. Bioinformatics, 2015, 31(13): 2214-2216. https://doi.org/10.1093/bioinformatics/btv082

[9] Tang S, Chen R, Lin M, et al. Accelerating AutoDock Vina with GPUs. Molecules, 2022, 27(9): 3041. https://doi.org/10.3390/molecules27093041

[10] Yu Y, Cai C, Wang J, Bo Z, Zhu Z, Zheng H. Uni-Dock: GPU-Accelerated Docking Enables Ultralarge Virtual Screening. Journal of Chemical Theory and Computation, 2023, 19(11): 3336-3345. https://doi.org/10.1021/acs.jctc.2c01145

[11] Liu D C, Nocedal J. On the limited memory BFGS method for large scale optimization. Mathematical Programming, 1989, 45(1-3): 503-528. https://doi.org/10.1007/BF01589116

[12] Tang S, Ding J, Zhu X, Wang Z, Zhao H, Wu J. Vina-GPU 2.1: Towards Further Optimizing Docking Speed and Precision of AutoDock Vina and Its Derivatives. IEEE/ACM Transactions on Computational Biology and Bioinformatics, 2024, 21(6): 2382-2393. https://doi.org/10.1109/TCBB.2024.3467127

[13] Li C, Wang Y, Xing H, Wang Y, Wang Y, Ye J. Vina-CUDA: An Efficient Program with In-Depth Utilization of GPU to Accelerate Molecular Docking. Journal of Chemical Information and Modeling, 2025, 65(10): 4751-4759. https://doi.org/10.1021/acs.jcim.4c01933

[14] Santos-Martins D, Solis-Vasquez L, Tillack A F, Sanner M F, Koch A, Forli S. Accelerating AutoDock4 with GPUs and Gradient-Based Local Search. Journal of Chemical Theory and Computation, 2021, 17(2): 1060-1073. https://doi.org/10.1021/acs.jctc.0c01006

[15] Ravindranath P A, Forli S, Goodsell D S, Olson A J, Sanner M F. AutoDockFR: Advances in Protein-Ligand Docking with Explicitly Specified Binding Site Flexibility. PLOS Computational Biology, 2015, 11(12): e1004586. https://doi.org/10.1371/journal.pcbi.1004586

[16] Wong K M, Tai H K, Siu S W I. GWOVina: A grey wolf optimization approach to rigid and flexible receptor docking. Chemical Biology & Drug Design, 2021, 97(1): 97-110. https://doi.org/10.1111/cbdd.13764

[17] Kingma D P, Ba J. Adam: A Method for Stochastic Optimization. In: 3rd International Conference on Learning Representations (ICLR), 2015. https://arxiv.org/abs/1412.6980

[18] Kennedy J, Eberhart R. Particle Swarm Optimization. In: Proceedings of ICNN'95 - International Conference on Neural Networks, 1995, 4: 1942-1948. https://doi.org/10.1109/ICNN.1995.488968

[19] Mysinger M M, Carchia M, Irwin J J, Shoichet B K. Directory of Useful Decoys, Enhanced (DUD-E): Better Ligands and Decoys for Better Benchmarking. Journal of Medicinal Chemistry, 2012, 55(14): 6582-6594. https://doi.org/10.1021/jm300687e

[20] Su M, Yang Q, Du Y, et al. Comparative Assessment of Scoring Functions: The CASF-2016 Update. Journal of Chemical Information and Modeling, 2019, 59(2): 895-913. https://doi.org/10.1021/acs.jcim.8b00545

[21] Hartshorn M J, Verdonk M L, Chessari G, et al. Diverse, High-Quality Test Set for the Validation of Protein-Ligand Docking Performance. Journal of Medicinal Chemistry, 2007, 50(4): 726-741. https://doi.org/10.1021/jm061277y

[22] Gómez-Bombarelli R, Wei J N, Duvenaud D, et al. Automatic Chemical Design Using a Data-Driven Continuous Representation of Molecules. ACS Central Science, 2018, 4(2): 268-276. https://doi.org/10.1021/acscentsci.7b00572

[23] Armen R S, Chen J, Brooks C L III. An Evaluation of Explicit Receptor Flexibility in Molecular Docking Using Molecular Dynamics and Torsion Angle Molecular Dynamics. Journal of Chemical Theory and Computation, 2009, 5(10): 2909-2923. https://doi.org/10.1021/ct900262t

[24] Xie T, Saleh T, Rossi P, Kalodimos C G. Conformational states dynamically populated by a kinase determine its function. Science, 2020, 370(6513): eabc2754. https://doi.org/10.1126/science.abc2754

[25] QuantumAI4Bio. Shoal: GPU-accelerated molecular docking engine (release v0.1.2). GitHub. https://github.com/QuantumAI4Bio/Shoal

[26] Vieira T F, Sousa S F. Comparing AutoDock and Vina in Ligand/Decoy Discrimination for Virtual Screening. Applied Sciences, 2019, 9(21): 4538. https://doi.org/10.3390/app9214538

[27] RDKit contributors. RDKit: Open-source cheminformatics. https://www.rdkit.org/

[28] O'Boyle N M, Banck M, James C A, Morley C, Vandermeersch T, Hutchison G R. Open Babel: An open chemical toolbox. Journal of Cheminformatics, 2011, 3: 33. https://doi.org/10.1186/1758-2946-3-33

[29] Santos-Martins D, He Y, Eberhardt J, et al. Meeko: Molecule Parametrization and Software Interoperability for Docking and Beyond. Journal of Chemical Information and Modeling, 2025, 65(24): 13045-13050. https://doi.org/10.1021/acs.jcim.5c02271

## Others

祝好~