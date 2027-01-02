# arXiv | Molly.jl：灵活、快速且可微分的分子模拟

**题目**：《Molly.jl：灵活、快速且可微分的分子模拟》（*Molly.jl: flexible, fast and differentiable molecular simulation*）
**期刊**：arXiv 预印本（q-bio.BM 分类），2026 年
**发表时间**：2026 年 12 月 11 日提交（arXiv:2612.18790v1）
**第一作者**：Joe G Greener（Medical Research Council Laboratory of Molecular Biology，英国剑桥 CB2 0QH）
**通讯作者**：Joe G Greener（Medical Research Council Laboratory of Molecular Biology；jgreener@mrclmb.ac.uk）
**DOI**：10.48550/arXiv.2612.18790　**arXiv**：2612.18790v1

## 摘要

分子动力学（MD）是一种研究原子运动及其相互作用的计算技术，研究范围从稀有气体到生物大分子。Molly.jl 是一个完全用 Julia 编写的 MD 软件包。该软件包实现了多种 MD 模拟功能，尤其是生物分子模拟所用的功能；作者报告，其在多种后端上的性能可与成熟的同类软件竞争。作者认为，Molly.jl 的灵活性使其有别于同类软件：用户可以组合组件，并用高级语言定义性能良好的新组件。Molly.jl 具有可微分性，可通过多种函数的计算过程求取梯度，从而用于训练力场。作者认为，Molly.jl 既适合方法开发，也适合生产性模拟；软件以宽松许可证发布。

## 1. 背景：Molly.jl 的定位与已有生态

分子动力学（molecular dynamics, MD）是一种用于探索原子和分子运动与相互作用的计算技术，研究对象从稀有气体延伸到生物大分子[1]。目前已有多个成熟的开源 MD 软件包，例如 GROMACS[2]、LAMMPS[3]、OpenMM[4] 与 AMBER[5]。原文指出，这些软件包需要在灵活性与性能之间取得平衡，通常提供经过高度优化的标准算法，而没有把模拟的各个方面都暴露给用户；因此，用户自定义势能、自定义积分器以及非标准的增强采样或自由能方法等使用场景无法被完全覆盖，OpenMM 等软件包提供了自定义相互作用等例外[1][4]。原文还指出，上述成熟软件包均不支持自动微分（automatic differentiation, AD），即通过代码对计算过程求取梯度；AD 已被越来越多地用于对势能求导以训练力场、把力场集成到神经网络中，以及通过模拟过程求取梯度[1]。

近期软件包如 TorchMD[6]、JAX MD[7] 与 DMFF[8]，以及 TorchFF 与 ∂-HyMD，已经支持这些特性，但原文指出它们往往在性能和对生物分子的支持方面不及成熟软件包[1]。Julia 是一种借助即时（just-in-time, JIT）编译获得与 C 等语言相当性能的高级编程语言[9]，在科学编程中被广泛使用，并拥有支持性的社区[1]。CUDA.jl[10] 与 KernelAbstractions.jl[11] 等 Julia 软件包为不同后端架构提供高层接口，使程序能够在多数图形处理器（graphics processing unit, GPU）上获得高性能[1]。

Molly.jl 是用纯 Julia 编写的 MD 软件包。多数软件包对外提供高层用户界面、底层使用低级语言实现，Molly 则从用户脚本到底层内核都使用同一种语言，并通过 Julia 包管理器用一条命令即可安装。据原文介绍，该项目自 2018 年开始开发，已有 40 多位贡献者，近期的 1.0 版本标签表明接口的稳定性；作者认为，Molly 已发展到对 MD 开发者与用户都适用的阶段，尤其适用于定义自定义相互作用与积分器、以高性能运行中小规模体系、灵活计算维里（virial），以及使用现代自由能方法[1]。摘要还指出，Molly 既适合方法开发，也适合生产性模拟（production runs）[1]。

原文列举了 Molly 已被用于的若干工作，包括训练无序蛋白的隐式溶剂力场[12]、通过可逆模拟训练经典与机器学习力场[13]、从头训练蛋白质与小分子的分子力学力场[14]，以及计算输运系数、研究环状聚合物和为粗粒化体系开发积分器[1]。Molly 属于更广泛的 Julia 原子尺度建模生态，与 DFTK.jl、Fermi.jl、ACEpotentials.jl、CellListMap.jl[15]、BioStructures.jl、BiochemicalAlgorithms.jl 和 Packmol.jl 等软件包并存[1]。

## 2. 方法：相互作用、执行后端与可微分实现

原文说明，Molly 所用算法总体上与 OpenMM、GROMACS 和 OpenFE 等相关软件类似，并给出包中特定算法的细节[1]。

### 2.1 三类相互作用与 CPU/GPU 路径

Molly 中的力场由三类相互作用组成：成对相互作用（pairwise interactions）存在于全部或多数原子对之间，例如 Lennard-Jones 势；特定相互作用（specific interactions）存在于特定原子之间，例如简谐键势；一般相互作用（general interactions）是可以访问整个体系并输出所有原子的力的自由形式相互作用，适用于神经网络势与隐式溶剂模型[1]。原文说明，常用相互作用均已提供，并为三类相互作用分别提供定义新相互作用的文档；这种分离使自定义相互作用能够以与内置相互作用相同的速度运行[1]。

在中央处理器（central processing unit, CPU）上，默认模拟路径使用 CellListMap.jl 的细胞列表（cell list）算法寻找邻近原子对[15]。邻居每隔若干模拟步按 skin 距离（skin distance）重新查找，程序会追踪粒子位移，以便仅在需要时重新计算邻居列表并避免遗漏邻居；每一步遍历邻近原子对计算成对力或势能时使用 Julia 的多线程[1]。

由于 Julia 代码具有高层特性，CPU 与 GPU 之间共享了大部分代码。例如，每个积分器只有一份实现，通过广播（broadcasting）在 CPU 或 GPU 上运行；Lennard-Jones 势或简谐键等每种相互作用也只定义一次[1]。默认 GPU 路径采用 OpenMM 的分块（tile）算法，考虑 32 个原子组成的块对，不需要单独的邻居计算步骤；借助 KernelAbstractions.jl[11]，该路径可以在所有受支持的 GPU 后端上运行[1]。原文说明，这一实现与 OpenMM 存在一些差异，例如像 GROMACS[2] 那样使用内部邻居列表，核函数启动参数会自动调优[1]。

### 2.2 单位、随机数、力场与自动微分

Molly 使用 Unitful.jl 处理单位：代码中所有带物理单位的量都标注单位，并自动检查单位兼容性，以减少静默的单位换算错误[1]。伪随机数使用 Philox 算法生成[1]；随机种子可以传入包括模拟在内的多个函数，使模拟具有可重复的随机性[1]。

Molly 内置了 AMBER14、GAFF、CHARMM36、a99SB-disp 与多种水模型等常用力场，兼容 OpenMM XML 格式的力场文件，例如 OpenMMForceFields 提供的力场[1]。原文报告，Molly 还包含 ReaxFF 力场[16]与 ANI 机器学习原子间势（machine learning interatomic potential, MLIP）[17]的性能优化实现，其中 ReaxFF 用于反应性模拟[1]。

在自动微分方面，Molly 与 Enzyme.jl 兼容，并从此前使用的 Zygote 切换到了 Enzyme；原文指出，Enzyme 可进行高性能 AD，包括多线程与 GPU 代码[1][18]。在 CPU 上，大部分代码直接求导，势能求和使用快速的反向模式 AD 路径；在 GPU 上，Enzyme 的支持较为有限，用自写内核难以获得高性能，因此原文为力的计算和势能求和编写了反向模式 AD 内核[1]。原文说明，这样编写自定义 Enzyme 函数既能获得良好性能，又能让相互作用无需修改即可与 AD 配合[1]。

### 2.3 自由能方法、维里计算与浮点精度

原文指出，Molly 实现了若干获取自由能剖面的算法，可沿几何集体变量（collective variable, CV）或沿体系中原子的炼金变换（alchemical transformation）进行[1]。它支持多态 Bennett 接受率（multistate Bennett acceptance ratio, MBAR）[19]，用于分析并行运行的独立模拟结果；使用 MBAR 需要事先设置并运行模拟，再对结果进行后处理[1]。Molly 还支持两种自适应采样方案，它们从单次扩展系综模拟中获得与 MBAR 同等水平的信息，不需要对并行平衡模拟的结果再做后处理；这两种方案是加速权重直方图（accelerated weight histogram, AWH）方法[20]与 Times Square Sampling（TSS）[21]。原文说明，Molly 提供两种方法从体系设置到自由能计算的自包含实现，支持任意 CV；把最初为 AWH 开发的解卷积（deconvolution）方案适配到 TSS 是 Molly 特有的做法，由此获得无偏的自由能估计[1]。

与自由能算法配套，Molly 还包含一个集中化的杂化体系（hybrid system）设置，用于绝对与相对结合自由能计算。原文列出多种可选项，包括单拓扑（single-topology）与双拓扑（dual-topology）、不同的 $\lambda$ 调度器、多种软核（softcore）势，以及与 GROMACS 或 OpenFE 设置匹配的选项；系综模拟可以在一台机器的不同 GPU 上并行运行[1][2]。

恒定压力下的模拟是 MD 引擎的基本能力，因为许多实验在恒压条件下进行[1]。维持恒定压力的方法有多种，例如蒙特卡罗恒压器（Monte Carlo barostat），原文认为，基于维里的方法更为灵活，因为维里具有张量性质，能够自然地对压力进行完全各向异性的控制[1]。Molly 在计算力的过程中计算维里，避免了第二次遍历原子；原文还说明，维里只在模拟步显式需要时才计算，Julia 的多重派发使内核只保留一份实现，并在不需要维里时将其移除[1]。维里计算支持内置和自定义的成对与特定相互作用、约束、Ewald 求和、虚拟位点（virtual sites）与偏置势[1]。

Molly 可以配置浮点精度。一次模拟涉及两个精度：用于积分与力计算等多数运算的精度，以及用于势能与维里累加等数值敏感运算的精度[1]。在 CPU 上，两者默认都是双精度（64 位），此时性能随精度的变化较小；在 GPU 上，通常默认使用单精度（32 位），敏感累加使用双精度；Metal 后端只能以单精度运行，因为设备不支持双精度[1]。

### 2.4 软件版本与测试体系

原文使用的软件版本为：Molly.jl 1.0.1、KernelAbstractions.jl 0.10.9、CUDA.jl 6.6.0（CUDA 13.5）、AMDGPU.jl 2.13.1、Metal 1.13.0 与 Julia 1.13.4；OpenMM v8.6.1 配合 CUDA 12 与 Python 3.14.10；Julia 基准测试使用 BenchmarkTools.jl[1]。

测试与基准评估使用两个大分子体系：溶剂化的 46 残基 crambin 蛋白共 13,191 个原子；载脂蛋白 A1（apolipoprotein A1, ApoA1）共 92,224 个原子，包含 392 个蛋白残基、160 个 POPC 脂质和 21,458 个水分子，该体系取自 OpenMM 基准测试[1][4]。

## 3. 功能清单与尚未实现的部分

原文列出的非键相互作用包括 Lennard-Jones 范德华/排斥力、静电库仑势与反应场、引力势、软球势、Mie 势、Buckingham 势与双指数势，以及用于炼金模拟的 Gapsys 与 Beutler 软核变体；键合相互作用包括简谐与 Morse 键、键角、多种扭转角、简谐位置约束、FENE 键与 CMAP 扭转；静电部分包括 Ewald 与粒子网格 Ewald（particle mesh Ewald, PME）求和[1]。Molly 还支持 ReaxFF 模拟与电荷平衡方法[1]。

在接口、文件格式与模拟控制方面，Molly 提供定义新相互作用、模拟器、恒温器、日志记录器与偏置势的接口；可读入 OpenMM XML 力场文件与 Chemfiles.jl 支持的坐标文件，支持基于图的残基模板匹配、残基补丁（residue patches）与 NBFIX 项；可写出 Chemfiles.jl 支持的轨迹文件，包括 DCD 与 XTC。积分器包括 Verlet、速度 Verlet、Störmer-Verlet、灵活的 Langevin、Nosé-Hoover、多时间步与耗散粒子动力学；恒温器包括 Andersen、Berendsen 与速度重标定；恒压器包括 C-rescale、蒙特卡罗与 Berendsen，并配合灵活的维里计算；能量最小化包括最速下降、FIRE 与 L-BFGS[1]。

原文还列出：副本交换 MD、元动力学、TSS 与 AWH 等增强采样方法，蒙特卡罗模拟，周期性、三斜与无限边界条件，以及 2D 或 3D 模拟；SHAKE、RATTLE、LINCS 与 SETTLE 约束；以多种方式定义的虚拟位点；可在模拟过程中追踪任意性质（包括任意时间相关函数）的灵活日志记录器；非键相互作用的截断与混合算法；多种邻居列表实现与自动位移追踪；隐式溶剂广义 Born 与表面积（Generalized Born and Surface Area, GBSA）方法；用 SimpleCrystals.jl 设置晶体体系；带集体变量自动梯度计算的灵活偏置势与 CV；原生支持 ANI MLIP[17]。

在平台与扩展方面，Molly 支持 CPU 自动多线程，以及在 KernelAbstractions.jl 支持的所有 GPU 后端（包括 NVIDIA、AMD、Intel 与 Apple GPU）上加速；可以单精度或双精度运行，支持氢质量重分配、径向分布函数等分析函数、用 Makie.jl 将模拟可视化为动画，并与 AtomsBase.jl 和 AtomsCalculators.jl 兼容[1]。它还提供使用 Python ASE（Atomic Simulation Environment）计算器的接口，可与 i-PI 配合，并通过 IPICalculator.jl 作为 ASE 计算器；模拟中的随机数可以控制，从而支持可重复的随机模拟；可微分函数包括能量、力、模拟和热力学积分所需的 $\lambda$ 梯度，且梯度可穿过日志记录器、分析函数、PME、隐式溶剂、约束与积分器[1]。

原文同时列出了尚未实现的功能：加氢、加溶剂与加离子等体系准备（Packmol.jl 等其他软件可以完成这些工作）；一些常用的增强采样方法；密度泛函理论（density functional theory, DFT）等量子力学方法与多尺度建模；以及用于跨多个线程和 GPU 扩展的域分解（domain decomposition）[1]。

## 4. 使用示例

原文给出两类设置模拟的方式。一类是显式定义体系的每一部分，例如模拟含 100 个原子的 Lennard-Jones 流体，使用速度 Verlet 积分器与 Andersen 恒温器，并全程记录温度；该脚本给出边界、原子质量与参数、初始坐标与速度、成对相互作用、积分器与日志记录器，并调用 simulate! 运行 10,000 步[1]。另一类是从输入文件读取起始结构与力场参数：在一段示例中，程序从 Amber14 的 ff14SB 蛋白力场文件与 tip3p 水模型文件构建分子力场，从 PDB 文件加载 crambin，并设置 CUDA 数组与 Float32，对与氢相连的键施加约束、刚性水、PME 与氢质量重分配，同时记录总能量与 DCD 轨迹；随后用最速下降最小化器做能量最小化，随机赋予 298 K 的速度，再用时间步长 0.004 ps、摩擦系数 1.0 ps⁻¹ 的 Langevin 积分器与 1.0 bar 的蒙特卡罗恒压器运行 5,000 步[1]。原文说明，该脚本与后文基准测试所用脚本相近[1]。

原文接着展示如何定义用户自定义的成对势能：定义一个 PairwiseInteraction 的子类型，实现 Molly.force 与 Molly.pairwise_force 等函数，再把它与任意截断方案组合；示例中把体系原有的 pairwise_inters 替换为新的势能并重新计算力[1]。原文指出，只要自定义势能的计算量与内置势能相近，其运行性能也会相近[1]。另一段示例给出对势能关于力场参数求梯度的方法，用于训练力场[1][18]：从体系中提取力场参数为字典，用 ParameterPlan 把参数字典与体系关联，通过 inject_gradients 注入梯度，再用 Enzyme.autodiff 的反向模式对势能函数求导；如果体系位于 GPU 上，这一计算也会在 GPU 上运行[1]。

## 5. 在 Molly 中实现新方法：LaDyBUGS 与 MUP1 算例

原文以作者实现的 LaDyBUGS 算法为例，说明如何向 Molly 添加与其余部分兼容的函数[1][22]。LaDyBUGS 是用于相对结合自由能计算的 $\lambda$ 动力学与偏置更新 Gibbs 采样（$\lambda$-dynamics with Bias-Updated Gibbs Sampling, LaDyBUGS）算法；常规自由能微扰（free energy perturbation, FEP）方法通常需要对炼金网络中的每条边分别运行一次模拟，而 LaDyBUGS 把所有取代基放入同一个体系，用一次模拟探索完全连接的炼金网络[1][22]。

除实现算法本身的脚本之外，在 Molly 中运行 LaDyBUGS 只需三处新增：多取代基杂化体系、$\lambda$ 调度器，以及与多取代基体系兼容的长程色散校正[1]。这三处都实现 Molly 自身的接口，因此可以直接接入模拟循环，无需修改软件包本身[1]。

图 1 给出 LaDyBUGS 在 MUP1 测试算例上的结果，该算例来自 Robo 等的工作[22]。原文报告，所得 $\Delta G$ 值与 Robo 等 2023 年报道的结果接近，Molly 与该项工作相对实验值的均方根误差分别为 0.49 与 0.45 kcal/mol[1]。图 1 图例列出 Molly 的 5 ns 结果（均方根误差 0.49 kcal/mol）以及 Robo 等 2023 年的 5 ns 与 15 ns 结果（分别为 0.45 与 0.34 kcal/mol）[22]。原文指出，$\Delta G$ 数值的差异可能归因于所用力场不同：Molly 使用 AMBER ff14SB 与 GAFF，对比工作使用 CHARMM36m 与 CGenFF[1]。

![fig1](figures/fig1.png)

**图 1｜** Molly 在 Robo 等（2023）MUP1 测试算例上的 LaDyBUGS 表现。LaDyBUGS 是一种相对结合自由能方法，将全部分子置于口袋中，通过一次模拟确定 $\Delta G$ 值；为模拟多取代基体系新增了三个函数，它们很容易与 Molly 现有函数集成。Molly 的数值显示均值的标准误。

## 6. 正确性验证

MD 算法在实现时容易产生难以察觉的错误。原文报告，作者为 Molly 开发了广泛的测试，并在可能的情况下把计算得到的性质与 OpenMM[4] 或实验值进行比较；自动微分求得的梯度也用有限差分进行检验[1]。原文表 1 比较了 Molly 与 OpenMM 在一个典型溶剂化蛋白体系上计算的势能与力：OpenMM 使用参考平台，Molly 的数值来自 32 线程 CPU 或 CUDA GPU，并分别采用双精度（f64）或单精度加双精度累加（f32）[1]。

原文表 1 的测试体系为溶剂化的 crambin 蛋白（13,191 个原子），使用 AMBER14 与 TIP3P 水模型，分别采用反应场近似或 PME，非键截断为 1 nm；CHARMM36 及其对应水模型也参与比较。表中 $\Delta \mathrm{PE}$ 为 Molly 与 OpenMM 势能之差（kJ/mol），$\Delta \mathrm{force}$ 为每个原子上两者力矢量差的平均大小（kJ mol⁻¹ nm⁻¹）；“Cons”表示积分过程中约束与氢相连的键并使水分子保持刚性，因此被约束的键与键角不贡献势能或力；对 OBC2 与 GBNeck2 两种 GBSA 隐式溶剂模型，使用不含溶剂的 crambin（642 个原子），不设非键截断，Debye-Hückel 屏蔽参数为 1 nm⁻¹[1]。在双精度下，AMBER14 反应场设置的 $\Delta \mathrm{PE}$ 为 $5.40 \times 10^{-6}$ kJ/mol、$\Delta \mathrm{force}$ 为 $2.53 \times 10^{-8}$ kJ mol⁻¹ nm⁻¹，PME 设置下 $\Delta \mathrm{PE}$ 为 $1.89 \times 10^{-1}$ kJ/mol、$\Delta \mathrm{force}$ 为 $4.20 \times 10^{-2}$ kJ mol⁻¹ nm⁻¹；单精度加双精度累加的偏差更大[1]。

图 2 给出同一体系在微正则（NVE）系综中模拟 1 ns 的总能量，分别使用 AMBER14 或 ReaxFF 力场[1]。原文报告，在所有情形中，总能量与起始值的最终偏差都小于 $4 \times 10^{-3}$ kJ/mol/原子[1]。图 2 的测试体系为溶剂化 crambin（13,191 个原子），AMBER14 与 TIP3P 配合 PME，非键截断为 1 nm，Lennard-Jones 相互作用在 0.9 nm 处开启多项式截断切换；ReaxFF 模拟采用 Monti 等（2013）的参数并加入平滑性修正；两种情况下两个平台都使用双精度[1][23]。模拟先在 300 K 的正则（NVT）系综中用 Langevin 积分器平衡 10 ps，再在 NVE 系综中用速度 Verlet 积分器按标注时间步长运行；“Cons”表示与氢相连的键被约束且水保持刚性；总能量每 1 ps 记录一次，并绘制为相对起始总能量的差值[1]。

![fig2](figures/fig2.png)

**图 2｜** Molly 中的能量守恒。测试体系为溶剂化的 crambin 蛋白（13,191 个原子）。AMBER14 力场与 TIP3P 水模型配合 PME 静电求和；非键截断为 1 nm，Lennard-Jones 相互作用在 0.9 nm 处开启多项式截断切换。ReaxFF 模拟采用 Monti 等（2013）的参数并加入平滑性修正。两种情况下，两个平台均使用双精度。先在 300 K 的 NVT 系综中用 Langevin 积分器平衡 10 ps，再在 NVE 系综中用速度 Verlet 积分器按标注的时间步长进行模拟；“Cons”表示与氢相连的键被约束且水分子保持刚性。总能量每 1 ps 记录一次，并绘制为相对起始总能量的差值。

## 7. 性能

性能对 MD 软件很关键，因为所关注的性质远慢于模拟时间步[1]。图 3 给出 Lennard-Jones 流体的运行时间随原子数变化的缩放关系，原文指出在 GPU 上超过 20,000 个原子后呈线性缩放；现代 GPU 可以运行超过 1 亿个原子，其中 1,600 万个原子每步耗时 36 ms[1]。

![fig3](figures/fig3.png)

**图 3｜** Molly 中的性能缩放。给定原子数的体系通过将原子随机放置在立方盒子中生成，盒子边长按水的原子密度选取。唯一的相互作用是 Lennard-Jones 势，参数为 $\sigma = 0.1$ nm、$\epsilon = 1.0$ kJ/mol，截断 1 nm。能量最小化后，用速度 Verlet 积分器以 1 fs 时间步长进行模拟。CPU 运行使用 AMD EPYC 9654，GPU 运行使用单张 GPU。

原文表 2 给出两个生物分子体系在多种模拟设置下的性能（单位 ms/step）。总体上，Molly 在 GPU 和 CPU 上的性能与 OpenMM 相近；原文指出，在采用常规等温等压（NPT）模拟设置的现代 GPU 上，较大体系达到每天 0.9 µs 的模拟速度[1]。以 ApoA1 的 Langevin 约束、PME 与蒙特卡罗恒压器设置为例，Molly 与 OpenMM 在 RTX 5090 上分别为 0.37 与 0.35 ms/step，在 RTX 2080ti 上为 1.7 与 1.0 ms/step，在 32 线程 CPU 上为 52 与 30 ms/step；Molly 在 AMD MI210 与 Apple M3 Pro 上的对应值为 1.7 与 6.3 ms/step[1]。

原文表 2 的说明指出，Langevin 采用中间离散化，约束使用 SETTLE 与 LINCS 并约束与氢相连的键和全部水分子，除注明 PME 外使用反应场近似，非键截断为 1 nm，温度为 300 K、压力为 1 bar；蒙特卡罗恒压器不需要维里计算，C-rescale 恒压器需要；1 ms/step 在 4 fs 时间步长下对应 346 ns/day，CPU 运行使用 32 线程 AMD EPYC 9654，GPU 运行使用单张 GPU[1]。原文指出，Molly 的性能在近期版本中已有明显改进，并会继续改进[1]。

在 ReaxFF 模拟性能方面，原文将 Molly 与公开可用的 LAMMPS、PuReMD 和 JAX MD 在相同两个生物分子体系上比较（原文表 3）[1]。原文报告，Molly 在所测试实现中取得了最低的 CPU 与 GPU 运行时间；相对 LAMMPS，crambin 与 ApoA1 的 GPU 加速分别为 3.5 倍与 2.6 倍，CPU 运行时间分别降低 38% 与 31%[1]。表 3 汇总了这一比较的结果。

**表 3　ReaxFF 模拟性能（单位：ms/step；原文表 3）**

| 实现 | Crambin CPU | Crambin GPU | ApoA1 CPU | ApoA1 GPU |
|---|---:|---:|---:|---:|
| Molly | 21.3 | 3.9 | 164.9 | 22.8 |
| LAMMPS | 34.2 | 13.7 | 240.3 | 59.6 |
| PuReMD | 125.1 | 38.2 | 826.4 | 221.9 |
| JAX MD | 669.4 | 25.1 | 8665.0 | 198.0 |

注：数据与实验条件引自原文表 3[1]。体系为溶剂化 crambin（13,191 个原子）与 ApoA1（92,224 个原子）；数值为三次运行的中位实际耗时。所有模拟使用 Monti 等（2013）的 ProtReaxFF 力场[23]，采用双精度与 0.25 fs 时间步长，并使用目标温度为 300 K 的 Nosé-Hoover 恒温器；每一步进行电荷平衡，请求容差为 $10^{-6}$。CPU 运行使用 32 线程 AMD Ryzen Threadripper PRO 9975WX，GPU 运行使用一张 NVIDIA GeForce RTX 5090。LAMMPS 使用 2026 年 11 月 13 日的 Feature release，CPU 使用 Kokkos/OpenMP、GPU 使用 Kokkos/CUDA；PuReMD 使用开发提交 7276c15，CPU 使用 OpenMP、GPU 使用 MPI+CUDA；JAX MD 版本为 0.2.29，CPU 使用 JAX 0.12.0.1、GPU 使用 0.11.1（由于 0.12.0.1 在 GPU 上出现性能回退，GPU 选用较早版本）。

原文还报告了计算梯度时的性能。对溶剂化 crambin 体系的全部 3,005 个力场参数计算势能梯度，编译后在 CPU 上耗时 37 ms、在 GPU 上耗时 12 ms，分别比单独的势能计算慢 12 倍与 5 倍；由于使用反向模式 AD，运行时间与参数数量无关。原文认为，这一速度足以使用系综梯度技术高效训练力场，使梯度计算不成为限制步骤；编译较慢的代价只需支付一次[1]。

## 8. 讨论与作者指出的局限

原文在讨论中认为，Julia 是编写 MD 软件包的有效语言：用相当可读的代码可以在合理时间内取得良好性能，但对于 GPU 上成对力内核等性能关键部分仍需底层优化[1]。作者指出，一个挑战是在 CPU 上使用单指令多数据（single instruction, multiple data, SIMD）原语；作者尚未以通用方式将其应用到 CPU 路径上，因而还不能达到 GROMACS 的高性能，同时也没有考虑非一致内存访问（non-uniform memory access, NUMA）[1]。

作者提到，虽然文中基准测试扩展到数百万个原子，但更大规模的模拟在 GROMACS 与 LAMMPS 等软件中通过域分解算法运行；未来的 Molly 版本可能实现这些方法，并允许单次模拟运行在多张 GPU 上[1]。原文指出，MD 方法数十年来持续发展，这一趋势可能继续；机器学习原子间势（MLIP）的兴起拓宽了模拟所用函数形式的范围，从 DFT 到分子力学再到粗粒化模型[1]。作者认为，像 Molly 这样灵活且性能良好的模拟软件包，在开发新方法以及把这些方法提供给用户两方面都将发挥关键作用[1]。

原文说明，Molly 以宽松许可发布在 GitHub 仓库 JuliaMolSim/Molly.jl 中，复现文中结果的脚本也可在该仓库获得[1]。仓库的 LICENSE.md 文件声明该包采用 MIT “Expat” 许可证[24]。

## 参考资料

[1] Greener J G, Blanco-González A, Meitz E J, et al. Molly.jl: flexible, fast and differentiable molecular simulation. arXiv:2612.18790, 2026. https://arxiv.org/abs/2612.18790

[2] Abraham M J, Murtola T, Schulz R, et al. GROMACS: High performance molecular simulations through multi-level parallelism from laptops to supercomputers. SoftwareX, 2015, 1–2: 19–25. https://doi.org/10.1016/j.softx.2015.06.001

[3] Thompson A P, Aktulga H M, Berger R, et al. LAMMPS - a flexible simulation tool for particle-based materials modeling at the atomic, meso, and continuum scales. Computer Physics Communications, 2022, 271: 108171. https://doi.org/10.1016/j.cpc.2021.108171

[4] Eastman P, Galvelis R, Peláez R P, et al. OpenMM 8: Molecular Dynamics Simulation with Machine Learning Potentials. The Journal of Physical Chemistry B, 2024, 128: 109–116. https://doi.org/10.1021/acs.jpcb.3c06662

[5] Case D A, et al. Recent Developments in Amber Biomolecular Simulations. Journal of Chemical Information and Modeling, 2025, 65: 7835–7843. https://doi.org/10.1021/acs.jcim.5c01063

[6] Doerr S, Majewski M, Pérez A, et al. TorchMD: A Deep Learning Framework for Molecular Simulations. Journal of Chemical Theory and Computation, 2021, 17: 2355–2363. https://doi.org/10.1021/acs.jctc.0c01343

[7] Schoenholz S S, Cubuk E D. JAX, M.D. A framework for differentiable physics. Journal of Statistical Mechanics: Theory and Experiment, 2021, 2021(12): 124016. https://doi.org/10.1088/1742-5468/ac3ae9

[8] Wang X, Li J, Yang L, et al. DMFF: An Open-Source Automatic Differentiable Platform for Molecular Force Field Development and Molecular Dynamics Simulation. Journal of Chemical Theory and Computation, 2023, 19: 5897–5909. https://doi.org/10.1021/acs.jctc.2c01297

[9] Bezanson J, Edelman A, Karpinski S, Shah V B. Julia: A Fresh Approach to Numerical Computing. SIAM Review, 2017, 59: 65–98. https://doi.org/10.1137/141000671

[10] Besard T, Foket C, De Sutter B. Effective Extensible Programming: Unleashing Julia on GPUs. IEEE Transactions on Parallel and Distributed Systems, 2019, 30: 827–841. https://doi.org/10.1109/TPDS.2018.2872064

[11] Churavy V. KernelAbstractions.jl. Zenodo. https://doi.org/10.5281/zenodo.4021259

[12] Greener J G. Differentiable simulation to develop molecular dynamics force fields for disordered proteins. Chemical Science, 2024, 15: 4897–4909. https://doi.org/10.1039/D3SC05230C

[13] Greener J G. Reversible molecular simulation for training classical and machine-learning force fields. Proceedings of the National Academy of Sciences of the United States of America, 2025, 122: e2426058122. https://doi.org/10.1073/pnas.2426058122

[14] Blanco-González A, Schulze T K, Rovers E, Greener J G. Training a force field for proteins and small molecules from scratch. Chemical Science, 2026. https://doi.org/10.1039/D6SC02874H

[15] Martínez L. CellListMap.jl: Efficient and customizable cell list implementation for calculation of pairwise particle properties within a cutoff. Computer Physics Communications, 2022, 279: 108452. https://doi.org/10.1016/j.cpc.2022.108452

[16] van Duin A C T, Dasgupta S, Lorant F, Goddard W A. ReaxFF: A Reactive Force Field for Hydrocarbons. The Journal of Physical Chemistry A, 2001, 105: 9396–9409. https://doi.org/10.1021/jp004368u

[17] Smith J S, Isayev O, Roitberg A E. ANI-1: an extensible neural network potential with DFT accuracy at force field computational cost. Chemical Science, 2017, 8: 3192–3203. https://doi.org/10.1039/C6SC05720A

[18] Moses W, Churavy V. Instead of Rewriting Foreign Code for Machine Learning, Automatically Synthesize Fast Gradients. In: Advances in Neural Information Processing Systems 33 (NeurIPS), 2020: 12472–12485. https://arxiv.org/abs/2010.01709

[19] Shirts M R, Chodera J D. Statistically optimal analysis of samples from multiple equilibrium states. The Journal of Chemical Physics, 2008, 129: 124105. https://doi.org/10.1063/1.2978177

[20] Lidmar J. Improving the efficiency of extended ensemble simulations: The accelerated weight histogram method. Physical Review E, 2012, 85: 056708. https://doi.org/10.1103/PhysRevE.85.056708

[21] Predescu C, Snarski M, Robinson-Mosher A, et al. Times Square Sampling: An Adaptive Algorithm for Free Energy Estimation. Journal of Computational and Graphical Statistics, 2024, 33: 1073–1083. https://doi.org/10.1080/10618600.2023.2291108

[22] Robo M T, Hayes R L, Ding X, Pulawski B, Vilseck J Z. Fast free energy estimates from λ-dynamics with bias-updated Gibbs sampling. Nature Communications, 2023, 14: 8515. https://doi.org/10.1038/s41467-023-44208-9

[23] Monti S, Corozzi A, Fristrup P, et al. Exploring the conformational and reactive dynamics of biomolecules in solution using an extended version of the glycine reactive force field. Physical Chemistry Chemical Physics, 2013, 15: 15062–15077. https://doi.org/10.1039/C3CP51931G

[24] Molly.jl LICENSE.md. GitHub. https://raw.githubusercontent.com/JuliaMolSim/Molly.jl/master/LICENSE.md

## Others

应该是20年，我刚开始做模拟的时候，就曾关注到这个包，julia做的MD引擎，当时觉得很新鲜。现在觉得，似乎有些“奇怪”。他们能坚持到现在，可以说还真是不容易。以前可能有弥补Julia在计算生物学、计算化学方面生态缺失的责任，现在，就很难说这个生态定位到底应该如何了。其实Julia本身给我的感觉就很奇怪，一言难尽。现在AI时代，Julia本身语言的优势又还有多少呢？要玩速度，上GROMACS，要玩定制化，上python生态里面的OpenMM。当然，现在其实也不需要人去写代码了，要玩，指挥agent去写就行了。

祝好~