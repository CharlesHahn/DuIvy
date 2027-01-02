# JCIM | PyMNPBEM：GPU 加速的金属纳米颗粒边界元模拟

**题目**：《PyMNPBEM：GPU 加速的金属纳米颗粒边界元模拟》（*PyMNPBEM: GPU-Accelerated Boundary Element Simulations of Metallic Nanoparticles*）
**期刊**：*Journal of Chemical Information and Modeling*（JCIM，ACS），2026 年
**发表时间**：2026 年 12 月 17 日在线发表（ASAP 状态，暂无卷期页码）
**第一作者**：Jaekak Yoo（Department of Chemistry, University of Illinois Urbana-Champaign；Hanyang YK Intercollege, Hanyang University）
**通讯作者**：Stephan Link（slink@illinois.edu）、Christy F. Landes（cflandes@illinois.edu），均为 University of Illinois Urbana-Champaign（Department of Chemistry；Link 另属 Department of Electrical and Computer Engineering，Landes 另属 Department of Electrical and Computer Engineering 与 Department of Chemical and Biomolecular Engineering）
**DOI**：10.1021/acs.jcim.6c03250　**PMID**：43203091

## 摘要

作者介绍了 PyMNPBEM，这是一种开源的 Python 实现，采用边界元方法模拟金属纳米颗粒，并可选用 GPU 加速。通过切换执行后端，边界元方法的核心线性代数运算可在 CPU 或 GPU 上执行，无需重构算法。PyMNPBEM 提供 CPU、单 GPU 和多 GPU 三种执行模式，GPU 上可使用单精度或双精度算术。

CPU 后端与双精度 GPU 后端的计算结果在机器精度范围内与 MATLAB 参考结果一致。单精度 GPU 后端在单块 GPU 上运行时，速度提高约两个数量级；加速比随体系规模增大而提高，在各观测量上的加速表现一致。PyMNPBEM 通过复现单颗金纳米立方体和相互耦合的金纳米立方体的散射光谱得到验证，这些光谱由单粒子暗场光谱法测得；该工具还解析出了偶极与间隙等离激元模式。PyMNPBEM 可通过脚本接口和图形用户界面使用，能够在开源 Python 环境中对等离激元纳米结构进行系统性的大规模模拟。

（引自期刊发表版摘要[1]）

![graphical_abstract](figures/graphical_abstract.png)

**图摘要｜** PyMNPBEM 用边界元网格表示金属纳米颗粒表面，并以 GPU 加速计算光谱、偶极响应、近场和电子能量损失谱（EELS）。

## 1. 引言

PyMNPBEM[1] 是金属纳米颗粒边界元方法（boundary element method, BEM）工具箱 MNPBEM（metal nanoparticle boundary element method）的开源 Python 实现，在保留原数值公式与类结构的前提下为 BEM 核心的线性代数加入了 GPU 加速。金属纳米颗粒的光学性质由其尺寸、形状、组成与表面结构决定[2]，光与颗粒相互作用驱动导带电子集体振荡，形成局域表面等离激元共振（localized surface plasmon resonance, LSPR），使等离激元纳米材料在传感、光热与光催化等方向得到应用[3][4][5]。这些性质对颗粒几何高度敏感，需要在单个纳米结构的层面上分析[6]。时域有限差分（finite-difference time-domain, FDTD）与离散偶极近似（discrete dipole approximation, DDA）等电磁建模方法可直接计算特定几何的光谱[7][8]；实际纳米颗粒偏离理想几何，组装体中决定耦合的颗粒间隙又难以为标准电子显微学的二维投影所分辨[9]，模拟与实验因此互为补充：实测光谱与电子显微图像约束模型几何，模拟则给出测量无法提供的表面电荷分布与近场等信息。由显微图像建立的初始几何很少能直接复现实测光谱，需反复调整直至模拟与实测一致；精修后的几何也给出了显微图像未能分辨的结构细节估计，但每一步都要对许多彼此接近的候选几何做波长分辨的模拟，计算量很大[10]。

BEM 把麦克斯韦方程组改写为边界积分方程，仅离散颗粒表面，无需离散整个体积；作者指出，这种表面离散使 BEM 具有较高的计算效率，BEM 因此在金属纳米颗粒 LSPR 的麦克斯韦求解器中得到广泛使用[11]。该方法的精度取决于边界元的尺寸，可通过细化网格并与 Mie 理论等解析解比较来评估[1]。MNPBEM 工具箱实现了这一方法，作者称其已成为纳米颗粒等离激元研究中使用最广泛的 BEM 软件包之一[1]。MNPBEM 为平面波与偶极激发提供准静态与延迟求解器[12]，包含基底与分层介质[13]，并可计算远场截面、近场、表面电荷与 LSPR 引起的偶极衰减率[12]。除光学激发外，BEM 也描述快电子对等离激元的激发，即电子能量损失谱（electron energy loss spectroscopy, EELS）所探测的过程：聚焦电子束从颗粒附近或穿过颗粒，电子损失的能量以纳米级空间分辨率描绘等离激元模式，包括不与光耦合的模式[14]。在 BEM 中，电子束作为外部激发进入，感应表面电荷与电流给出损失概率[11]；MNPBEM 在准静态与延迟求解器中均实现了这一方法[15]。

作者指出，MNPBEM 有两个方面有待解决。MNPBEM 用商业软件 MATLAB 编写，这一专有环境的可及性有限，与开源科学生态的结合也少；MATLAB 的并行与图形处理器（graphics processing unit, GPU）功能需要单独购买许可，其原生二进制输出也必须先转换才能用于开源工具，扩大研究规模与共享结果因而都有实际开销。另一方面，MNPBEM 的全部计算都在中央处理器（central processing unit, CPU）上运行，而 BEM 核心的稠密矩阵组装与下上（lower-upper, LU）分解适合现代 GPU 的大规模并行；对这类三级基本线性代数子程序（level-3 basic linear algebra subprogram, BLAS）操作，CuPy 等数组编程接口已提供高度优化的 GPU 库，CuPy 的接口与 NumPy 保持一致[16]。由于格林函数依赖波长，每个光谱点都需分别进行稠密组装与分解，实际限制来自求解器的吞吐量：一次完整光谱扫描能考察多少个彼此接近的几何，取决于求解速度。在不改变公式的前提下解除这一限制，构成了 GPU 加速实现的动机[1]。

论文报告的 PyMNPBEM 在 CPU、单 GPU 与多 GPU 硬件上提供三种执行模式，GPU 上可选单精度（FP32）或双精度（FP64）算术，并配备图形用户界面（graphical user interface, GUI）。CPU 与 FP64 GPU 后端与参考 MATLAB 结果匹配到机器精度，FP32 GPU 后端在单块 NVIDIA RTX A6000 GPU 上把耦合的金纳米球基准最多加速 84 倍。作者还用 PyMNPBEM 模拟单颗金纳米立方体与基底支撑的二聚体的散射光谱，复现了单粒子暗场光谱测得的散射谱；作者表示，PyMNPBEM 把波长分辨 BEM 模拟的成本降低近两个数量级，同时保持与既有 MNPBEM 工作流程的完全兼容。

## 2. 方法

### 2.1 BEM 公式与观测量

PyMNPBEM 沿用原 MNPBEM 工具箱的边界元公式[12]。麦克斯韦方程组被改写为定义在颗粒边界上的表面电荷 $\sigma$ 与表面电流 $\mathbf{h}$ 的表面积分方程，求解可在准静态或完全延迟区域进行[11]。给定激发后，程序在边界元之间计算格林函数及其表面导数，据此构造系统矩阵，做 LU 分解并求解 $\sigma$ 与 $\mathbf{h}$，再由这些表面量得到全部观测量；原文以 $k = 2\pi/\lambda$ 表示真空波数，以 $n_{\mathrm{b}} = \sqrt{\varepsilon_{\mathrm{medium}}}$ 表示周围介质的折射率。

对于平面波激发，远场截面由光学定理与辐射功率计算：消光截面由入射偏振与前向散射振幅给出，散射截面由表面电荷与电流产生的远场在立体角上积分，吸收截面为两者之差。对于偶极激发，衰减率相对自由空间值 $\Gamma_0 = \frac{4}{3}n_{\mathrm{b}} k^3$ 的偏离由偶极矩与偶极位置处感应场的虚部给出，辐射衰减率则由辐射功率得到。对于电子束激发，EELS 损失概率分为表面与体相两部分，表面部分在原子单位下由精细结构常数 $\alpha$、玻尔半径 $a_0$、哈特里能量 $E_{\mathrm{h}}$、电子速度 $v$、颗粒内外电子束标量势以及表面电流的轴向分量 $h_z$ 计算。任意点的近场由入射场与表面源重构，形式为 $\begin{aligned}\mathbf{E}(\mathbf{r}) &= \mathbf{E}_0(\mathbf{r}) \\ &+ \oint \mathrm{d}S' [ikG(\mathbf{r},\mathbf{r}')\mathbf{h}(\mathbf{r}') \\ &- \nabla G(\mathbf{r},\mathbf{r}')\sigma(\mathbf{r}')]\end{aligned}$，其中 $G$ 为嵌入介质的延迟格林函数。

基底与分层环境通过 Sommerfeld 分层介质公式处理：每一层表示为半无限平面介质，无需离散化为颗粒；分层体系的反射格林函数被直接并入延迟 BEM 求解器，因此颗粒—基底相互作用无需额外的表面离散即可包含在内。

### 2.2 Python 实现与 GPU 加速

PyMNPBEM 在 CPU、单 GPU 与多 GPU 硬件上提供三种执行模式，各模式的差别仅在于每个计算阶段的执行位置。它保留了 MNPBEM 原有的类结构与数值公式，包括 Base、BEM、Greenfun、Material、Mesh2d、Mie、Particles 与 Misc 等类[12]。数组运算以 NumPy 接口表达，使同一代码可运行在 CPU 与 GPU 后端上[17]。CPU 模式在 NumPy 与 SciPy 上运行[17][18]，性能关键的例程由 numba 加速[19]，这些例程分为四组：自由空间格林函数积分核覆盖准静态与延迟的标量、矢量格林函数及其表面导数；系统矩阵组装把格林函数块组合成相互作用矩阵；Sommerfeld 插值例程对基底反射格林函数的预计算表做复数双线性与三线性插值；自适应交叉近似按 MNPBEM 的设计为迭代求解器构建层级矩阵的低秩块[20]。

GPU 后端基于 CuPy 构建[16]：格林函数组装部分转移到 GPU，系统矩阵构造、LU 分解与观测量评估全部在 GPU 上完成，FP64 与 FP32 执行通过同一代码路径获得；多 GPU 模式面向系统矩阵超出单块 GPU 显存的体系。对相邻边界元之间的格林函数积分，PyMNPBEM 原样沿用 MNPBEM 的做法[12]：用相同的相对截断（三个边界元半径）选出需要精细积分的单元对，并采用相同的三条积分规则，即 28 点三角形求积、以配置点（collocation point）为中心的极坐标积分（径向与角向积分点数相同）以及对延迟格林函数的五阶泰勒展开。由于积分点与权重相同，两种实现只在浮点运算顺序上有别，差异处于舍入误差量级；作者指出，唯一的例外是某个单元对的间距恰好落在细化截断处，此时计算距离的舍入可能使两个代码对该单元对作出不同处理。

### 2.3 基准测试设置

性能基准在 NVIDIA RTX A6000 GPU 与 AMD EPYC-7543 CPU 上进行，使用两个规模递增的体系：单颗 50 nm 金球，离散为 2,884 个边界元（$K = 1$）；四颗这样的金球组成的线性链，相邻球表面间距 10 nm，共 11,536 个边界元（$K = 4$）。金采用 Johnson 与 Christy 的介电函数[21]，环境为真空。作者用延迟 BEM 求解器测量远场光谱、偶极衰减率、EELS 损失与近场四类观测量的每波长墙钟时间（wall time），以运行在同一 CPU 上的参考 MATLAB 实现（MATLAB R2025b）为基准，双方 CPU 后端均限制为单线程以便公平比较。数值准确性也针对同一体系与 MATLAB MNPBEM 比较[12]：对每个观测量，计算相对 MATLAB 参考结果的偏差，并在 550、600 与 650 nm 上取平均。

### 2.4 纳米立方体模拟

金纳米立方体的光学性质用完全延迟的 BEM 求解器计算，颗粒为水（$n = 1.33$）中的金，介电函数采用 Johnson 与 Christy 的测量[21]。单体为边长 47 nm、边缘圆化参数 0.2 的圆角立方体，在 2 nm 的目标单元尺寸下离散为 3,168 个边界元，并对近对角格林函数项做精细积分；它置于氧化铟锡（indium tin oxide, ITO）基底上，接触配置与二聚体相同，使两种体系对颗粒—基底耦合的处理一致。单体的消光、散射与吸收光谱在 476–855 nm 范围内以 100 个波长间隔计算。二聚体由两个相同的圆角立方体组成，间隙为 0.6 nm，共 6,336 个边界元，置于 ITO 基底（$\varepsilon = 3.88$）上；基底通过 Sommerfeld 分层介质公式作为半无限平面半空间纳入，二聚体与基底直接接触（间隙参数 0.001 nm），光谱在 500–1000 nm 范围内计算。

### 2.5 纳米立方体样品制备

实验用金纳米立方体按此前报道的方法经种子介导生长制备并做了修改[22]。先用冰浴中的 NaBH₄ 还原 HAuCl₄ 制备十六烷基三甲基溴化铵（cetyltrimethylammonium bromide, CTAB）包覆的金种子，再用抗坏血酸将其生长为约 10 nm 的十六烷基三甲基氯化铵（cetyltrimethylammonium chloride, CTAC）包覆纳米球种子。把 HAuCl₄ 加入含 CTAC、NaBr、抗坏血酸与纳米球种子的生长液，得到金纳米立方体，再经反复离心与在 CTAC 溶液中再分散纯化。向纯化后的纳米立方体溶液引入十二烷基硫酸钠（sodium dodecyl sulfate, SDS），随后离心并在 CTAC 中再分散，即组装成纳米立方体二聚体；阴离子表面活性剂 SDS 部分屏蔽 CTAC 包覆纳米立方体的正表面电荷，从而通过静电相互作用诱导受控聚集。除 CTAC 购自东京化成工业（Tokyo Chemical Industry）外，所有试剂均购自 Sigma-Aldrich 并按收到状态使用；全程使用去离子水（>18.0 MΩ·cm）。

### 2.6 暗场光谱测量

单粒子暗场散射光谱在自行搭建的装置上采集，装置基于倒置显微镜（Zeiss Axio Observer D1m）。样品用卤素灯（Zeiss HAL 100）经油浸暗场聚光镜聚焦到基底上照明，散射光由空气物镜（Zeiss EC Epiplan-Neofluar 50×，数值孔径 0.8）收集，随后通过 20 μm 狭缝，在光谱仪（Princeton Instruments Acton SP2150i）中由 300 线/mm 光栅（500 nm 闪耀波长）色散，并由耦合的电荷耦合器件相机（Princeton Instruments PIXIS 400）记录，光谱仪—相机组件安装在平移台上以采集高光谱数据立方体。

## 3. 结果与讨论

### 3.1 PyMNPBEM 概览

图 1a 给出 PyMNPBEM 的模拟工作流，它沿用原 MNPBEM 工具箱从颗粒定义到观测量评估的流程[12]。材料介电函数与几何被组合成 ComParticle 对象：介电函数可通过 Drude 模型、表列数据或自定义函数指定，并可选非局域响应；几何由形状、表面网格、边缘轮廓与基底定义。可选的非局域响应用 Luo 等人的模型[23]，把导带电子的流体力学描述映射为颗粒表面一层薄的人工介电层，该层的介电函数由纵向等离激元波数决定。给定平面波、振荡偶极或用于 EELS 的电子束激发后，BEM 求解器计算格林函数及其表面导数，组装系统矩阵并做 LU 分解；求解所得线性系统给出表面电荷与电流，由此得到远场截面、偶极衰减率、EELS 损失概率与近场分布等观测量。

图 1b 概括执行模式：CPU、单 GPU 与多 GPU 模式只在各阶段的执行位置上不同。CPU 模式在 NumPy 与 SciPy 上运行并借助 numba 加速[17][18][19]；GPU 后端基于 CuPy[16]，可选双精度（FP64，complex128）或单精度（FP32，complex64）。在 GPU 模式下，格林函数组装部分转移到 GPU，系统矩阵构造、LU 分解与观测量评估全部在 GPU 上完成；多 GPU 模式还把格林函数组装分布到多块 GPU 上，并依赖 cuSolverMg 做稠密 LU 分解[24]，从而能够处理超出单块 GPU 显存的系统矩阵。

![fig1](figures/fig1.png)

**图 1｜** PyMNPBEM 的流程，它是 MNPBEM 的 GPU 加速 Python 实现。（a）工作流：材料的介电函数 $\varepsilon(\lambda)$（Drude、表列数据或自定义，可选非局域响应）与几何（形状、网格、边缘轮廓、基底）构成 ComParticle；对给定的平面波、偶极或用于 EELS 的电子束激发，BEM 求解器计算格林函数 $G$ 及其表面导数 $F$、$H_{\mathrm{in}}$ 与 $H_{\mathrm{out}}$，组装系统矩阵并做 LU 分解，求解 $A\mathbf{x} = \mathbf{b}$ 得到表面电荷与电流 $\sigma$，再由 $\sigma$ 得到观测量。方框颜色表示各阶段在 CPU（蓝）、GPU（橙）或 CPU/GPU（棕）上运行。（b）CPU、单 GPU 与多 GPU 三种执行模式下各阶段的后端配置，GPU 上可选单精度或双精度算术：各行为 Python CPU 后端（NumPy/SciPy 与 numba）、双精度单 GPU 后端（CuPy，complex128）、单精度单 GPU 后端（CuPy，complex64）与 Python 多 GPU 后端（格林函数组装分布于多块 GPU，cuSolverMg 为超出单块 GPU 显存的矩阵提供稠密 LU 分解）。填充格表示该阶段运行的位置（蓝为 CPU，橙为 GPU），标为 CPU/GPU（棕）的格表示部分计算转移到 GPU。

### 3.2 基准测试与验证

作者报告，在单块 NVIDIA RTX A6000 GPU 上，PyMNPBEM 相对 MATLAB 参考实现最多把 BEM 模拟加速 84 倍。性能基准在两个规模递增的体系上进行：单颗 50 nm 金球（$K = 1$，2,884 个边界元，图 2a）与四颗这样的金球组成的线性链（表面间距 10 nm，$K = 4$，11,536 个边界元，图 2b）。在两个基准体系的代表性光谱中，链中的耦合把消光峰从 508 nm 红移到 528 nm，并把 10 nm 间隙中的场提高到入射振幅的 14.6 倍。

图 2c–f 给出 550、600 与 650 nm 处四类观测量的每波长墙钟时间；由于每个波长的成本由系统矩阵的构造与分解决定，而系统矩阵的规模只取决于网格大小，这些时间可代表完整波长扫描。对于较大的 $K = 4$ 体系，FP32 GPU 后端比 MATLAB 参考快 67 至 84 倍，其中近场为 67 倍、EELS 损失为 84 倍，FP64 GPU 后端快 13 至 16 倍；按线程逐一比较，Python CPU 实现与 MATLAB 参考速度相当，为后者的 0.8 至 1.0 倍。作者因此指出，这里报告的加速来自 GPU，实现本身并未带来额外加速。

加速比随体系增大而增大，并在四类观测量上保持一致；作者解释，这与四类观测量共享同一稠密线性代数核心有关。体系的表面积与边界元尺寸 $h$ 决定边界元数 $N$：对线性尺寸为 $L$ 的颗粒，$N$ 随 $(L/h)^2$ 变化，并随颗粒数线性增加。尖锐边缘与狭窄间隙需要比光滑表面更小的 $h$，所需单元尺寸因而取决于结构复杂度；颗粒越大，达到相同精度所需的 $h$ 也越小。内存随 $N^2$ 增长、LU 分解随 $N^3$ 增长，$N$ 直接决定计算成本。在作者的基准中，$N$ 从 $K = 1$ 到 $K = 4$ 增加四倍，CPU 实现的每波长墙钟时间增加 56 至 59 倍，接近 $N^3$ 标度预期的 64 倍。

![fig2](figures/fig2.png)

**图 2｜** 四类观测量上的 GPU 加速，用延迟 BEM 求解器评估耦合的金纳米球团簇（RTX A6000 GPU 对比 EPYC-7543 CPU）。（a）单颗粒基准几何：一颗 50 nm 金球（$K = 1$，2,884 个边界元）；（b）耦合基准几何：四颗 50 nm 金球组成的线性链，表面间距 10 nm（$K = 4$，11,536 个边界元）；（c–f）远场光谱（c）、偶极衰减率（d）、EELS 损失（e）与近场（f）的每波长墙钟时间，比较 MATLAB CPU、Python CPU、Python GPU（FP64）与 Python GPU（FP32）；每幅图中浅色柱表示 $K = 1$，实心柱表示 $K = 4$，柱上标注相对 MATLAB CPU 的加速比。在最大网格（$K = 4$）下，Python GPU 比 MATLAB CPU 快 67 至 84 倍（FP32）与 13 至 16 倍（FP64），Python CPU 的速度与 MATLAB 相当（0.8 至 1.0 倍）；加速随体系增大而增大，并在四类观测量上保持一致。

除基准所用的球之外，PyMNPBEM 可通过三角形与四边形边界元网格处理任意形状，作者以球、棒、立方体与圆环为例展示。这些网格可来自内置形状，可由二维多边形与设定厚度及边缘圆化的边缘轮廓组合而成，也可由用户提供封闭曲面网格的顶点与面；用户还可把所得颗粒组合成二聚体、团簇与核壳结构。批处理封装 pymnpbem_simulation 还可读入形状文件，把用户在网格上以立方体体积单元绘制的任意结构转换为表面网格。

对于两个基准体系，Python CPU 与 FP64 GPU 后端把 MATLAB 参考结果复现到机器精度，所有观测量的相对偏差仅为 $10^{-13}$% 至 $10^{-11}$%，FP32 GPU 后端的偏差为 $10^{-3}$% 至 $10^{-1}$%。作者指出，FP32 的偏差远低于典型的实验不确定度，对论文研究的体系已经足够，但其大小与趋势取决于观测量与体系，并不遵循简单规律；作者建议针对具体应用先把 FP32 结果与 FP64 参考比较，确认精度足够后再采用 FP32。在与 MATLAB 的比较之外，作者还以 Mie 理论评估了 BEM 解本身的精度：对直径 50 至 200 nm、含 11,536 个边界元的金球，计算的消光截面与 Mie 理论在最大消光的 0.3% 至 4.3% 以内一致，且偏差随网格细化而减小。

作者指出，加速与数值准确性都来自只替换了执行后端：公式、离散化与求解逻辑均保持不变，算法本身无需重构。由于线性代数的工作精度可与公式独立选择，同一代码路径也支持 FP32 执行；FP32 把内存占用减半，并利用现代 GPU 更高的 FP32 吞吐量，因此 FP32 的加速更大。作者表示，这一做法在加速计算的同时保留了底层物理、FP64 下的数值行为以及与既有 MNPBEM 工作流程的完整兼容性。

作者同时指出，由于 PyMNPBEM 在不改变公式的前提下重新实现 MNPBEM，它也保留了 MNPBEM 的局限。PyMNPBEM 与 MNPBEM 共用的配置点法（collocation scheme）在求解边界积分方程时，对介电纳米颗粒的精度可能低于金属颗粒；PyMNPBEM 目前在迭代求解器中用稠密矩阵执行预条件所需的层级矩阵运算，该求解器因而比稠密直接求解器更慢、需要更多内存，论文报告的所有结果均使用稠密直接求解器得到。

### 3.3 实际应用

作者用 PyMNPBEM 复现了单颗金纳米立方体的远场光谱，以便与实验直接比较。如图 3a 所示，作者建模了一颗边长 47 nm 的圆角纳米立方体，置于 ITO 基底上的水中，并用延迟 BEM 求解器计算其散射光谱；该求解器给出每个边界元上的表面电荷与电流。图 3b 显示在消光最大处（2.06 eV）计算的表面电荷实部，呈现纳米立方体的偶极等离激元模式。把表面电荷与电流代入远场表达式，由辐射功率得到散射截面，由光学定理得到消光截面，吸收截面取两者之差（图 3c）。作者用单粒子暗场散射光谱测量了同一几何的散射光谱；模拟谱形复现了测量结果，模拟共振比实测低 0.14 eV（图 3d）。颗粒与基底接触。

PyMNPBEM 也解析了间距很近的颗粒之间因耦合产生的复杂光谱结构。如图 3e 所示，作者建模了介电基底上两个相同立方体组成的二聚体，间隙为 0.6 nm。基底通过 PyMNPBEM 的 Sommerfeld 分层介质公式处理为具有 ITO 介电常数（$\varepsilon = 3.88$）的半无限半空间，二聚体与界面直接接触。图 3f 显示在 1.65 eV 计算的表面电荷实部局域在立方体之间的间隙中，指示纵向间隙模式；该间隙模式是颗粒间耦合产生的若干模式之一，它们共同塑造了远场光谱（图 3g）。模拟散射谱复现了实测谱形，模拟共振比实测低 0.12 eV（图 3h）。同一解还给出其余光谱特征的近场分布与表面电荷，以及同一二聚体的电子能量损失，这些量都无法从散射测量中获得。

![fig3](figures/fig3.png)

**图 3｜** 实际模拟示例：单颗纳米立方体与耦合的金纳米立方体二聚体的光学光谱与实验比较。上排（a–d）为单颗金纳米立方体单体；下排（e–h）为基底上的金纳米立方体二聚体。（a, e）模型几何：（a）ITO 基底上一颗圆角金纳米立方体（边长 47 nm）；（e）两个相同立方体相隔 0.6 nm 间隙，置于介电基底（ITO，$\varepsilon \approx 3.88$）上。（b, f）模拟表面电荷分布，归一化到最大值（色标 −1 至 +1）：单体（b）显示偶极模式，二聚体（f）显示电荷局域在间隙中，为纵向间隙模式的特征。（c, g）BEM 模拟远场光谱：消光（黑）、散射（蓝，虚线）与吸收（红，点线）截面。（d, h）实测（黑）与模拟（红，虚线）归一化散射光谱；为使共振与测量对齐，模拟光谱在（d）中蓝移 0.14 eV、在（h）中蓝移 0.12 eV。所有模拟使用延迟 BEM，金在 ITO 基底上的水中。

PyMNPBEM 还提供了图形用户界面，可在不写脚本的情况下运行同一工作流，界面按顺序组织为三步。如图 4a 所示，用户先配置计算环境，包括工作进程（worker）数、线程数与每个工作进程使用的 GPU 数，并载入材料介电函数。第二步指定结构、波长范围、介电函数与激发源；随后 BEM 求解器计算并存储每个边界元的 $\sigma$ 值，即表面电荷与电流（图 4b）。之后，存储的 $\sigma$ 值按用户需要，通过光学定理、辐射功率与近场的格林函数重构等关系后处理为不同观测量。图 4c 展示第三步：对表面电荷与电流进行分析与可视化，此处以金球的近场强度为例。当前界面支持平面波激发下的球、棒与立方体，并可评估光学截面（消光、散射与吸收）与近场强度；作者表示这些能力将在后续更新中继续扩展。任意几何（包括用户提供的表面网格）可通过脚本接口使用。

![fig4](figures/fig4.png)

**图 4｜** PyMNPBEM 的图形用户界面。界面引导用户完成三步工作流，此处以平面波激发下的 50 nm 金球为例。（a）计算环境设置：用户配置工作进程数、线程数与每个工作进程的 GPU 数，并载入材料介电函数。（b）模拟设置：指定结构（形状、材料与网格细化）、波长范围、介电函数与激发源（此处为指定偏振的平面波），并预览表面网格与折射率。（c）模拟输出的后处理：分析并可视化计算得到的观测量；此处显示 500 nm 处金球的近场强度 $|\mathbf{E}|^2$，左为线性色标、右为对数色标。

## 4. 结论

作者在结论中总结，PyMNPBEM 是 MNPBEM 工具箱的开源 Python 实现，带有 GPU 加速；作者用 Python 科学计算栈重新实现该工具箱，并把主导 BEM 计算的稠密线性代数放在 CPU 或 GPU 上执行，仅改变执行后端，无需重构算法。CPU 与 FP64 GPU 后端同 MATLAB 参考结果匹配到机器精度，FP32 GPU 后端在单块 NVIDIA RTX A6000 GPU 上加速最多达 84 倍，加速比随体系增大而增大，并在所选四类观测量上保持一致。用于单颗与耦合的金纳米立方体时，PyMNPBEM 复现了单粒子暗场光谱测得的散射光谱，并解析出偶极与间隙等离激元模式。作者预计，保持与既有 MNPBEM 工作流程兼容的 PyMNPBEM 可作为纳米光子学与等离激元学广泛研究的实用工具。

## 5. 数据与软件可用性

论文的数据与软件可用性声明指出，PyMNPBEM 的版本为 1.0.0，采用 GNU 通用公共许可证第 2 版或任何后续版本（GPL-2.0-or-later），代码公开于 https://github.com/LandesLinkLab/PyMNPBEM；批处理封装 pymnpbem_simulation 的版本为 0.1.0，采用 MIT 许可证，位于 https://github.com/LandesLinkLab/pymnpbem_simulation。依赖与安装说明见各仓库；MATLAB MNPBEM 的参考实现未在此重新分发。作者说明，论文报告的结果均可用发布的软件复现，支持结果的全部相关数据可向作者索取[1]。

## 参考资料

[1] Yoo J, Berwick R T, Oh H, Lin J, Kim J-M, Link S, Landes C F. PyMNPBEM: GPU-Accelerated Boundary Element Simulations of Metallic Nanoparticles. Journal of Chemical Information and Modeling, 2026. https://doi.org/10.1021/acs.jcim.6c03250

[2] Kelly K L, Coronado E, Zhao L L, Schatz G C. The Optical Properties of Metal Nanoparticles: The Influence of Size, Shape, and Dielectric Environment. The Journal of Physical Chemistry B, 2003, 107(3): 668–677. https://doi.org/10.1021/jp026731y

[3] Willets K A, Van Duyne R P. Localized Surface Plasmon Resonance Spectroscopy and Sensing. Annual Review of Physical Chemistry, 2007, 58: 267–297. https://doi.org/10.1146/annurev.physchem.58.032806.104607

[4] Linic S, Aslam U, Boerigter C, Morabito M. Photochemical transformations on plasmonic metal nanoparticles. Nature Materials, 2015, 14(6): 567–576. https://doi.org/10.1038/nmat4281

[5] Ali M R K, Wu Y, El-Sayed M A. Gold-Nanoparticle-Assisted Plasmonic Photothermal Therapy Advances Toward Clinical Application. The Journal of Physical Chemistry C, 2019, 123(25): 15375–15393. https://doi.org/10.1021/acs.jpcc.9b01961

[6] Hartland G V. Optical Studies of Dynamics in Noble Metal Nanostructures. Chemical Reviews, 2011, 111(6): 3858–3887. https://doi.org/10.1021/cr1002547

[7] Hao F, Nordlander P. Efficient dielectric function for FDTD simulation of the optical properties of silver and gold nanoparticles. Chemical Physics Letters, 2007, 446(1–3): 115–118. https://doi.org/10.1016/j.cplett.2007.08.027

[8] Draine B T, Flatau P J. Discrete-Dipole Approximation For Scattering Calculations. Journal of the Optical Society of America A, 1994, 11(4): 1491–1499. https://doi.org/10.1364/JOSAA.11.001491

[9] Halas N J, Lal S, Chang W-S, Link S, Nordlander P. Plasmons in Strongly Coupled Metallic Nanostructures. Chemical Reviews, 2011, 111(6): 3913–3961. https://doi.org/10.1021/cr200061k

[10] Egel A, Pattelli L, Mazzamuto G, Wiersma D S, Lemmer U. CELES: CUDA-accelerated simulation of electromagnetic scattering by large ensembles of spheres. Journal of Quantitative Spectroscopy and Radiative Transfer, 2017, 199: 103–110. https://doi.org/10.1016/j.jqsrt.2017.05.010

[11] García de Abajo F J, Howie A. Retarded field calculation of electron energy loss in inhomogeneous dielectrics. Physical Review B, 2002, 65(11): 115418. https://doi.org/10.1103/PhysRevB.65.115418

[12] Hohenester U, Trügler A. MNPBEM – A Matlab toolbox for the simulation of plasmonic nanoparticles. Computer Physics Communications, 2012, 183(2): 370–381. https://doi.org/10.1016/j.cpc.2011.09.009

[13] Waxenegger J, Trügler A, Hohenester U. Plasmonics simulations with the MNPBEM toolbox: Consideration of substrates and layer structures. Computer Physics Communications, 2015, 193: 138–150. https://doi.org/10.1016/j.cpc.2015.03.023

[14] Cherqui C, Thakkar N, Li G, Camden J P, Masiello D J. Characterizing Localized Surface Plasmons Using Electron Energy-Loss Spectroscopy. Annual Review of Physical Chemistry, 2016, 67: 331–357. https://doi.org/10.1146/annurev-physchem-040214-121612

[15] Hohenester U. Simulating electron energy loss spectroscopy with the MNPBEM toolbox. Computer Physics Communications, 2014, 185(3): 1177–1187. https://doi.org/10.1016/j.cpc.2013.12.010

[16] Okuta R, Unno Y, Nishino D, Hido S, Loomis C. CuPy: A NumPy-Compatible Library for NVIDIA GPU Calculations. In: Proceedings of Workshop on Machine Learning Systems (LearningSys) in the Thirty-first Annual Conference on Neural Information Processing Systems (NIPS), 2017. http://learningsys.org/nips17/assets/papers/paper_16.pdf

[17] Harris C R, Millman K J, van der Walt S J, Gommers R, Virtanen P, Cournapeau D, et al. Array programming with NumPy. Nature, 2020, 585(7825): 357–362. https://doi.org/10.1038/s41586-020-2649-2

[18] Virtanen P, Gommers R, Oliphant T E, Haberland M, Reddy T, Cournapeau D, et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. Nature Methods, 2020, 17(3): 261–272. https://doi.org/10.1038/s41592-019-0686-2

[19] Lam S K, Pitrou A, Seibert S. Numba: a LLVM-based Python JIT compiler. In: Proceedings of the Second Workshop on the LLVM Compiler Infrastructure in HPC (LLVM-HPC), 2015: 1–6. https://doi.org/10.1145/2833157.2833162

[20] Hohenester U. Making simulations with the MNPBEM toolbox big: Hierarchical matrices and iterative solvers. Computer Physics Communications, 2018, 222: 209–228. https://doi.org/10.1016/j.cpc.2017.08.010

[21] Johnson P B, Christy R W. Optical Constants of the Noble Metals. Physical Review B, 1972, 6(12): 4370–4379. https://doi.org/10.1103/PhysRevB.6.4370

[22] Park J-E, Lee Y, Nam J-M. Precisely Shaped, Uniformly Formed Gold Nanocubes with Ultrahigh Reproducibility in Single-Particle Scattering and Surface-Enhanced Raman Scattering. Nano Letters, 2018, 18(10): 6475–6482. https://doi.org/10.1021/acs.nanolett.8b02973

[23] Luo Y, Fernández-Domínguez A I, Wiener A, Maier S A, Pendry J B. Surface Plasmons and Nonlocality: A Simple Model. Physical Review Letters, 2013, 111(9): 093901. https://doi.org/10.1103/PhysRevLett.111.093901

[24] NVIDIA Corporation. cuSOLVER Library: cuSolverMg (Multi-GPU) API. CUDA Toolkit Documentation, 2024. https://docs.nvidia.com/cuda/cusolver/

## Others

祝好~