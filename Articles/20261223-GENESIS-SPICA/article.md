# JCTC | GENESIS-SPICA：在 GENESIS 中实现 SPICA/pSPICA 粗粒化模型

**题目**：《在 GENESIS 中实现 SPICA/pSPICA 粗粒化模型用于大规模分子动力学模拟》（*Implementation of SPICA/pSPICA Coarse-Grained Models in GENESIS for Large-Scale Molecular Dynamics Simulations*）
**期刊**：*Journal of Chemical Theory and Computation*（JCTC，ACS），2026 年，22（24）：13700–13710
**发表时间**：2026 年 11 月 30 日在线发表；2026 年 12 月 22 日刊于第 22 卷第 24 期
**第一作者**：Jaewoon Jung（Theoretical Molecular Science Laboratory, RIKEN Pioneering Research Institute；Computational Biophysics Research Team, RIKEN Center for Computational Science）、Ryo Urano（Research Institute for Interdisciplinary Science, Okayama University）；原文以 # 标注两人贡献相同，为共同第一作者
**通讯作者**：Wataru Shinoda（Research Institute for Interdisciplinary Science, Okayama University；shinoda@okayama-u.ac.jp）、Yuji Sugita（Theoretical Molecular Science Laboratory, RIKEN Pioneering Research Institute；Computational Biophysics Research Team, RIKEN Center for Computational Science；Department of Physics, The University of Tokyo；sugita@riken.jp）
**DOI**：10.1021/acs.jctc.6c01657　**PMID**：43226581
**版权与许可**：© 2026 The Authors，CC BY-NC-ND 4.0

## 摘要

高性能计算和模拟软件的快速发展显著扩大了生物分子模拟可及的时间与空间尺度。粗粒化（CG）模型通过减少自由度进一步扩展了模拟能力，使大型生物组装体的模拟能够覆盖更长的时间尺度。作者介绍了 GENESIS-SPICA，这是 SPICA 粗粒化力场及其极性水变体（pSPICA）在 GENESIS 软件中的高性能实现。该实现准确复现了使用成熟模拟软件包获得的结果，表明 SPICA 框架在 GENESIS 中具有可靠性与一致性。

作者进一步报告，与常规的单时间步方案相比，多时间步（MTS）积分显著提高了计算性能。脂质双分子层与蛋白组装体的基准模拟验证了该实现在多种生物分子体系中的稳定性与稳健性。GENESIS-SPICA 将 GENESIS 的高并行效率与 SPICA 的物理精度相结合，使病毒颗粒、膜融合过程等大规模生物现象得以在此前不可及的时间与空间尺度上进行模拟。

![graphical_abstract](figures/graphical_abstract.png)

**图摘要｜** GENESIS-SPICA 将 SPICA 粗粒化力场与 GENESIS 的 MPI/OpenMP 混合并行及温度、压强计算相结合。

## 1. 研究背景与问题

分子动力学（molecular dynamics, MD）模拟已成为在原子分辨率下阐明生物过程分子基础的重要工具[1][2]。模拟算法与高性能计算（high-performance computing, HPC）的发展显著扩展了生物分子模拟可及的时间与空间尺度，但在生物学相关的时间尺度上模拟大型生物分子体系仍是一项主要挑战[1]。作者指出，全原子（all-atom, AA）模拟虽然精度高，模拟跨微秒时间尺度的大型体系却需要极大的计算资源；这一限制主要源于捕获快速原子振动所需的极小积分时间步（1–2 fs）[1]。粗粒化（coarse-grained, CG）建模通过减少自由度降低每个时间步的力计算量，消除快速原子振动后允许更大的积分时间步；作者报告，CG 模拟在保留基本结构与热力学特征的同时，可将空间与时间尺度相对 AA MD 扩展一至两个数量级[1][3][4]。

在现有 CG 力场中，作者将 SPICA（Surface Property fItting Coarse-grAined）力场描述为在计算效率与物理精度之间提供了有吸引力的平衡[1]。SPICA 最初针对非离子表面活性剂开发[5]，随后扩展到离子表面活性剂[6]、磷脂与胆固醇[7]。近年针对氨基酸的扩展引入弹性网络模型（elastic network model, ENM）与依赖二级结构的骨架参数，使膜蛋白与内在无序蛋白（intrinsically disordered protein, IDP）的模拟成为可能[8][9]。pSPICA 作为 SPICA 的极性水变体，通过固定的有效偶极表示引入水的极性，作者称其能准确描述膜电穿孔与离子渗透过程[10]。作者指出，这些 CG 模型特别适合研究 AA 模拟仍难以触及的大型软物质与生物分子体系，如脂双层、病毒衣壳、包膜病毒与脂质纳米颗粒（lipid nanoparticle, LNP）[1]。

这类复杂体系的准确模拟不仅需要物理上可靠的 CG 模型，也需要能够高效利用现代 HPC 架构的高可扩展 MD 软件；作者认为，CG 模型的科学价值在很大程度上取决于其在大规模并行引擎中的实现[1]。GENESIS（GENeralized Ensemble SImulation System）是为满足这类需求而设计的模拟系统[11][12]。其 SPDYN 引擎专门针对大规模 MD 模拟优化，采用 MPI/OpenMP 混合并行方案[13]；原文报告，GENESIS 已在多个超级计算平台上表现出良好的可扩展性，包括在 Fugaku 超级计算机上对 16 亿原子体系进行高吞吐模拟[14]。该软件还通过扩展时间步提供稳健的温度与压强控制[15][16][17]，并支持多种增强采样方法；它兼容 CHARMM 与 AMBER 等常用力场[1]。

该文在 GENESIS 中实现了 SPICA 与 pSPICA 两种 CG 力场，称为 GENESIS-SPICA[1]。原文说明，这一实现把 SPICA 力场的物理保真度与 GENESIS 的高并行效率结合起来；作者通过与已有的 LAMMPS-SPICA 模拟比较来验证实现，评估多时间步（multiple time-step, MTS）积分带来的性能提升，并展示该框架在病毒衣壳、包膜病毒颗粒与脂质纳米颗粒等大型生物分子体系中的适用性[1]。作者总结称，GENESIS-SPICA 显著提升了 SPICA 模拟的计算效率与可扩展性，相比 LAMMPS 等常规实现，可以更高效地对复杂生物组装体进行长时间、大规模模拟[1]。

## 2. SPICA 与 pSPICA 粗粒化力场

### 2.1 模型概览与映射方案

SPICA 与 pSPICA 是系统化的 CG 模型，参数化目标是复现生物分子体系的实验热力学与界面性质[1]。在这两种力场中，分子通常采用每个 CG 粒子代表三到四个重原子的分辨率，具体映射取决于各分子的化学官能团与拓扑结构[1][8]。原文指出，力场参数已针对水、离子、表面活性剂、磷脂、胆固醇、蛋白质以及较新的核酸等多种分子体系开发[1][18]，参数化同时针对表面与界面张力、密度、溶剂化或转移自由能以及参考全原子模拟的结构分布[1]。

### 2.2 SPICA：非极性水模型

在标准 SPICA 力场中，三个水分子由一个不带电的 CG 粒子表示，静电相互作用使用较高的相对介电常数（$\varepsilon_{\mathrm{r}} = 80$）计算，以隐式方式计入溶剂对静电的屏蔽[1]。非键相互作用采用两种 Lennard-Jones（LJ）势函数形式：LJ9–6 势用于所有标准非键相互作用，LJ12–4 势专门用于涉及水分子的相互作用[1]。长程静电在 LAMMPS 中采用 particle–particle particle-mesh（PPPM）方法计算，在 GENESIS 中则采用平滑粒子网格 Ewald（smooth particle mesh Ewald, SPME）方法计算，网格间距为 5 Å[1][19]。

键合相互作用在 SPICA 与 pSPICA 中相同，包括谐振势形式的键伸缩与键角弯曲[1]。刚性或平面基团（例如芳香环与甾醇基团）的扭转相互作用采用 CHARMM 类型的余弦级数描述，核酸体系使用谐振非正常二面角势以维持平面性与手性[1]。为防止脂质等分子中的键角出现人为塌缩，当由两个键相连的粒子靠近至 LJ9–6 势的能量最小距离（$r_{\mathrm{min}}$）以内时，体系会施加 1–3 校正项[1]。蛋白质与双链 DNA 的结构完整性则由 ENM 的简谐弹簧维持，弹簧力常数通常取 1.195 kcal/mol/Å²，截断距离为 9 Å[1]。

### 2.3 pSPICA：极性水模型

pSPICA 针对原始 SPICA 水表示的不足，显式引入水的偶极[1][10]。在 pSPICA 中，水由两个相互作用位点 WO 与 WH 表示，两者通过刚性约束连接：WO 位点参与 LJ 相互作用并带部分电荷，WH 位点带相反电荷但不参与 LJ 相互作用，两站点之间的间距产生永久偶极矩[1]。由于极化被显式处理，有效相对介电常数降低至 $\varepsilon_{\mathrm{r}} = 3.2$，需要更细的网格间距（2 Å）以维持精度；除 LJ9–6 与 LJ12–4 势外，pSPICA 还引入一种仅用于 WO–WO 相互作用的 LJ12–5 势[1]。作者认为，这种处理对准确描述依赖局部静电环境的现象十分重要，例如膜电穿孔、带电脂质聚集体的形态表征以及伴随水链形成的亲水片段渗透[1][10]。

## 3. 在 GENESIS 中的实现

### 3.1 并行计算架构

SPICA 与 pSPICA 力场在 GENESIS 的 SPDYN 引擎中实现，采用中点单元（midpoint cell）域分解方案[1][13]。模拟体系按 MPI 进程数在空间上分解，每个子域再细分为更小的单元（cell）[1]。作者说明，为确保相邻单元之间 ENM 相互作用的正确计算，每个空间方向上的最小单元尺寸至少设为邻居列表截断距离（$r_{\mathrm{c}}$）的 0.75 倍[1]。图 1 给出了 GENESIS 在 SPICA/pSPICA 模型下的域分解示意：子域数与 MPI 进程数相同，每个子域进一步划分为更小的 cell[1]。

![fig1](figures/fig1.png)

**图 1｜** GENESIS 在 SPICA/pSPICA 模型下的域分解：子域数与 MPI 进程数相同，每个子域进一步划分为更小的单元（cell）；图中标出了 MPI 分配的子域、cell、边界 cell 与 $1.5r_{\mathrm{c}}$

### 3.2 积分方案与多时间步

GENESIS 使用速度 Verlet（velocity Verlet）算法更新第 $i$ 个粒子的动量 $\mathbf{p}_i$ 与坐标 $\mathbf{r}_i$[1]。对于 MTS 积分，总力被分解为快力与慢力两部分：$\mathbf{F}_i = \mathbf{F}_{\mathrm{slow},i} + \mathbf{F}_{\mathrm{fast},i}$；快力分量每个 $\delta t$ 计算一次，慢力分量每 $n$ 步更新一次，对应更大的时间间隔 $\Delta t = n\delta t$[1]。作者指出，为在扩展时间步下维持数值稳定性，瞬时温度 $T$ 与压强 $P$ 使用定义在不同积分区间上的动能估计量计算，即 $N_{\mathrm{f}} k_{\mathrm{B}} T = \frac{4}{3} K_{\mathrm{half}}(t) + \frac{2}{3} K_{\mathrm{full}}(t)$，$P = \frac{2K_{\mathrm{half}}(t) + \text{维里项 }\mathrm{Virial}(t)}{3V}$[1][15][16]。作者说明，GENESIS 对瞬时温度与压强的准确评估使其能够采用较大的时间步[1]。在粗粒化模拟中，MTS 积分通过降低通信密集相互作用的计算频率，在维持结构与动力学性质稳定的同时降低计算成本[1]。验证与性能基准中使用了 $\delta t = 10$ fs、$\Delta t = 50$ fs 的 MTS 设置，验证中还使用了 $\delta t = 10$ fs、$\Delta t = 20$ fs 的设置[1]。

### 3.3 解析键约束

标准 SPICA 模型不使用键约束，pSPICA 则需要对极性水对（WO–WH）施加刚性键约束[1]。原文说明，GENESIS 对该约束采用解析求解，不经过迭代过程：受约束坐标 $\mathbf{r}_1^{\mathrm{c}}$ 与 $\mathbf{r}_2^{\mathrm{c}}$ 满足 $|\mathbf{r}_1^{\mathrm{c}} - \mathbf{r}_2^{\mathrm{c}}|^2 = d^2$（$d$ 为固定键长），受约束坐标用未受约束坐标与上一时间步的坐标表示，代入后得到关于拉格朗日乘子 $\lambda_{12}$ 的二次方程[1]。这种解析处理消除了迭代约束算法的开销；在温度与压强评估中，每个 WO–WH 水对被视作一个约束组[1][17]。

### 3.4 邻居列表与静电优化

为针对不同相互作用类型优化性能，作者为每一种互斥的 LJ 势函数形式（9–6、12–4 与 12–5）分别构建邻居列表[1]。对于 SPICA，静电相互作用使用专门的邻居列表，把计算限制在数量相对较少的带电粒子上；同时采用网格间距为 5 Å 的粗粒子网格 Ewald（particle mesh Ewald, PME）方法，并仅对带电物种进行电荷分配，从而降低倒空间计算成本[1]。对于 pSPICA，极性水模型涉及更多带电位点，因此采用标准的高密度邻居列表以及间距更细（2 Å）的高性能 PME 实现[1]。两种模型都结合了局域点对点通信与三维域分解快速傅里叶变换（fast Fourier transform, FFT）方案[1][20]。

### 3.5 输入文件准备与 SPICA-tools

GENESIS-SPICA 模拟使用自动化工作流把全原子结构转换为 CG 表示（图 2）[1]。转换由 SPICA-tools 工具集完成[1][21]，该工具集负责坐标映射、拓扑与 ENM 生成、模拟输入生成（结构文件 .psf、拓扑与参数文件 .rtf 与 .prm、ENM 索引与参数文件 .ndx 与 .prm）以及控制文件生成（包含推荐参数的 .inp 文件）[1]。随后由 SPDYN 引擎执行模拟，生成轨迹（.dcd）、重启（.rst）与日志文件[1]。

![fig2](figures/fig2.png)

**图 2｜** GENESIS-SPICA 分子动力学模拟的工作流：全原子结构数据（.pdb）经 SPICA-tools 生成 CG 模型输入（拓扑 .rtf、CG 坐标 .pdb、结构 .psf、ENM .prm/.ndx、参数 .prm、模拟控制 .inp），再由 spdyn 执行 MD 模拟并输出 .rst 与 .dcd

## 4. 实现验证与数值稳定性

为验证 GENESIS 中的 SPICA 实现，作者比较了含 128 个脂质的 DOPC（1,2-二油酰-sn-甘油-3-磷酸胆碱）双分子层体系的结构与动力学性质，并以 LAMMPS 的参考模拟作为对照[1]。作者报告，在 5 fs 的时间步下，GENESIS 复现的每个脂质的面积（area per lipid, APL）与双分子层厚度同 LAMMPS 结果高度一致[1]。随着积分时间步增大，GENESIS 保持了数值稳定性，把时间步从 5 fs 增至 15 fs 只引起 APL 与双分子层厚度的可忽略变化[1]。采用 MTS 积分（实空间每 10 fs、倒空间每 50 fs，即 $\delta t = 10$ fs、$\Delta t = 50$ fs）同样没有显著影响平衡结构性质（图 3a 与 3b）[1]。

相比之下，LAMMPS 在 5 fs 与 15 fs 时间步的模拟之间表现出明显的 APL 漂移，超过 0.3 Å²，双分子层厚度也发生相应变化[1]。作者认为，GENESIS 中观察到的更高稳定性可能源于其对瞬时温度与压强的准确评估[1][15][16]。原文还报告，在标准 SPICA 模型中把 PME 网格间距从 2 Å 增至 5 Å，结构性质没有可辨别的变化（Figure S1a 与 S1b）[1]。

在 pSPICA 模型中，水由带电相互作用位点表示，静电相互作用更为重要[1]。原文报告，使用 2 Å 的 PME 网格间距与 5 fs 时间步时，GENESIS 与 LAMMPS 给出的双分子层厚度值几乎相同，APL 差异保持在 0.1 Å² 以内[1]。与标准 SPICA 模型一致，GENESIS 在时间步增大至 15 fs 时以及在 MTS 积分（$\delta t = 10$ fs、$\Delta t = 50$ fs）下均保持结构性质稳定，没有观察到显著的结构偏差（图 3c 与 3d）[1]。LAMMPS 则随着时间步增大表现出 APL 的系统性升高与厚度的降低[1]。作者指出，pSPICA 在两者之间的轻微偏差（Figure S1c 与 S1d）表明 pSPICA 模拟对 PME 网格间距与静电计算的准确性更为敏感[1]。

![fig3](figures/fig3.png)

**图 3｜** GENESIS 与 LAMMPS 在不同时间步下对 DOPC 双分子层体系计算的热力学量：（a）使用 5 Å PME 网格间距的 SPICA 模型每个脂质的面积与（b）双分子层厚度；（c）使用 2 Å PME 网格间距的 pSPICA 模型每个脂质的面积与（d）双分子层厚度

为评估实现的动力学行为，作者计算了 DOPC 脂质双分子层在结构分析所覆盖时间步范围内的横向扩散系数；扩散系数由 500 ns 生产模拟的轨迹对均方位移（mean square displacement, MSD）随时间作线性拟合得到[1]。原文报告，对于 SPICA 与 pSPICA，GENESIS 得到的扩散系数与 LAMMPS 对应值吻合良好，相对于 $\delta t = 5$ fs 时的 LAMMPS 参考值偏差小于 10%（表 1）[1]。作者据此认为，GENESIS 实现准确保留了 SPICA 与 pSPICA 力场的结构与动力学行为[1]。

**表 1　DOPC 脂质双分子层的横向扩散系数（单位：$10^{-11}$ m²/s）**

| 力场 | $\delta t$ (fs) | $\Delta t$ (fs) | GENESIS | LAMMPS |
|---|---:|---:|---:|---:|
| SPICA | 5 | 5 | 8.37 ± 0.01 | 8.91 ± 0.01 |
| SPICA | 8 | 8 | 8.58 ± 0.01 | 8.62 ± 0.02 |
| SPICA | 10 | 10 | 8.45 ± 0.01 | 8.60 ± 0.01 |
| SPICA | 15 | 15 | 8.83 ± 0.01 | 8.80 ± 0.01 |
| SPICA | 10 | 20 | 9.05 ± 0.01 | – |
| SPICA | 10 | 50 | 8.95 ± 0.01 | – |
| pSPICA | 5 | 5 | 5.87 ± 0.01 | 6.05 ± 0.01 |
| pSPICA | 8 | 8 | 6.02 ± 0.01 | 6.04 ± 0.01 |
| pSPICA | 10 | 10 | 5.95 ± 0.01 | 5.90 ± 0.01 |
| pSPICA | 15 | 15 | 6.07 ± 0.02 | 6.74 ± 0.03 |
| pSPICA | 10 | 20 | 6.16 ± 0.00 | – |
| pSPICA | 10 | 50 | 6.04 ± 0.00 | – |

注：表中“–”表示没有对应的 LAMMPS 数据；作者在性能基准部分说明 LAMMPS 不支持 MTS 积分[1]。

原文还考察了更大体系的长时间稳定性：对含 3,800 个 POPC（1-棕榈酰-2-油酰-sn-甘油-3-磷酸胆碱）脂质的双分子层进行了 5 μs 模拟，以检验 GENESIS-SPICA 的稳定性；Figure S2 显示 GENESIS 中的 MTS 积分在微秒时间尺度上同样稳定[1]。为验证能量计算，作者比较了 α-突触核蛋白（α-synuclein）与 3,800 个 POPC 脂质双分子层的单点势能（Table S2）：除静电能量外，GENESIS 与 LAMMPS 的各能量分量值几乎相同；静电能量差异主要来自静电计算方案的不同，LAMMPS 使用 PPPM，GENESIS 使用平滑 PME[1][19]。

原文还考察了六个 IDP 的结构系综，对每个 IDP 进行 1 μs MD 模拟并比较平均回转半径（radius of gyration, $R_{\mathrm{g}}$），结果列于 Table S3[1]。这六个 IDP 选自先前 SPICA 力场测试研究，包括两个重复单元的 Histatin-5（Hst52）、ACTR 的激活结构域（ACTR）、大肠杆菌素 N 的 T 结构域（ColNT）、hnRNPA1 的低复杂度结构域（A1）、TonB 依赖受体的 plug 结构域（FhuA）以及 Tau 的缺失突变体（K19）[1]。作者报告，这些 IDP 的平均 $R_{\mathrm{g}}$ 值与实验值相近，与 SPICA 的 LAMMPS 实现结果一致[1][9]。

## 5. 应用示例

作者选用三类代表性生物分子体系展示 GENESIS-SPICA 的应用：脊髓灰质炎病毒衣壳、空乙型肝炎病毒（hepatitis B virus, HBV）包膜体系，以及包封双链 DNA 的脂质纳米颗粒[1]。这些体系分别涉及大型蛋白组装体、蛋白–脂质耦合的包膜病毒以及核酸–脂质组装体，用于考察 SPICA 力场与 GENESIS-SPICA 在异质、百万粒子级组装体中的稳定性与适用性[1]。

### 5.1 脊髓灰质炎病毒衣壳

大型蛋白组装体（例如病毒衣壳）同时考验力场稳定性与模拟性能[1]。作者模拟了一个完整的脊髓灰质炎病毒（poliovirus）衣壳，由 240 个蛋白亚基组成，组织为 60 个原聚体（protomer），每个原聚体包含 VP1、VP2、VP3 与 VP4；初始衣壳模型取自先前研究，体系包含 751,351 个 CG 粒子（图 4a）[1][8][22]。体系经 10,000 步最速下降能量最小化、300 ps 含退火的 NVT 平衡与 2.5 ns 的 NPT 平衡后，在 5 fs 时间步与各向同性压强耦合下进行生产模拟[1]。

在 400 ns 的模拟过程中，全局结构指标的时间演化显示衣壳结构保持稳定[1]。如图 4b 所示，骨架均方根偏差（root-mean-square deviation, RMSD）在初始弛豫阶段升高，并在约 10 ns 后达到约 5 Å 的平台，表明蛋白–蛋白相互作用使衣壳整体结构得以稳定维持[1]。为评估局部结构涨落，作者把一个代表性原聚体中 VP1–VP4 亚基的均方根涨落（root-mean-square fluctuation, RMSF）曲线与参考全原子模拟结果比较（图 4c）；CG 模拟复现了 AA 模拟的总体 RMSF 趋势，作者认为这表明 SPICA 模型捕捉到了衣壳蛋白的基本集体柔性[1][22]。作者据此认为，GENESIS-SPICA 能够对大型生物分子组装体进行长时间的稳定模拟[1]。

![fig4](figures/fig4.png)

**图 4｜** 脊髓灰质炎病毒衣壳的模拟：（a）CG 脊髓灰质炎病毒衣壳快照，原聚体中的蛋白分别着色为 VP1（蓝）、VP2（绿）、VP3（黄）与 VP4（红），水与离子为清晰起见已省略；（b）衣壳骨架 RMSD 的时间进程；（c）一个原聚体中四个蛋白（VP1–VP4）的逐残基 RMSF 曲线，比较 AA 与 CG 模拟

### 5.2 空 HBV 包膜体系

包膜病毒同时包含大型蛋白组装体与脂质膜，因此比仅含蛋白的组装体更具挑战性[1]。为评估 SPICA 力场在这类异质体系中的表现，作者模拟了一个空乙型肝炎病毒（HBV）包膜，其中包含约 370 个 HBV 表面（S）蛋白（图 5a）；体系由 POPC 脂质双分子层包膜及嵌入其中的 S 蛋白二聚体组成，初始构型取自先前研究[1][23]。体系经 10,000 步能量最小化、350 ps NVT 平衡与 5 ns NPT 平衡后进行生产模拟[1]。

HBV 包膜在整个模拟过程中保持结构稳定：如图 5b 所示，回转半径在初始弛豫阶段迅速收敛，并稳定在约 21.3 nm，在随后的微秒尺度模拟中几乎保持恒定[1]。图 5c 给出了在轨迹最后 500 ns 上平均的径向电子密度剖面；该剖面采用与先前工作相同的流程计算，脂质双分子层包膜（红色条）位于距粒子中心约 23 nm 处，作者报告该结果与实验测定的 HBV 包膜电子密度剖面吻合良好[1][23]。作者据此认为，GENESIS-SPICA 能够对大型蛋白–脂质组装体进行稳定的长时间模拟，并准确再现实验观察到的结构特征[1]。

![fig5](figures/fig5.png)

**图 5｜** HBV 包膜体系的模拟：（a）CG HBV 包膜快照，包膜蛋白以范德华表示并着色为紫色，POPC 脂质以球棍模型表示，水与离子为清晰起见已省略；（b）回转半径 $R_{\mathrm{g}}$ 的时间序列；（c）以包膜质心为原点的径向电子密度剖面，在模拟最后 500 ns 上平均；红色条表示脂质双分子层包膜的大致位置

### 5.3 脂质纳米颗粒体系

为评估 GENESIS-SPICA 对核酸–脂质组装体的适用性，原文对包封短双链（double-stranded, ds）DNA 分子的脂质纳米颗粒进行了 MD 模拟[1]。模拟体系采用 Singh 等人报道的大规模 LNP 配方模型，包含可电离脂质 DLin-MC3-DMA（DMCD，即质子化的 MC3）、1,2-二硬脂酰-sn-甘油-3-磷酸胆碱（DSPC）、胆固醇（CHL1）与 dsDNA，dsDNA 的结构由 ENM 维持[1][18][24]。体系构建在边长 82.6 nm 的立方盒中，包含约 146 万个脂质与核酸珠子（DMCD：768,000；DSPC：174,000；CHL1：439,000；DNA 碱基：78,000）以及约 500 万个水珠子[1]。为表示可电离脂质的质子化状态，体系在酸性条件（pH 5）下建模；NPT 模拟在 310 K 与 1 atm 下进行 200 ns，起始构型取自先前研究[1][24]。

为表征 LNP 的内部组织，作者在 1.0 nm 网格上计算局部脂质分数，即各脂质物种密度相对于总脂质密度的归一化值，水被排除在该分析之外：$f_{\mathrm{lipid}} = \frac{\rho_{\mathrm{lipid}}}{\rho_{\mathrm{DSPC}} + \rho_{\mathrm{DMCD}} + \rho_{\mathrm{CHL1}}}$，其中 $\rho$ 为各物种以 beads/nm³ 为单位的数密度[1]。图 6a 显示，pH 5 下的阳离子 LNP 中，绿色 DMCD 与红色 DSPC 形成凝聚基质，通过 DMCD 与 DNA 之间的静电相互作用包封黄色的 DNA 载荷；尽管存在这种静电凝聚，结构中仍包含大量充水区域（因快照中省略了水而表现为空隙），表明 LNP 并未形成均匀致密的核心[1]。

脂质组分分数分析显示，DSPC 与 DMCD 在 LNP 结构内存在明显的空间分离（图 6b）[1]。原文报告，DSPC 富集区域（红色等值线）主要位于外层壳区，形成包裹粒子核心的保护层；DMCD 富集区域（绿色等值线）则集中在中心区域，并与核酸载荷共定位[1]。作者认为，这种核–壳结构提示了功能上的区室化：可电离脂质 DMCD 促进核心内核酸的复合，中性脂质 DSPC 则有助于界面处的结构稳定性[1]。作者总结这些验证与应用结果时指出，GENESIS 对 SPICA 力场的实现能够在复杂组装体中维持结构稳定性，而多时间步积分在不损害稳定性的前提下显著提高了计算效率[1]。

![fig6](figures/fig6.png)

**图 6｜** LNP 的结构组织：（a）CG LNP 快照，组分着色为 DSPC（红）、DMCD（绿）、胆固醇（灰）与 dsDNA（黄），水与离子为清晰起见已省略；（b）LNP 最大截面处的水密度与脂质组分分布；该视图垂直于最短主轴，显示最宽的椭圆截面，坐标以脂质与 DNA 分子的质心为中心，显示范围为 ±40 nm；蓝色表示以 particles/nm³ 为单位的水数密度，红色与绿色等值线分别表示 DSPC 与 DMCD 富集边界，定义为局部脂质分数 ≥50%

## 6. 性能基准

为评估 GENESIS-SPICA 实现的计算效率，作者对三个代表性体系进行了基准测试：其一为含 3,800 个脂质的 POPC 双分子层（SPICA），包含 509,202 个 CG 粒子，位于 360 × 360 × 355 Å³ 的模拟盒中；其二为对应的 pSPICA 双分子层体系，包含 1,300,360 个 CG 粒子，位于 387 × 387 × 383 Å³ 的模拟盒中；其三为含 8 个脊髓灰质炎病毒衣壳的体系（SPICA），包含 6,010,808 个 CG 粒子，位于边长约 783 Å 的立方模拟盒中[1]。

原文评估了两种积分方案：使用 $\delta t = 10$ fs 的标准速度 Verlet 积分，以及实空间使用 $\delta t = 10$ fs、倒空间使用 $\Delta t = 50$ fs 的 MTS 积分[1]。基准测试在 Fugaku（Armv8.2-A SVE 512-bit 架构，每节点 48 核）与 RIKEN Hokusai（Intel Xeon Max 处理器，1.9 GHz，每节点 112 核）两个平台上进行[1]。原文说明，由于 LAMMPS 不支持 MTS 积分，LAMMPS 的基准测试仅限使用 $\delta t = 10$ fs 的标准速度 Verlet 方案[1]。

基准结果见图 7[1]。原文报告，在 Fugaku 上，GENESIS 在所有进程数下都持续优于 LAMMPS：使用标准速度 Verlet 积分时，吞吐量达到 LAMMPS 的 2 倍以上；采用 MTS 积分后，GENESIS 相对 LAMMPS 基线的加速最高达到 4 倍[1]。在 RIKEN Hokusai 上观察到类似趋势，GENESIS 使用 MTS 积分时的性能比 LAMMPS 高 2 倍以上[1]。作者据此认为，这些结果展示了 GENESIS-SPICA 的高并行效率，也体现了 MTS 积分在大规模 CG 模拟中的有效性[1]。

![fig7](figures/fig7.png)

**图 7｜** 在（a）Fugaku 与（b）RIKEN Hokusai 上，3,800 个 POPC 脂质双分子层（SPICA 与 pSPICA）以及 8 个脊髓灰质炎病毒衣壳（SPICA）的基准性能；$N$ 表示 CG 粒子单元数

## 7. 讨论与作者指出的局限

### 7.1 实现结果

作者认为，SPICA 与 pSPICA 力场在 GENESIS 中的实现成功复现了 LAMMPS 所得的结构与动力学行为；两者在膜结构性质与脂质扩散上的密切吻合，体现了该实现在非极性水模型与极性水模型下的正确性与稳健性[1]。作者把 GENESIS 实现的一项主要优势归结为对温度与压强的准确评估，以及为 CG 模拟提供 MTS 积分[1]。准确的温度与压强评估使 MD 模拟能够采用更大的时间步；MTS 方案通过降低通信密集相互作用的计算频率，在维持结构与动力学性质稳定的同时显著降低计算成本[1]。作者指出，$\delta t = 10$ fs、$\Delta t = 50$ fs 的 MTS 积分在 SPICA 与 pSPICA 膜体系中均未引入明显的结构偏差[1]。

作者认为，性能基准进一步显示了 GENESIS-SPICA 在大规模模拟中的计算优势[1]。在多个硬件平台上，GENESIS 持续优于 LAMMPS，采用 MTS 积分后性能差距进一步扩大；对长程相互作用主导的百万级 CG 粒子体系，这些改进尤为重要，而高效并行与稳定的扩展时间步积分相结合，使研究者能够在实际计算资源下开展显著更长的模拟[1]。作者还把 SPICA 模拟中更高的时间步稳定性归因于 CG 模型固有的平滑能量面：粗粒化去除了高频原子运动并采用更软的等效力势，因此可以使用比全原子模拟更大的积分时间步；不过作者同时指出，数值稳定性仍由体系中最快的集体运动支配，特别是脂质与水动力学[1]。作者认为，该时间步组合在计算效率与物理精度之间提供了实用平衡[1]。

### 7.2 当前局限与未来展望

作者说明了当前 SPICA 力场的一项局限：LJ 相互作用参数并未对所有粒子对提供，因此粗粒化分子模型无法全部在同一次模拟中组合使用[1]。SPICA-tools 的 setup_gns 工具会在准备阶段自动检测此类不兼容性；因此，模拟的适用性还取决于所有粒子类型之间是否存在相容的相互作用参数[1]。作者还指出，SPICA 参数主要针对生理条件下的实验与全原子参考数据优化，其在显著不同的温度或压强下的可迁移性可能有限[1]。

与标准 SPICA 模型相比，pSPICA 由于水相互作用位点更多、倒空间静电计算成本更高，需要明显更多的计算资源；在典型膜模拟中，其计算成本约为非极性 SPICA 模型的七倍[1]。作者指出，这部分额外成本应结合所关心的物理过程来考虑：当水的显式介电响应对所研究机制并不关键时，标准 SPICA 通常提供计算效率更高的选择；当水对局部电场或带电基团的取向响应在机制上很重要时，pSPICA 则特别有优势，例如膜电穿孔、水缺陷介导的渗透以及多肽诱导的膜孔形成[1][10][25][26]。作者据此认为，只有当水的显式偶极响应在所研究过程中起关键作用时，pSPICA 的更高成本才是合理的[1]。

作者指出的另一项当前局限是，折叠蛋白目前由 ENM 表示，而 Gō-like 模型等替代的结构偏置方案尚未得到支持[1][27][28]。ENM 适用于天然折叠基本保持完整的体系，但限制了大幅构象重排的应用；内在无序蛋白则可使用 SPICA 已有的骨架参数建模，无需 ENM[1]。作者强调，把 SPICA 蛋白模型扩展到替代的结构偏置方案并不直接，因为其依赖二级结构的骨架非键相互作用是与蛋白–蛋白、蛋白–水以及蛋白–膜相互作用一同优化的[1][9]；若用 Gō-like 模型允许更宽幅度的构象重排，则需要谨慎验证并可能重新参数化，仅替换 ENM 并不足够[1]。

原文还指出，目前 GENESIS 中的 SPICA 与 pSPICA 实现针对 CPU 架构优化，已在 Fugaku 等主要基于 CPU 的超级计算机上表现出较高的并行可扩展性；建立这一 CPU 框架对于验证算法稳定性（尤其是 MTS 积分与 PME 计算）是必要的[1]。作者认为，GPU 加速预计将进一步提升单节点与混合性能效率，未来开发工作将包括在 GENESIS 中实现 SPICA 与 pSPICA 力场的 GPU 版本[1]。

作者总结称，尽管存在上述局限，把 SPICA 与 pSPICA 集成到 GENESIS 中显著扩展了粗粒化生物分子模拟可及的空间与时间尺度[1]。高效并行算法、稳定的 MTS 积分与物理上准确的 CG 力场相结合，使现代超级计算平台上的数百万粒子生物体系模拟成为可能，该框架为膜重塑、病毒组装与核酸递送系统等复杂生物分子现象的大规模模拟提供了基础[1]。

## 8. 结论

作者在结论中总结，该研究在 GENESIS 中实现了 SPICA 与 pSPICA 粗粒化力场，即 GENESIS-SPICA[1]。与 LAMMPS 参考模拟的验证表明，该实现在脂质双分子层体系中给出了一致的结构与动力学性质，并在扩展时间步与 MTS 积分下表现稳定[1]。作者报告，GENESIS-SPICA 在现代 HPC 平台上取得了明显高于 LAMMPS 的计算效率，与 MTS 积分结合时尤为如此；该框架已成功应用于病毒衣壳、乙型肝炎病毒包膜与含核酸的脂质纳米颗粒，展示了对数百万粒子级异质组装体的稳定模拟[1]。作者认为，这些结果使 GENESIS-SPICA 成为一个可扩展且物理上可靠的大规模粗粒化分子动力学模拟平台，可在超出常规全原子模拟可及范围的时空尺度上研究复杂生物分子现象[1]。

## 9. 代码与数据可用性

作者的数据可用性声明指出，所有用于复现该研究结果的具体模拟输入文件（包括初始结构、拓扑文件与控制脚本）已在 Zenodo 公开，记录 DOI 为 10.5281/zenodo.23723802，采用 CC-BY-4.0 许可[1][29]。该数据集的记录说明，这些输入文件与 GENESIS 2.2 完全兼容[29]。GENESIS 的源代码以 LGPLv3 许可发布在 GitHub[30]；该仓库的 v2.2.0 与 v2.2.1 发布标签中已包含 SPICA/pSPICA 的相关源文件[30]。输入文件生成所用的 SPICA-tools 以 MIT 许可发布[21]。

## 参考资料

[1] Jung J, Urano R, Zhang Y, Miyazaki Y, Shinoda W, Sugita Y. Implementation of SPICA/pSPICA Coarse-Grained Models in GENESIS for Large-Scale Molecular Dynamics Simulations. Journal of Chemical Theory and Computation, 2026, 22(24): 13700–13710. https://doi.org/10.1021/acs.jctc.6c01657

[2] Beck T L, Carloni P, Asthagiri D N. All-Atom Biomolecular Simulation in the Exascale Era. Journal of Chemical Theory and Computation, 2024, 20(5): 1777–1782. https://doi.org/10.1021/acs.jctc.3c01276

[3] Pak A J, Voth G A. Advances in coarse-grained modeling of macromolecular complexes. Current Opinion in Structural Biology, 2018, 52: 119–126. https://doi.org/10.1016/j.sbi.2018.11.005

[4] Joshi S Y, Deshmukh S A. A review of advancements in coarse-grained molecular dynamics simulations. Molecular Simulation, 2021, 47(10–11): 786–803. https://doi.org/10.1080/08927022.2020.1828583

[5] Shinoda W, DeVane R, Klein M L. Coarse-grained molecular modeling of non-ionic surfactant self-assembly. Soft Matter, 2008, 4(12): 2454–2462. https://doi.org/10.1039/b808701f

[6] Shinoda W, DeVane R, Klein M L. Coarse-grained force field for ionic surfactants. Soft Matter, 2011, 7(13): 6178–6186. https://doi.org/10.1039/c1sm05173c

[7] Seo S, Shinoda W. SPICA Force Field for Lipid Membranes: Domain Formation Induced by Cholesterol. Journal of Chemical Theory and Computation, 2019, 15(1): 762–774. https://doi.org/10.1021/acs.jctc.8b00987

[8] Kawamoto S, Liu H, Miyazaki Y, et al. SPICA Force Field for Proteins and Peptides. Journal of Chemical Theory and Computation, 2022, 18(5): 3204–3217. https://doi.org/10.1021/acs.jctc.1c01207

[9] Yamada T, Miyazaki Y, Harada S, et al. Improved Protein Model in SPICA Force Field. Journal of Chemical Theory and Computation, 2023, 19(23): 8967–8977. https://doi.org/10.1021/acs.jctc.3c01016

[10] Miyazaki Y, Okazaki S, Shinoda W. pSPICA: A Coarse-Grained Force Field for Lipid Membranes Based on a Polar Water Model. Journal of Chemical Theory and Computation, 2020, 16(1): 782–793. https://doi.org/10.1021/acs.jctc.9b00946

[11] Jung J, Mori T, Kobayashi C, et al. GENESIS: a hybrid-parallel and multi-scale molecular dynamics simulator with enhanced sampling algorithms for biomolecular and cellular simulations. WIREs Computational Molecular Science, 2015, 5(4): 310–323. https://doi.org/10.1002/wcms.1220

[12] Jung J, Yagi K, Tan C, et al. GENESIS 2.1: High-Performance Molecular Dynamics Software for Enhanced Sampling and Free-Energy Calculations for Atomistic, Coarse-Grained, and Quantum Mechanics/Molecular Mechanics Models. The Journal of Physical Chemistry B, 2024, 128(25): 6028–6048. https://doi.org/10.1021/acs.jpcb.4c02096

[13] Jung J, Mori T, Sugita Y. Midpoint cell method for hybrid (MPI+OpenMP) parallelization of molecular dynamics simulations. Journal of Computational Chemistry, 2014, 35(14): 1064–1072. https://doi.org/10.1002/jcc.23591

[14] Jung J, Kobayashi C, Kasahara K, et al. New parallel computing algorithm of molecular dynamics for extremely huge scale biological systems. Journal of Computational Chemistry, 2021, 42(4): 231–241. https://doi.org/10.1002/jcc.26450

[15] Jung J, Kobayashi C, Sugita Y. Optimal Temperature Evaluation in Molecular Dynamics Simulations with a Large Time Step. Journal of Chemical Theory and Computation, 2019, 15(1): 84–94. https://doi.org/10.1021/acs.jctc.8b00874

[16] Jung J, Kobayashi C, Sugita Y. Kinetic energy definition in velocity Verlet integration for accurate pressure evaluation. The Journal of Chemical Physics, 2018, 148(16): 164109. https://doi.org/10.1063/1.5008438

[17] Jung J, Sugita Y. Group-based evaluation of temperature and pressure for molecular dynamics simulation with a large time step. The Journal of Chemical Physics, 2020, 153(23): 234115. https://doi.org/10.1063/5.0027873

[18] Singh A P, Tanaka H, Miyazaki Y, Shinoda W. SPICA Force Field for Nucleic Acids and Its Application to Lipid Nanoparticles. The Journal of Physical Chemistry B, 2025, 129(31): 7939–7950. https://doi.org/10.1021/acs.jpcb.5c01729

[19] Essmann U, Perera L, Berkowitz M L, et al. A smooth particle mesh Ewald method. The Journal of Chemical Physics, 1995, 103(19): 8577–8593. https://doi.org/10.1063/1.470117

[20] Jung J, Kobayashi C, Imamura T, Sugita Y. Parallel implementation of 3D FFT with volumetric decomposition schemes for efficient molecular dynamics simulations. Computer Physics Communications, 2016, 200: 57–65. https://doi.org/10.1016/j.cpc.2015.10.024

[21] SPICA-group/spica-tools. GitHub. https://github.com/SPICA-group/spica-tools

[22] Andoh Y, Yoshii N, Yamada A, et al. All-atom molecular dynamics calculation study of entire poliovirus empty capsids in solution. The Journal of Chemical Physics, 2014, 141(16): 165101. https://doi.org/10.1063/1.4897557

[23] Urano R, Shinoda W. Molecular Insight into the Hepatitis B Virus: Coarse-Grained Simulations of the Envelope–Capsid Complex. The Journal of Physical Chemistry Letters, 2026, 17(1): 77–82. https://doi.org/10.1021/acs.jpclett.5c03156

[24] Singh A P, Tanaka H, Miyazaki Y, et al. In Silico Study of Ionizable Lipid Nanoparticles Using the SPICA Force Field. Journal of Chemical Theory and Computation, 2025, 21(12): 6226–6238. https://doi.org/10.1021/acs.jctc.5c00498

[25] Miyazaki Y, Shinoda W. pSPICA Force Field Extended for Proteins and Peptides. Journal of Chemical Information and Modeling, 2024, 64(2): 532–542. https://doi.org/10.1021/acs.jcim.3c01611

[26] Miyazaki Y, Shinoda W. Cooperative antimicrobial action of melittin on lipid membranes: A coarse-grained molecular dynamics study. Biochimica et Biophysica Acta (BBA) - Biomembranes, 2022, 1864(9): 183955. https://doi.org/10.1016/j.bbamem.2022.183955

[27] Taketomi H, Ueda Y, Gō N. Studies on protein folding, unfolding and fluctuations by computer simulation. I. The effect of specific amino acid sequence represented by specific inter-unit interactions. International Journal of Peptide and Protein Research, 1975, 7(6): 445–459. https://doi.org/10.1111/j.1399-3011.1975.tb02465.x

[28] Clementi C, Nymeyer H, Onuchic J N. Topological and energetic factors: what determines the structural details of the transition state ensemble and "en-route" intermediates for protein folding? An investigation for small globular proteins. Journal of Molecular Biology, 2000, 298(5): 937–953. https://doi.org/10.1006/jmbi.2000.3693

[29] Jung J, Urano R, Zhang Y, et al. Simulation input files for "Implementation of SPICA/pSPICA Coarse-Grained Models in GENESIS for Large-Scale Molecular Dynamics Simulations". Zenodo, 2026. https://doi.org/10.5281/zenodo.23723802

[30] genesis-release-r-ccs/genesis. GitHub. https://github.com/genesis-release-r-ccs/genesis

## Others

祝好~