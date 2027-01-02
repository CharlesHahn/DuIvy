# JCTC | 长内在无序蛋白的 Martini 3 粗粒化模拟：力场基准

**题目**：《长内在无序蛋白的粗粒化模拟：Martini 3 力场基准》（*Coarse-Grained Simulations of Long Intrinsically Disordered Proteins: A Benchmark of Martini 3 Force Fields*）
**期刊**：*Journal of Chemical Theory and Computation*（JCTC，ACS），2026 年，22(24)：12993–13002（Letter）
**发表时间**：2026 年 12 月 8 日在线发表；2026 年 12 月 22 日刊出（第 22 卷第 24 期）
**第一作者**：Christina Goss（Max Planck Institute for Polymer Research；Max Planck School Matter to Life）
**通讯作者**：Camilo Aponte-Santamaría（Max Planck Institute for Polymer Research；apontec@mpipmainz.mpg.de）、Frauke Gräter（Max Planck Institute for Polymer Research；Max Planck School Matter to Life；graeter@mpip-mainz.mpg.de）
**DOI**：10.1021/acs.jctc.6c01441　**PMID**：43155043

## 摘要

作者认为，Martini 3 是一种非常适合在类细胞环境中模拟长内在无序蛋白（IDP）的力场。迄今，面向 IDP 的 Martini 3 变体大多仅在长度不超过 140 个氨基酸的较短 IDP 上接受过基准测试。作者开展了一项全面的基准测试，纳入长达 809 个氨基酸的 IDP，并比较了四种知名的 Martini 3 变体在模拟这些 IDP 时的表现。仅修改键合参数会产生过度紧实的构象，因而无法复现大 IDP 的实验回旋半径。相比之下，整体重标定相互作用参数（对高电荷长 IDP 包括调节静电相互作用）后，在所有受测长度尺度上都能得到可接受的紧实度。

![graphical_abstract](figures/graphical_abstract.png)

**图摘要｜** Martini 3 模拟与实验回旋半径对比：部分非键参数调整方案使长链无序蛋白的模拟结果更接近实验值，仅调整键合参数时构象偏紧实

## 1. 引言

内在无序蛋白（intrinsically disordered protein, IDP）不折叠成单一确定结构，可在宽泛的构象范围内灵活变化。典型基于结构的方法难以直接用于这类蛋白，结构与功能之间的关系因此尤其难以建立，作者将分子动力学（molecular dynamics, MD）模拟视为研究其动力学与构象系综的一条有前景的计算途径[1]。准确描述 IDP 动力学的力场历来难以构建：力场通常针对折叠蛋白优化，用于 IDP 时可能产生过度紧实的构象[1]。常见改进方式包括调整键长、键角与二面角势以更好匹配核磁共振（nuclear magnetic resonance, NMR）数据，Charmm36m[2] 与 amber99sb*-ildnp[3][4] 即由此开发。

作者指出，仅改进键合势不足以得到与实验相符的伸展 IDP 构象，通常还需改进水模型以调节溶剂化效应。Charmm36m 针对 IDP 修改了经典 TIP3P 水模型[2]，TIP4P-D 水模型与 amber99sb* 力场结合可产生与实验相符的伸展构象[5]，amber ff03w-sc 则同时调整蛋白–水相互作用参数以改善 IDP 与折叠蛋白的构象[6]。受全原子 MD 计算成本限制，这些模型主要限于中等长度 IDP，基准模拟通常不超过 α-突触核蛋白（α-synuclein，140 个氨基酸）[1][7]。

粗粒化 MD 模拟把若干原子表示为单个珠子（bead），可更高效地采样更大 IDP 的构象动力学。HPS[8]、CALVADOS[9] 与 MPiPi[10] 等模型专为复现 IDP 的单链与凝聚物性质而调参，每个氨基酸使用一个珠子并采用隐式水，计算效率较高；这类模型已用于整个内在无序蛋白质组的高通量 MD 模拟，覆盖短与长无序片段[11]，代价是化学细节的损失。

作者将 Martini 3 描述为生物分子体系中用途广泛的粗粒化力场之一[12]；它覆盖脂膜[13]、蛋白质、显式水与多种配体，并且仍在扩展[14][15]。它把 2–4 个非氢原子映射为一个珠子，在较好保留化学细节的同时显著提高模拟速度；该力场已被用于研究从复杂脂双层到合成聚合物等体系[15]，但已知会低估 IDP 的整体尺寸[16]。

已有多种方案用于改进 Martini 对 IDP 的描述。Thomasen 等把每个 Lennard-Jones 势的 $\epsilon$ 参数乘以 1.10 以增强蛋白–水相互作用（后称 increase P–W），提高了整体尺寸预测[17]，但该改动会改变包含蛋白–膜等更多相互作用的复杂体系的平衡。另一项工作提出，把蛋白–蛋白相互作用降低到 0.88 倍（后称 decrease P–P）也可能得到相同的尺寸改进，且不扰动蛋白–膜相互作用的平衡[18]。GōMartini 3 在 IDP 主链珠子上添加一个只与水作用的 Gō 型虚拟珠子（virtual bead），效果类似增强蛋白–水相互作用，同时无需重标定 Martini 珠子间的其他相互作用[19]。Martini3-IDP 则重新参数化键长、键角与二面角，以更好匹配全原子 IDP 模拟，并已整合进 Martini 生态[16]。这四种方法都明显改善了模拟所得回旋半径与实验小角 X 射线散射（small-angle X-ray scattering, SAXS）测量结果之间的一致性，但各自测试集只包含小到中等尺寸的 IDP；Martini3-IDP 尤其只考虑不超过 140 个氨基酸的 IDP[1]。

数百个氨基酸的 IDP 也存在于蛋白质组中，并参与关键生物学过程。例如，内着丝粒蛋白 INCENP 含约 440 个氨基酸的无序区，在细胞分裂中起关键作用[20]；CALM 及其神经元特异同源蛋白 AP180 含约 600 个氨基酸的无序区，为网格蛋白包被囊泡形成所必需[21]；Lubricin 约 800 个氨基酸长的无序区参与滑膜关节润滑[22]。作者指出，Martini 力场的前景在于粗粒化获得的速度使超长 IDP 所需的大时间与长度尺度变得可及[1]。

该研究在包含长至 809 个氨基酸的 IDP 的测试集上检验上述各方法。作者报告，所有方法都能较好地预测短于 140 个氨基酸的 IDP 紧实度，但 Martini3-IDP 与 GōMartini 3 未能正确估计大 IDP 的回旋半径（radius of gyration, $R_{\mathrm{g}}$），两种重标定方法表现更好[1]。为探索模拟大 IDP 所需的条件，作者还纳入近期 Martini3-NMR 方法[23][24]；该方法未专门为 IDP 开发，但在粗粒化模型 CALVADOS 中用于 IDP 时表现良好[24]。作者还评估了调节静电相互作用的效果，因为其近期工作显示这可改善另一种长无序生物聚合物（糖链）的构象与聚集[25]。基于对 IDP 自相互作用的分析，作者把过度紧实构象归因于整体略偏强的相互作用与强电荷相互作用，并把相互作用的重标定视为当前最佳解决方案[1]。

## 2. 结果与讨论

### 2.1 多种 Martini 3 方案难以正确预测大 IDP 的尺寸

测试集选取 $R_{\mathrm{g}}$ 已由 SAXS 实验测定的 IDP，并纳入 $R_{\mathrm{g}}$ 由小角中子散射（small-angle neutron scattering, SANS）测定的大 IDP[26]，以及 $R_{\mathrm{g}}$ 由荧光相关光谱（fluorescence correlation spectroscopy, FCS）测定的流体力学半径（hydrodynamic radius, $R_{\mathrm{h}}$）换算的大 IDP[27][28]。Pesce 等在其实验数据集中确认较大 IDP 的 $R_{\mathrm{g}}/R_{\mathrm{h}}$ 约为 1.2[29]；对于理想高斯链，该比值理论上为 1.24[30]，因此作者采用 1.2 的系数将 $R_{\mathrm{h}}$ 换算为 $R_{\mathrm{g}}$[1]。测试集共 11 个 IDP，长度 24–809 个氨基酸，$R_{\mathrm{g}}$ 介于 1.4 与 9 nm 之间（表 1）。每个 IDP 都用普通 Martini 3 或四种 IDP 方案之一模拟；作者另纳入用于进一步比较的方法，包括 Martini3-NMR 与仅减少主链–侧链相互作用的 decrease BB–SC（图 1A），其中 Martini3-NMR 仅对部分 IDP 模拟，详见方法部分[1]。

![fig1](figures/fig1.png)

**图 1｜** 一些用 Martini 3 模拟 IDP 的方法无法描述超过 140 aa 的大 IDP 的尺寸。（A）该图展示用于模拟 IDP 的不同 Martini 3 变体，可大致分为修改键合参数（上排）与修改非键参数（下排）两类。（B）以各种修改后的 Martini 3 版本模拟得到的 $R_{\mathrm{g}}$ 对实验 $R_{\mathrm{g}}$ 作图；顶部标明（缩写）名称与以氨基酸数表示的长度；误差棒表示均值的 95% 置信区间

**表 1　IDP 测试集**

| 蛋白 | 氨基酸数 | $R_{\mathrm{g}}$ (nm) | 温度 $T$ (K) | 盐浓度 $c_{\mathrm{s}}$ (M) | pH |
|---|---:|---:|---:|---:|---:|
| Hst5 | 24 | 1.38 ± 0.14 | 293 | 0.15 | 7.5 |
| ACTR | 71 | 2.65 ± 0.3 | 278 | 0.2 | 7.4 |
| A1 | 135 | 2.61 ± 0.11 | 296 | 0.05 | 7.0 |
| α-synuclein | 140 | 3.55 ± 0.04 | 293 | 0.2 | 7.4 |
| K25 | 185 | 4.1 ± 0.2 | 288 | 0.15 | 7.4 |
| PNt | 334 | 5.13 ± 0.01 | 298 | 0.15 | 7.5 |
| GHR-ICD | 351 | 6.0 ± 0.5 | 298 | 0.35 | 7.3 |
| ht40 | 441 | 6.5 ± 0.3 | 288 | 0.15 | 7.4 |
| AP180 | 593 | 7.38 ± 0.55 (a) | 298 | 0.15 | 7.4 |
| OMM64 | 628 | 9 ± 1 (b) | 298 | 0.1 | 7.5 |
| GW128SD | 809 | 7.92 ± 0.72 (a) | 298 | 0.15 | 8.0 |

注：$R_{\mathrm{g}}$ 为实验值；(a) 表示由流体力学半径换算，(b) 表示由 SANS 测定。

作者比较各变体的 $R_{\mathrm{g}}$ 预测后指出，许多 Martini 3 变体对大 IDP（超过 140 个氨基酸）的 $R_{\mathrm{g}}$ 预测较差（图 1B）[1]。图 2 以三个 IDP 为例展示随长度增加的变化：对较小的 α-突触核蛋白，所有为 IDP 设计的方案都接近实验值；对稍大的 GHR-ICD，Martini3-IDP 呈现更紧实的构象，GōMartini 3 与一种重标定方法仍接近实验值；对测试集中最长的 IDP GW128SD（809 个氨基酸），只有重标定方法接近实验值[1]。

![fig2](figures/fig2.png)

**图 2｜** IDP 长度超过 140 aa 后，更多方法难以正确预测 $R_{\mathrm{g}}$。对较小 IDP（如 α-突触核蛋白），所有为模拟 IDP 设计的方法都接近实验值；对稍大的 IDP（如 GHR-ICD），Martini3-IDP 呈现更紧实的构象，GōMartini 3 与一种重标定方法仍接近实验值；对最大的 IDP（此处以测试集中最长的 GW128SD 为例），只有重标定方法接近实验值。更多比较见补充材料图 S2–S5

修改键合参数的方案中，Martini3-IDP 被作者视为与 Martini 3 生态其余部分最为兼容的方案，它重新定义 IDP 模型的键合项以更好匹配全原子模拟，改善了不超过 140 个氨基酸的 IDP 的 $R_{\mathrm{g}}$ 及其他性质预测[16]。Martini3-NMR 也属于修改键合参数的类别，其开发目标是改善 Martini 3 模拟与 NMR 可观测量的一致性，帮助保留折叠蛋白的二级结构，并显示出重现这些蛋白无序部分动力学的潜力；该模型扩展到粗粒化力场 CALVADOS 后，预测特征与 IDP 实验测量高度一致[23][24]。在本基准中，Martini3-NMR 在 IDP 趋于过度紧实这一倾向上相对普通 Martini 3 没有改善；作者指出该基准使用合成的 NMR 数据，真实 NMR 数据可能改善结果[1]。Martini3-IDP 对不超过 140 个氨基酸的 IDP 改善明显，例如 α-突触核蛋白的 $R_{\mathrm{g}}$ 为 3.55 ± 0.04 nm；IDP 越长，其预测 $R_{\mathrm{g}}$ 越接近 Martini 3 与 Martini3-NMR（图 1B、图 2）。这两种方法的平均绝对误差与普通 Martini 3 相当，Martini3-IDP 因短 IDP 模拟良好而精度略好（图 S1）[1]。

修改非键参数的方案中，仅改主链的两类模型表现相似。GōMartini 3 以最小扰动方式在主链珠子上加只与水作用的虚拟珠子，有效增强蛋白–水相互作用与溶解度，不重标定其他相互作用[19]。作者还把 Thomasen 等的 decrease P–P 方案仅用于主链与侧链之间的相互作用（记为 decrease BB–SC）[1][18]。对不超过 334 个氨基酸的 IDP，这两类模型产生更伸展的构象，与实验 $R_{\mathrm{g}}$ 符合；超过该长度后，它们比实验预期更紧实，但仍远较普通 Martini 3 或修改键合参数的变体（Martini3-IDP、Martini3-NMR）伸展（图 1B、图 2）。相对普通 Martini 3，这两类方法的平均绝对误差大幅下降（图 S1）[1]。

修改整个蛋白非键相互作用的两种重标定方法在测试集的几乎所有 IDP 上表现良好，仅低估了尺寸最大的 IDP OMM64（628 个氨基酸，实验 $R_{\mathrm{g}}$ 为 9 ± 1 nm）（图 1、图 2）[1][17][18]。这两种方案的平均绝对误差为测试集各方法中最佳，其中 decrease P–P 略优于 increase P–W（图 S1）[1]。除 $R_{\mathrm{g}}$ 外，作者还计算了 SAXS 曲线并与可获得的实验 SAXS 数据比较（图 S15），用拟合优度定量比较（图 S16）：Martini3-IDP 的 SAXS 曲线预测随蛋白尺寸增大而变差，与 $R_{\mathrm{g}}$ 的趋势一致；GōMartini 3 预测的 SAXS 曲线比 increase P–W 变体更接近实验曲线，尽管两者在 $R_{\mathrm{g}}$ 预测上表现相反；decrease P–P 在所有 IDP 尺寸范围内对 SAXS 曲线的预测都与实验吻合良好[1]。

### 2.2 测试集中小 IDP 与大 IDP 的聚合物性质没有内在差异

为判断 IDP 自身序列性质差异是否导致某些模拟方法产生过度紧实构象，作者计算了刻画聚合物物理化学性质、可用于预测 IDP 紧实或伸展的多种指标（图 3），并把测试集分为“小”IDP（不超过 140 个氨基酸，各为 IDP 设计的 Martini 方案均能准确预测 $R_{\mathrm{g}}$）与“大”IDP（超过 140 个氨基酸，各变体预测实验 $R_{\mathrm{g}}$ 的好坏差异明显）[1]。高电荷 IDP 已知比电荷较低的 IDP 更伸展[31]；作者计算带电残基分数（fraction of charged residues, FCR）与每残基净电荷（net charge per residue, NCPR），两者无论从图 3 的直观比较还是 Kolmogorov–Smirnov 检验（表 S1）都不能区分两个尺寸组[1]。

![fig3](figures/fig3.png)

**图 3｜** 在已知影响 IDP 紧实度的性质上，小 IDP（<141 个氨基酸，蓝色）与大 IDP（>141 个氨基酸，橙色）之间没有差异。上：每种氨基酸在各 IDP 中所占的比例。下：对数据集中的每个 IDP 计算带电残基分数（FCR）、每残基净电荷（NCPR）、促进伸展的氨基酸（R、K、D、E 与 P）比例、$\kappa$ 参数、$\Omega$ 参数与 Uversky 疏水性

除带电氨基酸（精氨酸 R、赖氨酸 K、天冬氨酸 D、谷氨酸 E）外，脯氨酸也已知促进更伸展的构象[32]。作者计算这五种促进伸展的氨基酸（记为 expanding residues）的比例以及每种氨基酸在各 IDP 中的占比；两组在个别氨基酸水平上有一些差异，但这五类氨基酸的总比例不能区分两个尺寸组[1]。带电氨基酸的排列也可能影响构象：$\kappa$ 参数用于表征电荷的聚集程度，较高的 $\kappa$ 值（>0.2）提示相反电荷氨基酸区块之间可能存在长程静电吸引，使 IDP 更紧实[33]；$\Omega$ 参数与 $\kappa$ 类似，并把脯氨酸纳入考虑[34]；这两个参数同样不能区分两组[1]。蛋白疏水性也会影响构象，作者计算所有 IDP 的 Uversky 疏水性[35]，仍无法区分测试集中的短与长 IDP[1]。作者据此认为，小 IDP 与大 IDP 在各项指标上覆盖相似的范围，造成构象差异的是 IDP 自身尺寸，序列特异性性质并未造成这一差异[1]。

### 2.3 Martini 3 表现出强非特异性相互作用，整体重标定可改善

为理解为何某些修正使大 IDP 采样到紧实构象而另一些没有，作者考察 IDP 链内氨基酸之间接触的形成。每个氨基酸平均形成的非平凡接触数（不与相邻氨基酸形成的接触）把仅修改键合参数的方法与修改非键参数的方法区分开（图 4 上）：Martini3-IDP 与普通 Martini 3 的残基间远程接触远多于修改非键力的方法，对大 IDP 尤其明显；仅修改主链的方法（GōMartini 3 与 decrease BB–SC）相对修改整个蛋白的方法（decrease P–P 与 increase P–W）接触数略有增加[1]。

另一种度量氨基酸间相互作用的方法是计算表观 Flory 指数（apparent Flory exponent, $\nu$），它衡量聚合物尺寸随链长增长的标度快慢。良溶剂极限下 $\nu = 0.588$，修改整个蛋白的方法（decrease P–P 与 increase P–W）的标度接近该值（图 S6）[1]。当氨基酸彼此作用更强时 $\nu$ 更低，IDP 链尺寸不再随长度按预期增长，这在普通 Martini 3 与 Martini3-IDP 上尤为明显。作者据此提示，氨基酸之间的 Lennard-Jones 力相对氨基酸与水之间的 Lennard-Jones 力过大，使大 IDP 最终与自身作用过强并形成过度紧实的构象[1]。

对许多 IDP，GōMartini 3 与降低主链–侧链相互作用的 Martini 3 给出的 $R_{\mathrm{g}}$ 与实验吻合良好，但在尺寸最大的 IDP 上仍采样到过度紧实的构象（图 1）[1]。作者认为，主链本身造成了紧实化的主要部分，调节主链相互作用足以缓解这一现象；对非常大的 IDP，仅调节主链不够，侧链相互作用的累积值过大，无法在模拟中匹配实验 $R_{\mathrm{g}}$[1]。

作者进一步考察以有效持续长度（effective persistence length）衡量的主链刚度如何与 IDP 发生塌缩的长度尺度耦合（图 4 下）。持续长度指主链键矢量之间的局域关联发生衰减的距离；把持续长度与 IDP 长度比较可得到两种不同状态：蛋白远短于持续长度时表现为棒状，远长于持续长度时可建模为理想链。作者估计的持续长度落在实验报道的 IDP 取值范围内[36][37]。所有对 Martini 力场的修正都给出高于 Martini 3 的持续长度；其中通过修改键合参数得到的 Martini3-IDP 有效提高了持续长度，产生刚硬得多的蛋白。这使 Martini3-IDP 能很好地模拟小 IDP：更硬的蛋白抵消了珠子间更强的非键吸引。当蛋白远长于持续长度时，这种局域硬化无法阻止较远部分之间的自相互作用，再次导致类似原始 Martini 3 的过度球状状态[1]。作者认为，刻意进一步硬化蛋白是一种有缺陷的做法（flawed approach），因为总存在一个长度尺度使 IDP 的行为由理想链主导，同时还有产生不自然刚性短蛋白的风险[1]。

![fig4](figures/fig4.png)

**图 4｜** 不同 IDP 用 Martini 方案模拟时恢复的残基间接触与刚度。上：每个氨基酸具有的非邻接接触平均数；Martini3-IDP 在其为大 IDP 形成的致密构象中显示出显著更多的接触；误差棒表示均值标准误。下：各模拟方法与 IDP 的持续长度对实验 $R_{\mathrm{g}}$ 作图；Martini3-IDP 显著提高 IDP 的持续长度；黑色表示一系列实验测量值；误差棒表示多个重复模拟估计值的范围

为诊断 Martini 力场中哪类相互作用的吸引可能过强，作者把该研究各 Martini 变体与两种专为 IDP 开发的全原子方法的接触图进行比较。哪些氨基酸优先与哪些氨基酸相互作用的模式在所有 Martini 方法与全原子力场之间高度一致，主要差别在于这些相互作用的强度（图 S7、图 S8）；该结果对 0.4、0.5 与 0.6 nm 的接触截断距离均稳健（图 S8–S10）[1]。

对相互作用强度的进一步分析显示，更易产生紧实构象的力场（Martini 3 与 Martini3-IDP）中，氨基酸对在短时间尺度（占模拟时长的 1%–10%）内处于接触的比例明显更高；GōMartini 3 与重标定方法中的接触则持久得多（超过模拟时长的 10%；图 5）[1]。作者据此指出，紧实化是一个更一般的“粘性”（stickiness）问题：非键力被略微高估，使几乎任意氨基酸对之间都产生吸引，即使接触时间很短。把非键相互作用略微调低，可以直接降低蛋白–蛋白或主链–侧链珠子之间的相互作用，也可以间接提高与水之间的相互作用，这些做法似乎都降低了这些持续时间较短的接触并更好地复现了实验数据[1]。

![fig5](figures/fig5.png)

**图 5｜** Martini 3 与 Martini3-IDP 中短时接触（占模拟的 1%–10%）比例较高，而 GōMartini 3 与重标定方法中更长、更持久的接触（超过模拟的 10%）比例较高。该直方图统计各对氨基酸彼此接触的时间占模拟时长的比例；最短暂的接触（不足模拟的 1%）在所有 Martini 变体中都非常频繁

全原子与 Martini 接触图的一个差异是带电氨基酸的相互作用增强（例如 ACTR 中的天冬氨酸或 α-突触核蛋白中的赖氨酸，见图 S8），作者认为这可能由离子在天然情况下不会形成盐桥的位置搭建盐桥所致，此前在另一种用 Martini 参数化的高电荷链中也观察到类似情况[25]。参照 Greicius 等的工作，作者做了一些简短的离子修改试验：增大离子尺寸并降低其电荷以模拟水合层，或同时修改离子并相应地降低氨基酸电荷。当用于 decrease P–P 方法时，修改离子使构象略微伸展，对测试集中最大且带负电最多的 IDP OMM64 尤其明显；使用修改后的离子复现实验 $R_{\mathrm{g}}$ 所需的整体重标定幅度更小（图 S13、图 S14）[1]。作者还报告，修改离子与 GōMartini 3 联用能在最大 IDP 上给出合理结果，而 GōMartini 3 单独无法成功模拟这些 IDP（图 S12）。作者据此提出，调节静电相互作用与上述修正联用，可能有助于复现高电荷大 IDP 体系的紧实度[1]。

在全残基对接触图中，所有 Martini 力场相对全原子模拟都显示很少的远程接触（图 S11）[1]。作者指出，粗粒化力场通常需要通过专门参数和弹性网络预先设定并强制二级与三级结构，因此 Martini IDP 不太可能重现瞬态结构；作者认为，把该研究评估的重标定方法与针对局域结构优化过的设置（如 Martini3-IDP 与 Martini3-NMR 所建模的）结合，是进一步改进 Martini 对 IDP 建模的一个有前景的方向[1]。

## 3. 作者结论与推荐

作者总结，部分知名的 Martini 3 模拟 IDP 方法虽能准确预测小到中等 IDP 的构象，却无法预测大 IDP 的 $R_{\mathrm{g}}$；作者还指出，理解这些方法如何以及为何失败，有助于建立能同时正确采样短与长 IDP 构象的方法[1]。就长 IDP 而言，Martini3-IDP 通过改进键合参数有效提高了持续长度，使 IDP 在长度约为持续长度 20 倍时发生塌缩，珠子间的吸引力无法再被补偿；GōMartini 3 与两种重标定方法通过改变非键力阻止了塌缩[1]。GōMartini 3 只在肽主链加虚拟珠子以提高主链溶剂化，对大 IDP 不足以解决过度紧实的问题，但预测构象至少比未修改的 Martini 3 或 Martini3-IDP 伸展得多；该方法无法顾及部分侧链珠子仍相互作用过强，这与侧链类似物二聚化亲和力排序的误差一致[17]。

作者进一步指出，当尺度放大到数百个氨基酸长的 IDP 时，任何微小误差都可能产生大得多的影响；不过在比较小 IDP 的 Martini 与全原子接触图时，除了一般的“粘性”之外未发现明显的珠子相互作用失配[1]。作者认为，整体下调非键蛋白–蛋白相互作用是用 Martini 3 建模 IDP 最简单的方法之一，而结果表明它“目前看来是最好的解决方案”[1]。带电氨基酸的相互作用略过强，可能由不自然的离子桥介导；作者提出，一个简单的应对方案是采用更大、带电量更低的离子[25]。

作者给出的当前推荐是：对超过 200 个氨基酸的长 IDP，使用两种重标定方法中的任一种[1][17][18]；具体选择取决于所研究的体系，降低蛋白–蛋白相互作用（decrease P–P）可能是更好的选择，因为它不扰动蛋白–膜相互作用，而且作者发现其预测的 SAXS 曲线与实验更吻合。关于 decrease P–P 与 increase P–W 两者取舍的更详细讨论，作者援引 Thomasen 等的工作[18]。对高电荷体系，作者推荐使用更大、带电量更低的离子[25]，并把重标定因子略微降低至 $\lambda = 0.92$；该值在测试集上给出了最佳结果[1]。

## 4. 模拟与分析方法

### 4.1 Martini 模拟与 Martini3-NMR

除 Martini3-NMR 外，所有 MD 模拟均使用 GROMACS 2025.3 与 Martini 3[12]、Martini3-IDP[16]、GōMartini 3[19] 或重标定版本的 Martini 3[17][18] 进行[1]。初始构象由 Polyply 生成，并在 GROMACS 中溶剂化；对 GōMartini 3、Martini3-IDP、decrease P–P 与 increase P–W，每个 IDP 用随机初始构象创建三个重复模拟；其余模拟每个 IDP 只使用一个重复，作者发现仅使用一个重复与使用三个重复之间差异很小[1]。短于 442 个氨基酸的 IDP 初始盒子为 25 nm × 25 nm × 25 nm，更长的 IDP 为 35 nm × 35 nm × 35 nm；NaCl 浓度按实验体系设置并中和电荷[1]。系统经 3000 步最速下降能量最小化；leapfrog 算法积分运动方程，Verlet 邻居搜索每 20 步更新一次，截断距离为 1.35 nm；van der Waals 相互作用使用势能平移与 1.1 nm 截断；Coulomb 相互作用使用介电常数 15、截断 1.1 nm 的反应场处理[1]。

平衡阶段，温度用速度重标定恒温器在 67000 步（步长 15 fs，耦合常数 1 ps）内平衡到实验值，随后压力用 Berendsen 恒压器（各向同性耦合 4 ps，压缩率 $4.5 \times 10^{-5}$ bar⁻¹）在 134000 步内平衡到 1 bar；生产模拟 10 μs，步长 20 fs，恒压器改为 Parrinello-Rahman（耦合常数 12 ps）[1]。为确保最长 IDP 充分平衡，AP180、OMM64 与 GW128SD 在上述四种力场下额外模拟 10 μs，结果未变化；GW128SD 在 GōMartini 3 下因不稳定只额外延长 9 μs[1]。

Martini3-NMR 模拟仅针对 s4pred 预测几乎全部为无规卷曲的 IDP（非卷曲比例低于 15%，且没有长度超过 10 的连续非卷曲片段），包括 Hst5（24 aa）、A1（135 aa）、K25（185 aa）、GHR-ICD（351 aa）、AP180（593 aa）与 OMM64（628 aa）[1]。由于这些蛋白没有完整的 NMR 数据，作者用 CamCoil 生成合成化学位移；模拟在 OpenMM 8.2.0 中用 Langevin 动力学进行，步长 10 fs，摩擦系数 0.01 ps⁻¹，采用周期边界条件；系统按上述 GROMACS 流程构建，经最速下降能量最小化、6700 步 NVT（恒定体积与温度）平衡与 134000 步 NPT（恒定压力与温度）平衡（步长 15 fs）后，步长增至 20 fs，化学位移约束逐步施加，每个模拟步将约束力常数 $K_{\mathrm{CS}}$ 增加 0.0005 kJ/mol，直至达到 25 kJ/mol，随后进行 10 μs 模拟并按相同方法分析[1]。

分析方面，$R_{\mathrm{g}}$ 用 GROMACS polystat 从轨迹计算；基于 Chodera 等提出并在 Pymbar 中实现的方法，分析时丢弃平衡时间并确定有效样本数；所有重复模拟合并计算平均 $R_{\mathrm{g}}$，并通过自举有效样本数 1000 次得到 95% 置信区间；作者用 GROMACS 做误差分段分析以说明最大 IDP 的 $R_{\mathrm{g}}$ 已收敛[1]。持续长度用 MDAnalysis 计算；每个氨基酸的平均链内接触数用 GROMACS pairdist 计算，距离小于 0.5 nm 记为接触，并在时间与重复模拟上平均，排除氨基酸与自身或相邻氨基酸的平凡接触；表观 Flory 指数 $\nu$ 来自对序列间距$|i - j|$大于 5 个残基的残基对的均方距离与$|i - j|$的幂律拟合[1]。

对 GōMartini 3、Martini3-IDP、decrease P–P、increase P–W 与四个最小 IDP（Hst5、ACTR、A1、α-突触核蛋白），作者用修改版 Backward 算法将 8000 帧反向映射（backmapping）到全原子，并用 Pepsi-SAXS 计算 SAXS 曲线；按 Thomasen 等的做法[17]，用 scikit-learn 对前向散射强度 $I(0)$ 与常数背景做全局加权最小二乘拟合（权重为实验误差），再用 $\chi^2$ 比较实验与各 Martini 力场的 SAXS 曲线一致性（图 S15、图 S16）[1]。IDP 序列性质分析用 CIDER 完成，短（<140 aa）与长（>140 aa）IDP 各指标的差异用 SciPy 的 Kolmogorov–Smirnov 检验（表 S1）[1]。

### 4.2 全原子模拟

全原子模拟仅针对测试集中最小的四个 IDP（Hst5、ACTR、A1 与 α-突触核蛋白），使用两套全原子力场进行比较：amber99sb*-ildnp[3][4] 与 TIP4P-D 水[5] 及 Joung–Cheatham 离子，以及 amber ff03w-sc[6]、TIP4P/2005 水与配套离子[1]。初始结构取自 AlphaFold3 预测，置于十二面体盒子中（蛋白与最近盒壁距离 3 nm）并溶剂化；作者从由 Martini 反向映射得到的伸展构象出发另起两个重复模拟，对较大的 A1 与 α-突触核蛋白只再加一个重复；NaCl 浓度按实验设置并中和电荷[1]。系统用最速下降能量最小化至最大原子力低于 1000 kJ mol⁻¹ nm⁻¹；温度用速度重标定恒温器在 5 ns 内平衡到实验值（耦合常数 0.1 ps）；溶剂在 1 bar 的 NPT 系综中用 Parrinello–Rahman 恒压器（耦合常数 2 ps）弛豫 10 ns；生产模拟在 NPT 系综下运行 500 ns，分析方式与 Martini 模拟相同[1]。

## 参考资料

[1] Goss C, Aponte-Santamaría C, Gräter F. Coarse-Grained Simulations of Long Intrinsically Disordered Proteins: A Benchmark of Martini 3 Force Fields. Journal of Chemical Theory and Computation, 2026, 22(24): 12993–13002. https://doi.org/10.1021/acs.jctc.6c01441

[2] Huang J, Rauscher S, Nawrocki G, et al. CHARMM36m: an improved force field for folded and intrinsically disordered proteins. Nature Methods, 2017, 14(1): 71–73. https://doi.org/10.1038/nmeth.4067

[3] Best R B, Hummer G. Optimized Molecular Dynamics Force Fields Applied to the Helix–Coil Transition of Polypeptides. The Journal of Physical Chemistry B, 2009, 113(26): 9004–9015. https://doi.org/10.1021/jp901540t

[4] Aliev A E, Kulke M, Khaneja H S, et al. Motional timescale predictions by molecular dynamics simulations: Case study using proline and hydroxyproline sidechain dynamics. Proteins: Structure, Function, and Bioinformatics, 2014, 82(2): 195–215. https://doi.org/10.1002/prot.24350

[5] Piana S, Donchev A G, Robustelli P, et al. Water Dispersion Interactions Strongly Influence Simulated Structural Properties of Disordered Protein States. The Journal of Physical Chemistry B, 2015, 119(16): 5113–5123. https://doi.org/10.1021/jp508971m

[6] Phan T M, Mohanty P, Mittal J. Optimized protein-water interactions and torsional refinements yield balanced atomistic protein force fields. Nature Communications, 2025, 16: 10562. https://doi.org/10.1038/s41467-025-65603-4

[7] Dey S, MacAinsh M, Zhou H-X. Sequence-Dependent Backbone Dynamics of Intrinsically Disordered Proteins. Journal of Chemical Theory and Computation, 2022, 18(10): 6310–6323. https://doi.org/10.1021/acs.jctc.2c00328

[8] Dignon G L, Zheng W, Kim Y C, et al. Sequence determinants of protein phase behavior from a coarse-grained model. PLOS Computational Biology, 2018, 14(1): e1005941. https://doi.org/10.1371/journal.pcbi.1005941

[9] Tesei G, Schulze T K, Crehuet R, et al. Accurate model of liquid–liquid phase behavior of intrinsically disordered proteins from optimization of single-chain properties. Proceedings of the National Academy of Sciences, 2021, 118(44): e2111696118. https://doi.org/10.1073/pnas.2111696118

[10] Joseph J A, Reinhardt A, Aguirre A, et al. Physics-driven coarse-grained model for biomolecular phase separation with near-quantitative accuracy. Nature Computational Science, 2021, 1(11): 732–743. https://doi.org/10.1038/s43588-021-00155-3

[11] Tesei G, Trolle A I, Jonsson N, et al. Conformational ensembles of the human intrinsically disordered proteome. Nature, 2024, 626(8000): 897–904. https://doi.org/10.1038/s41586-023-07004-5

[12] Souza P C T, Alessandri R, Barnoud J, et al. Martini 3: a general purpose force field for coarse-grained molecular dynamics. Nature Methods, 2021, 18(4): 382–388. https://doi.org/10.1038/s41592-021-01098-3

[13] Pedersen K B, Ingólfsson H I, Ramirez-Echemendia D P, et al. The Martini 3 Lipidome: Expanded and Refined Parameters Improve Lipid Phase Behavior. ACS Central Science, 2025, 11(9): 1598–1610. https://doi.org/10.1021/acscentsci.5c00755

[14] Alessandri R, Barnoud J, Gertsen A S, et al. Martini 3 Coarse-Grained Force Field: Small Molecules. Advanced Theory and Simulations, 2022, 5(1): 2100391. https://doi.org/10.1002/adts.202100391

[15] Marrink S J, Monticelli L, Melo M N, et al. Two decades of Martini: Better beads, broader scope. WIREs Computational Molecular Science, 2023, 13(1): e1620. https://doi.org/10.1002/wcms.1620

[16] Wang L, Brasnett C, Borges-Araújo L, et al. Martini3-IDP: improved Martini 3 force field for disordered proteins. Nature Communications, 2025, 16: 2874. https://doi.org/10.1038/s41467-025-58199-2

[17] Thomasen F E, Pesce F, Roesgaard M A, et al. Improving Martini 3 for Disordered and Multidomain Proteins. Journal of Chemical Theory and Computation, 2022, 18(4): 2033–2041. https://doi.org/10.1021/acs.jctc.1c01042

[18] Thomasen F E, Skaalum T, Kumar A, et al. Rescaling protein-protein interactions improves Martini 3 for flexible proteins in solution. Nature Communications, 2024, 15: 6645. https://doi.org/10.1038/s41467-024-50647-9

[19] Souza P C T, Borges-Araújo L, Brasnett C, et al. GōMartini 3: From large conformational changes in proteins to environmental bias corrections. Nature Communications, 2025, 16: 4051. https://doi.org/10.1038/s41467-025-58719-0

[20] Martin I M, Aponte-Santamaría C, Schmidt L, et al. Phosphorylation tunes elongation propensity and cohesiveness of INCENP's intrinsically disordered region. Journal of Molecular Biology, 2022, 434(1): 167387. https://doi.org/10.1016/j.jmb.2021.167387

[21] Miller S E, Mathiasen S, Bright N A, et al. CALM Regulates Clathrin-Coated Vesicle Size and Maturation by Directly Sensing and Driving Membrane Curvature. Developmental Cell, 2015, 33(2): 163–175. https://doi.org/10.1016/j.devcel.2015.03.002

[22] Boushehri S, Holey H, Brosz M, et al. O-glycans Expand Lubricin and Attenuate Its Viscosity and Shear Thinning. Biomacromolecules, 2024, 25(7): 3893–3908. https://doi.org/10.1021/acs.biomac.3c01348

[23] Cullen M, Biancaniello C, Taškova K, et al. Integrating NMR Restraints into Coarse-Grained Simulations: Toward Accurate Conformational Ensembles of Complex Protein Systems. Journal of the American Chemical Society, 2026, 148(12): 13160–13173. https://doi.org/10.1021/jacs.5c22987

[24] Cullen M, Biancaniello C, Taškova K, et al. Enhancing simulations of disordered protein ensembles with chemical shift restraints in coarse-grained models. Proceedings of the National Academy of Sciences, 2026, 123(43): e2605643123. https://doi.org/10.1073/pnas.2605643123

[25] Greicius P, Gräter F, Grünewald F, et al. Coarse-Grained Martini 3 Model of Chondroitin Sulfate A. Journal of Chemical Theory and Computation, 2026, 22(5): 2622–2634. https://doi.org/10.1021/acs.jctc.5c01743

[26] Poznar M, Hołubowicz R, Wojtas M, et al. Structural properties of the intrinsically disordered, multiple calcium ion-binding otolith matrix macromolecule-64 (OMM-64). Biochimica et Biophysica Acta (BBA) - Proteins and Proteomics, 2017, 1865(11): 1358–1371. https://doi.org/10.1016/j.bbapap.2017.08.019

[27] Zeno W F, Thatte A S, Wang L, et al. Molecular Mechanisms of Membrane Curvature Sensing by a Disordered Protein. Journal of the American Chemical Society, 2019, 141(26): 10361–10371. https://doi.org/10.1021/jacs.9b03927

[28] Waszkiewicz R, Michaś A, Białobrzewski M K, et al. Hydrodynamic Radii of Intrinsically Disordered Proteins: Fast Prediction by Minimum Dissipation Approximation and Experimental Validation. The Journal of Physical Chemistry Letters, 2024, 15(19): 5024–5033. https://doi.org/10.1021/acs.jpclett.4c00312

[29] Pesce F, Newcombe E A, Seiffert P, et al. Assessment of models for calculating the hydrodynamic radius of intrinsically disordered proteins. Biophysical Journal, 2023, 122(2): 310–321. https://doi.org/10.1016/j.bpj.2022.12.013

[30] Oono Y, Kohmoto M. Renormalization group theory of transport properties of polymer solutions. I. Dilute solutions. The Journal of Chemical Physics, 1983, 78(1): 520–528. https://doi.org/10.1063/1.444477

[31] Mao A H, Crick S L, Vitalis A, et al. Net charge per residue modulates conformational ensembles of intrinsically disordered proteins. Proceedings of the National Academy of Sciences, 2010, 107(18): 8183–8188. https://doi.org/10.1073/pnas.0911107107

[32] Theillet F-X, Kalmar L, Tompa P, et al. The alphabet of intrinsic disorder. Intrinsically Disordered Proteins, 2013, 1(1): e24360. https://doi.org/10.4161/idp.24360

[33] Das R K, Pappu R V. Conformations of intrinsically disordered proteins are influenced by linear sequence distributions of oppositely charged residues. Proceedings of the National Academy of Sciences, 2013, 110(33): 13392–13397. https://doi.org/10.1073/pnas.1304749110

[34] Martin E W, Holehouse A S, Grace C R, et al. Sequence Determinants of the Conformational Properties of an Intrinsically Disordered Protein Prior to and upon Multisite Phosphorylation. Journal of the American Chemical Society, 2016, 138(47): 15323–15335. https://doi.org/10.1021/jacs.6b10272

[35] Uversky V N. Cracking the folding code. Why do some proteins adopt partially folded conformations, whereas other don't? FEBS Letters, 2002, 514(2–3): 181–183. https://doi.org/10.1016/S0014-5793(02)02359-1

[36] Lim R Y H, Huang N-P, Köser J, et al. Flexible phenylalanine-glycine nucleoporins as entropic barriers to nucleocytoplasmic transport. Proceedings of the National Academy of Sciences, 2006, 103(25): 9512–9517. https://doi.org/10.1073/pnas.0603521103

[37] Chin A F, Toptygin D, Elam W A, et al. Phosphorylation Increases Persistence Length and End-to-End Distance of a Segment of Tau Protein. Biophysical Journal, 2016, 110(2): 362–371. https://doi.org/10.1016/j.bpj.2015.12.013

## Others

祝好