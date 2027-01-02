# arXiv | AlphaSurf：面向蛋白质表示学习的即时表面计算

**题目**：《AlphaSurf：面向蛋白质表示学习的即时表面计算》（*AlphaSurf: On-the-Fly Surface Computations for Protein Representation Learning*）
**平台**：arXiv 预印本（q-bio.BM），未经同行评审
**发表时间**：2026 年 12 月 22 日（arXiv:2612.37254v1，仅此一版）
**第一作者**：Victor Gertner（Mines Paris, PSL Research University, CBIO；Institut Curie；INSERM U1331）
**共同指导（equal supervision）**：Frédéric Cazals（Centre Inria at Université Côte d'Azur；frederic.cazals@inria.fr）、Vincent Mallet（Mines Paris, PSL Research University, CBIO；Institut Curie；INSERM U1331；vincent.mallet@minesparis.psl.eu）；原文以 † 标注两人为共同指导
**编号**：arXiv:2612.37254v1（无 DOI 与期刊卷期信息）
**代码**：https://github.com/VictorGtn/AlphaSurf（MIT 许可）

## 摘要

基于蛋白质表面的学习是一种有力的范式，包含两个阶段：构建几何表示，并基于该表示进行学习。三角化分子表面在前一阶段发挥了核心作用，使模型能够取得良好的预测性能，代价是预处理需要较大的计算开销。为消除这一瓶颈，作者提出了 AlphaSurf，即从 α-complex 的边界导出、用作分子表面代理的单纯复形。作者称，该代理在规模和计算时间上均达到最优，同时保留了关键的几何和语义信息。AlphaSurf 将簇化复形的即时计算与学习流水线相结合。作者指出，这一做法有效地将计算瓶颈从几何预处理转移到学习本身，且不牺牲预测性能。作者以蛋白质表面编码器的新应用场景来展示这种效率，包括大规模学习、从分子动力学轨迹中学习以及即时数据增强。代码可在 `https://github.com/VictorGtn/AlphaSurf` 获取。

## 1. 引言：蛋白质表面学习与分子表面计算

### 1.1 蛋白质表面的机器学习

在蛋白质表面上的学习（learning on protein surfaces）是几何深度学习的一个分支[1]。MaSIF[2] 将这类方法引入分子，从 MSMS[3] 三角化网格中提取表面补丁；后续方法直接使用完整三角化网格并结合粗化，例如 AtomSurf[4]，或使用在表面采样并附带近似法向量的点云，例如 dMaSIF[5]。原文指出，单独使用表面网格会忽略重要的蛋白质特征，往往导致表现有限；把表面编码器与几何图等其他模态结合，可以得到更强的嵌入[1]。表面模型已被用于蛋白质设计、蛋白质–蛋白质对接，以及溶解度、驱动突变、结合位点与小分子结合的预测[1]。
上述方法都依赖表面三角化。原文指出，一旦蛋白质表面的组合结构（combinatorial structure）计算完成，三角化仍是额外的高成本步骤，会生成很大的网格；这些网格占用大量磁盘空间、处理缓慢，构成基于表面的学习框架的实际门槛[1]。

### 1.2 分子表面及其计算

蛋白质表面的研究可追溯到 Connolly 的工作[6]，这些表面是可视化与几何处理的基础工具[1]。把原子视为半径不同的相交球，最自然的分子表面是球并集的外边界，它由球冠及其相交部分构成：两个球之间为圆弧，三个球之间为点，这组基元称为球并集边界的组合结构；使用范德华半径时得到范德华表面[1]。考虑水溶剂的作用[7]，溶剂可及表面（solvent-accessible surface, SAS）定义为原子球按水探针半径扩大后的球并集边界，通常取探针半径 $r_{\mathrm{w}} = 1.4$ Å[1]。另一类经典表面由水探针在原子表面滚动得到，称为 Connolly 表面、分子表面或溶剂排除表面（solvent-excluded surface, SES），由探针与一个、两个或三个原子接触时贡献的球冠、环面凹面片与球面凹面片组成[6]；该表面处处存在切平面，因此是光滑的[1]。三角化分子表面常用于可视化，例如 MSMS[3] 生成这类网格，并被 PyMOL 等工具广泛使用[1]。

计算球并集边界的组合结构主要有两条路线。第一条路线利用 α-complex（α-复形）$K_{\alpha}$[8][9]，其计算复杂度为 $O(n\log n + k)$，其中 $k$ 为单形数量，对蛋白质经验上等于 $O(n\log n)$[10]，CGAL 提供了数值稳健的实现[11]。第二条路线利用原子的几何性质：原子半径相近，排斥力使原子间距离有下界；在此前提下，分子表面的边与面数量与球数成线性关系，并可在 $O(n\log n)$ 时间内求得[1]。MSMS 采用迭代算法与约化表面（reduced surface）这一数据结构计算目标表面（SAS 或 SES），其中编码表面组合结构的正是 α-complex 的单形[3]。
在得到球并集边界之后，有多种方法构造其三角网格。MSMS 把圆弧离散成线段，在每个面片上计算带约束网格，再缝合为单一网格；EDTSurf 与 NanoShaper 把目标 SAS 或 SES 的水平集描述投影到规则网格上，EDTSurf 使用欧氏距离变换，NanoShaper 使用射线投射，随后用移动立方体（marching cubes）算法提取三角网格，因此网格分辨率带来几何精度与计算代价之间的权衡，并影响所得形状与网格复杂度[1][12][13]。

在蛋白质表示学习中，MaSIF 率先将蛋白质三角化网格用于表示学习，带来较高的计算代价[2]。为降低负担，dMaSIF 提出在表面采样点云并附带近似法向量，作为表面代理[5]；AtomSurf 使用粗化后的三角网格[4]。原文提出直接从 α-complex 提取粗网格用于学习[1]。

### 1.3 研究出发点与贡献

作者认为，三角化分子表面的广泛使用缺乏基础性依据，原因只在于 MSMS 被当作构建表面的默认工具；这些表面完全由原子中心、半径及其在 α-complex 中的连通性决定，因此作者希望从 α-complex 的边界构建一个适合学习的代理网格[1]。
作者在引言中列出四项贡献：从数学上建立 SAS 与 α-complex 边界之间的关系；提出 AlphaSurf，一种利用该关系的分子表面单纯复形代理；表明该表示在已知应用中保持当前最佳水平的预测性能，且不受表面计算瓶颈限制；展示蛋白质表面编码器的新用例，包括大规模学习、在分子动力学（molecular dynamics, MD）轨迹上学习以及即时（on-the-fly）数据增强[1]。作者在摘要中称，该代理在大小与计算时间上是最优的（optimal in size and computational time），同时保留关键的几何与语义信息；他们同时表示，AlphaSurf 把带簇化（tufting）复形的即时计算与学习流水线结合，将计算瓶颈从几何预处理转移到学习本身，并且不牺牲预测性能[1]。原文以大规模学习、从 MD 轨迹学习和即时数据增强三个新机会来说明这种效率[1]。

![fig1](figures/fig1.png)

**图 1｜** AlphaSurf 跳过分子表面的三角化。（A）现有表面学习方法（MaSIF、AtomSurf）通常用 MSMS 对溶剂排除表面（SES）做三角化，速度慢且网格大；AlphaSurf 直接作用于原子球 α-complex 的边界，该边界的一个小偏移与球并集边界（即 SAS）同痕（定理 1）。（B）两种后处理操作在复形本身（$r \to 0$）上恢复偏移表面的连通性：被不连通曲面片共享的顶点被拆分（上），奇异边展开为三角形以使热扩散能够跨过（下）。

## 2. AlphaSurf：基于 α-complex 的快速表面表示

### 2.1 α-complex 的数学背景

一个 $k$-单纯形（$k$-simplex）定义为 $k + 1$ 个仿射无关点的凸包；在三维空间 $ℝ^3$ 中，0-单纯形是点，1-单纯形是线段，2-单纯形是三角形，3-单纯形是四面体。单纯形的面（face）由其顶点真子集定义的更低维单纯形给出，上邻面（coface）定义类似；单纯复形（simplicial complex）是一组单纯形，其中任意两个单纯形的交为空，或为其中每个单纯形的面[1]。
对一组球 $\{B_i(x_i, r_i)\}$，幂距离（power distance）$\pi(x, B_i) = \|x - x_i\|^2 - r_i^2$ 诱导幂图（power diagram），其单元为 $V_i = \{x \mid \pi(x, B_i) \le \pi(x, B_j), \forall j\}$，它推广了欧氏 Voronoi 图。这些区域之间的相交定义了规则三角化（regular triangulation）$K_{\infty}$，这是把常规 Delaunay 三角化推广到球的单纯复形；两个、三个与四个相邻幂区域分别定义 $K_{\infty}$ 中的边、三角形与四面体[1]。

若把球扩大为 $S_{\alpha} = \{B_i(x_i, \sqrt{r_i^2 + \alpha})\}$（$\alpha \ge 0$），上述两个图保持不变；这种不变性使球在幂区域中的限制可以定义为 $R_{i,\alpha} = V_i \cap B_{i,\alpha}$。α-complex $K_{\alpha}$ 是 $K_{\infty}$ 的子复形，包含所有满足“各顶点的限制 $R_{j,\alpha}$ 之交非空”的单纯形 $\Delta \in K_{\infty}$；$\alpha$ 增大使限制变大，从而包含更多单纯形，当 $\alpha$ 足够大时 $K_{\alpha}$ 等于规则三角化[1]。
几何上，$K_{\alpha}$ 中单纯形的并形成一个称为 α-shape（α-形）的底层多面体 $|K_{\alpha}|$。在 $ℝ^3$ 中，$K_{\alpha}$ 中的所有四面体都归为内部；对低维单纯形 $\Delta \in K_{\alpha}$，若其在 $K_{\infty}$ 中的所有上邻面都属于 $K_{\alpha}$，且不在凸包边界上，则 $\Delta$ 为内部；否则 $\Delta$ 位于拓扑边界 $\partial |K_{\alpha}|$ 上，而 $\partial |K_{\alpha}|$ 本身也是一个复形。在边界上，若 $\Delta$ 在 $K_{\alpha}$ 中至少有一个上邻面，则称其为正则（regular）；否则称为奇异（singular）[1]。图 2 以二维情形说明了这些概念。

![fig2](figures/fig2.png)

**图 2｜** α-complex 与球并集边界的二维示意。（左）六个球的规则三角化（顶点、边、青色三角形）及对应的幂图。（右）对应的复形 $K_0$（顶点、蓝色边、青色三角形）与球并集边界（红色圆弧）。以 $x_0$ 为中心的球贡献三段圆弧，顶点 $x_0$ 是 $K_0$ 中的正则 0-单纯形；奇异 1-单纯形 $(x_4, x_5)$ 对应边界上的两个交点 $i_7$ 与 $i_8$。

### 2.2 分子表面与 α-complex 的关系

在蛋白质上，α-complex 决定原子堆积与界面性质，并与分子表面有紧密联系[1]。例如 SAS 只涉及球集 $S = \{B_i(x_i, r_i + r_{\mathrm{w}})\}$ 的边界 $\partial |K_0|$ 上的原子，且在表面上相交的三个球对应边界中的一个三角形；MSMS 生成 SES 时所用的约化表面也具有类似的组合结构[1][3]。原文关注 $\partial |K_0|$ 与 SAS 之间的联系，因此取 $\alpha = 0$[1]。
尽管 $\partial |K_0|$ 是一个包含三角形的单纯复形，它并不等价于 SAS。其顶点是原子，与 SAS 或 SES 相比存在空间偏移；它缺少二维网格结构，既不与 SAS 同痕，也不能直接用于机器学习流水线。例如单个原子在 SAS 中是一个完整球面，而在 $\partial |K_0|$ 中是一个孤立点[1]。

为精确刻画这些差异，原文引入适当 $r$-偏移（proper $r$-offset）这一中间对象，即闵可夫斯基和的正则化边界 $T_r = \partial (|K_0| \oplus \text{B̄}_r(0))$，它有助于理解当 $r \to 0$ 时哪些拓扑性质消失[1]。定理 1 表明，存在 $r_0 > 0$，使对任意 $r \in ]0, r_0]$，α-形 $|K_0|$ 的适当 $r$-偏移 $T_r$ 与球并集边界 $\partial \cup_i S_i$ 同痕（isotopic）[1]。附录 B 的证明使用中间表面 $\mathrm{SES}_{r_{\mathrm{s}}}(\mathrm{SAS})$，即对 SAS 取探针半径 $r_{\mathrm{s}}$ 得到的 SES，并证明 SAS 与 $T_r$ 都与 $\mathrm{SES}_{r_{\mathrm{s}}}(\mathrm{SAS})$ 同痕；两个同痕均通过把体积划分为以原子或探针中心为中心的单元来构造[1]。推论 1 指出，SAS 与 $T_r$ 同胚（homeomorphic）：它们具有相同的连通分量数，且每个分量的亏格相同[1]。

当 $r \to 0$ 时，二维流形 $T_r$ 收缩到 $|K_0|$ 的多面体边界上。该极限是三角化分子网格的自然分段线性候选，但在特定退化构型下不再是拓扑二维流形；附录 C 给出了穷尽的分类，共有五类缺陷：（1）奇异三角形，在 $T_r$ 中由相隔 $2r$ 的两个不同曲面片包围，$r \to 0$ 时两个曲面片收缩到一个无向三角形上；（2）奇异悬空边，不与任何三角形相接，其柱状偏移边界收缩为一维线段；（3）被多于两个三角形共享的鳍状边；（4）通过偏移中的一个环形区域连接两个连通分量的捏合顶点；（5）边界邻域分解为多个不连通曲面片的顶点[1]。

### 2.3 AlphaSurf：面向学习的分子表面简化表示

在刻画 SAS 与边界 $\partial |K_0|$ 的差异之后，作者对边界做局部操作以减弱这些缺陷，提出适合学习的分子表面简化表示 AlphaSurf[1]。实现上，原文用 CGAL[11] 构建原子球的 α-complex，并选出对 $\partial |K_0|$ 有贡献的正则单形与奇异单形[1]。
原文结合所面向的学习方法来分析边界的拓扑缺陷；这些方法依赖基于余切拉普拉斯–贝尔特拉米算子（cotan Laplace–Beltrami operator, LBO）的热扩散[14]。缺陷 1、3、4 会把不同表面片的热扩散混在一起，因为余切 LBO 的构造会把相邻贡献相加；但这些缺陷只造成局部捷径，使热扩散发生畸变而不阻止其进行，作者认为在学习场景中可以接受[1]。

奇异边（缺陷 2）在多数情况下影响有限，例如侧链末端；偶尔它们会连接两个连通分量，从而阻止热扩散跨过这些分量。作者通过把奇异边局部展开为三角形来处理，使热量能够沿奇异边传播（图 1B 下）；其他处理方式的比较见附录 E[1]。缺陷 5 出现在一个原子向球并集边界贡献多个不连通球面片的情形：在 α-complex 中这些曲面片对应同一个顶点，从而在单纯复形中人为连接了本不连通的 SAS 曲面片，可能在蛋白质内部造成较大的捷径；该情形出现相对频繁，会严重干扰热扩散[1]。

为恢复正确连通性，作者按不连通曲面片的数量复制原子中心顶点，并根据每个曲面片的边界把每个副本与邻居相连（图 1B 上；补充图 S7）[1]。所得顶点在几何上仍然重合，但在组合结构上彼此区分，从而在不改变几何的情况下恢复球并集边界的连通性；作者借用 Sharp 与 Crane 的术语把这一过程称为簇化（tufting）[1][15]。原文指出，簇化修复了类型 1、2、3 的部分缺陷，经验上修复 95% 的奇异三角形和 97% 的鳍状边，其影响在附录 D 与 I.7 中考察[1]。此后原文把该单纯复形简称为 AlphaSurf 网格（AlphaSurf mesh）[1]。

另一项处理是去除不暴露于溶剂的内部空腔。作者考虑加权规则三角化的外部三维单元，并在两个外部单元共享一个外部面时将它们相连；包含无限单元的连通分量定义了与溶剂相连的外部区域，无法到达无穷远的有限外部单元连通分量作为封闭空腔被排除。表面面片是这一与无穷远连通的外部分量和其余单元之间的界面，加上两个与无穷远连通的外部单元之间的奇异面（补充图 S7 左）[1]。

原文在可复现性声明中指出，AlphaSurf 的实现与全部实验代码在该文摘要给出的公开仓库中提供，采用 MIT 许可；完整算法细节与理论证明，包括簇化流程与定理 1 的证明，见附录 A、B、D[1]。

### 2.4 经验验证

作者在大规模 PINDER 数据集[16] 的单体上计算蛋白质表面，并与最常用的网格化工具 MSMS[3] 以及更快的 EDTSurf[12] 和 NanoShaper（v2）[13] 比较；这些工具是为大型复合物的可视化而开发的，并未针对面向学习的即时处理进行优化[1]。原文评估计算代价与所得表面的几何有效性，并指出 DiffusionNet[14] 等现代表面编码器依赖谱方法，要求网格只有一个连通分量，因此在学习流水线中通常只保留最大的连通分量，丢弃其余分量。若被丢弃的顶点至多占原顶点的 $x$%，则称该表面网格在 $x$% 下可用；不同阈值下的可用性见补充图 S17，后续采用 1% 作为阈值[1]。

原文报告，在现有工具的推荐设置下，AlphaSurf 比它们明显更快、网格也更粗：在约 1,300 个顶点的匹配规模下，AlphaSurf 用时 27 ms，粗化 MSMS 用时 258 ms；未粗化的 MSMS 用时 122 ms、生成约 13,000 个顶点；这一结果不需要调节参数[1]。为达到相近的顶点数，AtomSurf 对 MSMS 网格做粗化，反而增加表面创建时间[1][4]。大幅降低 NanoShaper 与 EDTSurf 的网格尺度（grid scale, $\mathrm{gs}$，即每 Å 的网格点数）可获得在规模与计算时间上与 AlphaSurf 接近的粗网格，代表性例子见附录 F.2；这些激进的低分辨率设置超出了这些方法原本评估的范围[1]。

这些方法为换取可处理性付出了代价。NanoShaper 须使用 0.3 的网格尺度才能达到有竞争力的运行时间，但表面出现碎片化，可用网格不足 70%，而 AlphaSurf 生成的网格 100% 可用；EDTSurf 在网格尺度 0.4 时仍保留 99% 的可用性，但网格过度平滑[1]。原文据此总结，AlphaSurf 的性质适合超快、粗粒度的蛋白质表面网格化[1]。

![fig3](figures/fig3.png)

**图 3｜** 在 PINDER 数据集上不同分子表面生成方法的效率、表面大小与可用性。

表面学习模型通过网格上的热扩散传播特征；在评估了网格的效率与整体可用性之后，原文考察粗网格是否仍能保持忠实的扩散。由于 AlphaSurf 的表面直接以原子为顶点，存在偏移[1]。图 4 将每个网格上的热扩散与全分辨率 MSMS 参考表面比较，比较对象包括热核签名（heat kernel signature, HKS，与 DiffusionNet 中相同）以及参考表面上采样点之间的核值 $K_t(i, j)$[1]。比较取 $t = 10$，并在把每种方法的平均表面积与参考匹配之后进行；基于核的衰减（补充图 S15），考察距离小于 15 Å 的点对[1]。

结果显示，AlphaSurf 比网格尺度 0.3 的 NanoShaper 与 EDTSurf 更忠实；只有更大的网格，或由参考网格本身抽稀得到的粗化 MSMS，表现更好[1]。簇化阻止了热扩散在不连通曲面片之间泄漏，并改善了最差情形；NanoShaper 也存在泄漏问题；奇异边处理的影响有限，详见附录 E[1]。原文认为，尽管存在偏移与粗分辨率，AlphaSurf 网格在经验上允许忠实的热扩散[1]。

![fig4](figures/fig4.png)

**图 4｜** 相对全分辨率 MSMS 表面，粗网格上热扩散的保真度。左：与参考结果相比，热核签名（HKS，上）以及 $t = 10$ 时、距离小于 15 Å 的点对之间的热核 $K_t(i, j)$（下）的 Pearson 相关系数，按最差的 $N$% 蛋白取平均。右：各网格上从结合口袋中源点出发的热核，配色按图例（上排：AlphaSurf、MSMS、EDTSurf $\mathrm{gs} = 0.5$；下排：去除簇化的 AlphaSurf、MSMS + coarsening、NanoShaper $\mathrm{gs} = 0.5$），其中 $\mathrm{gs}$ 表示网格尺度。

## 3. 在 AlphaSurf 网格上的学习

作者接下来在现有任务上检验 AlphaSurf 生成的粗网格能否保持基于表面的方法的当前最佳性能，并进一步考察此前表面方法难以触及的用例，包括动力学数据上的学习与即时数据增强[1]。
学习实验沿用 AtomSurf[4] 的设置：模型把残基级蛋白质图编码器 ProNet[17] 与表面编码器 DiffusionNet[14] 结合，并在图表示与表面表示之间进行双向通信；除所用的表面网格外，输入特征与超参数均保持不变[1]。对三角网格还需要额外预处理，例如计算 Laplace–Beltrami 算子的特征向量；这些步骤的耗时拆分见附录 I.5[1]。原文报告 20 个 CPU 上的摊销处理吞吐量，并将其与训练循环在 GPU 上的处理时间比较[1]。

### 3.1 现有任务上的预测性能

MaSIF-Ligand 任务包含约 2,000 个结合口袋，目标是把每个口袋按其结合物分为七类（原文称 seven possible cofactors，即七种可能的辅因子）；原文以平衡准确率（balanced accuracy，各类召回率的平均）作为性能指标，并将它与吞吐量作图（图 5），图中阴影区域表示数据准备时间超过处理时间[1]。AlphaSurf、NanoShaper 与 MSMS 取得相近的性能，EDTSurf 落后 2 到 5 个百分点；MSMS 对于即时预处理而言过于缓慢[1]。

Pinder-Pair 是 AtomSurf 提出的任务，包含约 42,000 个全态（holo）训练二聚体；给定二聚体的两个单独单体，任务预测哪些残基对在结合复合物中距离小于 5 Å[1]。原文采用相同的吞吐量–性能分析，并按二聚体性质（同源 homo 或异源 hetero）以及单体难度（holo、无配体态 apo 与 AlphaFold2 预测结构 AF2）拆分性能[1]。

![fig5](figures/fig5.png)

**图 5｜** 所评估分子表面表示的预测性能与输入构建吞吐量之间的关系，覆盖 MaSIF-Ligand（左上）与 Pinder-Pair（其余面板）两个任务；竖线表示每个蛋白的模型训练吞吐量。

原文报告，AlphaSurf 与 EDTSurf 是仅有的两种足够快、可在该任务上即时生成的表示；AlphaSurf 与慢两到三倍的表面表现相当，在 Apo-Hetero 与 AF2-Hetero 两个设置上整体最佳并优于 MSMS；在相近吞吐量下，AlphaSurf 优于 EDTSurf[1]。

### 3.2 新用例：大规模学习、数据增强与动力学学习

在大规模任务方面，S3F[18] 提出一种基于表面的突变稳定性预测方法，并表明编码表面使预测性能优于其 S2F 方法；S3F 用 dMaSIF[5] 生成表面点云，在大型训练集上以去遮蔽（demasking）目标预训练结构编码器，再根据预测的 logits 为氨基酸替换打分，并用 ProteinGym 基准[19] 上的深度突变扫描（deep mutational scanning, DMS）实验结果验证预测；该基准覆盖 217 个实验、超过 240 万个突变[1]。
作者提出把 S3F 的点云生成替换为由 α-complex 导出的点云，同时严格保留其他所有方面[1]。原文指出，dMaSIF 的随机性使其需要大量顶点，谱特征计算成为瓶颈；S3F 实际预计算了这些算子，产生数百万个文件与 TB 级数据[1]。AlphaSurf 用远少的点获得相近的性能，并使即时数据生成快约 80 倍[1]。在 CATH 预训练集上（20 个工作进程 worker、一块 H100），S3F 的 Spearman 相关系数为 0.470，平均表面顶点数为 4,136，每个蛋白的表面生成与特征化时间为 424 ms，前向加反向传播时间为 56.5 ms（批量大小 batch size 8）；α-S3F 的对应数值为 0.474、563、5.2 ms 与 23.8 ms（表 1）[1]。

**表 1　S3F 与 α-S3F 在 ProteinGym 上的 Spearman 相关系数、平均顶点数与耗时**

| 方法 | Spearman 相关系数 | 顶点数 | 表面生成与特征化 (ms/蛋白) | 前向 + 反向 (ms) |
|---|---:|---:|---:|---:|
| S3F | 0.470 | 4,136 | 424 | 56.5 |
| α-S3F | 0.474 | 563 | 5.2 | 23.8 |

注：表面生成与特征化在 CATH 预训练集上测量（20 个工作进程、一块 H100）；前向 + 反向时间为批量大小 8 下的每蛋白耗时[1]。

即时预处理免去了单独的预处理步骤，也避免把数 GB 的预计算算子存入磁盘，便于方法被采用[1]。在中等规模数据集之外，作者还提出预计算不可行时的用例。数据增强（data augmentation）是其中一类，形式为对输入坐标加入轻度噪声；这种增强在几何图学习流水线中很常见，例如原文所用的图编码器 ProNet 在其原始论文中使用尺度为 0.5 Å 的高斯噪声[1][17]。作者在计算表面之前向蛋白质坐标注入噪声，并在 PINDER 数据集上进行实验（图 6）[1]。原文报告，0.5 Å 的噪声水平在 Holo 与 Apo 上表现最好，使 Holo、Apo 与 AF2 的 AUROC（受试者工作特征曲线下面积）分别提高 0.3、0.8 与 0.2 个百分点；Apo 上更大的增益表明对未结合结构的泛化得到增强[1]。

![fig6](figures/fig6.png)

**图 6｜** Pinder-Pair 上的坐标噪声数据增强。使用坐标噪声训练（紫色）与未增强的 AlphaSurf 基线（蓝色，三个随机种子的均值 ± 标准差）的对比。

作者接着讨论在动力学数据上的学习。MISATO 数据集[20] 包含 15,000 条从 holo 构象出发的蛋白质–配体复合物短 MD 模拟，每条含 100 个 MD 帧；Guo 等（2025）[21] 定义了结合位点预测任务，目标是预测 holo 结构中距配体 10 Å 以内的残基[1]。作者训练一个以单个构象为输入的模型，在每个 epoch（训练轮次）随机采样一帧；这可视为另一种数据增强策略，使模型接触替代构象，而不使用人工坐标噪声[1]。对照模型仅在全态（holo）构象上训练，两个模型都在 holo 构象上测试；原文还与 Portal 等（2026）[22] 报告的最佳模型（R-EGNN，使用距离与距离图边）比较，该模型未报告 AUROC 与 AUPRC（精确率–召回率曲线下面积）[1]。

**表 2　MISATO 数据集上的结合位点预测性能**

| 表面 | 训练方式 | F1 分数 | AUROC | AUPRC |
|---|---|---:|---:|---:|
| DistoDyn† | – | 46.4% | – | – |
| EDTSurf $\mathrm{gs} = 0.4$ | Holo conformations | 45.6 ± 0.8% | 84.1 ± 0.3% | 43.0 ± 1.0% |
| EDTSurf $\mathrm{gs} = 0.4$ | Random frames | 47.0 ± 1.0% | 84.6 ± 0.6% | 46.2 ± 0.7% |
| AlphaSurf | Holo conformations | 51.6 ± 0.6% | 87.4 ± 0.5% | 51.3 ± 0.6% |
| AlphaSurf | Random frames | 53.8 ± 0.2% | 87.8 ± 0.2% | 55.0 ± 0.5% |

注：DistoDyn† 为 Portal 等（2026）报告的最佳模型，其 AUROC 与 AUPRC 未报告；其余行的数值为三个随机种子的均值 ± 标准差[1]。

原文据此认为，这些结果支持把 MD 帧采样作为一种有原则的结构数据增强形式；EDTSurf 落后于 AlphaSurf，从动态增强中获益也更少，原文认为这可能源于 EDTSurf 对细小表面口袋的过度平滑[1]。

## 4. 讨论与作者指出的局限

作者回到分子表面计算的基础，指出现有基于表面的学习方法可以使用更粗、更快的表面[1]。AlphaSurf 直接从 α-complex 构建网格，用时 27 ms、约 1,300 个顶点，且无需调参；在相同规模下比粗化 MSMS 快约 10 倍，在谱计算占主导的端到端流程中快 2–3 倍[1]。作者指出，以这一代价，AlphaSurf 在 MaSIF-Ligand 与 Pinder-Pair 上与基于 MSMS 的网格表现相当，而成本相近的低分辨率 EDTSurf 会损失精度[1]。作者据此认为，即时表面计算变得可行：噪声增强使 Pinder-Pair 的 AUROC 提高 0.2–0.8 个百分点，在 MD 帧上训练使 MISATO 的 F1 提高 2.2 个百分点，S3F 的表面生成成本降低约 80 倍且 ProteinGym 性能不变[1]。

作者也说明了工作的若干局限。大部分预处理时间花在谱计算上；未来使用更小的模型与更少的特征向量可以得到更轻的方法，把运行时间再降低一个数量级，考察此类方法的性能是有意义的后续工作[1]。作者还提出，由于原子移动时 AlphaSurf 网格可以重新计算，表面编码器可以集成到生成模型中，用于为候选结合物打分或作为模型的消息传递组件，走向表面感知的蛋白质生成[1]。

## 参考资料

[1] Gertner V, Cazals F, Mallet V. AlphaSurf: On-the-Fly Surface Computations for Protein Representation Learning. arXiv:2612.37254, 2026. https://arxiv.org/abs/2612.37254

[2] Gainza P, Sverrisson F, Monti F, Rodolà E, Boscaini D, Bronstein M M, Correia B E. Deciphering interaction fingerprints from protein molecular surfaces using geometric deep learning. Nature Methods, 2020, 17(2): 184–192. https://doi.org/10.1038/s41592-019-0666-6

[3] Sanner M F, Olson A J, Spehner J-C. Reduced surface: An efficient way to compute molecular surfaces. Biopolymers, 1996, 38(3): 305–320. https://doi.org/10.1002/(SICI)1097-0282(199603)38:3%3C305::AID-BIP4%3E3.0.CO;2-Y

[4] Mallet V, Attaiki S, Miao Y, Correia B, Ovsjanikov M. AtomSurf: Surface Representation for Learning on Protein Structures. arXiv:2309.16519, 2024. https://arxiv.org/abs/2309.16519

[5] Sverrisson F, Feydy J, Correia B E, Bronstein M M. Fast End-to-End Learning on Protein Surfaces. In: Proceedings of the IEEE/CVF Conference on Computer Vision and Pattern Recognition (CVPR), 2021: 15267–15276. https://doi.org/10.1109/CVPR46437.2021.01502

[6] Connolly M L. Solvent-Accessible Surfaces of Proteins and Nucleic Acids. Science, 1983, 221(4612): 709–713. https://doi.org/10.1126/science.6879170

[7] Lee B, Richards F M. The interpretation of protein structures: Estimation of static accessibility. Journal of Molecular Biology, 1971, 55(3): 379–400. https://doi.org/10.1016/0022-2836(71)90324-X

[8] Akkiraju N, Edelsbrunner H. Triangulating the surface of a molecule. Discrete Applied Mathematics, 1996, 71(1–3): 5–22. https://doi.org/10.1016/S0166-218X(96)00054-6

[9] Edelsbrunner H. The union of balls and its dual shape. Discrete & Computational Geometry, 1995, 13(3–4): 415–440. https://doi.org/10.1007/BF02574053

[10] Cazals F, Kanhere H, Loriot S. Computing the volume of a union of balls: A certified algorithm. ACM Transactions on Mathematical Software, 2011, 38(1): 1–20. https://doi.org/10.1145/2049662.2049665

[11] The CGAL Project. CGAL User and Reference Manual, 6.2 edition. https://www.cgal.org

[12] Xu D, Zhang Y. Generating Triangulated Macromolecular Surfaces by Euclidean Distance Transform. PLoS ONE, 2009, 4(12): e8140. https://doi.org/10.1371/journal.pone.0008140

[13] Decherchi S, Rocchia W. A General and Robust Ray-Casting-Based Algorithm for Triangulating Surfaces at the Nanoscale. PLoS ONE, 2013, 8(4): e59744. https://doi.org/10.1371/journal.pone.0059744

[14] Sharp N, Attaiki S, Crane K, Ovsjanikov M. DiffusionNet: Discretization Agnostic Learning on Surfaces. ACM Transactions on Graphics, 2022, 41(3): 1–16. https://doi.org/10.1145/3507905

[15] Sharp N, Crane K. A Laplacian for Nonmanifold Triangle Meshes. Computer Graphics Forum, 2020, 39(5): 69–80. https://doi.org/10.1111/cgf.14069

[16] Kovtun D, Akdel M, Goncearenco A, et al. PINDER: The protein interaction dataset and evaluation resource. bioRxiv, 2024. https://doi.org/10.1101/2024.07.17.603980

[17] Wang L, Liu H, Liu Y, Kurtin J, Ji S. Learning Hierarchical Protein Representations via Complete 3D Graph Networks. arXiv:2207.12600, 2022. https://arxiv.org/abs/2207.12600

[18] Zhang Z, Notin P, Huang Y, Lozano A C, Chenthamarakshan V, Marks D, Das P, Tang J. Multi-Scale Representation Learning for Protein Fitness Prediction. In: Advances in Neural Information Processing Systems 37 (NeurIPS), 2024: 101456–101473. https://doi.org/10.52202/079017-3217

[19] Notin P, Kollasch A W, Ritter D, et al. ProteinGym: Large-Scale Benchmarks for Protein Fitness Prediction and Design. In: Advances in Neural Information Processing Systems 36 (NeurIPS), 2023: 64331–64379. https://doi.org/10.52202/075280-2810

[20] Siebenmorgen T, Menezes F, Benassou S, et al. MISATO: machine learning dataset of protein–ligand complexes for structure-based drug discovery. Nature Computational Science, 2024, 4(5): 367–378. https://doi.org/10.1038/s43588-024-00627-2

[21] Guo P, Correia B, Vandergheynst P, Probst D. Boosting protein graph representations through static-dynamic fusion. In: Proceedings of the 42nd International Conference on Machine Learning (ICML), PMLR 267, 2025: 20777–20792. https://proceedings.mlr.press/v267/guo25b.html

[22] Portal N, Karroucha W, Mallet V, Bonomi M. Learning Dynamic Protein Representations at Scale with Distograms. bioRxiv, 2026. https://doi.org/10.64898/2026.01.29.702509

## Others

祝好~