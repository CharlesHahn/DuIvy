# JCIM | SolvationFepDriver：一个自动化的显式溶剂自由能评估流水线

**题目**：《SolvationFepDriver：一个自动化的显式溶剂自由能评估流水线》（*SolvationFepDriver: A Streamlined Pipeline for Explicit-Solvent Free Energy Evaluations*）
**期刊**：*Journal of Chemical Information and Modeling*（JCIM，ACS），2026 年（Application Note）
**发表时间**：2026 年 12 月 9 日在线发表（卷、期、页码尚未分配）
**第一作者**：Julia Rune（KTH Royal Institute of Technology，Division of Theoretical Chemistry and Biology, School of Engineering Sciences in Chemistry, Biotechnology and Health，Stockholm, Sweden）
**通讯作者**：Mårten S. G. Ahlquist（KTH Royal Institute of Technology，Division of Theoretical Chemistry and Biology, School of Engineering Sciences in Chemistry, Biotechnology and Health，Stockholm, Sweden；ahlqui@kth.se）
**DOI**：10.1021/acs.jcim.6c02992　**PMID**：43158443

## 摘要

准确预测溶液相反应性与热力学仍是计算化学面临的核心挑战之一。要达到足够的精度，需要显式描述溶剂并进行广泛采样，炼金自由能计算可满足这两项要求。然而在实践中，复杂的体系准备、力场参数化与繁琐的数据分析使这类计算在很大程度上仍局限于领域专家。

为使更广泛的计算化学研究群体能够开展这类计算，作者提出了全自动显式溶剂计算流水线 SolvationFepDriver。该流水线将高斯软核势与自动化数据处理集成到简洁的 Python 接口中，消除了常规流程中的技术复杂性。作者使用中性物种与离子两类数据集开展了广泛的基准测试，展示了该流水线的准确性与效率。作者还评估了过渡金属氧化还原电位与蛋白–配体结合亲和力，以展示该流水线的广泛适用性。这一简化的框架为更广泛的计算化学研究群体提供了开箱即用的工具，用于开展严格的显式溶剂热力学计算。

![graphical_abstract](figures/graphical_abstract.png)

**图摘要｜** SolvationFepDriver 通过改变耦合参数 $\lambda$，在显式溶剂中计算溶剂化自由能

## 1. 引言：溶剂效应与显式溶剂自由能计算

准确预测溶液相的反应性与热力学是计算化学面临的核心挑战之一[1]。在物理、化学与生物体系中，溶剂环境是分子行为的主要驱动因素[2][3]；溶剂通过复杂的溶质–溶剂相互作用稳定中间体、移动活化能垒并控制机理选择性，从而从根本上改写体系的自由能面。这种影响在界面体系中尤为突出，在非均相电催化、氧化与加氢等过程中起决定性作用：周围液体同时决定总体反应活性与结构稳定性，有时可使反应速率改变达 9 个数量级[4][5]。因此，理解这些溶剂效应对于推进凝聚相化学至关重要，而溶剂化自由能是量化这些相互作用的关键热力学描述符[1]。

在溶剂化建模中，计算速度与物理精度之间存在严格的权衡。量子力学（quantum mechanics, QM）计算中，隐式溶剂模型因效率较高而被广泛采用[6]，但这类模型缺少原子尺度细节，难以刻画显式氢键网络、溶剂重组熵以及高电荷物种与复杂环境的行为[7]。通过微溶剂化补充原子细节的尝试受限于如何确定离散溶剂分子的数目与几何构型[8][9]；从头算分子动力学（ab initio molecular dynamics, MD）对常规使用而言代价过高。与之相反，分子力学领域依赖经典显式模型与广泛的相空间采样来获得高精度[10]，这一做法能够严格刻画近邻溶质–溶剂接触与长程相互作用网络。在该框架下，原文称，炼金自由能微扰（alchemical free-energy perturbation, FEP）已成为计算绝对溶剂化自由能的金标准[10][11]：显式表示周围介质使 FEP 能够自然处理混合溶剂、电解质以及结构化蛋白结合口袋等复杂非均匀环境。

FEP 在理想情况下能够提供隐式模型所缺少的精度与通用性，但实际使用面临较高的技术门槛。用户需要在多个软件平台之间完成复杂的体系准备、自定义力场生成与严格的统计分析，因此显式溶剂计算主要仍局限于领域专家。为消除这些技术复杂性并弥合量子化学与经典模拟群体之间的可及性差距，作者提出了 SolvationFepDriver[1]。该流水线原生实现于开源、基于 Python 的量子化学软件包 VeloxChem 中[12][13]。作者表示，它把完整的显式溶剂 FEP 流程自动化，将多步骤的繁琐过程转化为易于使用的工具，使跨学科用户能够将严格的显式溶剂模型纳入研究[1]。

## 2. 方法

### 2.1 理论框架与软核势

SolvationFepDriver 通过炼金变换计算相互作用参考态与非相互作用参考态之间的自由能差。在方案的每个阶段，耦合参数 $\lambda$ 在 0 到 1 之间对相应的末端态哈密顿量进行线性插值，即 $H(\lambda) = (1 - \lambda)H_0 + \lambda H_1$；通过逐步关闭非键相互作用，溶质被转化为非相互作用状态。由于连续模拟这一变换在计算上不可行，该炼金路径在固定的 $\lambda$ 值处被离散为若干模拟窗口。当相邻 $\lambda$ 窗口之间具有足够的相空间重叠时，总自由能变化可由采样构型估计。非键势在短原子间距离处的发散是这一表述的固有问题：随相互作用减弱，近距离接触更易出现，若在相互作用更强的状态下评估这些构型，可能产生较大的能量涨落。

传统的分离移位软核势通过把 Lennard-Jones（LJ）势以及适用时的库仑势中的原子间距离替换为依赖 $\lambda$ 的有效距离来处理上述问题[14][15]，但这种做法引入了非线性的 $\lambda$ 依赖，影响计算效率。于是，Bennett 接受率（Bennett acceptance ratio, BAR）[16][17]、多态 Bennett 接受率（multistate Bennett acceptance ratio, MBAR）[18]与热力学积分（thermodynamic integration, TI）[19]等方案的势能需要在多个 $\lambda$ 状态上评估，评估既可随模拟同时进行，也可在后处理阶段完成[20]。为简化跨状态能量评估，SolvationFepDriver 采用排斥型高斯软核（repulsive Gaussian soft-core, GSC）势[21]。该势被加到标准非键相互作用能上，其中 $R_{\mathrm{min}}$ 是 LJ 势极小值处的粒子间距离，$X$ 默认取 4，$\alpha = 5$ kcal/mol 与 $\beta = 5$ 分别控制排斥的幅度与有效作用范围。

GSC 势的主要作用是在短距离处平滑地限制相互作用能，以防数值奇点；原文认为，这些默认参数对标准的溶质–溶剂组合较为稳健。对于末端态相空间重叠仍然困难的复杂环境，用户可以通过 Python 接口直接调节 $\alpha$ 与 $\beta$。该方案在保留杂化哈密顿量线性 $\lambda$ 依赖的同时，促进状态之间的构型重叠[21]。

### 2.2 炼金变换方案

该实现采用四阶段解耦方案，与 GSC 势协同工作。阶段 1 逐步湮灭溶质的库仑与 LJ 相互作用，同时引入 GSC 势；阶段 2 再移除 GSC 势，得到完全非相互作用的参考态。阶段 1 与 2 不仅消除溶质–溶剂相互作用，也消除溶质分子内的非键相互作用；为处理后者，阶段 3 与 4 在真空中重复同样的两阶段变换，从而闭合热力学循环。溶液相模拟在等温–等压（isothermal–isobaric, NPT）系综中进行（298.15 K、1 atm），采用朗之万（Langevin）积分器与蒙特卡洛（Monte Carlo）恒压器，每个窗口使用 10 ps 平衡与 1 ns 生产采样。真空参考态则采用标准 Langevin 动力学采样，不设置周期性边界条件。

### 2.3 自动化工作流与系统准备

在传统设置中，上述方案需要由结构生成、电荷推导、参数化、溶剂化、模拟与分析等独立程序拼装完成（图 1a，步骤 1–7）。用户要在不同程序之间转换文件、定义软核势、为每个 $\lambda$ 窗口准备并提交一个模拟任务，并在参数缺失或相邻窗口重叠不佳等情况下返回前面的步骤。SolvationFepDriver 在单个 Python 会话中完成全部步骤（图 1b）：在最简形式下，用户实例化驱动器，通过简化分子线性输入规范（SMILES）字符串、坐标文件或化学名称定义溶质（步骤 1），然后调用 compute 方法；原文称这一过程只需三行代码。

![fig1](figures/fig1.png)

**图 1｜** (a) 传统炼金溶剂化自由能流程，用户需要准备并连接各步骤（1–7）；黑色箭头表示步骤之间传递的文件，灰色线表示用户的脚本与手动检查，红色虚线表示典型的手动修正。(b) SolvationFepDriver 以三行 Python 代码完成步骤 1–7。

在该调用内部，溶质由通用 Amber 力场（general Amber force field, GAFF）[22]参数化（步骤 2–3），其部分电荷由约束静电势（restrained electrostatic potential, RESP）拟合[23]得到，拟合所用电势在 HF/6-31G* 理论水平下计算。随后，驱动器构建具有 1 nm 填充的模拟盒，默认使用扩展简单点电荷（Extended simple point charge, SPC/E）水模型（步骤 4），识别炼金区域，并用 GSC 势构建依赖 $\lambda$ 的力场（步骤 5）。平衡与生产采样（步骤 6）在 VeloxChem 中通过图形处理器（GPU）加速的 OpenMM 引擎[24]完成，默认采用非对称的 26 个 $\lambda$ 窗口安排：溶液相阶段 1 与 2 分别为 6 与 11 个窗口，真空阶段 3 与 4 分别为 6 与 3 个窗口，且无需逐窗口的输入文件或作业脚本。

在分析阶段（步骤 7），每个窗口初始的未平衡部分会被自动检测并丢弃[25]，自由能差与自助法（bootstrap）不确定度由 MBAR 的 pyMBAR 实现估计，该实现以最优方式合并所有 $\lambda$ 窗口的重叠数据[18]。为帮助用户评估可靠性，该流水线会计算状态重叠矩阵 $O$，并可通过单次调用可视化；当相邻窗口间的重叠低于推荐的 0.03 阈值时，流水线会发出警告[26]。出现这种情况时，用户可以通过 Python 接口覆盖默认 $\lambda$ 安排，插入中间窗口或延长采样。作者同时指出，足够的重叠是收敛的必要条件，但缓慢的构象变化仍可能不被检测，因此在相互独立的重复计算之间比较分阶段的自由能仍是最佳实践[26]。所有默认值均可通过 Python 接口修改，包括盒子填充、溶剂（也支持非水溶剂与混合溶剂）、经量子力学精修的力场、模拟时长与 $\lambda$ 安排；以 OpenMM[24]或 GROMACS[27]格式准备的体系也可直接读取。带有全部可调设置注释的示例脚本见补充材料 S1–S3 节[1]。

## 3. 结果与讨论

### 3.1 中性分子与离子的基准

得益于其 Python 架构，该实现提供模块化工作流，可原生扩展至大型分子库，并容易集成到现有 Python 工作流中：用户遍历化学标识符列表，每个化合物依次通过完整流程（图 1），并可在 GPU 集群上采用标准批处理调度。作为概念验证，作者用 SolvationFepDriver 计算了 FreeSolv 数据库[28]中 595 个中性化合物的水合自由能（图 2a）；结构由 SMILES 生成，并使用 GAFF 与 RESP 电荷即时参数化。该流水线取得 1.18 kcal/mol 的平均绝对误差（mean absolute error, MAE）、0.22 kcal/mol 的平均符号误差（mean signed error, MSE）与 1.65 kcal/mol 的均方根误差（root-mean-square error, RMSE）。

在误差超过 5.0 kcal/mol 的 8 个化合物中（表 S2），有 6 个在 FreeSolv 的 GAFF/AM1-BCC 参考计算中呈现相同符号的误差[28][29]；原文认为，这些误差反映的是力场局限：葡萄糖（glucose）与木糖（xylose）被欠溶剂化，而三聚氰酸（cyanuric acid）、bromacil、dialifor 与三乙酸甘油酯（triacetin）被过溶剂化。其余两个化合物甲芬那酸（mefenamic acid）与敌百虫（trichlorfon）的误差则特定于该流程：由 SMILES 生成的单一构象拟合得到的 RESP 电荷，可能误表征其分子内氢键基团。原文指出，在筛选应用中，这类情形可以预先识别：已知对 GAFF 有问题的化合物类别可用子结构过滤器筛出；对于默认基组之外的元素，可用合适基组推导电荷或由用户提供（补充材料 S1 节）。

![fig2](figures/fig2.png)

**图 2｜** (a) FreeSolv 数据库中 595 个中性化合物的计算水合自由能与实验值对比。(b) 默认流水线（GAFF/RESP）与 MACE-OFF24-SC 机器学习势模型预测结果的比较；水平误差棒表示实验不确定度超过 0.6 kcal/mol 的数据点。

为将上述结果置于近期方法学进展的背景中，作者把该自动化基线方法与 Moore 等人提出的 MACE-OFF24-SC 机器学习势模型[30]进行比较；比较使用该模型基准中的 36 个化合物，这些化合物全部属于图 2a 的集合，其选择覆盖了多样的官能团，并在 pH 7 下明确为中性[30]。两种模型的偏差方向相反（图 2b）：GAFF/RESP 偏向过正（$\mathrm{MSE} = +0.81$ kcal/mol），MACE-OFF24-SC 则略偏向过负（$\mathrm{MSE} = -0.37$ kcal/mol）。原文解释，固定电荷与有限的原子类型集合会欠极化强氢键基团；MACE-OFF24-SC 在 ωB97M-D3(BJ) 数据上训练，未针对凝聚相拟合，因而略倾向于过溶剂化。

原文报告，单块 GPU 上每次计算的中位 GPU 时间为 6.6 min（表 S4）。为便于比较，作者在同一块 GPU 上、采用相同的力场、起始结构与每窗口采样，用传统 GROMACS 流程[27]重复计算了图 2b 的 36 个化合物（S5.1 节）。GROMACS 每次计算需要 21.3 min 的 GPU 时间，超过前者的三倍，而两者精度相当（两个程序给出的自由能平均相差 0.9 kJ/mol）。除计算机时间外，作者还指出 SolvationFepDriver 节省了工作时间：结构生成、含 RESP 电荷的力场参数化、溶剂化、模拟与分析都在单个程序内自动完成，无需像传统流程那样在多个独立软件包之间传递文件（图 1）。

原文指出，准确描述带电物种的溶剂化热力学仍然十分困难。为评估该流水线对带电物种的表现，作者计算了取自 IonSolv 数据库[31]的一组离子的水溶液溶剂化自由能（图 3）。由于显式 FEP 计算在周期性边界条件下进行，并未显式模拟气–液界面；为恢复带电物种的物理溶剂化自由能（相对于本征溶剂化自由能而言），作者对计算得到的自由能施加一个依赖力场的校正项（$-q\phi$，其中 $q$ 为电荷，$\phi$ 为 Galvani 电位），用于计入溶质跨过真空–体相溶剂界面时的 Galvani 电位[32]。对于该工作采用的 cSPC/E 水模型，该校正对应每单位电荷 −13.8 kcal/mol 的位移。施加 Galvani 电位校正后，恢复的物理自由能与实验基准的偏差与原始 IonSolv 数据集报道的结果一致，总体 MAE 为 4.21 kcal/mol。图 3 分别以红色与蓝色标出阴离子与阳离子，其中阳离子的 MAE 为 4.19 kcal/mol，阴离子的 MAE 为 4.23 kcal/mol。

![fig3](figures/fig3.png)

**图 3｜** IonSolv 数据库中带电物种的计算水溶液溶剂化自由能与实验值对比。阴离子和阳离子分别以红色与蓝色区分；计算值已按 Galvani 电位校正（每单位电荷 −13.8 kcal/mol）调整。

### 3.2 过渡金属氧化还原电位：[Ru(bpy)₃]³⁺/²⁺ 电对

为展示该流水线更广泛的适用性，作者把评估扩展到过渡金属配合物，计算了三（联吡啶）钌（tris(bipyridine)ruthenium）[Ru(bpy)₃]³⁺/[Ru(bpy)₃]²⁺ 电对在水中的标准还原电位[33]。在该部分，作者将显式溶剂 FEP 方法与隐式溶剂模型 CPCM（导体极化连续介质模型，Conductor-like Polarizable Continuum Model）和 SMD（基于溶质电子密度的溶剂化模型，Solvation Model based on Density）在三种交换–相关泛函 B3LYP、PBE0 与 CAM-B3LYP 下进行比较（图 4）。密度泛函理论（density functional theory, DFT）导出的部分电荷使用相应泛函与 def2-TZVP 基组计算。为确保金属–溶剂非键相互作用的稳健描述，钌中心的 LJ 力场参数默认更新为 Šebesta 等人报道的数值，这些参数专门针对超分子模型进行拟合[34]。FEP 得到的溶剂化自由能按各自电荷施加与上述相同的 Galvani 电位校正。

![fig4](figures/fig4.png)

**图 4｜** 三（联吡啶）钌配合物氧化还原电对的标准还原电位比较。(a) 在 B3LYP、PBE0 与 CAM-B3LYP 泛函下，采用隐式（CPCM、SMD）与显式（FEP）溶剂化模型计算得到的还原电位；虚线表示实验参考值 1.26 V vs NHE。(b) 钌配合物的三维几何结构。

原文报告，显式溶剂 FEP 方法得到的结果比 CPCM 与 SMD 连续介质模型更接近 1.26 V（相对于标准氢电极，normal hydrogen electrode, NHE）的实验参考值（图 4a）。隐式模型系统性地低估还原电位：CPCM 给出的数值在 1.05 至 1.13 V 之间，SMD 的偏差更大，数值范围为 0.68 至 0.76 V；与之相比，FEP 计算在三种泛函下均一致地给出 1.23 至 1.24 V 的电位。原文将 SMD 模型在此情形下较大的偏差归因于其原始参数化：该模型面向中性及单价有机物种，未针对高价过渡金属配合物。作者据此指出，显式 FEP 方法在标准隐式模型偏差较大的情形下把绝对误差降至 0.03 V。

### 3.3 非均匀环境：蛋白–配体结合

除均匀体相溶剂外，同一套机制还可扩展到蛋白结合口袋等非均匀环境，此时只需定义炼金区域。按标准分子动力学流程准备的蛋白–配体体系可直接从 OpenMM 或 GROMACS 文件读取（代码清单 S2）。绝对结合自由能由两次 FEP 计算之差得到：一次把配体从溶剂化复合物中解耦，另一次把配体从体相水中解耦。唯一额外的输入是配体的残基名称（配体不在体系文件首位时需要）；参考计算可以使用同样的基于文件的方法，也可以使用基于 SMILES 的 compute 方法，后者会即时对配体进行溶剂化与参数化。为说明该流程在实际使用中的简便性，原文给出了复合物相解耦计算的代码示例。

作为概念验证，作者计算了 2-丙基苯酚（2-propylphenol）与 T4 溶菌酶（T4 lysozyme）L99A/M102Q 突变体的绝对结合自由能（图 5）。计算中配体使用 VeloxChem 生成的默认 GAFF 力场，蛋白使用 Amber14 力场。根据初始复合物结构与上述力场，该工作流生成了全部中间态、施加解耦势并运行模拟，过程中无需进一步输入。作者指出，该设置作为基线使用；也可以改用其他力场或经量子力学精修的部分电荷。图 5b 给出溶剂化复合物与配体的自由能分别为 −57.48 与 −23.43 kJ/mol，二者相减得到绝对结合自由能 −34.05 kJ/mol。

![fig5](figures/fig5.png)

**图 5｜** 2-丙基苯酚与 T4 溶菌酶 L99A/M102Q 突变体结合亲和力的评估。(a) 2-丙基苯酚结合在蛋白口袋中的结构示意。(b) 溶剂化复合物（$\Delta G(\mathrm{prot–lig})$）与配体（$\Delta G(\mathrm{lig})$）的计算自由能（kJ/mol），两者之差给出绝对结合自由能（$\Delta G(\mathrm{bind})$）。

## 4. 结论

作者在结论中介绍了 SolvationFepDriver：一个实现于 VeloxChem 中的自动化炼金自由能流水线。给定一个分子结构，该流水线即可完成参数化、溶剂化、使用高斯软核势的采样以及包含重叠诊断的 MBAR 分析，全程无需人工干预。作者报告，该流水线在多种应用中展示了准确性与效率：从对中性物种与带电物种的高通量评估，到过渡金属配合物标准还原电位的计算（原文指出隐式模型在该类问题上的偏差较大），再到蛋白–配体复合物的结合自由能。作者进一步认为，这种程度的自动化使在机理研究中常规地引入显式溶剂校正成为可能，例如沿多步催化过程的反应路径进行计算。通过降低显式溶剂炼金计算的技术门槛，作者认为 SolvationFepDriver 为量子化学与分子模拟两个群体提供了实用工具，有助于弥合二者在可及性上的差距，并统一溶液相反应性建模的最佳实践。

## 5. 数据与文档可用性

原文说明，SolvationFepDriver 原生实现于开源量子化学软件包 VeloxChem（github.com/VeloxChem），完整文档（含用户手册）位于 veloxchem.org/docs。论文所述案例的示例 notebook 与 Python 执行工作流收录在教程仓库 github.com/VeloxChem/vlx-notebook/SolvationFepDriver；官方教程目录包含中性有机溶剂化的交互式 Jupyter notebook 与蛋白–配体结合的高性能计算（high-performance computing, HPC）工作流脚本。用于复现标准还原电位与蛋白–配体结合自由能的所有输入坐标文件与拓扑文件已发布在 Zenodo 数据仓库（zenodo.org/records/21290868）；基准所用的实验参考数据来自公开的 FreeSolv 与 IonSolv 数据库。补充材料（PDF）包含基准数据集的计算方案、结构离群表、与 GROMACS 的计时比较、[Ru(bpy)₃]³⁺/²⁺ 的优化笛卡尔坐标、T4 溶菌酶配体结合模拟细节，以及带高级自定义选项的示例 Python 脚本。

## 参考资料

[1] Rune J, Ahlquist M S G. SolvationFepDriver: A Streamlined Pipeline for Explicit-Solvent Free Energy Evaluations. Journal of Chemical Information and Modeling, 2026. https://doi.org/10.1021/acs.jcim.6c02992

[2] Shoichet B K. No free energy lunch. Nature Biotechnology, 2007, 25: 1109–1110. https://doi.org/10.1038/nbt1007-1109

[3] Jalan A, et al. Predicting solvation energies for kinetic modeling. Annual Reports Section "C" (Physical Chemistry), 2010, 106: 211. https://doi.org/10.1039/b811056p

[4] Cram D J, et al. Electrophilic Substitution at Saturated Carbon. XIII. Solvent Control of Rate of Acid-Base Reactions that Involve the Carbon-Hydrogen Bond. Journal of the American Chemical Society, 1961, 83: 3678–3687. https://doi.org/10.1021/ja01478a029

[5] Reichardt C, Welton T. Solvents and Solvent Effects in Organic Chemistry. Wiley-VCH, 2011. https://doi.org/10.1002/9783527632220

[6] Marenich A V, Cramer C J, Truhlar D G. Universal Solvation Model Based on Solute Electron Density and on a Continuum Model of the Solvent Defined by the Bulk Dielectric Constant and Atomic Surface Tensions. The Journal of Physical Chemistry B, 2009, 113: 6378–6396. https://doi.org/10.1021/jp810292n

[7] Türtscher P L, Reiher M. Automated Microsolvation for Minimum Energy Path Construction in Solution. Journal of Chemical Theory and Computation, 2025, 21: 5571–5587. https://doi.org/10.1021/acs.jctc.5c00245

[8] Norjmaa G, Ujaque G, Lledós A. Beyond Continuum Solvent Models in Computational Homogeneous Catalysis. Topics in Catalysis, 2022, 65: 118–140. https://doi.org/10.1007/s11244-021-01520-2

[9] Steiner M, et al. Quantum Chemical Microsolvation by Automated Water Placement. Molecules, 2021, 26: 1793. https://doi.org/10.3390/molecules26061793

[10] Mey A S J S, et al. Best Practices for Alchemical Free Energy Calculations [Article v1.0]. Living Journal of Computational Molecular Science, 2020, 2(1). https://doi.org/10.33011/livecoms.2.1.18378

[11] Chodera J D, et al. Alchemical free energy methods for drug discovery: progress and challenges. Current Opinion in Structural Biology, 2011, 21: 150–160. https://doi.org/10.1016/j.sbi.2011.01.011

[12] Rinkevicius Z, et al. VeloxChem: A Python-driven density-functional theory program for spectroscopy simulations in high-performance computing environments. WIREs Computational Molecular Science, 2020, 10(5): e1457. https://doi.org/10.1002/wcms.1457

[13] de Gracia Triviño J A, et al. VeloxChem Quantum–Classical Interoperability for Modeling of Complex Molecular Systems. The Journal of Physical Chemistry A, 2025, 129: 7575–7587. https://doi.org/10.1021/acs.jpca.5c03187

[14] Beutler T C, et al. Avoiding singularities and numerical instabilities in free energy calculations based on molecular simulations. Chemical Physics Letters, 1994, 222: 529–539. https://doi.org/10.1016/0009-2614(94)00397-1

[15] Zacharias M, et al. Separation-shifted scaling, a new scaling method for Lennard-Jones interactions in thermodynamic integration. The Journal of Chemical Physics, 1994, 100: 9025–9031. https://doi.org/10.1063/1.466707

[16] Bennett C H. Efficient estimation of free energy differences from Monte Carlo data. Journal of Computational Physics, 1976, 22: 245–268. https://doi.org/10.1016/0021-9991(76)90078-4

[17] Shirts M R, et al. Equilibrium Free Energies from Nonequilibrium Measurements Using Maximum-Likelihood Methods. Physical Review Letters, 2003, 91: 140601. https://doi.org/10.1103/PhysRevLett.91.140601

[18] Shirts M R, Chodera J D. Statistically optimal analysis of samples from multiple equilibrium states. The Journal of Chemical Physics, 2008, 129: 124105. https://doi.org/10.1063/1.2978177

[19] Kirkwood J G. Statistical Mechanics of Fluid Mixtures. The Journal of Chemical Physics, 1935, 3: 300–313. https://doi.org/10.1063/1.1749657

[20] de Ruiter A, et al. Comparison of thermodynamic integration and Bennett acceptance ratio for calculating relative protein-ligand binding free energies. Journal of Computational Chemistry, 2013, 34: 1024–1034. https://doi.org/10.1002/jcc.23229

[21] Li Y, Nam K. Repulsive Soft-Core Potentials for Efficient Alchemical Free Energy Calculations. Journal of Chemical Theory and Computation, 2020, 16: 4776–4789. https://doi.org/10.1021/acs.jctc.0c00163

[22] Wang J, et al. Development and testing of a general amber force field. Journal of Computational Chemistry, 2004, 25: 1157–1174. https://doi.org/10.1002/jcc.20035

[23] Bayly C I, et al. A well-behaved electrostatic potential based method using charge restraints for deriving atomic charges: the RESP model. The Journal of Physical Chemistry, 1993, 97: 10269–10280. https://doi.org/10.1021/j100142a004

[24] Eastman P, et al. OpenMM 7: Rapid development of high performance algorithms for molecular dynamics. PLOS Computational Biology, 2017, 13: e1005659. https://doi.org/10.1371/journal.pcbi.1005659

[25] Chodera J D. A Simple Method for Automated Equilibration Detection in Molecular Simulations. Journal of Chemical Theory and Computation, 2016, 12: 1799–1805. https://doi.org/10.1021/acs.jctc.5b00784

[26] Klimovich P V, et al. Guidelines for the analysis of free energy calculations. Journal of Computer-Aided Molecular Design, 2015, 29: 397–411. https://doi.org/10.1007/s10822-015-9840-9

[27] Abraham M J, et al. GROMACS: High performance molecular simulations through multi-level parallelism from laptops to supercomputers. SoftwareX, 2015, 1–2: 19–25. https://doi.org/10.1016/j.softx.2015.06.001

[28] Mobley D L, Guthrie J P. FreeSolv: a database of experimental and calculated hydration free energies, with input files. Journal of Computer-Aided Molecular Design, 2014, 28: 711–720. https://doi.org/10.1007/s10822-014-9747-x

[29] Duarte Ramos Matos G, et al. Approaches for Calculating Solvation Free Energies and Enthalpies Demonstrated with an Update of the FreeSolv Database. Journal of Chemical & Engineering Data, 2017, 62: 1559–1569. https://doi.org/10.1021/acs.jced.7b00104

[30] Moore J H, Cole D J, Csányi G. Computing Solvation Free Energies of Small Molecules with Experimental Accuracy. Journal of the American Chemical Society, 2026, 148: 4928–4937. https://doi.org/10.1021/jacs.5c10940

[31] Zheng J W, Green W H. Experimental Compilation and Computation of Hydration Free Energies for Ionic Solutes. The Journal of Physical Chemistry A, 2023, 127: 10268–10281. https://doi.org/10.1021/acs.jpca.3c05514

[32] Zhang H, et al. Free-Energy Calculations of Ionic Hydration Consistent with the Experimental Hydration Free Energy of the Proton. The Journal of Physical Chemistry Letters, 2017, 8: 2705–2712. https://doi.org/10.1021/acs.jpclett.7b01125

[33] Rillema D P, et al. Redox properties of ruthenium(II) tris chelate complexes containing the ligands 2,2'-bipyrazine, 2,2'-bipyridine, and 2,2'-bipyrimidine. Inorganic Chemistry, 1983, 22: 1617–1622. https://doi.org/10.1021/ic00153a012

[34] Šebesta F, et al. Estimation of Transition-Metal Empirical Parameters for Molecular Mechanical Force Fields. Journal of Chemical Theory and Computation, 2016, 12: 3681–3688. https://doi.org/10.1021/acs.jctc.6b00416

## Others

不错~
祝好~