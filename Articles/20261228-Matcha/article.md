# Bioinfomatics | Matcha：多阶段黎曼流匹配的分子对接方法

**题目**：Matcha：面向精确且物理有效分子对接的多阶段黎曼流匹配（*Matcha: Multi-Stage Riemannian Flow Matching for Accurate and Physically Valid Molecular Docking*）
**期刊**：Bioinformatics，2026
**发表时间**：2026 年 12 月 26 日（在线发表）
**作者信息**：第一作者 Daria Frolova（Skolkovo Institute of Science and Technology 人工智能技术中心；Ligand Pro，莫斯科），共同第一作者 Talgat Daulbaev（同前）；通讯作者 Daria Frolova（d.frolova@ligandpro.ru）
**DOI**：10.1093/bioinformatics/btag960（PMID：43242729）
**代码与数据**：https://github.com/LigandPro/Matcha（归档于 https://doi.org/10.5281/zenodo.23568093；模型权重归档于 https://doi.org/10.5281/zenodo.23569055）

## 摘要

预测蛋白质—配体结合位姿是基于结构的药物设计的核心任务，但现有对接方法仍难以兼顾速度、精度与物理合理性。作者提出了 Matcha，该方法在平移、旋转和扭转空间中通过三个流匹配阶段精修配体位姿，随后借助 GNINA 对候选位姿进行最小化、过滤和排序。在所考察的基准上，Matcha 生成的位姿在物理合理性方面表现最佳，其运行速度约为现代大规模共折叠模型的 28 倍。代码与基准评测产物可在 https://github.com/LigandPro/Matcha 获取，并归档于 https://doi.org/10.5281/zenodo.23568093。模型检查点归档于 https://doi.org/10.5281/zenodo.23569055。附录包含推导、训练算法和额外的基准评测。

分子对接在给定蛋白质三维结构与候选小分子的条件下预测其结合位姿，所得位姿可用于虚拟筛选中的化合物排序、分子相互作用检查以及后续药物化学决策[1]。经典对接方法依赖手工设计的打分函数与启发式搜索，近期的数据驱动方法则把对接表述为条件生成问题，学习从给定蛋白结构与小分子几何中采样合理位姿[1][2]。DiffDock 等方法把配体柔性表示为平移、全局旋转与内部扭转的联合空间，并在此空间中做扩散采样[2]。Matcha 沿用这一平移、旋转与扭转的联合表示，以流匹配替代扩散，在三个依次串联的阶段中逐步精修位姿，并在后处理阶段用 GNINA 完成能量最小化、无监督物理有效性过滤与位姿排序[1]。原文报告，Matcha 在所考察的基准上取得最高的物理合理性，推理速度约为 AlphaFold 3[3]、Chai-1[4] 与 Boltz-2[5] 的 28 倍[1]。

## 1. Matcha 的流程与模型结构

Matcha 的端到端流程由三阶段生成模块与后处理模块组成（图 1）。三个阶段使用结构相同、独立训练的模型，分别对应不同的噪声水平：阶段 1 给出配体的粗略位置；阶段 2 在收紧平移的同时继续探索旋转与扭转；阶段 3 是低噪声精修步骤[1]。三阶段按顺序执行后，候选位姿进入后处理：GNINA 最小化[6]、受 PoseBusters 启发的无监督有效性过滤[7]，以及 GNINA 位姿排序[1]。原文未训练自己的位姿打分器，最终选择复用预训练的 GNINA CNN 预测器[1][6]。

在盲对接设置下，Matcha 使用全部三个阶段；在口袋感知设置下，阶段 1 的粗略定位模型被省略，推理直接从真实结合位点中心初始化，由阶段 2 与阶段 3 完成位姿生成[1]。速度模型以 Diffusion Transformer（DiT）为骨干[8]，其空间编码受 Uni-Mol[9] 与 AlphaFold 3[3] 启发：蛋白残基用 ESM-2（35M）嵌入初始化[10]，配体原子用 RDKit 特征初始化；成对几何通过加性偏置进入注意力模块；平移、旋转与扭转各有独立的预测头；推理使用固定 10 步的黎曼欧拉求解器[1]。Matcha 在平移、旋转与扭转空间中执行流匹配[11]，旋转与扭转分量在 $\mathrm{SO}(3)$ 与 $\mathrm{SO}(2)$ 流形上处理[12]。配体运动分解为 $ℝ^3$ 平移、$\mathrm{SO}(3)$ 全局旋转与每个可旋转键的 $\mathrm{SO}(2)$ 扭转角，扭转周期按分子对称性定义，使等价构象对应同一状态[1][12]。

![fig1](figures/fig1.png)

**图 1｜** Matcha 总览。(a) 多阶段对接流程：三个阶段依次生成候选配体位姿，随后经 GNINA 最小化、无监督物理合理性过滤与 GNINA 位姿选择；可旋转键及其周期定义扭转分量。(b) 阶段 1–3 所用速度模型的结构：配体原子、蛋白残基与专用的平移、旋转 token 经带距离感知注意力偏置的 transformer 处理，再由专门的头预测平移、旋转与扭转速度。

## 2. 评测设置

原文用对称校正的配体重原子 RMSD（阈值 2 Å）与更严格的 PoseBusters 物理有效性成功率（PB-valid）评测对接性能，并同时报告两者都满足的联合指标[1][7]。评测数据集包括 Astex 多样集（$n = 85$）[13]、PoseBusters V2（$n = 308$）[7]、分布外的 DockGen（$n = 330$）[14] 与时间划分的 PDBBind 测试集（$n = 363$）[15]。基线涵盖经典对接方法（AutoDock Vina[16]、SMINA[17]、GNINA[6]）、深度学习刚性对接方法（DiffDock[2]、Uni-Mol[9]、NeuralPlexer、FlowDock、DynamicBind、SurfDock）以及大规模共折叠系统（AlphaFold 3[3]、Chai-1[4]、Boltz-2[5]）[1]。

主结果采用口袋对齐（pocket-based alignment），即把预测的口袋与参考口袋对齐后再计算 RMSD；原文同时讨论了全蛋白对齐（full alignment）与口袋对齐的差异，并指出不同对齐策略会系统性影响报告指标[1]。与所评测基线一致，Matcha 在 holo 受体结构上评测；原文说明未测量 apo 受体或由不同配体解析的受体上的表现[1]。

## 3. 盲对接基准结果

在 Astex 上，Matcha 的 $\mathrm{RMSD} \leq 2$ Å 与 PB-valid 联合成功率为 89.2 ± 1.5%（五个推理种子的均值与标准差）；原文报告该指标比次优基线 AlphaFold 3（70.6%）高 18.6 个百分点，比 DiffDock-L（67.1%）高 22.1 个百分点，且 Matcha 的所有位姿均通过 PoseBusters 过滤[1]。在 PoseBusters V2 上，联合成功率为 65.8 ± 0.8%，高于所比较的 DiffDock-L、NeuralPlexer 与 FlowDock 等深度学习对接方法；在时间上留出的子集（$n = 130$）上，共折叠方法性能下降，而 Matcha 与其它方法保持稳定[1]。在 PDBBind 时间划分测试集上，部分共折叠系统取得更高的原始 $\mathrm{RMSD} \leq 2$ Å 成功率，但 Matcha 的联合成功率最高，为 54.2 ± 1.9%，次优为 Chai-1 的 44.9%[1]。

在 DockGen 上，所有方法性能均下降，Matcha 的联合成功率为 5.5 ± 0.5%[1]。原文指出该比较受训练数据暴露混杂：AlphaFold 3 等共折叠模型在其结构截断日期（AlphaFold 3 为 2021 年 9 月）前沉积的复合物上训练，DockGen 中许多复合物落在该窗口内，而相应口袋在 Matcha 训练中被刻意留出；作者因此把 DockGen 视为分布外压力测试，并指出其中许多配体并非类药分子[1]。

![fig2](figures/fig2.png)

**图 2｜** 盲对接性能。(a) Astex 多样集（$n = 85$）。(b) PoseBusters V2 基准集（$n = 308$）。(c) PDBBind 测试集（$n = 363$）。(d) DockGen 数据集（$n = 330$）。Matcha 的柱为五个推理种子的均值，误差棒为一个标准差；每个 Matcha 柱左侧区间表示 PB-valid 率的波动，右侧区间表示 $\mathrm{RMSD} \leq 2$ Å 率的波动。

## 4. 口袋感知设置

在口袋感知设置下，给定真实结合位点中心，Matcha 省略阶段 1，从真实口袋中心初始化并运行阶段 2 与阶段 3；经典对接工具以同一中心作为搜索盒原点；Boltz-2 使用其口袋约束接口，提供与配体直接接触（4 Å 内）及扩展口袋上下文（10 Å 内）的残基掩码；Uni-Mol 因标准口袋感知流程围绕晶体配体裁剪紧致盒子、提供远多于仅中心的几何信息并可能泄露天然位姿，未纳入该比较[1]。在四个基准上，Matcha 均保持竞争力；提供真实口袋中心后，依赖口袋定位的方法普遍提升；相对趋势与盲对接相似，在更严格的联合指标下 Matcha 持续优于经典对接基线[1]。原文将这一结果表述为：即使在结合位点已知时，学习到的流匹配精修阶段仍贡献了口袋定位之外的改进，模型在全局最小化与过滤之前提供了有效的旋转与扭转提议分布[1]。

![fig3](figures/fig3.png)

**图 3｜** 口袋感知对接性能。给定真实结合位点中心评测对接成功，分离位姿生成精度与口袋定位精度。(a) Astex 多样集。(b) PDBBind 测试集。(c) PoseBusters V2。(d) DockGen。成功率为满足对称校正重原子 $\mathrm{RMSD} \leq 2$ Å 且（在标注处）满足 PoseBusters 有效性判据的预测百分比。

## 5. 计算效率

在单块 NVIDIA A100 40GB GPU 上，完整 Matcha 平均每个复合物约 13.6 s；计时不含模型加载，包含报告多体位姿选择所需的全部采样[1]。Matcha latte 使用 5 步欧拉积分与 10 个样本，约 8.5 s/复合物，比完整 Matcha 快 1.6 倍，并伴随温和的精度下降[1]。原文附录将时间拆分为位姿生成约 7.35 s 与 GNINA 最小化、有效性过滤、打分约 6.21 s（每个复合物）[1]。在同一 A100 40GB、Astex $n = 85$、不含模型加载的条件下，AlphaFold 3 为 392 s、Chai-1 为 1638 s、Boltz-2 为 1488 s、DiffDock-L 为 32 s、NeuralPlexer 为 65 s、FlowDock 为 39 s[1]。原文报告 Matcha 相对 AlphaFold 3、Chai-1 与 Boltz-2 约 28 倍的速度优势；附录表给出上述各方法的平均推理时间[1]。训练方面，Matcha 使用 35 GPU-days（单块 H100），对比 DiffDock-L 的 120 GPU-days（4× RTX A6000）与 Chai-1 的 3,840 GPU-days（128× A100）[1]。

![fig4](figures/fig4.png)

**图 4｜** Astex 上的平均推理时间与 PoseBusters V2 上 $\mathrm{RMSD} \leq 2$ Å 且 PB-valid 的成功率。

## 6. 设计分析与消融

原文报告，多数复合物在前两个阶段内即被成功对接；阶段 3 是额外的低噪声精修，合并三个阶段产生的预测可得到更高的成功率[1]。用 GNINA 对接替换阶段 2 与阶段 3（从阶段 1 的单个最佳平移或全部 40 个平移初始化，并按 GNINA 默认 CNN 分数取最优位姿）时，结果明显低于完整 Matcha，也低于从 P2Rank[18] 或真实口袋运行的默认 GNINA；保留 Matcha 位姿但仅按默认 GNINA CNN 分数排序、不做有效性过滤的两个变体，在 Astex 上 PB-valid 率为 89.4% 与 92.9%，默认流程为 90.6% 与 94.1%[1]。原文据此认为，增益不能由阶段 1 定位加经典对接解释，也不能由复合打分与有效性过滤解释，学习到的阶段 2 与阶段 3 流匹配精修贡献了主要部分[1]。

在 PoseBusters V2 上，Matcha 中 $\mathrm{RMSD} \leq 2$ Å 的预测有 98% 为物理有效结构，AlphaFold 3 为 78%，DiffDock-L 为 49%[1]。原文将这一结果归于三个机制：仅用扭转角参数化配体以保持内部分子几何、GNINA 最小化、有效性过滤[1]。即使不做最小化与过滤，原始 Matcha 模型已能产生较高比例的物理有效位姿；加入过滤与 GNINA 最小化后整体有效性进一步提高[1]。生成样本数从 1 增加后，使用 GNINA 最小化与有效性过滤可提高联合成功率；性能在约 20 个样本处趋于平台，原文将其作为计算成本与质量的权衡点；默认打分与 oracle 性能之间仍有差距[1]。黎曼欧拉积分步数从 1 增至 10 时成功率提升，之后趋于饱和；主实验采用 10 步[1]。

![fig5](figures/fig5.png)

**图 5｜** Matcha 的消融与采样分析。盲对接性能随生成阶段、后处理步骤与采样位姿数的变化。(a–c) 分别为 Astex、PDBBind 与 PoseBusters V2 上的分阶段性能。(d–f) 分别为同一基准上后处理步骤的贡献。(g) Astex 上完整 Matcha（盲对接与口袋感知）、同一批位姿仅按 GNINA CNN 分数排序而不做有效性过滤、以及从阶段 1 或口袋中心出发的 GNINA 对接。(h) PoseBusters V2 上样本数的影响。成功率为满足对称校正重原子 $\mathrm{RMSD} \leq 2$ Å 且（在标注处）满足 PoseBusters 有效性判据的预测百分比。

## 7. 方法细节

对接损失把受体视为刚性，配体运动分解为 $ℝ^3$ 平移、$\mathrm{SO}(3)$ 全局旋转与每个可旋转键的 $\mathrm{SO}(2)$ 扭转角；扭转周期按对称性取模。各分量使用条件流匹配损失：平移用线性插值与高斯噪声，旋转与扭转用球面线性插值（SLERP）；旋转与扭转目标由插值路径求导得到，损失在切空间用黎曼度规定义，各分量损失按权重求和[1][11][12]。

速度模型的输入序列包含配体原子 token、蛋白残基 token 与两个 CLS 类 token（$\mathrm{CLS}_{\mathrm{tr}}$、$\mathrm{CLS}_{\mathrm{rot}}$）；每个 token 带三维坐标（配体原子位置、残基 Cα 位置、配体质心）；蛋白用 ESM-2-35M 嵌入、配体用 RDKit 标量与类别特征嵌入；时间 $t$ 经正弦特征与 MLP 嵌入并条件化所有 transformer 块；位置坐标经 MLP 编码后加入配体与蛋白嵌入；成对几何由径向项（高斯 RBF 嵌入的稳定化、按边类型区分的逆距离）与方向项（位移向量的学习投影）组成，作为加性偏置进入注意力 logits[1]。平移头使用 $\mathrm{CLS}_{\mathrm{tr}}$ 输出 $ℝ^3$ 速度；旋转头使用 $\mathrm{CLS}_{\mathrm{rot}}$ 输出 $\mathrm{so}(3)$ 的三维向量；扭转头为每个可旋转键构造 token（受该键旋转影响的配体原子嵌入取平均，并结合键级特征），经轻量 transformer 解码器与单层 MLP 输出标量扭转速度；架构不强制旋转与平移对称性，而是通过训练时数据增强促进不变性与等变性[1]。

三个阶段使用相同架构与独立权重；阶段 1 仅用于平移，平移样本取自大方差零均值高斯，角度分量均匀采样；阶段 2 在真实平移附近以中等方差高斯精修平移，角度仍均匀采样；阶段 3 从真实位姿附近的小方差高斯采样平移与角度，进一步锐化；训练时进行随机整体旋转、位置高斯噪声（标准差 0.25）、ESM 嵌入高斯噪声（标准差 0.1）以及 15% 的蛋白残基与配体原子随机掩码[1]。推理以固定 10 步显式黎曼欧拉求解器在（平移, 旋转, 扭转）上积分；阶段 1 从随机初始化积分全部自由度，仅保留平移并丢弃角度后重新均匀初始化；阶段 2 从该状态滚动并传递完整输出；阶段 3 执行最终滚动；盲对接使用全部蛋白链，口袋感知使用正确结合位点；阶段 1 生成 10 个随机配体构象并扩展为 20 个候选位姿，经阶段 2、3 精修，汇总三个阶段样本后进行最小化、过滤与打分[1]。

位姿选择对每个生成位姿运行 GNINA v1.3.2 的 `--minimize`；最小化返回亲和能 $E_i$、生成结构与最小化结构之间的重原子 RMSD $d_i$，以及三个 GNINA CNN 输出（虚拟筛选分数 $v_i$ = CNN_VS、CNN 亲和力 $a_i$ = CNNaffinity、位姿分数 $c_i$ = CNNscore）；复合打分 $s_i = E_i + d_i - v_i - (\frac{1}{2})a_i - 5c_i$，取 $s_i$ 最小者；系数在所有基准上固定；Matcha 因此是全原子模型，最终复合物以显式蛋白与配体原子表示[1]。位姿过滤重新实现并加速了一组最小的 PoseBusters 几何与物理化学有效性判据，在打分前保留通过判据最多的候选；判据包括（i）配体与蛋白的最小距离、（ii）蛋白—配体最大距离、（iii）与蛋白的体积重叠、（iv）配体内部空间冲突；过滤严格无监督，不依赖天然位姿[1]。

数据方面，训练使用 PDBBind[15] 与 Binding MOAD[19]，划分沿用 Corso 等人的方案；训练时只保留距配体 4.5 Å 内的蛋白链，蛋白残基少于 2000、配体重原子数 6–150；Binding MOAD 采用蛋白级采样；测试集为 Astex[13]、PoseBusters V2[7]、DockGen[14] 与 PDBBind 测试集（363 个 2019 年及以后沉积的复合物）[1]。训练使用 AdamW，学习率 $5\times 10^{-5}$，批大小 24，单块 NVIDIA H100 80GB；阶段 1/2/3 分别训练 1.9M/2.8M/1.4M 步，合计约 35 GPU-days；对接模型为 12 层 complex DiT、隐藏维度 320，约 2900 万参数；损失权重 $w_{\mathrm{tr}} = 1$、$w_{\mathrm{rot}} = 1$、$w_{\mathrm{tor}} = 3$[1]。基线评测协议中，AlphaFold 3、Boltz-2 与 Chai-1 取 5 个模型种子、每个种子 5 个样本、10 次 recycling 中置信度最高的预测；MSA 用 JackHMMER（HMMER3）计算；建模受体时保留全部链并仅去除完全重复链；NeuralPlexer、DiffDock-L、Uni-Mol 使用默认推理参数；FlowDock、DynamicBind、SurfDock 使用真实 holo 蛋白结构作为受体模板；经典对接使用 AutoDock Vina v1.2.5[16]、SMINA v2020.12.10[17]、GNINA v1.3.2[6]，默认 exhaustiveness 64、seed 42；盲对接的口袋检测以 P2Rank 为主[1][18]。

## 8. 代码与数据

推理与评测代码、处理后的数据划分、准备的结构与基准产物公开于项目的 GitHub 仓库与 Zenodo 归档，模型权重归档于 Zenodo[1]。所使用的基准数据集 PDBBind[15]、Binding MOAD[19]、Astex 多样集[13]、PoseBusters V2[7] 与 DockGen[14] 均可从各自原始来源获取[1]。

## 参考资料

[1] Frolova D, Daulbaev T, Sevriugov E, et al. Matcha: Multi-Stage Riemannian Flow Matching for Accurate and Physically Valid Molecular Docking. Bioinformatics, 2026: btag960. https://doi.org/10.1093/bioinformatics/btag960

[2] Corso G, Stärk H, Jing B, Barzilay R, Jaakkola T. DiffDock: Diffusion Steps, Twists, and Turns for Molecular Docking. In: International Conference on Learning Representations (ICLR), 2023. https://arxiv.org/abs/2210.01776

[3] Abramson J, Adler J, Dunger J, et al. Accurate structure prediction of biomolecular interactions with AlphaFold 3. Nature, 2024, 630(8016): 493-500. https://doi.org/10.1038/s41586-024-07487-w

[4] Boitreaud J, Dent J, McPartlon M, et al. Chai-1: Decoding the molecular interactions of life. bioRxiv, 2024. https://doi.org/10.1101/2024.10.10.615955

[5] Passaro S, Corso G, Wohlwend J, et al. Boltz-2: Towards Accurate and Efficient Binding Affinity Prediction. bioRxiv, 2025. https://doi.org/10.1101/2025.06.14.659707

[6] McNutt A T, Francoeur P, Aggarwal R, et al. GNINA 1.0: molecular docking with deep learning. Journal of Cheminformatics, 2021, 13: 43. https://doi.org/10.1186/s13321-021-00522-2

[7] Buttenschoen M, Morris G M, Deane C M. PoseBusters: AI-based docking methods fail to generate physically valid poses or generalise to novel sequences. Chemical Science, 2024, 15(9): 3130-3139. https://doi.org/10.1039/D3SC04185A

[8] Peebles W, Xie S. Scalable Diffusion Models with Transformers. In: Proceedings of the IEEE/CVF International Conference on Computer Vision (ICCV), 2023: 4172-4182. https://doi.org/10.1109/ICCV51070.2023.00387

[9] Zhou G, Gao Z, Ding Q, et al. Uni-Mol: A Universal 3D Molecular Representation Learning Framework. ChemRxiv, 2023. https://doi.org/10.26434/chemrxiv-2022-jjm0j-v4

[10] Lin Z, Akin H, Rao R, et al. Evolutionary-scale prediction of atomic-level protein structure with a language model. Science, 2023, 379(6637): 1123-1130. https://doi.org/10.1126/science.ade2574

[11] Lipman Y, Chen R T Q, Ben-Hamu H, Nickel M, Le M. Flow Matching for Generative Modeling. In: International Conference on Learning Representations (ICLR), 2023. https://arxiv.org/abs/2210.02747

[12] Chen R T Q, Lipman Y. Flow Matching on General Geometries. In: International Conference on Learning Representations (ICLR), 2024. https://arxiv.org/abs/2302.03660

[13] Hartshorn M J, Verdonk M L, Chessari G, et al. Diverse, high-quality test set for the validation of protein-ligand docking performance. Journal of Medicinal Chemistry, 2007, 50(4): 726-741. https://doi.org/10.1021/jm061277y

[14] Corso G, Deng A, Polizzi N, Barzilay R, Jaakkola T. Deep Confident Steps to New Pockets: Strategies for Docking Generalization. In: International Conference on Learning Representations (ICLR), 2024. https://arxiv.org/abs/2402.18396

[15] Liu Z, Li Y, Han L, et al. PDB-wide collection of binding data: current status of the PDBbind database. Bioinformatics, 2015, 31(3): 405-412. https://doi.org/10.1093/bioinformatics/btu626

[16] Trott O, Olson A J. AutoDock Vina: improving the speed and accuracy of docking with a new scoring function, efficient optimization, and multithreading. Journal of Computational Chemistry, 2010, 31(2): 455-461. https://doi.org/10.1002/jcc.21334

[17] Koes D R, Baumgartner M P, Camacho C J. Lessons learned in empirical scoring with smina from the CSAR 2011 benchmarking exercise. Journal of Chemical Information and Modeling, 2013, 53(8): 1893-1904. https://doi.org/10.1021/ci300604z

[18] Krivák R, Hoksza D. P2Rank: machine learning based tool for rapid and accurate prediction of ligand binding sites from protein structure. Journal of Cheminformatics, 2018, 10: 39. https://doi.org/10.1186/s13321-018-0285-8

[19] Hu L, Benson M L, Smith R D, Lerner M G, Carlson H A. Binding MOAD (Mother Of All Databases). Proteins, 2005, 60(3): 333-340. https://doi.org/10.1002/prot.20512

## Others

祝好~