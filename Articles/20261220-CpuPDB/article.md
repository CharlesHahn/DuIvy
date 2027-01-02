# CpuPDB：整合实验、动态与预测结合位点证据的构象口袋数据库

**题目**：《CpuPDB：整合实验、动态与预测结合位点证据的构象口袋数据库》（*CpuPDB: A Conformational Pocket-Universe Database Integrating Experimental, Dynamic, and Predicted Binding-Site Evidence*）
**期刊**：*Journal of Chemical Information and Modeling*（JCIM，ACS），2026 年在线发表
**发表时间**：2026 年 12 月 7 日在线发表
**共同第一作者**：Kui Tang、Xuan Zhang（School of Science, China Pharmaceutical University, Nanjing 211198, China）
**通讯作者**：Jun Liao（School of Science, China Pharmaceutical University；NMPA Key Laboratory of Quality Monitoring of Anaesthetic and Psychotropic Substances, Chongqing 401121, China；liaojun@cpu.edu.cn）
**DOI**：10.1021/acs.jcim.6c03127　**PMID**：43146863

蛋白质结合口袋是分子识别、蛋白质功能和可成药性研究关注的核心对象。所谓结合口袋，是指蛋白质上能够通过互补的空间结构与化学特征容纳配体的局部三维区域[1]。围绕这些口袋，实验结构给出配体与蛋白结合的直接观测，分子动力学（molecular dynamics, MD）模拟呈现构象随时间的演化，计算预测则把口袋分析推广到更大范围的结构集合。三者提供的信息类型不同；其中，短时程 MD 轨迹能够给出带时间顺序的构象信息，对静态结构表示形成补充[1]。CpuPDB（Conformational Pocket-Universe database）以口袋为中心，将这三类证据纳入共同的结构框架，并开发轨迹驱动的 PreDyPocket 模型构建其中的动态层[1]。

## 1. 三类口袋证据与 CpuPDB 的定位

同一蛋白上的结合口袋可以由不同来源的证据刻画：实验结构显示配体结合的结构基础，MD 轨迹补充构象随时间的变化，计算预测则提供更大范围的候选口袋。CpuPDB 的定位，是为这三类证据提供共同的结构框架与共享的口袋表示，使它们可以在统一体系中被检索和比较[1]。数据库由此设置实验层、动态层和预测层，分别承载三类证据；共享的口袋表示把三层连接起来，使口袋相似性检索与跨层比较成为可能[1]。沿着这一组织方式，下文先说明三层数据各自的构成，再展开动态层所用的 PreDyPocket 方法，最后介绍平台的检索、分析与数据获取功能。

## 2. CpuPDB 的三层口袋数据

CpuPDB 按证据来源把口袋数据分为实验层、动态层和预测层。三层的区分首先在证据来源与获得方式：实验层来自已解析的蛋白-配体复合物，动态层来自 MD 轨迹上的残基预测，预测层来自对静态蛋白结构的深度学习预测。三层最终被统一到共享的口袋表示中。

### 2.1 实验层：实验结构中观测到的结合口袋

实验层的口袋来自 PDB 中已解析的蛋白-配体复合物。CpuPDB 从 38,781 个高质量复合物中整理出 67,978 个实验口袋；对每个结合位点，作者用 pyKVFinder 以结合的配体为中心、采用 2.4 Å 半径定义配体中心的口袋[1]。这些口袋的位置直接来自实验结构中观测到的配体结合，为整个数据库提供了实验参照。相应的蛋白-配体相互作用由 PLIP 注释，共 1,679,135 条记录，涵盖氢键、盐桥等八类相互作用[1][2]。

### 2.2 动态层：MD 轨迹中的构象口袋

动态层来自 6,508 条 MD 轨迹；每条轨迹对应一套蛋白-配体复合物，采样时长为 20 ns、包含 200 帧[1][3]。PreDyPocket 对轨迹中的每个残基打分；分数超过 0.6 的残基以 8 Å 的 Cα 距离为阈值聚类，并保留至少包含 4 个残基的簇，由这些空间上相邻的高分残基形成动态口袋[1]。按这一流程共得到 20,781 个动态口袋[1][2]。与实验层直接来自静态结构中的配体观测不同，动态层基于带时间顺序的 MD 构象，由模型给出残基级预测后再界定口袋。

### 2.3 预测层：由 LVPocket 从静态结构预测的口袋

预测层由对静态蛋白结构的计算预测得到。作者采用 LVPocket 对 PDB 中 129,927 个结构条目进行结合口袋预测，并对预测结果按统一的质量标准过滤，例如只保留置信度高于 0.5 等条件合格的候选，最终得到 167,434 个预测口袋[1][4]。LVPocket 以蛋白质三维结构为输入，用 V-Net、残差连接和 Transformer 编码器同时捕获局部的几何环境与全局的结构信息；针对 SCOP 划分的四类蛋白质结构，模型还通过迁移学习分别微调，以适应不同折叠类型的口袋预测[4]。这一层不依赖已观测到的配体或 MD 轨迹，它直接从静态结构推断可能的结合腔，从而把可检索的口袋空间扩展到了 PDB 中尚未观测到配体结合的结构条目[1]。

### 2.4 共享口袋表示与跨层比较

共享口袋表示使来自三层的口袋能够在同一描述符空间中比较。在网站的口袋相似性检索中，每个口袋由 128 维的 DeeplyTough 描述符表示，该描述符编码口袋的局部几何与物理化学特征；描述符归一化后用 FAISS 建立索引，按欧氏距离检索并报告余弦相似度[1]。

在这一表示下，作者以动态口袋为起点筛选跨层候选。第一步要求动态口袋至少有 60% 的区域被一个 LVPocket 预测口袋覆盖；在 20,781 个动态口袋中，符合这一条件的有 1,466 个（7.05%）。第二步排除与 CpuPDB 实验参考集中已知实验口袋重叠的区域，剩余 647 个候选。第三步将 647 个候选与实验层在描述符空间中进行比较，保留与至少一个实验口袋余弦相似度不低于 0.95 的候选，最终得到 124 个优先候选口袋[1]。

作者对阈值选择做了敏感性分析：将余弦相似度阈值放宽到 0.90 时保留 377 个候选，收紧到 0.97 时只剩 9 个；默认阈值 0.95 对应 124 个候选，占 647 个候选的 19.2%[1]。候选集确定后，作者检索截至 2026 年 7 月新发布的配体结合结构，发现其中 12 个候选（9.7%）获得了接触候选区域的配体结合结构支持。这些结构没有用于模型训练、实验参考集构建或候选生成，构成时间上独立的支持证据[1]。补充材料同时说明，这一定义只描述候选口袋的计算筛选过程，并不单独证明候选在无配体状态下闭合或可及性较低，也不证明其经历了 cryptic-pocket 的开放转变；单个候选是否为 cryptic pocket 仍需独立的结构或实验证据支持[1]。

## 3. PreDyPocket：从 MD 轨迹预测动态口袋

CpuPDB 的动态层来自 PreDyPocket（Predicting Pockets from Dynamics）。该模型以 MD 轨迹为输入，给出残基级隐蔽位点（cryptic site）预测，并由此形成动态口袋[1][5]。

### 3.1 任务与输出

PreDyPocket 的预测对象是 MD 轨迹中的残基。模型为每个残基给出一个分数，再将空间上彼此邻近的高分残基组织成动态口袋[5]。要得到这些分数，模型需要从时间序列中构造残基表示：一方面描述每个残基在单帧中的结构环境与化学特征，另一方面刻画构象随轨迹推进所发生的变化。

### 3.2 时间有序的构象采样

为了将整条轨迹转化为可以输入模型的一组构象，PreDyPocket 按时间先后将轨迹分为 early、middle、late 三段，对应比例为 3:3:4。每个时间段内通过聚类选择代表构象，三段分别取 3、3、4 帧，共得到 10 个按时间排序的帧，其中第 10 帧作为参考构象[5]。这一采样把一条完整轨迹压缩为少量但保留时间先后关系的构象，使后续编码能够利用不同时刻之间的变化。

### 3.3 残基表示与动态摘要

模型对每一帧及参考构象使用预训练于 PocketMiner 的 GVP-GNN 编码器，编码器在训练中保持冻结，输出 100 维的残基嵌入[5]。对每一帧，模型以该帧的嵌入、相对前一帧的变化、变化幅度和时间嵌入构造过渡特征（transition features），并投影到 128 维。随后，门控循环单元（GRU）对每个残基按时间顺序排列的表示进行建模，轨迹注意力（trajectory attention）再把它们汇总为 128 维的动态摘要。动态摘要被投影回 100 维，经过可学习的门控与参考构象的嵌入相加，最终由残基分类器输出每个残基的分数[5]。

![predypocket-architecture](figures/predypocket-architecture.png)

PreDyPocket 的整体结构与流程示意（引自官方代码仓库）

## 4. 平台使用与数据资源

在了解三层数据与动态层的生成方式后，可以从使用的角度回到 CpuPDB 平台。CpuPDB 的公开网站为 www.cpupdb.com，摘要说明该资源可免费获取[1]。

![cpupdb-homepage](figures/cpupdb-homepage.png)

CpuPDB 网站首页

### 4.1 检索、口袋查看与相互作用分析

据官网首页，用户可按 PDB ID、配体 ID、SMILES、蛋白序列及动力学记录进行检索，网站还提供 Protein Similarity 与 Pocket Similarity 页面[2]。官网的帮助文档把详情页中的口袋记录分为三类：来自实验结构的 Site Records、来自 LVPocket 的 LV Pocket Records，以及来自 MD 轨迹的 MD Dynamic Pocket Records[6]。在详情页中，用户可以加载或移除不同的口袋，旋转、缩放 3D 结构，并查看与所选口袋对应的残基高亮；同时加载不同的口袋记录时，可以在同一视图中进行比较[6]。接触分析部分汇总了配体相互作用的总数、主要相互作用类型及其比例，以及检测到的相互作用类别数量等信息[6]。

![cpupdb-search-1j9w](figures/cpupdb-search-1j9w.png)

CpuPDB 检索页：以 PDB ID 1J9W 为例

### 4.2 数据下载

官网的下载页面（Download）列出了四类可下载数据[3]：

| 数据内容 | 记录数 | 大小 |
|---|---|---:|
| 实验口袋及结合腔结构 | 67,978 个口袋，来自 38,781 个复合物 | 5.88 GB |
| 动态口袋结构 | 20,781 个动态口袋 | 1.26 GB |
| LVpocket 预测口袋结构 | 167,434 个预测口袋，覆盖 129,927 个 PDB 条目 | 12.20 GB |
| MD 轨迹（每条复合物 20 ns / 200 帧） | 6,508 条轨迹 | 47.98 GB |

下载页说明，这些数据集通过 Zenodo 分发[3]。其中，MD 轨迹数据对应 Zenodo 记录 15713880[7]。

CpuPDB 将实验结构、MD 轨迹和计算预测得到的口袋证据纳入共同的结构框架，PreDyPocket 则从时间有序的 MD 构象中给出残基级预测并形成动态口袋。摘要将这一资源面向的用途概括为候选 cryptic site 的优先级评估、基于结构的药物设计和更广泛的结构生物学研究[1]。

## 参考资料

[1] Tang K, Zhang X, Duan Z, Liu D, Li H, Zhu W, Zeng L, Hu C, Liao J. CpuPDB: A Conformational Pocket-Universe Database Integrating Experimental, Dynamic, and Predicted Binding-Site Evidence. Journal of Chemical Information and Modeling, 2026. https://doi.org/10.1021/acs.jcim.6c03127

[2] CpuPDB: Conformational Pocket-Universe Database. https://www.cpupdb.com/

[3] CpuPDB Download. https://www.cpupdb.com/download.html

[4] Zhou R, Fan J, Li S, Zeng W, Chen Y, Zheng X, Chen H, Liao J. LVPocket: integrated 3D global-local information to protein binding pockets prediction with transfer learning of protein structure classification. Journal of Cheminformatics, 2024, 16: 79. https://doi.org/10.1186/s13321-024-00871-8

[5] PreDyPocket: Predicting Pockets from Dynamics. GitHub. https://github.com/KiKi-Porter/Predypocket

[6] CpuPDB Help Documentation. https://www.cpupdb.com/help.html

[7] cpupdb. Zenodo. https://zenodo.org/records/15713880

## Others

“我的人生如履薄冰，你说，我能走到对岸嘛？”

口袋的重要性，毫无疑问是非常重要的！无需赘述。这篇文章其实隐式传达出一个信息：在药物设计等方面，或许我们需要把口袋作为更加第一性原理的角色来看待，而不是结构或者构象。相似的口袋，或许能给出相似的小分子设计，即便是可能蛋白序列或者结构有很大不同。

说回具体的内容，如果我来构思，我不一定能构思得比它好。从实验解析的蛋白配体中解析实验口袋，从静态蛋白结构中去做口袋探测，用MD再去获得动态口袋。来源比较丰富。但又隐隐透出每一步似乎都不太扎实。资源确实有限，无可指摘。口袋，最难的就是它的动态性。本文的MD口袋工作，从采样来说，做得是不太扎实的，MD本身耗时耗资源，没得说的，我比这穷多了。

不过本身MD的力场、各种简化条件，也都是偏离实验解析的（系统偏差），那何不干脆掀了摊子，直接上最新的一些动态生成模型！库库整一堆动态结构然后测口袋，便宜大碗！那就不要分什么静态不静态了，全部上动态生成模型，然后搞口袋探测。然后对口袋归类！每一类搞一个口袋的变构、动态之类的网络！

哈哈哈，胡咧咧一番！回想到读博头两年，每天都有新想法。后来虽然还是经常有新想法，但总觉得有这样那样的问题做不成。现在AI或许能够将部分想法的成本打下来，或许有些天马行空的思路又能做了呢，谁知道呢。

本文介绍了一个口袋数据库，或许做相关工作的同志用得上。
