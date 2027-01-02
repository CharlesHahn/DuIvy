# JCIM | DynaAllo：基于蛋白语言模型与动力学增强图学习的别构位点预测

**题目**：《DynaAllo：基于蛋白语言模型与动力学增强图学习的别构位点预测》（*DynaAllo: Allosteric Site Prediction Using Protein Language Model and Dynamics-Enhanced Graph Learning*）
**期刊**：*Journal of Chemical Information and Modeling*（*J. Chem. Inf. Model.*，JCIM），2026 年
**发表时间**：2026 年 12 月 26 日在线发表（卷、期与页码尚未分配）
**第一作者**：Yapeng Liu，燕山大学人工智能学院（软件学院）
**通讯作者**：Dongliang Guo，燕山大学人工智能学院（软件学院），dongliangguo@ysu.edu.cn
**DOI**：10.1021/acs.jcim.6c02299　**PMID**：43242101
**代码仓库**：https://github.com/best-che/DynaAllo（GPL-3.0）

## 摘要

别构位点是蛋白质中介导长程功能调控的关键区域，也是别构药物发现的重要靶点。准确识别这些位点对理解蛋白质的构象变化与信号传递机制、指导发现潜在的别构调节剂都很重要。然而，许多现有的计算方法依赖静态结构或预定义的几何口袋。这种依赖可能造成对蛋白质动力学信息的利用不足，也可能限制对瞬态、隐蔽或非典型别构位点的检测。作者提出动力学增强图学习框架 DynaAllo，用于在残基层面预测别构位点。对于每个候选残基，DynaAllo 构建一个以该残基为中心的局部图，融合经低秩适配（LoRA）微调的预训练语言模型给出的序列表示、局部结构上下文，以及由简正模分析（NMA）得到的多层级动力学耦合特征。随后，图注意力网络 v2（GATv2）架构将每个候选残基分类为别构或非别构残基。

消融实验表明，结合序列、结构与动力学信息可提高预测性能。作者报告，在 D24 独立测试集上，DynaAllo 在多数核心指标上优于代表性基线方法，灵敏度（SEN）为 0.682，$F_1$ 分数为 0.528，马修斯相关系数（MCC）为 0.513。距离-中心（DCC）分析还显示，该方法具有较强的空间定位性能。作者认为，这些结果提示 DynaAllo 降低了对预定义几何口袋的依赖，并能识别缺乏明显静态空腔的隐蔽或瞬态别构区域。作者据此认为，DynaAllo 提供了一种可扩展的多模态工具，可用于分析别构机制和筛选别构药物靶点。

![graphical_abstract](figures/graphical_abstract.png)

**图摘要｜** DynaAllo 的流程示意：从蛋白质序列、三维位置与结构中提取序列特征、动力学特征与边特征，构建以候选残基为中心的局部图，经 GAT 模型分类后输出预测的别构残基（AFRs），并通过 PyMOL 脚本（AFRs.pml）进行结构可视化。

别构位点是介导蛋白质长程功能调控的关键区域，也是别构药物发现的重要靶点；准确识别这些位点有助于理解蛋白质的构象变化与信号传递机制，并为发现潜在的别构调节剂提供依据[1]。论文指出，现有许多计算方法依赖静态结构或预先定义的几何口袋，对蛋白质动力学的利用可能不足，对瞬态（transient）、隐蔽（cryptic）或非典型（atypical）别构位点的检测也可能受到限制[1]。针对这一问题，作者提出 DynaAllo，一个面向残基级别别构位点预测的动力学增强图学习框架[1]。

## 方法：以残基为中心的局部图与多模态特征

DynaAllo 以单个候选残基为单位构造预测样本。对每个残基，框架以其为中心截取局部图，并融合三类信息：经低秩适配（low-rank adaptation, LoRA）微调的预训练蛋白语言模型给出的序列表示、局部结构上下文，以及由简正模分析（normal-mode analysis, NMA）得到的多层级动力学耦合特征；随后由 Graph Attention Network v2（GATv2）将候选残基分类为别构或非别构残基[1]。

官方仓库给出了这一框架的具体实现配置[2]。局部图以候选残基为中心、10 Å 为半径构建，每个节点最多保留 32 个邻居；节点特征由 ProtT5 输出的 1024 维序列表示与 NMA 节点特征拼接而成，后者经两层多层感知机投影到 16 维。局部图的边同时包含由空间距离确定的几何边与由 NMA 动态相关系数确定的耦合边。

GATv2 部分由两层图注意力卷积构成，池化后的图表示送入分类器得到预测。简正模分析由 ProDy 完成，各向异性网络模型（ANM）的截断半径取 15 Å，高斯网络模型（GNM）的截断半径取 10 Å，计算保留前 10 个低频模式[2]。

## 结果：D24 独立测试与消融分析

作者通过消融实验评估了三类信息的贡献，报告序列、结构与动力学信息结合后预测性能得到提升[1]。在 D24 独立测试集上，DynaAllo 在多数核心指标上优于代表性基线方法，灵敏度（sensitivity, SEN）为 0.682，$F_1$ 分数为 0.528，马修斯相关系数（Matthews correlation coefficient, MCC）为 0.513[1]。距离-中心（distance-to-center, DCC）分析显示，预测位点在空间定位方面表现较强[1]。作者认为，这些结果提示 DynaAllo 降低了对预定义几何口袋的依赖，能够识别缺乏明显静态空腔的隐蔽或瞬态别构区域，可作为可扩展的多模态工具用于别构机制分析与别构药物靶点筛选[1]。

## 使用：官方代码的安装与运行

官方代码仓库为 https://github.com/best-che/DynaAllo，采用 GPL-3.0 许可证，提供代码、示例数据与结果，以及模型检查点 weights/train/DynaAllo.pth 与 LoRA 适配器权重 weights/lora_pretrain/adapter_model.safetensors[2]。README 说明，该工具用于单蛋白的别构位点预测。官方实现的输入为包含目标链的 PDB 或 CIF 结构文件。

运行前需安装 Python 依赖：`pip install -r requirements.txt`。依赖列于 requirements.txt，包括 PyTorch、PyTorch Geometric、ProDy、Biopython、Transformers 与 PEFT，其中 torch-cluster 供基于半径的图构建使用。README 提示，若 PyTorch Geometric 相关包无法通过 pip 正常安装，可从 https://data.pyg.org/whl/ 选择与本地 PyTorch 和 CUDA 版本匹配的 wheel 安装[2]。

序列嵌入需要本地 ProtT5 模型（Rostlab/prot_t5_xl_uniref50），代码中模型路径由 src/config/base.py 的 PROTT5_MODEL_NAME 指定。结构特征依赖 mkdssp 生成的 DSSP 二级结构与相对溶剂可及性（relative solvent accessibility, RSA）特征，mkdssp 须位于 PATH 中，可用 `mkdssp -h` 检查；若未安装或找不到，程序会在预测开始前停止[2]。

README 给出的基本运行命令为 `python DynaAlloMain.py --PDBID 1WQW --CHAIN A`，其中 `--CHAIN` 为必填参数。若本地没有对应结构文件，脚本会将 .cif 文件下载到 data/proteins/；也可用 `-i/--input` 指定单个 PDB/CIF 文件，并用 `--no_download` 在本地缺少结构时禁止下载[2]。命令行还提供输出目录、模型检查点、运行设备、残基概率阈值（`--threshold`，代码默认 0.65）以及位点聚类等参数[2]。

按代码实现，预测完成后，输出目录 `results/<PDBID>_<CHAIN>/` 下生成别构残基列表 `<PDBID>_allosteric_residues.txt` 与 PyMOL 可视化脚本 `<PDBID>_allosteric_sites.pml`，并复制所用的结构文件。残基列表包含残基编号、氨基酸、预测概率与所属位点编号，PML 脚本用于在 PyMOL 中显示预测的别构位点。仓库示例保留了 1WQW_A、3UVV_B 与 4QPL_A 三个体系的结果，例如 results/1WQW_A/1WQW_allosteric_residues.txt 与 results/1WQW_A/1WQW_allosteric_sites.pml[2]。

## 参考资料

[1] Liu Y, Chen S, Guo D, Liu Y, Lv M. DynaAllo: Allosteric Site Prediction Using Protein Language Model and Dynamics-Enhanced Graph Learning. Journal of Chemical Information and Modeling, 2026. https://doi.org/10.1021/acs.jcim.6c02299

[2] DynaAllo. GitHub. https://github.com/best-che/DynaAllo

## Others

祝好~