# CryoEmu · 待写

- **标题**：CryoEmu: From Raw Cryo-EM Particles to All-Atom Biomolecular Ensembles via Pair-Representation Mixtures
- **来源**：arXiv:2612.44996（2026-12-28）· **预印本，未经同行评审**
- **作者**：James M. Krieger, Adam Foster, Sarah Lewis, Alexandru-Nicolae Popescu, Wai Shing Tang
- **代码**：未找到
- **入选**：2026-12-30（老杜：留着 ✅）

## 是什么
单颗粒冷冻电镜能拍到分子机器在功能周期不同阶段的单分子副本，但常规分析里**把原子模型限制在少数高占据态**。CryoEmu 直接**从原始粒子图像**建模更广的构象范围——**不用先为每个状态重建密度图**。

- 把系综表示成**预训练生物分子扩散模型（Boltz2 或 BioEmu2）pair representation 空间里的混合模型**
- **MAP 估计**训练；**边缘化未知粒子姿态**；**split-merge EM 自适应混合分量数**

## 结果（作者自述）
- **UvrA**（细菌 DNA 损伤传感器）：恢复两种激活构象——**其中一种两个基模型都没采样到**
- **MsbA**（ABC 转运蛋白）：恢复**向内/向外开放**两个状态——需要**远离未引导基模型的大尺度构象变化**
- 从**异质、未标注**的 MsbA 粒子集里，识别出 PDB 已知状态，还**暗示了一个此前未表征的中间态**

## 可写的角度
1. **正好卡在"蛋白质动态生成之后"**——用实验数据（粒子图像）约束生成系综，而不是只靠模型自己生成
2. **不重建密度图**直接从粒子建模，绕开传统 cryo-EM 的分辨率/占用率瓶颈
3. **"两个基模型都没采样到的构象"**——最有说服力的点：不是把基模型输出重排，而是发现了新东西
4. 与 BioEmu / IDPFold2 这类纯生成模型的关系（一个靠数据、一个靠学习）

## 写之前要核实
- [ ] 预印本，需标明；**没找到代码仓库**
- [ ] "pair representation 混合模型"的具体实现
- [ ] MAP 估计 + split-merge EM 的细节
- [ ] 与 Boltz2 / BioEmu2 基模型的对比设置
- [ ] UvrA / MsbA 体系规模与数据来源
