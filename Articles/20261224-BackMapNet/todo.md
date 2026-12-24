# BackMapNet · 待写

- **标题**：BackMapNet: A Lightweight Non-Equivariant Framework for Generalized Protein Backmapping
- **期刊**：JCTC，2026 Dec 23 ｜ **DOI**：10.1021/acs.jctc.6c02546
- **作者**：Hareed, Samsudin, Palur, Bond, Hay
- **代码**：https://github.com/A-Hareed/BackMapNet
- **入选**：2026-12-24（老杜：留着 ✅）

## 是什么
粗粒化（CG）MD 能算大体系、长时间，但**把 CG 结构还原成全原子细节（backmapping）**一直难。BackMapNet 是一个**轻量、非等变**的蛋白质 backmapping 框架：

- **两阶段架构**：骨架 CNN + 侧链 MLP
- **几何约束 + Ramachandran 引导的骨架精修**
- **只在 12 个结构多样的蛋白上训练**，在 3 个未见过的测试蛋白上**不用重训**达到**亚埃级全蛋白平均 RMSD**

## 关键结果（作者自述）
- 侧链重建精度仍不如骨架
- 加 bead 质心调整 + 立体化学修正后，全蛋白平均 RMSD：
  · **DENV capsid：0.471 Å**
  · **IgE：0.487 Å**
  · **SARS-CoV-2 Spike：0.497 Å**
- 修正后在 **5,602 个测试帧**里无手性筛选异常（按其定义的立体化学标准）
- 在 **PDB29K** 数据集和 **PED00003 β-synuclein 系综**上的评估支持超出三个测试蛋白的泛化

## 可写的角度
1. **「非等变、轻量」的路线**：现在动不动就上等变大模型，这篇用小网络 + 几何修正照样做到亚埃——一个反潮流的样本
2. **训练集只有 12 个蛋白**：低数据成本的泛化，这个数字本身就有故事
3. **与 GENESIS-SPICA 接力**：粗粒化跑得动大体系（昨天的 SPICA）→ 怎么还原成全原子（今天的 BackMapNet），正好是 CG 工作流的两半
4. 侧链仍是难点——诚实的技术边界在哪
5. 工具类：有代码、有数字、有明确场景

## 写之前要核实
- [ ] 代码仓库内容是否完整（README、权重、示例）
- [ ] 与现有 backmapping 方法（如 CG2AA、PCCA、普通 ML 方法）的对比
- [ ] 「亚埃级」是平均 RMSD，注意别夸大成逐残基精度
- [ ] 测试蛋白选取标准；PDB29K / PED00003 评估的细节
- [ ] 运行成本（CPU/GPU、耗时）——「轻量」具体是多轻
