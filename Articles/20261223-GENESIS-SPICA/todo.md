# GENESIS-SPICA · 待写

- **标题**：Implementation of SPICA/pSPICA Coarse-Grained Models in GENESIS for Large-Scale Molecular Dynamics Simulations
- **期刊**：JCTC，2026 Dec 22 ｜ **DOI**：10.1021/acs.jctc.6c01657
- **作者**：Jung, Urano, Zhang, Miyazaki, Shinoda, Sugita
- **工具**：GENESIS-SPICA（GENESIS 软件内的 SPICA 粗粒化力场 + pSPICA 极性水变体）
- **入选**：2026-12-23（老杜：感兴趣）

## 是什么
- **GENESIS-SPICA**：把 **SPICA 粗粒化（CG）力场**及其**极性水变体 pSPICA** 高性能地实现进 **GENESIS** 软件
- 作者称实现**准确复现了现有软件包的结果**，说明 SPICA 框架在 GENESIS 中可靠、一致
- **多时间步（MTS）积分**相比常规单时间步方案"substantially"提升计算性能
- 脂双层和蛋白组装体的基准模拟确认：在多种生物分子体系上稳定、稳健
- 目标：把 **GENESIS 的并行效率 + SPICA 的物理精度**结合，**使病毒颗粒、膜融合等大尺度生物现象能在以前不可及的时空尺度上模拟**

## 可写的角度
1. **粗粒化 + 高性能 MD 引擎**：把已有力场放进一个高性能软件里（工具类、有代码）
2. **多时间步积分（MTS）**：为什么能提速，为什么对粗粒化模型尤其合适
3. **"能算到大尺度"**：病毒颗粒、膜融合这类体系；时空尺度到底上到多少
4. **一致性验证**：新实现如何与原有软件包对照
5. 受众直接：做膜/大组装体/粗粒化模拟的人

## 写之前要核实
- [ ] MTS 与单时间步的**具体加速数字**（摘要没给）
- [ ] MTS 的层级/时间步设置细节
- [ ] 基准体系规模；可模拟的最大体系与时间尺度
- [ ] GENESIS 的许可证与获取方式；GENESIS-SPICA 是否已进主分支、文档在哪
- [ ] SPICA / pSPICA 力场参数与水模型的细节
- [ ] 是否有实验数据或其他方法对照（如 SAXS）
- [ ] 作者单位（Sugita 组等）与 GENESIS 开发团队的关系

## 我的判断
工具类 + 高性能 MD 引擎 + 大尺度生物现象，正是"有代码、有应用"的那一类。
