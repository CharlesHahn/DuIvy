# SolvationFepDriver · 待写

- **标题**：SolvationFepDriver: A Streamlined Pipeline for Explicit-Solvent Free Energy Evaluations
- **期刊**：JCIM，2026 Dec 9
- **PMID**：43158443 ｜ **DOI**：10.1021/acs.jcim.6c02992
- **入选**：2026-12-10（老杜：留着 ✅）

## 核心
- 溶液相反应性与热力学的准确预测，需要**显式溶剂 + 充分采样**，炼金术自由能计算能做到
- 但体系准备、力场参数化、繁琐数据分析，**把这类计算锁在专家手里**
- SolvationFepDriver = **全自动显式溶剂流水线**：集成 Gaussian 软核势 + 自动数据处理，只留极简 Python 接口
- 在中性/离子数据集上做了广泛基准

## 可写的角度
1. **「算一次溶剂化自由能，现在需要几步？」** —— 用实操流程对比开头
2. 「把专家能力平民化」是这一类工具的共同价值
3. 可以跟 DuIvy 系列对照：工具的意义在哪（省时间 vs 降门槛）
