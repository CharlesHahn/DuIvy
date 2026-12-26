# Subspace Fokker-Planck Transformer（sFPT）· 待写

- **标题**：Subspace Fokker-Planck Transformer: An Ensemble-Based Framework for Accelerated Free-Energy Sampling
- **期刊**：JCTC，2026 Dec 25 ｜ **DOI**：10.1021/acs.jctc.6c01814
- **作者**：Sun, Yu, Gao, Zhang
- **入选**：2026-12-26（老杜：留着 ✅）

## 是什么
亚稳态之间的**稀有跃迁**限制了自由能计算的收敛。sFPT 是一种**基于系综**的增强采样方法：在选定的 CV 子空间里**搬运瞬时副本分布**。

方法四步：
1. 用**副本系综的核表示（kernel representation）**估计演化中 CV 分布的 **score**
2. 通过 **CV 雅可比**把得到的熵力映射回原子坐标
3. 把该力塞进**欠阻尼 Langevin 动力学**
4. 收敛后的轨迹可以继续累积，提高自由能重建的统计精度

## 理论部分
- 自洽稳态 CV 分布满足：**P∞(s) ∝ [Pphys(s)]^{λ/(1+λ)}**
  → 得到一个**可控压平的自由能面**（λ 调节压平程度）
- 用**非增的 Lyapunov 泛函**证明理想平均场动力学的收敛性

## 验证体系
- 丙氨酸二肽（真空 + 显式水）
- 丙氨酸四肽（**三维 CV 空间**）
- 显式水中 **ML/MM 势**下的 Claisen 重排
- 重建的自由能面与 **umbrella sampling、replica exchange、WT-MetaD** 参照一致
- **最亮的一点**：Claisen 重排上，sFPT 约 **24 ps/replica** 就稳定贴合参照的盆地自由能差；而所选的 **64-walker WT-MetaD** 仍保留缓慢偏差
- 在匹配 walker 数的比较下，两种方法都能从并行采样中获益

## 可写的角度
1. **把"系综"当采样对象**（不是一条轨迹跑很久）——和你关注的**构象系综**是一条线上的
2. **"Transformer"在这里不是生成模型**：它是在 Fokker-Planck 框架里估计分布 score 的组件，容易误读，值得讲清楚
3. **λ 这个旋钮**：可控压平自由能面，等于把"探索"和"准确"做成一个连续调节
4. **24 ps/replica vs 64-walker WT-MetaD**：一个具体、可复述的效率对比
5. 有 Lyapunov 收敛证明 + 多体系验证，不是纯调参

## 写之前要核实
- [ ] 代码 / 实现是否公开
- [ ] "Transformer"具体指什么结构（注意力在哪一层？）
- [ ] λ 的取值范围与调参成本
- [ ] 24 ps/replica 的对照设置（replica 数、CV 选择、误差棒）
- [ ] 与 AlphaFlow / BioEmu 这类"生成式系综"方法的定位差异（一个采样、一个生成）
- [ ] 是否可用于**生成模型产出之后**的系综精修/重加权——这条如果成立，正好接你的兴趣
