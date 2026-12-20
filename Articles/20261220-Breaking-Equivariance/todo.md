# Breaking Equivariance · 待写

- **标题**：Breaking Equivariance in Autoregressive 3D Molecule Generation
- **期刊**：JCIM，2026 Dec 10
- **PMID**：43165245 ｜ **DOI**：10.1021/acs.jcim.6c02369
- **入选**：2026-12-12（老杜：留着 ✅）

## 核心
- 等变网络是分子生成器的标配归纳偏置
- **无条件的自回归模型会塌缩到低维空间**，塌缩取决于输入向量的秩（不变量理论基本定理）
- 用 Pocket2Mol、PocketFlow、Tensor Field Networks 实际采样验证
- 建议：重新考虑等变架构在 3D 生成中的使用

## 可写的角度
1. **标题即挑战**：「Breaking Equivariance」——直接打领域的共识
2. 科普向：什么是等变性、为什么大家都爱它、它什么时候会害你
3. 有理论依据（不变量理论）+ 实证（三个模型采样），不是空谈

## ⚠️ 注意
这篇是**对领域共识的挑战**，写的时候要克制：作者说的是"取决于架构"，不是"等变性没用"。别写成标题党。
