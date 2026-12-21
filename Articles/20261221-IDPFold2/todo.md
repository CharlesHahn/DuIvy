# IDPFold2 · 待写

- **标题**：Conformational ensemble prediction for multidomain proteins and complexes
- **期刊**：Nature，2026-12-16 在线发表（**Open Access**）
- **DOI**：10.1038/s41586-026-11440-4
- **作者**：Junjie Zhu, Sören von Bülow, Hongyi Liu, Kresten Lindorff-Larsen, Hai-Feng Chen（通讯，上海交通大学）
- **单位**：上海交通大学生命科学技术学院；哥本哈根大学
- **代码**：https://github.com/Junjie-Zhu/IDPFold2
- **数据**：Zenodo doi:10.5281/zenodo.18239595
- **入选**：2026-12-21（老杜：感兴趣）

## 核心
- **混合专家（Mixture-of-Experts, MoE）架构 + 流匹配（flow matching）生成框架**，建模蛋白质构象异质性
- 一个模型统一预测 **折叠结构域、内在无序区（IDR）、多结构域蛋白（MDP）** 的构象系综，并扩展到 **蛋白复合物/多聚体**（解析 IDR 在大复合物中的结合模式）
- 基于 AlphaFold3 的 diffusion 模块，把标准 transition layers 换成 **稀疏 MoE 层**：不同区域的残基路由到专门的 expert 网络
- 在 **Cα 轨迹**上操作（而非全原子）以降低计算开销、提高系综多样性；以 **ESM2-650M** 序列特征为条件
- 训练数据：PDB 静态单链结构 + 全原子/粗粒化模拟轨迹（mdCATH、IDRome-o、IDP-o、AF-CALVADOS 等）；最终训练集 **280 万条序列、70,558 个簇**
- 模型规模：**3.3 亿参数**，每个 token 约 9000 万参数被激活

## 关键结果（作者自述）
- 在 **PeptoneBench** 上评估：**439 个蛋白**的 SAXS 数据、**659 个蛋白**的 NMR 化学位移数据
- 在局部与全局尺度上优于现有方法（SOTA），能捕捉关键功能态、与实验观测更吻合
- 生成速度：4 块 **华为昇腾 910B** GPU，每个体系生成 **1,000 个构象约 3.3 分钟**
- MoE 路由分析：无序肽 Hst5 与折叠的 TRF1 DNA 结合域会招募不同的 expert

## 可写的角度
1. **「从静态结构走向构象系综」**——AlphaFold 给静态结构，但蛋白质是要动的；IDPFold2 想在同一个框架里把折叠、无序、多结构域全包
2. **MoE 的动机**：折叠结构域与 IDR 的运动尺度差得很大 → 不同区域路由到不同 expert
3. **Cα 轨迹 + flow matching**：用更少的自由度换系综多样性
4. 作者阵容：上海交大陈海峰团队 + 哥本哈根大学 Kresten Lindorff-Larsen 组
5. 与 BioEmu、AlphaFlow、IDP-o、IDPForge 等方法的对比

## 写之前要核实
- [ ] 摘要里"outperforms SOTA"对应的具体指标与数值（正文有）
- [ ] 训练集构成与数据来源细节（Methods）
- [ ] 模型参数（3.3 亿 / 每 token 激活 9000 万）与生成速度数字（4 昇腾 910B，1,000 构象 ≈ 3.3 min）
- [ ] 代码仓库可用性 / demo（GitHub Junjie-Zhu/IDPFold2）
