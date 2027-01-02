# VaFES · 待写

- **类型初判**：文献解读（研究论文；执行文献解读 SOP）
- **标题**：Differentiable free-energy surface as a variational approach to directly observing rare events using generative deep learning models
- **来源**：Nature Machine Intelligence，2026-12-21 · arXiv:2604.09769 · DOI：https://doi.org/10.1038/s42256-026-01361-2
- **作者**：Shuo-Hui Li, Chen Chen, Yao-Wen Zhang, Ding Pan
- **代码**：https://github.com/li012589/vafes（报告记录为 MIT，PyTorch）
- **入选**：2027-01-02（老杜：留着 ✅）

## 是什么

- VaFES：不依赖预生成的模拟轨迹，用可处理密度的生成模型直接建模自由能面（FES）。
- 把粗粒化集合变量（CV）扩成可逆等价形式，构造出 CV 显式占据一部分维度的潜空间；可逆性使体系能量可以精确计算，于是能对 FES 做变分优化，一次优化同时得到连续可微的 FES 和稀有事件构象的一步采样。
- 代码仓库实验涉及双聚体、H2N2、丙氨酸二肽、chignolin 1UAO。

## 选题报告给出的验证信息（写之前对原文逐项核实）

- 双稳态二聚体解析解 RMSE 3.91×10⁻⁴ kBT。
- chignolin 找到的天然折叠态与实验 NMR 结构吻合。
- 报告提醒不要夸大：目前验证只到二聚体和 20 aa 的 chignolin，离复杂蛋白还远。

## 可写的角度（仅选题意见，不写进正文）

1. 大刊子刊 + 生成模型 + 自由能面 + 有代码；“生成模型能不能替代增强采样”是可讨论的话题。
2. 可微 FES 也是实用产物。
3. 需要注意验证体系规模有限，正文按原文保留作者自己的限定，不添加评价。

## 写之前要核实

- [ ] 论文正式题录信息：NMI 的卷期/页码/文章编号、在线发表日、作者单位、第一作者与通讯作者、DOI；arXiv 版本与期刊版的差异。
- [ ] 摘要、正文与补充材料；RMSE、chignolin 折叠态与 NMR 对照等数字的准确来源和限定。
- [ ] 可逆等价 CV、潜空间、变分目标与一步采样机制的准确表述；不要用“替代增强采样”当作者已下定论。
- [ ] 代码仓库 URL、许可证（MIT）、实验脚本；不 clone、不运行论文代码。
- [ ] 原文是否存在真正的 Graphical Abstract / Visual Abstract / TOC Graphic；有且可用再按可选图摘要规则处理。
- [ ] `Others` 的素材要点只放内部记录，不写入 `article.md`。
