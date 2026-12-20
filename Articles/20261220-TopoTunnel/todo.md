# TopoTunnel · 待写

- **标题**：TopoTunnel: A Topology-Guided Framework for Enzyme Tunnel Correspondence across Heterogeneous Molecular Dynamics Ensembles
- **期刊**：J. Chem. Theory Comput.（JCTC），2026 Dec 7
- **PMID**：43147193 ｜ **DOI**：10.1021/acs.jctc.6c01587
- **入选**：2026-12-09（老杜：留着 ✅）

## 核心
- 蛋白隧道分析对底物进入、产物释放、传输路径很关键
- 但 MD 里构象一直动：**隧道坐标漂移、瓶颈重塑、路径分布重排**
- 跨**异构集合**（不同轨迹/采样方案/蛋白变体）时，隧道身份被帧间 + 空间簇的碎片化掩盖 → 交叉对应和突变改造极难
- TopoTunnel 用**拓扑引导**框架建立跨集合的隧道对应

## 可写的角度
1. **"同一个隧道在不同轨迹里怎么认出来"**——跑多样本 MD 的人天天撞上
2. 跟批量分析工具联动：**多轨迹、多体系的自动比对正是 DIP 的主场**
3. 可以配一个实操：手上几条轨迹，怎么用这个思路做交叉比对

## 我的判断
这篇最适合写成**实用型**。它有具体场景、有具体痛点，读者看完能想到"我组里那堆轨迹也能这么处理"。
