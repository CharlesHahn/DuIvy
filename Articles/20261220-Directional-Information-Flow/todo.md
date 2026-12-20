# Directional Information Flow for Protein Allostery · 待写

- **标题**：Directional Information Flow as a Tool for Analyzing Protein Allostery
- **期刊**：JCTC，2026 Dec 10
- **PMID**：43166546 ｜ **DOI**：10.1021/acs.jctc.6c01256
- **工具**：Python 库 **TEntroPy**
- **入选**：2026-12-12（老杜：留着 ✅）

## 核心
- 现有动力网络模型用**时间对称的度量**，从相关残基运动算信息流 → **抓不住方向性**
- 解法：用**转移熵（transfer entropy）**从平衡 MD 轨迹构建**有方向**的蛋白网络
- 已验证于已知别构配体的蛋白

## 可写的角度
1. **「相关」和「有向」是两个层次** —— 别构的核心是"谁影响谁"，多数工具只告诉你"两者相关"
2. 有现成库可跑，适合写成实操型
3. 可以配一个简单例子：怎么从一条轨迹算出方向网络
