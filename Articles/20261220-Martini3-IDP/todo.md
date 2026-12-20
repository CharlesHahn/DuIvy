# Martini 3 长 IDP 基准 · 待写

- **标题**：Coarse-Grained Simulations of Long Intrinsically Disordered Proteins: A Benchmark of Martini 3 Force Fields
- **期刊**：JCTC，2026 Dec 9
- **PMID**：43155043 ｜ **DOI**：10.1021/acs.jctc.6c01441
- **入选**：2026-12-10（老杜：留着 ✅）

## 核心
- 此前针对 IDP 的 Martini 3 变体，**大多只在 ≤140 aa 的短 IDP 上做过基准**
- 这篇扩到 **809 aa**，系统比较**四种**常见 Martini 3 变体
- **关键结论**：
  · 只改 bonded 参数 → 构象过度紧实，**复现不出大 IDP 的实验回旋半径**
  · 整体重标定相互作用参数（高电荷长 IDP 还要调静电）→ 各长度尺度都能得到可接受的紧实度

## 可写的角度
1. **"我该用哪个变体"** —— 每次建体系都会问的问题，这篇给了判据
2. 点出"只改 bonded 参数"这个**常见做法的失败模式**（有警示价值）
3. 可以配一个实操表格：不同长度/电荷的 IDP 该怎么选
