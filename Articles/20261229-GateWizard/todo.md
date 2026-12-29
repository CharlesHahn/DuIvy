# GateWizard · 待写

- **标题**：GateWizard: An Open-Source Application for Automated Preparation and Analysis of Membrane Protein Molecular Dynamics Simulations
- **期刊**：JCIM，2026 Dec 28 ｜ **DOI**：10.1021/acs.jcim.6c03857
- **作者**：González-Villagra, Adasme-Carreño, González-Reyes, Riedelsberger, Bedoya
- **代码**：https://github.com/maurobedoya/gatewizard ｜ https://github.com/franciscoadasme/gatewizard-gui
- **入选**：2026-12-29（老杜：留着 ✅）

## 是什么
膜蛋白 MD 的**全流程自动化**：结构准备 → 膜嵌入 → 体系搭建 → 输入生成 → 计算执行与监控 → 结构分析。

- **开源 Python 库 + 跨平台桌面应用**
  - GUI：完整可视化环境，交互使用
  - Python API：接入自动化 pipeline
- 基于 **AMBER 力场**生成完全参数化的体系
- **支持 NAMD、GROMACS、AMBER、OpenMM 四个引擎**
- 预配置 **NVT / NPT / NPAT / NPγT** 多阶段平衡协议
- 在一个 **STP 型膜转运蛋白**上**跨四个引擎**校准和测试
- 作者称结果证明了效率与可复现性

## 可写的角度
1. **"四个引擎都支持"**很少见——准备一套体系能换引擎跑
2. **膜蛋白体系准备是老大难**，自动化价值直观
3. **NPγT**（半各向同性膜蛋白压力耦合）这个 ensemble 值得科普
4. **可复现性**：准备步骤自动化 → 结果可复现
5. 工具类 + 开源 + 有 GUI + 有 API

## 写之前要核实
- [ ] 两个仓库的分工（Python 库 vs GUI）与安装方式、许可证
- [ ] 支持的四引擎各自的具体流程与差异
- [ ] NPγT 协议的具体参数设置
- [ ] STP 转运蛋白测试的具体指标
- [ ] 与 CHARMM-GUI、Membrane Builder 等已有工具的对比
- [ ] 力场是否只有 AMBER（CHARMM 系呢？）
