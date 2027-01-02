# DuIvy

公众号「杜艾维」的公共资料库，主题为计算化学与分子动力学（MD）分析。

本仓库的核心内容是公众号推文与教程归档；早期开发的 MD 小工具已停止维护，仅作历史存档保留。

## Articles · 推文与教程

公众号推文与教程，按 `YYYYMMDD-主题` 分目录保存，日期为动笔日。内容涵盖 GROMACS 模拟前后处理与分析、轨迹分析与可视化、分子对接，以及相关工具的介绍与更新。

- 早期文章：以目录内 `README.md` 为主文，图片、示例数据与脚本放在同一目录。
- 新文章：采用 `todo.md` → `article.md` 流程（文献/工具解读直接写正文，不设独立大纲；原创教程保留 `outline.md` 大纲审阅门）；正文实际采用的图放 `figures/`，排版用本地工作台 `tools/wechat_workbench/` 预览（不生成新的 `wechat.html`）。早期文章可能保留旧的 `大纲.md`、`推文底稿.md`、`推文_微信版.html` 等文件。

详细的目录说明与授权协议见 [Articles/README.md](Articles/README.md)。本目录下的文章、教程及相关资料采用 [CC BY-NC-SA 4.0](https://creativecommons.org/licenses/by-nc-sa/4.0/) 许可协议。

## DuIvy 新工具

目前，我们已经开发了 DuIvyTools、DuIvyProcedures、DuIvyInteractions 等多个更完善的新工具，涵盖 `Sources/` 中全部早期脚本的功能：

| 工具 | 简介 | 入口 |
| --- | --- | --- |
| **DuIvyTools** | GROMACS 结果文件的 MD 分析与可视化工具 | [GitHub](https://github.com/CharlesHahn/DuIvyTools) · [中文文档](https://duivytools.readthedocs.io/zh-cn/latest/) |
| **DuIvyProcedures** | 对分子动力学模拟进行一站式自动化分析的软件 | [中文文档](https://duivyprocedures-docs.readthedocs.io/zh-cn/latest/DuIvyProcedures.html) |
| **DuIvyInteractions** | 基于 MD 拓扑力场参数的分子间相互作用判定工具 | [中文文档](https://duivyinteractions-en.readthedocs.io/zh-cn/latest/) |

## Sources · 早期脚本存档

`Sources/` 收录的是我们早期开发的一些 MD 分析与可视化小工具，仅作为历史存档保留，已不再维护。这些早期工具的功能均已被新工具覆盖，不再具有独立使用的意义，建议大家直接使用上述新工具。

详细说明见 [Sources/README.md](Sources/README.md)。本目录下所有代码、数据等皆按照 GPLv2 协议开源。

---

![DuIvy](DuIvy.png)
