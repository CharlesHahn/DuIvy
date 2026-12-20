# DuIvyTools 0.7.0 推文 · 大纲

> 状态：待作者确认。第一部分（客观陈述）由助手撰写；第二部分 Others 由作者本人撰写。
> 素材目录：`article-0.7.0/`（不纳入 git 管理）

## 一、主题与读者

- 主题：DuIvyTools 0.7.0 的四个边界（读进来 / 设置 / 看图 / 复现与交付），定位沿用 README：经过验证、可复现、可被人类和 agent 共同调用的 MD 分析执行层
- 读者：做分子动力学的同行（GROMACS、Amber 用户为主），以及关心 AI 辅助科研工作流的人
- 体裁：文章/工具介绍；两段式（第一部分客观陈述 + 第二部分 Others）

## 二、结构

### 板块 0 · 引子（约 300 字，无图）

0.6.0（2024-08）之后的第一个大版本；改动集中在四个环节；给一张四环节对照表。

### 板块 1 · `dit web`：把 27 个命令搬进浏览器（约 1800–2200 字，图 1–10）

| 小节 | 内容 | 图 |
|---|---|---|
| 1.1 | 它解决什么问题：参数记不住、每次查 `-h`、画图要另开窗口 | 无 |
| 1.2 | 安装与启动：`pip install duivytools` → `dit web` → 终端给出的 URL | 图 1 |
| 1.3 | 界面三栏：命令 / 文件与结果 / 参数 | 图 2 |
| 1.4 | 三种选文件方式：行内文件夹按钮、拖拽、手打路径；多文件命令的行序 | 图 3 |
| 1.5 | 自动填充：读 xvg 表头，title / xlabel / ylabel / legend 自动填好 | 图 4 |
| 1.6 | 列选择：Columns 面板 | 图 5 |
| 1.7 | 参数与帮助：hover 卡片四行（是什么 / 怎么填 / 留空 / 效果），Advanced 折叠 | 图 6 |
| 1.8 | 出图：引擎、格式、Draw | 图 7 |
| 1.9 | 交互图：plotly 帧与拖动改变高度 | 图 8 |
| 1.10 | 样式面板：预设与 41 个 rc 参数，会话级共享 | 图 9 |
| 1.11 | 结果与历史：图廊、日志、Recent、Files 下载 | 图 10 |

### 板块 2 · 终端里直接看图：`-eg term`（约 500 字，图 11–12）

- 三种协议：Kitty graphics、iTerm2 OSC 1337、Sixel（含 Windows Terminal 1.22+）
- `-o` 先保存再显示；`-ns` 不显示
- 限制如实写：iTerm2/Warp 仅协议级测试、未在真机验证；Windows Terminal 只做基本光标处理

### 板块 3 · 输入变宽：cpptraj 与 Grace（约 400 字，图 13–14）

- `dat_show`：多列 dat 曲线
- `dat_matrix`：二维矩阵画热图
- `agr_show`：Grace 多曲线
- 说明它们与 xvg 命令共用同一套绘图参数

### 板块 4 · 输出变宽：13 种格式与自包含 HTML（约 500 字，图 15–16）

- 格式列表由本机 matplotlib 探测得出（png / svg / webp / jpg / jpeg / gif / avif / pdf / eps / ps / svgz / tif / tiff）
- 浏览器能显示的直接显示（7 种），不能显示的给下载卡片（6 种）
- plotly 自包含 HTML：单文件离线可开

### 板块 5 · skill：把命令行交给 agent（约 650 字，可无图）

- `dit skills install` 把 skill 装到项目的 `.agents/skills/duivytools-skills`；5 个小节：为什么单列、安装、skill 里写了什么、推荐用法、与 Web 的关系
- 与 README 的定位一致：人类与 agent 共用同一套 CLI 契约
- 只讲事实与用法

### 板块 6 · 升级指引（约 200 字，无图）

- `pip install --upgrade duivytools`
- 不兼容项：v0.4.8 旧包与 `dito` 入口移除；Web 依赖并入基础安装（不再需要 `[viz]`）
- PyPI 与 GitHub Release 的地址

### 第二部分 · Others（作者撰写）

助手提供干条条素材：观点清单 + 金句备选。

## 三、图片清单与状态

图片位于 `images/`，按正文出现顺序编号。除标注「作者提供」的两张外，其余是 `dit web` 真实页面的无头浏览器截图（1480×980 视口、2 倍像素密度），红框与标签是画在页面上的真实 DOM 覆盖层。

| 图 | 文件 | 画面 | 来源 |
|---|---|---|---|
| 1 | `01-startup.png` | 终端执行 `dit web` 后的输出，含 URL 与运行目录 | 作者 |
| 2 | `02-workbench.png` | 三栏总览，①②③ 标出命令 / 文件与结果 / 参数 | 助手 |
| 3 | `03-path-row.png` | 路径行，行尾文件夹按钮红框 + “Click to choose” | 助手 |
| 4 | `04-autofill.png` | legends / xlabel / ylabel / title 被自动填充（四个红框） | 助手 |
| 5 | `05-columns.png` | Columns 面板，三列全选 | 助手 |
| 6 | `06-param-tip.png` | `-x xlabel` 的帮助卡片：是什么 / 怎么填 / 留空 / 效果 / 数学 | 助手 |
| 7 | `07-result.png` | 结果区：Output、Format、Draw 三个红框与出图 | 助手 |
| 8 | `08-plotly.png` | plotly 交互图与底部拖动条 | 助手 |
| 9 | `09-style.png` | Plot style 面板：会话共享提示、PRESET、Figure & output、Font & text | 助手 |
| 10 | `10-history.png` | 结果、Files（html + 运行日志）、命令回显、Recent | 助手 |
| 11 | `11-term-inline.png` | 终端里 `-eg term` 的内联图（真实终端截图） | 作者 |
| 12 | `12-dat-show.png` | `dat_show` 读 cpptraj dat，三条曲线 | 助手 |
| 13 | `13-dat-matrix.png` | `dat_matrix` 读二维 dat，热图 | 助手 |
| 14 | `14-agr.png` | `agr_show` 读 Grace agr，三条曲线 | 助手 |
| 15 | `15-html-offline.png` | plotly 自包含 HTML 在浏览器里离线打开 | 助手 |

不再配图的两处：

- **不支持协议的终端报错**：用一段代码块引用报错原文即可。
- **格式下拉的 13 个选项**：正文用一张表格列出，比截图更清楚。

`dit skills install` 的目录结构同样用代码块。

## 四、复现方式

`capture.cjs` 可重跑：`node article-0.7.0/capture.cjs <仓库路径> <图片目录>`。它自己启动 `dit web`、驱动无头 Chrome、按步骤截图。改文案时若界面有变动，重跑一次即可。



## 五、篇幅与分工

| 项 | 计划 |
|---|---|
| 第一部分 | 约 4000–5000 字，约 13–17 张图 |
| 第二部分 | 助手给素材，作者写正文与结尾祝福 |
| 参考资料 | Read the Docs 中文/英文站、PyPI、GitHub Release、GROMACS / cpptraj / Grace 官方文档 |

## 六、严谨性约束

- 不写未验证的结论：`term` 的真机兼容性按 README 原文标注限制
- 数值与命令均来自本仓库文档与实际运行
- 不使用"不是……而是……"一类对比构式；第一部分不出现自称与表情
