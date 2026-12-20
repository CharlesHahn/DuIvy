# DuIvyTools v0.7.0，终于和大家再次见面！

在这个智能越来越廉价的时代，想要将GROMACS等常见分子动力学模拟的结果数据绘制成高质量学术图表早已不是几年前那么繁琐和复杂了。人人都学会了向AI吟诵或长或短的咒语，换取质量或高或低的成果。因而，对所谓“可视化”或者“结果批处理”的需求逐渐消弭。

我目之所及的，是冬日的风和雪，笼罩四野，遍地摇曳的，是代表死亡和新生的曼陀罗花，鲜艳，仿若夏日求是湖畔的残阳。

当智能让一切皆可发生，确定性或许奇货可居。

我想，自v0.7.0起，将DuIvyTools重新定义成**一个经过验证、可复现、可被人类和agent共同调用的MD分析执行层**。

DIT v0.6.0的功能已经基本上稳定，经受住了两年时间的考验，陆陆续续在没有发表文章的情况下，累计了127篇sci引用。

v0.7.0，为大家带来四个主要的更新：

1. `dit web` 一个适合新手使用的web ui界面
2. `dit skills` 一套适合agent调用的技能
3. `-eg term` 可以直接将绘图结果以图片的形式显示在终端里
4. 增加了对部分amber结果文件的支持


## 1. dit web 

DIT 的命令行不难学，难记的是参数。二十七个命令，少的只有一两个参数，多的三十三个，中位数也在十一个，况且每条命令的取值、搭配各不相同，即便 `-x` 永远是横轴标签、`-l` 永远是图例，真到用的时候，多半还是要把 `dit <command> -h` 摊在手边。0.7.0 的头一个更新就是冲着这件事来的：`dit web` 在本地起一个网页服务，把二十七个命令原封不动地搬进浏览器，底下用的仍是同一条命令行，只是不必先把参数表背下来。

安装仍然只有 `pip install duivytools` 一条命令[1]，Web 所需的依赖已经并进基础安装。装好之后在任意目录敲下 `dit web`，终端会打印一个诸如 `http://127.0.0.1:8888/` 的地址并自动打开浏览器，如果没有自动打开，把地址复制到浏览器里也是一样。服务默认只监听本机，也可以用 `--host`和`--port` 指定别的字段；运行期间写出的文件都落在当前目录的 `DIT_web_run` 下，启动时先清空、退出时整个删掉，页面要用的资源也全部由本机提供，断网照常可用。


![图 1：终端里的启动输出](images/01-startup.png)

页面只有三栏：左栏是命令列表，绘图命令在前，文件读写与格式转换在后，每条下面缀着一句用途说明；中栏是输入文件与结果；右栏是当前命令的参数表单。点左栏的任意一条，页面就整体切换成那条命令，地址也随之变成 `?command=xxx` 的形式，刷新、收藏或者从历史记录里回来，看到的都还是同一个命令。和命令行一样，页面加载时不读文件、不出图，顺序始终是先选命令，再选文件，填好参数，最后点右栏顶端的 Draw。

![图 2：三栏工作台](images/02-workbench.png)

文件区一行一条路径，给出路径的办法有三种：点行尾的文件夹按钮，从系统的选择框里挑；把文件从文件管理器里拖进卡片；或者干脆把绝对路径粘贴进输入框。多文件命令的每一行都标着角色，比如 `xpm_diff` 的第一行是 minuend，第二行是 subtrahend，行序有讲究；拖进去的文件，浏览器若给了本地路径就直接采用，若只给了文件内容，则先复制一份到运行目录的 `uploads` 下再引用，原文件自始至终不会被改动。

![图 3：路径行与行尾的选择按钮](images/03-path-row.png)

文件一选定，页面就去读它的表头，把认得出的信息填进表单：以 `gyrate.xvg` 为例，标题 `Radius of gyration (total and around axes)`、横轴 `Time (ps)`、纵轴 `Rg (nm)`，以及四条曲线各自的图例 `Rg`、`Rg_X`、`Rg_Y`、`Rg_Z`，都会自动落到对应的输入框里，点 Draw 出来的就是标注齐全的图。这些自动填进去的值随时可以改，改过之后重新选文件，表头里的原文也不会把它们盖回去；至于 cpptraj 的 dat、Grace 的 agr 这类本来就没有规范标题的文件，相应字段保持空白，等着使用者自己写。要是图画完又回头动了参数或样式，结果卡上会浮出一句 `Settings changed — Draw again`，提醒眼前这张图与表单里的设置已经不是一回事。

![图 4：标题与坐标轴标签自动填充](images/04-autofill.png)

带 `-c` 的命令，文件选好之后表单上方会多出一块 Columns 面板：它按文件分组，把列名连同序号一条条列出来，勾上哪几列，`-c` 的清单就是哪几列，同一次运行里生成的图与 CSV 用的也是同一份选择，不必在几个地方各填一遍。像 `xvg_show` 这类按文件自身的列直接作图的命令没有这块面板，因为它的列在文件里本来就是定好的。

![图 5：列选择面板](images/05-columns.png)

右栏的每个字段，左边是它在命令行里的短选项，右边是参数名；常用的直接摊开，冷门的收进 Advanced 折叠区，三十多个参数也不会挤成一团。把指针停在参数名上，会弹出一张说明卡片。

![图 6：参数说明卡片](images/06-param-tip.png)

输出有两种，Static 由 matplotlib 出静态图，Interactive 由 plotly 出可以操作的交互图，格式则由 Format 下拉框选。点下 Draw，命令在子进程里真正跑起来。

![图 7：出图结果](images/07-result.png)

选 Interactive，得到的是一张能缩放、能平移、能把指针停在点上读数、能点图例开关曲线的图。图的下面另有一条短横条，按住它上下拖动，整张图的高度随之改变。

![图 8：交互图与高度调节条](images/08-plotly.png)

绘图的样子也可以整套地改。Plot style 标签页里摆了四十一个常用的 rc 参数，按 Figure & output、Font & text、Axes & ticks、Lines & grid、Legend、Image & color 分成六组；不想逐条调，就从 DIT、colorblind、ieee、nature、science 几个预设里挑一个，改动其中任何一项，预设自动变成 custom。这份样式表属于整个会话，同一服务下开几个标签页共享的都是它。

![图 9：样式面板](images/09-style.png)

结果区下方列着这一次运行写出的文件，图、样式表、运行日志都在其中，点文件名即可下载；再往下，是这一次真正执行的 `dit` 命令，连同所有参数一字不差，复制回终端就是刚才那条命令；最底下是 Recent，本次会话里跑过的几次运算都排在那里，点一下就能切回去看。

![图 10：结果、文件与历史](images/10-history.png)

![图 15：自包含 HTML 离线打开](images/15-html-offline.png)


## 2. 终端看图

终端里直接看图，靠的是 `-eg term` 这个引擎：图画好之后不落盘，直接借终端自己的图形协议贴进终端窗口。

```bash
dit xvg_show -f rmsd.xvg -eg term
```

接得住这张图的终端有三类：Kitty 系（Kitty、WezTerm、Ghostty）、iTerm2 系（iTerm2、Warp）以及 Sixel（Windows Terminal 1.22+、foot、mlterm 等）。DIT 从终端自身的标识认出它属于哪一类，不必额外设置环境变量；各家的细节，中文文档里有专门的一章[2]。

![图 11：终端里的内联图](images/11-term-inline.png)

既想留一份文件、又想当场看一眼，`-o` 与 `-ns` 这两个开关就可以搭着用：

| 写法 | 结果 |
|---|---|
| `-eg term` | 显示，不保存 |
| `-eg term -o figure.png` | 先保存，再显示 |
| `-eg term -ns` | 不显示 |
| `-eg term -ns -o figure.png` | 只保存 |

终端不属于上面三类、也认不出任何图形协议时，DIT 不硬画，只丢下一句明确的报错：

```
terminal graphics protocol not detected; use -eg matplotlib/plotly/plotext/gnuplot or -o to save a file
```

见到这句话，换 `-eg matplotlib`，或者补一个 `-o` 把图存成文件，路就通了。

还有两点要交代：iTerm2 和 Warp 的支持是按协议规范实现、并做过协议级测试的，尚未在真机上验证；Windows Terminal 目前只做了基本的光标处理[3]。

当然，要在终端直接显示图片，还会受到tmux等工具的影响。所以，plotext引擎仍然保留作为终端看图的备选。


## 3. 对amber文件部分支持

0.7.0 把 DIT 能读的文件往外扩了一圈，添上 Amber 生态里常见的两种：cpptraj 的 `.dat` 与 Grace 的 `.agr`，对应三个新命令。

| 命令 | 读什么 | 画什么 |
|---|---|---|
| `dat_show` | cpptraj 多列 `.dat` | 曲线 |
| `dat_matrix` | 二维矩阵 `.dat` | 热图 |
| `agr_show` | Grace `.agr` | 一条或多条曲线 |

![图 12：`dat_show` 读多列 dat](images/12-dat-show.png)

![图 13：`dat_matrix` 读二维矩阵](images/13-dat-matrix.png)

![图 14：`agr_show` 读 Grace agr](images/14-agr.png)

用法和 xvg 那一组命令没有两样：`-c` 选列、`-l` 图例、`-x`、`-y` 轴标签、`-t` 标题，样式表与各引擎照用，Web 工作台里这三个命令的表单也与其他命令长得一样。只是 dat 与 agr 大多没有 xvg 那样规整的文件头，标题与轴标签不会自动填上，需要自己写。


## 4、给 agent 用的 skill

我相信，CLI软件天然就是AI-native的，但是DIT还缺一个指导agent使用DIT的技能。年初的时候写过一份，现优化之后随包附带。从此，不熟悉 DIT 的人也可以把分析交给 agent——人只说清楚要什么，agent 负责查参数、组命令、看日志；用户只需要对最后的出图挑挑拣拣或者指指点点就可以了。

将技能安装到工作目录只需一条命令：

```bash
dit skills install
```

skill 会被装进当前项目的 `.agents/skills/duivytools-skills/`，里面是 `SKILL.md` 与 `references/`。装好之后直接提需求即可，比如“把这四条 Rg 曲线画在一张图上，横轴换成 ns”，agent 会先去读帮助、确认真实参数，再组装命令、运行，最后把图和日志回读。

## 5、upgrade

```bash
pip install --upgrade duivytools
```

有两处与旧版不兼容，要提前知会：v0.4.8 的旧包不再随新版本打包，由它而来的 `dito` 命令一并移除；Web 的依赖并进了基础安装，不必再单装一个 `[viz]`。

版本照例发布在 PyPI[1] 与 GitHub Release[4]，中文与英文文档也都更新到了 0.7.0。

## 参考资料

[1] DuIvyTools. PyPI. https://pypi.org/project/duivytools/

[2] DuIvyTools 中文文档. Read the Docs. https://duivytools.readthedocs.io/zh_CN/latest/

[3] DuIvyTools documentation (English). Read the Docs. https://duivytools-en.readthedocs.io/en/latest/

[4] DuIvyTools v0.7.0 release. GitHub. https://github.com/CharlesHahn/DuIvyTools/releases/tag/v0.7.0

---

## Others

截止到12月，DuIvyTools已经有127篇文献的引用了，这还是在没有发表文章的情况下。非常感谢同志们的支持，也祝愿大家都做出厉害的工作！

![图 16：DuIvyTools 引用逐月累计（截至 2026-12-16，共 127 篇）](images/16-citations.png)


本次版本更新，在核心功能上并没有大的改变，主要是尝试对人和agent降低使用门槛。前面提到，我们重新定义的DuIvyTools的角色，把它从一个分析和可视化工具重新定位成“一个经过验证的、可复现、可以人类和agent共同调用的MD分析执行层”。后续的版本升级，将继续围绕这一个定位去执行，我会尽量使得任何一个agent，都能通过本工具进行可靠的MD后处理。


**DuIvyTools v0.7.0继续以GPL v3协议开源**。


欢迎各位用户和读者同志，通过github、飞书群、公众号后台等，向我提出意见和建议。感谢各位多年的支持。

![图 17：DuIvy 飞书交流群二维码](images/17-feishu-qr.png)


降温了，该吃火锅了！祝好，各位！

