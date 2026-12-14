# 星形传递约简上弱约束子集和的复杂性分界

符号校定稿，2026 年 11 月 26 日。正文从一般串并联有向图的恰满问题出发，分别证明近似算法及其困难性边界，再推广到成段前驱。所有主比值均以收益等于重量为前提。

## 阅读与编辑

| 文件 | 内容 |
|---|---|
| 弱约束子集和的复杂性分界.pdf | 中文完整符号校定稿。第 1–2 节给出模型、原文问题与两种和三种重量的分界。第 3–4 节给出近似算法和匹配归约。第 5 节处理区间与二部输入图，第 6 节说明贡献和未决问题。附录 A–C 收录等和交换、平面分层、逻辑编译、计数与验证。 |
| manuscript.html | 同一中文稿的离线网页，含目录、可缩放的数学公式、矢量图及文献索引。在支持 MathML 的现代浏览器中直接打开。勾选页首开关即可逐式显示和复制 LaTeX，无须联网或运行脚本。 |
| manuscript-copy.txt | UTF-8 全文。公式保留 LaTeX，表格每行按列分开，可供全文检索或文本解析。 |
| 符号校查记录.txt | 32 个重点文本片段的逐项清单、提取方式及表格页码。 |
| 修订对照.md | 本轮审稿意见与具体修改的位置、核对范围。 |
| Rank_Thresholds.pdf | 英文主结果稿，完整证明恰满分界、两列近似阈值、二部输入图、区间及逻辑编译推论。中文附录还保留了其他延伸。 |
| SSGW_zh.tex、Rank_Thresholds.tex | 两稿的可编辑 LaTeX 源文件。 |
| branch-bounds.pdf、draw_figure.py | 分支交点的矢量原图及重绘程序。编译论文时可直接使用随附的图，无须重绘。 |
| build_reading_copy.py | 从中文 LaTeX 稿和交叉引用文件重建网页及 UTF-8 全文，需 Pandoc、Poppler（pdftocairo）及 Python lxml。 |
| verified-results.txt | 各程序本次实际运行的标准输出。 |

从本目录编译，中文使用带 XeLaTeX 的 TeX Live，安装 Noto Serif CJK SC、Noto Sans CJK SC、Liberation Serif 、DejaVu Sans 和 DejaVu Serif 字体。英文使用 pdfLaTeX。

~~~sh
latexmk -xelatex SSGW_zh.tex
latexmk -pdf Rank_Thresholds.tex
python3 build_reading_copy.py
~~~

## 验证

验证程序需要 Python 3.10 或更高版本，仅使用标准库。保留全部脚本在同一目录。重绘图 1 才需要 Matplotlib。

~~~sh
python3 verify_rank_thresholds.py
python3 verify_rank_reductions.py
python3 verify_ordered_inputs.py
~~~

一次运行全部十三个程序可使用下列命令。

~~~sh
for script in verify_*.py
do
    python3 "$script" || exit 1
done
~~~

| 程序 | 对应问题 |
|---|---|
| verify_ssgw.py | 第 2 节的两种重量配额、直接前驱枚举与基本恰满构造。 |
| verify_extension.py | 三种恰满编码、整张重量谱、轻中心、单前驱、单位重量计数和取补关系。 |
| verify_rank_thresholds.py | 第 3–5 节的两种重量约定、轻输出可有任意多前驱、少量超重例外、二部图最小割与算法紧例。参数 rank=None 调用正文无秩证明中的算法，另有 700 次对应的比较。 |
| verify_rank_reductions.py | 第 4 节的两条最优值等式、完全二部子图双射、加权覆盖与二分图最小割。 |
| verify_ordered_inputs.py | 第 5 节的单段与多段结果。含有理线性规划证书、确定性取整、独立成本和收益、圆周切开及单输入恰满归约。 |
| verify_three_quarters.py | 附录 A 的无秩三分支算法、独立集构造及其实际集合。 |
| verify_overweight.py | 附录 A 的线性时间二分之一近似与超重输出。 |
| verify_core.py | 附录 A 的等和交换、含环图重量谱及零内部点的两连续重量构造。 |
| verify_treewidth.py | 附录 B 的逐袋精确与近似动态规划。 |
| verify_planar.py | 附录 B 的平面输入分层、已删前驱见证、按重量修剪与网格实例。 |
| verify_planar_profits.py | 附录 B 的独立收益舍入、闭包筛查、真实成本与回溯。 |
| verify_source_paths.py | 附录 B 的平面 DAG 源点路径、整层删除与有界层带实例。 |
| verify_compiled_horn.py | 附录 B 的规则超图、含环闭包和电路动态规划。 |

脚本用小例直接枚举、固定种子的抽样及整数或有理数证书检验定理中的计算。多项式时间的一般线性规划、树宽分解与 β 无环编译界分别引用论文所列的既有定理。计算核对未重新构建所引复杂性论文的完整证明。
