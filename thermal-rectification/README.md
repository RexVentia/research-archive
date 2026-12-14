# 双段热整流器的性能界与长度容差设计

[论文 PDF](热整流器性能界与长度容差设计.pdf) · [正文](manuscript.md) · [LaTeX 源码](manuscript.tex) · [计算结果](results/)

归档复核使用 Python 3.13.3、NumPy 2.4.4 和 SciPy 1.17.1。运行 `review_checks.py` 和不带绘图参数的 `study.py` 均通过。五张数值表逐项一致。两种铜硅插值的可行整流比和上界保留 12 位小数均一致，搜索得到的可行长度比差值小于 0.0000005，函数求值次数及空间收敛表的部分末位有差异。下方保留原稿的环境要求，结果目录保留原始数值。

本包可重算论文中的六幅图、四张表和独立验证结果。正文第 1、2.2 与 7 节的文献对照见 literature_audit.md。第 5、6 版的审稿回复、逐条题录和核算入口分别为 review_response.md、references_checked.md 和 review_checks.py。正向指 A 接热端，整流比为正向热流密度大小除以反向热流密度大小。安装依赖后，可离线运行全部计算。

## 运行

使用 Python 3.12。在解压后的目录中运行以下命令。

~~~bash
python -m pip install -r requirements.txt
python study.py --out results --figures
python review_checks.py
~~~

省略 --figures 可只重算数值。图形以 Matplotlib 绘制，识别到中文字体后使用中文标注。本版在安装 Inkscape 的环境中，用其把轮廓化的 SVG 转为矢量 PDF。未安装 Inkscape 时将使用 Matplotlib 的 PDF 输出。字体及转换器版本会影响图形文件的字节内容。

## 编译排版稿

包内的 manuscript.tex 与六个插图 PDF 可直接编译，使用 TeX Live 的 XeLaTeX，需可识别 Noto Serif CJK SC、Noto Sans CJK SC、Latin Modern Roman 和 Latin Modern Math。TeX Live 常用宏包包括 fontspec、unicode-math、amsmath、graphicx、booktabs、array、geometry、fancyhdr、hyperref 和 needspace。从本文档所在目录运行两次，以生成正文与书签。

~~~bash
xelatex -interaction=nonstopmode -halt-on-error manuscript.tex
xelatex -interaction=nonstopmode -halt-on-error manuscript.tex
~~~

内容母稿为 manuscript.md。修改母稿后可运行 python build_tex.py 重新生成 TeX，随后按上面两步编译。本版转换使用 Pandoc 3.1.11.1。公式排版与 PDF 中可复制的线性表示由同一表达式生成。

## 输入与输出

| 文件 | 内容 |
|---|---|
| manuscript.md、manuscript.tex、build_tex.py | 内容源稿、可直接编译的排版源稿及两者的转换程序 |
| review_response.md、references_checked.md、literature_audit.md | 审稿意见回复、逐条出版题录和优先权核查记录 |
| review_checks.py | 用分数逐段核对七个温度节点、界温和双向热流，另查附录导数界、波形峰值和物性排序阈值 |
| silicon.csv | 高纯硅在 4—300 K 的 35 个表格节点。单位 W/(cm·K)，读取后乘 100 |
| rectifier.py | 物性函数、热导率积分法、连续曲线全域上界搜索和独立的空间有限体积迭代 |
| exact_table.py | 任意正分段常值材料的有理数枚举、尖锐界构造和两组随机检验 |
| independent_audit.py | 直接求解逐温段热流平衡，独立核对双高度平台和匹配处已有整流的四次反例。仅使用 Python 标准库 |
| geometry_audit.py | 从 Lv 2026 年预印本式 (21) 逐段求解 C/A 两段的界温和热流，以精确分数检验严格局部峰反例，并用两条物性以及一段恒定物性的独立求积比对 |
| robust_lengths.py | 独立选择两材料的变化幅度，计算最优曲线、目标长度窗口、可用标称设计和等值端点割线。含逐段求解有量纲热流的核验 |
| results/general_interval_designs.csv | 22 对幅值、198 个区间的最优恒值及所在分支的完整可行范围。若目标为 1 且使用全域恒定设计，两端留空 |
| results/secant_design_example.csv | 图 3 中目标为 5/4 的设计，全温区七个节点处的两材料累积积分。相邻节点的割线斜率给出归一化热导率 |
| study.py、figures.py | 执行全部测试、汇总数据、生成插图 |
| results/profiles.csv | 正弦、三次、光滑饱和、方波、同高平台及双高度平台六种设计在四个几何处的整流比 |
| results/exact_plateaus.csv | 15 个有理参数组合的整流比上限、两个平台高度及各组独立检查的长度数。R_exact 为全区间精确恒定的整流比 |
| results/copper_silicon.csv | 两种插值的匹配值、最优可行值与上界、界温、搜索次数及标称误差阈值 |
| results/spatial_convergence.csv | 八种工况，每种四级空间网格，给出热流比和两种界温的误差 |
| results/rational_bin_optima.csv | 四种温区分辨率下的铜硅分段常值近似，含长度比与最优值的精确分数 |
| results/checks.json | 随机种子、已执行的断言统计、极限构造与独立积分检查 |
| results/ 中六组 PDF、SVG、320 dpi PNG | 论文图 1 至图 6 依次为 fig1_counterexample、fig_sharp_bounds、fig_general_lengths、fig2_design、fig3_copper_silicon、fig4_local_global |

## 从材料幅值或加工目标复算

对正的分段常值、理想接触材料，在各自的全温区平均值下归一化，两半温区的导热积分各占一半。代码中的 rho 为实际长度比除以 K_A/K_B。下例为论文第 5.2 节，可直接在解压后的目录中运行。

~~~python
from fractions import Fraction as F
from robust_lengths import nominal_interval, optimal_constant, physical_transport, right_window

alpha, beta = F(1, 5), F(3, 5)
window = right_window(alpha, beta, F(5, 4))
print(window)                            # 29/17 到 19/2
print(nominal_interval(window, F(2, 5))) # 两段各可偏差 40% 时的标称范围
value, nodes, band = optimal_constant(alpha, beta, *window)
p, q, forward, reverse = physical_transport(nodes, F(3))
assert (forward, reverse) == (F(53, 192), F(53, 240))
assert forward / reverse == value == F(5, 4)
~~~

三比一浮点构造另对完全位于峰值两侧的四个区间及两个单点区间作逐点热流平衡检验。用 optimal_constant 可指定全正数域上的任意有限闭区间。单独运行 python robust_lengths.py 可复核例子的节点和全部有理数检验。right_window 针对匹配点右侧且目标高于 1 的情形，左侧可交换两幅值后取倒数。两段独立误差的换算见第 5.2 节式 (13)。

## 核对数字

- 正弦设计在匹配处为 1，在长度比 3 处精确等于 3/2。三次波形在同一长度比为 37/23。
- 波形约束取 c = π/10。光滑饱和参数为 8。在长度比区间 [2.7, 3.3] 中，方波的最低整流比约 1.820937。双高度平台在整个区间恰好保持同一最优值。同高平台的恒值约 1.783639。
- 每段各有 ±10% 独立偏差、标称长度比 3 时，实际长度比区间为 [27/11, 11/3]。重新设计后的最优保证值约 1.735017。若要保持上一条的保证值，固定标称比 3 时各段可偏差约 ±5.26%，把标称比改为 3.00881 时约为 ±5.41%。
- 取消“匹配处完全不整流”的设定后，另一个光滑反例在匹配处有 R 约为 1.19554505，在 r = 3 精确达到 11/9。checks.json 保存夹住匹配整流比的两个有理数。
- 锐界的四温区正物性构造在特定有理输入下精确得到 33/17。随机数表用于检出实现错误，任意输入的结果由论文中的证明支持。
- 铜硅的标称可行结果约为 r = 4.10283、R = 1.08973205（PCHIP），以及 r = 4.31654、R = 1.08757831（线性）。两者的全域数值上界与可行值相差均小于 0.00002。这里约束的是最佳值的数值误差，长度位置可以更敏感。
- 铜硅文件中的两个 95% 数值，是峰顶两侧达到已找到峰值增幅 R−1 的 95% 时的交点。误差阈值针对两个固定的标称几何。空间误差表中的界温，材料算例的单位为 K，构造曲线使用 0—1 的归一化温度。

- Lv 表按 C 接热端，得到 R(1) = 1、R(5/2) = 9/7。材料表和原研究的几何目标见 literature_audit.md。
- 附录 B 的光滑构造在 [2/3, 3/2] 内只在 r = 1 取到区间最大值 33/31。全局峰值 17/15 在 r = 3 取到。一段热导率恒定的等效材料保留两方向热流。直接运行 python geometry_audit.py 可独立输出分数和数值检验。

## 物性出处

1. NIST，OFHC 铜（RRR 300）原始拟合，铜函数直接写入 rectifier.py。该栏 1% 为拟合相对数据的误差。[NIST 铜物性页](https://trc.nist.gov/cryogenics/materials/OFHC%20Copper/OFHC_Copper_rev1.htm)
2. Ho C. Y., Powell R. W., Liley P. E. Thermal Conductivity of the Elements (1972)，高纯硅条目，印刷页 395，PDF 第 117 页。35 个节点覆盖 4—300 K，300 K 以下列为典型值。PCHIP 与线性插值使用同一张表。图 5 使用两条标称曲线，铜硅组合没有对应的样件测量。[原始汇编 PDF](https://srd.nist.gov/jpcrdreprint/1.3253100.pdf)

模型取接触温差为零，只考虑一维、稳态、可逆的局部傅里叶导热。连续搜索在双精度下计算解析不等式，未实现向外舍入。有理数算法的精确结果适用于所输入的分段常值模型。

第 6 版在 manuscript.md 第 3 节写出光滑物性的面积构造。与排版稿对应的无图 UTF-8 校对文本另随稿提供，保留所有公式源文、图注与表格。

第 7 版将图例置于数据区域之外，生成各图前检查可见刻度、图例、标题与轴标签的边界。第 6.1 节及第 7 节的成对方程均以完整公式陈列。
