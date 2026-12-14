# 局域对称性恢复的三个延拓与晚时判据

这份工作包与《边界淬火后局域对称性恢复的首次交叉与晚时排序》的现稿相互独立。中文研究笔记的可编辑入口是 Spin_Chain_Extensions.tex。所有时间归一化、初态与观测块均在各自的证明中给出，尤其注意两种 XXX 协议的区别。

| 目录 | 复核内容 |
| --- | --- |
| pair/ | 有限激发数跨模型判据、各向同性 XXX 双磁振子、严格的早期符号与晚时系数。criterion.md 为推导，certify_signs.py 重算无限链有限时间证书。 |
| crossover/ | XX 链联合极限的参数驻相证明、三格波包的精确递推、可用正弦谱对角化的其他色散。 |
| laguerre/ | 联合极限的独立贝塞尔—拉盖尔推导，复系数和单端消失的独立镜像核检查，以及退化四次带边对照。 |
| renyi/ | 改变 Rényi 阶数的根数和近一阶阈值分类。count_roots.py 是整个区间的整数根数证书，reentrant_certificate.py 是三个点的简短独立符号证书。三能级推广和浮点检查列在 RESULTS.md 后部。 |
| field/ | 原半无限 XXX 纵场协议从第 9 至第 12 个距离的严格证书、计算方法、有限链数值对照和误差范围。具体运行命令见该目录的 README。 |
| average/ | 原均匀倾斜制备的场点时间窗定理、零容量推广、束缚态反例及单独标记的低密度联合窗口。 |
| bond/ | 单激发 XX 端键上的两个局域束缚态。end_link.py 复核 PDF 末页例子的谱权和两条晚时包络。 |
| figures/ | 中文笔记中的矢量图及其生成程序。 |

## 快速复算

使用 Python 3.12、NumPy、SciPy、mpmath 和 Matplotlib。以下命令从本包根目录运行。Python 的断言为各计算提供误差与整数范围检查，运行时应保持启用。

~~~sh
python renyi/count_roots.py
python renyi/reentrant_certificate.py
python pair/certify_signs.py
python bond/end_link.py
python crossover/check_joint.py
python figures/summary_plot.py
~~~

数值演化、渐近精确公式与符号证书是三种不同的证据。pair/sign_certificate.csv、renyi/root_count_certificate.csv、field/halfline_d12.csv 对应笔记主张的有限时或有限区间的严格符号；pair/numerical_check.csv、pair/gap_two_site.csv 和有限链 TEBD 数据用作独立的数值对照。θ=96 等有限时刻的双磁振子熵差还没有准确逼近领先渐近项，渐近系数来自谱分解的证明。field/halfline_d12.csv 同时列出所有新增距离，较低截断的数据可用来交叉核对。原倾斜积态的任意远距离反转和固定位置的瞬时晚时排序仍没有定论。

如需重新排印，安装 XeLaTeX、Noto Serif CJK SC、Noto Sans CJK SC 和 Latin Modern Math，在此目录运行两次 xelatex Spin_Chain_Extensions.tex。SHA256SUMS.txt 对应原始打包时的文件。
