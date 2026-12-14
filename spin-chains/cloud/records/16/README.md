# 原两倾角 XXX 链的排序前沿与纠缠尾

原制备为 p_A=1/2 和 p_B=1/4 的均匀积态，场在格点 0，时间单位 θ=Jt，熵取自然对数。

| 要核对的问题 | 入口 |
| --- | --- |
| 整个时间窗内负号区、全部外部正号和第 9 格反复交叉 | entropy/README.md、entropy/outer_positive.csv、entropy/recross.csv |
| 最远负号格点和第 9 格恰有三个简单零点 | frontier.py、outermost.csv、entropy/unique_roots.py、root_times.py、crossing_times.csv |
| 固定时间、任意空间二分及局域化纠缠 | purity/collision.md |
| 随观测距离一同增长的时间与实际单格熵 | front-tail.md、check_joint.py、joint-check.csv |
| 原两态的有限距离环境区分度及远射线的三个标量 | far/README.md、far/certified_environment.csv、far/first_peak_belt.csv |
| 数值逐格共同见证至第 87 格 | final_grid.py、grid-to-1000.csv |
| 新半线传播验证及对应的有理数检查 | pade/README.md、pade/check_step.py |
| 第 15 格尚欠的误差、改进的连续性常数 | distance/distance-audit.md |
| 端点纯化的动力学刚性及长窗低频功率约束 | late/boundary-observability.md、late/boundary-power.md |
| 附带结论 | criterion/average.md 给出一个统计量保证平均反转的最优阈值。criterion/budget.md 给出全链信息预算。late/folding.md 给出含四自旋项的镜像编码。entropy/randomized-estimator.md 给出平均熵差的无偏估计方案。 |

**复算顺序。** 在压缩包解开的根目录，用 python restore_inputs.py 解开本包所含的两份前期资料，再运行：

~~~sh
python new-round/entropy/check_outer.py
python new-round/frontier.py
python new-round/entropy/unique_roots.py
python new-round/root_times.py
python new-round/final_grid.py
OPENBLAS_NUM_THREADS=1 python new-round/pade/check_step.py
OPENBLAS_NUM_THREADS=1 python new-round/check_joint.py
python new-round/distance/verify_lipschitz.py
~~~

断言保持开启。Python 需要 NumPy、SciPy、pandas、mpmath，重画图另需 matplotlib。所有源码都以各自脚本所在目录定位文件。生成原始微观矩、复算半无限残差及全时间插值的顺序见 entropy/README.md。报告的编辑源是 report/XXX_Sign_Front.tex，两幅图及制图脚本在同一目录，用 XeLaTeX、Noto Serif CJK SC 和 Latin Modern Math 编译。精确输入与承载误差的区间判号在代码及 CSV 中标明；MPS 参数扫描和高精度振幅对照用于检验趋势。

**结果的边界。** 目前原均匀两倾角的逐格严格反转纪录仍是 d≤14。d≤87 为七组既有模拟在共有时间范围的同号检验。真实熵前缘外的解析双侧估计适用于 θ=o(d)，整段时空反转证书覆盖 12≤θ≤20。前次报告中特殊初态的首达系数 0.159845… 不属于原制备。
