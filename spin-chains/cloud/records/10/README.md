# 固定倾角 XXX 边界淬火 | 证明、证书与原始数据

与同名中文研究笔记配套。半无限链的边界有强度一的纵场，交换项为半个恒等算符减半个交换算符，时间单位为 θ=Jt。距离 d 从边界场点 0 起计。两组均为原稿的全链均匀倾斜产品态，p_A=1/2、p_B=1/4。G 是两组单点冯诺依曼纠缠不对称度之差，单位 nat，所有格点初值为正。

| 目录 | 可核验的结果 |
| --- | --- |
| fixed_sites | 18 个严格有理区间。边界场点至少 5 次变号，近邻至少 13 次。原始全空间残差进入每一行的误差。|
| period | 任意起点、任一长度 2π 的时间窗内，平均交换能的定量下界。|
| spectral | 虚时间与对称简单排斥过程的等价、微观上下界及低能谱边。端点任意正时间严格低于初始不对称度的证明见中文主文第 1 节。|
| moment | 交换能控制缺陷分布的二阶矩、远场反转格点的计数界，以及用低阶矩独立证明任意场周期平均能量亏损。|
| windows | 时间窗内相干模方、两点相关与瞬时不对称度接近初值的时间比例；包含半线及双向链的解析推导。|
| numerics | 260 格有限开链的矩阵乘积态模拟及敏感性比较。可直接读取逐格、逐时的 best_gap.csv.gz，无需重算。|
| figures | 正文插图、固定格点符号图的生成脚本。远场图生成脚本在 numerics。|

## 快速核查

需要 Python 3.10+，以及 NumPy、SciPy、pandas、matplotlib。程序中的断言参与核验，请使用默认启用断言的 Python。以下命令在解压目录运行。

~~~sh
python fixed_sites/verify_signs.py
python moment/verify_gap.py
python period/field_period.py
python spectral/check_ssep.py
python windows/check_moments.py
python figures/fixed_signs.py
~~~

固定格点的完整证书可用 `OPENBLAS_NUM_THREADS=1 python fixed_sites/run.py` 从头重算，完成后运行 `python fixed_sites/verify_signs.py`。此项需生成 1,472,221 个保留配置及外层配置，占用内存和时间显著多于快速核查。近邻最窄负值区间是 θ=15 的 [-0.00008631,-0.00008617] nat。程序把状态空间截断、整数网格和时间多项式余项一起计入误差。各取样点的误差不同，符号验证结合各自区间。时间零的正号由二元熵解析计算。

远处的图和表基于浮点模拟。完整重算命令、对照设置与开链末端误差说明见 numerics/README.md。步长和键维的敏感性提供对照，其差值不构成严格的误差条。个别固定格点在更晚时刻的读数尤其小。论文材料中的结论限于正时间非回归、有限时间变号下界、窗口均值和远场计数；任意远格点依次反转、任一固定格点的无穷时瞬时排序仍待证明。

使用 XeLaTeX 和 Noto Serif CJK SC、Latin Modern Math 字体编译 Fixed_Tilt_XXX.tex。SHA256SUMS 包含其余文件的 SHA-256 摘要，可在解压目录运行 `sha256sum -c SHA256SUMS`。
