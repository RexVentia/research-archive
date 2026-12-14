# 半无限 XXX 链的远场纠缠与排序反转

模型为 θ=Jt，K=n₀+Σ(I−SWAP)/2，格点从场点 d=0 计数。原稿比较均匀积态 p=1/2 与 1/4。报告源文件及所有新分析为一次独立的研究记录。

| 内容 | 路径 |
| --- | --- |
| 原稿均匀倾角的全秩定理、所有内部倾角共享纯态时刻、散射证明 | original-mixing.md |
| 单粒子与单空穴的两种数值核对 | check_mixing.py、scattering_checks.csv |
| 同一哈密顿量上的两种特殊初态、形状因子、首达时间及晚时复现 | engineered-front.md |
| 极限常数首根的区间证书、离散链有限距离的数值近似 | constant/ |
| 原稿倾角在裸边界束缚态族上的总投影大偏差速率 | tower/ |
| 同一空间窗的半线区间证书、等时连通相关界 | horizon-replicas/、challenge-ray/ |
| 局域行列式与相干的共同见证 | horizon-tilt/、challenge-bridge/kernels/ |
| 相邻磁化扇区的定量化简与小链核对 | horizon-witness/ |
| 可解例中的独立低粒子数矩阵元与振荡积分检查 | horizon-boundary/ |
| 原稿长时 MPS 源码及六组共同时刻、三角窗扫描的原始采样 | horizon-front/、common_signs.py、derived_quantities.py |

**复算。** Python 3、NumPy 2、SciPy、pandas、matplotlib 可以复现大多数表格和两幅图。运行 python check_mixing.py、python common_signs.py、python derived_quantities.py、python make_figures.py。报告源文件用 XeLaTeX 与 Noto Serif CJK SC、Latin Modern Math 字体编译。区间积分用 MPFI/MPFR/GMP，其独立指令在 constant/README.md。离散首根检查可用 g++ -O3 -std=c++17 lattice_check.cpp -o lattice_check 后运行；该检查每 .001 扫描一次 τ 再二分，对有限 d 的早期狭窄负时间窗没有严格排除。tower/tower_mass.py 用精确整数有理式与向外十进制界计算有限 N 权重，指数速率另有解析推导。独立脚本中的浮点数仅供交叉核对。

**原制备的演化数据。** horizon-front/ 下 D 表示 MPS 键维，h 表示时间步长，p50、p25 对应两种倾角。程序按五个时间单位采样一次。为并列比较，保留双倾角共同完成的整批采样，并在 d≤100 处裁剪原始 CSV 的列空间（逐格行记录）。D20、D24 的独立参数检查保留至 θ=800，其余保留至 θ=1000。样点包含占据、单格小特征值、两者导出的熵差所需不对称度，以及累计丢弃权重。累计丢弃权重本身无法充当真正半无限链上局域熵差的严格误差界。运行 horizon-front/build.sh 编译 C++ 演化；常规采样可从该目录运行 ./spin 16 0.3333333333333333 1000 0.5 5 100 out.csv。horizon-front 中的 .csv.gz 可由 pandas 直接读取。common_negative_times.csv 记录每格使六种曲线的最大值最小的共同采样时间，同一格点从未拼接不同参数的负号时刻。original_d2_windows.csv 仅使用覆盖完整窗口的数据，以线性插值与复合梯形求三角均值。

**结果的适用范围。** 原制备的连续逐格严格反转纪录沿用上一轮 d≤14。本包提供 d≤77 的非认证数值对照，以及适用于任意大 d 的严格混合定理。常数 0.159844<τ_*<0.159847 和任意晚时复现仅对 engineered-front.md 指定的一对固定制备成立。技术背景中使用的标准函数关系可查 NIST DLMF §§7.2, 7.11。
