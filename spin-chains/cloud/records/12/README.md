# 原倾角 XXX 链的远端反转与项目阶段汇总

半无限铁磁自旋 1/2 XXX 链，场在 d=0，θ=Jt。初态是两组均匀倾斜积态，p_A=1/2，p_B=1/4。G_d 是 A 减 B 的单格冯诺依曼不对称度，初始为正。

**严格距离纪录为 1–14。** 两个新增距离的见证在 (13,32) 与 (14,36.5)，加上先前 1–12 的认证，两端都连贯。时间和距离的量词见正文。浮点观察到的第 37 格和 d² 型的时间尺度不能代替无限距离证明。

## 报告与材料

- Boundary_Quench_Progress.tex 及 distance_numbers.tex、figures/ 为可编辑研究汇总。使用系统字体 Noto Serif CJK SC、Noto Sans CJK SC 和 Latin Modern Math，以 XeLaTeX 编译。
- challenge-audit/all-rays-proof.md 给出所有非零速度移动观察和固定远格在线性时间窗内的严格定理。配套的 moment-proof.md 给出所需二阶矩上界。该结论约束真实的瞬时量在长窗中的平均，不能排除短脉冲或二次尺度的负号。
- challenge-distance/ 给出 C++ 完整半线自适应传播、证明、外舍入表和无穷维残差。challenge-distance-audit/ 使用相同整数矩，以另一种保真度误差界重新判号。含两种倾角的整数表才能认证差值的符号。d=14、θ=35 的区间跨零，这是有意保留的无结论样本。
- challenge-ray/ 独立分解占据熵和混合熵，包含半无限证明、四个有限链参数组与对照。challenge-bridge/ 证明两副本相干差阈值及 d=4、6 的连续时间窗。严格的 d=6 长窗取 18…27，37 个时间节点。
- filter/ 给出负二项权重的离散算符预解式、尾界与逐格数值比较。near_resonances.md 给出独立于维数的频带误差界，允许只估计能量差为 O(d⁻²) 的带权谱和。spiral_obstruction.md 解释为什么只凭平均能量和单时电流，无法推出平方根时间律。
- challenge-ll/ 给出钉扎经典自旋的角点边值和对照数据。retry-numerics/ 保留计算所需的原始浮点曲线和演化、作图程序。六套参数提供有限尺度敏感性比较。
- challenge-exact/ 研究远格对淬火响应的空间阶和实时间相位，比较的是 G_d 与初始正水平 G_d(0)，不得将其穿越初始值算作 QME 排序反转。
- earlier/ 保存原稿的计算补充、前期的三方向延拓和固定倾角研究包。这三项是先前的证明和数据快照，可各自独立解压。

## 快速核查

需要 Python 3.10+、NumPy、SciPy、pandas、Matplotlib。始终启用断言。详细全长重新传播方法在 challenge-distance/README.md。

~~~sh
sha256sum -c SHA256SUMS
(cd challenge-distance && python verify.py && python check_results.py)
python challenge-distance-audit/check_moments.py
python challenge-bridge/certify_time_window.py
python challenge-bridge/certify_scaled_window.py
python challenge-ray/continuous_witness.py
python challenge-exact/check_precursor.py
python filter/check_filters.py
OPENBLAS_NUM_THREADS=1 python filter/check_band.py
python figures/figures.py
~~~

对“小于阈值”的浮点图区和“有理数区间严格小于零”的符号见证，附件分别保留了各自的数据。求解所有距离的问题还缺对两副本相干差在 d→∞ 时的一致下界或另一种直接的实时间动力学证据。

最新窄频带估计采用固定傅里叶频带的余弦窗。其总误差中，平滑一项为 π²/(8Λ²)，只需保留双副本能量差 |E_a−E_b|≤16Λ/d² 的项。challenge-audit/extended-disturbance.md 还证明：任意时间尺度上，若每个远端长窗内均有正比例反转，那么这些格点附近的两组平均缺陷总量不能一致有界。

challenge-distance/replay/ 保存以硬化后的源代码重新编译、分别运行两种倾角全部 146 步所得的记录。两套整数矩、残差日志以及最终区间逐字节与首轮相同。另一种单格保真度后处理使用同一批整数矩。
