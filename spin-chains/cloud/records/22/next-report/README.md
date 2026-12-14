# 原倾角 XXX 边界淬火的空间首达与固定格点晚时排序

阅读顺序：

1. Arrival_and_Order.pdf（单独提供）给出结论与图。next-report/ballistic-density.md 为主定理的完整证明。next-transport/critical-strip.md 给出临界速度附近的定量异常计数；occupation-measure.md 也给出先在齐次全线证明一致的时间均值弥散、再回到原半线的做法。old-cert/challenge-audit 中的两个文件是原项目的二阶矩与联合谱坐标核对。
2. next-shell/method.md 对应反转区间。tight_tube.csv 的 577 个闭子区间覆盖 247/16 至 103/2，无时间间隙。每行的 first…last 涵盖该时间单元中可能满足条件的全部格点。m_lo 是其中最弱的一格的向下舍入界。θ=50 的原聚合判据 L 用保留协方差的办法另行认证，无须把相邻格点的误差当成独立抽样。next-shell 中的有限张量快照供逐对矩阵元复算。
3. next-distance 中含逐门残差、步进误差与独立可复算的逐格符号。A/B 轨迹允许采用不同数值参数，但同一行始终比较相同物理时间、相同格点的原倾角。shortpaper-d15 中列出依赖的较早记录和浮点误差模型。时间与能量关系可查 next-distance/README.md、conserved-charge.md；守恒荷的存在已有文献，本次将其用于控制时间演化分裂的误差。
4. next-late/all-exact-ties.md 是真正熵差的精确零点计数证明。imaginary-time-local-mixedness.md、pointwise-inner-cone.md 给出单格真实混合度在典型时刻和孤立时刻的不同下限。next-other/shell-correlations.md 说明正见证量如何迫使相关长度增长，含实模型中简单近邻外推的反例。next-infinite/short-time-pair-npt.md 给出无后选双格纠缠的短时式与首项边界贡献，pair-npt-checks.csv 是 36 对格点的整数检验。所有材料均为研究推导，固定格点的最终符号、原倾角在每个远格最终反转以及扩散标度均待证明。

## 复算

在解压目录运行，Python 3.11+，含 NumPy、SciPy、SymPy、Matplotlib。建议 OPENBLAS_NUM_THREADS=1 与 OMP_NUM_THREADS=1。保留两级目录结构。完整张量演化所需时间长于重放已保存的证书。以下命令不访问网络。

    python next-shell/tight_tube.py
    python next-shell/verify_refined.py --coarse
    python next-infinite/verify_pair_npt.py
    python next-other/pair_check.py
    python next-report/plot_tube.py

数据包包含复算所需的观测表与主轨迹以及短时间快照。PDF 中所有边界、符号和速率约定都以距端点为零和 θ=Jt 为准。文件 SHA256 在 SHA256SUMS 中给出。

附加的尺度比较见 next-report/scale-transfer.md。certified-transfer.py 的三次有限尺度转移使用有理数证书，dyadic-check.py 的两个更大尺度为普通数值。二者的原始数据与代码分别保留。

真正的首次反转须排除更早的跌破。next-time/first_brackets.csv 给出逐格左右界，左界前每个实时间已判正，右界来自严格负号节点。详见 next-time/README.md。

局部排序的变号下界可用 python next-time/recross.py 独立复算。在 0≤θ≤51 这段闭区间，d=0 和 d=1 分别至少真实变号 10 和 16 次。

在 next-time/first_brackets.csv 中，空白右端表示在此次检查的范围内尚无严格负号见证。选用高精附加节点时，第 22 格 θ=82.5 的上端只低于零 0.00000212 nat；保守的替代见证 θ=83 仍保留。第 23 格及以后是否曾经反转不由一张含零的区间表决定。

θ=88 的高键维原始轨迹和 176 个半时间节点的终表均已完整归档，见 next-distance/front_summary.csv。固定 72 条剖分的表另有每格的最强节点，下一层次精化的 82.5 节点见 next-time/fine_nodes.csv。三格共同连续时间窗见 next-distance/common20_22.csv。
