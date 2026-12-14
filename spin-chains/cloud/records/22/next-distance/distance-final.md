# 原倾角的有限距离反转证书

高键维两条轨迹统一采用长度 102、每单位无量纲时间 86 步，两个输入分别取最大键维 58 和 48。距离 $d$ 按边界场所在格为 0 计。双方半整数观测节点为 $\theta=1/2,1,\ldots,88$，另知 $\theta=0$ 所有格点的熵差为 $h(1/2)-h(1/4)>0$。

- front_summary.csv 对 $d=20,\ldots,27$ 逐个列出 176 个时刻中首个上界为负的节点和上界最小的节点，以及相应全包络。列中空白表示这些受检节点均未给出严格负号。该表使用精确守恒荷主项界及整数熵向外计算，每个输入的保真度球按 72 条细分。这里的最早性只对该扫描方式和这些节点成立。
- independent_checks.csv 对通过的格点同时输出不调用新守恒荷的 energy 界和完全沿用上一轮的 prior 时间分裂界。表内也保留跨零的独立复核结果。复核采用 120 条细分。
- common20_21.csv 等记录这些格点在整个闭时间窗共同为负的各自区间。对中心点以外的真实演化，整体误差半径额外增加 $|\delta|\sqrt{p(1-p)}$。时间窗中取的是同一原制备，不更改场强和倾角。
- 两个 nodes_charge_*.csv 是覆盖所有节点的完整向外区间。基础矩阵积态原始轨迹由 run_2_102_86_58.csv 和 run_1_102_86_48.csv 提供，后者保存较小倾角。原始列 u 表示相干的绝对值，并非相干模平方。

复算所有半整数时刻与末表的命令为

~~~sh
OPENBLAS_NUM_THREADS=1 python next-distance/front_grid.py 0.5 77 charge
OPENBLAS_NUM_THREADS=1 python next-distance/front_grid.py 77.5 88 charge
OPENBLAS_NUM_THREADS=1 python next-distance/front_summary.py 88
~~~

给定一个节点可用 tables.py 快速复核，例如

~~~sh
OPENBLAS_NUM_THREADS=1 python next-distance/tables.py Anew Bnew 83 83 22 22 energy 120
~~~

各模式使用同一半线边界尾界，时间分裂方式依次在 README.md、conserved-charge.md 和上一轮 shortpaper-d15/README.md 中证明。技术误差按逐门重构、保留子空间和等距性在标准二进制浮点舍入模型下核算，最终熵、开方、对数与决定符号的区间以整数或有理数向外计算。

主表将角向细分固定为 72 条，便于全格点统一比较。单独将 $d=22,\theta=82.5$ 加细到 4800 条，得到 $[-0.07434350,-0.00000212]$ nat。故这一格的已知反转时刻上界还可收紧至 82.5。独立细分见 next-time/fine_nodes.csv。
