# 半无限 XXX 链的反转时间窗　复算说明

`work/theory.md` 给出解析证明，`work/method.md` 说明逐门浮点残差、半线尾界、向外舍入与窗均值判据。场点为 0，初态 A、B 的激发概率分别为 1/2、1/4，时间为 θ=Jt。`results` 里的 G_upper 或 G_hi 表示真实熵差的上界，负数即可定号。`block` 中的两个端点只包住所计算的上界，不能拿左端作真实熵差下界。

## 快速重算

在解压根目录启动 Python 3.11 或更新版本，配有 NumPy、SciPy、SymPy、mpmath。所有路径相对解压根目录，原证据输入位于 `input/prior`。建议给 BLAS 设单线程，尤其是重放张量演化。下列程序只读输入，对部分结果表覆盖写入；新的输出可通过 `XXX_RESULTS` 指向另一个已有目录。涉及桥接半径时，该结果目录应包含 `bridge_120_1.csv` 与 `bridge_120_2.csv`，或先重算这两个文件。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python work/check_identities.py
python work/explicit.py
python work/prefix26.py
python work/dense_cells.py
python work/dense_cells.py 130
python work/space_block.py
python work/local.py
python work/coherence.py
python work/overlap.py
python work/records.py
python work/windows.py 24,25,26 final --pieces 96 --new
python work/spectral_window.py final new 24,117,6 24,118,12 25,125,12 26,121,1 26,124,1 26,124,1/2 26,132,3 26,265/2,5/2
python work/spectral_window.py fine new 26,265/2,5/2 26,132,3 26,497/4,3/4 --pieces 300
```

逐格正序的原前缀输入为 `input/prior/next-certs/continuation/prefix_summary.csv` 及 `input/prior/new25-run/prefix26_final.csv`。随后 `results/prefix26.csv` 一直检查到 94。`results/named_cases.json` 指定具名闭时间窗、固定的两份轨迹，以及用于独立复算的球冠细分数。`dense26.csv` 给出 120 到 125 之间连续小格的真实熵差上界。可对每个全部为负的相连区间取其中最大上界；间隔未通过只能说明当前估计不够用。

较早移动窗的交叉核验如下。两种时间尺度均向内取整。`window_summary.csv` 对同一真实窗均值取相应独立上界中较小者。`sufficient_order` 是该份窄带充分性检验能保证的阶数，0 表示该份上界未定号。前一种有界单项表述每阶至多用 3m 个副本。新表的 sufficient_chebyshev_order 以切比雪夫阶数计，每份制备至多用 2m 个同步副本；相应观测范数可能随阶数增长。

```sh
python work/windows.py 12,14,16,18 first --pieces 28
python work/windows.py 13,15,17,19 other --pieces 28
python work/windows.py 20,21,22,23 outer --pieces 40
python work/windows.py 24,25,26 rim --pieces 32
python work/interpolate.py 12,13,14,15,16 small
python work/interpolate.py 17,18,19,21,22 middle
python work/spectral_window.py initial old 20,89,6 22,103,6 23,110,6 24,117,6 25,119,6
```

## 从原始张量起点生成轨迹

归档保留本轮所用 CSV 的完整精度，以及重放需要的初态、历史残差和证明程序。无需重跑下列耗时演化即可核验符号。若需要重新生成张量，先产生出发检查点，再做依赖该点的续算。程序参数依次是 p 的四倍、链长、每单位时间的步数、键维上限、起时和止时。

```sh
python work/refined/evolve.py 2 114 24 140 100 125
python work/refined/evolve.py 1 114 24 108 100 137
python work/refined/evolve.py 2 114 20 118 110 134
python work/refined/evolve.py 2 114 20 126 120 135
python work/refined/evolve.py 2 114 24 118 120 125 dense
python work/refined/evolve.py 1 114 24 96 120 125 dense
python work/refined/evolve.py 2 114 24 128 130 135 extend
python work/refined/evolve.py 1 114 24 96 130 135 fine130
python work/refined/evolve.py 1 114 20 100 135 134 reverse
python work/bridge120.py 2 110
python work/bridge120.py 2 100
python work/bridge120.py 1 100
```

`dense` 表示从 100 起的直接精化态在 120 的中心重启，每个时间步输出。不同硬件或线性代数后端可能给出不同张量规范和微小舍弃残差，复算时应配套使用本机生成的中心、观测与预算。若只需认证表中有限时刻，直接重放可在已用末节点之后收束。`input/prior` 收录了本轮核验依赖的前期目录，其他历史结论可参阅先前完整证据包。

## 第 27、28 格的正权平均

在 135，用同一个三格密度矩阵的边缘对第 27、28 格分别取权重 65、35，第 29 格取零。数据保存在 block_135_27_pair；用以下命令在存档矩阵上重验。末行的区间包住严格计算的**上界**。一般三格权重的复算用 final 替换 pair；only 是对第 27 格的单独对照。压缩包亦给出重新生成中心及密度矩阵所需的代码和起点。 

```sh
python work/block.py 135 27 pair replay
python work/block.py 135 27 final replay
```

第 26 格的首次反转时间定义为负值集合的下确界。严格负包络最早覆盖 11591/96；时间连续性使真实首次时间严格小于它。七格同步结果对应 rectangle.csv；表中第 27 格的正上界只说明同窗尚不能逐格定号。各程序的时间为 θ=Jt。

`work/overlap.py` 将同一时间子格上几个不同端点对给出的二次积分上包络取最小值，比较两种预设窗口；`results/overlap26.csv` 留存结果。报告的可编辑 TeX 源和图位于 `report`，可用 XeLaTeX 与 Noto Serif/Sans CJK SC 字体编译。
