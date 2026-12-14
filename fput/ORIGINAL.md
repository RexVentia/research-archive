# 一维链中的声峰衰减与边界量子姆潘巴效应

这个包包含研究笔记中的数值表、画图数据和完整计算程序。数值单位取质量、晶格间距及相应的能量尺度为 1。量子模型另取 ℏ = 1，所有熵均以 nat 表示。

## 直接查看结果

| 文件 | 内容 |
| --- | --- |
| results/summary.csv | 弹簧链每个时窗的估计与一个标准误。t0=t1 时为观测量本身，t1>t0 时为该区间的对数斜率。H 为峰顶，I 为动量关联平方和。 |
| results/runs.csv | 链长、积分步长、每批轨迹数量、种子编号、记录间隔、总时长以及各记录时刻的最大相对能量偏移。 |
| results/jackknife_metrics.csv | 删除一条独立轨迹后重算的 H、I。将同一编号的两个时间点取对数比，就能复核指数的 jackknife 误差。 |
| results/sound_profiles.csv | 论文图 1 中随声速移动的声峰剖面。 |
| results/boundary.txt | XX 链的精确阈值、交叉时间、长区块预测和独立传播复核。 |
| results/tilted.csv | XXX 链不同大小、不同倾角的格点不对称度。 |
| results/tilted_crossings.csv | p=0.50 与 0.25 的局部首次交叉，通过矩阵指数与区间内求根细化。 |
| results/sanity.txt、results/controls.txt | 独立积分器、U 统计量、配对步长和声速分散检查。 |

约 1.4 MB 的逐轨迹删一统计量可供重新计算误差。体积较大的逐轨迹空间关联数组可按下列命令重新生成。汇总表和论文图均可直接使用。

## 运行环境

计算使用 64 位 Linux、Python 3.12.14、NumPy 2.3.5、SciPy 1.17.0、Matplotlib 3.10.8 和 FontTools 4.61.1。经典链需要 C 编译器 cc。制作中文图表可安装 Noto Sans CJK SC。以下命令均在解压后的目录中运行。

```sh
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=1
python boundary.py
python figures.py
```

boundary.py 只需 NumPy 和 SciPy。figures.py 读取随包提供的数据，在 build 中生成四幅图的 SVG 和 PNG。tilted.py 可单独重新计算相互作用链，sanity.py 可独立检验经典链积分器。

## 从初态重算弹簧链

每条轨迹的种子由 [20261126, N, 轨迹编号] 唯一确定。workers 只控制并行度。普通电脑可以先用下面这条小规模命令了解流程。小规模试跑请放在单独的解压副本，以免与全量样本重复计数。

```sh
python simulate.py --sizes 2048 --duration 1024 --reps 8 --workers 2
python analyze.py
```

重现研究笔记的完整参数如下。每组运行都生成一批原始空间关联数组，并在末尾记录能量检查值。长时计算需要更高的内存和计算时间，可降低 workers。

```sh
python simulate.py --sizes 2048 4096 8192 --reps 64 --workers 6
python simulate.py --sizes 2048 4096 8192 --first 64 --reps 128 --workers 6
python simulate.py --sizes 4096 --reps 96 --dt 0.02 --workers 6
python simulate.py --sizes 8192 16384 32768 --duration 8192 --reps 96 --first 200 --workers 6
python simulate.py --sizes 32768 --duration 16384 --frame-time 32 --reps 64 --first 400 --workers 6
python simulate.py --sizes 65536 --duration 16384 --frame-time 32 --reps 48 --first 400 --workers 6
python analyze.py
python controls.py
python sanity.py
python tilted.py
python figures.py
```

## 统计量与误差

simulate.py 对周期链的零总伸长 Gibbs 分布作条件抽样。总动量取零，恢复无约束动量关联时，把准确的均匀贡献 T/N 加回。verlet.c 使用速度 Verlet 积分。观测量为平衡动量的时空自相关，每条轨迹先对空间和时间起点平均，再对独立轨迹平均。只使用 ct<0.43N、且不超过单条轨迹总记录时长一半的滞后。

峰高取双向平均、三格平滑后在 ct 附近的局部最大值。搜索区间半宽为 max(8, ceil(2.5 t^0.4)) 格。平方和 I 采用不同轨迹间的乘积估计，避免自乘的噪声底。时间窗指数为 ln[X(t0)/X(t1)] / ln(t1/t0)。论文表格的 ± 等于 1.96 倍逐轨迹删一 jackknife 标准误。重叠时窗有统计相关性。

步长配对比较复用同一批初态，不能将两组看作独立样本。所有报告的长时指数都依赖有限时间窗。弱非谐情况下另有关于声子阻尼和热流自相关的研究，有助于比较不同物理量。[Sharma et al., arXiv:2610.09936](https://arxiv.org/abs/2610.09936)

## 两套量子计算

boundary.py 对半无限 XX 链计算 x_ℓ(t)，再从二能级约化态精确计算冯诺依曼 U(1) 不对称度。单激发传播核另以 400 格点开链本征分解核对，熵公式另以 6 格点完整自旋密度矩阵和按激发数分块的退相干核对。

tilted.py 对 10、14、16 格点的 XXX 铁磁链准备全链倾斜纯态，随后仅打开最左端大小为 J 的纵场。t 的采样间隔为 0.125/J，再在检出的首次符号翻转区间内用矩阵指数重新评价并求根。距离 d=0 表示最左端。有限时间的格点交叉和无限链上的永久相对排序各有独立的证据范围。
