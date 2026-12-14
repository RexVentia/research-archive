# 固定磁化重建与原半线 XXX 链的远场排序

对应研究增补《一次固定磁化演化重建两组倾角的局域排序》。时间为 θ=Jt，场点编号为零。原制备的 p 分别为 1/2、1/4。所有熵以自然对数计。正文源文件为 paper/note.tex。

## 复算

系统需 Python、NumPy、SciPy、mpmath 与 SymPy，数值演化使用 IEEE 就近舍入。解压后在根目录执行

```sh
python replay.py
```

程序重新计算固定扇区的显式误差、读取真实演化记录求出连续时间证书、用二进制整数分块矩阵乘法收缩多体关联，并检查所有时间格的接合。延续段利用包内历史节点和本次反向轨迹的扫描残差。若要重新生成两条反向演化，包中包含原始 100 时刻的 114 格检查点，可依次执行

```sh
OPENBLAS_NUM_THREADS=1 python continuation/back100.py 2 114 24 72 98
OPENBLAS_NUM_THREADS=1 python continuation/back100.py 1 114 24 60 98
python replay.py
```

使用不同 LAPACK 实现时，重新生成的截断基与残差可能不同，应以重新计算的结果为准。

## 对照表

| 路径 | 内容 |
| --- | --- |
| continuation/sector_bounds.py，single_trajectory_signs.csv | 一个有限 Dicke 扇区，两个校准权重，面向原证书的严格符号转移。含 N=1680 的有理数端点检验 |
| continuation/sector_check.py，sector_checks.csv | 在 8、12 格开链独立稀疏演化，核对荷分解、两点相位参照与超几何误差。此表是浮点交叉核验 |
| continuation/back100.py，prefix.py，prefix_extended.csv | 第 28 格从 98 到 103.82982 的正序覆盖，63 个闭时间格 |
| continuation/block_tensor.py，shell_evidence.py，shell_audit.csv，shell_signed.csv | 133.5 时截取 18 至 28 格的共同参考态及外侧 7 格的有理包络。其他时刻的单格纯度方差诊断同列于表中 |
| continuation/inputs | 两份 133.5 时刻张量前缀、原先各格点负序见证的位置与数据索引 |
| large，original，new | 前期半线误差及数值程序、历史读数、真实制备的输运二阶矩证明、早段 0 至 589/6 的逐格覆盖 |
| precision.md，prior_precision.md | 本次张量收缩的精度余量、此前 120 时刻的同类计算细节 |

用 XeLaTeX 编译 paper/note.tex 可重新生成 PDF。字体为 Noto Serif CJK SC、Noto Sans CJK SC、Latin Modern Math。本次续稿与既有证据相接，完整前一增补及 0 至 589/6 的从头重放程序另见 XXX_Extension_Replay。

## 补充复核

- `python continuation/ward/fixed_dicke.py` 从整数 Taylor 多项式重新认证 240 格、两个固定数目制备在三个近端点的关系读出，不依赖原半线负序见证。
- `python continuation/ward/shared_dicke.py` 在一条 300 格、总激发数 120 的有限链上同时计算两个校准权重，独立包络第 1 格的关系熵差。
- `OPENBLAS_NUM_THREADS=1 python continuation/verify/shell_window.py` 重算以 133.5 为中心的整个负均值时间窗。
- `python continuation/covariance/verify_scalar.py` 检查单格标量界的全部 811 个有理矩形。目录中的 sharp_variance.md 给出熵梯度方差及连续性最优常数的完整证明。
- `continuation/analytic/signed_windows.md` 包含射线维数定理和固定边界场点的条件性结果。该目录还收有边界扭矩研究笔记和独立小链检验。
- `continuation/XXX_28_Dynamical_Obstruction.zip` 是自带少量原始矩阵的独立重放。它说明 θ=134、135 附近第 28 格的两种相反排序为何仍与部分已知观测及误差范围相容。两种构造的轨道没有施加原初态条件。
