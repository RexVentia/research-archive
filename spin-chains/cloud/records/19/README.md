# 半无限铁磁 XXX 链边界淬火：短论文、后续推导与复算

## 阅读顺序

* shortpaper/Boundary_Entanglement.tex 是独立短论文的源稿，用 XeLaTeX 和 Noto Serif CJK SC 字体编译。主文以原场强说明碰撞源与非零的机制，附录证明任意非零常场。
* shortpaper/Challenge_Progress.tex 是后续研究记录，表格来自同目录 verified_distances.tex。时间单位均为 Jt。格点编号从边界 0 起。所有报告的熵差均按 A 减 B，以 nat 为单位。
* shortpaper-audit/ 是任意常场的详细证明与整数系数、区间数值校验；finite-pulse.md 说明有限阶启动的时变场推广。shortpaper/notes/uniform-protocol.md 给出了原场强下固定测量装置在整段时间上的版本。new-round/purity/collision.md 是原恒场的逐项推导。
* shortpaper-d15/ 是原倾角新距离的计算机辅助证明。README.md 指明实际用到的 IEEE binary64 舍入假设、局部余项、两类传播误差与区间输出方式。certificates.csv 保留关键节点。bell_sites.py 用单格保真度球计算两副本见证，bell_sites.csv 包住每个采样时刻左右 1/200 的整窗。combined_signs.csv 逐个计算时刻相交两组有效区间。shared_window.csv 给出整段时间内相邻新格点共同的真实熵差外界，最远新格点的符号并非时间插值所得。由于不同硬件的 SVD 可产生不同的试探态，重算时须保留每一步的断言与重构残差，不宜要求 CSV 字节一致。
* shortpaper-ray/results.md 给出原倾角首次反转的严格时间下界，以及通过稀疏时刻检查整个空间区间的定理。horizon-front/ 是九组既有有限链 MPS 轨迹，共同采样不是独立统计试验。new-round/entropy/outer_{2,4}.csv 是原项目短时间窗证书的中间输入；如何从头重新生成这些旧输入可查原《XXX_Sign_Front_Evidence.zip》。
* shortpaper-criterion/wavefront.md 给出原始实时间非线性电流的准确传播等式。shortpaper/notes/early-radius.md 给出早期严格反转半径的简证，tilt-derivative.md 处理两倾角任意接近重合的情形，all-exterior-speeds.md 进一步处理光锥外任意固定斜率。严格有序但已经转负的具体有限距离例子在 strict-examples.csv。
* shortpaper-late/logarithmic-recrossing.md 证明任意晚时间窗内可分辨再交叉的对数上界。actual-gap.md 另给原熵差的全链导数预算与二阶差分估计。shortpaper/notes/weak-coherence.md 证明相干变弱时比较熵差的均匀等价量。后一判据在晚时轨迹上的检验见 weak-contrast.csv。
* 全链每一个充分远格点是否会在原两个倾角下反转，以及固定格点是否最终保持同一排序，仍然开放。早期近互补倾角定理改变了制备参数。裸数据里的额外负号不等于原半无限链证书。

## 复算命令

在解压后的根目录运行，需 Python 3、NumPy、SciPy、pandas、mpmath。numpy.linalg / scipy.linalg 使用普通的单线程双精度 BLAS，禁用 fast-math。传播记录已经随包保存，可先跳过昂贵的传播步骤直接核查界。

~~~sh
python shortpaper-audit/verify-zero-mode.py
python shortpaper-audit/verify-ramp.py
python shortpaper-criterion/verify_strict_examples.py
python shortpaper-ray/verify.py
python shortpaper-late/fixed_sign_repeats.py
python shortpaper/notes/check_weak_coherence.py
python shortpaper-d15/local_bounds.py
python shortpaper-d15/decide.py 92 136 36 17 57
python shortpaper-d15/scan_nodes.py
python shortpaper-d15/shared_window.py
python shortpaper-d15/bell_sites.py
~~~

若重做长时 MPS，两种制备各跑一次，然后重做证书。短程与长程两个规格、参数顺序见 shortpaper-d15/README.md。运行 scan_nodes.py 前先让两组传播全部结束。散列清单只记录所附原始版本，重算耗时列及浮点轨迹可能随机器而异。
