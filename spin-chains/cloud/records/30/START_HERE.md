# 原倾角的反转与晚时排序　复算说明

端点为 d=0，时间 θ=Jt，自然对数。约定 A 的初始占据为 1/2，B 为 1/4。该包保留逐门残差记录、原有限链快照、区间候选、证明及复算脚本。Python 3、NumPy、SciPy、mpmath；使用规范浮点残差的步骤沿用 work24/README.md 的 IEEE 最近舍入以及文中给定的复数运算误差界。CSV 的 G_upper 是熵差的向上包围，不可把负的 G_lower 当成已证明的反转。

## 先做短检查

在解压根目录执行以下命令。每个证明的适用模型及量词列在相应 Markdown 文件中。

    python3 new-approach/front_cost.py
    python3 new-target-stat/check_bell_tail.py
    python3 new-late/check_purity.py
    python3 new-approach/check_two_leg.py
    python3 new-tail/front_check.py
    OPENBLAS_NUM_THREADS=1 python3 new25-precision/spatial_verify.py

三格联合证书最后一条输出中，−0.0007818123 是加权熵差上界的数值包围右端；左端表示所计算上界本身的包围，不能当作真实熵差下界。三格块从旧存档快照独立重读的入口是 new25-precision/block_read.py，误差与对偶证明在 new25-precision/spatial-proof.md。时间 130 的复算命令如下。

    OPENBLAS_NUM_THREADS=1 python3 new25-precision/spatial_later.py 130 120 25 9,7,4

快速重放用包内保存的 8 × 8 块读数。时间 133.5 的两个前缀张量也随包给出，可以立即用额外参数 rebuild 重建并核对该组三格读数。要从头生成时间 130 的三格输入，可分别运行 new25-run/advance.py 2 114 30 100 120 132 与 new25-run/advance.py 1 114 30 84 120 132，再给上面的 spatial_later.py 命令加参数 rebuild。不同的 BLAS/LAPACK 实现可能给出不同符号规范、原始截断误差及末位；新生成的数据须按新残差重新核验。

## 本轮两个主数值结论

    OPENBLAS_NUM_THREADS=1 python3 new25-run/final.py
    OPENBLAS_NUM_THREADS=1 python3 new25-run/confirm.py 100 100 116 116 0.1 25 900 1/4096 start116.csv
    OPENBLAS_NUM_THREADS=1 python3 new-approach/bell25.py
    OPENBLAS_NUM_THREADS=1 python3 new25-precision/spatial_later.py 267/2 short 26 15,10,7
    OPENBLAS_NUM_THREADS=1 python3 new25-precision/spatial_later.py 134 short 26 15,10,7

第一条及第二条定位第 25 格。第三条独立核对旧时刻 119.5，并给出 A 的 Bell 概率下界。第四、五条只定位到集合 {26,27,28}。首次反转时间的下界见 new25-run/prefix25_final.csv、prefix_border.csv、border.py 和 new25-run/README.md。前缀表遇到首个非正的包围下界时，需要停下，border.py 再在首个未定单元上折半细分。另可从归档的 θ=100 两组新旧状态运行 new-prefix/regenerate/bridge.py 1 2，独立比对转移的初态范数半径。θ=75、88、130、132 等大快照可用所附逐门演化程序和原始锚定快照重建。重算两段短演化可依次使用前段 advance.py 与后段 new25-precision/short.py（参数依次为 2 114 22 100 132 138、1 114 22 84 132 138）。随后给对应的 spatial_later.py 命令加 rebuild，可完整重新生成区间检查的候选矩阵。

## 证明入口

- 原熵差的距离平方和：new-spatial/ordering-transport.md。最优单格代价夹界：new-approach/cost-note.md 与 front_cost.py。
- 首次反转的全距离下界：new-tail/front.md。有限链尾部回传界：new-tail/reflection.md、collar.py、certified.py。
- 原单格的真实双副本概率：new-target-stat/physical-bell-tail.md（晚时窗）、new-late/sharp-poisson.md（空间首项）、new-late/interior-purity.md（短时系数与纯度）。低能界此前的微观推导见 latebound/low_energy.md。
- 带参考臂的干涉测量：new-target-stat/ramsey-crossings.md、marked-ramsey.md。原始单格矩阵的两段表示：new-approach/two-leg.md，check_two_leg.py。
- 其余文件为支撑推导、有限扇区推广、历史输入或中间核验，不都是报告里的主定理。完整性用 sha256sum -c SHA256SUMS 核验。
