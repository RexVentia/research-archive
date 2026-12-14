# 任意两个以上等权格点的熵梯度方差最优常数

在任意多体量子态上取有限个量子比特，权重满足 $w_i\ge0$、$\sum_i w_i=1$、$\max_i w_i\le1/2$。记 $v_i=\langle\boldsymbol\sigma_i\rangle$，$r_i=|v_i|$。熵使用自然对数。单格量 $\Delta=S(\operatorname{diag}_z\rho)-S(\rho)$ 在 $r_i<1$ 的梯度是

\[
 g_i=k(r_i)v_i-\operatorname{atanh}(v_{i,z})\hat z,\qquad
 k(r)=\operatorname{atanh}(r)/r,\quad k(0)=1.
\]

设 $u_*>0$ 是 $u\tanh u=1$ 的唯一根，$\kappa=u_*^2-1\simeq0.43922884$。则

\[
 \operatorname{Var}_{\rho}\!\left(\sum_i w_i g_i\cdot\boldsymbol\sigma_i\right)\le\kappa.
 \tag{1}
\]

每一组满足条件的权重都能达到等号。特别地，任意 $R\ge2$ 个格点的算术平均共用这个最优常数。对于包括纯边界在内的任意两个多体态 $\rho,\tau$，令 $F=\|\sqrt\rho\sqrt\tau\|_1$，还有

\[
 \big|\textstyle\sum_iw_i[\Delta(\rho_i)-\Delta(\tau_i)]\big|
 \le 2\sqrt\kappa\,\arccos F. \tag{2}
\]

## 条件方差

这一步容许任意实向量 $g_i$。写 $A_i=g_i\cdot\boldsymbol\sigma_i$、$S=\sum_iw_i A_i$、$V=\operatorname{Var}S$、$c_i^2=|g_i|^2(1-r_i^2)$、$d_i=|g_i\times v_i|^2$，则 $\operatorname{Var}A_i=c_i^2+d_i$。测量其余格点的 $S_{-i}=S-w_iA_i$，记第 $i$ 格的条件 Bloch 向量为随机向量 $X$。它满足 $|X|\le1$ 及 $\mathbb E X=v_i$。对 $g_i\ne0$，取 $e=g_i/|g_i|$，记 $X_\perp$ 为垂直于 $e$ 的分量。由

\[
 \mathbb E(e\cdot X)^2\le1-\mathbb E|X_\perp|^2\le1-|(v_i)_\perp|^2
\]

可得 $\operatorname{Var}(g_i\cdot X)\le c_i^2$。由于 $A_i$ 与 $S_{-i}$ 对易，两者的协方差 $b_i$ 等于条件均值 $g_i\cdot X$ 与测量读数的经典协方差，故 $b_i^2\le c_i^2\operatorname{Var}S_{-i}$。代入 $\operatorname{Var}S_{-i}=V-2w_i b_i-w_i^2(c_i^2+d_i)$ 并配方，即得

\[
 (b_i+w_ic_i^2)^2\le c_i^2(V-w_i^2d_i),\qquad
 V\le\sum_i w_i\{c_i\sqrt{V-w_i^2d_i}+w_i d_i\}. \tag{3}
\]

最后一步用了 $V=\sum_iw_i\operatorname{Cov}(A_i,S)$。若 $c_i=0$ 则 $b_i=0$ 且 $V=\operatorname{Var}S_{-i}+w_i^2d_i$，根号仍有定义。取 $g_i=0$ 也满足上述各式。

## 单格标量界

对上面的熵梯度，每格均有

\[
 c^2+\tfrac34 d\le\kappa. \tag{4}
\]

以下证明给出中间紧区间的有限有理证书。令 $r=|v|$、$z=|v_z|$、$A=\operatorname{atanh}r$、$B=\operatorname{atanh}z$、$f(r)=\sqrt{1-r^2}\,A$。换元 $r=\tanh u$ 后，$f^2=u^2\operatorname{sech}^2u$ 的最大值为 $\kappa$。$k$ 递增，故 $|g|^2=A^2+B^2-2A(z/r)B\le A^2$。此外 $d=(r^2-z^2)B^2\le f(z)^2\le\kappa$。直接展开得

\[
 c^2+\tfrac34d=f(r)^2+B^2H,\qquad
 H=\tfrac34(r^2-z^2)-(1-r^2)[2k(r)/k(z)-1]. \tag{5}
\]

$r=0$ 时结论直接成立。设 $0<r\le17/20$。以 $x=z^2$ 为变量，$1/k(\sqrt x)$ 是凹函数，因为它等于 $\inf_{\int_0^1 a=1}\int_0^1(1-xt^2)a(t)^2\,dt$。此恒等式来自带权 Cauchy–Schwarz，取 $a(t)$ 正比于 $(1-xt^2)^{-1}$ 达到下确界。记 $s=z^2/r^2$，用 $0$ 与 $r^2$ 之间的弦界定 $1/k(z)$，得

\[
 H\le[\tfrac34r^2-(1-r^2)(2k(r)-1)](1-s)-(1-r^2)s\le0.
\]

末个不等式成立，因为

\[
 \frac{(1-r^2)(2k(r)-1)}{r^2}=r^{-2}-1+2\int_0^1\frac{(1-r^2)t^2}{1-r^2t^2}\,dt
\]

随 $r$ 递减，在 $17/20$ 处仍大于 $3/4$。另一端 $r\ge199/200$ 时，$f$ 递减且 $f(199/200)^2<\kappa/4$，结合 $c^2\le f(r)^2$、$d\le\kappa$ 即得 (4)。

余下的 $17/20\le r\le199/200$、$0\le z\le r$ 用同目录 `verify_scalar.py` 核验。若 $(r,z)\in[l,h]\times[x,y]$，则 $f$ 在上述 $r$ 区间递减，且物理区域内 $2k(r)/k(z)-1\ge1$。由 (5) 得该矩形内的上界

\[
 (1-l^2)(\operatorname{atanh}l)^2+(\operatorname{atanh}y)^2
 \max\!\big\{0,\tfrac34(h^2-x^2)-(1-h^2)[2k(l)/k(y)-1]\big\}.
\]

程序从覆盖全区间的一个矩形开始，每次二分一个坐标并裁去 $z>r$ 的空部分。每个接受的矩形均满足上述上界小于 $0.43922$。对数先取出 $2$ 的整数幂，使余下参数 $b\in[1,2]$，再对 $\log b=2\operatorname{atanh}[(b-1)/(b+1)]$ 求正项级数。程序取前 17 项，以首个遗漏项除以 $1-[(b-1)/(b+1)]^2$ 界余项，全部四则运算使用有理数并向外取整。运行 `python verify_scalar.py` 得到 811 个已认证矩形，最大上界向上取整为 $0.439219904$。同一程序核验了两个端点的标量比较、$(17/20)\operatorname{atanh}(17/20)>1$ 及 $f(5/6)^2>0.43922$。由此证明 (4)。

## 全局上界与取等

若 $V>\kappa$，则 (4) 给 $c_i^2<V-3d_i/4$。对 $0\le w\le1/2$ 有

\[
 (V-wd)^2-(V-3d/4)(V-w^2d)
 =Vd(1/2-w)(3/2-w)+w^2d^2/4\ge0.
\]

$d_i\le\kappa<V$，因此 (3) 每个花括号内的量均严格小于 $V$，与权重之和为一矛盾。这证明 (1)。

对 (2)，取实现根保真度的纯化，沿两纯化之间长 $\arccos F$ 的单位速率大圆弧。沿弧切向量与态正交，平均熵的导数绝对值至多为 $2\sqrt{\operatorname{Var}S}$。为处理纯的单格约化态，可先在各格施加同一去极化信道 $v_i\mapsto(1-\epsilon)v_i$，并以固定的 Stinespring 等距映射保留环境。该纯化路径的速率保持为一，每格均有 $r_i<1$。对路径积分后令 $\epsilon\downarrow0$，由熵连续性得 (2)。

取 $R\ge2$，态为 $\cos a\,|{+x}\rangle^{\otimes R}+i\sin a\,|{-x}\rangle^{\otimes R}$，其中 $0<a<\pi/4$。每格 $v_i=(\cos2a)\hat x$，$g_i=\operatorname{atanh}(\cos2a)\hat x$。加权平均在两个分支上的本征值分别为 $\pm\operatorname{atanh}(\cos2a)$，故方差为 $f(\cos2a)^2$。取 $\cos2a=\tanh u_*$ 即达到 (1) 的等号。沿此大圆弧的平均熵为 $\log2-h(\sin^2a)$，此处导数模为 $2\sqrt\kappa$，故 (2) 的常数也最优。
