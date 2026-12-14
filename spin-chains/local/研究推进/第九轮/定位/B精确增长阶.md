# B 的全链总偏离恰为平方根量级

取原端场 1，$\Omega=a^{\otimes\infty}$，$a=(\sqrt{1-p},\sqrt p)$，$b=(\sqrt p,-\sqrt{1-p})$，$0<p<1$。记 $m=1-2p,\ \beta=2\sqrt{p(1-p)}$。$\psi=e^{-itK}\Omega$，$T=|t|$，$R=\sqrt T$。沿初态方向数偏离，$d_j=|b\rangle_j\langle b|$。若 $m\ne0$，则对所有充分大的 $T$，
$$
\boxed{\quad c_p R\le\sum_{j\ge0}\langle d_j\rangle_\psi\le C_p R.\quad} \tag{1}
$$
特别适用于 B。下界在[第八轮](../../第八轮/动力学/非对角转相与偏离下界.md)已得。这里去掉上界中的 $\sqrt{\log T}$。对 A 恰有 $m=0$，下面最后一步不能除以它。

## 1　改用酉圆上的参数

沿用[双行矩阵及向量转相](../../第八轮/动力学/转相的向量恒等式.md)。取 $N=\lceil1.05T\rceil$，$-\pi/2\le k\le\pi/2$，记
$$
z=e^{2ik},\quad q=(1+z)/2=e^{ik}\cos k,\quad
L_j=q+(1-q)P_{*,j},\quad
D=\operatorname{diag}(1,(-1-3z)/(3+z)).
$$
$D$ 在实验室 Z 基书写。以下辅助矩阵元均按 $a,b$ 取。令 $V=L_0\cdots L_{N-1}$，$W=L_{N-1}\cdots L_0$，$M=WDV$。这三者在圆上酉，且是盘内解析、越过闭盘仍解析的函数。$W(k)^\dagger=V(-k)$。在 $k=0$ 有 $M=Z_*$，$M_{aa}=mI,M_{ba}=\beta I$。

记
$$
\mathcal I(g)=\int_{-\pi/2}^{\pi/2}\frac{g(k)}{|z-1|^2}\frac{dk}{\pi}.
$$
对上述解析函数类的标量元 $f$，
$$
\mathcal I\big(\Re[f(1)-f(z)]\big)=\tfrac12\Re f'(1), \tag{2}
$$
若有一阶奇部取对称积分。逐单项式用 $|1-z^l|^2/|1-z|^2$ 的平均为 $l$ 即得，导数对 $z$ 取。

令 $f(z)=\langle M_{aa}\rangle_\psi$。直接对两程求导，因 $L'_j(1)=(I-P_{*,j})/2$ 和 $D'_{11}(1)=-1/2$（此下标指实验室激发态），
$$
 f'(1)=-p/2+\tfrac12\sum_{j<N}(m-\langle Z_j\rangle_\psi).
$$
这里使用 $\{P_{*,j},Z_*\}=Z_*+Z_j$。由[纵向总和守恒](../../第八轮/动力学/跨格和式.md)及最右偏离的指数尾，截断和指数小。具体地 $|\langle Z_j\rangle-m|\le2\sqrt{\langle d_j\rangle}$，锥外求和仍指数小。因此 (2) 给
$\mathcal I(m-\Re f)=O(1)$。这是带符号积分。

## 2　用已知的非对角元控制另一列分量

对 $|k|\le1/R$，
$$
 M_{ba}\psi=q^N D_{ba}\exp\!\left[it(1-q)^2/(2q)\right]\psi+\rho(k),
 \qquad\|\rho(k)\|\le C e^{-cT} R^2 k^2. \tag{3}
$$
确实在复圆盘 $|k|\le2/R$ 中令 $k'=-i\log q$，则 $Rk'$ 在固定紧集内。[向量转相误差](../../第八轮/动力学/转相的向量恒等式.md)指数小，乘回 $q^N$ 至多损失 $e^{O(R)}$。差为解析向量函数且在零点有二重零。确实由同一反对易恒等式，
$\partial_z M_{ba}(1)=(N\beta/2+D'_{ba}(1))I$，因为 $Z_j$ 乘辅助恒等，对 $ba$ 没有贡献。主项导数恰相同，指数内在 $q=1$ 有二重零。故小一半圆盘用 Cauchy 得 (3)。

实轴上 $D_{ba}(0)=\beta$，其模平方为偶函数。又 $\cos^{2N} k=1+O(Nk^2)$，$t(1-q)^2/(2q)=O(Tk^2)$。因此
$$
\left|\beta^2-\|M_{ba}(k)\psi\|^2\right|\le CTk^2\qquad (|k|\le1/R).
$$
在外段用一致有界性，即
$\mathcal I(\beta^2-\|M_{ba}\psi\|^2)=O(R)$，按对称积分理解。由酉性精确得到
$$
\begin{aligned}
\mathcal I(\|(M_{aa}-m)\psi\|^2)
&=\mathcal I(\beta^2-\|M_{ba}\psi\|^2)+2m\mathcal I(m-\Re f)=O(R).
\end{aligned} \tag{4}
$$
另由 (3)，$\mathcal I(\|(M_{ba}-\beta q^N)\psi\|^2)=O(R)$，因为内段向量误差至多 $C(|k|+Tk^2+e^{-cT}R|k|)$，外段有界。

## 3　把相反的傅里叶频率分开

以下 $\simeq$ 表示差的平方范数经 $\mathcal I$ 积分为 $O(R)$。对 $M|a,\psi\rangle$ 乘 $W^\dagger$，再把 $D$ 换成 $Z_*$（差为 $O(|k|)$），得到
$$
 Z_* V(k)|a,\psi\rangle
 \simeq m V(-k)|a,\psi\rangle+
 \beta q^N V(-k)|b,\psi\rangle. \tag{5}
$$
右端最后一项也可换成关于 $z$ 的盘内解析函数。将辅助指标转置并用二维反对称矩阵共轭，单因子变成 $q L_j(1/q)$，整程逆序。这里括号中的 $1/q$ 表示直接把 L 的参数指定为该值。故
$$
 q^N V(-k)|b,\psi\rangle
 =\cos^{2N}k
 \binom{-W_{ab}[1/\bar q]}{W_{aa}[1/\bar q]}\psi
 \ \simeq\
 H(k):=\binom{-W_{ab}(k)}{W_{aa}(k)}\psi .
$$
等号只在内段使用。那里 $1/\bar q=1+i\tan k=q+O(k^2)$，改参的单因子范数至多 $1+Ck^2$，逐因子替换总代价至多 $CNk^2 e^{CNk^2}$，且前置余弦幂与 1 相差 $O(Nk^2)$。外段直接比较原向量和 $H$，两者范数分别至多 $1$ 和 $\sqrt2$。由此得所写的加权误差。

从 (5) 扣去零点常数。左边减去 $\beta H$ 的相应增量后是解析函数，在 $z=1$ 为零。除以 $z-1$ 后只有非负频率。而
$$
 \frac{(V(-k)-I)|a,\psi\rangle}{z-1}
$$
只有严格负频率，因为 $(z^{-l}-1)/(z-1)=-\sum_{j=1}^l z^{-j}$。二者正交。故 (5) 直接给
$$
m^2\mathcal I(\|(V(-k)-I)|a,\psi\rangle\|^2)\le C R .
$$
用酉性和 (2)，左侧恰为 $(m^2/2)\sum_{j<N}\langle d_j\rangle$。补回指数小的锥外尾部，证毕。

这是对单份真实态的期望估计。它直接把 B 偏离初态固定幅度的格数上界改进为 $O(\sqrt T)$。它没有限定这些格的位置，也没有给 B 在每格的相干下界。

[有限矩阵核验](unitary.py) · [结果](unitary.json)
