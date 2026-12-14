# 自旋投影的精确周期与解析非复现

给定有限交换图（特别取半线或双向链上的开段），设场格 0 的度数为 \(D\ge1\)，\(b=p(1-p)\)，初态为倾斜角对应的均匀产品矢量 \(\Omega\)。算符 \(K=A+n_0\) 与交换和 \(A=\sum h_j\) 均为非负算符，且 \(A\Omega=0\)。以下所有常数只依赖 \(p,D\)，体积极限可通过时空二阶矩笔记所给的能量尾界传递到无限链。下面“复现”表示原始矢量返回自身，整体相位由指定的无量纲哈密顿量固定。

**引理。** 令 \(F(t)=\langle\Omega,e^{-itK}\Omega\rangle\)，\(0<p<1\)，则
\[
 1-\mathrm{Re}\,F(2\pi)\ge\frac{8\delta^4}{m_4^2}>0,\qquad
 \delta=Db/2,\quad m_4=p+2\delta+bD(D+1)/4.
\]

取 \(\Omega\) 的正谱测度 \(\mu\)，记 \(\Lambda\) 为谱参数。因为 \(K\Omega=n_0\Omega\)，有 \(\mathbb E\Lambda=\mathbb E\Lambda^2=p\)。以初始方向为局部真空，\(n_0\Omega=p\Omega+\sqrt b\,e_0\)，这里可选择缺陷单激发 \(e_0\) 的相位。交换项在单激发空间的作用为 \(Ae_0=(D e_0-\sum_{j\sim0}e_j)/2\)。由此
\[
 \mathbb E\Lambda^3-\mathbb E\Lambda^2
 =\langle n_0\Omega,A n_0\Omega\rangle=\delta,\qquad
 \mathbb E\Lambda^4=\|n_0\Omega+A n_0\Omega\|^2=m_4.
\]
立即可知 \(F(2\pi)\ne1\)，因为若相等则正测度必支撑于非负整数，由首二矩相等又必支撑于 \(\{0,1\}\)，与三矩严格正差矛盾。

为定量化，设 \(g(\lambda)=\lambda(\lambda-1)\)，其正负部 \(g_\pm\) 满足 \(M=\mathbb E g_-=\mathbb E g_+\)。又
\[
 \delta=\mathbb E[\Lambda g(\Lambda)]\le
 \mathbb E[\Lambda g_+(\Lambda)]\le (M\mathbb E[\Lambda^2g_+(\Lambda)])^{1/2}
 \le (M m_4)^{1/2}.
\]
当 \(0\le\lambda\le1\) 时，\(\sin(\pi\lambda)\ge2\min(\lambda,1-\lambda)\ge2\lambda(1-\lambda)\)，区间以外 \(g_-=0\)。因此 \(1-\mathrm{Re}\,F(2\pi)=\mathbb E[2\sin^2(\pi\Lambda)]\ge8\mathbb E[g_-^2]\ge8M^2\)，引理得证。

**任意起点的能量缺口。** 令 \(T=2\pi\)，\(\Psi_s=e^{-isK}\Omega\)，\(\phi(u)=e^{-iu n_0}\Psi_s\)。由于 \(e^{-iTn_0}=I\)，两路径在起点的内积为 1，在终点的内积等于 \(F(T)\)。该内积的导数是 \(-i\langle\phi(u),A\Psi_{s+u}\rangle\)。对 \(A\) 的非负型先用一次 Cauchy–Schwarz，再对时间变量用一次。局部旋转至多改变 \(D\) 条含场键，每键是范数为一的投影，故 \(\langle\phi,A\phi\rangle\le p+D\)。因此
\[
 \frac1T\int_s^{s+T}\langle A\rangle\,du
 \ge \frac{|1-F(T)|^2}{T^2(p+D)}
 \ge \frac{64\delta^8}{4\pi^2 (p+D)m_4^4}>0 .
\]
等价地，各长度 \(2\pi\) 窗口内场点的平均占据至多为 \(p\) 减上式常数。这一结论适用于原稿的端场和体场，并包括任意非平凡倾斜参数。针对指定 \(p\) 的有理传播证书可以提高常数。
