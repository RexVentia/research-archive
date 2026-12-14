# 逐键对称扫描精确守恒一个仅在端点修正的局域哈密顿量

## 定理

在 $0,\ldots,M$ 的开链上，记 $h_j=(I-P_{j,j+1})/2$，$K=n_0+\sum_{j=0}^{M-1}h_j$，$n_j=|1\rangle_j\langle1|$。定义理想一步电路
$$U_h=D G_0 G_1\cdots G_{M-1}G_{M-1}\cdots G_1G_0D,\quad G_j=e^{-ih h_j/2},\quad D=e^{-ihn_0/2}.$$
设 $0<h<\pi$，令 $x=h/4$，$t=\tan x$，$c=\cos x$，$\alpha=c^2/\cos(2x)=1/(1-t^2)$，$\beta=\alpha-c^2$。对每个 $M\ge1$ 和任意步数均有
$$ [\widetilde K_h,U_h]=0,\qquad
\widetilde K_h=\sum_{j=1}^{M-1}h_j+\alpha h_0+c^2 n_0+\beta n_0n_1. $$
这个精确守恒量只修改靠近场点的两格。链右端无需校正项。该守恒律传到理想半线门电路。对于带 Schmidt 压缩的近似轨迹，守恒偏差仍需单独检验。

## 双程交换与端点恒等式

写 $L_j=P_{0j}+it I$，$1\le j\le M$。因为 $P_{j,j+1}G_j=e^{-ix}c(P_{j,j+1}+itI)$，将相邻换位依次移过各门、使用 $P_{ij}P_{jk}P_{ij}=P_{ik}$，往返路径上的裸换位两两抵消，得到
$$U_h=(e^{-ix}c)^{2M}D QD,\qquad Q=T\bar T,\quad T=L_1\cdots L_M,\quad\bar T=L_M\cdots L_1.$$
也可自最外层归纳：首对门外侧的 $P_{01}$ 将内层双程里原点为 1 的全部 $P_{1j}$ 改写为 $P_{0j}$。记 $H=\sum_{j=1}^{M-1}h_j$。三格的排列代数给出
$$[h_j,L_jL_{j+1}]=(L_{j+1}-L_j)/2.$$
确实，$[P_{j,j+1},P_{0j}P_{0,j+1}]=P_{0j}-P_{0,j+1}$，而一次项的和与 $P_{j,j+1}$ 对易。交换相邻标记也给出倒序公式。每个 $h_j$ 与该对以外的各 $L_k$ 对易，在 $T,\bar T$ 上使用交换子乘法规则得到
$$
[H,T]=\tfrac12(L_2\cdots L_M - L_1\cdots L_{M-1}),\quad
[H,\bar T]=\tfrac12(L_{M-1}\cdots L_1 - L_M\cdots L_2).
$$
据此 $[H,Q]=[L_1^{-1},Q]/2$；两项右端贡献恰消。因 $L_1^{-1}=(P_{01}-itI)/(1+t^2)$，去掉两次端场门时，此式已经表明 $H+c^2 h_0$ 守恒。

加入端场，令 $L=L_1$，$B=\alpha h_0+c^2n_0+\beta n_0n_1$，并令
$$X=\frac{1-it}{2(1+t^2)}I+\alpha n_1.$$
下列式子均只涉及 0、1 两格：
$$
L^{-1}D^{-1}BD L+\tfrac12 L^{-1}=X,\qquad
L D B D^{-1}L^{-1}+\tfrac12 L^{-1}=X .
$$
第一式可在 $00,01,10,11$ 基底直接相乘，用 $D=I+[(1-it)/(1+it)-1]n_0$。第二式是第一式的普通转置。把 $Q$ 写作 $LYL$，$Y=L_2\cdots L_M L_M\cdots L_2$ 不涉及格 1。于是
$$
\begin{aligned}
 D^{-1}[H+B,DQD]D^{-1}
 &= (D^{-1}BD+L^{-1}/2)Q-Q(DBD^{-1}+L^{-1}/2)\\
 &=L[X,Y]L=0 .
\end{aligned}
$$
这就对任意链长完成了证明。配套脚本 `shadow_charge.py` 将四条局部恒等式分别在有理函数域上逐项化简为零。

## 半线与原制备的能量漂移

在原倾转积态的无限张量积表象中，将上述有限链算符以恒等延至右尾。正的 $\widetilde K_{h,M}$ 随 $M$ 增加一个正投影，其二次型在局部有限缺陷向量构成的稠密子空间上有界，故单调二次型极限定理给出半线算符 $\widetilde K_h$ 及强预解式收敛。对固定一步，有限扫在每个局部有限缺陷输入上强收敛，见 `moving-boundary.md` 的 $z^R$ 估计；其逆扫将局部门取共轭，采用相同估计。双侧强极限给出一个幺正 $U_h$。从有限链上 $U_h$ 与 $\exp(-s\widetilde K_{h,M})$ 对易，传入强极限（$s>0$）可知半线上各影子能谱投影也保持。

原倾转积矢 $\Omega_p$ 在所有键上对称，$h_j\Omega_p=0$，得
$$
\langle\widetilde K_h\rangle=c^2p+\beta p^2=:E_h,\qquad
\langle\widetilde K_h^2\rangle=c^4p+(\alpha^2-c^4)p^2.
$$
令 $a=1-c^2$，$b=\alpha-1$。两个算子的有界差为
$$\widetilde K_h-K=b h_0-a n_0+(a+b)n_0n_1.$$
在 $00,11$ 两个块中分别为 0、$b$；在单占据块为 $b h_0-a n_0$，故其谱落在 $[-a,b]$。因 $0<a<b$，得到精确距离 $\|\widetilde K_h-K\|=b$。因而，电路中的真实能量期望在任意整步满足
$$E_h-b\;\le\;\langle U_h^m\Omega_p,K U_h^m\Omega_p\rangle\;\le\;E_h+a.$$
对本项目三个步长，$a,b=O(h^2)$ 且界与演化时长无关。这个能量控制与 `split-obstruction.md` 中体相波包积累的大相位误差可以同时成立；要判定目标格点的单格熵符号，还须控制原倾角制备的局部动力学。
