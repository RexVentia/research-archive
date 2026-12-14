# 半无限 XXX 链端点的交换能、熵偏差与局域返回

以下均取无量纲时间，场点的格号为 0。半无限链上的哈密顿量为
\[
H=T+B,\qquad T=\sum_{j\ge0}h_j,\qquad
h_j=(I-\mathsf{Swap}_{j,j+1})/2,\qquad B=n_0.
\]
每个 \(h_j\) 与 \(B\) 都是正交投影。初态 \(\Omega_p=a_p^{\otimes\infty}\)，
\(a_p=\sqrt{1-p}|0\rangle+\sqrt p|1\rangle\)，\(0<p<1\)。写
\(\psi_t=e^{-itH}\Omega_p\)，\(y_{p,d}(t)=\langle n_d\rangle_t\)，
\(E_p(t)=\langle T\rangle_t=p-y_{p,0}(t)\)，\(v=p(1-p)\)。
最后一式源于能量守恒与 \(T\Omega_p=0\)。下文 \(\bar f_{a,L}=L^{-1}\int_a^{a+L} f(t)\,dt\)。

## 1　局域的前五阶矩与加速度恒等式

把乘积态的每个基矢振幅除去以后，希尔伯特空间可实现为伯努利乘积测度 \(\mu_p\) 的 \(L^2\)，初态为常数 1。设 \(x_j\in\{0,1\}\)，\(\tau_j\) 交换 \(x_j,x_{j+1}\)。在局域函数上
\[
(Hf)(x)=x_0f(x)+\tfrac12\sum_j[f(x)-f(\tau_jx)].
\]
正交换和的闭二次型加上有界的 \(B\) 给出 \(H\)。局域函数在每一阶幂的定义域，因为逐次作用仍为局域函数。相同计算适用于任意至少三格的有限开链。

记 \(M_k=\langle H^k\rangle_t\)。有 \(H1=x_0\)、\(H^2 1=f=(3x_0-x_1)/2\)。于是
\[
 M_1=M_2=p,\quad M_3=\mathbb E[x_0 f]=p+v/2,\quad
 M_4=\mathbb E[f^2]=p+3v/2,\quad
 M_5=(35p-27p^2)/8.
\]
末式来自
\[
 M_5=\mathbb E[x_0 f^2]+\tfrac14\sum_{j=0,1}\mathbb E[(f-f\circ\tau_j)^2]
     =(9p-5p^2)/4+2v+v/8 .
\]
附带的矩核验脚本另用三格配置矩阵逐次作用五遍并作精确符号化简。

**命题 1。** 对所有实数 \(t\)，
\[
 E_p''(t)=v+2\|(I-B)T\psi_t\|^2-
             2\operatorname{Re}\langle H^2\psi_t,T\psi_t\rangle
 \ \ge\ v-2\sqrt{M_5 E_p(t)}.
\]
实际上 \(E''=\langle[H,[H,B]]\rangle
=2M_3-2\operatorname{Re}\langle H^2\psi,T\psi\rangle-2\|BH\psi\|^2\)；
\(\|BH\psi\|^2=M_2-\|(I-B)T\psi\|^2\)。再对正的交换能二次型使用柯西不等式和 \(T\le H\)，得
\( |\langle H^2\psi,T\psi\rangle|^2
\le\langle H^2\psi,T H^2\psi\rangle E\le M_5 E\)，二次型按其闭扩张理解。
又 \(|E'|\le\|[h_0,B]\|=1/2\)，对上述不等式积分并用平方根凹性得到
\[
\bar E_{p,a,L}\ge\frac{(v-1/L)_+^2}{4M_5}.
\]
例如 \(L=200\) 对 \(p=1/2,1/4\) 分别给出 \(2401/215000\) 和 \(5329/565000\)，独立于起点。

## 2　任意长时间窗上的谱下界

**命题 2。** 对任意 \(p\) 和任意移动的窗起点，
\[
\liminf_{L\to\infty}\inf_{a\in\mathbb R}\bar E_{p,a,L}
\ \ge\ \langle (H-I)_+\rangle_{\Omega_p}\ \ge\ \frac{2p(1-p)}{15}.
\]
证明取 \(X_{a,L}=L^{-1}\int_a^{a+L}e^{itH}Be^{-itH}\,dt\)。
由 \(0\le B\le I,H\)，有 \(0\le X_{a,L}\le I,H\)。
任意 \(L_k\to\infty\) 与任意 \(a_k\) 的弱算子聚点 \(X\) 仍满足这些约束（对 \(H\) 仅需在二次型定义域检验）。
共轭固定时间 \(s\) 引起的算子范数变化至多 \(2|s|/L_k\)，故 \(X\) 与 \(H\) 的全部谱投影交换。分别限制到 \(H\le1\) 和 \(H>1\) 两个谱子空间可知 \(X\le\min(H,I)\)。取初态期望，下界第一步成立。
取 \(\alpha=4/15\)。对所有 \(x\ge0\)，多项式
\[
b(x)=(x-1)[1-(1-\alpha x^2)^2]\le(x-1)_+.
\]
在 \([0,1]\) 上方括号非负，在 \([1,\infty)\) 上方括号至多为 1。
因而 \(\langle b(H)\rangle=2\alpha(M_3-M_2)-\alpha^2(M_5-M_4)=2v/15\)。
两倾角 \(p_A=1/2,p_B=1/4\) 的下界分别是 \(1/30,1/40\)。

## 3　这条谱下界对真实熵差的约束

设 \(u=|\rho_{01}|^2\)，\(U=4u\)，\(Z=(1-2y)^2\)，\(R=U+Z\)。定义二元熵
\(h(s)=-s\ln s-(1-s)\ln(1-s)\) 和
\[
J(x)=\ln2-h((1-\sqrt{x})/2)=\sum_{k\ge1}\frac{x^k}{2k(2k-1)},\qquad 0\le x\le1.
\]
单格不对称度 \(\Delta=S(\operatorname{diag}\rho)-S(\rho)=J(R)-J(Z)\)，真实熵差 \(G=\Delta_A-\Delta_B\)，旧充分见证 \(m=(U_B-R_A)/4\)。
直接相减可得
\[
 J(R_A)-J(U_B)-G
 =J(Z_A)+[J(U_B+Z_B)-J(U_B)-J(Z_B)]
 \ \ge\ \tfrac12 Z_A+\tfrac16 U_B Z_B .
\]
交叉项取自 \(k=2\) 项，其余交叉项均非负。场点 \(Z_A=4E_A^2\)，\(Z_B=(1/2+2E_B)^2\ge1/4\)，因此
\[
\liminf_{L\to\infty}\inf_a\overline{J(R_A)-J(U_B)-G_0}_{a,L}\ge1/450\quad\text{nat}.
\]
在任何具体有限窗上，右端可改用命题 1 给定的 \(2(\bar E_A\text{ 的下界})^2\)。

再设 \(m_-=\max(-m,0)\in[0,1/4]\)。由 \(J\) 的凸性和单调性，
\(J(R_A)-J(U_B)\le J(1)-J(1-4m_-)
=h((1-\sqrt{1-4m_-})/2)\le h(2m_-)\)。
故在每个时间窗上
\[
\bar G_0\le h(2\bar m_-)-2\bar E_A^2.
\]
例如只要存在长度趋于无穷的晚时窗使 \(\limsup\bar m_-\le10^{-4}\)，就会有严格负的平均熵差，因为 \(h(0.0002)<0.001904<1/450\)。这个关于 \(m_-\) 的条件仍需从真实轨道估计。未加入该条件时，严格结果是代理熵差对真实熵差的长期偏高量。

若 \(m_0(t)=0\) 且 \(t\ne0\)，已有原链全格点严格纠缠定理还给出 \(G_0(t)<0\)。确实，若 \(E_p(t)=0\)，每个 \(h_j\) 消灭该态，故该态对有限置换不变。对任意固定有限 \(t\)，将任一单格向无穷远移，其状态趋于原纯态（有限程局域性，与无边界场的静止乘积背景比较）。从置换不变性得所有单格均为该纯态。此与非零时间每格严格混合矛盾，故 \(E_p(t)>0\)，上式中 \(J(Z_A)>0\)。

## 4　交换能接近零时的局域极限与整段时间回放

**命题 3。** 若 \(E_p(t_k)\to0\)，每个局域弱星极限均有形式
\[
  \omega=\int_0^{2\pi}\bigl(|a_{p,\phi}\rangle\langle a_{p,\phi}|\bigr)^{\otimes\infty}\,d\mu(\phi),\qquad
  a_{p,\phi}=\sqrt{1-p}|0\rangle+e^{i\phi}\sqrt p|1\rangle .
\]
特别地，任意有限格组的电荷测量恢复到参数 \(p\) 的独立伯努利律。

**证明。** 因 \(T\ge h_j\)，\(\langle h_j\rangle\to0\) 对每个固定 \(j\) 成立。在极限态的 GNS 表示中，\(h_j\) 消灭循环向量，因此态在每个相邻交换及每个有限置换下不变。还需锁定纯态的倾角，其约束来自守恒的 \(M_3\)。为控制含无界 \(T\) 的项，观察
\[
 \|T^2\psi_t\|\le \sqrt{M_4}+2\sqrt{M_2}+\|[H,B]\|+1 \le 6.
\]
其中展开 \((H-B)^2\)、使用 \(B^2=B\)、\(HB=BH+[H,B]\)，定义域可由有界局域交换子的性质或有限链逼近保证。令 \(C=6\)；对正算子 \(T\) 的谱矩使用 Hölder 得
\[
 a_t=\|T\psi_t\|\le C^{1/3}E_p(t)^{1/3},\qquad
 \langle T^3\rangle_t\le C^{4/3}E_p(t)^{1/3}.
\]
在 \(H^3=T^3+T^2B+BT^2+TBT+TB+BT+BTB+B\) 中，
\(|\langle T^2B\rangle|\le a_t(a_t+1/2)\) 因为 \(TB=BT+[T,B]\)，
\(\langle TBT\rangle\le a_t^2\)，\(|\langle TB\rangle|\le a_t\)。
又因 \(B\) 与 \(T-h_0\) 交换，有 \(0\le\langle B(T-h_0)B\rangle\le E_p(t)\)。
取子列极限可得 \(\omega(B)=p\)、\(\omega(Bh_0B)=M_3-p=v/2\)。
\(Bh_0B=n_0(1-n_1)/2\)，故 \(\omega(n_0n_1)=p^2\)。

无限可交换量子态的 de Finetti 表示给出单格密度矩阵的概率混合 \(\omega=\int\sigma^{\otimes\infty}d\nu(\sigma)\)。
\(\operatorname{tr}(h_0\sigma^{\otimes2})=(1-\operatorname{tr}\sigma^2)/2\)，故 \(\sigma\) 几乎必定纯。
以 \(x=\operatorname{tr}(n\sigma)\) 计，前述两条局域矩恒等式给出 \(\int x=p,\ \int x^2=p^2\)，即 \(x=p\) 几乎处处。这证明所断言的唯一纬度。

**局域时间回放。** 取同一子列上的混合测度 \(\mu\)。对固定时间移位 \(s\)，动力学将局域观测量送到准局域代数，且与整体绕 \(z\) 轴旋转交换。因此任何电荷中性局域观测量在 \(t_k+s\) 的极限精确等于原态在时间 \(s\) 的值；单位电荷的相干则乘同一个 \(z_p\)（相位约定取 \(e^{i\phi}\) 或共轭），\(|z_p|=|\int e^{i\phi}d\mu|\le1\)。各固定局域观测量的结论对紧致的 \(s\) 区间一致成立，来自时间演化算子范数连续。特别地 \(E_p(t_k+s)\to E_p(s)\)；右端对所有子列都相同，故无需对中性观测量额外抽取子列。结合上节对非零 \(s\) 的严格正性，可推出
\[
 \inf_{t\ge0}[E_p(t)+E_p(t+s)]>0\qquad (s>0).
\]
否则反证序列的两项将同时趋零，但第二项由第一项趋零强制收敛到 \(E_p(s)>0\)。同理，若 \(\liminf_{t\to\infty}E_p(t)=0\)，则 \(\limsup_{t\to\infty}E_p(t)=\sup_{s\ge0}E_p(s)\)。

**原倾角的条件性再交叉。** 假设有共同的 \(t_k\to\infty\) 使两个倾角的 \(E_p(t_k)\to0\)，所得子列的一阶相位矩满足 \(|z_B|>0\) 与
\(1\le r=|z_A|^2/|z_B|^2\le1.07\)。则对充分大的 \(k\)，场点 \(G_0(t_k)>0\) 且 \(G_0(t_k+13/2)<0\)。
为验证此结论，写 \(V=y(1-y),\ w=u/V,\ Q=uF'(V)\)，
\(F(V)=h((1-\sqrt{1-4V})/2)\)。相位混合使 \(Q,w\) 各乘 \(|z_p|^2\)。已有相位排序定理表明，同一时刻若两者在某一侧皆大且 \(Q\) 严格大，则该侧的 \(\Delta\) 严格大。
在 \(s=0\)，两态均有 \(w=1\)，\(Q_A=1/2>Q_B=(3/4)\operatorname{atanh}(1/2)\)。
在 \(s=13/2\)，前次独立的整数证书给出 \(Q_B-Q_A\ge0.0367304277,\ w_B-w_A\ge0.2159423314\)。
又 \(w_A\le1\) 且 \(Q_A\le1/2\)，后一式由
\(VF'(V)=(1-z^2)\operatorname{atanh}(z)/(2z)\le1/2\)，\(z=|1-2y|\) 得。
因而 \(rQ_A<Q_B\) 且 \(rw_A<w_B\)。由局域回放和熵的连续性得结论。共同返回及相位矩条件均尚未证明。

**引用与核验。** 量子 de Finetti 表示见 C. M. Caves、C. A. Fuchs、R. Schack，*Unknown Quantum States: The Quantum de Finetti Representation*, J. Math. Phys. 43, 4537 (2002), https://arxiv.org/abs/quant-ph/0104088 。上述全格点严格混合定理、相位比较定理及场点整数证书分别沿用本项目早前结果；相位定理与整数证书可在 next-phase/proof.md 及 next-phase/integer_check.py 复核。本轮附带 moments.py。所有时间窗下界与去相干返回分类均适用于真正的半无限链。原两倾角固定格点的无条件瞬时晚时排序和任意远反转仍待决定。

## 5　短时滞两次接近返回的尖锐障碍

对任意 \(t,s\in\mathbb R\)，有
\[
E_p(t)+E_p(t+s)\ \ge\
|\langle(H-I)e^{isH}\rangle_{\Omega_p}|-(1-p)
\ \ge\ vs^2/4-M_5s^4/24 .
\]
取 \(u=\psi_t, w=\psi_{t+s}\)，相位 \(\phi\) 使 \(\operatorname{Re}(e^{i\phi}\langle u,(H-I)w\rangle)=|\langle u,(H-I)w\rangle|\)。
利用 \(T\ge0,H-I\) 得
\[
 \langle T\rangle_u+\langle T\rangle_w
 =\tfrac12\langle u+e^{i\phi}w,T(u+e^{i\phi}w)\rangle+
   \tfrac12\langle u-e^{i\phi}w,T(u-e^{i\phi}w)\rangle
 \ge p-1+|\langle u,(H-I)w\rangle|.
\]
对谱变量 \(x\ge0\) 展开 \(1-\cos(sx)\)；其二次近似的误差满足
\(0\le\cos(sx)-1+s^2x^2/2\le s^4x^4/24\)，并有 \(x^4(x-1)_+\le x^5\)，得到第二个不等式。取 \(t=-s/2\)，实哈密顿量及实初态给出 \(E(-s/2)=E(s/2)\)，命题 1 给出 \(E''(0)=v\)。因而精确有
\[
 \inf_{t\in\mathbb R}\{E_p(t)+E_p(t+s)\}
       =vs^2/4+O(s^4)\qquad(s\to0).
\]
若原轨道有趋向无穷的接近返回时刻，则由命题 3 相同首项在任意晚时段内均可逼近。

## 6　从局域交换能外流到平均相干模方消失

**命题 4。** 设 \(e_j(t)=\langle h_j\rangle_t\)，\(q=|01\rangle\langle01|+|10\rangle\langle10|\) 作用于端点两格，\(c_j=\rho_{01,j}\)。任意长度 \(L\) 的时间窗均满足
\[
 \overline{|c_0|^2}\ \le\ \overline{\langle q\rangle}
       \ \le\ 2\bar e_0+4/L+6(\sqrt{\bar e_0}+\sqrt{\bar e_1}).
\]
因此只要边界两条键的交换能在一列长时间窗上平均趋零，同一列窗的相干**模方**及局域熵不对称度也平均趋零。即便系统在窗口内带有时变相位，此结论仍成立。

证明记 \(C_B=[B,h_0]\)、\(C_1=[h_1,h_0]\)。相邻两投影的对易子范数至多 \(1/2\)（对任意投影 \(P,Q\)，由 \(PQP-(PQP)^2\le I/4\) 得）。容易逐项验证
\[
 [H,[H,h_0]] = h_0-q/2+[h_0,C_B]+2[h_1,C_B]+[h_0,C_1]+[h_1,C_1]+[[h_2,h_1],h_0].
\]
此处用到 \([B,[B,h_0]]=h_0-q/2\)、\([B,h_1]=[h_0,h_2]=0\) 和 Jacobi 恒等式。对任一投影 \(h_j\)，\(|\langle[h_j,A]\rangle|\le 2\|A\|\sqrt{e_j}\)，故五项余项的期望模和至多 \(3\sqrt{e_0}+3\sqrt{e_1}\)。又
\(e_0''=-\langle[H,[H,h_0]]\rangle\)，\(|e_0'|\le\|C_B\|+\|C_1\|\le1\)。积分并用凹性得到所示界。两格态的对角概率记为 \(p_{ab}\)，半正定性及柯西不等式给出
\[
 |c_0|\le\sqrt{p_{00}p_{10}}+\sqrt{p_{01}p_{11}}
       \le\sqrt{(1-\langle q\rangle)\langle q\rangle}.
\]
对于 \(u=|c_0|^2\)，熵函数凸性给出
\(\Delta_0=J(Z+4u)-J(Z)\le J(1)-J(1-4u)\le h(2u)\)，再用 Jensen 即得熵结论。亦可将该命题传到任一固定 \(d\)：
相邻磁化的相干差 \(|c_j-c_{j+1}|\le4\sqrt{e_j}\) 来自相邻交换后态矢量的范数差 \(2\sqrt{e_j}\)。因而
\(\overline{|c_d|^2}\le2\overline{|c_0|^2}+32d\sum_{j<d}\bar e_j\)。
这把绝对平均相干消失化为边界有限组正观测量的传输问题；原制备的这一局域交换能外流条件本身仍待证。就算两制备都满足条件，微小熵差的瞬时排序仍需相对误差控制。

## 7　两个边界键足以决定所有固定距离的平均恢复

设 \(L_k\to\infty\)，起点任意。单一条件
\(\bar e_{0,k}+\bar e_{1,k}\to0\)
已足以推出**每一个固定格点** \(d\) 的 \(\overline{|c_d|^2}_k\to0\)、\(\bar\Delta_{d,k}\to0\)。
而且沿任意子列的时间平均态局域聚点，整条链都只能是
\[
 (1-\beta)(|0\rangle\langle0|)^{\otimes\infty}
        +\beta(|1\rangle\langle1|)^{\otimes\infty},\qquad 0\le\beta\le p .
\]
其中 \(\beta\le p\) 来自场点能量恒等式；命题 2 另给 \(\beta\le p-2p(1-p)/15\)。不要求两处制备的极限权重相等。直接假设单一可观测量 \(\overline{\langle q_{01}\rangle}_k\to0\) 也足够。

**证明。** 长时间窗平均态的每个局域弱星聚点 \(\omega\) 都是原动力学的不变态；固定时间移位的端点损失范数至多 \(2|s|/L_k\)。命题 4 给出 \(\omega(q_{01})=0\)。令 \(P_j\) 为前 \(j+1\) 格全 0 或全 1 的二维子空间上的投影，\(j\ge1\)。已知 \(\omega(1-P_1)=0\)。在 \(\omega\) 的 GNS 空间写循环向量为 \(\xi\)。若 \(P_j\xi=\xi\)，则对所有时间移位亦有 \(\tau_s(1-P_j)\xi=0\)。对 \(s=0\) 微分得 \(\delta(P_j)\xi=0\)。前缀内部的每条交换及 \(B\) 都与 \(P_j\) 交换，外面只有跨边界的一条交换键参与，因此
\((1-P_j)h_jP_j\xi=0\)。直接在计算基验证
\[
 P_j h_j(1-P_j)h_jP_j=\tfrac14P_j q_{j,j+1}P_j .
\]
确实，如果外侧自旋与前缀一致，交换项为零；若不一致，交换后前缀失配，唯一泄漏振幅为 \(-1/2\)。此处使用 \(j\ge1\)，使前缀至少有两格。
因此 \(\omega(q_{j,j+1})=0\)，亦即 \(P_{j+1}\xi=\xi\)。归纳覆盖整条链。
每个有限前缀约化态支撑于两种全对齐配置，其潜在的两态非对角元在从下一格的更长对齐前缀作偏迹时为零。各前缀权重等于同一 \(\beta=\omega(n_0)\)，得到所示表示。所有聚点的各近邻均有 \(\omega(q_{d,d+1})=0\)，故原窗口列的对应平均值也趋零。最后，在任意格对复用命题 4 的计算基柯西不等式和熵连续界。此结果仅在特定长窗序列下推出平均恢复，仍允许稀疏的相干突发，也没有给出两制备的大小之比。

**有限窗及移动距离。** 上述延拓亦有显式有限窗版本。记 \(R_j=1-P_j\)，
\(r_j=\overline{\langle R_j\rangle}\)，\(j\ge1\)。对 \(L\ge2\)，令 \(b=\max(r_1,2/L)\)。则
\[
 \overline{|c_d|^2}\le r_{d+1}\le 64 b^{2^{-d}}\quad(d\ge0).
\]
证明记 \(D_j=-[H,[H,R_j]]\)，有
\(P_jD_jP_j=2P_j h_j R_jh_jP_j=P_jq_{j,j+1}/2\)。
其中第一阶对易子 \([h_j,R_j]\) 的范数至多 \(1/2\)，第二阶对易子仅剩 \(h_{j-1},h_j,h_{j+1}\) 的三项（\(j\ge1\)），所以 \(\|D_j\|\le3/2\)。
这里对投影 \(P\) 与任意算子 \(C\) 用 \(\|[P,C]\|\le\|C\|\)，可由 \(P\) 的两块分解直接看出。
任意态下 \(|\langle D_j-P_jD_jP_j\rangle|\le2\|D_j\|\sqrt{\langle R_j\rangle}\)。
平均 \(D_j\) 的绝对值至多 \(1/L\)，因为 \(|\frac{d}{dt}\langle R_j\rangle|\le1/2\)。由 \(R_{j+1}-R_j=P_jq_{j,j+1}\) 得
\[
r_{j+1}\le r_j+2/L+6\sqrt{r_j}.
\]
写 \(b_j=\max(r_j,2/L)\le1\)，得到 \(b_{j+1}\le8\sqrt{b_j}\)，迭代即可。
特别地，若某列长窗上 \(b\to0\)，则对于任何满足 \(2^{d}=o(\ln(1/b))\) 的移动整数距离，窗均方相干及平均熵在整个 \(0,\ldots,d\) 区间一致趋零。该长度来自通用估计，并未声称最优。

**三点对数凸性给出更远的控制。** 注意 \(D_j=R_{j+2}D_jR_{j+2}\)：它支撑在前 \(j+3\) 格，并且消灭此区间上两个全对齐配置。再利用 \(R_j\le R_{j+2}\)，前面的误差改进为
\[
 |\langle D_j-P_jD_jP_j\rangle|
 \le 2\|D_j\|\sqrt{\langle R_j\rangle\langle R_{j+2}\rangle}.
\]
这是将 \(D_j-P_jD_jP_j=R_jD_j+P_jD_jR_j\) 的每个内积都插入 \(R_{j+2}\) 后的柯西不等式。
时间平均再用一次柯西不等式，有
\[
 r_{j+1}\le r_j+2/L+6\sqrt{r_jr_{j+2}}.
\]
令 \(s_j=r_j+2/L\)。因为 \(r_j\) 随 \(j\) 非减，故
\(s_{j+1}\le8\sqrt{s_j s_{j+2}}\)。等价地，
\(j\mapsto\ln s_j+j^2\ln8\) 在整数上凸。
对 \(1,d+1,2d+1\) 三点插值，其中 \(s_{2d+1}\le2\)，得到对 \(L\ge2\) 更强的统一控制
\[
 \overline{|c_d|^2}\le r_{d+1}\le 8^{d^2}\sqrt{2(r_1+2/L)}.
\]
因此若 \(r_1+2/L\to0\)，则整个
\(0\le d=o(\sqrt{\ln(1/(r_1+2/L))})\) 内一致有平均模方和平均熵恢复。这一推论也可以倒过来用于实验或模拟：给定某格正的平均模方下界 \(u_*\)，则场点两格的反向自旋平均概率至少为 \(u_*^2/(2\,8^{2d^2})-2/L\)。

## 8　真实初始不对称度的接近恢复时刻有多稀疏

写 \(\mathcal D_p(t)=h(p)-\Delta_{p,0}(t)\)。当 \(0<p\le1/2\)，有
\[
\mathcal D_p(t)\ge h(p)-h(p-E_p(t))
  \ge\ln[(1-p)/p]E_p(t)+2E_p(t)^2 .
\]
第二步用了 \(h''(x)=-1/[x(1-x)]\le-4\)。因此 \(t\ne0\) 时 \(\mathcal D_p(t)>0\)，所有关于 \(\bar E_p\) 的下界同时给出真实熵损失的窗均下界。

对时间集合 \(A\subset[0,\infty)\) 定义上 Banach 密度
\[
d^*(A)=\limsup_{L\to\infty}\sup_{a\ge0}L^{-1}|A\cap[a,a+L]| .
\]
则对原来两个倾角均有
\[
 d^*\{t:E_p(t)\le\delta\}=o(\sqrt\delta)\qquad(\delta\downarrow0).
\]
**证明。** 节 5 的二时刻界对原两倾角和 \(0\le s\le1/2\) 有 \(E(t)+E(t+s)\ge vs^2/8\)，因为 \((1/2)^2\le 3v/M_5\)。故两个低谷时间若相距至多 \(1/2\)，其距离至多 \(4\sqrt{\delta/v}\)。现在固定任意 \(R>1/2\)。
函数 \(g(s)=\inf_{t\ge0}[E_p(t)+E_p(t+s)]\) 是 Lipschitz 函数（\(|E'|\le1/2\)），由节 4 对每个 \(s>0\) 严格为正。
当 \(2\delta<\min_{1/2\le s\le R}g(s)\) 时，任意长度 \(R\) 的区间中的低谷时刻的直径至多 \(4\sqrt{\delta/v}\)。用这些区间覆盖任意长窗，得到
\(d^*\{E_p\le\delta\}\le 4\sqrt{\delta/v}/R\)。
先取 \(\delta\downarrow0\)，后令 \(R\to\infty\)，即得。若只需要显式常数，始终可用长度 \(1/2\) 的区间给出 \(8\sqrt{\delta/v}\)。
由本节首式，
\[
 d^*\{\mathcal D_{1/2}\le\eta\}=o(\eta^{1/4}),\qquad
 d^*\{\mathcal D_{1/4}\le\eta\}=o(\sqrt\eta).
\]
这允许出现任意晚的单次接近返回，同时控制了此类时刻在所有移动长窗中所占的比例。

如果两个初始熵在同一列 \(t_k\to\infty\) 都被任意逼近，即两个 \(\mathcal D_p(t_k)\to0\)，则节 4 的仍待检验条件可简化：上式强制两个 \(E_p(t_k)\to0\)，且局域混合熵 \(S(\rho_{p,0}(t_k))\to0\)。在同纬度相位混合极限上，单格行列式为 \(p(1-p)(1-|z_p|^2)\)，所以 \(|z_A|=|z_B|=1\)。由节 4 的整数余量，两组真实熵将在任意晚的 \(t_k\) 与 \(t_k+13/2\) 之间重新交叉。

**严格正性的独立谱证明。** 节 3 与节 8 所用的 \(E_p(s)>0\) 也可从伯努利表示直接推出。\(\ker T\) 内的函数在每次有限置换下不变，因而只有常函数。具体地，把任意有均值零的局域函数复制到许多互不相交的坐标块上，各复制与不变函数的内积相同，但其平均的二范数按复制数的平方根倒数趋零。局域函数的稠密性给出所述核。由于 \(B1\ne0\)，亦有 \(\ker H=\{0\}\)。
另一方面，初态的能量谱支撑积聚到零。以各键速率 \(1/2\) 的随机邻位交换标号，记 \(R_u\) 为时间 \([0,u]\) 中访问过端点的不同标号数。伯努利乘积下若这些标号初始都空，Feynman–Kac 势积分为零，于是
\[
 \langle1,e^{-uH}1\rangle\ge\mathbb E[(1-p)^{R_u}]\ge (1-p)^{1+2\sqrt u}.
\]
最后一步中，\(\mathbb ER_u\) 是各初始格的标号在时限内首次命中端点的概率之和，至多为 1 加单位速率整线对称随机游走最大位移的均值，再用 Doob 二阶不等式。
若 \(E_p(s)=0\)，便有 \(e^{-isH}1\in\ker T\)，故该向量是常相位乘以初态。对于 \(s\ne0\)，初态谱支撑将包含于间距 \(2\pi/|s|\) 的格点集；零既无原子又为谱的积聚点，此不可能。这条证明也适用于任意非平凡原倾角，并不依赖先前的贝塞尔传播核和全格点纠缠定理。
