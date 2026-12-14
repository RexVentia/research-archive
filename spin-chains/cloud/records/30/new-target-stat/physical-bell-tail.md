# 原制备局域纠缠在晚时的根号时间对数界

取原来的半线 $H=T+n_0$、原积态 $\Omega_p$、$0<p<1$、$D_{p,d}(t)=\det\rho_{p,d}(t)$。$D$ 也是两份相同制备在格点 $d$ 测得局域单态的概率。以下结论直接针对原动力学，无辅助参考臂。记 $b_p=\sqrt{2/\pi}\log(1/(1-p))$。

**结论。** 对每个固定的 $d$，
\[
 \limsup_{s\to\infty}\frac1{\pi\sqrt{s}}
 \int_{\mathbb R}\frac{s}{s^2+t^2}\log\frac1{D_{p,d}(t)}\,dt
 \le 4 b_p .
\]
特别地，每个 $a>2\sqrt2 b_p$ 均有任意晚的 $t$ 满足 $D_{p,d}(t)>e^{-a\sqrt t}$。其逆否证明用 $D_{p,d}(-t)=D_{p,d}(t)$ 和 $\pi^{-1}\int_{\mathbb R}|u|^{1/2}/(1+u^2)\,du=\sqrt2$。局域混合熵也间接受约束，例如 $S(\rho)\ge -\log\operatorname{tr}\rho^2=-\log(1-2D)\ge 2D$。各格的相干仍可很小，定理没有决定原熵差 $G_d=\Delta_A-\Delta_B$ 的符号。

有常数 $C_p$ 使任意充分大的 $T$、任意 $0\le d\le T/2$ 都有
\[
 \frac1T\int_T^{2T}\log\frac1{D_{p,d}(t)}\,dt
 \le C_p(\sqrt T+d+1).
\]
例如 $d\le\sqrt T$ 时，每个区间 $[T,2T]$ 都有至少一半长度同时满足两种原制备的 $D_{p,d}\ge e^{-C\sqrt T}$，常数可通过对两套对数和用 Markov 界取得。这里一个格点可随 $T$ 移动，不能据此把“逐格”改为整个区块所有格点同时。

## 用一个 Bell 子式约束真实行列式

在初态转作全 0 的基底中写 $a_I(z)=\langle I,e^{-izH}\Omega_p\rangle$，$j=\max(1,d)$，$v=p(1-p)$，取 $B_j=a_\emptyset a_{0j}-a_0a_j$。实轴上由振幅矩阵的 Gram 行列式展开，$|B_j(t)|^2\le D_{p,d}(t)$，对 $d=0$ 可用同一子式。$\Im z<0$ 时 $e^{-izH}$ 收缩，子式是有界解析函数且 $|B_j|\le1$。只要 $B_j(-is)\ne0$，半平面 Poisson–Jensen 不等式给
\[
 \frac1\pi\int_{\mathbb R}\frac{s}{s^2+t^2}\log\frac1{D_{p,d}(t)}\,dt\le -2\log |B_j(-is)|.
\]
可先用 $\max(\log|B_j|,-M)$ 作有界次调和函数再单调取极限。

如 marked-ramsey.md 所述，$S_s$ 是曾被端点钟观察过的初始标签集合，等分布于起始全空、边界速率 1 注入的对称排斥过程的占据集。设
\[
 F_s(\boldsymbol z)=\mathbb E\prod_{i\in S_s}z_i,\quad q=1-p .
\]
以下导数 $F_i,F_{ij}$ 与 $F$ 皆在各坐标等于 $q$ 处取值，$F=Z_p(s)=\langle\Omega_p,e^{-sH}\Omega_p\rangle$。有限体积先计算再取极限。各上述导数是有界事件乘积的期望，图形构造在任何固定有限时间只访问有限多初始标签。伯努利 $p$ 表示中，每次单格基底翻转对应乘 $(x_i-p)/\sqrt v$。若初始标签 $i$ 未被标记，其中心化占据独立均值为零；若标记，生存迫使 $x_i=0$。从而
\[
 a_\emptyset(-is)=F,\qquad a_i(-is)=-\sqrt v\,F_i,\qquad
 a_{ij}(-is)=vF_{ij},\qquad B_j(-is)=-v R_{0j},
 \quad R_{ij}=F_iF_j-FF_{ij}.
\]

## 沿边界一排的严格 Rayleigh 不等式

排斥过程的生成多项式是实稳定的。有限链先按各单键交换和边界注入作 Lie–Trotter 分裂。单键交换为部分对称化，保持稳定性（Borcea、Brändén、Liggett, *JAMS* 22, 2009, 定理 4.20）。单独注入在时间 $u$ 使 $a+z_0 b$ 变为 $e^{-u}a+z_0[b+(1-e^{-u})a]=c(z_0)F(z_0/c(z_0),\ldots)$，$c(z)=e^{-u}+(1-e^{-u})z$。Möbius 变换保上半平面，故亦保持稳定。极限仍为非零稳定多项式。固定其余正实坐标后，对二元实稳定多项式 $A+Bx+Cy+Dxy$ 检验上半平面 Möbius 变换即可得 $BC-AD\ge0$，故所有 $R_{ij}\ge0$。参考文献 DOI 10.1090/S0894-0347-08-00618-8。

在齐次点 $q$，交换一条只含指标对 $i,j$ 中一个指标的键，给 $R_{ij}'$ 贡献 $(R_{kj}-R_{ij})/2$，$k$ 是与 $i$ 交换的新位置。若键恰好连接二指标，则贡献 $(F_i-F_j)^2/2$。若键与二者不交则无贡献。在含 0 的对 $(0,j)$，上面的单点注入变换使 $R_{0j}$ 精确乘 $e^{-u}$，因为它是关于 $z_0,z_j$ 的二乘二行列式，且与这两个变量的求值无关。因此对于边界至每个格点的这一排行列式，
\[
 R'_{01}\ge-\tfrac52 R_{01}+\tfrac12(F_0-F_1)^2,\qquad
 R'_{0j}\ge-\tfrac52R_{0j}+\tfrac12 R_{0,j-1}\quad(j\ge2).
\]
对足够长的有限链成立。从 $R_{ij}(0)=0$ 积分迭代再取半线极限得
\[
 R_{0j}(s)\ge \int_0^s e^{-5(s-u)/2}
 \frac{[(s-u)/2]^{j-1}}{(j-1)!}\,\frac{(F_0(u)-F_1(u))^2}{2}\,du.\tag{1}
\]
对 $u\le1/4$，$F_0\ge ue^{-3u/2}$ 来自恰有一次注入钟响且第一条键不交换，$F_1\le u^2/2$ 因为至少需要各有一次独立的注入钟和第一条键的交换钟。故 $F_0-F_1\ge u/2$，从 (1) 得
\[
 R_{0j}(1)\ge \frac{e^{-5/2}}{1536}\frac{(3/8)^{j-1}}{(j-1)!}.
\]
代入 Poisson 不等式即给固定时间权的空间首项上界 $2\pi\log((j-1)!)+O_p(j)$。

## 晚虚时间梯度用一个总能量谱锁定

令 $W=F-qF_0$，即未染色的站点 0 对总配分函数的贡献。直接对两个函数用生成元，所有体交换在齐次点的 $F$ 上作用为零，且在 $F_0$ 上只剩第一条键。于是
\[
 F'=-pW,\qquad F_0'=W+(F_1-F_0)/2.
\]
消去 $W$、$F_0$，利用 $Z_p=F$ 的正能量谱表示，得到对任意 $s>0$ 的恒等式
\[
 F_0-F_1=\frac{2}{pq}\int_0^\infty
       \lambda(1-\lambda)e^{-s\lambda}\,d\mu_p(\lambda).
\]
已有微观界 $e^{\log q\,H_*(s)}\le Z_p(s)\le e^{-pH_*(s)}$，$H_*(s)=\mathbb E|X_s|\sim\sqrt{2s/\pi}$，$X_s$ 为总率 1 整线游走。由 $Z_p$ 的完全单调性，对固定充分大的 $K$，
\[
 -Z_p'(s)\ge [Z_p(s)-Z_p(Ks)]/[(K-1)s]\ge e^{-(b_p+\epsilon)\sqrt s}
\]
对任意 $\epsilon>0$ 最终成立。在上式的谱积分上限制到 $\lambda\le1/2$，保留至少 $-Z_p'/2$ 并扣除 $O(e^{-s/2})$，因为原能量二阶矩为 $p$。因此每个 $b'>b_p$ 都有 $F_0(s)-F_1(s)\ge e^{-b'\sqrt s}$ 对所有充分大的 $s$ 成立。取 (1) 中 $s-u\in[1/2,1]$，得每个固定 $j$ 的 $\limsup_s[-\log R_{0j}(s)]/\sqrt{s}\le2b_p$。结合 $|B_j|=vR_{0j}$ 和 Poisson 界得第一结论。更一般在 $j\le s/2$ 时，在 $s-u\in[j-1/2,j]$ 积分，因 $j-1/2\ge j/2$、$(j-1)!\le j^{j-1}$，得 $R_{0j}(s)\ge e^{-C_p(\sqrt s+j)}$。在 $s=T,\ t\in[T,2T]$ 时 Poisson 核至少 $1/(5\pi T)$，得声明的区间估计。

**附带的严格负相关。** 对每个 $i<j$ 和所有 $s>0$，齐次权 $q^{N_s}$ 倾斜后的排斥过程的 $i,j$ 占据协方差严格为负。它等于 $-q^2 R_{ij}/F^2$。已知 $R_{0j}>0$ 来自 (1) 及靠近零时的源。当 $i,j>0$ 时注入对 $R_{ij}'$ 的贡献为 $(q-1)(2R_{ij}-q\partial_0 R_{ij})$，这是 $F$ 的注入生成元 $(z_0-1)(F-z_0\partial_0F)$ 的乘积法则。若 $R_{ij}(s)=0$，因 $R_{ij}$ 随时间非负且 $s>0$，时间导数为零。因为稳定性给 $R_{ij}\ge0$ 对变化的实坐标 $z_0$ 也成立，空间导数 $\partial_0R_{ij}$ 亦为零。此时该对指标所有邻接交换的贡献都非负，包括左移 $i$ 的一项 $R_{i-1,j}/2$，故 $R_{i-1,j}=0$。反复左移与 $R_{0j}>0$ 矛盾。对半线的变量 $z_0$ 只在 $q$ 附近实变即可，有限链导数的有界局部期望表示给出极限所需的可微性。

## 更精确的虚时间结果：每对固定格点的负相关恰为逆时间量级

记 $\mathbb Q_s$ 为按 $q^{N_s}/Z_p(s)$ 重加权的排斥过程。对所有固定 $0\le i<j$，有
\[
 -\operatorname{Cov}_{\mathbb Q_s}(\xi_i,\xi_j)
   =q^2R_{ij}(s)/Z_p(s)^2=\Theta_{p,i,j}(1/s).
\]
特别地每格前面选定的 Bell 子式满足
\[
 -2\log |B_j(-is)|=-4\log Z_p(s)+2\log s+O_{p,j}(1).
\]
这给真实时间 Poisson 对数均值一个可以用测得的 $Z_p$ 直接代入的上界。

令 $\Phi(s)=-\log Z_p(s)$，它是凹的递增函数，并且 $c\sqrt s\le\Phi(s)\le C\sqrt s$ 在充分晚时成立。由
\[
 \frac{\Phi(Ks)-\Phi(s)}{(K-1)s}\le\Phi'(s)\le\Phi(s)/s
\]
取固定充分大的 $K$，得到 $\Phi'(s)=\Theta_p(s^{-1/2})$。从上一节的谱梯度恒等式，在 $\lambda\le 1/2$ 上用 $\lambda/2\le\lambda(1-\lambda)\le\lambda$，其余贡献由二阶矩作指数小误差，得到 $F_0-F_1=\Theta_p(Z_p(s)/\sqrt s)$。把该界用于 (1) 的最后单位时间，得 $R_{0j}\ge c_{p,j}Z_p(s)^2/s$。

记 $W_i=\mathbb E[q^{N_s}(1-\xi_i)]$。已知 $W_0/Z_p=\Phi'/p=\Theta_p(1/\sqrt s)$。对任意固定 $i$，在接下来一个单位时间要求无注入钟响，并要求位于 $i$ 的交换标签走到 0，此事件的条件概率为与颜色构型无关的常数 $c_i>0$。在此事件上 $N$ 守恒，同时 $i$ 的空穴变为 0 处的空穴。这给出 $W_0(s+1)\ge c_iW_i(s)$，故任何固定位置的空穴边际 $W_i/Z_p\le C_i/\sqrt s$。反向选择标签亦得同阶下界。因为两个空穴同时出现的概率非负，
\[
 -\operatorname{Cov}_{\mathbb Q_s}(\xi_i,\xi_j)
   \le \mathbb Q_s(\xi_i=0)\mathbb Q_s(\xi_j=0)\le C_{p,i,j}/s.
\]
至此得到所有指标对的上界以及含端点指标对的匹配下界。

对 $0<i<j$，把齐次点的 $z_0$ 单独改成 $x$，写 $R(x)=F_i(x)F_j(x)-F(x)F_{ij}(x)$。这在 $x\in\mathbb R$ 上是非负、次数至多二的实多项式，设二次项为 $A\ge0$。把 $x$ 改为 $q\pm q/2$，倾斜分布的概率密度相对 $\mathbb Q_s$ 的变化始终在常数倍内，因此上面的两空穴估计在两个新点亦给 $R(q\pm q/2)\le C Z_p^2/s$。取中心差分得 $A\le C'Z_p^2/s$。非负二次式满足 $|R'(q)|\le2\sqrt{A R(q)}$，故注入生成元中涉及的 $|\partial_0R_{ij}|\le C Z_p\sqrt{R_{ij}/s}$。此处的 $R'$ 表示场变量导数。

最后定义 $r_{ij}(s)=sR_{ij}(s)/Z_p(s)^2$。它与时间导数均存在。对内点指标，体交换的生成元贡献包含 $R_{i-1,j}/2$、若干非负项及至多数条键的负对角项。结合准确的注入贡献 $(q-1)(2R_{ij}-q\partial_0R_{ij})$，并注意缩放系数 $s/Z_p^2$ 随时间非减，得晚时不等式
\[
 \frac{d r_{ij}}{ds}\ge\tfrac12 r_{i-1,j}
                 -C_{p,i,j}(r_{ij}+\sqrt{r_{ij}}).
\]
固定 $j$ 后从 $i=0$ 归纳。若 $r_{i-1,j}\ge c>0$ 已在充分晚时成立，取 $\delta>0$ 使 $C(\delta+\sqrt\delta)<c/4$。当 $r_{ij}\le\delta$ 时导数至少 $c/4$，有限时间后 $r_{ij}\ge\delta$ 并保持此性质。由此前的上界完成两侧估计。

**空穴边际的准确空间比。** 存在更精确的局部极限
\[
 W_j(s)/W_0(s)\longrightarrow 2j+1\qquad(s\to\infty,\ j\text{ 固定}).
\]
为说明时间导数的误差量级，对热倾斜谱 $e^{-s\lambda}d\mu_p/Z_p$，有二阶能量矩 $Z_p''(s)/Z_p(s)=O(1/s)$。事实上 $Z_p(s/2)/Z_p(s)\le e^{C\sqrt s}$，在 $\lambda>A/\sqrt s$ 上拆出 $e^{-s\lambda/4}$ 并利用 $\sup_{\lambda\ge0}\lambda^2 e^{-s\lambda/4}=O(s^{-2})$，取充分大的 $A$ 即得。故 $|W_0'|=Z_p''/p=O(Z_p/s)$，$W_0(s+u)/W_0(s)\to1$ 对有界 $u$ 一致。又由端点梯度式得 $W_1=3W_0+2W_0'$。

在 $j>0$，加权空穴满足 $W_j'=(W_{j-1}+W_{j+1}-2W_j)/2-pW_{0j}$，其中 $W_{0j}=\mathbb E[q^{N_s}(1-\xi_0)(1-\xi_j)]\le W_0W_j/Z_p=O_j(Z_p/s)$，不等号来自 Rayleigh 性。对任意 $s_n\to\infty$，在每个有界的 $u$ 区间上，$W_j(s_n+u)/W_0(s_n)$ 对每个固定 $j$ 一致有界且等度连续，后者由该方程与邻点界推出。对角抽子列后各局部极限 $v_j(u)$ 都满足 $v_0=1,v_1=3$ 及 $v_j'=(v_{j-1}+v_{j+1}-2v_j)/2$。由 $v_1$ 为常数先求出 $v_2=5$，逐次递推即得 $v_j\equiv 2j+1$。每个子列的极限相同，故全极限存在。
