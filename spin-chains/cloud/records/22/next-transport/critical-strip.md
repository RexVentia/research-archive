# 相互作用半线 XXX 链的临界弹道前沿与异常格点计数

以零为端场位置，以格距和交换常数为单位，记时间为 $t$。模型为 $K=n_0+\tfrac12\sum_{j\ge0}(1-\mathrm{SWAP}_{j,j+1})$，初态为 $|a_p\rangle^{\otimes\mathbb N_0}$，其中 $a_p=(\sqrt{1-p},\sqrt p)$。令 $q_j(t)=1-\langle a_p|\rho_j(t)|a_p\rangle$；两种原倾角分别取 $p=1/2,1/4$。以下估计对任一固定的 $0<p<1$ 成立。

**定理。** 给定 $0<\eta<1$，存在与 $D,W$ 无关的 $C_{p,\eta}$，使所有整数 $D\ge1$、所有 $W\ge0$ 满足
\[
 \#\left\{d\in[D,2D]\cap\mathbb Z:\ 
       \sup_{0\le t\le d+W}q_d(t)\ge\eta\right\}
 \le C_{p,\eta}(D^{1/3}+W).                                      \tag{1}
\]
事件指每一格自行选择观测时间。特别是，对任意非负函数 $h(d)=o(d)$，每个固定误差门槛下，直至 $d+h(d)$ 为止曾超过门槛的格点具有自然密度零。在 $0\le t\le d+A d^{1/3}$ 的整个区间中，每个二进尺度 $[D,2D]$ 至多 $O_{p,\eta,A}(D^{1/3})$ 格异常。此处的幂是异常个数的上界，无法由它定位实际反转前沿。

**原两倾角的熵差。** 记 $G_d=\Delta_{1/2,d}-\Delta_{1/4,d}$、$G_*=\log2-h_2(1/4)$，$h_2$ 为自然对数的二元熵。迹距离满足 $T(\rho_{p,d},|a_p\rangle)\le\sqrt{q_{p,d}}$。给定 $\zeta>0$，取足够小的 $\eta$ 使 $\sqrt\eta\le1/2$ 且 $4h_2(\sqrt\eta)<\zeta$。对实际状态及其去相干状态应用单比特熵连续性，再对两种倾角作并集，得到
\[
 \#\{D\le d\le2D:\sup_{0\le t\le d+W}|G_d(t)-G_*|\ge\zeta\}
       =O_{\zeta}(D^{1/3}+W).                                     \tag{2}
\]
另外，已有的球帽界给出 $q_{1/2,d},q_{1/4,d}\le1/128\Rightarrow G_d>0.013$ nat。因此式 (1) 以 $\eta=1/128$ 即可直接排除绝大多数格点在这一时段的瞬时反转。对 $D\le d\le2D$ 取 $W=\sup_{D\le x\le2D}h(x)=o(D)$，在各二进尺度求和即得所述自然密度结论。

## 证明

用两个原模型的先验估计。对任意时刻有
\[
 \sum_j j^2q_j(t)\le\sqrt{2p}\,t+\tfrac52p t^2.
\]
对 $0<t\le d$ 还有
\[
 q_d(t)\le e^{-2I(d,t)},\qquad I(d,t)\ge
        \frac{2\sqrt2}{3}\frac{(d-t)^{3/2}}{\sqrt d}.
\]
前者来自交换能量守恒，后者来自最右缺陷位置的指数权。推导分别在原项目的 old-cert/challenge-audit/moment-proof.md 和 shortpaper-ray/results.md 中。第一式推出在 $D/2\le t\le3D$ 时 $\sum_{j\ge D/4}q_j(t)\le M_p$，可统一取 $M_p=48\sqrt{2p}+360p+1$。第二式推出若 $d\in[D,2D]$ 且 $q_d(t)\ge\eta$，必有 $t\ge d-a_\eta D^{1/3}$，其中 $a_\eta=2^{1/3}(3\log(1/\eta)/(4\sqrt2))^{2/3}$。

令 $I_j$ 为流向 $j+1$ 的倾斜基底缺陷流。在键的单缺陷子空间，交换哈密顿量的非对角元为 $-1/2$；流的期望是约化态的 $01,10$ 矩阵元的虚部（随约定可有负号）。由正定性，
\[
 |I_j|\le\sqrt{q_jq_{j+1}}
      =\tfrac12(q_j+q_{j+1})-\tfrac12(\sqrt{q_j}-\sqrt{q_{j+1}})^2.       \tag{3}
\]
在 $j\ge1$ 有 $\dot q_j=I_{j-1}-I_j$，所以 $|\dot q_j|\le2$。

取光滑非减函数 $f$，在 $(-\infty,-2]$ 等于零，在 $[2,\infty)$ 等于一，在 $[-1,1]$ 有 $f'\ge c>0$。设 $f_j(t)=f((j-t)/L)$ 并记 $M_f(t)=\sum_j f_j(t)q_j(t)$。若 $D$ 大且 $1\le L\le D/16$，则当 $D/2\le t\le3D$ 时，$f_j$ 为非零处皆有 $j\ge D/4$，从而 $0\le M_f\le M_p$。端场对这一权重的导数贡献为零。离散分部求和并用式 (3) 得
\[
 \dot M_f\le\sum_j\Big[\tfrac12(f_{j+1}-f_{j-1})
                   -L^{-1}f'((j-t)/L)\Big]q_j
  -\tfrac12\sum_j(f_{j+1}-f_j)(\sqrt{q_{j+1}}-\sqrt{q_j})^2 .
\]
方括号范数至多 $\|f'''\|_\infty/(6L^3)$，且只有 $|j-t|\le2L+1$ 的项可以非零。对此项可用外区总质量 $M_p$。在 $|j-t|\le L-1$ 上，$f_{j+1}-f_j\ge c/L$。因此可积出
\[
 \int_{D/2}^{3D}\sum_{|j-t|\le L-1}(\sqrt{q_{j+1}(t)}-\sqrt{q_j(t)})^2\,dt
       \le C_p(L+D/L^2).                                          \tag{4}
\]
全部运算可以先在右端远于 $3D+2L+2$ 的有限开链上进行。两条先验对体积一致，式 (4) 的左侧在固定 $D,L$ 只用有限多个格点，故可对局部动力学取热力学极限。

对式 (1) 左侧每一格取见证时刻 $t_d$，满足 $d-a_\eta D^{1/3}\le t_d\le d+W$。取 $b=\eta/8$ 与固定整数 $r>8M_p/\eta+1$。在 $|s-t_d|\le b$ 有 $q_d(s)\ge\eta/2$。当 $D$ 大且此区间包含在 $[D/2,3D]$ 时，$d$ 至 $d+r$ 之间必有一点 $k$ 满足 $q_k(s)\le\eta/8$，否则总质量超过 $M_p$。由 Cauchy–Schwarz，
\[
 \sum_{j=d}^{d+r-1}(\sqrt{q_{j+1}(s)}-\sqrt{q_j(s)})^2
      \ge (\sqrt{\eta/2}-\sqrt{\eta/8})^2/r=\eta/(8r).
\]
取 $L=\lceil W+(a_\eta+1)D^{1/3}+r+b+3\rceil$。以上每个时空矩形都在式 (4) 的范围内。各空间区间按不同 $d$ 计，每条键的重数至多 $r$。积分、求和后，异常格点总数至多常数倍 $L+D/L^2=O_{p,\eta}(D^{1/3}+W)$。当该 $L>D/16$ 时，若 $D$ 大到只依赖 $p,\eta$，则 $W\ge D/32$，可用平凡上界 $D+1$；其余有限个 $D$ 由扩大常数处理。证毕。

单独使用二阶矩只能控制同一时刻的异常格数；一枚窄脉冲依次扫过许多格点在逻辑上仍可能。式 (3) 说明在最大流速附近，局域浓集会消耗可定量计数的流量，因而式 (1) 能对不同时刻的首次事件计数。固定格点无限晚时排序和在 $t\gg d$ 首次出现负号的可能性仍待解决。
