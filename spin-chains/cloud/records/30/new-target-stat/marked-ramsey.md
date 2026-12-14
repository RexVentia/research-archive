# 带标记的虚时间过程与实时间两侧振幅下界

固定原制备 $p_A=1/2,p_B=1/4$，半线生成元 $H=T+n_0$，$T=\sum_{j\ge0}(I-P_{j,j+1})/2$。时间单位与原稿相同。这里证明有关两种可独立实施的 Ramsey 读出的结论。原稿里的 $G_d$ 是没有辅助比特的格点约化态熵差。它的晚时定号问题仍然开放。

## 任意固定格点及固定相位

在分支之一静止、另一分支演化的原边界 Ramsey 实验中，令 $C_{p,d}(t)=\langle\Omega_p,(n_d-p)e^{-itH}\Omega_p\rangle$。一个与 $p$ 无关的两结果测量可用另一份静止同制备的参考链实现，读出相位为 $\phi$ 时给 $P_{p,d,\phi}=(1+\operatorname{Re}(e^{i\phi}C_{p,d}))/2$，见 ramsey-crossings.md。定义
\[
 b=\sqrt{2/\pi}\log(4/3)=0.229537\ldots .
\]
对每个固定 $d\ge0$、$\phi\in\mathbb R$ 和 $a>b$，在任意时间截点后均存在 $t_+,t_-$ 使得
\[
  P_{A,d,\phi}(t_+)-P_{B,d,\phi}(t_+) > e^{-a\sqrt{t_+}},\qquad
  P_{B,d,\phi}(t_-)-P_{A,d,\phi}(t_-) > e^{-a\sqrt{t_-}} .
\]
这是沿两组时刻的下界，$b$ 是证明给出的充分常数，真实振幅或可更大。

**微观恒等式。** 固定交换钟和边界观察钟，记在观察声响时曾处于边界的初始标签集合为 $S_s$，$N_s=|S_s|$。在伯努利 $p$ 表示中，初态矢量是常函数。Feynman–Kac 与独立的初始占据给出
\[
 V_{p,d}(s):=C_{p,d}(-is)
    =-p\,\mathbb E[\mathbf1_{\{d\in S_s\}}(1-p)^{N_s}].
\]
事实上若 $d\notin S_s$，中心化的初始占据与存活事件独立。若 $d\in S_s$，整个存活事件要求初始标签 $d$ 未被占据。有限时间可先对有限链证明，再取半线极限。把每条交换轨迹与钟响次序倒放，$S_s$ 的分布就是空初态、在站点 0 以速率 1 注入的对称排斥过程在 $s$ 时的占据集。因而 $m_d(s)=\Pr(d\in S_s)=\Pr(|X_s|>d)$，$H_*(s)=\mathbb E N_s=\mathbb E|X_s|$，$X_s$ 是左右各以速率 $1/2$ 跳动的整线随机游走。无标记存活概率 $Z_p(s)=\mathbb E(1-p)^{N_s}$ 介于 $e^{\log(1-p)H_*}$ 与 $e^{-pH_*}$ 之间。后一个界的排斥比较证明见 ramsey-crossings.md 与原来的 latebound/low_energy.md。

条件 Jensen 和 $\mathbb E[N_s\mid d\in S_s]\le H_*/m_d$ 给出
\[
 |V_{B,d}(s)|\ge p_B m_d\exp[-\log(4/3)H_*/m_d],\qquad
 |V_{A,d}(s)|\le p_A\exp(-p_A H_*).
\]
固定 $d$ 时，$m_d\to1$，$H_*/\sqrt{s}\to\sqrt{2/\pi}$。因为 $\log(4/3)<1/2$，对每个 $b'>b$，$V_d=V_{A,d}-V_{B,d}$ 在所有充分大的 $s$ 上满足 $V_d(s)\ge e^{-b'\sqrt s}$。同样，在 $d\le0.4\sqrt s$ 的范围 $m_d\ge\Pr(|Z|>0.4)+o(1)>0.68$，$Z$ 是标准正态，因此该扩散范围内 $V_d$ 最终一致为正。

**由虚时间到每种实时间相位。** 设 $\nu$ 为 $C_A-C_B$ 的实有符号谱测度，
$\Xi(s)=\int e^{-s\lambda}|d\nu|(\lambda)$。对交叉谱测度的总变差使用加权谱 Cauchy–Schwarz，得
\[
 \Xi(s)\le\sum_p\|(n_d-p)\Omega_p\|\,Z_p(2s)^{1/2}.
\]
因此 $\Xi(s)\le C e^{-c\sqrt s}$，所有逆能量矩都存在。设 $f_\phi(t)=\operatorname{Re}(e^{i\phi}(C_A-C_B)(t))$，则对每个整数 $k\ge0$，
\[
 \lim_{x\downarrow0}\int_0^\infty t^ke^{-xt} f_\phi(t)\,dt
 =\cos(\phi-(k+1)\pi/2)\int_0^\infty s^k V_d(s)\,ds .
\]
先在 $x>0$ 用 Fubini 积分得 $k!/(x+i\lambda)^{k+1}$，利用逆矩支配收敛令 $x\downarrow0$，再对 $s^k e^{-s\lambda}$ 积分即得。对每个 $b'>b$，右边未乘余弦的积分在充分高阶至少为 $(2k+1)!/(b')^{2k+2}$，因为 $\int_0^\infty s^ke^{-b'\sqrt s}ds=2(2k+1)!/(b')^{2k+2}$，固定短区间总误差仅为 $O(S^{k+1})$。任一固定相位均有两列相差模四的 $k$，余弦分别 $\ge1/\sqrt2$ 及 $\le-1/\sqrt2$。若 $f_{\phi,+}$ 或 $f_{\phi,-}$ 在充分晚时被 $e^{-a\sqrt t}$ 控制，取 $b<b'<a$，相应 Abel 矩的该侧最多为 $O(T^{k+1})+2(2k+1)!/a^{2k+2}$，与上式矛盾。对于实际概率差的因子 $1/2$，先以 $b<a_0<a$ 证明再吸收常数。

## 边界相位门给出真实辅助比特熵交叉

在激活场的一臂、演化之前施加 $Z_0=2n_0-I$，其余演化不变。静止分支不加门。对辅助比特测 $\sigma_x$ 的均值为
\[
 f_p(t)=\int(2\lambda-1)\cos(t\lambda)\,d\mu_p(\lambda),
 \qquad \mu_p(E)=\|1_E(H)\Omega_p\|^2 .
\]
这是因为 $Z_0\Omega_p=(2H-I)\Omega_p$。在 $t=0$，$f_A=0,f_B=-1/2$，初始差为 $1/2$。对辅助比特使用同一物理信道
\[
 \Lambda(\rho)=\tfrac12|+\rangle\langle+|\operatorname{tr}\rho+
                 \tfrac12\mathcal D_x(\rho),
\]
其中 $\mathcal D_x$ 是 $x$ 基去相干。输出的 Bloch 矢量为 $((1+f_p)/2,0,0)$，故其关于通常 $z$ 旋转的熵不对称度为
\[
 \mathcal A_p(t)=\log 2-h_2((3+f_p(t))/4).
\]
初始差为 $h_2(5/8)-h_2(3/4)>0$。对每个 $a>b$，在任意时间截点后都有实际时刻 $t_+$ 和 $t_-$，分别使 $\mathcal A_A-\mathcal A_B>e^{-a\sqrt{t_+}}$ 与 $\mathcal A_B-\mathcal A_A>e^{-a\sqrt{t_-}}$。所以这一固定协议的辅助比特熵排序交叉无穷多次。

为证明振幅下界，改取 $d\nu=(2\lambda-1)(d\mu_A-d\mu_B)$。其变差的 Laplace 变换仍为 $O(e^{-c\sqrt s})$，因为 $\int(2\lambda-1)^2d\mu_p=1$，再用同一个 Cauchy–Schwarz 界。设 $Q_p(s)=\int(1-2\lambda)e^{-s\lambda}d\mu_p$。对任意固定 $0<\delta<1/2$，
\[
 Q_B(s)\ge (1-2\delta) Z_B(s)-C_\delta e^{-s\delta},\qquad
 Q_A(s)\le Z_A(s).
\]
第一式在 $\lambda\le\delta$ 直接比较，在余下区域用总能量均值 $p_B$ 控制误差。于是 $V=Q_B-Q_A\ge e^{-b'\sqrt s}$ 对每个 $b'>b$ 最终成立，与上一节同一逆矩证明给出 $f_A-f_B$ 的两侧下界。

熵继承相同的充分常数 $b$。令 $r_p=\int|2\lambda-1|d\mu_p$。Cauchy–Schwarz 给 $r_p\le1$。若等号成立，则 $|2\lambda-1|=1$ 几乎处处，推出谱只在 $\{0,1\}$。事实上
\[
 \|(H^2-H)\Omega_p\|^2=\|T n_0\Omega_p\|^2=p(1-p)/2>0,
\]
最后一步只涉及键 $(0,1)$。这给出 $|f_p(t)|\le r_p<1$，熵函数在两个 $f_p$ 取值的共同紧区间上有严格正的最小导数。均值定理和 $b<a_0<a$ 即证结论。

**保持辅助比特 $U(1)$ 的实现。** 上述信道对 $|+\rangle$ 输入的结果，可由全程对辅助比特 $z$ 旋转协变的协议实现。取与 $p$ 无关的一个经典随机设置。以 $1/2$ 的概率两臂均只按 $T$ 演化，以 $1/4$ 的概率仅在 $|0\rangle$ 臂实施相位门和边界淬火，余下 $1/4$ 的概率把激活臂改为 $|1\rangle$。互换臂得到复共轭干涉振幅。三个设置平均以后，对任意辅助输入 $\rho$ 的有效信道都保持 $z$ 基占据并使非对角元乘 $\gamma_p(t)=(1+f_p(t))/2$。这一去相位信道不会使 $z$ 对角输入产生相干。从一次准备的 $|+\rangle$ 出发，其输出与上面 $\Lambda$ 方案完全相同。两种制备共用全部概率、初始探针与操作。

**任意格点的连通熵读出。** 同一协变构造还可把上一节的连通信号转成实际辅助熵。在要激活的单臂中，演化结束时以等概率施加 $Z_d=2n_d-I$ 或 $-\widetilde Z_d$，后者施加在独立、静止、同制备的参考链上。两种支路重叠的平均为 $[\langle Z_de^{-itH}\rangle-(2p-1)\langle e^{-itH}\rangle]/2=C_{p,d}(t)$。加入固定臂相位 $\phi$，再随机互换激活臂并按前述概率设置空闲臂，最终去相位系数为 $(1+\operatorname{Re}(e^{i\phi}C_{p,d}))/2$。由于 $|C_{p,d}|\le\sqrt{p(1-p)}\le1/2$，熵关于该实读数的斜率有与 $d$ 无关的正下界。因此逐格的两侧振幅结论和有限见证窗对这一真实辅助熵均成立。$t=0$ 两个连通读数均为零，如需每格在短正时间具有同一初始方向，可按 ramsey-crossings.md 的 $t^{d+1}$ 首项为该格选一个固定相位，使 A 严格大于 B。

**与原稿的区别。** 相位门把原来的单侧总能量谱转换成辅助比特的相干。所比较的是同一装置输出的 $U(1)$ 熵不对称度，初始方向也是原稿中的 A 大于 B。比较的 $t=0$ 指相位门已施加、淬火演化刚开始的时刻；若再溯前到施加相位门之前，两份探针都处于 $|+\rangle$。原制备的链单格熵没有相位门和静止参考分支，仍涉及双侧能量差谱；此协议不判定原来的 $G_d$。

## 统一的有限见证窗口

对上面的连通格点概率，存在绝对常数 $C$，使任何 $d\ge 0,R\ge0$ 及固定相位均可在
\[
 [R,\exp\{C(d+1+\sqrt R)\}]
\]
内找到两个相反排序的时刻，各自的概率差模长至少 $\exp[-C(d+1+\sqrt R)^2]$。这里的界保守，并不预测实际交叉时间。

由跳数的二、四阶矩有 $\mathbb E X_s^2=s$、$\mathbb E X_s^4=3s^2+s$，故当 $s\ge1$，$\sqrt{s}/2\le H_*(s)\le\sqrt{s}$。Fourier 反演，利用 $1-\cos\theta\ge2\theta^2/\pi^2$，给 $\sup_j\Pr(X_s=j)\le\sqrt{\pi/(8s)}\le1/\sqrt s$。若 $L_d=1600(d+1)^2$、$s\ge L_d$，则 $m_d\ge3/4$、$H_*\ge20$，所以条件 Jensen 的界给
\[
 V_d(s)\ge\tfrac3{16}e^{-0.4H_*}-\tfrac12 e^{-0.5H_*}
      \ge \tfrac1{16}e^{-\sqrt s/2}.
\]
在所有 $s$ 上则有 $|V_d|\le2$ 及 $\Xi(s)\le C_1 e^{-c_1\sqrt s}$，常数与 $d$ 无关。由此对 $k\ge 200(d+1)$，在 $[k^2,2k^2]$ 上作下界、在 $[0,L_d]$ 上扣除可能的负贡献，得
\[
 J_k=\int_0^\infty s^kV_d(s)ds
 \ge k^{2k+2}e^{-k}/16-2L_d^{k+1}/(k+1)
 \ge (k^2/4)^k .
\]
最后一步可用 $L_d\le k^2/25$ 对所有 $k\ge200$ 验证。

设 $I_k(x)=\int t^k e^{-xt}f_\phi(t)dt$，$I_k(0)$ 表示上面的 Abel 极限。沿 $x\ge0$ 积分谱乘子导数得
\[
 |I_k(x)-I_k(0)|\le x(k+1)!\int \lambda^{-k-2}|d\nu|
    =x\int s^{k+1}\Xi(s)ds
    \le 2x C_1(2k+3)!/c_1^{2k+4}.
\]
取足够大的绝对常数 $A$ 和 $x=e^{-Ak}$，由阶乘界可使此误差至多 $J_k/8$。取 $k\ge200(d+1+\sqrt R)$，并在连续四个整数中选给定余弦符号且模长至少 $1/\sqrt2$ 的一个。$[0,R]$ 的绝对贡献至多 $2R^{k+1}/(k+1)\le J_k/8$。在 $S=e^{2Ak}$ 以后，绝对贡献至多 $2e^{-xS/2}k!(2/x)^{k+1}\le J_k/8$，增大 $A$ 即可同时适用于所有 $k\ge200$。于是 $[R,S]$ 上对应符号的加权积分至少 $J_k/4$。区间权重的总质量至多 $k!x^{-k-1}$，故存在该符号的时刻，其 $|f_\phi|\ge J_kx^{k+1}/(4k!)\ge e^{-C k^2}$。对另一符号在同四个整数中重选即可，概率换算的 $1/2$ 亦可并入常数。
