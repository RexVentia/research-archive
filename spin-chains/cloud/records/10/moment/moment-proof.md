# 相互作用 XXX 链的全时空约束与弹道射线晚时排序

半线或双向链的扰动放在格点 0，时间为 \(\theta=Jt\)，哈密顿量为 \(K=n_0+\sum_j h_j\)，其中 \(h_j=(I-\mathrm{SWAP}_{j,j+1})/2\)。制备是原稿中的全链均匀倾斜纯态，单点矢量为 \(|a_p\rangle=\sqrt{1-p}|0\rangle+\sqrt p|1\rangle\)，两组为 \(p_A=1/2,p_B=1/4\)。本文的“缺陷”相对于各自的初态定义。设
\[
 d_j=I-|a_p\rangle\langle a_p|_j,\qquad
 q_{p,j}(\theta)=\langle d_j\rangle,\quad N_p=\sum_jq_{p,j},\quad
 M_{2,p}=\sum_j j^2 q_{p,j}.
\]

## 二阶矩上界

**命题 1。** 对任一上述几何、任意 \(\theta\ge0\)，
\[
 M_{2,p}(\theta)\le B_p(\theta)
 :=\sqrt{2p}\,\theta+\frac52p\theta^2 .
\]

取任意包含原点的有限开链并以同一初态演化。场和全部键都为正算符，初始交换能为零，总能量为 \(p\)，故单态权重 \(s_j=\langle h_j\rangle\) 满足 \(\sum_j s_j\le p\)。在局部基底 \(|a_p\rangle, |a_p^\perp\rangle\) 中，\(h_j\) 为反对称单态 \(|s\rangle\) 的投影。设 \(|t\rangle\) 为恰有一处缺陷的对称组合。由于 \(h_j\) 与 \(d_j+d_{j+1}\) 对易，键流算符 \(J_j=i[h_j,d_{j+1}]\) 只在 \(|s\rangle,|t\rangle\) 之间有非零矩阵元，模长为 \(1/2\)。单键约化态的正定性给出
\[
 |\langle J_j\rangle|\le\sqrt{s_j\langle t|\rho_{j,j+1}|t\rangle}
 \le\sqrt{s_j(q_{p,j}+q_{p,j+1})}.
\]
场在二阶矩中所乘的权重是零。通过离散分部求和，再对键指标用 Cauchy–Schwarz，
\[
 |M'_{2,p}|\le \sqrt p
 \left[\sum_j(2j+1)^2(q_{p,j}+q_{p,j+1})\right]^{1/2}
 \le \sqrt{p(8M_{2,p}+2N_p)}.
\]
在内点，两个邻键平方权和为 \((2j-1)^2+(2j+1)^2=8j^2+2\)，端点只会删去非负项。又 \(0\le q_{p,0}\le1\)、其余 \(|j|\ge1\)，故 \(N_p\le1+M_{2,p}\)。从 \(M_{2,p}(0)=0\) 出发，积分 \((\sqrt{10M_{2,p}+2})'\le5\sqrt p\) 得证。

**无限体积极限。** 上面所有常数独立于区间长度。对链上一切固定有限子集、固定时间，开链局部期望收敛到热力学极限（有界有限程量子自旋相互作用的局部动力学收敛，亦可直接用原稿的有限链截断）。先把左端截为任意有限部分和，对这一固定部分取体积极限，再单调放大该部分，便得相同上界。无需先假设无穷链的未有界矩算符可对时间求导，也无需交换无限级数与时间微分。

**后果。** 任意整数 \(R\ge1\) 满足 \(N_p\le2R+1+B_p/R^2\)，所以 \(N_p=O_p((1+\theta)^{2/3})\)。对于半线，前项可取 \(R+1\)。

## 熵差的可认证必要条件

**命题 2。** 若在某格点 \(q_{A,j},q_{B,j}\le1/128\)，则该格点的冯·诺依曼纠缠不对称度满足 \(\Delta_A-\Delta_B>0.013\) nat。因此任何负号都需要 \(q_{A,j}+q_{B,j}>1/128\)。

采用 \(|0\rangle\) 的 \(z\) 分量为正的 Bloch 向量，写 \(\phi(r)=h((1-r)/2)\)。若 Bloch 向量为 \((x,y,z)\)，则 \(\Delta=\phi(|z|)-\phi(\sqrt{x^2+y^2+z^2})\)。A 的初始方向沿 \(x\)，故 \(x=1-2q_A\)。给定 \((x,z)\) 时，令 \(y=0\) 使 \(\Delta\) 最小。固定 \(x\) 时，其对 \(z\ge0\) 的导数为 \(z\,\mathrm{artanh}(R)/R-\mathrm{artanh}(z)\ge0\)，其中 \(R=\sqrt{x^2+z^2}\)，因为 \(\mathrm{artanh}(u)/u\) 单调增加。端点由连续性处理。因此 \(\Delta_A\ge\ln2-h(q_A)\)。

B 的参考方向是 \((\sqrt3/2,0,1/2)\)。固定平行投影 \(1-2q_B\)，垂直分量模长至多为 \(2\sqrt{q_B(1-q_B)}\)。令 \(q_0=1/128\)，则
\[
 z_B\ge z_*=(1-2q_0)/2-\sqrt{3q_0(1-q_0)}>0,\qquad \Delta_B\le h((1-z_*)/2).
\]
脚本 verify_gap.py 用有理数、整数平方根和有显式余项的对数级数验证 \(\ln2-h(q_0)-h((1-z_*)/2)>13/1000\)，右侧差的数值下界约 \(0.0131717091\)。

## 稀薄反转与沿射线的晚时结论

设 \(E_\theta(d)=\{j:|j|\ge d,\ \Delta_{A,j}(\theta)<\Delta_{B,j}(\theta)\}\)。对任意 \(d\ge1\)，以上命题给出
\[
 \# E_\theta(d)\le \frac{128[B_{1/2}(\theta)+B_{1/4}(\theta)]}{d^2}.
\]
因此各固定时刻在 \(|j|\ge v\theta\) 的反转格点数对 \(\theta\ge1\) 有一致有限上界，常数可依赖 \(v>0\)。全部格点中的同时反转数为 \(O((1+\theta)^{2/3})\)。更一般地，反转格点集合的平方位置之和不超过 \(128[B_{1/2}+B_{1/4}]\)。若同一时刻从 1 到 \(d\) 每格都正在反转，时间至少为 \(c d^{3/2}\)（\(d\) 充分大）。

对任意 \(0<a<b<\infty\)，取移动观测位置 \(j_v(\theta)=\lfloor v\theta\rfloor\)。对 \(\theta\ge2/a\) 有
\[
 \int_a^b q_{p,j_v(\theta)}(\theta)\,dv
 \le \frac1\theta\sum_{j\ge a\theta/2}q_{p,j}(\theta)
 \le\frac{4 B_p(\theta)}{a^2\theta^3}=O_{a,p}(\theta^{-1}).
\]
双向链上负半轴可取 \(j_v=-\lfloor v\theta\rfloor\)。对每个 \(\eta>0\)，将上式乘 \(\theta^{-\eta}\) 并就时间积分。Tonelli 定理与可数个有理数 \(\eta\downarrow0\) 给出，对 Lebesgue 几乎每个 \(v>0\)，以及每个 \(\eta>0\)，同时有
\[
 \int_1^\infty \theta^{-\eta}q_{p,j_v(\theta)}(\theta)\,d\theta<\infty,\qquad
 \int_1^T\mathbf 1_{\{\Delta_{A,j_v(\theta)}<\Delta_{B,j_v(\theta)}\}}\,d\theta=o(T^\eta).
\]
第二式由命题 2 以及先分割时间积分于固定大 \(R\)，再令尾部趋零得到。取 \(\eta=1\)，\(T^{-1}\int_1^Tq_{p,j_v(\theta)}d\theta\to0\)。单点态到初态的迹距离至多 \(\sqrt{q_{p,j_v(\theta)}}\)，从而其时间平均迹距离趋零。有限维熵的连续性与有界性继而给出
\[
 \frac1T\int_1^T G_{j_v(\theta)}(\theta)\,d\theta
 \longrightarrow \ln 2-h(1/4)>0
 \quad\text{对几乎每个 }v>0.
\]

上述结论容许个别异常速度，也容许稀薄波前逐格引起暂时反转。例如抽象的单格前沿 \(q_j(\theta)=c\,\mathbf1_{\{j=\lfloor v_0\theta\rfloor\}}\) 可同时满足二阶矩标度且依次到达任意远格点；它只是说明上界的信息不足，不能当作 XXX 动力学的一组解。沿固定射线的时间密度、在固定格点的逐时极限与各格点各自的首次时间属于不同问题。

**有有限空间分辨率的探测。** 取任意固定速度下界 v>0，并在 |j|≥vθ 中任选包含 L(θ) 个格点的窗口，L(θ)→∞。对任一制备，窗口内缺陷概率的空间均值 ≤ Bₚ(θ)/(v²θ²L(θ))，故平均迹距离趋零。由二元熵连续性，逐格单点熵差的窗口均值在所有充分晚时间趋于初始差；窗口的中心可依赖时间且不必沿直线。这里平均的是单格观测量，整个窗口的多粒子熵差另有定义。
