#set document(title: "半无限铁磁 XXX 链边界淬火后的单格熵排序反转", description: "任意远反转、正下密度与增长窗口上的净流估计")
#let ink = rgb("#162738")
#let blue = rgb("#174963")
#let red = rgb("#995133")
#set page(paper:"a4",margin:(top:23mm,bottom:22mm,left:23mm,right:23mm),
 header: context if counter(page).get().first()>1 {
   set text(font:("Libertinus Serif","Microsoft YaHei"),size:8.4pt,fill:blue)
   [半无限铁磁 XXX 链的单格熵排序反转 #h(1fr) 数学物理 #h(0.4em) / #h(0.4em) 预印稿]
   v(2pt)
   line(length:100%,stroke:0.45pt+rgb("#b3c6cd"))
 },
 footer: context {set text(size:9pt,fill:blue); align(center,counter(page).display("1"))})
#set text(font:("Libertinus Serif","SimSun"),lang:"zh",region:"CN",size:10.8pt,fill:ink)
#set par(justify:true,leading:0.80em,spacing:0.90em)
#set block(spacing:0.90em)
#set heading(numbering:"1.1")
#show heading.where(level:1):set text(font:("Libertinus Serif","Microsoft YaHei"),size:15.2pt,fill:blue)
#show heading.where(level:2):set text(font:("Libertinus Serif","Microsoft YaHei"),size:12.2pt,fill:blue)
#show heading.where(level:3):set text(font:("Libertinus Serif","Microsoft YaHei"),size:11.3pt,fill:blue)
#show heading:set block(above:1.45em,below:0.85em)
#show strong:set text(font:("Libertinus Serif","Microsoft YaHei"),fill:ink)
#show link:set text(fill:blue)
#show math.equation:set text(font:("New Computer Modern Math","SimSun"),fill:black)
#show math.equation.where(block:true):set block(breakable:false,above:0.84em,below:0.84em)
#show math.equation.where(block:true):it => layout(size=>{
 let w=measure(it,width:2000pt).width
 if w>size.width {scale(x:99.5%*size.width/w,y:99.5%*size.width/w,reflow:true,it)} else {it}
})
#set table(stroke:(x,y)=>(top:if y==0 or y==1 {0.55pt+blue} else {0.25pt+rgb("#cad3da")},bottom:0.25pt+rgb("#cad3da")),inset:6pt)
#show table:set text(size:9.5pt)
#show table.cell.where(y:0):set text(weight:"bold")
#show figure.where(kind:table):set block(breakable:false)
#align(center)[
 #text(font:"Microsoft YaHei",size:9pt,fill:red,tracking:1.6pt)[数学物理　研究论文]
 #v(7mm)
 #text(font:("Libertinus Serif","Microsoft YaHei"),size:21pt,weight:"bold",fill:blue)[半无限铁磁 XXX 链边界淬火后的\ 单格熵排序反转]
 #v(2mm)
 #text(size:11pt,fill:blue)[Single-site entropy-order reversal after a boundary quench\ in the semi-infinite ferromagnetic XXX chain]
 #v(2mm)
 #text(size:9.7pt)[2026 年 12 月 8 日　·　预印稿]
]
#v(6mm)
#strong[摘要]　考虑半无限自旋 $1 \/ 2$ 铁磁 XXX 链，在端点突然打开单位纵场。两次制备均为均匀纯积态，沿纵轴向下的概率分别为 $1 \/ 2$ 和 $1 \/ 4$。以单格沿纵轴去相干所增加的冯诺依曼熵衡量不对称度，前一种制备的初值更大。本文证明，对于下自然密度超过 $0.16 %$ 的格点，存在与距离平方同阶的时刻，使后一种制备的不对称度反超至少 $0.0005$ nat。证明从开链转移矩阵的实频相位得到穿带净流下界。对前缀辅助迹取截断对数后，最近邻自旋流与平滑自旋流的差在时间积分中降为低阶。结合两种端场映射与另一制备的显式扩散剖面，可将净流下界转化为同一格点上的严格熵差。另给出增长空间窗上晚时投影积分的上界。

#strong[关键词]　铁磁海森堡链　边界淬火　纠缠不对称度　转移矩阵　下自然密度

#v(2mm)
#line(length:100%,stroke:0.55pt+blue)
#text(font:"Microsoft YaHei",size:11pt,fill:blue)[目录]
#v(1.3mm)
#block[
 #set par(leading:0.48em,spacing:0.39em)
 #set text(size:10.3pt)
 #outline(title:none,depth:1,indent:0pt)
]
#pagebreak()

= 问题、结论与证明思路
<问题结论与证明思路>
== 边界扰动能把排序改变到多远
<边界扰动能把排序改变到多远>
考虑半无限自旋 $1 \/ 2$ 链，格点从 $0$ 起编号。用 $X \, Y \, Z$ 表示 Pauli 矩阵，$sigma = \( X \, Y \, Z \)$，$P_(i j)$ 交换两格，取无量纲哈密顿量

$ K = n_0 + sum_(j gt.eq 0) h_j \, #h(2em) n_j = frac(1 - Z_j, 2) \, #h(2em) h_j = h_(j \, j + 1) \, #h(2em) h_(i j) = frac(1 - P_(i j), 2) . $

体项是铁磁 XXX 相互作用，$h_(i j)$ 为单态投影。任意均匀纯积态都被每个体项消灭。实验从这样的态出发，在时刻零打开第一格的纵场 $n_0$，随后按 $e^(- i t K)$ 演化。比较两次制备

$ A = \| a_(1 \/ 2) chevron.r^(⊗ oo) \, quad B = \| a_(1 \/ 4) chevron.r^(⊗ oo) \, #h(2em) \| a_p chevron.r = sqrt(1 - p) thin \| 0 chevron.r + sqrt(p) thin \| 1 chevron.r \, $

其中 $Z \| 0 chevron.r = \| 0 chevron.r$。两次演化分别在各自背景的半线空间中构造。只比较局部约化态的实数读数，无需两种背景之间的无限乘积内积。

对单格态 $rho = \( I + r dot.op sigma \) \/ 2$，以 $cal(D)_Z$ 表示去掉 Z 基非对角元的操作。定义

$ C \( rho \) = S \( cal(D)_Z rho \) - S \( rho \) = h \( r_z \) - h \( \| r \| \) \, #h(2em) h \( v \) = - sum_plus.minus frac(1 plus.minus v, 2) log frac(1 plus.minus v, 2) . $

采用自然对数，约定 $0 log 0 = 0$。带下标的 $h_j$ 是交换能，带自变量的 $h \( v \)$ 是二元熵。记第 $j$ 格的读数为 $C_(A \, j) \( t \) \, C_(B \, j) \( t \)$。初始每格都有 $C_A - C_B = log 2 - h \( 1 \/ 2 \) > 0$。我们问，给定任意距离 $D$，是否总能在 $j > D$ 找到某个有限时刻，观察到相反的严格顺序。

这个问题与用纠缠不对称度衡量对称性恢复的研究有关 \[1, 2\]。在单格上，上式恰是相对于绕 Z 旋转的这种不对称度。均匀体淬火、畴壁初态 \[3\] 与这里的单端扰动产生不同的空间问题。开链的双行转移矩阵 \[4\] 提供处理边界的工具。下文从交换代数推导所用恒等式。结论只涉及曾经发生的排序反转，不预设任何一个单格读数随时间单调或最终归零。

== 主定理
<主定理>
令 $R = sqrt(t)$，$s_j = \( j + 1 \/ 2 \) \/ R$，写

$ I_R \( alpha \, beta \) = { j : alpha lt.eq s_j lt.eq beta } \, #h(2em) G_j \( t \) = C_(B \, j) \( t \) - C_(A \, j) \( t \) . $

#strong[定理 1.1（任意远反转与正下密度）。] 取 $I_R = I_R \( 1.75 \, 2.15 \)$，定义

$ p \( R \) = frac(\# { j in I_R : G_j \( R^2 \) > 0.0005 }, \| I_R \|) \, #h(2em) E = { j : exists R gt.eq 10 \, med j in I_R \, med G_j \( R^2 \) > 0.0005 } . $

则

$ liminf_(U arrow.r oo) 1 / U integral_10^U p \( R \) thin d R > 0.00177 \, #h(2em) liminf_(D arrow.r oo) frac(\# \( E ∩ \[ 0 \, D \] \), D + 1) > 0.00160 . $

第一式说明沿一列趋于无穷的时刻，同一位置带内有正比例的格同时发生反转。第二式按距离去重，每格只计一次。特别地，发生过严格反转的格点的下自然密度超过 $0.16 %$。更具体地，对每个 $j in E$，至少有一个见证反转的时刻 $t_j$ 满足 $ (frac(j + 1 \/ 2, 2.15))^2 lt.eq t_j lt.eq (frac(j + 1 \/ 2, 1.75))^2 . $ 初始熵差符号相反，连续性还保证在 $t_j$ 之前有过相等时刻。结论不要求每个充分远的格都反转，也不给出首次交叉的渐近公式。

#strong[定理 1.2（相邻关联的缺口）。] 对任意固定 $0 < alpha < beta$，横线表示在 $I_R \( alpha \, beta \)$ 上取格平均。置

$ kappa = 64 \, quad lambda_(*) = log (1 + frac(kappa, 2 \( 1 + 4 kappa \/ pi \)^2)) \, #h(2em) d_(*) \( alpha \, beta \) = frac(kappa \( beta - alpha \) lambda_(*), 6 beta) . $

取固定 $R_0$ 使此后带非空，有

$ liminf_(U arrow.r oo) 1 / U integral_(R_0)^U overline(1 - chevron.l X_j X_(j + 1) chevron.r_A \( R^2 \)) thin d R med gt.eq med d_(*) \( alpha \, beta \) . $

特别地，在窄带 $\[ 1.85 \, 2.05 \]$ 上，逐时的相邻 $X X$ 带平均下极限小于 $0.995118$。这里 $X X$ 表示 XXX 链中的关联。

== 先把长时间问题化为三个电流估计
<先把长时间问题化为三个电流估计>
以下给出定理 1.2 的推导，以说明中间结果各自承担什么任务。取非负 $f in C_c^oo \( \( alpha \, beta \) \)$，积分为一，令

$ f_i = R integral_(i \/ R)^(\( i + 1 \) \/ R) f \( s \) thin d s \, quad F_(i j) = Y_i Z_j - Z_i Y_j \, quad J = sum_i f_i chevron.l F_(i \, i + 1) chevron.r_A . $

除非另有说明，期望取时刻 $R^2$。记 $ell = log R$，$m = floor.l kappa R \/ ell^(3 \/ 4) floor.r$。所有渐近式只在充分大的 R 上使用。将窗内不同跨度的有向流合并为

$ cal(J)_(j \, m) = frac(12, m^2 \( m^2 - 1 \)) sum_(0 lt.eq i < l < m) \( l - i \) F_(j + i \, j + l) \, #h(2em) J_m = sum_j f_j chevron.l cal(J)_(j \, m) chevron.r_A . $

这个归一化使得若每条边的流正比于跨度，平滑后恰好恢复单位跨度的流。写

$ V_f = 1 / R sum_j f_j^2 \( 1 - chevron.l X_j X_(j + 1) chevron.r_A \) \, quad C_beta = frac(3 beta, 2 pi kappa lambda_(*)) \, quad c_0 = 1 / sqrt(2 pi) . $

证明依靠以下三个估计。

+ 全链处在 $- X$ 方向的自旋数期望 $N \( R^2 \) = sum_j chevron.l \( 1 - X_j \) \/ 2 chevron.r_A$ 至少是 $\( c_0 - o \( 1 \) \) R sqrt(ell)$。命题 5.2 从转移矩阵的实频相位推出这个下界。
+ $\| J_m \| lt.eq sqrt(8 \( C_beta + o \( 1 \) \) ell \( V_f + o \( 1 \) \))$。命题 6.4 用复频上的衰减控制整个增长窗。
+ $integral_(R_0)^U \( J - J_m \) thin d R = o \( U sqrt(log U) \)$。命题 8.4 利用第 7 节构造的前缀转移矩阵截断对数，把误差中的主要部分写为时间导数。

#strong[由此证明定理 1.2。] 设 $L \( s \) = integral_0^s f \( v \) thin d v$。给偏离数第 j 项乘 $L \( j \/ R \)$，所得 $Q \( R \)$ 与 N 相差至多 $O_beta \( R \)$。权本身随 R 不增，左端权为零。内部连续性方程为

$ i \[ K \, X_j \] = \( F_(j \, j + 1) - F_(j - 1 \, j) \) \/ 2 . $

故负 X 偏离向右流为 $F_(j \, j + 1) \/ 4$。先截断右端，再用第 2 节有限时指数尾去掉截断。由 $d t \/ d R = 2 R$ 及权差 $f_j \/ R$，得 $Q' \( R \) lt.eq J \/ 2$。保留流的符号，应用第一、第三个估计可知

$ 2 c_0 lt.eq liminf_(U arrow.r oo) frac(1, U sqrt(log U)) integral_(R_0)^U J_m \( R \) thin d R . $

用第二个估计、$log R lt.eq log U$ 及 Cauchy 不等式，得到

$ liminf_(U arrow.r oo) U^(- 1) integral_(R_0)^U V_f \( R \) thin d R gt.eq c_0^2 \/ \( 2 C_beta \) . $

这里固定 f，故 $V_f$ 有界，逐时趋零的加性误差取平均后仍趋零。又 $f_j$ 的支撑最终落在带内，$V_f$ 至多为带平均缺口乘 $\( beta - alpha + o \( 1 \) \) parallel f parallel_oo^2$。先取时间下极限，再让光滑权逼近常权，使上确界趋于 $1 \/ \( beta - alpha \)$。代入常数即得定理 1.2。窄带数值见附录。

== 怎样由关联回到熵
<怎样由关联回到熵>
命题 9.1 证明 B 的单格态在扩散尺度上强收敛到显式纯态剖面。引理 10.1 和 10.2 仅将端场变换一次就能控制 A 的完整 Bloch 向量，把定理 1.2 给出的关联缺口变成单格混合度缺口，再证明定理 1.1。因此，读者可先连读本节与第 10 节，核对主定理如何从平均估计推出。随后分别核对 A 的三个估计及 B 的剖面。两条证明共用第 2 节的算符恒等式和引理 5.1 的显式解。整个论证允许 A 的单格读数在大时间仍有振荡。

正的交换能积分和带符号的净流有不同的消去机制。第 11 节单独给出晚时投影积分的界，说明它能控制哪一种空间模式。定理 1.1 和 1.2 都不调用这一节。


= 半线演化与守恒量
<半线演化与守恒量>
本节对两种制备同时成立。用 $a$ 表示初始单格向量，$b$ 是其正交补中的单位向量。记 $v$ 为 $a$ 的 Bloch 向量，$Omega = a^(⊗ oo)$， $d_j = \| b chevron.r_j chevron.l b \| = \( 1 - v dot.op sigma_j \) \/ 2$，$cal(N) = sum_j d_j$。称 $b$ 为相对背景 $a$ 的一次偏离。$P_(i j)$ 交换两格，$h_(i j) = \( 1 - P_(i j) \) \/ 2$ 是单态投影，$h_j = h_(j \, j + 1)$。用 $chevron.l B chevron.r_phi.alt = chevron.l phi.alt \, B phi.alt chevron.r$，允许 $phi.alt$ 未归一化。

#strong[记号约定。] 下标 $j$ 通常标记物理格，星号标记额外的二维辅助空间。辅助矩阵的每个矩阵元仍是物理空间上的算符。“前缀”指从端点开始的有限段 $\[ 0 \, n \)$。常数 $C$ 可逐行改变，$O$ 和 $o$ 的极限参数按各节指定。讨论增长窗时，先固定带端点、光滑权和估计中选定的幂次，再令 $R = sqrt(t)$ 趋于无穷。

== 演化与前缀矩阵
<演化与前缀矩阵>
#strong[引理 2.1（半线及传播）。] 在以有限偏离配置为正交基的完备空间上，$K = n_0 + sum_(j gt.eq 0) h_j$ 有唯一的自伴闭包。对 $psi_t = e^(- i t K) Omega$，记 $P_(gt.eq L)$ 为至少一个偏离出现在 $j gt.eq L$ 的投影，则对任意 $theta > 0$， $ parallel P_(gt.eq L) psi_t parallel lt.eq e^(- theta L + \| t \| sinh theta) \, #h(2em) L gt.eq 1 . $

#strong[证明。] 体项保持偏离数，在第 r 层按配置基取绝对行和至多 $2 r$。各层直和自伴，有限基向量的线性包为核域，加有界端项后仍然如此。这也给出自由右端有限链演化的半线极限。事实上把截断算符延为尾部恒等作用后，在核域上的作用最终不变，由强预解收敛即得演化强收敛。

把真空并入最右偏离为 0 的层，按最右位置 j 分块。层间仅有相邻跳跃，向右的块移位范数至多 $1 \/ 2$，因为只能把最右偏离右移一格，矩阵元为 $- 1 \/ 2$。先在有限链用对角权 $e^(theta j)$ 共轭。块对角不变，跳跃两向分别乘 $e^(plus.minus theta)$，故共轭后生成元 $- i K$ 的厄米部分范数至多 $sinh theta$。积分平方范数的微分不等式，再传至半线即得。特别地，有限时间区间内尾部计数可用指数级数控制。

引入辅助自旋 $*$。写 $delta = 1 - q$，并约定格号小的因子在 $V_j$ 中写在左边。 $ L_i \( q \) & = q + delta P_(* \, i) \, & D \( q \) & = "diag" (1 \, frac(1 - 3 q, 1 + q)) \,\
V_j & = L_0 dots.h.c L_(j - 1) \, & W_j & = L_(j - 1) dots.h.c L_0 \,\
M_j & = W_j D \( q \) V_j \, & a_j & = 1 / 2 "tr"_(*) M_j . $ 端矩阵按实验室 Z 基书写，$q eq.not - 1$。$W_j$ 只颠倒次序。对 $u > 0$ 取 $q = u \/ \( 1 + u \)$，则 $W_j = V_j^dagger$，$D = \( 1 + 2 u Z_(*) \) \/ \( 1 + 2 u \)$，各因子都是收缩。记 $Pi_r$ 为 $cal(N) lt.eq r$ 的投影。

#strong[引理 2.2（前缀与半线守恒量）。] 令 $K_j$ 为前 j 格开链算符。对所有允许的 q 和 $j gt.eq 1$， $ \[ K_j \, M_j \] = delta^2 / 2 \[ M_(j - 1) \, P_(* \, j - 1) \] \, #h(2em) \[ K_j \, a_j \] = 0 . $ 对正参数 u，$A \( u \) = lim_(j arrow.r oo) \( M_j \)_(a a)$ 强存在，是自伴收缩。此族彼此对易，且与 K 强对易。每个 $A \( u \)$ 至多改变一次偏离，并有 $ parallel \( A \( u \) - mu \) Pi_r parallel lt.eq C sqrt(\( r + 1 \) \/ \( 1 + u \)) \, #h(2em) mu = chevron.l a \, D a chevron.r = frac(1 + 2 u v_z, 1 + 2 u) . $

#strong[证明。] 三格交换代数和左端两格的直接乘法给 $ \[ h_i \, L_i L_(i + 1) \] = delta / 2 \( L_(i + 1) - L_i \) \, #h(2em) \[ n_0 \, L_0 D L_0 \] = delta / 2 \[ D \, L_0 \] . $ 逆序乘积的第一式变号。将第一式在两程分别求和，中间项相消，左端项由第二式抵消，剩下的就是所列右端对易子。从有限前缀换回半线时只需再加 $\[ h_(j - 1) \, M_j \]$。有限前缀对易子的辅助迹为零，因为两矩阵的物理系数支撑不交。

还要证明不同参数的辅助迹彼此对易。用两个辅助位 1、2，记 $R \( x \) = x + P_12$，$d = u - u'$，$w = u + u'$，$U = M_j^(\( 1 \)) \( u \)$，$V = M_j^(\( 2 \)) \( u' \)$，此处以正参数标记双行。有限乘积满足 $ R \( d \) U R \( w \) V = V R \( w \) U R \( d \) . $ 空链只需验辅助基 $01 \, 10$ 上的二阶块，即 $d + w r_u = r_(u') \( w + d r_u \)$，$r_u = \( 1 - 2 u \) \/ \( 1 + 2 u \)$。增加一格时，将 $U \, V$ 分别替为 $L_1 U L_1 \, L_2 V L_2$，这里 $L_1 \, L_2$ 指各辅助位与新格的因子。展开三个交换可得 $ R \( d \) L_1 L_2 = L_2 L_1 R \( d \) \, #h(2em) L_1 R \( w \) L_2 = L_2 R \( w \) L_1 . $ 先用第二式分开内外乘积，再用第一式和原等式即完成归纳。

当 $R \( d \)$ 可逆时，左右两边除去共轭后分别取双辅助迹及插入 $P_12$ 的双辅助迹，因 $R \( d \)$ 是只含辅助位的数值矩阵且与 $P_12$ 对易，得到 $ w X + Y = 0 \, #h(2em) \( w + 2 \) Y = 0 \, $ 其中 $X = \[ "tr"_1 U \, "tr"_2 V \]$，$Y = sum_(r \, s) \[ U_(r s) \, V_(s r) \]$。第二式中的 2 来自 $P_12 U P_12$ 空出的第一辅助位。此处没有循环置换物理系数。故 $X = 0$，例外点由连续性补回。

对固定有限支撑输入，越过其支撑后，记 $M_j$ 的 $a a \, b a \, b b$ 三项作用结果为 $A \, C \, E$。附一格 a 后，三项依次变为 $ A ⊗ a + delta C ⊗ b \, quad q C ⊗ a \, quad \( q^2 E + delta^2 A \) ⊗ a + delta C ⊗ b . $ 所以 $a a$ 项强收敛，$b b$ 项趋于同一极限乘 $delta^2 \/ \( 1 - q^2 \) = 1 \/ \( 1 + 2 u \)$。收缩性给出全空间强收敛，故 $"tr"_(*) M_j$ 强收敛到 $\( 1 + 1 \/ \( 1 + 2 u \) \) A \( u \)$。不同参数间的对易性随极限保留。在两个核向量之间把 $\[ K_j \, a_j \] = 0$ 传至极限，由自伴性和图范数逼近，$A \( u \)$ 保持 K 的定义域且与预解算子对易。强对易随之成立。另有 $V_j \( a ⊗ dot.op \)$ 的强极限，因为它在有限支撑输入上最终不变，故半线夹心可理解为这一列两侧夹 D 的二次型。

每程保持物理偏离加辅助偏离，D 最多改变一次，故得带宽断言。最后将 $V_j$ 写成随机置换的矩阵平均，每格独立以概率 $delta$ 与辅助位交换。若辅助输入为 a 且抽中位置没有偏离，置换固定该配置。在 $Pi_r$ 上，至少抽中一个偏离的投影期望作为算符至多 $r delta$。由 Jensen 得 $V_j - I$ 在这一输入上的范数至多 $2 sqrt(r delta)$。把 $V_j^dagger D V_j - D$ 写成 $\( V_j - I \)^dagger D V_j + D \( V_j - I \)$，取辅助 $a a$ 压缩并在两侧分别使用该估计，左测试只需到 $r + 1$ 层。传到极限即得粗估计。

== 块亏损与远区计数
<块亏损与远区计数>
对 n 格连续块 J，记 $ S_J = 1 / n sum_(i in J) sigma_i \, #h(2em) D_J = 1 + 2 / n - S_J^2 = 8 / n^2 sum_(i < k in J) h_(i k) . $ 这里平方按三分量求和，$0 lt.eq D_J lt.eq 1 + 2 \/ n$。$D_J$ 测量块总自旋偏离最大值的程度。

#strong[引理 2.3（带指数权的传输）。] 令 W 是正参数 u 对应的单程通过 J 的乘积，两个方向均可。则 $ W^dagger D_J W & lt.eq k_n \( I - W^dagger W \) \,\
k_n & = \( 2 + 2 \/ n \) frac(\( 1 + u \)^2, n u) (1 + frac(2 c_n, 1 + u))^2 \, #h(2em) c_n = 2 n \/ pi + 1 . $ 设 $cal(D)$ 是任意有限族互不重叠的 n 格块的 $D_J$ 之和。若 $lambda > 0$ 满足 $e^(lambda x) lt.eq 1 + x \/ k_n$ 对 $0 lt.eq x lt.eq 1 + 2 \/ n$ 成立，则 $ parallel e^(lambda cal(D) \/ 2) M_j e^(lambda cal(D) \/ 2) parallel lt.eq 1 \, #h(2em) parallel e^(lambda cal(D) \/ 2) A \( u \) e^(lambda cal(D) \/ 2) parallel lt.eq 1 \, $ 第一式要求所有块在前 j 格内。当 $u \/ n$ 位于正紧区间时可取统一 $lambda > 0$。另有二次型界 $cal(D) lt.eq 8 n K$。

#strong[证明。] 按访问次序，记 $p_i = h_(* \, i)$，$b_i$ 为输入 $xi$ 到达 i 前在 $p_i$ 上的投影范数。由 $L_i = 1 - 2 p_i \/ \( 1 + u \)$， $ parallel xi parallel^2 - parallel W xi parallel^2 = frac(4 u, \( 1 + u \)^2) sum_i b_i^2 \, #h(2em) parallel p_i W xi parallel lt.eq b_i + frac(2, 1 + u) sum_(k upright(" 后于 ") i) b_k . $ 严格上三角全一矩阵加半个单位阵，是 $g mapsto integral_x^n g \( y \) thin d y$ 在逐单位区间常数空间的压缩。后者未压缩时范数为 $2 n \/ pi$，由在自由端偶反射后使用两端固定的 Poincaré 不等式并取第一模即得。因此前式右边向量的二范数至多 $\( 1 + 2 c_n \/ \( 1 + u \) \) parallel b parallel_2$。

令 $H = S_J dot.op sigma_(*)$。Pauli 乘法给 $H^2 = S_J^2 - 2 H \/ n$，且 $1 - H = 4 sum_i p_i \/ n gt.eq 0$。故 $ D_J = \( 1 - H \) \( 1 + 2 \/ n + H \) lt.eq \( 2 + 2 \/ n \) \( 1 - H \) . $ 合并即得单块界。于是 $e^(lambda D_J \/ 2) W$ 收缩。逆序也成立，取伴随得 $W e^(lambda D_J \/ 2)$ 收缩。每块指数权均可移过其他块或空隙的单程因子，遂得双行结论。取辅助压缩和半线极限即得第二式。

对 $i < k$，对换可分解为少于 $2 \( k - i \)$ 个最近邻交换，每键至多用两次。将酉乘积减恒等作望远镜，差的右边保留恒等，Cauchy 给 $ h_(i k) lt.eq 4 \( k - i \) sum_(p = i)^(k - 1) h_p \, $ 因为 $parallel \( I - P \) xi parallel^2 = 4 chevron.l h chevron.r_xi$。每条键至多被 $n^2 \/ 4$ 对跨越。代入 $D_J$ 即得最后一式。

#strong[引理 2.4（由块到键及位置尾部）。] 对有界范数态 $phi.alt$，若每族互不重叠的 $2 l$ 格块有 $chevron.l cal(D) chevron.r_phi.alt lt.eq B \( 2 l \)$，则 $ sum_(i gt.eq 0) chevron.l h_(i \, i + l) chevron.r_phi.alt lt.eq C l B \( 2 l \) . $ 若在 0 到 t 的演化中直接有此长键界，且 $B \( n \) = log^p \( 2 n \)$，$p = 0$ 或 1，则对整数 $L gt.eq 2$， $ sum_(i gt.eq L) chevron.l d_i chevron.r_(phi.alt_t) lt.eq chevron.l cal(N) chevron.r_(phi.alt_0) + C \| t \| log^(p + 1) \( 2 L \) \/ L . $

#strong[证明。] 起点按 l 格分组，每组及右邻构成 $2 l$ 格块，奇偶组分别不重叠。借助第三格 k 分解为三次交换，得 $h_(i j) lt.eq C \( h_(i k) + h_(j k) \)$。在块内其余位置平均 k 再求和时，每对只被计常数次，故每组的长键投影和至多 $C l D_J$。$l = 1$ 直接成立。这个算符比较对任意起点子集也有效。

令 $F_(i j) = v dot.op \( sigma_i times sigma_j \)$。三格环流 $G = F_(i j) + F_(j k) - F_(i k)$ 满足 $ G = Q G Q \, #h(2em) Q = 2 / 3 \( h_(i j) + h_(j k) + h_(i k) \) . $ 由三格总自旋的两个可能值，Q 是全对称空间的补投影。G 在任何三格同向积向量上为零，因为每条边只产生两端相反符号的一次偏离，循环相加抵消。这些向量张成全对称空间，G 又自伴，故断言成立。

取有限支撑实权 f，$f_0 = 0$，记 $w_i = f_(i + 1) - f_i$，在负格补零。由 $i \[ h_i \, sigma_i \] = \( sigma_i times sigma_(i + 1) \) \/ 2$， $ partial_t sum_i f_i chevron.l d_i chevron.r = B_1 \/ 4 \, #h(2em) B_l = l^(- 1) sum_i w_i chevron.l F_(i \, i + l) chevron.r . $ 令 f 从 $floor.l L \/ 2 floor.r$ 处的零线性升至第 L 格的一，维持到任意 $J > L$，再用 L 格降至零。则 $parallel w parallel_1 lt.eq 2$ 且 $parallel w parallel_oo + "TV" \( w \) lt.eq C \/ L$。比较 $B_l$ 和 $B_(2 l)$ 时，平移第二条短边的权只付 $O \( "TV" \( w \) \)$，因为把权向右移并以零补左端时，一范数误差至多 $l "TV" \( w \)$。环流项由 $Q$ 的期望控制，故每次加倍只付 $O \( log^p \( 2 l \) \/ L \)$。至 $l asymp L$ 时直接用 $parallel w parallel_1$。对时间积分并令 J 趋于无穷，得尾界。


= 临界制备 A 的小谱概率与长键估计
<临界制备-a-的小谱概率与长键估计>
在 A 中取 $a = \| + X chevron.r \, med b = Z a$。此时引理 2.2 的中心 $mu = \( 1 + 2 u \)^(- 1)$ 随参数增大而趋零。要从带指数权的守恒量恢复真态上的空间界，必须估计零附近的谱概率。我们先将单个守恒量和独立符号和比较，再用多个参数把同时接近零的概率压到任意所需的固定幂次。

== 与独立符号和比较
<与独立符号和比较>
以下令 $u gt.eq 1$，仍记 $q = u \/ \( 1 + u \) \, med delta = 1 - q$。定义 $ s_u = sqrt(1 + 2 u) \, quad T_u = s_u A \( u \) \, quad H_u = sum_(j gt.eq 0) w_j Z_j \, #h(2em) w_j = s_u delta q^j . $ 单一参数时省略下标 u。$sum_j w_j^2 = 1$，$w_0 lt.eq 2 \/ s_u$。在 $Omega$ 上测量各 $Z_j$ 会得到独立等概率符号。对 T 的谱分布则因守恒，可在 $psi_t$ 与 $Omega$ 之间直接传递。

#strong[引理 3.1（低偏离层逼近）。] 有 $ parallel \( T - H \) Pi_r parallel lt.eq C \( r + 1 \) u^(- 1 \/ 2) \, #h(2em) parallel T Pi_r parallel + parallel H Pi_r parallel lt.eq C sqrt(r + 1) . $ 因此对任意固定整数 $k gt.eq 1$，$parallel T^k psi_t parallel lt.eq C_k$，且 $T Omega$ 至多有一次偏离。若 $u gt.eq R^(1 \/ 2)$、$ell = log R$，则对任意固定 $D > 0$， $ Pr_(psi_t) \( \| T \| lt.eq 2 ell^(- D) \) lt.eq C_D ell^(- D) $ 对充分大 R 和所有 t 成立。

#strong[证明。] 先在前 n 格记 $ U = \( V_n \)_(a a) \, quad B = \( V_n \)_(b a) \, quad C_n = delta sum_(j < n) q^j \| a chevron.r_j chevron.l b \| . $ 在此辅助基中 $Z_(*)$ 交换两基矢，故 $ \( M_n \)_(a a) = s_u^(- 2) \( U^dagger U + B^dagger B \) + \( 1 - s_u^(- 2) \) \( U^dagger B + B^dagger U \) . $ 两括号都是收缩。由引理 2.2 的随机交换表示， $ parallel B Pi_r parallel & lt.eq sqrt(r delta) \, & parallel \( U - I \) Pi_r parallel & lt.eq 2 sqrt(r delta) \,\
parallel \( B - C_n \) Pi_r parallel & lt.eq sqrt(2 r \( r - 1 \)) thin delta &  & \( r gt.eq 1 \) . $ 最后一式在 $r = 0$ 时左边为零。具体地，B 与 $C_n$ 都是非负矩阵，行列和至多一。B 输出非零须抽中偏离，限制列和至多 $r delta$。$C_n$ 可由同一次抽样实现，若最左抽中格为 b 就将其改成 a，其余保持，其他情况输出零。只有抽中至少两处偏离时两个映射才可能不同，所以差的列绝对和至多 $r \( r - 1 \) delta^2$。用最大行列绝对和的几何平均控制算符范数即得。

U 保持偏离层，B 和 $C_n$ 降一层。因此 $\( U^dagger B - C_n \) Pi_r$ 范数为 $O \( r delta \)$，即先以 $parallel \( U - I \) Pi_r parallel thin parallel B Pi_r parallel$ 控制 $U^dagger B - B$ 在该层上的作用，再用 $B - C_n$ 的界。$\( U^dagger B - C_n \)^dagger$ 对应的限制界为 $O \( \( r + 1 \) delta \)$。乘 $s_u$，用 $s_u \( C_n + C_n^dagger \) arrow.r H$，即得第一式。H 的消去部分在至多 r 层上范数至多 $sqrt(r)$，这由 Cauchy 和 $sum_j w_j^2 = 1$ 得到。产生部分用伴随。对 T，在 $r lt.eq u$ 用逼近式，在 $r > u$ 用 $parallel T parallel lt.eq s_u$。又两算符至多三对角，故逐层迭代给矩界。

为证概率界，用带宽把逐层误差合为 $ parallel \( T - H \) xi parallel lt.eq C u^(- 1 \/ 2) parallel \( 1 + cal(N) \) xi parallel . $ 在 $e^(i v H) Omega$ 上，偏离数是成功概率 $sin^2 \( v w_j \)$ 的独立 Bernoulli 和，均值与方差均至多 $v^2$。Duhamel 公式给 $ \| chevron.l e^(i v T) - e^(i v H) chevron.r_Omega \| lt.eq C u^(- 1 \/ 2) \( \| v \| + \| v \|^3 \) . $ 取非负光滑紧支函数 g，在 $\[ - 2 \, 2 \]$ 上至少为一。对 $g \( ell^D T \)$ 作 Fourier 积分，与 H 的期望差为 $O_g \( u^(- 1 \/ 2) ell^(3 D) \)$。当 $\| v \| lt.eq u^(1 \/ 4)$ 时，H 的特征函数 $product_j cos \( v w_j \)$ 模至多 $e^(- v^2 \/ 2)$，因为各自变量一致小。该段积分为 $O_g \( ell^(- D) \)$，其余频率由 $hat(g)$ 的快速衰减可略。这就证明单参数界。

== 联合小球估计
<联合小球估计>
#strong[引理 3.2（多个参数同时接近零）。] 固定正整数 d 和互异的 $c_1 \, dots.h \, c_d in \[ 1 \, 2 \]$。令 $u_i = c_i m$，$lambda = m^(1 \/ 16)$。当 $m arrow.r oo$ 时， $ Pr_(psi_t) (max_(i lt.eq d) \| T_(u_i) \| lt.eq lambda^(- 1)) lt.eq C_(d \, c) m^(- d \/ 32) . $ 概率由引理 2.2 的共同谱定义。常数不必对 d 一致。

#strong[证明。] 回到 $Omega$。取任意固定光滑紧支函数 $f_i$，置 $ Phi = product_i f_i \( lambda T_(u_i) \) Omega \, #h(2em) D = \( 1 + cal(N) \)^(1 \/ 2) . $ 此处 D 临时表示偏离权。对每个选定坐标，省略下标，记 $E = H - T$。我们将证明 $parallel H^k Phi parallel lt.eq C_k lambda^(- k)$ 对所有固定非负整数 k 成立。难点在于不同坐标的经典与量子算符未必对易。

#strong[偏离矩和换序误差。] 由引理 3.1 的带宽和层范数估计，有 $ parallel \[ D^p \, T \] xi parallel lt.eq C_p parallel D^(p - 1) xi parallel #h(2em) \( p gt.eq 1 \) . $ 相邻层上 $D^p$ 之差为 $O_p \( \( 1 + r \)^(\( p - 2 \) \/ 2) \)$，乘以层范数即得。对截平的 D 同样成立且常数一致。对 $e^(i v T)$ 用 Duhamel，按 p 归纳再去截断，有 $ parallel D^p e^(i v T) xi parallel lt.eq C_p sum_(l = 0)^p \( 1 + \| v \| \)^(p - l) parallel D^l xi parallel . $ 将各 $f_i$ 作 Fourier 展开，逐个应用上式，得 $parallel D^p Phi parallel lt.eq C_p lambda^p$。

另由带宽及引理 3.1， $ parallel E xi parallel + parallel \[ H \, E \] xi parallel lt.eq C m^(- 1 \/ 2) parallel D^4 xi parallel . $ 高阶换序有更好的幂。记 $"ad"_H B = \[ H \, B \]$，则 $ parallel "ad"_H^j E parallel lt.eq C_j m^(\( 1 - j \) \/ 2) \, #h(2em) j gt.eq 2 . $ 确实，$\[ Z_i + Z_(*) \, L_i \] = 0$。故用 $e^(i v H)$ 共轭有限双行时，每格的共轭可换成辅助旋转 $e^(- i v w_i Z_(*))$。把相邻旋转合并，每一程旋转系数绝对和至多 $w_0 + sum_(i < n - 1) \| w_i - w_(i + 1) \| + w_(n - 1) = 2 w_0$。各因子收缩，故归一化双行的 j 阶导数在零处范数至多 $s_u \( 4 w_0 \)^j$。固定 u 时 H 有界，有限双行的辅助压缩强收敛，逐项对易后取极限即可。

#strong[经典坐标矩。] 对所有固定函数组同时按 k 归纳。$k = 0$ 由有界性显然成立。若 $n < k$，记 $zeta = H^n Phi$。由归纳假设和 H 的逐层界分别得 $ parallel zeta parallel lt.eq C lambda^(- n) \, #h(2em) parallel D^P zeta parallel lt.eq C_(P \, k) lambda^(P + n) . $ 取整数 $P gt.eq 8 k + 4$，对 D 的谱矩用 Hölder 插值，得 $parallel D^4 zeta parallel lt.eq C lambda^(- n + 4 + 8 n \/ P) lt.eq C lambda^(5 - n)$。现在展开 $ H^k Phi = H^(k - 1) T Phi + sum_(j = 0)^(k - 1) binom(k - 1, j) \( "ad"_H^j E \) H^(k - 1 - j) Phi . $ 首项利用共同谱把 $lambda T$ 吸收到对应的 $f_i$，归纳给 $O \( lambda^(- k) \)$。除以目标尺度 $lambda^(- k)$ 后，$j = 0 \, 1$ 两项由插值至多为 $C m^(- 1 \/ 2) lambda^(6 + j)$，$j gt.eq 2$ 各项至多为 $C_j m^(\( 1 - j \) \/ 2) lambda^(j + 1)$。这些量均有界，归纳完成。

#strong[转回谱概率。] $H_(u_i)$ 是同一串独立符号的加权和。协方差为 $s_(u_i) s_(u_j) \/ \( 1 + u_i + u_j \)$，极限矩阵 $ G_(i j) = frac(2 sqrt(c_i c_j), c_i + c_j) $ 是 $L^2 \( 0 \, oo \)$ 中函数 $sqrt(2 c_i) e^(- c_i x)$ 的 Gram 矩阵，严格正定。每一格的 d 维权向量为 $O_d \( m^(- 1 \/ 2) \)$。取 $h = lambda^(- 1 \/ 2)$。在频率立方体 $\[ - 2 \/ h \, 2 \/ h \]^d$ 内，各余弦自变量都小，平方和至少为频率长度平方乘正常数。故联合特征函数模被可积高斯控制。若 P 是所有 $\| H_(u_i) \| lt.eq h$ 的共同投影，则 $parallel P Omega parallel^2 lt.eq C h^d$。可用常数乘积函数 $product_i \( sin \( x_i \/ h \) \/ \( x_i \/ h \) \)^2$ 盖住指示函数，其 Fourier 变换支撑在上述立方体且模至多 $C_d h^d$。

现在取 $0 lt.eq f_i lt.eq 1$，在 $\[ - 1 \, 1 \]$ 上等于一。写 $p = chevron.l Omega \, Phi chevron.r$，则 $parallel Phi parallel lt.eq sqrt(p)$。由上一步的 k 阶矩及投影并界，$parallel \( 1 - P \) Phi parallel lt.eq C_k lambda^(- k \/ 2)$。故 $ p lt.eq C h^(d \/ 2) sqrt(p) + C_k lambda^(- k \/ 2) . $ 令 $k = d$ 得 $p lt.eq C lambda^(- d \/ 2)$，所求量子谱概率至多为 p。

== 无空间截断损失的长键矩
<无空间截断损失的长键矩>
#strong[引理 3.3（原态与插入态）。] 取 $phi.alt_t = psi_t$ 或 $T_u psi_t$，其中 $u gt.eq 1$ 可任意选定。对任意有限起点集 I、整数 $l gt.eq 1$ 和 $L gt.eq 2$，令 $S_l = sum_(i in I) h_(i \, i + l)$。有 $ parallel S_l phi.alt_t parallel + chevron.l S_l chevron.r_(phi.alt_t) & lt.eq C l log \( 2 l \) \,\
sum_(j gt.eq L) chevron.l d_j chevron.r_(phi.alt_t) & lt.eq C (1 + frac(\| t \| log^2 \( 2 L \), L)) . $ 常数与 u、t、I 无关。

#strong[证明。] 按引理 2.4 分成两族，各自取块长 $m = 2 l$。以下先对一族证明。相应 $S_l lt.eq C l cal(D)$，并且二者对易，因为块内交换保持块总自旋。

用引理 3.2，取足够多个固定参数比例。记 P 为所有归一化守恒量 $\| T_(u_i) \| lt.eq m^(- 1 \/ 16)$ 的共同谱投影。可令 $parallel P phi.alt_t parallel lt.eq C m^(- 10)$。对插入态，这是因为 $ parallel P T_u psi_t parallel^2 lt.eq parallel P psi_t parallel parallel T_u^2 psi_t parallel $ 且第二因子由引理 3.1 一致有界。这里可先固定例如 $d = 1600$，再令 m 增大。

在 $1 - P$ 上，按第一个超过阈值的指标作互斥分解。相应 $\| A \( u_i \) \| gt.eq c m^(- 9 \/ 16)$，所以 $ \( 1 - P \) phi.alt_t = sum_i A \( u_i \) xi_i \, #h(2em) sum_i parallel xi_i parallel^2 lt.eq C m^(9 \/ 8) . $ 引理 2.3 给某个统一 $alpha > 0$ 使 $parallel e^(alpha cal(D) \/ 2) \( 1 - P \) phi.alt_t parallel lt.eq C m^(9 \/ 16)$。将 $cal(D)$ 的谱在充分大常数乘 $log \( 2 m \)$ 处分割，低段用 $parallel phi.alt_t parallel = O \( 1 \)$，高段用指数界，得 $parallel cal(D) \( 1 - P \) phi.alt_t parallel lt.eq C log \( 2 m \)$。由块内对易，$S_l$ 的相应范数至多再乘 $C l$。

对 $zeta = P phi.alt_t$，不能假定它支撑在少数位置，也不能直接将涉及 K 的二次型界平方。我们使用 $ parallel S_l zeta parallel^2 lt.eq C l^4 (parallel K zeta parallel^2 + chevron.l K chevron.r_zeta) . $ 先在核域展开平方。起点相距至多 l 的项由 Cauchy 合计至多 $C l chevron.l S_l chevron.r_zeta$，而交换分解给 $S_l lt.eq C l^2 K$。其余项的两段不交，可把每条长键的上界 $C l sum h_j$ 相乘。求和后每对不交短键至多重复 $l^2$ 次。其乘积期望总和至多 $parallel K zeta parallel^2 + C chevron.l K chevron.r_zeta$，因为展开充分长的截断 K 的平方时，只有重叠项可能为负，且其绝对值由接触两项的期望控制。由图范数逼近，上式延伸到 K 的定义域，常数与 I 无关。

P 与 K 强对易。$parallel K^2 phi.alt_t parallel$ 一致有界，因为初时至多一次偏离，端项每次只增至多一层。故括号由 Cauchy 至多为 $C parallel zeta parallel$，坏谱贡献可忽略。有限个小 m 可对全态直接用同一平方估计。两族相加即得第一式。初始总偏离期望一致有界，第二式由引理 2.4 给出。


= 远端平均与实轴相位
<远端平均与实轴相位>
本节和下一节取制备 A，故 $Z_(*) a = b$，$Z_(*) b = a$。令 $Omega$ 为初始向量，$psi = e^(- i R^2 K) Omega$，$ell = log R$。下文的 $O_log \( B \)$ 表示范数至多 $C ell^C B$。指数可依赖预先固定的常数。我们同时处理 $phi.alt = psi$ 和 $phi.alt = T psi$，其中 $T = sqrt(1 + 2 u) thin A \( u \)$ 的实参数 $u gt.eq 1$ 可随 $R$ 变化。若讨论中间时刻，保持这个 $u$ 固定。

转移矩阵在实频率下携带相位 $e^(- i x^2 \/ 2)$。为看清它，取一段远端截点的平均，再对频率积分。前者抑制截点处的电流，后者抑制一个由初态单次翻转产生的误差。这两个操作各保留一次相消。

== 所需的相位估计
<所需的相位估计>
记 $L = ceil.l R^(3 \/ 2) ceil.r$，$bb(E)_j$ 表示对 $L lt.eq j < 2 L$ 的算术平均。引入上半平面解析收缩 $ cal(V)_j \( z \) = product_(i = 0)^(j - 1) exp \[ i z \( I - P_(* \, i) \) \/ R \] \, $ 小下标写在左边，倒序记 $cal(W)_j$。对这类辅助矩阵函数 U 定义解析向量列 $ G \( U \; z \) = vec(- U_(b a) \( - macron(z) \)^dagger phi.alt, U_(a a) \( - macron(z) \)^dagger phi.alt) . $ 内积第一项共轭。固定 $S > 1$，从 $ceil.l S R ceil.r$ 起依次取 $\[ m \, 2 m \)$，下一段从 $2 m$ 开始，覆盖至 L 前一格，末段可截短，另加 $\[ L \, 2 L \)$。每段左端记 m，$N_m$ 为段内偏离数。给定常数 $A_0 > 0$，记 $P^(+)$ 为各段同时满足 $ N_m lt.eq ell^(A_0) R^2 \/ m + 2 $ 的投影，作用于物理链。

#strong[引理 4.1（实轴相位）。] 取 $1 lt.eq Q lt.eq ell^B$，其中 B 任意固定。若测试向量 $chi$ 的范数至多一、与 x 无关，且各段 $chevron.l chi \, N_m chi chevron.r$ 不超过上述限额，则 $ integral_(- Q)^Q lr(|⟨chi \, bb(E)_j [Z_(*) cal(V)_j \( x \) \( a ⊗ phi.alt \) - e^(- i x^2 \/ 2) G \( cal(V)_j \; x \)]⟩|) d x = O_log \( R^(- 1 \/ 2) \) . $ 在 $P^(+)$ 的值域内还有移动截点版本。取整数 $0 lt.eq d lt.eq \( S - 1 \) R$，$s = d \/ R$，写 $cal(V)_j = cal(V)_d U_j$，令 $ p \( z \) & = bb(E)_j U_j \( z \) \( a ⊗ phi.alt \) \,\
v \( z \) & = "adj" \( cal(V)_d \( z \) \) thin Z_(*) thin "adj" \( cal(W)_d \( z \) \) thin bb(E)_j G \( U_j \; z \) . $ 这里 $"adj"$ 仅作二阶辅助矩阵的余子式转置。两列在上半平面一致有界。对任意固定 $chi = P^(+) chi$，$parallel chi parallel lt.eq 1$，一致有 $ integral_(- Q)^Q \| chevron.l chi \, p \( x \) - e^(- i x^2 \/ 2 - i x s) v \( x \) chevron.r \| thin d x = O_log \( R^(- 1 \/ 2) \) . $ 两式的上确界均取在积分之外。

== 截点处的算符误差
<截点处的算符误差>
#strong[证明。] 先用 $k = x \/ R \, med q = e^(i k) \, med delta = 1 - q$ 计算第 2 节的 $V_j \, W_j \, M_j$。在 $\| x \| lt.eq 2 Q$ 上，单程每因子范数至多 $e^(C k^2)$，与对应指数因子相差 $O \( k^2 \)$。长度 $O \( L \)$ 的任意一程因而有界，整程替换误差 $O \( L k^2 \)$。以下所有估计对这段实频率一致。

写 $eta = e^(- i tau K) eta_0$，$eta_0 = Omega$ 或 $T Omega$，$0 lt.eq tau lt.eq R^2$。在远区 $F = \[ L - 2 \, 5 L \]$，偏离数 $N_F$ 的非归一期望记 $D_F$。引理 3.3 给 $ D_F = O_log \( R^2 \/ L \) \, #h(2em) sqrt(L \( 1 + D_F \)) = O_log \( R \) . $

先说明一个向量估计。设有 $O \( L \)$ 项 $C_i$，算符范数一致有界，对 $N_F$ 只连接层数差有固定上界的子空间。每项对应远区的两格，每格出现次数有界。令 $E_i$ 投影到对应两格至少一格偏离的空间。若 $\( 1 - E_i \) C_i \( 1 - E_i \) = 0$，则 $ ∥sum_i C_i eta∥ lt.eq C sqrt(L \( 1 + D_F \)) . $ 在 $N_F = n$ 层上，含输入投影 $E_i$ 的项用 $sum_i E_i lt.eq C N_F$ 和 Cauchy 估计。其余项输出在 $E_i$ 中，把投影移到测试向量上，同法只需考虑 $n + O \( 1 \)$ 层。按 n 平方求和，层间重叠次数有界。此估计适用于双行矩阵元所组成的下列各项。每程经过 F 的连续一段，辅助格与这段的总偏离守恒，进出至多改变一个偏离。

令 $F_(i j)$ 表示 $\( sigma_i times sigma_j \)$ 的任一固定分量。设 $B_i$ 是 $M_i$ 的辅助矩阵元，允许乘 $q^(- i)$ 和有界常系数。它仅作用于 i 以前且 $parallel B_(i + 1) - B_i parallel lt.eq C \| k \|$。我们断言，对 $I = \[ L - 1 \, 2 L - 2 \]$ 有 $ ∥sum_(i in I) B_i F_(i \, i + 1) eta∥ = O_log \( 1 \) . $ 为此比较跨度 h 和 $2 h$ 的同类和，各除以跨度。三格环流 $G_i = F_(i \, i + h) + F_(i + h \, i + 2 h) - F_(i \, i + 2 h)$ 满足 $G_i = Q_i G_i Q_i$，其中 $Q_i$ 是三格全对称空间的补投影，等于三对交换能投影之和乘 $2 \/ 3$。由引理 3.3，$D = sum_(i in I) Q_i$ 满足 $ parallel D eta parallel + chevron.l eta \, D eta chevron.r lt.eq C h log \( 2 h \) . $

当 $i + 2 h < j$ 时有 $parallel \[ Q_i \, B_j \] parallel lt.eq C h k^2$。确实，在一程内交换三格中的任意两格，只改变两个因子。若 $h \| k \| gt.eq 1$，直接用 $O \( \| k \| \)$。否则把两因子之间的乘积写成 $I + O \( h \| k \| \)$。恒等部分只剩二因子次序的 $O \( k^2 \)$ 误差，其余部分再乘 $O \( \| k \| \)$ 即可。双程逐程处理。

展开 $parallel sum_(i in I) B_i G_i eta parallel^2$。相距至多 $2 h$ 的项由 Cauchy 合计至多 $C h chevron.l eta \, D eta chevron.r$。对 $i + 2 h < j$，把右侧 $Q_j$ 移到左向量，再把左侧 $Q_i$ 移过 $B_j$，得到模上界 $ C parallel Q_i Q_j eta parallel^2 + C h k^2 parallel Q_i eta parallel thin parallel Q_j eta parallel . $ 第一项求和至多 $C parallel D eta parallel^2 + C h chevron.l eta \, D eta chevron.r$，只需在展开平方后扣除近对。第二项求和至多 $C h k^2 L chevron.l eta \, D eta chevron.r$。因 $L k^2 = o \( 1 \)$，环流和的范数至多 $C h log \( 2 h \)$。

比较两个跨度时，再将第二条短边的系数从 $B_i$ 换成 $B_(i + h)$。系数差除以 $h \| k \|$ 后有界，仍不接触该边。该边叉积在两格全正向时压缩为零。故每级归一化后的换系数费用至多 $C \| k \| sqrt(L \( 1 + D_F \))$。平移求和端点只损失 $O \( 1 \)$。逐次加倍至 $h gt.eq L$，末项用算符范数即可，得断言。零频处可直接略掉系数差。

== 保留初态的单次翻转
<保留初态的单次翻转>
取 $i = j - 1$。引理 2.2 的端点式加上真正跨界的键，给出 $ \[ K \, M_j \] = delta^2 / 2 \[ M_i \, P_(* \, i) \] + \[ h_i \, L_i M_i L_i \] . $ 观察 $a a$ 分量与 $q^(- j)$ 倍 $b a$ 分量，分别减去零和 $lambda = delta^2 \/ \( 2 q \) = cos k - 1$ 乘该读数本身。余式的一次项来自 $delta { \[ h_i \, P_(* \, i) \] \, M_i }$，是上一小节带系数叉积的线性组合乘 $delta$。其余项范数至多 $C k^2$，在 i 和 $i + 1$ 两格全为 a 时压缩为零。事实上 $h_i$ 消灭该向量，$P_(* \, i)$ 压缩为 $\| a chevron.r chevron.l a \|$，$M_j$ 的 $b a$ 分量压缩为 $q \( M_i \)_(b a)$，恰给所减的 $lambda$。

先对 j 平均再用 Duhamel 公式。扣除相位后，两分量从初值传播到终态的向量误差均至多 $ frac(C R^2, L) [\| k \| thin O_log \( 1 \) + k^2 sup_tau sqrt(L \( 1 + D_F \))] = O_log \( R^(- 1 \/ 2) \) . $ 这里用到的算符均为有限支撑，在核域上算出的有界对易子允许对演化求导。

初值中有一项需要保留到积分之后。写 $c_i = \| a chevron.r_i chevron.l b \|$，$d_i = c_i^dagger c_i$。辅助基下 $ L_i = "diag" \( 1 \, q \) + delta mat(delim: "(", - d_i, c_i^dagger; c_i, d_i) . $ 在至多 r 个偏离的固定层截断上，对一程展开。一次选择的不同位置中，若有 A 个消去、B 个产生和 D 个对角投影，则 $A + D lt.eq r$，$\| A - B \| lt.eq 1$，所以总次数 $n lt.eq 2 r + 1$。对每个固定次序，矩阵绝对列和至多 $C_r \| delta \|^n j^B$，因为消去和投影只能在输入偏离处。绝对行和同理至多 $C_r \| delta \|^n j^A$。由行列和界，所有 $n gt.eq 2$ 项的算符范数合计 $O_r \( j k^2 \)$。一次对角项仅 $O_r \( \| k \| \)$。两程相乘时，先作用一程至多多出一个偏离，两个一次项的乘积仍为 $O_r \( j k^2 \)$。

此处 $eta_0$ 至多含一个偏离。端矩阵 $D \( q \) = Z_(*) + O \( \| k \| \)$，零阶 $b a$ 项为 $q^j$。$a a$ 的一次翻转分别来自正程消去、逆程产生，两者系数均为 $delta q^i$，而 $c_i + c_i^dagger = Z_i$。写 $ A_j & = \( M_j \)_(a a) phi.alt \, #h(2em) B'_j = \( q^(- j) \( M_j \)_(b a) - e^(- i x^2 \/ 2) \) phi.alt \,\
Z \( x \) & = sum_(i < 2 L) Pr_j \( i < j \) e^(i x i \/ R) xi_i \, #h(2em) xi_i = e^(- i R^2 K) Z_i eta_0 . $ 由 $R^2 lambda = - x^2 \/ 2 + O \( R^2 k^4 \)$，得到 $ parallel bb(E)_j A_j - delta Z parallel + parallel bb(E)_j B'_j parallel + bb(E)_j \( parallel A_j parallel^2 + parallel B'_j parallel^2 \) = O_log \( R^(- 1 \/ 2) \) . $ 最后的平方平均由首列和 $q^j e^(- i x^2 \/ 2) b ⊗ phi.alt$ 的距离平方展开得到。交叉项只需 $bb(E)_j B'_j$，而 $parallel M_j parallel lt.eq 1 + O \( L k^2 + \| k \| \)$。

== 先固定测试向量，再取频率平均
<先固定测试向量再取频率平均>
只需测试任一辅助行 $alpha$，对应的物理向量记 $chi_0$。置 $ u_j = \( W_j \)_(a alpha) chi_0 \, #h(2em) v_j = q^(- j) \( W_j \)_(b alpha) chi_0 . $ 左乘 $W_j^dagger$，用 $W_j^dagger W_j = I + O \( L k^2 \)$ 并替换为指数因子。主列 $q^j W_j^dagger \( b ⊗ phi.alt \)$ 恰给所需 G，误差 $O \( L k^2 \)$。确实，对未替换的因子 $"adj" L_i \( q \) = q L_i \( 1 \/ q \)$，不同格的物理矩阵元对易，故整程取余子式转置时倒序。具体地，$q^j \( W_j^dagger \)_(a b) = - \( V_j \( - x \) \)_(b a)^dagger$，$q^j \( W_j^dagger \)_(b b) = \( V_j \( - x \) \)_(a a)^dagger$，这里 $V_j \( - x \)$ 取 $q = e^(- i x \/ R)$。这样只剩下 $ bb(E)_j #scale(x: 120%, y: 120%)[\[] chevron.l u_j \, A_j chevron.r + chevron.l v_j \, B'_j chevron.r #scale(x: 120%, y: 120%)[\]] $ 的实频 $L^1$ 范数要估计。

先估测试列随截点的变化。取一段 $\[ m \, m' \)$，可把右端截在本段任意位置，记 $r = R \/ m$。用辅助 $a ⊗ chi_0$ 压缩该段任一方向的指数单程，得解析标量 g。$g \( 0 \) = parallel chi_0 parallel^2$，且 $- i g' \( 0 \)$ 为段内偏离期望除以 R，因为 $I - P_(* \, i)$ 的 aa 压缩是 $d_i$。对 $g \( 0 \) - Re g$ 用半平面 Poisson 公式，除以高度后单调取零，得到 $ integral_(bb(R)) frac(g \( 0 \) - Re g \( x \), x^2) thin d x = pi \( - i g' \( 0 \) \) lt.eq pi / R \( ell^(A_0) R^2 \/ m + 2 \) . $ 实轴酉性将分子变成出入向量距离平方的一半。所以在 $\[ - 2 Q \, 2 Q \]$ 上，a 输入的向量误差为 $O_log \( sqrt(r) \)$，这里和下文的向量误差取 $L^2 \( d x \)$。

对 b 输入要先扣相位 $q^(m' - m)$。由余子式，原单程的 bb 元等于这一相位乘反向负角单程的 aa 元。换成酉指数后，逐频误差为 $O \( m k^2 \)$。酉性使 b 输入的非对角输出平方范数等于输入平方范数减对角输出平方范数，所以它至多是反向负角 a 输入的非对角输出平方范数加 $O \( m k^2 \)$。积分开根后额外代价 $O_log \( sqrt(m) \/ R \) = O_log \( sqrt(r) \)$，这里用 $m lt.eq L$。恢复原单程也在此精度内。段前各物理矩阵元与本段矩阵元对易，可以移出估计。因此 $u_j \, v_j$ 在这一段内各变化 $O_log \( sqrt(r) \)$。

特别地，取 $m = L$，两列都可冻结于 L。变化量 $O_log \( R^(- 1 \/ 4) \)$ 乘前述平方平均积分的平方根，得 $L^1$ 代价 $O_log \( R^(- 1 \/ 2) \)$。冻结后的项按前述均值估计，只剩 $delta chevron.l u_L \, Z chevron.r$。

为此证明 $parallel chevron.l u_L \, Z chevron.r parallel_(L^2 \( \[ - Q \, Q \] \)) = O_log \( sqrt(R) \)$。首先，$parallel sum_i v'_i xi_i parallel lt.eq C parallel v' parallel_(ell^2)$。这是因为 $eta_0$ 在低偏离层上，消去部分用 Cauchy 和 $sum parallel c_i eta_0 parallel^2 lt.eq parallel eta_0 parallel^2$，产生部分取伴随并允许增加一层。因此 $parallel Z parallel lt.eq C sqrt(L)$，而对任意固定向量 w、长度至多 $2 pi R$ 的区间 I，补全周期得 $ parallel chevron.l w \, Z chevron.r parallel_(L^2 \( I \))^2 lt.eq 2 pi R sum_i \| chevron.l w \, xi_i chevron.r \|^2 lt.eq C R parallel w parallel^2 . $

将 $u_L$ 换为酉指数列，对此内积的误差至多 $O_log \( L^(3 \/ 2) \/ R^2 \)$。将指数列写成远段之前的首项与各段增量之和。每一项 h 在整条实轴上有界，且为频率落在 $\[ 0 \, C \/ r \]$ 的有限指数和，因为单格生成元的本征值为 0 和 $2 \/ R$。又有 $parallel h parallel_(L^2 \( \[ - 2 Q \, 2 Q \] \)) = O_log \( sqrt(r) \)$，首项取 $r = 1$ 即可。故 $parallel h' parallel_(L^2 \( \[ - Q \, Q \] \)) = O_log \( r^(- 1 \/ 2) \)$。 具体地，取 Fourier 变换在 $\[ - C \, C \]$ 上为一的 Schwartz 核，缩放至宽 r 后对核求导并卷积 h。核导数的一范数为 $O \( 1 \/ r \)$，来自 $\[ - 2 Q \, 2 Q \]$ 之外的卷积逐点至多 $C' r^(- 1) \( 1 + Q \/ r \)^(- 4)$。

将 $\[ - Q \, Q \]$ 分为长度可比 r 的小区间。在每段把 h 冻结于范数不超过该段均方根的点，其余部分对导数积分。对冻结向量和每个固定导数向量应用周期界，用积分三角不等式、Cauchy，再逐段平方求和，得到 $ parallel chevron.l h \, Z chevron.r parallel_2^2 lt.eq C R \( r^(- 1) parallel h parallel_2^2 + r parallel h' parallel_2^2 \) = O_log \( R \) . $ 这里已对所有频率小段求和。剩下的空间倍增段只有 $O \( ell \)$ 个。合并并乘回 $delta = O_log \( 1 \/ R \)$，即得引理第一式。

最后移至 d。对未替换因子，$"adj" V_d = q^d V_d^dagger$，逆程亦同。又 $G \( V_d U \) = "adj" \( W_d \) G \( U \)$，由分离支撑及负角逐元取伴随直接得到。这里用了 $G$ 的定义中逐元负角取伴随会把近端乘积变为 $W_d$ 的辅助转置。故对指数列，上式均仅差 $O \( L k^2 \)$。将第一式中的向量左乘 $cal(V)_d^dagger Z_(*)$，即出现相位 $e^(- i x^2 \/ 2 - i x s)$。测试向量此时变为 $Z_(*) cal(V)_d \( x \) chi$，仍在 $P^(+)$ 内，导数也在该空间且范数至多 $2 s$。把它写成零点值加导数积分，对每个固定导数向量用第一式，再用 Fubini，最多多付 $1 + 4 Q s$ 倍。由此得第二式，证毕。


= 同一解析比较给出的偏离下界和尾部上界
<同一解析比较给出的偏离下界和尾部上界>
引理 4.1 把两个解析列在实轴上的差控制到 $R^(- 1 \/ 2)$ 乘对数幂。为了把这个精度转到上半平面，先构造相位完全匹配的二阶数值矩阵。其可逆性由一个自由参数 $mu$ 控制。靠近实轴时，这个比较给出偏离总数的下界。在较高的虚轴位置，它限制了扩散截点以后的转移振幅。

== 显式参考矩阵
<显式参考矩阵>
#strong[引理 5.1（两列解）。] 设 $0 < mu < 1$，并记 $ c = sqrt(log \( 1 \/ mu \) \/ pi) \, #h(2em) C = mat(delim: "(", 0, - c; c, 0) \, quad E = "diag" \( 0 \, 1 \) \, quad X = mat(delim: "(", 0, 1; 1, 0) . $ 存在整向量 $f = \( f_0 \, f_1 \)^(sans(T))$ 和常相位 $theta$，使得 $ f' = \( C - i z E \) f \, #h(2em) F \( z \) = \[ f \( z \) \, e^(- i theta) X overline(f \( - macron(z) \)) \] \, #h(2em) F' = \( C - i z E \) F + i z F E . $ 在上半面每列范数至多一，在实轴恰为一。沿虚轴有 $\| f_0 \( i y \) \|^2 - \| f_1 \( i y \) \|^2 = mu$。 任取实 s，写 $ F_s \( z \) = F \( z + s \) "diag" \( 1 \, e^(- i s^2 \/ 2) \) = \[ p_s \( z \) \, q_s \( z \) \] . $ 其行列式为常数，模为 $mu$，上半面 $parallel F_s^(- 1) parallel lt.eq sqrt(2) \/ mu$。对实 x 有 $ q_s \( x \) = sqrt(1 - mu^2) thin e^(i x^2 \/ 2 + i x s) p_s \( x \) + mu e_s \( x \) \, $ 其中 $p_s \, e_s$ 是标准正交基。

#strong[证明。] 置 $lambda = - i c^2$，$k_z \( t \) = exp \( i z t + i t^2 \/ 2 \)$。对 $Im z > 0$ 定义 $ H \( z \) = 1 / lambda + integral_0^1 t^(lambda - 1) \( k_z \( t \) - 1 \) thin d t + integral_1^oo t^(lambda - 1) k_z \( t \) thin d t . $ 先在 $Re lambda > 0$ 利用 $i t partial_t k_z = \( - z t - t^2 \) k_z$ 分部积分，再对 $lambda$ 作解析延拓，得 $H'' + i z H' = - i lambda H = - c^2 H$。故 $tilde(f) = \( H \, - H' \/ c \)^(sans(T))$ 满足所述方程，并依方程整延拓。

对目标 $lambda$，在 $0 < t < 1$ 用 $\| k_z \( t \) - 1 \| lt.eq \| z \| t + t^2 \/ 2$。对 $t gt.eq T gt.eq 2 \( 1 + \| z \| \)$ 用 $\| z + t \| gt.eq t \/ 2$ 分部积分一次，H 与 $H'$ 的尾项分别为 $O_c \( T^(- 2) \)$、$O_c \( T^(- 1) \)$。在中间积分段直接取模。故积分连续至实轴，闭上半面 $parallel tilde(f) \( z \) parallel lt.eq C_c \( 1 + \| z \| \)$。实轴微分方程斜厄米，故范数在实轴恒定。

用 Gamma 积分计算原点数据。下文用到的递推式和反射公式见 \[5\]。给无穷端先加因子 $e^(- epsilon.alt t^2 \/ 2)$ 再令 $epsilon.alt arrow.b 0$，在 $0 < Re nu < 2$ 得 $ I \( nu \) = integral_0^oo t^(nu - 1) e^(i t^2 \/ 2) thin d t = 2^(nu \/ 2 - 1) e^(i pi nu \/ 4) Gamma \( nu \/ 2 \) . $ 该条带内原积分收敛，分部积分保证阻尼极限相同。按 H 的方式在零端减常数，可延拓至 $- 1 < Re nu < 2 \, med nu eq.not 0$。于是 $H \( 0 \) = I \( lambda \)$，$H' \( 0 \) = i I \( 1 + lambda \)$。令 $v = c^2 \/ 2$，用 Gamma 反射公式及递推得 $ frac(\| tilde(f)_1 \( 0 \) \|^2, \| tilde(f)_0 \( 0 \) \|^2) = 2 / c^2 frac(\| Gamma \( 1 \/ 2 - i v \) \|^2, \| Gamma \( - i v \) \|^2) = tanh \( pi v \) . $ 取 $f = tilde(f) \/ parallel tilde(f) \( 0 \) parallel$。零点平方差为 $e^(- 2 pi v) = mu$，由微分方程沿虚轴保持不变。对 $f \( z \) \/ \( 1 - i epsilon.alt z \)^2$ 的任意单位标量投影在大半圆上用最大模原理，令 $epsilon.alt arrow.b 0$ 得 $parallel f parallel lt.eq 1$。先对每个 $mu$ 完成此步，后面不需增长常数 $C_c$ 对 $mu$ 一致。

令 $h \( z \) = X overline(f \( - macron(z) \))$。直接微分得 $h' = \( C - i z E + i z I \) h$，故 $det \[ f \, h \]$ 恒为原点值 $mu$。实轴上 $\( f^dagger h \)' = i x f^dagger h$，其模由行列式和两列单位范数确定。取 $theta$ 抵消原点相位即得各式。逆范数界用二阶伴随矩阵的 Frobenius 范数，证毕。

== 从边界误差到内部值
<从边界误差到内部值>
以下两次比较共用一个初等估计。设 $g_1 \, g_2$ 在上半平面有界解析且连续到实轴，模均至多固定常数，$\| g_1 \| lt.eq 1$。记 $ epsilon_Q = integral_(- Q)^Q \| g_1 \( x \) - e^(- i x^2 \/ 2 - i x s) g_2 \( x \) \| thin d x \, #h(2em) B \( z \) = \[ g_1 \( z \) \, g_2 \( z \) \] F_s \( z \)^(- 1) . $ 在实轴沿 $p_s \, e_s$ 分解 B，第一项为 $g_1$，第二项模至多 $mu^(- 1) \| g_1 - e^(- i x^2 \/ 2 - i x s) g_2 \| + C' mu$。 其余实轴可用全局界 $C' \/ mu$。于是 $ \| g_1 \( i y \) \| lt.eq parallel f \( s + i y \) parallel exp [C' (frac(epsilon_Q \/ mu + Q mu, y) + frac(y log \( 2 \/ mu \), Q))] \, #h(2em) y > 0 . $ 这里先对 B 乘任一固定单位列所得标量的对数模用 Poisson 上界，再取上确界。上界可由有界解析函数的次调和不等式得到，零点处可先对模加正数再趋零。区间内用 $log \( 1 + v \) lt.eq v$，区间外的 Poisson 质量至多常数乘 $y \/ Q$。

== 必须穿过扩散带的总偏离
<必须穿过扩散带的总偏离>
#strong[命题 5.2（总量下界）。] 令 $N \( t \) = chevron.l psi \, cal(N) psi chevron.r$，$t = R^2$。则 $ liminf_(R arrow.r oo) frac(N \( R^2 \), R sqrt(log R)) gt.eq 1 / sqrt(2 pi) . $

#strong[证明。] 取 $phi.alt = psi$，在引理 4.1 第一式中用 $b ⊗ psi$ 测试。引理 3.3 保证各段偏离期望满足足够大的固定对数限额。记 $ g \( z \) = bb(E)_j chevron.l a ⊗ psi \, cal(V)_j \( z \) \( a ⊗ psi \) chevron.r . $ 于是上面的比较可取 $s = 0 \, med g_1 = g \, med g_2 \( z \) = overline(g \( - macron(z) \))$，当 $Q = ell^2$ 时 $epsilon_Q = O_log \( R^(- 1 \/ 2) \)$。解析收缩 g 满足 $g \( 0 \) = 1$，逐因子求导给 $ 0 lt.eq - i g' \( 0 \) = R^(- 1) bb(E)_j sum_(i < j) chevron.l psi \, d_i psi chevron.r lt.eq N \/ R . $ 与引理 4.1 的段估计一样，由 Poisson 公式 $\( 1 - Re g \( i y \) \) \/ y$ 是非负边界值 $1 - Re g \( x \)$ 对 $d x \/ \[ pi \( x^2 + y^2 \) \]$ 的积分，故上界为 $y arrow.b 0$ 时的极限 $- i g' \( 0 \)$。

固定 $0 < nu < 1 \/ 2$ 和 $d_0 > 0$，取 $mu = R^(- nu)$，$y = d_0 \/ sqrt(ell)$。比较式指数趋零。要计算 $parallel f \( i y \) parallel$，置 $w \( d \) = f \( i d \/ sqrt(ell) \)$。则 $ w' \( d \) = \( H + i d E \/ ell \) w \( d \) \, #h(2em) H = i C \/ sqrt(ell) . $ H 厄米，特征值为 $plus.minus h$，$h = sqrt(nu \/ pi)$。由 $parallel w parallel lt.eq 1$ 和常数变易法，对每个固定 $d > 0$ 有 $w \( d \) = e^(d H) w \( 0 \) + O_d \( ell^(- 1) \)$。 因此 $w \( 0 \)$ 在正特征空间的投影范数上极限至多 $e^(- d h)$。让 d 任意大可知该投影趋零。又 $parallel w \( 0 \) parallel = 1$，故 $parallel f \( i y \) parallel arrow.r e^(- d_0 h)$。综合得 $ liminf_(R arrow.r oo) frac(N \( R^2 \), R sqrt(ell)) gt.eq frac(1 - e^(- d_0 h), d_0) . $ 依次令 $d_0 arrow.b 0 \, med nu arrow.t 1 \/ 2$，即得命题。

== 扩散截点之后的单程衰减
<扩散截点之后的单程衰减>
#strong[命题 5.3（虚轴估计）。] 沿用引理 4.1 的 $d \, s = d \/ R \, S \, P^(+)$ 和 $phi.alt$。给定正常数 $c_0 \, C_0 \, H_0$，在非空范围 $ c_0 ell^(3 \/ 4) lt.eq y lt.eq C_0 ell^(H_0) $ 内取 $q = e^(- y \/ R) \, med u = q \/ \( 1 - q \)$，插入态 $T psi$ 使用这个 u。令 $V_(gt.eq d) = L_d \( q \) L_(d + 1) \( q \) dots.h.c$，仅需在辅助 a 输入上取强极限。存在依赖各固定参数的常数 $C_1$，使得一致有 $ parallel P^(+) V_(gt.eq d) \( a ⊗ phi.alt \) parallel lt.eq R^(- 1 \/ 4) ell^(C_1) exp [(frac(s, 2 pi) + o \( 1 \)) ell / y] . $

#strong[证明。] 在解析比较中取 $g_1 \, g_2$ 为引理 4.1 中 p、v 对同一个 $chi = P^(+) chi$ 的内积。必要时同除以固定常数，以保证 $\| g_1 \| lt.eq 1$。先取 $Q = ell^(H_0 + 3)$，由该引理有 $epsilon_Q = O_log \( R^(- 1 \/ 2) \)$。再取 $mu = R^(- 1 \/ 2) ell^P$，固定 P 大于误差中对数幂加二。于是比较式的指数趋零。此时才对各固定测试向量取上确界，得到 $parallel P^(+) p \( i y \) parallel lt.eq C' parallel f \( s + i y \) parallel$。

这里 $y > 2 c$ 最终一致成立。置 $ r = frac(2 c, y + sqrt(y^2 - 4 c^2)) . $ 沿横线 $x + i y$ 有 $\| f_1 \| lt.eq r \| f_0 \|$。若某点 $w = \| f_1 \| - r \| f_0 \| > 0$，则在 $w > 0$ 处几乎处处满足 $ w' gt.eq \( y - r c \) \| f_1 \| - c \| f_0 \| = \( y - r c \) w . $ 这迫使 w 向右指数增长，与有界性矛盾。由虚轴平方差等于 $mu$，再沿横线对 $f'_0 = - c f_1$ 积分得 $ parallel f \( s + i y \) parallel lt.eq sqrt(mu \( 1 + r^2 \) \/ \( 1 - r^2 \)) thin e^(c r s) \, #h(2em) c r = \( 1 + o \( 1 \) \) ell \/ \( 2 pi y \) . $ 最后一步使用 $ell \/ y^2 = o \( 1 \)$。这就确定了指数中截点 s 的系数。

还须从平均有限截点返回无穷乘积。在虚轴，各因子都是收缩，指数因子换成 $L_i \( q \)$ 的总代价 $O \( L y^2 \/ R^2 \)$。对辅助 a 输入，有限支撑向量在右端再加足够远的正向格时输出不变，故强极限存在。对任意从 $j gt.eq L$ 开始的有限尾程，以概率 $1 - q$ 独立选择各格作交换，乘积即随机置换的平均。若被选位置都沿 a，置换保持输入。由 Jensen 不等式，尾程与恒等的向量差平方至多 $ 4 \( 1 - q \) sum_(i gt.eq L) chevron.l phi.alt \, d_i phi.alt chevron.r = O_log \( R^(- 1 \/ 2) \) \, $ 末步用引理 3.3。左侧乘积不放大误差。故对每个 j 延长至无穷、再平均的总代价 $O_log \( R^(- 1 \/ 4) \)$，可并入命题的对数幂，证毕。

当 $y = ell^(3 \/ 4)$ 时，$log ell = o \( ell \/ y \)$，对数幂可以并入指数余项。对更高的 y 保留该因子，后续选择小谱区截断时会用到这一点。


= 截点两侧的估计与增长窗电流
<截点两侧的估计与增长窗电流>
本节和接下来的两节只用 A。始终记 $psi = e^(- i R^2 K) Omega$，省略期望下标。把第 5 节的尾部估计与前缀的算符界合并，可以控制扩散带内的块自旋亏损。要保留主常数，必须同时利用双行的两程。

== 由守恒量移回真实态
<由守恒量移回真实态>
设 $d \/ R = s$ 在固定有界正区间，$q = e^(- y \/ R)$，$u = q \/ \( 1 - q \)$，其中 y 在命题 5.3 的范围。写 $T = T_u$，$gamma = sqrt(1 + 2 u)$，令 $V$ 表示从 d 开始的单程作用在辅助 a 输入上，视为从物理空间到带辅助格空间的收缩。则

$ T = gamma V^dagger M_d V . $

下文 $E_R$ 表示范数不超过 $R^(- 1) ell^C$ 的误差，固定指数 C 可以逐处增大。所有估计允许依赖预先固定的对数幂。

#strong[引理 6.1（前缀截断）。] 设 Q 为前 d 格上的自伴收缩，$parallel \[ Q \, T \] parallel lt.eq R^(- 1 \/ 2) ell^C$。给定任意固定 $H > 0$，有

$ parallel T Q psi parallel^2 & lt.eq C_H ell^(- H) + ell^(C_H) exp #h(-1em) [(s / pi + o \( 1 \)) ell / y] b_Q \,\
b_Q & = min { parallel Q M_d Q parallel \, parallel M_d Q^2 parallel } . $

多项式损失的指数不依赖 Q。对任意固定 $D > 0$，还有

$ parallel Q psi parallel lt.eq C_D ell^(- D \/ 2) + C_D ell^D #scale(x: 120%, y: 120%)[\(] parallel \[ T \, Q \] parallel + parallel T Q psi parallel #scale(x: 120%, y: 120%)[\)] . $

#strong[证明。] 采用命题 5.3 的远段和好投影 $P^(+)$。每段起点 l 的限额取 $B_l + 2$，$B_l = ell^(A_0) R^2 \/ l$，段内偏离数为 $N_l$。置 $P_0 = product_l \( 1 - N_l \/ B_l \)_(+)$。由引理 3.3 的尾界，段数 $O \( ell \)$，增大固定 $A_0$ 即可使 $parallel \( 1 - P_0 \) psi parallel lt.eq ell^(- H)$。单程经过每段最多改变一个偏离。将其分为三条偏离数带，每条均为收缩，逐段换序得到

$ parallel V P_0 - P_0 V parallel lt.eq 3 sum_l B_l^(- 1) lt.eq R^(- 1 \/ 2) ell^C \, #h(2em) P^(+) V P_0 = V P_0 . $

辅助空间上的物理算符默认补恒等。这些关系先对有限程成立，再取强极限。故 $V P_0 psi$ 的范数由 $P^(+) V psi$ 的范数加换序误差控制。

由引理 3.1，$parallel T psi parallel + parallel T^2 psi parallel$ 一致有界。以 $O \( R^(- 1 \/ 2) ell^C \)$ 的代价把 $parallel T Q psi parallel^2$ 写成 $chevron.l T^2 psi \, Q^2 psi chevron.r$。此时在最右插入 $P_0$ 只付 $O \( ell^(- H) \)$。将一个 T 移至右向量，可选在 Q 之前停止，或再移过一个 Q。两式分别为

$ gamma chevron.l P^(+) V T psi \, M_d Q^2 V P_0 psi chevron.r \, #h(2em) gamma chevron.l P^(+) V T psi \, Q M_d Q V P_0 psi chevron.r $

加上述误差。这里 Q 和 $M_d$ 不接触远段，故左边可插入 $P^(+)$。命题 5.3 的两份 $R^(- 1 \/ 4)$ 抵消 $gamma$ 的增长，得第一式。增大 Q 的对易误差中的固定幂只改变从何时起成立，不改变乘在 $b_Q$ 前的幂。

再取光滑 $0 lt.eq g lt.eq 1$，在 $\[ - 1 \, 1 \]$ 上为一，支撑于 $\[ - 2 \, 2 \]$。用 $g \( ell^D T \)$ 分开 $Q psi$。补项范数至多 $ell^D parallel T Q psi parallel$。主项将 g 移过 Q，按 Fourier 积分只付 $C_D ell^D parallel \[ T \, Q \] parallel$，再用引理 3.1 的单参数小球界即得第二式。

== 块亏损的两个尺度
<块亏损的两个尺度>
#strong[引理 6.2（不交块的一致估计）。] 在前 d 格中任取不交的 n 格块，$cal(D) = sum_J D_J$。对所有分块一致有

$ n = m : quad & chevron.l cal(D) chevron.r lt.eq (frac(s, pi lambda_(*)) + o \( 1 \)) ell^(1 \/ 4) \,\
R \/ ell^62 lt.eq n lt.eq 8 m : quad & chevron.l cal(D) chevron.r lt.eq C #scale(x: 120%, y: 120%)[\(] n ell \/ R + log \( R \/ n \) #scale(x: 120%, y: 120%)[\)] . $

#strong[证明。] 第一种情形取 $y = ell^(3 \/ 4)$，第二种取 $y = kappa R \/ n$。均有 $n y \/ R arrow.r kappa$，第二种的 y 在固定倍数的 $ell^(3 \/ 4)$ 与 $ell^62$ 之间。引理 2.3 的单块系数趋于

$ k_(*) = 2 / kappa \( 1 + 4 kappa \/ pi \)^2 \, #h(2em) lambda_(*) = log \( 1 + 1 \/ k_(*) \) . $

因 $0 lt.eq D_J lt.eq 1 + 2 \/ n$，对先固定的 $0 < lambda < lambda_(*)$，指数夹逼最终适用。取 $Q = g_1 \( cal(D) - D_0 \)$，其中光滑 $g_1$ 在负半轴为零，在 $\[ 1 \, oo \)$ 为一，值域在 $\[ 0 \, 1 \]$。于是 $b_Q lt.eq e^(- lambda D_0)$。单程穿过一块时守恒块与辅助格的总角动量，故它与块平均 Pauli 分量的对易子至多 $2 \/ n$，与 $D_J$ 的对易子至多 $12 \/ n$。块数为 $O \( y \)$，乘上 $gamma$ 后仍给 $parallel \[ cal(D) \, T \] parallel lt.eq R^(- 1 \/ 2) ell^C$。对 $g'_1$ 作 Fourier 积分，利用 $\[ e^(i v cal(D)) \, T \]$ 的线性增长界，得 Q 所需的同阶界。

统一取引理 6.1 中 $H = 500 \, D = 80$。当 $n = m$，取 $D_0 = \( s \/ \( pi lambda \) + eta \) ell^(1 \/ 4)$，$eta > 0$ 固定。多出的指数衰减压倒任意固定对数幂。第二种情形固定 $lambda = lambda_(*) \/ 2$，在引理 6.1 的指数 $C_H$ 确定后，取 $D_0 = C' \( ell \/ y + log ell \)$，令 $C'$ 足够大。两种情形均有 $parallel T Q psi parallel^2 = O \( ell^(- 500) \)$，从而 $Pr \( cal(D) > D_0 + 1 \) lt.eq parallel Q psi parallel^2 = O \( ell^(- 80) \)$。即使乘上 $parallel cal(D) parallel = O \( ell^62 \)$ 也趋零。第一式最后令 $eta arrow.b 0 \, lambda arrow.t lambda_(*)$。第二式利用 $log ell = O \( log \( R \/ n \) \)$。这说明在短一些的块上须保留多对数因子，但不损失长窗上的主常数。

#strong[推论 6.3（滑窗求和）。] 记 $D_(j \, m) = D_(\[ j \, j + m \))$。在 m 格中，取相对全正向背景的单偏离向量，系数正比于 $i - \( m - 1 \) \/ 2$，$0 lt.eq i < m$。令 $P_(upright(l i n))$ 投影到由这一个向量在共同自旋旋转下张成的空间，$g_(j \, m) = 6 P_(upright(l i n)) \/ \[ m \( m^2 - 1 \) \]$。则

$ limsup_(R arrow.r oo) frac(R, m^2 ell) sum_(j in I_R \( alpha \, beta \)) chevron.l D_(j \, m) chevron.r & lt.eq frac(beta, pi kappa lambda_(*)) \,\
limsup_(R arrow.r oo) R / ell sum_(j in I_R \( alpha \, beta \)) chevron.l g_(j \, m) chevron.r & lt.eq C_beta . $

#strong[证明。] 先固定 $s > beta$。因 $m = o \( R \)$，全部窗口最终包含在前 $floor.l s R floor.r$ 格。按起点模 m 分成 m 族，对各族应用引理 6.2 再求和，不要求不同族的好事件同时发生。令 $s arrow.b beta$ 得第一式。线性系数之和为零，故总升算符消灭该单偏离向量，其总自旋为 $m \/ 2 - 1$。在该空间 $D_(j \, m) = 4 \/ m$，从而 $g_(j \, m) lt.eq 3 D_(j \, m) \/ \[ 2 \( m^2 - 1 \) \]$。代入即得第二式。

== 控制完整的平滑电流
<控制完整的平滑电流>
#strong[命题 6.4（增长窗电流上界）。] 第 1 节的 $J_m$ 满足

$ \| J_m \| lt.eq sqrt(8 \( C_beta + o \( 1 \) \) ell \( V_f + o \( 1 \) \)) . $

#strong[证明。] 在一窗内，暂从零起编号，写

$ S = 1 / m sum_i sigma_i \, quad H = 1 / m sum_i t_i sigma_i \, quad t_i = frac(i - \( m - 1 \) \/ 2, m) . $

将两种次序的项配对后，$cal(J)_(j \, m)$ 正好是 $S_Y H_Z - S_Z H_Y$ 的自伴部分乘 $12 m \/ \( m^2 - 1 \)$。同格项反厄米。先证

$ sum_nu parallel H_nu psi parallel^2 lt.eq chevron.l D_(j \, m) chevron.r \/ 12 + O \( ell^(- 2) \) . $

把该窗分成 $ceil.l ell^2 ceil.r$ 个长度相差至多一的子块，用各子块平均替换 $t_i$，算符范数代价 $O \( ell^(- 2) \)$。子块空间按长度占比加权，新系数与常向量正交，均方不超过 $m^(- 1) sum t_i^2 lt.eq 1 \/ 12$。将子块平均自旋的三个分量作用到 $psi$ 上。所得向量列的加权平方和至多 $1 + O \( ell^2 \/ m \)$，因为长 n 的块上平均自旋平方至多 $1 + 2 \/ n$。扣去常向量分量 $chevron.l S^2 chevron.r$ 后用 Cauchy 即得。

另一方面，窗内所有两点的 XX 均值与窗内相邻 XX 均值之差至多 $C sqrt(chevron.l D_(j \, m) chevron.r) + C \/ m$。对非末格 i 及 $l eq.not i$，用交换把 $X_i X_(i + 1)$ 换成 $X_i X_l$，态的范数变化为 $2 sqrt(chevron.l h_(i + 1 \, l) chevron.r)$，同格交换取零。对两指标平均，用 $sum_(i < l) h_(i l) = m^2 D_(j \, m) \/ 8$。对角及末格只占 $O \( 1 \/ m \)$。由推论 6.3，带内平均亏损 $O \( m^2 ell \/ R^2 \) = o \( 1 \)$。又平移 $f_j^2$ 至多 m 格，除以 R 的总误差为 $O_f \( m \/ R \)$。从 $S^2 lt.eq 1 + 2 \/ m$ 得

$ R^(- 1) sum_j f_j^2 chevron.l S_Y^2 + S_Z^2 chevron.r lt.eq V_f + o \( 1 \) \, $

其中 S 随起点 j 变化。跨两个分量和所有窗口一起用 Cauchy，得到

$ \| J_m \| lt.eq frac(12 m, m^2 - 1) sqrt(R \( V_f + o \( 1 \) \) (1 / 12 sum_(j in I_R \( alpha \, beta \)) chevron.l D_(j \, m) chevron.r + O \( R \/ ell^2 \))) . $

由于 $R \/ ell^2 = o \( m^2 ell \/ R \)$，代入推论 6.3 第一式即得结论。此估计包含窗内全部总自旋分量。


= 前缀迹的截断对数
<前缀迹的截断对数>
要把最近邻流接到长窗上，直接沿空间重复比较会累积过大的误差。本节构造一个局部观测量，其时间导数恰好给出所需的差。困难在于前缀转移矩阵的迹可能接近零。先在真态上控制小谱概率，再对截断函数求导。

固定扩散带 $\[ alpha \, beta \]$。在每个倍增段 $Z lt.eq R < 2 Z$ 内固定

$ q = exp \[ - \( log Z \)^10 \/ Z \] \, #h(2em) delta = 1 - q \, #h(2em) u = q \/ delta . $

因此 $delta asymp ell^10 \/ R$。本节 Z 作尺度端点，带格号的 $Z_i$ 仍为 Pauli 矩阵。下列空间估计均在略大的固定带内一致，例如 $alpha \/ 4 lt.eq i \/ R lt.eq 2 beta$。仍以 $E_R$ 表示 $O \( R^(- 1) ell^C \)$ 的算符范数余项，允许固定幂逐处改变。

== 不能直接取逆的迹
<不能直接取逆的迹>
对辅助格分解 $M_i = a_i I_(*) + sigma_(*) dot.op b_i$。各系数为自伴收缩，只接触 i 以前的格。$a_i$ 是辅助半迹，和初态基矢 a 无关。对新格，记 $a = a_i \, med b = b_i \, med H = b dot.op sigma_i$，撇号表示加一格。由 $P = \( I + sigma_(*) dot.op sigma_i \) \/ 2$ 及 $M_(i + 1) = L_i M_i L_i$ 得

$ a' = \( q + delta^2 \) a + delta H \, #h(2em) b' = q b + q delta a sigma_i . $

于是 $Delta = a^2 - sum_nu \( b^nu \)^2$ 满足

$ Delta' = q^2 Delta + delta^2 \[ \( 2 q + delta^2 - 3 q^2 \) a^2 + { a \, H } + H^2 \] . $

括号指反对易子。由于方括号一致有界，$parallel Delta_i parallel lt.eq q^(2 i) + O \( delta \)$，在所取带内为 $E_R$ 量级。另取两个独立辅助格，共用物理格。交换两串双行因子时，只有同一物理格的跨串因子需付代价，每次至多 $2 delta^2$，每格四次。取辅助系数是收缩，故任意两前缀系数的对易子至多 $8 min \( i \, j \) delta^2$。

#strong[引理 7.1（小谱截断）。] 存在充分大的固定 $B_(*)$，使 $epsilon.alt = \( log Z \)^(- B_(*))$ 满足

$ Pr_psi \( \| a_i \| lt.eq 2 epsilon.alt \) lt.eq C ell^(- 300) . $

#strong[证明。] 在引理 6.1 取 $d = i$，$y = - R log q asymp ell^10$。令 $Q = g \( a_i \/ \( 2 epsilon.alt \) \)$，g 取引理 6.1 证明中的截断。由于 $a_i$ 不碰尾部单程，由对易子界得 $parallel \[ T \, a_i \] parallel lt.eq C sqrt(1 + 2 u) thin i delta^2$，故 $parallel \[ T \, Q \] parallel lt.eq R^(- 1 \/ 2) ell^C$。由 $Delta_i$ 的界，

$ sum_nu parallel b_i^nu Q xi parallel^2 lt.eq parallel a_i Q xi parallel^2 + parallel Delta_i parallel parallel xi parallel^2 . $

所以 $b_Q lt.eq parallel M_i Q parallel lt.eq C \( epsilon.alt + sqrt(parallel Delta_i parallel) \)$。取引理 6.1 中 $H = 1000 \, D = 304$，指数中的 $ell \/ y$ 有界。先确定乘 $b_Q$ 的对数幂，再取 $B_(*)$ 大于该幂加 1002，得到 $parallel T Q psi parallel = O \( ell^(- 500) \)$，从而 $parallel Q psi parallel^2 = O \( ell^(- 300) \)$。不要求所有前缀的谱投影同时处于好区。

== 方向算符及其差分
<方向算符及其差分>
取偶光滑函数 F，在 $2 epsilon.alt lt.eq \| x \| lt.eq 2$ 上为 $log \| x \|$。在内部令 $x F' \( x \) = w \( x \) = chi \( x \/ epsilon.alt \)$，其中固定偶光滑 $chi$ 在 $\[ - 1 \, 1 \]$ 为零，在 $\| x \| gt.eq 2$ 为一，值域在 $\[ 0 \, 1 \]$。由外向内积分，中心取常数。延拓到实轴时在谱区之外光滑截断。定义

$ A_i = F \( a_i \) \, quad B_i = 1 - w \( a_i \) \, quad v_i^nu = D F \( a_i \) \[ b_i^nu \] \, quad H_i = v_i dot.op sigma_i . $

$D F$ 是自伴矩阵函数的 Fréchet 微分。$v_i^nu$ 自伴，故 $H_i$ 也精确自伴。$A_i$ 与第 2 节的半线守恒量 $A \( u \)$ 有不同含义。

#strong[引理 7.2（截断误差与方向差分）。] 有 $parallel A_i parallel = O \( 1 + log ell \)$，$0 lt.eq B_i lt.eq 1$，$parallel B_i psi parallel = O \( ell^(- 100) \)$。此外

$  & parallel v_i^nu parallel lt.eq 2 \, quad H_i^2 = \( 1 - B_i \)^2 + E_R \, quad \[ H_i \, v_i^nu \] = E_R \,\
 & parallel A_(i + 1) - A_i parallel + parallel B_(i + 1) - B_i parallel + sum_nu parallel v_(i + 1)^nu - v_i^nu parallel lt.eq C delta \,\
 & \( A_(i + 1) - A_i \) \/ delta = H_i - 1 + B_i + E_R \,\
 & \( v_(i + 1) - v_i \) \/ delta = sigma_i - H_i v_i + r_i \, #h(2em) parallel r_i^nu psi parallel lt.eq C ell^(- 100) . $

$r_i$ 只接触至第 i 格。格差的常数不随 R 增长。

#strong[证明。] 记 $S = \( a^2 + epsilon.alt^2 \)^(1 \/ 2)$。对任一固定 $p gt.eq 1$，$S^p F^(\( p \)) \( a \)$ 和 $S^p w^(\( p \)) \( a \)$ 一致有界。又因 $parallel Delta_i parallel = o \( epsilon.alt^2 \)$，$sum \( b^nu \)^2 lt.eq S^2$，故 $b^nu S^(- 1)$、$S^(- 1) b^nu$ 都收缩。

说明函数演算中换序的精度。对 F、w、$S^(plus.minus 1)$ 的标量函数及固定阶导数，光滑截断后其 Fourier 变换的任意固定阶绝对矩至多 $ell^C$，由分部积分即得。对 $e^(i t a)$ 逐次求导，每次插入一次 $i t X$，两侧均为酉因子，对有序单纯形积分并求排列和，故固定阶微分的多线性范数至多 $ell^C$，与矩阵维数无关。若 $\[ a \, X \] = E_R$，把 X 移过指数只付 $\| t \| parallel \[ a \, X \] parallel$。所以

$ \[ g \( a \) \, X \] = E_R \, #h(2em) D g \( a \) \[ X \] = g' \( a \) X + E_R . $

若 Y 同样满足条件且两方向范数最多为对数幂，二阶导数等于 $g'' \( a \) { X \, Y } \/ 2 + E_R$。只有当 $\[ X \, Y \] = E_R$ 时才能合并两种次序。

特别地，$v_i^nu = F' \( a \) b^nu + E_R$，方向分量彼此近似对易，$sum_nu \( v_i^nu \)^2 = w \( a \)^2 + E_R$。由 Pauli 乘法得第一行。对差商必须先 Taylor 展开再换序，避免把未作差的 $E_R$ 除以 $delta$。用本节开头递推，令 $X = H - a \, med Y^nu = a sigma_i^nu - b^nu$，得到

$ \( A_(i + 1) - A_i \) \/ delta & = F' \( a \) X + E_R \,\
\( B_(i + 1) - B_i \) \/ delta & = - w' \( a \) X + E_R \,\
\( v_(i + 1)^nu - v_i^nu \) \/ delta & = F' \( a \) Y^nu + F'' \( a \) X b^nu + E_R . $

这里 X 与旧 $b^nu$ 近似对易，无须交换新格的两个 Pauli 矩阵。每个 $S^(- 1) X$、$S^(- 1) Y^nu$ 一致有界。二阶项移过一个 $S^(- 1)$ 后同样有绝对界，证明格差估计。将最后一行所有光滑标量因子移至右端，再乘 $\| a \| gt.eq 2 epsilon.alt$ 的右谱投影。该处 $a F' = 1 \, F'' = - \( F' \)^2$，故主项等于 $sigma_i^nu - H_i v_i^nu$。坏谱上用绝对界及引理 7.1。对 B 同理。这避免了与硬谱投影换序。

== 一个精确时间导数
<一个精确时间导数>
记 $F_i = F_(i \, i + 1)$，$C_i \( v \) = \( v times sigma_i \)_X$，$O = sum_i f_i A_i X_i$。这里 $F_i$ 为电流算符，和标量函数 F 用下标区分。将 $A_(i + 1)$ 在第 i 格上分解为 $c_i + d_i dot.op sigma_i$。引理 2.2 保证 $a_(i + 1)$ 与截至 i 的内部开链精确对易，其函数亦然。因此仅跨截点的键贡献

$ i \[ K \, A_(i + 1) \] = d_i dot.op \( sigma_i times sigma_(i + 1) \) \/ 2 . $

对 O 用乘法法则，取自伴部分，以 ${ sigma_i^nu \, X_i } = 2 delta_(nu X)$ 收缩同格乘积。因 $f_0 = 0$，得到精确式

$ 2 i \[ K \, O \] =  & sum_i \( f_i A_i - f_(i + 1) c_i \) F_i\
 & + sum_i f_(i + 1) #scale(x: 120%, y: 120%)[\(] C_i \( d_i \) - C_(i + 1) \( d_i \) #scale(x: 120%, y: 120%)[\)] . $

#strong[引理 7.3（前缀对数的时间导数）。] 写 $Delta f_i = f_(i + 1) - f_i$，则

$ 2 / delta chevron.l i \[ K \, O \] chevron.r =  & J - sum_i f_i chevron.l B_i F_i chevron.r - delta^(- 1) sum_i Delta f_i chevron.l A_i F_i chevron.r\
 & + sum_i f_i chevron.l C_i \( v_i - v_(i - 1) \) chevron.r + O_f \( 1 \) . $

#strong[证明。] 对 $F \( a + delta \( - q a + b dot.op sigma_i \) \)$ 展开至一次，得

$ c_i = A_i - delta q \( 1 - B_i \) + delta^2 U_i \, #h(2em) d_i = delta v_i + delta^2 W_i . $

此处 $U_i \, W_i$ 是余项系数。它们的范数至多 $ell^C$，且 $parallel W_i - W_(i - 1) parallel lt.eq delta ell^C$。为证后式，将 $sigma_i$ 换成同一个虚拟比特的 Pauli 向量 $tau$。记 $L = - q a + b dot.op tau$，则余项来自

$ integral_0^1 \( 1 - r \) D^2 F \( a + r delta L \) \[ L \, L \] thin d r . $

由二、三阶微分界，这是 $\( a \, b \)$ 的 Lipschitz 函数，常数至多 $ell^C$。提取同一个虚拟比特的系数，较短前缀补恒等，递推给所需格差。直接相加两个余项的范数会少一个 $delta$。

若自伴 U 不触及第 i 和 $i + 1$ 格，则

$ \| chevron.l U F_i chevron.r \| lt.eq 4 parallel U psi parallel sqrt(chevron.l h_i chevron.r) \, $

因为 $F_i$ 只耦合单态和三重态且范数为 2。由 $sum chevron.l h_i chevron.r lt.eq 1 \/ 2$，除以 $delta$ 后标量余项总代价至多 $C_f delta ell^C sqrt(R) = o \( 1 \)$，把 $q f_(i + 1)$ 换成 $f_i$ 也只付 $o \( 1 \)$。向量项先移指标，分成 $sum_i Delta f_i C_i \( d_i \)$ 与 $sum_i f_i C_i \( d_i - d_(i - 1) \)$。权总变差有界，除以 $delta$ 后两项余量分别为 $O_f \( delta ell^C \)$ 和 $O_f \( R delta^2 ell^C \)$。前一和的主项为 $O_f \( 1 \)$。代回得证。


= 净流在时间积分中的尺度替换
<净流在时间积分中的尺度替换>
本节证明第 1 节的第三个估计。先处理引理 7.3 中的两项前缀权，再把方向差分展开为几何加权的长键流。最后才对时间积分。

== 去掉两项前缀权
<去掉两项前缀权>
#strong[引理 8.1（去掉前缀权）。] 若实权 $w_i$ 支撑于固定正带，$\| w_i \| lt.eq C \, med \| w_(i + 1) - w_i \| lt.eq C \/ R$，则在第 7 节的参数下

$ sum_i w_i chevron.l B_i F_i chevron.r = o \( 1 \) \, #h(2em) \( R delta \)^(- 1) sum_i w_i chevron.l A_i F_i chevron.r = o \( 1 \) . $

#strong[证明。] 记 $U_i = w_i B_i$ 或 $w_i A_i$，带外补零。两种情形均有 $parallel U_(i + 1) - U_i parallel lt.eq C delta$。写

$ L_l = l^(- 1) sum_i chevron.l U_i F_(i \, i + l) chevron.r \, #h(2em) E_l = sum_i chevron.l h_(i \, i + l) chevron.r lt.eq C l log \( 2 l \) . $

最后一步用引理 3.3。系数自伴且支撑在起点以前，按单态与三重态分解给

$ \| L_l \| lt.eq C sup_i parallel U_i psi parallel sqrt(R E_l) \/ l . $

设 $G_i = F_(i \, i + l) + F_(i + l \, i + 2 l) - F_(i \, i + 2 l)$，$Q_i$ 是这三格非全对称投影。由引理 2.4 的环流恒等式 $G_i = Q_i G_i Q_i$。把第二条边的系数换成 $U_(i + l)$ 再平移，所付代价用 $parallel U_i - U_(i + l) parallel lt.eq C l delta$ 及单态估计控制，得

$ \| L_l - L_(2 l) \| lt.eq \( 2 l \)^(- 1) lr(|sum_i chevron.l U_i G_i chevron.r|) + C delta sqrt(R E_l) . $

所有使用的跨度均为 $o \( R \)$，支撑远离零端。对 A 权，第一项至多 $C \( 1 + log ell \) log \( 2 l \)$，因为系数与 $Q_i$ 对易，而 $Q_i$ 等于三对单态投影之和乘 $2 \/ 3$。从一加倍到 $l asymp 1 \/ delta$，除以 $R delta$。环流总损失为 $O \( \( 1 + log ell \) ell^2 \/ \( R delta \) \)$。换系数的几何和及末级合计为 $O \( \( 1 + log ell \) sqrt(ell \/ \( R delta \)) \)$，均趋零。

对 B 权不除以 $R delta$。加倍至 $l asymp R \/ ell^30$，换系数总损失 $O \( ell^(- 9 \/ 2) \)$。末级用 $parallel U_i psi parallel lt.eq C ell^(- 100)$，也趋零。为控制环流，按宽 $floor.l R \/ ell^16 floor.r$ 分组，把每组系数冻结在最左起点 p。两系数都与 $Q_i$ 对易，范数差 $O \( ell^(- 6) \)$，故替换后每级只损失 $O \( ell^(- 6) log \( 2 l \) \)$。记这一组起点为 B。固定系数后，用极分解及引理 3.3 的二阶矩，

$ lr(|sum_(i in B) chevron.l U_p G_i chevron.r|) & lt.eq C ⟨\| U_p \| sum_i Q_i⟩\
 & lt.eq C parallel U_p psi parallel ∥sum_i Q_i psi∥ lt.eq C ell^(- 100) l log \( 2 l \) . $

右侧求和仍只在该组。组数 $O \( ell^16 \)$，级数 $O \( ell \)$，故总误差趋零。

== 用正性控制方向差分
<用正性控制方向差分>
将引理 8.1 用于 $w_i = f_i$ 和 $w_i = R \( f_(i + 1) - f_i \)$，两者均满足条件。由引理 7.3，

$ 2 / delta chevron.l i \[ K \, O \] chevron.r = J + sum_i f_i chevron.l C_i \( v_i - v_(i - 1) \) chevron.r + O_f \( 1 \) . $

#strong[引理 8.2（几何加权的跨度平均）。] 记单跨度电流 $j_l = l^(- 1) sum_i f_i chevron.l F_(i \, i + l) chevron.r$。有

$ 2 / delta chevron.l i \[ K \, O \] chevron.r = J - sum_(l gt.eq 1) l delta^2 q^(l - 1) j_l + O_f \( 1 + log ell \) . $

#strong[证明。] 令 $P_i = 1 - H_i + R^(- 1 \/ 2) I$。由引理 7.2，充分大 R 时 $P_i gt.eq R^(- 1 \/ 2) I \/ 2$。在包含所有所需起点的扩大带上，对 $A_i$ 的差分望远镜求和得到

$ delta sum_i chevron.l P_i chevron.r = O \( 1 + log ell \) . $

确实两端的对数范数给出这个界，而 $R delta = O \( ell^10 \)$ 乘小谱误差仍趋零。对任意后格 $j > i$，有

$ \| chevron.l \( 1 - H_i \) v_i^nu sigma_j^rho chevron.r \| lt.eq 2 chevron.l P_i chevron.r + O \( R^(- 1 \/ 2) \) . $

为证此式，记 $S = sqrt(P_i) \, D = \[ S \, v_i^nu \]$，则 $S D + D S = \[ P_i \, v_i^nu \]$。在两侧乘 $e^(- t S)$ 后从零积到无穷，得 $parallel D parallel lt.eq C R^(1 \/ 4) parallel \[ P_i \, v_i^nu \] parallel = o \( R^(- 1 \/ 2) \)$。因此可将一个平方根移到右侧，后格与 S 对易，中间算符范数至多 2。这里需要期望的一次幂，直接用向量范数得到的平方根不够。

将引理 7.2 中的方向差商代入。裸的相邻项 $delta sum f_i chevron.l F_(i - 1 \, i) chevron.r$ 至多 $C_f delta sqrt(R)$，因为总交换能至多 $1 \/ 2$。用刚证的正性界把 $H_(i - 1) v_(i - 1)$ 换成 $v_(i - 1)$，再由格差界换成 $v_i$。余项 $r_(i - 1)$ 可穿过后格作用于 $psi$。因此方向差分的和成为

$ - delta sum_i f_i chevron.l C_i \( v_i \) chevron.r + O_f \( 1 + log ell + R delta^2 \) . $

再写方向递推为

$ v_(j + 1) = q v_j + delta sigma_j + delta \[ \( 1 - H_j \) v_j + r_j \] . $

从 $j_0 = floor.l alpha R \/ 2 floor.r$ 展开至 i。初值系数在权支撑内至多 $e^(- c ell^10)$。括号项只与后格 $sigma_i$ 配对，总误差至多

$ C_f delta^2 sum_(j_0 lt.eq j < i lt.eq beta R + 1) q^(i - 1 - j) (chevron.l P_j chevron.r + ell^(- 100) + R^(- 1 \/ 2)) = O_f \( 1 + log ell \) . $

将几何尾补到零格，主项为 $- delta^2 sum_(i gt.eq l gt.eq 1) f_i q^(l - 1) chevron.l F_(i - l \, i) chevron.r$。把 $f_i$ 换成 $f_(i - l)$ 的代价至多常数，因为 $sum_i \| f_i - f_(i - l) \| lt.eq C_f l$ 且 $sum_(l gt.eq 1) l delta^2 q^(l - 1) = 1$。平移后即为所求。

== 合并不同跨度
<合并不同跨度>
#strong[引理 8.3（跨度的一致比较）。] 令 $H_0 = floor.l R \/ ell^30 floor.r$。在 $H_0 lt.eq l lt.eq m$ 内，

$ sup_l \| j_l - J_m \| = O_f #scale(x: 120%, y: 120%)[\(] ell^(1 \/ 4) + \( log ell \)^2 #scale(x: 120%, y: 120%)[\)] = o \( sqrt(ell) \) . $

#strong[证明。] 取 $H_0 lt.eq H lt.eq m$，记 $D \( H \) = H ell \/ R + log \( R \/ H \)$。对任意 $1 lt.eq l lt.eq 2 H$，在扩大带内有

$ sum_i chevron.l h_(i \, i + l) chevron.r lt.eq C H D \( H \) . $

当 $2 l gt.eq R \/ ell^62$，用引理 6.2 的第二式和引理 2.4 证明中的两族覆盖，只需覆盖所选起点，故可把所有块放在一个稍大的扩散前缀。所得界为 $C l D \( l \)$，至多为所示右端的常数倍。更小跨度直接用引理 3.3 的全局 $C l log \( 2 l \)$ 界。

写 $A_l = l j_l \, med A_0 = 0$，本段不涉及前缀对数。对 $p \, q' gt.eq 0 \, med p + q' lt.eq 2 H$，由三格环流及第二段权平移得

$ \| A_(p + q') - A_p - A_(q') \| lt.eq C_f H D \( H \) . $

这里权平移只付 $O_f \( p \)$。为避免跨度的整除限制，把 $E_l = A_l - l j_H$ 在 $0 \, dots.h \, H - 1$ 上按模 H 周期延拓。若加法进位，再用一次上式减去 $A_H$，便知 $E_(p + q') - E_p - E_(q')$ 的模始终受同阶界控制。对 $q'$ 在模 H 群上均匀平均，第一项和第三项抵消，故

$ \| A_l - l j_H \| lt.eq C_f H D \( H \) \, #h(2em) 0 lt.eq l lt.eq H . $

先取 $H = m$。按跨度分组并平移窗内各起点的权，有

$ J_m = frac(12, m^2 \( m^2 - 1 \)) sum_(l = 1)^(m - 1) \( m - l \) l A_l + O_f \( 1 \) . $

平移误差由 $sum_i \| f_(i + h) - f_i \| lt.eq C_f h$ 求和得到。代入上式并用 $sum_(l < m) \( m - l \) l^2 = m^2 \( m^2 - 1 \) \/ 12$，得 $\| J_m - j_m \| lt.eq C_f D \( m \)$。当 $H \/ 2 lt.eq l lt.eq H$ 时同理有 $\| j_l - j_H \| lt.eq 2 C_f D \( H \)$。从 m 逐次近似减半，最后在同一因子二以内比较，累计代价

$ O_f #scale(x: 120%, y: 120%)[\(] m ell \/ R + log^2 \( R \/ H_0 \) #scale(x: 120%, y: 120%)[\)] . $

这就证明了引理。

== 最后才对时间积分
<最后才对时间积分>
#strong[命题 8.4（有符号流的替换）。] 对每个固定权 f，

$ integral_(R_0)^U \( J - J_m \) thin d R = o \( U sqrt(log U) \) . $

#strong[证明。] 引理 8.2 中，短于 $H_0$ 的几何权质量为 $O \( \( delta H_0 \)^2 \)$，由 $\| j_l \| lt.eq C_f R \/ l$，其贡献至多 $C_f R delta^2 H_0 = O_f \( ell^(- 10) \)$。长于 m 的质量为 $q^m \( 1 + m delta \)$，同一粗界足以忽略。中段用引理 8.3，结合命题 6.4 的 $J_m = O_f \( sqrt(ell) \)$ 得

$ J - J_m = 2 delta^(- 1) chevron.l i \[ K \, O \] chevron.r + o \( sqrt(ell) \) . $

在每个倍增段内 q 和截断固定。$O$ 的显式变化只来自权，$sum_i \| partial_R f_i \| = O_f \( 1 \)$，故

$ parallel O parallel lt.eq C_f R \( 1 + log ell \) \, #h(2em) parallel partial_R O parallel lt.eq C_f \( 1 + log ell \) . $

期望中的态按时间 $R^2$ 演化，因而

$ 2 chevron.l i \[ K \, O \] chevron.r = R^(- 1) (frac(d, d R) chevron.l O chevron.r - chevron.l partial_R O chevron.r) . $

分部积分给任意完整或部分倍增段上的导数项积分上界 $C_f \( 1 + log log Z \) \/ delta = o \( Z sqrt(log Z) \)$。逐段相加，端点代价已逐段计入。整个过程无需对整数窗长求导，也没有将积分内的流差取绝对值。命题得证，第 1 节所需的三个估计至此齐备。


= 制备 B 的扩散极限
<制备-b-的扩散极限>
A 的估计只要求带内电流。要在同一批格上比较熵，还需要 B 的单格读数。本节的 $m \, beta$ 专指初始纵向与横向分量。选 $b$ 的相位使实验室纵轴在 $\( a \, b \)$ 基中为 $ D = Z_(*) = mat(delim: "(", m, beta; beta, - m) \, #h(2em) m = 1 / 2 \, quad beta = sqrt(3) / 2 . $ 写 $psi = psi_t = e^(- i t K) Omega$，$t = R^2$，$r_R \( s \)$ 为第 $floor.l R s floor.r$ 格的 Bloch 向量，分量仍按实验室轴读取。

#strong[命题 9.1（B 的单格极限）。] 对任意固定 $S > 0$，$r_R$ 在 $L^2 \( 0 \, S \)$ 中强收敛到单位向量剖面 $r$。令 $c = sqrt(log 2 \/ pi)$，解 $ u' = - c v \, #h(2em) v' = c u - i s v \, #h(2em) \( u \( 0 \) \, v \( 0 \) \) = \( 1 \, 0 \) . $ 则纵向分量 $z_B \( s \) = 2 \| u \( s \) \|^2 - 1$，单格熵增 $C_(B \, floor.l R s floor.r) \( R^2 \)$ 在 $L^1 \( 0 \, S \)$ 中收敛到 $h \( z_B \( s \) \)$。

证明分三步。首先利用 $m eq.not 0$ 分离正负 Fourier 频率，控制总偏离。随后把量子乘积表示在同一个概率空间中，对样本确定一个解析边值问题。最后由第 5 节的显式矩阵解出剖面，单位长度也从解中得到。

== 转相与两种空间估计
<转相与两种空间估计>
#strong[引理 9.2（截在传播范围以外）。] 取 $N = ceil.l 1.05 R^2 ceil.r$。对任意固定 $C_0$，在复盘 $\| q - 1 \| lt.eq C_0 \/ R$ 上一致有 $ q^(- N) \( M_N \)_(b a) psi & = D \( q \)_(b a) e^(i t lambda \( q \)) psi + O \( e^(- gamma R^2) \) \,\
chevron.l \( M_N \)_(a a) chevron.r & = D \( q \)_(a a) + O \( e^(- gamma R^2) \) \, #h(2em) lambda \( q \) = frac(\( 1 - q \)^2, 2 q) \, $ 其中 $gamma > 0$，第一行的误差按向量范数计。

#strong[证明。] 令 $i = N - 1$，$P = P_(* \, i)$。引理 2.2 给 $ \[ K \, M_N \] = 1 / 2 \( 1 - q \)^2 \[ M_i \, P \] + \[ h_i \, M_N \] . $ 在辅助输入 $a$、末格 $i$ 和下一格皆为 $a$ 时，$\( M_N \)_(b a)$ 的输出恰为 $q \( M_i \)_(b a)$ 乘这两格的原向量。事实上末次交换若把辅助偏离留给物理格，辅助输出就不能为 $b$。同一输入下 $\[ M_i \, P \]_(b a)$ 输出 $\( M_i \)_(b a)$ 乘原向量，$\[ h_i \, M_N \]_(b a)$ 输出零。故令 $O = q^(- N) \( M_N \)_(b a)$，则 $\[ K \, O \] - lambda O$ 在这两格全正向的#strong[输入]上为零。对 $a a$ 元，只需把两格在左右同时压到全正向，此时对易子也为零。

上述局域算符范数至多 $e^(O \( R \))$，且 $\| lambda \| = O \( R^(- 2) \)$。由引理 2.1 取 $sinh theta < 1.05 theta$，在 $0 lt.eq tau lt.eq R^2$ 内，两格并非全正向的投影作用于 $psi_tau$ 后范数指数小。写 $w \( tau \) = e^(i tau K) O psi_tau$，则 $ w' \( tau \) - i lambda w \( tau \) = i e^(i tau K) \( \[ K \, O \] - lambda O \) psi_tau . $ 右边在整个时间段上一致指数小，积分因子有界。对 $a a$ 期望直接积分，误差中至少有一侧落在两格全正向子空间的正交补上。由 $O Omega = D \( q \)_(b a) Omega$ 和初始 $a a$ 期望为 $D \( q \)_(a a)$ 得证。

#strong[引理 9.3（总量与远尾）。] 记 $d_j = \| b chevron.r_j chevron.l b \|$。有 $ sum_(j gt.eq 0) chevron.l d_j chevron.r = O \( R \) \, #h(2em) sum_(j gt.eq L) chevron.l d_j chevron.r = o \( R \) \, #h(2em) L = ceil.l R^(6 \/ 5) ceil.r . $

#strong[总量的证明。] 暂取 $z = e^(2 i k)$，$- pi \/ 2 lt.eq k lt.eq pi \/ 2$，$q = \( 1 + z \) \/ 2$。单格因子在对称与反对称空间分别为 $1 \, z$，端矩阵在实验室基下为 $"diag" \( 1 \, \( - 1 - 3 z \) \/ \( 3 + z \) \)$。故两程和端矩阵在圆上酉，且解析至闭盘邻域。定义 $ cal(I) \( g \) = integral_(- pi \/ 2)^(pi \/ 2) frac(g \( k \), \| 1 - z \|^2) frac(d k, pi) . $ 对在闭盘邻域解析的标量 $f$，按对称积分有 $cal(I) \( Re \[ f \( 1 \) - f \( z \) \] \) = Re f' \( 1 \) \/ 2$。逐单项式使用 $\( 1 - z^l \) \/ \( 1 - z \)$ 的圆上均方为 $l$ 即可。

取 $f \( z \) = chevron.l \( M_N \)_(a a) chevron.r$。由引理 9.2 在复盘上用 Cauchy 求导得 $f' \( 1 \) = O \( 1 \)$。令 $rho$ 为引理 9.2 第一行误差乘 $q^N$。$rho$ 在 $k = 0$ 有二重零。事实上 ${ P_(* \, j) \, Z_(*) } = Z_(*) + Z_j$，故对 $z$ 求导有 $ partial_z \( M_N \)_(b a) \( 1 \) = #scale(x: 120%, y: 120%)[\[] N beta \/ 2 + partial_z D \( \( 1 + z \) \/ 2 \)_(b a) \|_(z = 1) #scale(x: 120%, y: 120%)[\]] I \, $ 恰与主项吻合。于是在 $\| k \| lt.eq 1 \/ R$ 上，由两倍复盘的界得 $parallel rho parallel lt.eq C e^(- gamma' R^2) R^2 k^2$。实 $k$ 时 $\| D \( q \)_(b a) \|^2$ 为偶函数，$1 - \| q \|^(2 N) = O \( N k^2 \)$，$lambda = O \( k^2 \)$，故内段有 $ #scale(x: 120%, y: 120%)[\|] parallel \( M_N \)_(b a) psi parallel^2 - beta^2 #scale(x: 120%, y: 120%)[\|] & lt.eq C R^2 k^2 \,\
parallel \( \( M_N \)_(b a) - beta q^N \) psi parallel & lt.eq C \( \| k \| + R^2 k^2 \) . $ 外段任意有界量的加权积分为 $O \( R \)$。利用酉性，$a a$ 元的平方误差满足 $ cal(I) \( parallel \( \( M_N \)_(a a) - m \) psi parallel^2 \) = cal(I) \( beta^2 - parallel \( M_N \)_(b a) psi parallel^2 \) + 2 m cal(I) \( m - Re f \) = O \( R \) . $

用 $tilde.eq$ 表示差的平方范数经 $cal(I)$ 积分为 $O \( R \)$。对所得首列左乘 $W_N^dagger = V_N \( macron(q) \)$，再以 D 代替 $D \( q \)$，仅增加 $O \( \| k \| \)$ 的逐点误差。因此 $ D V_N \( q \) \( a ⊗ psi \) tilde.eq m V_N \( macron(q) \) \( a ⊗ psi \) + beta q^N V_N \( macron(q) \) \( b ⊗ psi \) . $ 右侧最后一项除去 $beta$ 后可换成关于 z 的解析多项式 $ H \( q \) = binom(- \( W_N \( q \) \)_(a b), \( W_N \( q \) \)_(a a)) psi . $ 因为 $"adj" L_j \( q \) = q L_j \( 1 \/ q \)$，不同格的物理矩阵元对易，整程取辅助余子式转置时顺序颠倒。所以内段原向量恰为 $\| q \|^(2 N) H \( 1 \/ macron(q) \)$。内段 $1 \/ macron(q) - q = O \( k^2 \)$，逐个替换因子只花 $O \( N k^2 e^(C N k^2) \)$。外段原向量与替代向量都有界。

扣去 $z = 1$ 的常数后除以 $z - 1$，只有带 m 的一项含负频率，且全为严格负频率，因为 $\( z^(- l) - 1 \) \/ \( z - 1 \) = - sum_(j = 1)^l z^(- j)$。由正交性， $ m^2 cal(I) \( parallel \( V_N \( macron(q) \) - I \) \( a ⊗ psi \) parallel^2 \) lt.eq C R . $ 对任一段 J 的任一方向单程 V，酉性和前述圆积分公式给 $ cal(I) \( parallel \( V \( q \) - I \) \( a ⊗ psi \) parallel^2 \) = 1 / 2 sum_(j in J) chevron.l d_j chevron.r . $ 这里用到 $chevron.l a \| I - P_(* \, j) \| a chevron.r = d_j$。改用 $macron(q)$ 只反转圆的方向。由 $m eq.not 0$ 及引理 2.1 的指数尾，得到总量界。

#strong[远尾的证明。] 对任意有限族不交的 n 格块，记其总亏损为 $cal(D) = sum_J D_J$。取 $u = 2 n$，$A = A \( u \)$。引理 2.3 的指数夹逼给 $A cal(D) A lt.eq C I$（用 $x lt.eq C e^(lambda x)$） 及 $cal(D) lt.eq 8 n K$。令 $P = upright(bold(1))_({ \| A \| lt.eq m \/ 2 })$，$mu = \( 1 + 2 u m \) \/ \( 1 + 2 u \) gt.eq m$。引理 2.2 的低层估计及三对角性给 $ parallel P Pi_1 parallel lt.eq \( 2 \/ m \)^2 parallel \( A - mu \)^2 Pi_1 parallel = O \( 1 \/ n \) \, $ $Pi_1$ 投到偏离数至多一的空间。$Omega$ 和 $K Omega$ 都在其中，P 与 K 强对易，故 $parallel cal(D)^(1 \/ 2) P psi parallel^2 lt.eq 8 n parallel P psi parallel parallel P K psi parallel = O \( 1 \/ n \)$。在补空间使用有界的谱倒数及 $A cal(D) A lt.eq C I$，得 $chevron.l cal(D) chevron.r lt.eq C'$，对时间及块族一致。引理 2.4 遂给远尾至多 $C R^2 log \( 2 L \) \/ L = o \( R \)$。引理证毕。

== 将两程放在同一个概率空间
<将两程放在同一个概率空间>
#strong[引理 9.4（有限段的随机矩阵表示）。] 把前 L 格分为长度 $h_I asymp R^(2 \/ 3)$ 的连续块 I。存在同一概率空间上的向量 $p_I$，$\| p_I \| lt.eq 1$。令 $ U_R \( x \) = product_I exp #h(-1em) (frac(i x h_I, 2 R) \( I_2 - sigma_(*) dot.op p_I \)) \, #h(2em) B_(*) = sum_I h_I \( 1 - p_I dot.op r_(upright(i n)) \) \/ 2 \, $ 其中 $r_(upright(i n))$ 是 B 的初始单位方向，近端块写在左边。则 $bb(E) B_(*) = O \( R \)$，并且 $ D U_R \( x \) a = U_R \( - x \) #scale(x: 120%, y: 120%)[\(] m a + beta e^(- i x^2 \/ 2 + i x L \/ R) b #scale(x: 120%, y: 120%)[\)] + o \( 1 \) . $ 误差在任一固定实紧区间上按 $d x$ 与样本概率的乘积 $L^2$ 范数计。任一块的 $bb(E) p_I$ 与真实块平均 Bloch 向量相差 $O \( h_I^(- 1 \/ 2) \)$。

#strong[证明。] 先令 $q = e^(i x \/ R)$，在引理 9.2 中将两程从 N 格缩至 L 格。写 $V_F$ 为 $\[ L \, N \)$ 上任一方向的单程。由引理 9.3 的圆积分恒等式，向量多项式 $ P \( z \) = frac(\( V_F \( \( 1 + z \) \/ 2 \) - I \) \( a ⊗ psi \), z - 1) = sum_(l = 0)^N P_l z^l $ 满足 $sum_l parallel P_l parallel^2 = o \( R \)$。现在需要在 $z = 2 e^(i x \/ R) - 1$ 上取值。写 $z = e^(rho + i theta.alt)$，则 $\| rho \| lt.eq C \/ R^2 \, med d theta.alt \/ d x gt.eq 1 \/ R$。将 $e^(l rho)$ 作幂级数展开，每阶提出 $rho^k \/ k !$，对余下三角多项式用 Parseval，得 $ parallel P \( z \( x \) \) parallel_(L^2 \( d x \)) lt.eq C sqrt(R) thin e^(C N \/ R^2) #scale(x: 180%, y: 180%)[\(] sum_l parallel P_l parallel^2 #scale(x: 180%, y: 180%)[\)]^(1 \/ 2) . $ 乘回 $z - 1 = O \( 1 \/ R \)$ 即得 $V_F \( q \) \( a ⊗ psi \) = a ⊗ psi + o \( 1 \)$。

全程因子乘积的范数至多 $e^(C N \/ R^2)$。删去正程尾后，逆程尾矩阵元与前缀的物理系数对易，可以移到最右边估计。对 $b a$ 输出只需逆程尾的 b 行。其 $b a$ 分量趋零，$b b$ 分量恰为 $q^(N - L)$ 乘反向单程在 $1 \/ q$ 的 $a a$ 元，作用在 $psi$ 上可换成 $q^(N - L) I$。对 $a a$ 期望，把逆程尾移到左向量后也只需 a 输入。于是引理 9.2 给 $ e^(- i x L \/ R) \( M_L \)_(b a) psi & = beta e^(- i x^2 \/ 2) psi + o \( 1 \) \,\
chevron.l \( M_L \)_(a a) chevron.r & = m + o \( 1 \) $ 于局部 $L^2 \( d x \)$。这里 $R^2 lambda \( e^(i x \/ R) \) arrow.r - x^2 \/ 2$。

以下构造概率空间。把每个块 I 按总自旋 j 分解，保留所有重数。在每个不可约分量，用沿单位方向 n 的最高权向量 $\| j \, n chevron.r$ 作等距嵌入 $ cal(V)_j xi \( n \) = sqrt(2 j + 1) chevron.l j \, n \| xi chevron.r $ 到球面均匀概率测度的平方可积空间。等距性来自旋转不变性与迹。若 $cal(J)$ 是该自旋的角动量，球面坐标乘子的压缩满足 $cal(V)_j^dagger n_alpha cal(V)_j = cal(J)_alpha \/ \( j + 1 \)$。 可直接在纵向基中积分验证。方位角消去非对角元，在磁量子数 $k$ 上，$x = \( 1 + n_z \) \/ 2$ 的密度正比于 $x^(j + k) \( 1 - x \)^(j - k)$，由 $2 j$ 个自旋半的对称积展开即得，故 $n_z$ 均值为 $k \/ \( j + 1 \)$。其余方向由旋转给出。

令 $p_I = 2 j n \/ h_I$，块平均自旋 $S_I = 2 cal(J) \/ h_I$。展开平方，由 $cal(J)^2 = j \( j + 1 \)$ 得 $ sum_alpha parallel p_(I \, alpha) cal(V)_j xi - cal(V)_j S_(I \, alpha) xi parallel^2 = frac(4 j, h_I^2) parallel xi parallel^2 lt.eq 2 / h_I parallel xi parallel^2 . $ 各块嵌入的张量积仍为等距映射。取嵌入后 $psi$ 的平方范数密度，连同 j 的分支作联合概率，未测部分按 Hilbert 范数求和。上式给出所述均值误差。由总偏离界， $bb(E) B_(*) lt.eq O \( R \) + O \( L \/ R^(1 \/ 3) \) = O \( R \)$。这里没有要求不同块的样本独立。

块内单程与 $exp \[ i x h_I \( I_2 - sigma_(*) dot.op S_I \) \/ \( 2 R \) \]$ 的一次项相同，算符范数误差为 $O \( h_I^2 \/ R^2 \)$。嵌入后用 $p_I$ 换 $S_I$，Duhamel 公式及上式给交织误差 $O \( sqrt(h_I) \/ R \)$。两程逐块相加，总误差 $O \( L R^(- 4 \/ 3) \) = o \( 1 \)$。反向乘积变为 $U_R \( - x \)^dagger$，端矩阵趋于 D。故对随机酉矩阵 $M = U_R \( - x \)^dagger D U_R \( x \)$ 有 $ e^(- i x L \/ R) M_(b a) = beta e^(- i x^2 \/ 2) + o \( 1 \) \, #h(2em) bb(E) M_(a a) = m + o \( 1 \) $ 于相应的局部平方平均。由酉性 $bb(E) \| M_(a a) \|^2 = 1 - bb(E) \| M_(b a) \|^2 arrow.r m^2$ 于局部 $L^1 \( d x \)$。展开 $bb(E) \| M_(a a) - m \|^2$，得到整列收敛，证毕。

== 解析边界关系及其唯一解
<解析边界关系及其唯一解>
先固定任一确定样本序列，使 $B_(*) \/ R$ 有界，且引理 9.4 的列误差在每个实紧区间上依 $L^2 \( d x \)$ 趋零。下面的极限与样本选择无关。

固定 $s gt.eq 0$，取最近的块端点 $R s_R$，$s_R arrow.r s$。在此拆分 $U_R = P_R Q_R$，其中 $P_R$ 为前缀。每块指数在上半平面收缩，在实轴酉，行列式为 $e^(i x h_I \/ R)$。在实轴定义 $ D_s \( x \) & = P_R \( - x \)^dagger D P_R \( x \) \,\
w \( x \) & = Q_R \( x \) a \, #h(2em) v \( x \) = J overline(w \( - x \)) \, #h(2em) J = mat(delim: "(", 0, - 1; 1, 0) . $ 延拓共轭项时将 $- x$ 换作 $- macron(x)$。二维酉矩阵的第二列等于其行列式乘 J 作用在第一列共轭上。故引理 9.4 的等式化为 $ D_s \( x \) w \( x \) = m w \( - x \) + beta e^(- i x^2 \/ 2 + i x s_R) v \( x \) + o \( 1 \) . $

引入两侧矩阵 $ B_(+ \, R) = \[ w \, e^(2 i x s_R) D_s^(- 1) v \] \, #h(2em) B_(- \, R) = \[ D_s^(- 1) w \( - x \) \, - v \( - x \) \] . $ 它们各自在上、下半平面有一致有界的解析延拓。上侧用 $e^(2 i x s_R) D_s^(- 1) = - "adj" D_s$，因 $det D_s = - e^(2 i x s_R)$。下侧用 $D_s^(- 1) \( x \) = D_s \( - x \)$。在列等式中先左乘 $D_s^(- 1)$，再对原式在 $- x$ 处取共轭左乘 J，使用 $J overline(D_s \( - x \)) J^(- 1) = - e^(2 i x s_R) D_s^(- 1) \( x \)$。 两式合并给 $ B_(- \, R) = B_(+ \, R) thin cal(G)_s + o \( 1 \) \, #h(2em) cal(G)_s \( x \) = 1 / m mat(delim: "(", 1, - beta overline(zeta_s); - beta zeta_s, 1) \, quad zeta_s = e^(- i x^2 \/ 2 - i x s) . $ 这里仅在实紧区间上将 $s_R$ 换为 s。

同时抽取两个边界矩阵的 $L^oo$ 弱星子列。由 Poisson 表示，内部逐点收敛，极限为相应半平面有界解析函数 $Psi_(plus.minus \, s)$，其几乎处处边值就是弱星极限。线性关系给 $Psi_(- \, s) = Psi_(+ \, s) cal(G)_s$。还需要固定零点归一。标量 $g = chevron.l a \, w chevron.r$ 是解析收缩，$g \( 0 \) = 1$，逐块求导得 $0 lt.eq - i g' \( 0 \) lt.eq B_(*) \/ R$。由 Poisson 积分，$\( 1 - Re g \( i y \) \) \/ y$ 不超过它在 $y arrow.b 0$ 的极限 $- i g' \( 0 \)$。故 $parallel w \( i y \) - a parallel^2 lt.eq 2 y B_(*) \/ R$，而前缀指数的生成元范数和至多 $s_R$。先传到内部极限再令 $y arrow.b 0$，得到 $ Psi_(+ \, s) \( i 0 \) = P_0 := \[ a \, D b \] . $ 这里 $P_0$ 是固定的归一矩阵。

现用引理 5.1 写出解。取其参数 $mu = m$，于是 $c = sqrt(log \( 2 \) \/ pi)$。记参考矩阵为 F， $ E = "diag" \( 0 \, 1 \) \, quad H \( x \) = e^(- i x^2 E \/ 2) \, quad C = mat(delim: "(", 0, - c; c, 0) . $ 有 $F' = \( C - i x E \) F + i x F E$。写 $\[ p \, q_1 \] = F \( x + s \) H \( s \)$。实轴上两列单位长，$p^dagger q_1 = beta overline(zeta_s)$，行列式 $Delta$ 为模 m 的常数。直接相乘有 $ \[ p \, q_1 \] cal(G)_s = Delta / m \[ - J overline(q_1) \, J macron(p) \] . $ 右边是下半面有界解析矩阵的边值。两侧矩阵的行列式恒为 $Delta$，从而逆也有界解析。因 $F \( s \) H \( s \)$ 与 $P_0$ 的 Gram 矩阵相同， $T_s = P_0 H \( s \)^(- 1) F \( s \)^(- 1)$ 是酉矩阵。将两侧同时左乘 $T_s$ 得满足归一的解。

这就是唯一解。将任一解在两侧分别右乘显式解的逆，所得有界解析矩阵的上下边值几乎处处相同，可拼成有界整函数。确实把分布导数 $macron(partial)$ 的积分边界移至实轴上下距离 $epsilon.alt$ 处，有界收敛使两项相消。由 Liouville 定理及零点归一，两侧之比恒为单位矩阵。因此 $ Psi_(+ \, s) \( x \) = T_s F \( x + s \) H \( s \) . $ 这里仅对显式解取逆，无需让行列式穿过弱极限。

== 从前缀导数恢复局部熵
<从前缀导数恢复局部熵>
仍在确定样本序列上工作。实轴有精确关系 $ B_(+ \, R) \( x \; 0 \) = P_R \( x \) B_(+ \, R) \( x \; s \) "diag" \( 1 \, e^(- i x s_R) \) \, $ 分号后表示截点。第二列使用 $J overline(P_R \( - x \)) J^(- 1) = e^(i x s_R) P_R \( - x \)$ 及 $D_s^(- 1) = P_R \( x \)^(- 1) D P_R \( - x \)$。由于 $s_R$ 有界，$P_R$ 在复紧集上一致有界。沿任一局部一致收敛子列，实轴等式一因子强收敛、另一因子弱星收敛，故 $ Psi_(+ \, 0) \( x \) = P \( s \, x \) Psi_(+ \, s) \( x \) "diag" \( 1 \, e^(- i x s) \) \, $ 其中 $P \( s \, x \)$ 是前缀极限。显式解可逆，所以上式唯一确定前缀，$P'_R \( 0 \)$ 沿原序列也收敛。

回到随机样本，对固定 s，此导数依概率收敛到同一个极限。否则沿某子列，偏差大于某个常数的样本具有一致正概率。先用 Markov 将 $B_(*) \/ R$ 限在足够大的固定界内，再用引理 9.4 逐次扩大实区间、抽子列，可在偏差事件中挑出满足前述条件的确定样本序列，矛盾。导数范数至多 $s_R$，故可取期望。

在零点逐块求导，用引理 9.4 的块均值误差及端块舍入误差，得 $ bb(E) P'_R \( 0 \) = i / 2 integral_0^s \( I_2 - sigma_(*) dot.op r_R \( y \) \) thin d y + o \( 1 \) . $ 两项误差分别为 $O_s \( R^(- 1 \/ 3) \)$ 与 $O \( R^(- 1 \/ 3) \)$。于是各固定区间的积分都有唯一极限。因 $\| r_R \| lt.eq 1$ 且区间阶梯函数稠密，$r_R$ 在每个 $\[ 0 \, S \]$ 上弱收敛于某个 r，满足 $ partial_x P \( s \, 0 \) = i / 2 integral_0^s \( I_2 - sigma_(*) dot.op r \( y \) \) thin d y . $

最后计算此导数。令 $G \( x \) = T_0 F \( x \) H \( x \)$，$U \( s \) = G \( s \) P_0^(- 1)$。代入前缀关系，得到 $ P \( s \, x \) & = G \( x \) G \( x + s \)^(- 1) G \( s \) P_0^(- 1) \,\
G' \( x \) G \( x \)^(- 1) & = T_0 \( C - i x E \) T_0^dagger \,\
P^(- 1) partial_s P & = i x thin U \( s \)^(- 1) T_0 E T_0^dagger U \( s \) . $ $U \( 0 \) = I_2$，其生成元在实轴反厄米，故 $U \( s \)$ 酉。在 $x = 0$ 微分，与区间积分比较，有 $ frac(I_2 - sigma_(*) dot.op r \( s \), 2) = U \( s \)^dagger T_0 E T_0^dagger U \( s \) $ 几乎处处成立。右边是秩一投影，故 $\| r \| = 1$。这就把弱收敛升级为强收敛，因为 $r_R$ 的平方范数至多 S，而极限恰达到 S。

纵向符号由零点关系固定。引理 5.1 中 F 的第二列在零点是第一列共轭后交换两分量再乘单位相位，第一列两分量的模平方之差为 m。因此 $ F \( 0 \)^dagger \( I_2 - 2 E \) F \( 0 \) = "diag" \( m \, - m \) = P_0^dagger D P_0 . $ 所以 $T_0^dagger D T_0 = I_2 - 2 E$。取 $T_0^dagger U \( s \) T_0$ 的第一列为 $\( u \, v \)^(sans(T))$，便得命题中的微分方程。由 $z_B = 1 / 2 "tr" \( D thin sigma_(*) dot.op r \)$ 及酉性，$z_B = 2 \| u \|^2 - 1$。单格熵增在闭 Bloch 球上有界且连续，因此收敛到 $h \( z_B \) - h \( 1 \) = h \( z_B \)$，误差的绝对值在每个有限区间上积分趋零。命题 9.1 得证。


= 单格混合度与反转格的下密度
<单格混合度与反转格的下密度>
定理 1.2 控制 A 的相邻 $X X$，而熵涉及三个单格分量。这里把端场从 1 变成 $1 \/ 3$。有两种映射可以完成这次变换，它们对 YZ 平面内的块平均自旋给出符号相反的读数。相加后弱场读数消失，留下原场中可直接估计的正交余量。

== 同一弱端场的两种表示
<同一弱端场的两种表示>
回到 A 的背景 $a = \| + X chevron.r \, med b = Z a$。记 $H = sum h_j$，$K = H + n_0$，$K' = H + n_0 \/ 3$。令 F 为各格同时作用 X 的酉算符，它在 r 次偏离层上就是 $\( - 1 \)^r$。

#strong[引理 10.1（一次端场变换）。] 存在收缩 B 和等距 U，使 $ K' B = B K \, #h(2em) K U = U \( 1 + K' \) \, #h(2em) B Omega = Omega \/ sqrt(2) \, #h(2em) U^dagger Omega = Omega \/ 2 . $ 此处 B 局部用作映射符号。对任意 n 格连续块的平均 Pauli 向量 M 和 YZ 平面内任一单位方向上的分量 Q， $ parallel B Q - Q B parallel lt.eq 2 \/ n \, #h(2em) parallel U Q + Q U parallel lt.eq 4 \/ n . $

#strong[证明。] 先取引理 2.2 中 $u = 1 \/ 2$ 的单程 $L_j = \( I + 2 P_(* \, j) \) \/ 3$，定义 $ B = lim_(N arrow.r oo) chevron.l 0 \| L_0 dots.h.c L_(N - 1) \| a chevron.r_(*) . $ 极限在有限支撑输入上最终稳定，故为强极限。全正向输入不变，给 $B Omega = Omega \/ sqrt(2)$。以 $B_(-)$ 表示略去 $L_0$ 的同一映射。引理 2.2 的体对易子逐项相消，在核向量之间给 $\[ H \, B \] = \( B_(-) - B \) \/ 3$。右端去末因子的作用最终不变。左端局部关系为 $ chevron.l 0 \|_(*) #scale(x: 120%, y: 120%)[\[] \( I - L_0 \) \/ 3 + n_0 L_0 \/ 3 - L_0 n_0 #scale(x: 120%, y: 120%)[\]] = 0 . $ 代入 $L_0$，按物理格为 0 或 1 分开即可验证。因此 $K' B = B K$。

第二个映射用两枚辅助比特的对称子空间。令 J 为其中的自旋 1 算符，即两枚辅助 Pauli 之和的一半，定义 $ W_i = \( I + 2 J dot.op sigma_i \) \/ 3 \, #h(2em) S = lim_(N arrow.r oo) chevron.l a a \| W_(N - 1) dots.h.c W_0 \| 11 chevron.r \, #h(2em) U = S F . $ 本节的 $W_i$ 是单格因子。合自旋为 $3 \/ 2 \, 1 \/ 2$ 时 $2 J dot.op sigma_i$ 的本征值分别为 $2 \, - 4$，故 $W_i$ 是酉反射。

在有限支撑以外，每步面对新的 a。按 X 量子化，若辅助格含 l 个偏离，则通过后保持 l 或放出一个。放出概率为 $4 l \( 3 - l \) \/ 9$，由 $J_(+)$ 的矩阵元 $sqrt(l \( 3 - l \))$ 得到。两个输出的新格状态正交，因此即使与旧格纠缠，辅助剩余偏离数的期望仍逐步至少按因子 $1 - 4 \/ 9$ 衰减。辅助已清空的部分不再变化，后来清空的部分在新格留下偏离，与其正交。故未压缩的输出强收敛到 $a a ⊗ S xi$，其中 $xi$ 为输入，S 保范。由稠密性延拓。输出全取 a 时，只有辅助初始的 $a a$ 分量贡献，故 $S^dagger Omega = Omega \/ 2$。

两条局部关系为 $ \[ h_i \, W_(i + 1) W_i \] & = \( W_i - W_(i + 1) \) \/ 3 \,\
[\( W_0 - I \) \/ 3 - \( 1 - n_0 \) W_0 - W_0 \( 1 - n_0 \) \/ 3] \| 11 chevron.r & = 0 . $ 第一式由角动量对易关系和 $i \( sigma_i times sigma_(i + 1) \) P_(i \, i + 1) = sigma_(i + 1) - sigma_i$ 得到。第二式中，物理输入 1 时三个自旋对齐，输入 0 时保持物理格为 0 的系数为 $- 1 \/ 3$，代入即得。逐键相加，体对易子只剩去末因子与去首因子之差除以三。去末因子项在极限为 S，去首项与场项按第二式合并，得 $ K S = S #scale(x: 120%, y: 120%)[\(] H + 1 + \( 1 - n_0 \) \/ 3 #scale(x: 120%, y: 120%)[\)] . $ 右乘 F 即得所需交织。上述极限均可先在两侧核向量的矩阵元中取，再用引理 2.1 的核域和闭性延拓，因而同样交织时间演化。

最后，每个单程通过 n 格块时与块总角动量加辅助角动量对易。把与 Q 的对易子移到辅助位，块外因子保持在两侧。因块外因子收缩，所得代价至多为辅助自旋长度量子数乘 $4 \/ n$。再用 $F Q = - Q F$ 即得两式。

== 由两种表示压低单格纯度
<由两种表示压低单格纯度>
#strong[引理 10.2（混合度比较）。] 在任意固定正扩散带上，$r_(A \, j)$ 为 A 的单格 Bloch 向量，则 $ 1 - overline(\| r_(A \, j) \|^2) med gt.eq med 8 / 11 thin overline(1 - chevron.l X_j X_(j + 1) chevron.r_A) - o \( 1 \) . $

#strong[证明。] 令 $psi = e^(- i t K) Omega \, med psi' = e^(- i t K') Omega$。构造 $ v = sqrt(2) B^dagger psi' \, #h(2em) w = 2 e^(- i t) U psi' . $ 由引理 10.1，它们都是各自初值在 K 下的演化。又 $B psi = psi' \/ sqrt(2)$、$U^dagger psi = e^(- i t) psi' \/ 2$，故两者与 $psi$ 的内积均为一。

直接在初时刻计算 Gram 矩阵。两个向量真空系数均为一。v 仅余一次偏离，位于第 j 格的系数是 $\( 2 \/ 3 \) 3^(- j)$。这是辅助位以 b 入射，在前 j 格保持 b 并在第 j 格交换的振幅。w 的一次偏离系数为 $- \( 4 \/ 3 \) 3^(- j)$，因为 $\| 11 chevron.r$ 在沿 X 的辅助单偏离方向上的系数为 $- 1 \/ sqrt(2)$，每步保持振幅 $1 \/ 3$，放出振幅 $2 sqrt(2) \/ 3$。因此 $ chevron.l v \, w chevron.r = 1 - 8 / 9 sum_(j gt.eq 0) 9^(- j) = 0 \, #h(2em) parallel v parallel^2 = 3 \/ 2 \, #h(2em) parallel w parallel^2 = 4 \, $ 其中末式使用 U 等距。令 $xi = psi - 4 \( v + w \) \/ 11$，得 $parallel xi parallel^2 = 3 \/ 11$。

对引理 10.1 的 Q，有 $ chevron.l v \, Q psi chevron.r & = chevron.l psi' \, Q psi' chevron.r + O \( n^(- 1) \) \,\
chevron.l w \, Q psi chevron.r & = - chevron.l psi' \, Q psi' chevron.r + O \( n^(- 1) \) . $ 因而 $\| chevron.l Q chevron.r_psi \| lt.eq sqrt(3 \/ 11) thin parallel Q psi parallel + O \( n^(- 1) \)$。取方向沿 YZ 平面内的平均磁化，投影为零时任选。由 $M^2 lt.eq 1 + 2 \/ n$ 及 X 分量方差非负， $ \| chevron.l M chevron.r_psi \|^2 lt.eq 3 / 11 \( 1 + 2 \/ n \) + 8 / 11 chevron.l M_X^2 chevron.r_psi + O \( n^(- 1) \) . $

在从 j 起的块中记内部最近邻交换能之和为 $e_j$。单次相邻交换改变向量的范数为该键能量平方根的两倍。把首格送到任一格，或把前两格送到任一有序位置对，每键最多用两次。对乘积取望远镜，再用 Cauchy，得 $ \| r_(A \, j) - chevron.l M chevron.r_psi \| & lt.eq 4 sqrt(n e_j) \,\
chevron.l M_X^2 chevron.r_psi & lt.eq chevron.l X_j X_(j + 1) chevron.r_psi + 2 \/ n + 8 sqrt(n e_j) . $ 第一式可沿任意单位方向分别比较，第二式的 $2 \/ n$ 覆盖同格项。因 $chevron.l K chevron.r = 1 \/ 2$，每键至多被 n 个块覆盖，故 $sum_j e_j lt.eq n \/ 2$。带内有与 R 同阶的格数，取 $n = floor.l R^(1 \/ 4) floor.r$ 时上述误差平均为 $O \( R^(- 1 \/ 4) \)$。代入即得结论。

== 定理 1.1 的证明
<定理-1.1-的证明>
取 $alpha = 1.75 \, med beta = 2.15$。在 $alpha lt.eq s lt.eq beta$ 上设阈值 $ x \( s \) = cases(delim: "{", 0.998 \, & 1.85 lt.eq s lt.eq 2.05 \,, 0.997 \, & upright("其余位置") .) $ 命题 9.1 的剖面满足内段 $\| z_B \| lt.eq 0.117$、全带 $\| z_B \| lt.eq 0.144$。附录给出连续区间上的有理数验证。两段均有 $ h \( z_B \( s \) \) + h \( x \( s \) \) - log 2 > 0.000848 . $ 命题 9.1 与极限的连续性使格中心取样后的 B 熵误差在带内绝对值平均下趋零。删去误差大于 $0.0002$ 的格，比例为 $o \( 1 \)$。由于 $C_(A \, j) lt.eq log 2 - h \( \| r_(A \, j) \| \)$，其余格只要 $\| r_(A \, j) \| lt.eq x \( s_j \)$，就有 $G_j > 0.0005$。

令 $q_R$ 为满足这个长度条件的格比例，包含刚删去的格。逐格有 $ upright(bold(1))_({ \| r_(A \, j) \| lt.eq x \( s_j \) }) gt.eq x \( s_j \)^2 - \| r_(A \, j) \|^2 . $ 内段和其余部分等长，故由引理 10.2， $ p \( R \) & gt.eq q_R - o \( 1 \)\
 & gt.eq 8 / 11 overline(1 - chevron.l X_j X_(j + 1) chevron.r_A) - 1 + 1 / 2 \( 0.997^2 + 0.998^2 \) - o \( 1 \) . $ 取 $d R$ 平均，用定理 1.2，得到定理 1.1 第一式左侧至少为 $ p_(*) = 8 / 11 d_(*) \( alpha \, beta \) - 1 + 1 / 2 \( 0.997^2 + 0.998^2 \) > 0.00177829 . $

最后按距离去重。令 $k = j + 1 \/ 2$，格 j 只在 $R in \[ k \/ beta \, k \/ alpha \]$ 时进入统计。因为带内格数为 $\( beta - alpha \) R + O \( 1 \)$，每个曾反转的格在 $integral_10^U p \( R \) thin d R$ 中的总贡献至多为 $ frac(log \( beta \/ alpha \), beta - alpha) + O \( 1 \/ k \) . $ 令 $U = \( D + 1 \/ 2 \) \/ beta$，先在 $E ∩ \[ 0 \, D \]$ 上求和。所有余项合计至多 $O \( log \( 2 + D \) \)$。除以 $D + 1$ 再取下极限，得到 $ liminf_(D arrow.r oo) frac(\# \( E ∩ \[ 0 \, D \] \), D + 1) gt.eq frac(\( beta - alpha \) p_(*), beta log \( beta \/ alpha \)) > 0.00160720 . $ 附录给出两处严格数值界的有理数核验。这就证明了定理 1.1。


= 晚时相互作用的投影积分
<晚时相互作用的投影积分>
前面的证明保留了净流的符号。这里考察另一个量，即先合并振幅再平方得到的正积分。作为第 6 节的独立推论，我们证明一个随时间增长的空间模式即使只保留晚时源，也有显式的积分上界。

== 删除单态及其传播方程
<删除单态及其传播方程>
回到制备 A。设 $cal(S)_j$ 是与第 $j \, j + 1$ 格的单位单态 $\( \| 01 chevron.r - \| 10 chevron.r \) \/ sqrt(2)$ 取偏内积的映射，余格按原顺序从零起编号。记 $v_j \( t \) = cal(S)_j psi_t$，余链上端场仍为 1 的同型哈密顿量记为 $K_(upright(r))$。删去的两格在任意位置，输出均属于同一个余链空间。由能量守恒， $ sum_(j gt.eq 0) parallel v_j \( t \) parallel^2 = sum_(j gt.eq 0) chevron.l h_j chevron.r_t lt.eq 1 / 2 . $

#strong[传播方程。] 取 $v_(- 1) = 0$ 作为位置边界条件，设 $ T_0 = n_0 v_0 + chevron.l 10 \|_(0 \, 1) psi_t \/ sqrt(2) \, #h(2em) T_j = h_(j - 1) v_j quad \( j gt.eq 1 \) . $ 右端 $n_0 \, h_(j - 1)$ 作用在余链。则 $ i partial_t v_j = \( 1 + K_(upright(r)) \) v_j - 1 / 2 \( v_(j - 1) + v_(j + 1) \) - T_j . $

事实上，本键投影给 $v_j$。当 $j gt.eq 1$ 时，不交键及端场给 $K_(upright(r))$ 减去跨空位的一键。当 $j = 0$ 时，不交键给 $K_(upright(r)) - n_0$，原端场另给 $- chevron.l 10 \|_(0 \, 1) psi_t \/ sqrt(2)$。相邻键收缩的系数 $- 1 \/ 2$ 来自单态系数矩阵平方等于 $- I_2 \/ 2$。这些运算也适用于半线向量列。按偏离数分层，在第 r 层上删除列的算符范数至多 $sqrt(2 r)$，由体能界即得，输出至多 r 个偏离。$K_(upright(r))$ 在这些层上至多按 r 线性增长。对端场作 Dyson 展开，体项保层，端场有界且至多增一层，故从真空出发的层尾在任一有限时段按阶乘衰减。先在有限支撑上验证，再逐层逼近，即可在位置直和空间求导。

令 $ A_l \( v \) & = integral_(- pi)^pi e^(i v cos x + i l x) thin frac(d x, 2 pi) \,\
D_(j r) \( v \) & = e^(- i v) #scale(x: 120%, y: 120%)[\(] A_(j - r) \( v \) - A_(j + r + 2) \( v \) #scale(x: 120%, y: 120%)[\)] \,\
W_j^tau \( t \) & = i integral_tau^t sum_(r gt.eq 0) D_(j r) \( t - s \) e^(i s K_(upright(r))) T_r \( s \) thin d s . $ D 是位置半线上对角为 1、相邻元为 $- 1 \/ 2$ 的三对角哈密顿量的演化核。绕位置 $- 1$ 奇延拓，再作整线 Fourier 变换即得该式。各行平方和为一，源列平方和有界。由常数变易， $ e^(i t K_(upright(r))) v_j \( t \) = W_j^tau \( t \) + sum_(r gt.eq 0) D_(j r) \( t - tau \) e^(i tau K_(upright(r))) v_r \( tau \) . $ $W_j^tau$ 中保留的源始终从真实演化读取。初态单态删除为零，故 $tau = 0$ 时只有源项。

== 增长空间窗
<增长空间窗>
固定 $alpha = 1.85 \, med beta = 2.05$。令 $k = j + 1 \/ 2$， $ cal(T)_j = \[ \( k \/ beta \)^2 \, \( k \/ alpha \)^2 \] \, #h(2em) m = m \( R \) = max \( 2 \, floor.l 64 R \/ \( log R \)^(3 \/ 4) floor.r \) \, #h(2em) R = sqrt(t) . $ 在 $R lt.eq 2$ 另取 $m = 2$。定义 $ c'_m = frac(6, m \( m^2 - 1 \)) \, #h(2em) w_i = c'_m \( i + 1 \) \( m - i - 1 \) \, quad 0 lt.eq i lt.eq m - 2 . $ 各权为正且和为一。令 $Pi'_(j \, m)$ 为余链 $\[ j \, j + m - 2 \)$ 上的全对称投影，空段取恒等。记 $ b_j^tau = integral_(cal(T)_j) ∥Pi'_(j \, m) e^(- i t K_(upright(r))) sum_(i = 0)^(m - 2) w_i W_(j + i)^(tau_j) \( t \)∥^2 d t . $ 所有空间权、投影和求和上限都取当时的 m。投影作用在余链演化之后。

#strong[推论 11.1（增长窗的晚时上界）。] 取 $tau_j = k^(2 \/ 3)$，若它超过窗口左端则改为零。此时以及全部取 $tau_j = 0$ 时，均有 $ limsup_(X arrow.r oo) frac(2, log^2 X) sum_(j : thin k lt.eq beta X) b_j^tau / k lt.eq frac(2 C_beta, alpha) < 3.523849186016 . $

#strong[证明。] 先验证对每个 $m gt.eq 2$ 都有精确等式 $ ∥Pi'_(j \, m) sum_(i = 0)^(m - 2) w_i v_(j + i)∥^2 = chevron.l g_(j \, m) chevron.r_t . $ 只看这 m 格。映射 $sum_i w_i cal(S)_(j + i)^dagger$ 把一个单态插回去，与共同旋转交织。对余下 $m - 2$ 格均为实验室 $\| 0 chevron.r$ 的输入，输出为仅一格为 $\| 1 chevron.r$ 的单偏离向量，在位置 l 的系数为 $\( w_(l - 1) - w_l \) \/ sqrt(2)$，缺失权取零。系数正比于 $2 l - m + 1$，平方和为 $c'_m$。全对称输入空间不可约，因此该映射在此空间上是 $sqrt(c'_m)$ 乘等距，其像正是这条线性向量及其旋转张成的多重态。由 $g_(j \, m) = c'_m P_(upright(l i n))$ 即得等式。

故 $tau_j = 0$ 时被积量是 $chevron.l g_(j \, m) chevron.r_t$。用 $d t \/ k = 2 thin d R \/ s_j$，并将非负积分扩大到所有 $2 lt.eq R lt.eq beta X \/ alpha$，得 $ frac(2, log^2 X) sum_(k lt.eq beta X) b_j^0 / k & lt.eq o \( 1 \) + frac(4, log^2 X) integral_2^(beta X \/ alpha) sum_(j in I_R \( alpha \, beta \)) frac(chevron.l g_(j \, m \( R \)) chevron.r_(R^2), s_j) thin d R . $ 推论 6.3 使求和至多 $\( C_beta + o \( 1 \) \) \( log R \) \/ \( alpha R \)$。积分给所述上界。

再估计删去早期的代价。由引理 2.1，$parallel v_r \( tau \) parallel$ 在 $r > C_0 \( 1 + tau \)$ 后随 r 指数衰减，取固定充分大的 $C_0$ 即可，因为单态投影消灭沿背景同向的两格。其余位置用总平方和，得 $ sum_r \( r + 1 \) parallel v_r \( tau \) parallel lt.eq C \( 1 + tau \)^(3 \/ 2) . $ 在 $cal(T)_j$ 中取 $tau = tau_j = k^(2 \/ 3)$，则 $v = t - tau asymp k^2$。所有输出位置 $n = j + i$ 一致满足 $n = k + o \( k \)$。对 $\| l \| lt.eq 4 k$，有 $\| A_l \( v \) \| lt.eq C \/ k$。事实上相位 $cos x + \( l \/ v \) x$ 在 $\| cos x \| gt.eq 1 \/ 2$ 部分二阶导数绝对值有下界，可用二阶振荡积分估计。在其余部分一阶导数远离零，分段积分一次即可。又对指数函数直接积分求导得 $ \| A_(l - 1) \( v \) - A_(l + 1) \( v \) \| = 2 \| l A_l \( v \) \| \/ v lt.eq C \/ k^2 . $ 当 $r lt.eq k$，从 $n - r$ 到 $n + r + 2$ 以步长二望远镜相减，给 $\| D_(n r) \( v \) \| lt.eq C \( r + 1 \) \/ k^2$。更大的 r 由指数尾控制。故删去的向量在整个时间窗、全部输出位置上一致至多 $ C \( 1 + tau \)^(3 \/ 2) \/ k^2 = O \( 1 \/ k \) . $ 凸平均、酉演化和投影都不放大它。时间窗长 $O \( k^2 \)$，所以误差的平方积分为 $O \( 1 \)$。在位置权 $1 \/ k$ 的时空直和范数下用三角不等式，归一化后两种积分的平方根之差至多 $O \( \( log X \)^(- 1 \/ 2) \)$。这证明了推论。

#strong[固定窗的限制。] 当 $m = 2$ 时，未截去早期的被积量恰为单键交换能。当 $m = 3$ 时，它是两条相邻删格振幅平均后的模平方。长窗会消掉其中某些分量。例如取归一单偏离态，前四格系数为 $\( 2 \, - 3 \, 0 \, 1 \) \/ sqrt(14)$，其余为零。系数和与位置一阶矩均为零，所以对所有 $m gt.eq 4$，$chevron.l g_(0 \, m) chevron.r = 0$。三格线性向量却给 $chevron.l g_(0 \, 3) chevron.r = 1 \/ 28$。这个例子排除一般的反向投影支配关系。原制备 A 的固定窗积分是否也满足同一上界仍待证明。


= 讨论
<讨论>
局部端场如何影响任意远处的排序，可以从两种制备之间的差别理解。在 B 中，非零初始纵向分量使解析边值矩阵可逆。扩散尺度上的单格态趋于纯态，因而去相干熵增可直接从纵向剖面读出。在 A 中，相同矩阵的行列式退化。本文只控制实际需要的平均混合度，不要求 A 也有确定的单格极限。

总负 X 偏离的增长迫使净流穿过每条固定扩散带。若 A 在带内保持过高的相邻 X 关联，长窗能够承载的净流就达不到所需下界。前缀对数的作用是证明，短尺度多出的流在时间积分后不足以补上这个差额。把两种端场映射相加，又能排除仅凭转动纯态方向就解释全部关联缺口的可能。这三步使净流的限制最终成为单格熵的限制。

下密度常数来自保守的不等式，未作最优化。本文仍未确定每个充分远的格是否都会反转、首次反转时间是否有统一渐近式，或某个固定格在反转后是否再次改变顺序。对正的交换能积分，固定短窗和增长窗之间还缺少反向控制。这些问题需要比本文的时空平均更细的估计。


#set heading(numbering:none)

= 附录　主定理常数的有理数证明
<附录-主定理常数的有理数证明>
本附录列出完整算法，所有比较可用整数分子分母完成。随文的 verify.py 按相同公式实现。即使不运行程序，也可据下列有限和与递推独立重建区间。

== 扫频解在连续区间上的包络
<扫频解在连续区间上的包络>
由命题 9.1 的两分量方程，纵向分量 $z = z_B$ 满足实系统

$ z' = u \, #h(2em) u' = - L z + s v \, #h(2em) v' = - s u \, #h(2em) \( z \, u \, v \) \( 0 \) = \( 1 \, 0 \, 0 \) \, #h(2em) L = 4 log 2 \/ pi . $

这里 u、v 是新的实变量。若原复分量为 $a \, b$，则 $u = - 4 c thin upright(R e) \( macron(a) b \)$，$v = - 4 c thin upright(I m) \( macron(a) b \)$，$c = sqrt(log 2 \/ pi)$。系统保持 $L z^2 + u^2 + v^2$，特别地 $\| z \| lt.eq 1$。

令 $L_0 = 882542400611 \/ 10^12$。由下节级数，$\| L - L_0 \| < 10^(- 12)$ 且 $L_0 > 0.81$。用 $L_0$ 生成 80 阶多项式。初始系数取上述初值，负下标取零。对 $j = 0 \, dots.h \, 79$ 取

$ \( j + 1 \) \( z_(j + 1) \, u_(j + 1) \, v_(j + 1) \) = \( u_j \, - L_0 z_j + v_(j - 1) \, - u_(j - 1) \) . $

代回只余第 80、81 阶残差。在 $\[ 0 \, S \]$ 上取 $S = 2.15$，残差的加权范数由下式控制，

$ E =  & \( \| u_80 \| + \| L_0 z_80 - v_79 \| + \| u_79 \| \) S^80\
 & + \( \| v_80 \| + \| u_80 \| \) S^81 . $

用参数 $L_0$ 的保范数齐次演化传播误差。参数差只乘真解 z。故 z 的一致误差至多 $epsilon = \( 10 \/ 9 \) S \( E + 10^(- 12) \) < 3 dot.op 10^(- 12)$。

对任一区间 $\[ a \, b \]$，令

$ d_k = \( b - a \)^k sum_(j = k)^80 z_j binom(j, k) a^(j - k) \, #h(2em) e_i = sum_(k = 0)^i d_k binom(i, k) \/ binom(80, k) . $

换元 $s = a + \( b - a \) t$，多项式等于 $sum_i e_i binom(80, i) t^i \( 1 - t \)^(80 - i)$。这些基函数非负且和一，故只需算 $max_i \| e_i \| + epsilon$，不需要在离散网格之间插值。

== 对数、熵和端点舍入
<对数熵和端点舍入>
使用 $pi = 16 arctan \( 1 \/ 5 \) - 4 arctan \( 1 \/ 239 \)$，各反正切以从零次项起的前 16 和 17 个非零交错项夹住。对 $1 lt.eq x lt.eq 2$，记 $y = \( x - 1 \) \/ \( x + 1 \)$。有

$ 0 lt.eq log x - 2 sum_(j = 0)^23 frac(y^(2 j + 1), 2 j + 1) lt.eq frac(2 y^49, 49 \( 1 - y^2 \)) . $

其余正数先乘二的整数次幂落在该区间。熵用 $p log \( 1 \/ p \)$ 逐项取下界。设 $pi_(-)$ 为上述圆周率下界，取 $x = 32 \/ \( 1 + 256 \/ pi_(-) \)^2$，则 $lambda_(*)$ 至少为 $sum_(j = 1)^6 \( - 1 \)^(j + 1) x^j \/ j$。在 $d_(*)$ 中 $pi$ 已约去，在 $C_beta$ 中分母两因子都取下界。

下表中 z 上界由前述 Bernstein 系数得到。熵差下界使用向外放宽的 $.117$ 和 $.144$ 代入 $h \( z \) + h \( r_0 \) - log 2$，尚未扣去 B 的小误差。

#figure(
  align(center)[#table(
    columns: 5,
    align: (left,right,right,right,right,),
    table.header([区间], [纵向绝对值上界], [$r_0$], [熵差下界], [$d_(*)$ 下界],),
    table.hline(),
    [1.85 至 2.05], [0.116420646], [0.998], [0.001047053], [0.004882711],
    [1.75 至 2.15], [0.143784604], [0.997], [0.000848177], [0.009311217],
  )]
  , kind: table
  )

在取整前将上述有理界代入第 10 节两式，得到 $p_(*) > 0.001778294717$，距离下密度至少 $0.001607200521$。同法在窄带得到 $1 - d_(*) < 0.995117288260$，以及 $2 C_2.05 \/ 1.85 < 3.523849186016$。表格只用于展示，最后几位须从原有理界计算。

另附 identities.py，可用符号矩阵直接检查局部流方向、三格环流、辅助交换及两个端场映射的边界代数。它只依赖有限维矩阵恒等式。正文的半线延拓、增长窗和极限次序另有证明。


= 参考文献
<参考文献>
\[1\] F. Ares, S. Murciano and P. Calabrese. #link("https://doi.org/10.1038/s41467-023-37747-8")[Entanglement asymmetry as a probe of symmetry breaking]. #emph[Nature Communications] #strong[14], 2036 (2023).

\[2\] C. Rylands, E. Vernier and P. Calabrese. #link("https://arxiv.org/abs/2409.08735")[Dynamical symmetry restoration in the Heisenberg spin chain]. arXiv:2409.08735 (2024).

\[3\] G. Misguich, N. Pavloff and V. Pasquier. #link("https://doi.org/10.21468/SciPostPhys.7.2.025")[Domain wall problem in the quantum XXZ chain and semiclassical behavior close to the isotropic point]. #emph[SciPost Physics] #strong[7], 025 (2019).

\[4\] E. K. Sklyanin. #link("https://doi.org/10.1088/0305-4470/21/10/015")[Boundary conditions for integrable quantum systems]. #emph[Journal of Physics A: Mathematical and General] #strong[21], 2375--2389 (1988).

\[5\] F. W. J. Olver et al., editors. #link("https://dlmf.nist.gov/5.5")[NIST Digital Library of Mathematical Functions, §5.5, Functional Relations]. 第 5 节所用的 Gamma 递推式与反射公式。

