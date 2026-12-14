# 半无限铁磁 XXX 链的等时自旋关联与熵排序

取 $K=n_0+\sum_{j\ge0}h_j$，其中 $h_j=(1-P_{j,j+1})/2$、$P$ 为交换两个自旋的算符。用 $p_A=1/2$、$p_B=1/4$ 的均匀倾斜纯乘积态分别制备。$K$ 的初始期望为 $p$，故任一时刻的总交换能 $\sum_j e_j\le p$，$e_j=\langle h_j\rangle$。下述解析结论适用于任意具有相同能量上界的状态。记 $\mathbf r_j=\langle\boldsymbol\sigma_j\rangle$，$D_j=\det\rho_j=(1-|\mathbf r_j|^2)/4$。$I$ 是 $N$ 个相邻格点。

## 1. 交换能与距离

任意三个自旋及 $a,b>0$ 满足
\[
 a h_{12}+b h_{23}\ \ge\ \frac{ab}{a+b}h_{13}.
\]
在全上或全下子空间两边同时为零。在单个向下子空间中，$\langle v,h_{ij}v\rangle=|v_i-v_j|^2/2$，结论由加权柯西不等式得到。翻转所有自旋即得两个向下的子空间。同其余格点的单位算符作张量积不会改变此不等式。逐格合并得到
\[
 h_{ij}\le(j-i)\sum_{k=i}^{j-1} h_k .
\]
这个常数已在单激发的线性试探振幅上达到等号。该归约仅用到了三点电阻串联公式。

## 2. 两点连通关联的统一误差

记 $C_{ij}=\sum_{\alpha=x,y,z}(\langle\sigma_i^\alpha\sigma_j^\alpha\rangle-r_i^\alpha r_j^\alpha)$，$e_{ij}=\langle h_{ij}\rangle$。交换算符恒等式给出
\[
 C_{ij}=2(D_i+D_j)+\tfrac12|\mathbf r_i-\mathbf r_j|^2-4e_{ij}.
\]
取纯化 $\Psi$，比较 $\Psi$ 和 $P_{ij}\Psi$ 的逐点自旋期望，得 $|\mathbf r_i-\mathbf r_j|\le2\|(I-P_{ij})\Psi\|=4\sqrt{e_{ij}}$。于是 $|C_{ij}-2(D_i+D_j)|\le4e_{ij}$。在 $j,j+s\in I$ 的 $N-s$ 对上平均，利用一条键至多出现 $s$ 次、$0\le D_j\le1/4$，可得
\[
 \left|\frac{1}{N-s}\sum_{j,j+s\in I} C_{j,j+s}-4\bar D_I\right|
 \le \frac{4p s^2}{N-s}+\frac{s}{N} . \tag{1}
\]
端点项来自将截取 $N-s$ 项的两个均值分别换成全部 $N$ 项均值。每个均值的偏差至多 $s/(4N)$。

在 $N\asymp\sqrt\theta$ 的扩散区间内，若 $\liminf\bar m_I\ge\kappa>0$，其中 $m_j=D_{A,j}+|\rho_{B,j;01}|^2-1/4$，则 $\bar D_{A,I}\ge\kappa-o(1)$。对 $s=\lfloor c\sqrt N\rfloor$，式 (1) 保证 $\liminf\bar C_A(s)\ge4(\kappa-p_A c^2)>0$，只需 $c^2<\kappa/p_A$。这给出与持续正见证量相伴的 $\theta^{1/4}$ 尺度的等时连通关联。结论只要求等时原链测量，没有时间平均假设。$C_{ij}>0$ 本身也可以来自经典的取向涨落。

## 3. 原熵差的直接推论

令 $F(D)=h((1-\sqrt{1-4D})/2)$，$h$ 是二元熵。$F$ 在 $[0,1/4]$ 上单调、凹且 $F(0)=0$。例如 $F'(D)=2\operatorname{artanh}(r)/r$，$r=\sqrt{1-4D}$。于是 $4\log2\,\bar D\le \overline{S(\rho_j)}\le F(\bar D)$。取 $G_j=\Delta_{A,j}-\Delta_{B,j}$，$H_z=\overline{h(y_A)-h(y_B)}$ 是由两套逐点电荷占据概率得到的对角熵差。原熵差满足
\[
 H_z-F(\bar D_A)+4\log2\,\bar D_B
 \le \bar G \le H_z-4\log2\,\bar D_A+F(\bar D_B).
\]
若 $H_z\ge\delta$ 且 $\bar G\le-\gamma$，$\delta+\gamma>0$，则必有 $\bar D_A\ge F^{-1}(\delta+\gamma)$，可代入 (1)。这也适用于单点充分见证 $m_j$ 未转正的情形。另一方面，若两种制备在某列 $s\to\infty$、$s=o(\sqrt N)$ 的平均 $C$ 都趋于零，则 $\bar D_A,\bar D_B\to0$ 且 $\bar G-H_z\to0$。因此若在对角熵排序有正裕量时维持平均反转，必能测到一个增长长度上的连通关联。实际时演中的极限值仍须由动力学确定。

## 4. 集体磁化涨落

取 $N=qL$，等分成 $q$ 个长度 $L$ 的块 $B$。令 $\mathbf M_B=L^{-1}\sum_{j\in B}\boldsymbol\sigma_j$、$V_{p,B}=\sum_\alpha\operatorname{Var}_p(M_B^\alpha)$、$Z_{p,B}=\langle M_B^z\rangle_p$。则
\[
 \left|4\bar m_I-\frac{1}{q}\sum_B(V_{A,B}-V_{B,B}-Z_{B,B}^2)\right|
 \le (p_A+p_B)\frac{L^2}{N}. \tag{2}
\]
同一字母 $B$ 在 $Z_{B,B}$ 的第一下标表示第二种制备，在第二下标表示所取格点块。为验证 (2)，注意
\[
 V_{p,B}-2/L-4\bar D_{p,B}
 =L^{-2}\sum_{i<j\in B}\bigl(|\mathbf r_i-\mathbf r_j|^2-8e_{ij}\bigr).
\]
第二种制备加上 $Z_{B,B}^2-\overline{r_{B,j,z}^2}$ 后，仅留下横向的平方差。每个求和项的绝对值至多 $8e_{ij}$。经过第 $k$ 条键的对的距离和为 $k(L-k)L/2\le L^3/8$，此处从 $k=1$ 计数。由第一节的交换能不等式与互不重叠分块，得到 (2)。余数不足一块时可裁去，该部分占比小于 $L/N$。

## 5. 能量信息对指数的限制

仅用有限交换能，普遍结论 (1) 中 $s\sim\sqrt N$ 的幂次不能任意提高。给出一族可直接计算的静态混态。取 $\ell\asymp\sqrt N$，在结点 $k\ell$ 赋独立等概率符号 $X_k=\pm1$。连续两结点间的格点取局域赤道纯态，其方位角为 $\phi=\alpha[(1-u)X_k+uX_{k+1}]$，$0\le u\le1$，再对整条乘积态按符号取平均。该区间内 $\mathbf r_j=(\cos(\alpha(1-u))\cos(\alpha u),0,0)$。取 $\alpha=\pi/2$ 即得 $|\mathbf r_j|\le1/2$，故 $D_j\ge3/16$。各键平均能量不超过 $\alpha^2/(2\ell^2)$，总交换能至多 $\alpha^2 N/(2\ell^2)$。在区间外可把边界方位角逐格平滑回到确定方向，额外代价 $O(1/\ell)$。相距严格大于 $2\ell$ 的站点依赖互不相交的符号，故 $C_{ij}=0$。通过增大 $\ell/\sqrt N$ 可满足任意固定正的能量预算。若同时比较一条均匀 $p_B=1/4$ 的纯乘积态，其横向 Bloch 长平方为 $3/4$，则区间内处处 $m_j\ge1/8$。此例只说明仅凭总交换能与单点见证量可普遍推出的尺度；它没有指认原纯态时演的极限。

## 6. 原制备在有限时间的等时检验

直接读取 $N_{\rm chain}=72$、每单位时间 144 步、最大键维数 36 的两条时演在多个整数时刻的原始张量。逐对计算 $C_{ij}$。表取 $\theta=32$、区间 $I=\{6,7,8,9,10\}$。$I$ 的十对中全部满足 $C^A_{ij}-C^B_{ij}>0.0397$。端点 $(6,10)$ 给出 $C^A_{6,10}\in[0.08702,0.12224]$ 和 $C^B_{6,10}\in[0.01642,0.04726]$。在 $\theta=40$ 的区间 $I=\{6,\ldots,12\}$，近邻 $(6,7)$ 满足 $C^A-C^B>0.39646$，而端点 $(6,12)$ 满足 $C^A\in[-0.10830,-0.04058]$、$C^B\in[-0.03791,0.01221]$，故端点差 $C^A-C^B\le -0.00267$。即便单格熵排序一致，覆盖整个区间的双格关联仍可在不同距离上取相反排序。在 $\theta=25$ 的区间 $I=\{5,6,7,8,9\}$ 两个端点分别具有正的 $C^A$、$C^B$，但两者之差的误差区间包含零。这里只报告这些新的两点量，单站点熵反转由原计算独立检验。

计算方式如下。归一化张量态对一个或两个 Pauli 因子的期望用右到左转移矩阵精确表达，余处插单位。若实际半无限态与归一化张量态的范数半径为 $E$，则三分量的点积算符 $\sum_\alpha\sigma_i^\alpha\sigma_j^\alpha$ 谱宽为 4，期望误差至多 $4E$。单站点 Bloch 向量的欧氏误差不超过 $2E$，两点一阶矩点积的误差至多 $4E$，所以物理误差至多 $8E$。$E$ 取自已有局部残差、Strang 误差与链端截断界。对每个相关量另加 $2\times10^{-5}$ 承担浮点收缩及归一化。所有右规范行 Gram 矩阵与单位的 Frobenius 偏差在程序中检查至 $10^{-10}$，各步产生的环境矩阵 Frobenius 范数小于 6.001。双精度 $u=2^{-53}$、内维数 $k\le36$ 下，可用 $\gamma_{8k}=8ku/(1-8ku)$ 乘两输入 Frobenius 范数乘积界定一次复矩阵乘法的误差。每步两项、每项两次乘法，单输入切片 Frobenius 范数小于 6.001，将这四次乘法再加两项求和的误差估为 $10^{-9}$。精确传递在算符范数下至多放大 $1+10^{-8}$，因为它是行张量 $W$ 对 $\sigma^\alpha\otimes E$ 的左右压缩，场点行张量亦有范数近于 1。因此单个原始收缩累积误差低于 $10^{-7}$，归一化后的误差低于 $3\times10^{-7}$，上述 $2\times10^{-5}$ 覆盖六个一阶矩和三个联合矩。表格另向外舍入到 $10^{-5}$。重算使用 pair_check.py 及相应原始张量、残差表。

## 7. 无需选定测量轴的互信息结论

在每一对 $(i,j)$ 上测量是否为单态。令 $a_{ij}=\operatorname{Tr}(h_{ij}\rho_{ij})=e_{ij}$，$b_{ij}=\operatorname{Tr}(h_{ij}\rho_i\otimes\rho_j)=(1-\mathbf r_i\cdot\mathbf r_j)/4$。数据处理与二元相对熵的联合凸性给出
\[
 \overline{I(i:j)}\ge d_{\rm bin}(\bar a\|\bar b),\qquad
 \bar a\le\frac{p s^2}{N-s},\qquad
 \bar b\ge\bar D_I-\frac{s}{4N}.
\]
末式来自 $b_{ij}=(D_i+D_j)/2+|\mathbf r_i-\mathbf r_j|^2/8$。平均均针对同一距离 $s$ 的所有有效格点对，互信息和相对熵使用自然对数。当右边对 $\bar a$ 的上界小于对 $\bar b$ 的下界时，可直接将这两个界代入二元相对熵获得下界。如果 $\liminf\bar D_A\ge\kappa>0$，对 $s=o(\sqrt N)$ 有 $\liminf\overline I_A(i:i+s)\ge-\log(1-\kappa)$，对 $s/\sqrt N\to c>0$ 且 $p_A c^2<\kappa$ 有下界 $d_{\rm bin}(p_Ac^2\|\kappa)>0$。上述两种熵排序条件均能提供 $\kappa$。这给出了等时实际双站点态和乘积态之间可区分性的物理含义。

文献方面，第一节的电阻界是移动粒子引理在路径和自旋 $1/2$ 模型中的特例。参考 Joe P. Chen, “The moving particle lemma for the exclusion process on a weighted graph”, arXiv:1606.01577. [arXiv](https://arxiv.org/abs/1606.01577)

有限时结论也覆盖一段时间。原纯态的能量方差恒为 $p(1-p)$，因为初态所有交换投影均湮灭它。两时刻的射线迹距离至多 $\sqrt{p(1-p)}|s|$，所以 $|C^p_{ij}(t+s)-C^p_{ij}(t)|\le8\sqrt{p(1-p)}|s|$。两制备之差的 Lipschitz 常数可取 $4+2\sqrt3<7.465$。这说明 $[31.995,32.005]$ 内 $\{6,\ldots,10\}$ 所有格点对都保有 $C^A>C^B$；而 $[39.9997,40.0003]$ 内 $(6,12)$ 仍有 $C^A<C^B$。这些短窗只涉及给定格点对的等时协方差。
