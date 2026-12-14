# 由能量矩控制单格熵差的弯曲程度

此补充只用来把已有高秩冲刺记录的若干相邻时间节点之间的符号接起来。设 v 为单格的 Bloch 三矢量，r=|v|，z=v_z，f(x)=atanh(x)。在 r<1 时，Δ=h((1−z)/2)−h((1−r)/2)，因此 ∇Δ=f(r)v/r−f(z)e_z。因 f(x)/x 在 (0,1) 上单调，‖∇Δ‖≤f(r)。记 B=I+vvᵀ/(1−r²)，则 B⁻¹=I−vvᵀ。对任意实 w，

\[
 0\le w^T(\nabla^2\Delta)w\le [f(r)/r] w^TBw.
\]

事实上负的二元径向熵的径向、横向特征值分别为 1/(1−r²)、f(r)/r。它的 Hessian 夹在 B 与 [f(r)/r]B 之间。去相干的对应项为 −e_ze_zᵀ/(1−z²)，以 B⁻¹ 应用柯西不等式，即得所述下界。r=0 处取连续延拓。

对 w=v′，任取实三矢量 a，Pauli 观测 a·σ 与 K 的方差不等式给出 (a·v′)²≤4 Var(K)[|a|²−(a·v)²]。对 a 取对偶上确界得到 wᵀBw≤4Var(K)。设 M_p=‖ad²_K(|Ω_p〉〈Ω_p|)‖₁，则 ‖v″‖≤M_p。该量可从单副本中心矩构造三阶 Gram 矩阵，并对一个有理三次多项式做实根隔离。在 A,B 制备上分别小于 1.301、1.270。二阶复合函数法则给出，若整格段内的半径 r_A≤a<1,r_B≤b<1，则 G″≥−K₂，其中

\[
 K_2=M_Af(a)+M_Bf(b)+4p_B(1-p_B)f(b)/b .
\]

每小段长 h=1/10；任一点距较近节点至多 h/2，因此两端半径各加 h/4 代入有限链 Bures 球帽就给出整个小段的 r 上界。先用该 K₂ 对有限链 G 做直线插值，最大余项≤K₂h²/8，再加上该段最大的半线局域体积修正。输出只在整格 G_upper<0 时认定整个时间段的反转。

```sh
OPENBLAS_NUM_THREADS=1 python work24/sprint_sharp.py all 24 192 sprint_scan_sharp.csv
OPENBLAS_NUM_THREADS=1 python work24/sprint_interval.py
```
