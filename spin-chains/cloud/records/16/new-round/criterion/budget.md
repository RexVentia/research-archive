# A global information budget in the original two tilted-state quenches

Each chain evolves unitarily under the actual number-conserving field quench. Denote its physical occupation by $y_{p,j}(t)$, single-site entropy by $S_{p,j}(t)$ and asymmetry by $\Delta_{p,j}(t)=h(y_{p,j})-S_{p,j}$. Finite-volume conservation of the total z charge gives $\sum_j(y_{p,j}-p)=0$. It also holds on the line and half-line for each fixed time: the finite propagation bound of the original manuscript controls the tails uniformly in volume, so that exhaustion and the thermodynamic limit commute for this sum. In particular the sum of differences is absolutely convergent. The pointwise binary identity
$$h(p)-h(y)=D_{\rm KL}(\operatorname{Ber}(y)\Vert\operatorname{Ber}(p))-h'(p)(y-p)$$
then yields the exact global budget
$$
 \mathcal L_p(t)=\sum_j[h(p)-\Delta_{p,j}(t)]
   =\sum_j S_{p,j}(t)
   +\sum_jD_{\rm KL}(\operatorname{Ber}(y_{p,j}(t))\Vert\operatorname{Ber}(p))\ge0 .
$$
For finite pure chains the first sum on the right equals the total correlation (sum of marginal entropies less global entropy). For the infinite pure chain the displayed convergent sum is the definition needed here. Either tilted preparation can show enhanced local asymmetry at individual sites without violating the global identity.

Write $q_j$ for the probability of the spin direction orthogonal to the initial local state. The trace-distance-to-pure-state bound gives $|y_{p,j}-p|\le\sqrt{q_j}$. Dephasing along the initial axis gives $S_{p,j}\le h(q_j)$. The elementary chi-squared bound gives $D_{\rm KL}\le(y_{p,j}-p)^2/[p(1-p)]\le c_pq_j$, $c_p=1/[p(1-p)]$. Use the manuscript's proved squared-position bound $B_p=\sum_j j^2 q_j=O_p((1+|t|)^2)$ with the field at $j=0$. For any $\lambda>0$ the one-variable entropy variational bound gives
$$
 h(q_j)+c_pq_j\le
 \lambda j^2q_j+\log(1+\exp(c_p-\lambda j^2)).
$$
On either one-dimensional geometry the sum of the logarithms is bounded by $C_p(1+\lambda^{-1/2})$, by monotonicity and integral comparison. Choosing $\lambda=(1+B_p)^{-2/3}$ gives
$$0\le \mathcal L_p(t)\le C'_p(1+B_p)^{1/3}=O_p((1+|t|)^{2/3}).$$
The same bound applies separately to the two nonnegative contributions. It controls the full entropy in many weak disturbances, not only the cardinality of large deviations. The logarithmic small-eigenvalue singularity of the qubit entropy does not cost an additional logarithm.

For any finite spatial set $J$ one also has
$$
 \sum_{j\in J}G_j=|J|G_*-
 \sum_{j\in J}(S_{A,j}+D_{A,j}-S_{B,j}-D_{B,j})
 -h'(p_B)\sum_{j\in J}(y_{B,j}-p_B)
$$
for the original $p_A=1/2$, where $D_{p,j}$ is the Bernoulli relative entropy above. The last term is minus the charge transported into $J$ times $h'(p_B)$. A sufficiently large excess of A's correlation and density costs together with B's transported charge guarantees a negative site in that set. The global budget does not prove such an excess occurs on every distant interval. The squared-position inequality is given in old-cert/challenge-audit/moment-proof.md.
