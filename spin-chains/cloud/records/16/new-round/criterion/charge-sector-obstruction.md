# What one-tilt data and number conservation alone cannot determine

This example is a methodological obstruction, not a counterexample to local XXX dynamics. On $N$ spins take a permutation-symmetric, charge-conserving unitary $U=e^{i\phi(Q)}$. The physical population at each output site equals $p$ for an initially uniform tilt; the coherence divided by $\sqrt{p(1-p)}$ equals, up to complex conjugation,
$$
 \mathbb E_{K\sim\operatorname{Bin}(N-1,p)}
   \exp\{i[\phi(K+1)-\phi(K)]\}.
$$
The two binomial distributions for $p_A=1/2$ and $p_B=1/4$ concentrate on disjoint charge-density intervals.

Choose a threshold strictly between them, e.g. $3/8$. Above the threshold prescribe the identical phase increments $\phi(k+1)-\phi(k)=(-1)^k\pi/3$ for both unitaries. Choose their phase offset so that their scalar phase factors coincide on this entire high-density region. Below the threshold prescribe increments zero for one unitary and alternating increments $(-1)^k\pi/2$ for the other. There is at most one exceptional increment at the junction. At $p_A$, the norm of the global difference of the two evolved states is exponentially small in $N$ by the binomial tail bound. Thus all bounded measurements, even global ones on that preparation, have exponentially close outcomes. At $p_A$ the local normalized coherence tends to $1/2$ by the binomial parity identity $\mathbb E(-1)^K=(1-2p)^{N-1}$. Its asymmetry tends to $\log2-h(1/4)>0$. At $p_B$ the two normalized coherences tend respectively to 1 and 0, so the two resulting gaps tend to $\log2-2h(1/4)<0$ and $\log2-h(1/4)>0$.

Every such unitary obeys the same algebraic representation of the single-site determinant as a nonnegative two-background Bernoulli average. Hence that algebraic representation and observations at half filling, even extremely accurate ones, do not fix the sign at quarter filling. The particular phase unitaries can be nonlocal, so a proof for XXX can still use the actual local Hamiltonian, finite-time causality, or extra measurements at both tilts.
