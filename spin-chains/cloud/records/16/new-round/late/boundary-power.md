# Positive temporal power at the field end

Use units in which the field coefficient is one. Let $\mu$ be any weak limit of empirical probability measures from the orbit of the original tilted product on intervals $[s_m,s_m+T_m]$ with $T_m\to\infty$. The half-chain quasi-local algebra is separable and its state space is compact metrizable. Since changing either endpoint of a long integral by a fixed time changes its normalized value by $o(1)$, $\mu$ is invariant. Its Koopman group on $L^2(\mu)$ acts by $U_t f(\omega)=f(\omega\circ\alpha_t)$; write $P_B$ for the spectral projections of its self-adjoint generator $D$, with $U_t=\exp(itD)$. The continuous function $c(\omega)=\omega(S_0^+)$ has a finite positive spectral measure $\nu(B)=\|P_Bc\|_2^2$. In particular $\nu(\mathbb R)=\int |c|^2\,d\mu$ is the subsequential time-window limit of the actual squared one-point coherence. This power corresponds to the autocorrelation of the time-dependent one-point function, $\int\overline{c(\omega)}c(\omega\circ\alpha_t)\,d\mu$.

**Boundary power theorem.** For each such invariant limit,
$$
 \nu(\{0\})=0,\quad \nu([-\delta,\delta])=o(\delta^{2/3}),\quad
 \sum_{k\ge0}\frac{\nu(2^{-k-1}<|\omega|\le2^{-k})^{3/2}}{2^{-k}}<\infty .
$$
The little-$o$ is for the individual limit measure, while the series admits a bound in terms of the initial field energy $p$ alone.

Write $h_j=(1-P_{j,j+1})/2$ and $J_j(\omega)=i\omega([h_j,S_j^+])$. Positivity and energy conservation give $\int\sum_{j\ge0}\omega(h_j)\,d\mu\le p$ by first summing finitely many bonds. Since $h_j^2=h_j$ and $\|S_j^+\|=1$, the state Cauchy–Schwarz inequality gives $|J_j(\omega)|\le2\sqrt{\omega(h_j)}$, hence $\sum_j\|J_j\|_2^2\le4p$. Given any Borel set $B$, let $E_B=\sum_j\|P_BJ_j\|_2^2$. For disjoint $B_k$, $\sum_k E_{B_k}\le4p$.

For an integer $R\ge1$ take $a_j=(1-j/R)_+$ and $M_R(\omega)=\sum_j a_j\omega(S_j^+)$. Then $\|M_R\|_2\le (R+1)/4\le R$. The local exchange commutes with $S_j^++S_{j+1}^+$, and the field satisfies $i[n_0,S_0^+]=\pm i S_0^+$ depending on spin convention. Hence $iDM_R=\pm i c+R^{-1}\sum_{j=0}^{R-1}J_j$ on these local coordinate functions. For $B\subset[-b,b]$, projection and Cauchy–Schwarz give
$$
 \|P_Bc\|_2\le bR+\sqrt{E_B/R}.
$$
Taking $b=0$ and $R\to\infty$ rules out the atom at zero. For $b>0$, take $R=\max(1,\lceil(E_B/b^2)^{1/3}\rceil)$. If $E_B=0$, $R=1$ suffices. In all cases
$$
 \sqrt{\nu(B)}\le b+2(bE_B)^{1/3},
 \qquad \nu(B)^{3/2}/b\le4b^2+32E_B .
$$
Apply this to the disjoint dyadic bands of the theorem and sum. Alternatively, for $B=\{0<|\omega|\le\delta\}$ the nonnegative quantity $E_B$ tends to zero by spectral countable additivity and the summable bound on $\|J_j\|_2^2$. This proves the stated little-$o$ law without a separate summation argument.

At the other end $\int\omega^2\,d\nu=\|Dc\|_2^2\le(1/2+2\sqrt p)^2$ by the equation at just site zero. Consequently, if $m=\nu(\mathbb R)>0$, a band with both a positive lower frequency and finite upper frequency carries at least $m/2$: choose $0<b<B$ with $(b+2(4pb)^{1/3})^2\le m/4$ and $(1/2+2\sqrt p)^2/B^2\le m/4$. This excludes a nonzero mean squared coherence sustained solely by components slowing down without bound. The same implication applies to a positive late-window mean of the end-site relative entropy of coherence because on the compact local state space that continuous entropy is zero precisely where $c=0$. It leaves open persistent oscillation and decay at either tilt, as well as the sign of their entropy difference.

**Finite-window form directly on the physical experiment.** On any interval $I=[s,s+T]$, take $w_I(t)=\sqrt{2/T}\sin(\pi(t-s)/T)$ within $I$ and zero outside. Its $L^2$ norm is one and its weak derivative has norm $\pi/T$. Use the unitary Fourier transform on the real line and write $c(t)=\langle S_0^+(t)\rangle$. Set
$$
 m_I(B)=\int_B|\widehat{w_I c}(\omega)|^2\,d\omega,\qquad
 E_I(B)=\sum_j\int_B|\widehat{w_IJ_j}(\omega)|^2\,d\omega .
$$
Instantaneous energy conservation and Plancherel give $E_I(\mathbb R)\le4p$. Fourier projection of the identity for $w_I\dot M_R=\partial_t(w_IM_R)-w_I'M_R$ now gives, for $B\subset[-b,b]$ and $a=b+\pi/T$,
$$
 \sqrt{m_I(B)}\le aR+\sqrt{E_I(B)/R}\le a+2(aE_I(B))^{1/3}
$$
in the second inequality with the same optimized integer $R$. In particular
$$
 \int_{-b}^{b}|\widehat{w_I c}(\omega)|^2\,d\omega\le
 [b+\pi/T+2(4p(b+\pi/T))^{1/3}]^2.
$$
This bound holds for every interval position and supplies a direct positive-power version before taking any stationary limit. Comparing phase-resolved endpoint data is essential; the Fourier transform of $|c(t)|$ or $\Delta(t)$ measures a different quantity. A pure rotation $c(t)=c_*e^{i\omega_*t}$ at sufficiently late time with nonvanishing $|c_*|$ would accordingly obey a lower bound on $|\omega_*|$ in terms of its amplitude and the injected energy.
