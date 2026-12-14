# The actual tilted XXX quench: a spectral edge from an exclusion process

Let $\mu_p$ be the spectral measure of the original infinite-volume tilted state $\Omega_p$ for $K=\sum_e(I-P_e)/2+n_0$, in dimensionless units. Write $L_p(s)=\int e^{-sE}\,d\mu_p(E)$, $0<p<1$. The geometry may be the half-line with endpoint 0 or the full line with interior site 0. The Hamiltonian is positive. Adding successive positive local exchange terms gives the infinite-volume form by monotone convergence; the imaginary-time matrix elements converge as well. In the product-state representation the zero-energy exchange kernel consists only of the tilted vacuum: a vector in this kernel is invariant under all adjacent transpositions. In the tilted-basis orthonormal set of finite defect configurations, every nonempty orbit of the finite-permutation group is infinite. Constant coefficients on such an orbit cannot be nonzero in an $\ell^2$ vector. The actual vacuum is not annihilated by $n_0$ for $p>0$. Thus zero is not an eigenvalue in this representation, although it is an edge of $\mu_p$.

## Exact identity

In the occupation basis the exchange-only Euclidean semigroup is the continuous-time symmetric simple exclusion process, with bond swaps at rate $1/2$. On each charge sector the components of $\Omega_p$ are constant. The two factors of this amplitude at the matrix-element endpoints produce the Bernoulli-$p$ product law on initial configurations. Feynman–Kac then gives the expectation of $\exp[-\int_0^s \eta_0(v)\,dv]$ in the equilibrium exclusion process. Independently of the swaps place rate-one Poisson checks at site 0. Conditional on its occupation trajectory this weight is exactly the probability that no check detects an occupied site.

Label all sites initially and follow each label through the random swaps. Given swaps and checks, different labels have independent initial Bernoulli colors. If $M_s$ distinct labels have been checked, then
$$
 L_p(s)=\mathbb E(1-p)^{M_s}.
$$
Mark a label upon its first check, and let $\xi_i(s)$ be the mark on the label presently at $i$. These marks follow the very same swaps, with an additional source that sets $\xi_0=1$ at rate one; they start empty. Thus $M_s=\sum_i\xi_i(s)$ is precisely the total injected population. Its finite-time size is bounded by the number of Poisson checks. The identity is first immediate on finite open chains. Infinite-volume convergence follows also directly because the finitely many Poisson-check ancestry paths up to any finite time have almost surely finite range.

## Two strict, microscopic bounds

Let $m_i=\mathbb E\xi_i$, $U(s)=\sum m_i=\mathbb E M_s$ and $f_i=1-pm_i$. Jensen gives $(1-p)^{U(s)}\le L_p(s)$. The converse bound below needs no negative-association theorem.

For a finite set $A$ put $F_A=\mathbb E\prod_{i\in A}(1-p\xi_i)$. Its exact evolution is
$$
 \partial_s F_A=\mathcal L_{\rm ex}^{(|A|)} F_A+
 {\bf1}_{0\in A}\big[(1-p)F_{A\setminus0}-F_A\big].
$$
The first term moves test sites by exclusion. For $H_A=\prod_{i\in A} f_i$ the left-hand side minus the entire right-hand side is
$$
 \frac12\sum_{\langle i,j\rangle\subset A}
       (f_i-f_j)^2\prod_{k\in A\setminus\{i,j\}} f_k\ge0.
$$
This follows by expanding the one-point heat equations and pairing the two attempted hops within $A$. The boundary source terms agree exactly. The comparison principle for this finite cooperative hierarchy, or its positive-semigroup Duhamel formula, gives $F_A\le H_A$. Passing to infinite volume and exhausting all sites therefore yields
$$
 (1-p)^{U(s)}\le L_p(s)\le e^{-pU(s)} .
$$

For clarity the coefficient in $U(s)$ can be obtained without source-current literature. The vacancy $v_i=1-m_i$ solves $\partial_s v=\mathcal L_{\rm rw}v-\delta_0v_0$, $v_i(0)=1$, and $U'=v_0$. If $G(r)=\langle 0|(r-\mathcal L_{\rm rw})^{-1}|0\rangle$, Duhamel and Laplace transformation give $\widehat U(r)=1/[r^2(1+G(r))]$. For the full line Fourier integration gives $G(r)=[r(r+2)]^{-1/2}$. On the half-line, including reflection at its free end, $G(r)=[1+q(r)]/\sqrt{r(r+2)}$, $q(r)=1+r-\sqrt{r(r+2)}$: extend an endpoint delta by reflection about the bond midpoint $-1/2$ to two full-line deltas at $0,-1$. Since $U$ is monotone, the ordinary Laplace Tauberian theorem gives $U(s)\sim \kappa\sqrt{s}$ with $\kappa=\sqrt{2/\pi}$ on the half-line and $2\sqrt{2/\pi}$ on the line.

In particular, writing $a=p\kappa$ and $b=-\log(1-p)\,\kappa$, one has
$$
 a\le\liminf_{s\to\infty}\frac{-\log L_p(s)}{\sqrt{s}}\le
 \limsup_{s\to\infty}\frac{-\log L_p(s)}{\sqrt{s}}\le b .
$$
These imply two-sided exponential bounds at the spectral edge. From $\mu_p([0,E])\le e^{sE}L_p(s)$ and the choice $s=(a'/2E)^2$ for $a'<a$, the $\liminf$ of $E[-\log\mu_p([0,E])]$ is at least $a^2/4$. Conversely $L_p(s)\le\mu_p([0,E])+e^{-sE}$. For any $b''>b'>b$, take $s=(b''/E)^2$. Then the second term is exponentially smaller than the lower bound $e^{-b'\sqrt{s}}$ on $L_p$. Sending $b',b''\downarrow b$ bounds the $\limsup$ by $b^2$. The upshot is that the original finite-density tilted-state measure has no energy gap, no atom at its edge, and
$$
 0<\liminf_{E\downarrow0} E\log\frac{1}{\mu_p([0,E])}
 \le \limsup_{E\downarrow0}E\log\frac{1}{\mu_p([0,E])}<\infty .
$$
This is about the scalar spectral distribution of the physical initial state. It does not imply an instantaneous real-time sign at any site.

## A strict spectral comparison for the actual pair without MFT

For $F(E)=\mu_p([0,E])$, fix $0<a'<a,\ b'>b$. For small enough energies the cutoff bound above gives $F(E)\le\exp[-a'^2/(4E)]$, and at large $s$ we have $e^{-b'\sqrt{s}}\le L(s)\le e^{-a'\sqrt{s}}$. Let
$$
 z>\frac{b'+\sqrt{b'^2-a'^2}}2,\quad
 s=z^2/E^2,\quad s'=(a'/2)^2/E^2,\quad
 0<d<\frac{a'^2}{4b'z}.
$$
Split the Laplace transform into the energy bands $[0,dE]$, $(dE,E]$, and $(E,\infty)$. Then
$$
 F(E)\ge e^{sdE}\big[L(s)-F(dE)-e^{-(s-s')E}L(s')\big].
$$
The two subtracted terms have exponential cost coefficients $a'^2/(4d)$ and $z^2+a'^2/4$, both strictly greater than $b'z$. After taking the small-energy limit send $d$ to its upper endpoint and $z$ down to its lower endpoint. Monotonicity of these choices yields
$$
 \limsup_{E\downarrow0} E\log(1/F(E))
 \le \frac{b+\sqrt{b^2-a^2}}{2}
       \left(b-\frac{a^2}{4b}\right).
$$
At $p_B=1/4$ the right-hand side is $0.05017695636\,\kappa^2$. For $p_A=1/2$ the previous one-temperature upper bound on $F_A$ yields the larger coefficient $\liminf E\log(1/F_A)\ge0.0625\,\kappa^2$. Thus for any fixed $c<0.01232304364\,\kappa^2$ and all sufficiently small energies,
$$F_{1/2}(E)/F_{1/4}(E)\le e^{-c/E}.$$
This compares the actual preparations and both geometries purely from the microscopic process. The exponents can be kept exact, with $a_B=\kappa/4,\ b_B=\kappa\log(4/3)$. The ratio compares low-energy spectral weights of the quench. It is not a bound on the ratio of real-time one-site entanglement asymmetries.

## Local consequences after spectral filtering

Let $\psi_s=e^{-sK/2}\Omega_p/\sqrt{L_p(s)}$ and $e_s=\langle K\rangle_{\psi_s}=-\partial_s\log L_p(s)$. This is the mean of $E$ in the exponentially weighted spectral distribution; its derivative is minus the corresponding variance. From $-\log L_p(s)=\Theta_p(\sqrt{s})$ and concavity, use the backward secant over $[s/2,s]$ to bound $e_s=O(s^{-1/2})$. For the lower bound choose a fixed $k>(b/a)^2$ and use the forward secant over $[s,ks]$, so $e_s=\Theta_p(s^{-1/2})$.

For any unit vector $\psi$ of mean energy $e$,
$$
 \sqrt{\langle n_d\rangle_\psi}\le(1+2\sqrt d)\sqrt e.
$$
Indeed the difference between the norms of the neighboring projected vectors $n_j\psi,n_{j+1}\psi$ is at most $\|(I-P_{j,j+1})\psi\|=2\sqrt{\langle h_j\rangle}$. Telescope from the field site, use $\langle n_0\rangle\le e$ and Cauchy–Schwarz on its $d$ bonds. This holds on either side of the interior field. Any normalized vector in the spectral subspace $[0,E]$ obeys the same bound with $e\le E$ at every real time; this statement conditions on the energy band.

For the filtered preparation it follows that $\langle n_d\rangle_{\psi_s}=O_p((1+d)/\sqrt{s})$. Every individual site with distance $d=o(\sqrt s)$ approaches the $z$-polarized vacuum in trace distance, uniformly up to such distances, and its entanglement asymmetry tends to zero. This is a pointwise or uniform **one-site** conclusion at varying sites, not convergence in trace norm of an interval growing at that rate. It concerns the normalized imaginary-time-filtered states. It does not give a relaxation estimate for the original real-time trajectory.

## Sharp constant from earlier transport literature

Grabsch, Moriya, Mallick, Sasamoto and Bénichou, arXiv:2404.18481, Eq. (5), and Sharma, Saha, Jangid and Sadhu, arXiv:2405.00654, Eq. (3), treat the relevant semi-infinite source statistics. They present the scaled generating function for rate-one jumps in either direction. Our rates correspond to their time $T=s/2$ and fixed positive source strength; the reservoir is fully occupied and the initial mark process empty. Thus $\omega=e^\lambda-1=-p$ at $\lambda=\log(1-p)$. For the two manuscript preparations $p=1/4,1/2$, the principal branch $\omega\ge-1/2$ suffices. The published fluctuation-theory formula gives
$$
 C_p=\frac{\operatorname{Li}_{3/2}(4p(1-p))}{2\sqrt{2\pi}},
 \qquad -\log L_p(s)\sim C_p\sqrt{s}.
$$
Subject to this sharp large-deviation input, the exponential Tauberian theorem of de Bruijn gives $\lim_{E\downarrow0} E\log[1/\mu_p([0,E])]=C_p^2/4$. In that order the predicted constants are $0.01253680672$ and $0.06788460618$. These values use published fluctuation theory; the self-contained microscopic bounds above already establish the spectral-tail exponent without assuming this formula. The underlying exclusion current and its scaling are prior work. The application here concerns the spectral measure of the manuscript's quantum quench.

Sources: https://arxiv.org/html/2404.18481v2 ; https://arxiv.org/html/2405.00654v3 ; P. Krapivsky, Phys. Rev. E 86 (2012) 041103, https://doi.org/10.1103/PhysRevE.86.041103 .
