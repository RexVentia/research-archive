# A real-time bound on repeated reversals at the two original tilts

Write $G_j=\Delta_{A,j}-\Delta_{B,j}$, with $p_A=1/2$ and $p_B=1/4$. At any positive real time,
$$
 \sum_{j\ge0} |\dot G_j(t)|^2\le C,\qquad
 C=24v_* (\sqrt{p_A}+\sqrt{p_B})^2<15.361,\qquad
 v_*=\max_{u\ge0}u^2\operatorname{sech}^2u<0.4393 .
$$
This controls the difference of the two single-site relative entropies of coherence, including its nonlinear change with occupation and impurity. All logarithms are natural.

**Proof.** For one site with positive marginal $\rho$, let $Z\rho$ be its charge-dephased marginal and let $L=\log\rho-\log Z\rho$. The derivative of the asymmetry $S(Z\rho)-S(\rho)$ is $\operatorname{Tr}(\dot\rho L)$. Only the local generator $H=h_{j-1}+h_j$ contributes to its time derivative, taking the missing term zero at the left end. Spectator terms commute with $L$. The field on this site implements a charge-diagonal rotation, which preserves the asymmetry. The expectation of the field commutator therefore vanishes. The commutator estimate gives
$$
 |\dot\Delta_j|^2\le4\operatorname{Var}(H)\operatorname{Var}_\rho(L).
$$
Let the Bloch length be $R$, the charge component be $z$, and $s=z/R$. The two non-scalar logarithms are $a\hat{\mathbf r}\cdot\boldsymbol\sigma$ and $b\sigma_z$, with $a=\operatorname{artanh}R$ and $b=\operatorname{artanh}z$. Their symmetrized covariance is $abs(1-R^2)\ge0$, where $abs$ denotes the product $a\cdot b\cdot s$, with continuous convention at $R=0$. Each variance is at most $v_*$. The binary entropy variance at Bloch length $R=\tanh u$ equals $u^2\operatorname{sech}^2u$. Hence the variance of their difference is at most $2v_*$. The maximum defining $v_*$ occurs at the unique positive solution of $u\tanh u=1$.

For two neighboring spin-1/2 singlet projections $P,Q$, contraction of the common spin gives $PQP=P/4$. Thus $\|PQ\|=1/2$, and the principal-angle decomposition gives $\|P+Q\|=3/2$. The upper bound remains valid if just one term is present. Positivity yields $\operatorname{Var}(H)\le\langle H^2\rangle\le(3/2)\langle H\rangle$. Each bond is counted twice in the sum over all sites, and their total expected energy is at most $p$. Thus $\sum_j|\dot\Delta_{p,j}|^2\le24v_*p$. Apply the triangle inequality in $\ell^2$ to the two preparations. Strict positivity of the single-site marginals for nonzero times justifies the derivative. A window beginning at zero follows by continuity.

**Time-window consequence.** On $I=[s,s+T]$, let $N_{j,a}(I)$ be the largest number of transitions in an increasing sequence whose values of $G_j$ alternate between $G_j\ge a$ and $G_j\le-a$. Each completed transition uses at least $2a$ of total variation. Cauchy–Schwarz in time and the theorem give, simultaneously on all sites,
$$
 \sum_j N_{j,a}(I)^2\le \frac{CT^2}{4a^2}.
$$
The count is zero when there are no two successive alternating witnesses. The lower long-run transition rates $r_j=\liminf_{T\to\infty}N_{j,a}([0,T])/T$ obey $\sum_jr_j^2\le C/(4a^2)$ by Fatou's lemma. A fixed margin cannot be repeatedly traversed at a rate bounded away from zero on infinitely many sites. This constrains the nonlinear entropic ordering itself.

**Power consequence.** In any simultaneous stationary limit of the two original trajectories formed on long observation windows, denote by $\sigma_j$ the power spectrum of the real $G_j$ in the invariant process. For $h>0$ the same time integral bounds the increments by
$$
 \sum_j\sup_{0\le u\le h}|G_j(t+u)-G_j(t)|^2\le C h^2 .
$$
The inequality transfers first to finite sums under empirical limits (take finitely many rational $u$, then pass to the supremum), then to all sites by monotone convergence. In the stationary process this implies $\sum_j\int|(e^{i\omega h}-1)/h|^2d\sigma_j\le C$. Fatou as $h\to0$ gives
$$
 \sum_j\int\omega^2d\sigma_j(\omega)\le C.
$$
Only finitely many sites can carry a specified positive amount of entropy-gap power above a specified nonzero frequency. This complements the earlier low-frequency estimate for the complex end-site coherence. A finite exceptional set can include any designated site. A vanishing robust transition rate permits infinitely many dilute or shrinking crossings.

**Numerical orientation.** The script fixed_sign_repeats.py reads the nine archived tensor-network parameter runs and writes fixed_sign_repeats.csv. Throughout $400\le\theta\le800$ the test compares the same sample times and parameter settings for both original tilts. All nine give site 1 the alternating signs $+,-,+,-,+$ at $405,425,485,710,725$, and site 2 the signs $-,+,-,+,-$ at $415,490,565,685,750$. Every quoted sign has an absolute margin greater than 0.001 nat in every run. Site 3 has $-,+,-$ at $400,495,560$, with a margin greater than 0.002 nat. The runs share finite-size and truncation assumptions and their spread does not bound the quantum error. These observations do not settle the asymptotic sign or give rigorous counts of late crossings.

## Curvature and small-amplitude crossings at one fixed site

There is a separate restriction on each fixed site, including the end. For the same alternation count, measured in nats,
$$
 N_{j,a}([s,s+T])\le 2+\frac12\sqrt{\frac{T(34.014T+11.024)}a},
 \qquad
 \limsup_{T\to\infty}\sup_{s\ge0,j}\frac{N_{j,a}([s,s+T])}{T}
 \le\frac{2.917}{\sqrt a}.
$$
The square root distinguishes small-amplitude crossings from the weaker inverse-amplitude estimate obtained by bounding speed alone. This is a bound on the number of traversals between two levels. It does not bound the number of arbitrary arbitrarily shallow zero crossings.

To prove it write each of the four signed entropy terms in $G_j$ as $S=F(x)$, with
$$
 F(x)=h\!\left((1-\sqrt{1-4x})/2\right),\qquad
 0\le x\le1/4 .
$$
Here $x=\det\rho$ for the physical marginal and $x=y(1-y)$ for its charge diagonal. These are two-copy observables with spectral diameters $1$ and $1/2$ (the singlet projector and $(1-\sigma_z\otimes\sigma_z)/4$). Let $D_k$ bound $|x^{(k)}|$ uniformly on the real line for the given preparation and observable. The earlier reproducible initial energy-moment bounds, multiplied by the appropriate diameter, give the following upper estimates for $D_2,D_3,D_4$:

| $p$ | $x$ | $D_2$ | $D_3$ | $D_4$ |
|---|---|---:|---:|---:|
| $1/2$ | $\det\rho$ | 1.366027 | 3.378223 | 10.054916 |
| $1/2$ | $y(1-y)$ | 0.6830135 | 1.6891115 | 5.027458 |
| $1/4$ | $\det\rho$ | 1.241027 | 3.456595 | 11.689364 |
| $1/4$ | $y(1-y)$ | 0.6205135 | 1.7282975 | 5.844682 |

For a nonnegative $x$, Taylor at the optimum step with bound $D_2$ gives $(x')^2\le2D_2x$. Expanding $x(t+h)+x(t-h)\ge0$ to order four gives $-x''\le 2x/h^2+D_4h^2/12$, whence $x''\ge-\sqrt{2D_4x/3}$. With $r=\sqrt{1-4x}$, $F'=2\operatorname{artanh}(r)/r$, and
$$
 0\le -xF''=\frac{1-(1-r^2)\operatorname{artanh}(r)/r}{r^2}\le1,
 \qquad 0<\sqrt{x}F'=\frac{u}{\sinh u}\le1,\quad u=\operatorname{artanh}(r).
$$
Consequently $|S'|\le M=\sqrt{2D_2}$ and $S''\ge-B$, with $B=2D_2+\sqrt{2D_4/3}$. The entropy is semiconvex with this constant even arbitrarily close to purity. At a zero of $x$, $x(t)=O((t-t_0)^2)$ ensures the derivative of $F(x)$ there is zero. In the actual trajectory strict positivity holds at nonzero times. It follows that $\int_I |S''|\le 2M+2BT$. Sum over the four entropies: $B_\Sigma<17.007$, $M_\Sigma<5.512$. For $n$ successive alternating transitions, let their durations be $\ell_i$. The mean value theorem supplies a slope of alternating sign with size at least $2a/\ell_i$ in each interval. Thus $\operatorname{Var}_I(G'_j)\ge4a\sum_{i=2}^{n-1}1/\ell_i\ge4a(n-2)^2/T$ for $n\ge2$. Combining the inequalities proves the claim.

**Higher-frequency consequence at a fixed site.** Each stationary window power spectrum of the actual $G_j$ has a uniformly bounded fourth moment, again without an assumed purity floor. To verify this, note that $C_F=\sup_{0<x\le1/4}\sqrt{x}F'(x)^2$ is finite, since $F'(x)=O(1+|\log x|)$ at zero. Integration by parts in a window and the two elementary derivative bounds above yield
$$
 \begin{aligned}
 \int_I (x'')^2(F')^2
 &\le (2D_2+D_3 T)\sqrt{2D_2}\,C_F
      +4D_2\int_I |x''|F',\\
 \int_I|x''|F'
 &\le\int_I|S''|+2D_2T
 \le 2M+(2B+2D_2)T .
 \end{aligned}
$$
In the first line integrate $(x'x''(F')^2)'$. The term $2(x')^2 x''F'F''$ is bounded in absolute value by $4D_2|x''|F'$. Endpoint terms use $|x'|\le\sqrt{2D_2x}$. Hence $\int_I (S'')^2\le 2\int_I(x'')^2(F')^2+8D_2^2T$ and $\int_I (G_j'')^2\le C_0+C_1T$ for constants independent of $s,j$. For any fixed $h$, the squared second difference of $G_j$ integrated over $I$ is at most $h^4\int_{I+[-h,h]}(G_j'')^2$ by the triangle kernel and Cauchy–Schwarz. Pass first to a long-window stationary limit and then take $h\to0$ by Fatou. This proves $\int\omega^4\,d\sigma_j(\omega)\le C_1$ for every site. Pure endpoints at zero time are handled by splitting intervals and continuity, or by limiting from positive times.
