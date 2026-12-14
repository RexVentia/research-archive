# A signed precursor on a linear time window and actual order exchanges for complementary uniform tilts

The half-line Hamiltonian and the two original inclinations are those of the main note. Write $C_{p,d}=S((\rho_{p,d})_{\rm diag})-S(\rho_{p,d})$, $h(p)=-p\log p-(1-p)\log(1-p)$, $G=C_{1/2,d}-C_{1/4,d}$ and $G_*=h(1/2)-h(1/4)$. All times below are dimensionless and positive. Define
\[
 B_d(t)=\frac{tJ_d(t)}{d+1},\qquad \phi_d(t)=\frac{(d-1)\pi}{2}-t .
\]
For some $\epsilon_0>0$ this scale is positive for $1\le t\le\epsilon_0d$. Uniformly on that full interval, for each fixed $0<p<1$,
\[
 C_{p,d}(t)=h(p)+2p(1-p)h'(p)B_d(t)\cos\phi_d(t)
                 +O_p\big(B_d(t)[t/d+e^{-c d}]\big).\tag{1}
\]
The implicit constants can be fixed before taking a smaller upper cone slope $\epsilon\le\epsilon_0$. In particular, for the actual original pair,
\[
 (G-G_*)/B_d=-(3\log3/8)\cos\phi_d+O(t/d+e^{-cd}).\tag{2}
\]
Choose $\epsilon>0$ small enough that the error at the phase maxima and minima is less than half the leading coefficient. Between 1 and $\epsilon d$ the sampled maxima/minima alternate every $\pi$. Thus **every sufficiently large individual $d$ has at least $\lfloor(\epsilon d-1)/\pi\rfloor-1$ sign-changing passages through its positive initial gap $G_*$ in this interval**. All its gaps themselves remain strictly positive over $0\le t\le\epsilon d$. This advances the earlier $\sqrt{\log d}$ passage count. It does not establish a zero of $G$ at a remote site.

**Actual sorting for a neighboring problem.** Fix any $0<p<1/2$, and compare the two *fixed spatially uniform pure product preparations* $p,1-p$ under precisely the same Hamiltonian. Their initial asymmetries coincide, and (1) gives
\[
 (C_{p,d}-C_{1-p,d})/B_d=4p(1-p)\log[(1-p)/p]\cos\phi_d+O_p(t/d+e^{-cd}).\tag{3}
\]
For all sufficiently large integers $d$ these actual asymmetries exchange their strict order at least $c_p d$ times before $t=\epsilon_p d$, for constants $c_p,\epsilon_p>0$. For example one can take $p=1/4$ and $1-p=3/4$. All states are at finite density and are unmodified product states. The tie at $t=0$ matters if a definition of the Mpemba effect requires initial strict order. The observed gaps are extremely small. The proof establishes no late-time limit for a fixed site.

## 1. Exact microscopic equation for the full-density local coherence

Use the real basis $a=(\sqrt{1-p},\sqrt p)$, $b=(-\sqrt p,\sqrt{1-p})$, and write $b_j=|a\rangle\langle b|_j$, $n_j=b_j^\dagger b_j$, $\alpha_j=\langle b_j\rangle$, $q_j=\langle n_j\rangle$. In this section $n_j$ counts defects relative to this tilt; the physical number at the field is $p +(1-2p)n_0+\sigma(b_0+b_0^\dagger)$, where $\sigma=\sqrt{p(1-p)}$. On an edge $jk$, direct multiplication gives
\[
 [b_j,h_{jk}]=(b_j-b_k)/2+n_j b_k-b_j n_k,
 \qquad h_{jk}=(I-\mathrm{SWAP}_{jk})/2 .
\]
Writing $L$ for the half-line reflecting discrete Laplacian, with nearest off-diagonals $-1/2$, diagonal 1 in the bulk and $1/2$ at the boundary, the exact many-body equation is
\[
 i\dot\alpha=L\alpha+\delta_0 D(s)+\sum_{a\ge0}(\delta_a-\delta_{a+1}) W_a(s),\quad
 D=\sigma(1-2q_0)+(1-2p)\alpha_0,\quad W_a=\langle n_a b_{a+1}-b_a n_{a+1}\rangle.\tag{4}
\]
$\alpha(0)=0$. Two applications of Cauchy–Schwarz give $|W_a|\le2\sqrt{q_aq_{a+1}}$; for example use the vectors $n_a\Psi$ and $b_{a+1}\Psi$. This estimate keeps all interacting sectors. The real-time truncated-chain telescoping estimate, proved by Duhamel, gives
\[
 \sqrt{q_a(s)}\le e^s s^{a+1}/(a+1)!,\quad
 |W_a(s)|\le C e^{2s}(2s)^{2a+3}/(2a+3)!.\tag{5}
\]
Indeed truncate at $a$ sites (empty chain when $a=0$), which leaves site $a$ exactly in its vacuum. To prove the telescoping estimate, denote the difference between $n$- and $(n-1)$-site evolutions of the vacuum by $u_n$. The new bond has norm one and annihilates the $(n-2)$-site approximant, so $u_n(s)\le\int_0^s u_{n-1}(v)dv$ for $n\ge2$; $u_1(s)\le s$ by the bounded field. Then sum from $a+1$ to infinity. Also $D(s)=\sigma+O_p(s)$ uniformly for all $s\ge0$ (near zero by the equations and elsewhere by boundedness); more precisely $D(s)=\sigma-i(1-2p)\sigma s+O_p(s^2)$. The latter statement holds globally after increasing the constant. The reflection kernel is
\[
 U_{d,j}(u)=e^{-iu}[i^{d-j}J_{d-j}(u)+i^{d+j+1}J_{d+j+1}(u)] .\tag{6}
\]
Variation of constants in (4) is rigorously valid by (5) on every compact time interval; alternatively exhaust by open finite chains.

## 2. Uniform relative bounds for $1\le t\le \epsilon_0d$

Let $F_m(u)=m!(2/u)^m J_m(u)$, $F_m(0)=1$. For $m\ge d/2-2$ and $0\le u\le\epsilon_0d$ one has $0<F_m\le1$, $-(\log F_m)'=J_{m+1}/J_m\le C u/d$, and $F_m\le F_{m+1}$. For completeness the quotient $Y_m=J_{m+1}/J_m$ satisfies $Y'_m=1-(2m+1)Y_m/u+Y_m^2$, and its initial slope is $1/(2m+2)$. The barriers $0$ and $u/m$ hold for $u\le m/2$, so the quotient remains finite and positive; a first-contact comparison of consecutive Riccati solutions gives $Y_{m+1}\le Y_m$. Integration gives the claimed bounds, in particular $F_d(t)\ge e^{-Ct^2/d}$. For any $m\ge0$, $|F_m|\le1$ also follows from the Poisson integral. In estimates below fixed numerical constants are independent of the eventually chosen $\epsilon_0$ provided $\epsilon_0$ is small enough. Notice $B_d(t)=F_d(t)t^{d+1}/[2^d(d+1)!]$.

The $a=0$-site driving term in the Duhamel formula has a direct $J_d$ part. Factoring $-i\sigma i^d e^{-it}B_d(t)$ leaves the average of $e^{is}F_d(t-s)D(s)/[F_d(t)\sigma]$ with normalized weight $(d+1)(1-s/t)^d/t$ on $[0,t]$. It equals $1+O_p(t/d)$: the change in $D$ and in $e^{is}$ is $O_p(s)$, $1\le F_d(t-s)/F_d(t)\le e^{Cts/d}$ and this weight has first tilted moment $O(t/d)$. The reflected term has additional factor $J_{d+1}/J_d\le Ct/d$. Hence the boundary drive gives the claimed main amplitude with relative error $O_p(t/d)$.

For $0\le a\le d/2$, take $m=2a+3,n=d-a-1$. Both of $U_{d,a}$ and $U_{d,a+1}$ are bounded by
\[
 C F_d(t)e^{Cts/d}(u/2)^n/n!,\qquad u=t-s.
\]
For the direct term this uses $F_n(u)\le F_d(u)$, and for all its higher-order neighbors the ratios $Y_k(u)\le C t/d<1$; thus the mirror sum is also bounded by a constant multiple. Using (5), integrate the beta weight $s^m(t-s)^n$ and divide by $B_d(t)$. Each $a$ costs at most $C(Kt/d)^{a+2}$ for an absolute $K$. Indeed the bare factorial ratio is $(d+1)!/(d+a+3)!$, the extra power of $t$ is $a+2$, and the powers of two and constants grow only geometrically in $a$. The additional factor $e^{(2+Ct/d)s}$ is harmless: under the normalized beta law $v=s/t\sim\operatorname{Beta}(m+1,n+1)$,
\[
 \mathbb E e^{btv}\le(1-bt/(m+n+2))^{-(m+1)}
\]
by expansion in nonnegative powers, and $m+n+2\ge d$. Its geometric cost in $a$ can be absorbed into $K$. The small-$a$ total is consequently $O((t/d)^2)$.

For $d/2<a<d$, use the same beta estimate, $|F_k|\le1$ and $(u/2)^{n+r}/(n+r)!\le e^{t/2}(u/2)^n/n!$ to control the mirror terms. The sum relative to $B_d$ is at most $C e^{Ct+Ct^2/d}\sum_{a>d/2}(Kt/d)^{a+2}$, exponentially small in $d$ for a fixed sufficiently small $\epsilon_0$ (and bounded by $Ce^{-cd}(t/d)^2$ after dropping two powers). For $a\ge d$ use $|U|\le1$ and integrate (5). Stirling bounds make the relative tail at most $\exp[-d\log(d/t)+C(d+t+t^2/d)]$ times a fixed polynomial in $d$. Reducing $\epsilon_0$ again makes this exponentially small. This proves
\[
 \alpha_d=-i\sigma i^d e^{-it}B_d(t)[1+O_p(t/d+e^{-cd})].\tag{7}
\]
The physical occupation is $y=p+(1-2p)q_d+2\sigma\operatorname{Re}\alpha_d$. The single-spin entropy satisfies $S(\rho)\le h(q_d)$, by dephasing in the tilted basis. From (5), Stirling, and $F_d(t)\ge e^{-Ct^2/d}$, one has $q_d + h(q_d)=O(B_d(t)e^{-cd})$ on this sector (use $1\le t\le\epsilon_0d$; the logarithmic factor is at most polynomial in $d$ using the upper bound and monotonicity of $h$). Also $B_d(t)\le e^{-cd}$. Taylor expansion of $h(y)$ on a fixed compact subinterval of $(0,1)$ proves (1). Original-gap positivity for $1\le t\le\epsilon d$ now follows directly. For $0\le t\le1$, (5) with $t\le1$ and continuity gives $G\to G_*$ uniformly.

## 3. The phase when its leading real projection vanishes

For a fixed $t>0$, put $A_d=t^{d+1}/[2^d(d+1)!]$. Expanding the direct boundary term one order further gives
\[
 \frac{\alpha_d}{-i\sigma i^d e^{-it} A_d}
 =1+\frac{-t^2/4+i(1/2+2p)t}{d}+O_{p,t}(d^{-2}).\tag{8}
\]
The four pieces of the coefficient are $-t^2/4$ from the series for $F_d$, $it$ from $e^{is}$, $it/2$ from the Neumann image at order $d+1$, and $-i(1-2p)t$ from $D'(0)$. The normalized beta weight has $\mathbb E s=t/(d+2)$ and $\mathbb E s^2=O_t(d^{-2})$. All terms from $W_a$ begin at relative $d^{-2}$ as established above; the same estimates hold for fixed $0<t<1$. For example the normalized original gap is
\[
 \frac{G-G_*}{-(3\log3/8)A_d}
 =\cos\phi_d-[(t^2/4)\cos\phi_d+t\sin\phi_d]/d+O_t(d^{-2}).
\]
Thus at the previously unresolved times $t\in(\pi/2)\mathbb Z_{>0}$ the first correction even fixes the eventual sign on the two canceled residue classes. For the complementary pair a corresponding expansion follows by averaging the two phase coefficients, giving $3it/2$ in (8).

The beta-kernel and nearest-neighbor Riccati estimates are also used in the prior proof for the **logarithm of the entanglement entropy**. Here they apply to a different observable, a closed equation with a nonlinear current tail, and a sharp phase that alternates for a linear number of time samples. Previous fixed-time signed-gap estimates and their $\sqrt{\log d}$ extension are in `old-cert/challenge-exact/precursor.md`.
