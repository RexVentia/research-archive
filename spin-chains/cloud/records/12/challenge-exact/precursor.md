# The real-time response at every distance in the original tilted-state field quench

We keep the original two tilted product preparations and the actual field strength: $p_A=1/2$, $p_B=1/4$, $K=n_0+\sum_j(I-P_{j,j+1})/2$. Distances $d\ge1$ are counted in bonds from the field. On the full line either side is equivalent by reflection. Set $G_d(t)=\Delta_{1/2,d}(t)-\Delta_{1/4,d}(t)$, $G_*=\log 2-h(1/4)$, $v=p_B(1-p_B)=3/16$. Define $e_0=1$ for the half-line and $e_0=3/2$ for the full line.

There is a single $t_0>0$, independent of the site, such that for every $0<t<t_0$ and every $d\ge1$,
$$
 G_d(t)-G_*<0 \quad(d=1,2\bmod4),\qquad
 G_d(t)-G_*>0 \quad(d=3,0\bmod4).
$$
The signed leading responses are
$$
\begin{aligned}
 d=2k+1:\quad G_d(t)-G_* &=
    -2v\log3\,(-1)^k\,\frac{2^{-d}t^{d+1}}{(d+1)!}\,[1+o(1)],\\
 d=2k\ge2:\quad G_d(t)-G_* &=
    -2v\log3\,(-1)^{k+1}(d+e_0)\,
      \frac{2^{-d}t^{d+2}}{(d+2)!}\,[1+o(1)] .
\end{aligned}
$$
The relative $o(1)$ terms vanish uniformly in the distance as $t\downarrow0$. This is the first change of the gap away from its initially positive value; even sites whose gap initially decreases need not develop negative instantaneous gap. The same uniformly small time can be chosen so that *all* the gaps remain positive.

## Shortest and one-extra-step amplitudes

Use the real basis $a=(\sqrt{1-p},\sqrt p)$ and $b=(-\sqrt p,\sqrt{1-p})$ at each site. A configuration is the finite set of sites in state $b$. Shifting the Hamiltonian by $pI$, let $H'=K-pI$ and $\sigma=\sqrt{p(1-p)}$. Its field matrix is $\left(\begin{smallmatrix}0&\sigma\\\sigma&1-2p\end{smallmatrix}\right)$. The exchange acts as a legal hop with off-diagonal entry $-1/2$ and diagonal entry half the number of unlike neighboring spins. The first action on the vacuum creates one defect, at the origin, with amplitude $\sigma$.

A defect at $d$ requires $d$ further rightward moves. At total degree $d+1$, the unique final configuration containing $d$ is the single defect $\{d\}$ and the unique path steps directly outward. At total degree $d+2$, every path ending in $\{d\}$ has exactly one extra diagonal action: a leftward hop would require another rightward hop and a change in defect number would require a second one. The diagonal weights along the outward path are $e_0(p)$ at the origin and one at each of $1,\ldots,d$. Here $e_0(p)=3/2-2p$ for the half-line and $2-2p$ for the full line (well before any artificial far boundary). Thus the single-defect amplitude through this order is
$$
 a_{\{d\}}(t)=\sigma(-1/2)^d
 \left[\frac{(-it)^{d+1}}{(d+1)!}
 +(d+e_0(p))\frac{(-it)^{d+2}}{(d+2)!}\right]+\cdots .
$$

## Uniform remainders over the infinite chain

Write $R$ for the largest occupied nonnegative coordinate, taking $R=0$ if there is none. The part $T$ of $H'$ that increases $R$ sends a basis configuration to at most one other with entry $-1/2$, and distinct origins have distinct destinations. Hence $\|T\|\le1/2$ and $T$ preserves the number of defects. All other terms $H'-T$ preserve or decrease $R$. On the subspace with at most $k+1$ defects the exchange norm is at most $2(k+1)$ by its row and column sums within each charge sector. The shifted field has norm at most one and changes the defect number by at most one. Thus $H'$ and $H'-T$ acting on this subspace both have norm bounded by $2k+4$ into the unrestricted space.

From the state $\{0\}$, any contributing word of length $d+k$ reaching $R\ge d$ must contain at least $d$ copies of $T$ in the expansion into $T$ and $H'-T$. Group words by the positions of the *first* $d$ copies of $T$. Until the last of these positions, intervening factors are $H'-T$; all factors after it can be summed back into $H'$. There are at most $\binom{d+k}{k}$ groups and only $k$ nondesignated factors. Therefore at no stage can the defect number exceed $k+1$ in any group. For the norm of the coefficient projected on $R\ge d$,
$$
 \big\|\boldsymbol{1}_{R\ge d}(H')^{d+k}|\{0\}\rangle\big\|
 \le \binom{d+k}{k}2^{-d}(2k+4)^k .
$$
The same bound applies after projecting on configurations containing $d$. The bound is uniform in finite volumes; for a fixed degree the computed coefficients stabilize when the endpoints are outside its support. The series is justified for a common neighborhood of zero: even without a projection the norm of $(H')^m$ on the initial vacuum is bounded by the product of the successive bounds $2j+4$, so the vacuum is an analytic vector there. Define $A_d=\sigma 2^{-d}t^{d+1}/(d+1)!$. Dividing the coefficient bound with its actual factorial by $A_d$ leaves at most $(2k+4)^k|t|^k/k!$. For $k\ge1$ this is at most $(6e|t|)^k$. The sum starting at $k=r$ is uniformly $O(t^r)$ for small positive $t$.

Let $c_d$ and $q_d$ be the rotated-basis coherence and defect probability, taking the sign convention $c_d=\sum_E\overline{a_E}a_{E\cup\{d\}}$ with $d\notin E$. The vacuum amplitude is $1+O(t^2)$ and the total norm of states with nonempty environment is at most $O(t)$. In the amplitudes containing $d$, the only minimal-degree state is $\{d\}$; the norm of terms that in addition have a nonempty environment is $O(A_dt)$. Cauchy–Schwarz now gives $c_d=a_{\{d\}}+O(A_dt^2)$ and $q_d=O(A_d^2)$ uniformly in $d$.

The physical occupation is $p_d=p+(1-2p)q_d+2\sigma\operatorname{Re}c_d$. The local entropy is $O(A_d^2[1+|\log A_d|])$ since the smaller qubit eigenvalue is at most its probability $q_d$ in the orthogonal initial state. Expanding its diagonal entropy at $p$ therefore gives $\Delta_{p,d}=h(p)+h'(p)(p_d-p)+O(A_d^2[1+|\log A_d|])$ uniformly. For $p_A=1/2$ the linear coefficient vanishes. For $p_B=1/4$ it is $\log3$. In even distances the amplitude's minimal-degree term is imaginary and its next real term has modulus $A_d t(d+e_0)/(d+2)$, with the last factor uniformly bounded away from zero. In odd distances the minimal-degree term is already real. Finally $A_d[1+|\log A_d|]/t=o(1)$ uniformly for $d\ge1$ as $t\downarrow0$: $A_d\le C t^2$ and $x[1+|\log x|]$ is increasing near zero, with fixed $p_A,p_B$. These estimates prove both uniform leading formulas and the four-site sign rule.

## Entanglement and generic times

For each individual $d\ge1$ the local state immediately becomes mixed. For the Schmidt split between site $d$ and the outside, the leading minor uses the vacuum and the outside configuration with one defect at zero. The coefficient of $a_{\{0,d\}}$ at order $d+2$ is $d\,\sigma^2(-1/2)^d(-i)^{d+2}/(d+2)!$: the second field creation may follow any of the $d$ outward hops. The product $a_{\{0\}}a_{\{d\}}$ has the same phase and coefficient multiplied by $d+2$ rather than $d$. Thus
$$
 a_\varnothing a_{\{0,d\}}-a_{\{0\}}a_{\{d\}}
 = -2\sigma^2(-1/2)^d\frac{(-it)^{d+2}}{(d+2)!}+O_d(t^{d+3}) .
$$
All other minors have higher order: at order $d+2$ the only two-defect configuration containing $d$ is $\{0,d\}$, and the only one-defect outside amplitude of order one is $\{0\}$. In Hilbert-space norm the same reasoning bounds the tail of other minors. Hence the leading qubit determinant is $4\sigma^4\,4^{-d}t^{2d+4}/[(d+2)!]^2$. For finite-range bounded spin interactions each local observable has real-analytic expectations on the real axis: repeated nested commutators from any one-site operator grow at most as $C^n n!$ by support growth, and real-time evolution preserves operator norm. The determinant is a polynomial of local matrix entries. Its nonzero initial expansion shows its real zeros form a discrete set for each individual site. A countable union over distances shows that outside a set of times of measure zero every site is simultaneously entangled with its complement. This says nothing about a lower bound uniform in distance on the amount of entanglement.

## A stronger limit at every fixed positive real time

Write $\mathcal A_d(p,t)=\sigma(-1/2)^d(-it)^{d+1}/(d+1)!$. Let $\chi_d(t)$ be the part of the evolved vector with a defect at $d$, viewed as an environment vector by deleting that defect and embedding the remaining configurations in the same tilted Fock space. The limit
$$
 \left\|\frac{\chi_d(t)}{\mathcal A_d(p,t)}-e^{-it}\Psi_p(t)\right\|\longrightarrow0
 \qquad(d\to\infty),\qquad \Psi_p(t)=e^{-itH'}\Omega_p
$$
holds uniformly for $t$ in each fixed compact interval, interpreting division at zero by analytic continuation. Therefore
$$
 c_d(t)=\mathcal A_d(p,t)[e^{-it}+o(1)],\qquad q_d(t)=|\mathcal A_d(p,t)|^2[1+o(1)] .
$$
The environment-vector calculation keeps the full interacting many-spin dynamics near the perturbation. Its phase cancels in the normalized overlap defining the local coherence.

To prove the compact-time statements, give each finite defect configuration the nonnegative cost
$$Q(C)=|C|+\sum_{j\in C}|j|-R(C).$$
A rightmost outward hop $T$ leaves it unchanged. Every other single action can increase $Q$ by at most one; an inward rightmost hop also leaves it unchanged. This holds on both lattices. Starting from $\{0\}$, any sequence with $d$ designated $T$ factors and $k$ additional factors has $Q\le k+1$. If $R>0$, omit the rightmost defect and sum $|j|$ over the remaining distinct sites. The smallest such sum on $\mathbb Z$ for $m$ sites is $\lfloor m^2/4\rfloor$. If $R=0$ no subtraction is needed in $Q$. Thus the defect number along all the designated paths is at most $C_0\sqrt{k+1}$. The norm of each nondesignated factor is bounded by $C_1\sqrt{k+1}$, uniformly in the rightmost position and volume. This replaces the earlier analytic majorant by
$$
 \sum_{k\ge0}\frac{(C_1\sqrt{k+1})^k T^k}{k!}<\infty \qquad(T<\infty).
$$
For the full initial vector itself, the grade $|C|+\sum|j|$ grows by at most one on each action, implying the same square-root control of defect number and an entire Taylor expansion for this particular vector.

Fix $k$. In expanding $(H')^{d+k}|\{0\}\rangle$, group words by their *total* number $j$ of $T$ factors, leaving $H'-T$ unexpanded. No word with $j<d$ can end with $d$ occupied. For $j>d$ the number of groups is $O_k(d^{k-1})$, and the norm of each is at most $2^{-d}C_k$. The groups with exactly $d$ rightmost outward hops have count $\binom{d+k}{k}$. Projecting these words on a final defect at $d$ discards every term with a rightmost inward hop, so their remaining $k$ factors may be taken to preserve $R$. There is then exactly one extra-operation count for each $R=0,\ldots,d$, with total $k$. Only $O_k(d^{k-1})$ of these words place even one of the $k$ extra operations before the most advanced defect has passed $2k+2$. This follows by fixing one of finitely many such $R$ values and distributing the remaining $k-1$ factors across $d+1$ places.

In every remaining word the front defect first travels alone and is subsequently always separated by at least two bonds from its environment. The other defects remain within $k$ sites of the origin, since at most $k$ nondesignated moves are available and such defects can only be born at the origin. At fixed $R$ the isolated front contributes exactly one from its two adjacent diagonal exchange terms. Its left or right hops would change $R$ and so cannot occur during an $R$-preserving step. Every $R$-preserving operation therefore acts exactly as $I+H'$ on the environment. Each designated hop moves only the isolated front and gives $-1/2$. After deleting $d$, every such word equals $(-1/2)^d(I+H')^k|\varnothing\rangle$. Hence the projected order-$d+k$ vector, divided by $(-1/2)^d\binom{d+k}{k}$, tends in norm to $(I+H')^k|\varnothing\rangle$ with error $O_k(1/d)$. The case $k=0$ is exact. Its coefficient in the evolution after the initial field creation, relative to $\mathcal A_d$, is $(-it)^k(d+1)/[k!(d+k+1)]$. Dominated convergence with the compact-time majorant sums the limit to $e^{-it(I+H')}\Omega_p$. The state component with no defect at $d$ approaches $\Psi_p(t)$ in norm because the part with such a defect has vanishing norm; this proves the coherence formula.

In particular, with $p_B=1/4$ and $m_d(t)=2^{-d}t^{d+1}/(d+1)!$,
$$
 \frac{G_d(t)-G_*}{m_d(t)}
 =-2p_B(1-p_B)\log3\,
 \operatorname{Re}\big[(-1)^d(-i)^{d+1}e^{-it}\big]+o(1) .
$$
This is an absolute asymptotic for the *scaled* response. At times where the displayed real part vanishes for a given residue class it does not give the sign on that class. At every fixed $t>0$ at least one opposite pair of the four residue classes has nonzero leading response with opposite signs. Thus, however distant the observation region, one can find sites where the original gap has increased and others where it has decreased, at that very time. The underlying gap itself still tends to its positive initial value with a factorially small correction. For any finite sequence of observation times separated by $\pi$, generic choice of the first time and an appropriate fixed residue class give alternating deviations at all sufficiently distant sites in that class. This counts crossings of the original **level** $G_*$, not crossings of zero.

## Quantitative remainder and a slowly growing observation time

The proof gives absolute constants $C$ (which can be enlarged between bounds) such that the environment-vector remainder above is at most $C\exp(Ct^2)/(d+1)$. For $k\le d$, the fraction of words with exactly $d$ designated right hops and a nondesignated step in the first $2k+3$ positions of the front is at most $(2k+3)k/(d+k)$ by a union bound over these levels. Indeed requiring one of the $k$ extra steps at a specified level leaves $\binom{d+k-1}{k-1}$ placements. For the terms with $d+r$ rightward hops the normalized count is at most $(k/(d+1))^r$. Their operator norm divided by $2^{-d}$ is at most $2^{-r}M_k^{k-r}$ with $M_k=C\sqrt{k+1}\ge1$. Summing $r\ge1$ costs at most $C k M_k^k/(d+1)$. The factor $(d+1)/(d+k+1)$ differs from one by at most $k/(d+1)$. When $k>d$ the previous bound on the *total* normalized coefficient via first-$d$ grouping suffices, since then $(k+1)^2/(d+1)\ge1$. This bounds the difference at order $k$, after the time factorial, by $C(k+1)^2M_k^k/[(d+1)k!]$. Using $(\sqrt{k+1})^k\le C^k\sqrt{k!}$ and Cauchy–Schwarz on $\sum z^k/\sqrt{k!}$ bounds the sum by $C\exp(Ct^2)/(d+1)$.

In particular for sufficiently small fixed $\gamma>0$ this error tends uniformly to zero on $0\le t\le \gamma\sqrt{\log d}$. Throughout that growing interval, $m_d(t)$ tends uniformly to zero faster than any inverse power of $d$ by the factorial; the local entropy correction divided by $m_d(t)$ also vanishes uniformly. The signed-gap formula remains valid for this joint limit. Pick successive times at which $\operatorname{Re}[(-1)^d(-i)^{d+1}e^{-it}]$ is $+1,-1,+1,\ldots$. They are $\pi$ apart, with a positive first time at most $2\pi$. The gap lies on opposite sides of $G_*$ at each successive pair, so every sufficiently distant individual site has at least $c\sqrt{\log d}$ distinct sign-changing passages through $G_*$ by time $\gamma\sqrt{\log d}$, for a constant $c>0$. All gaps in this time window remain positive. The detection amplitude is factorially suppressed; this statement cannot be used to claim experimental accessibility or any QME crossing in that window.

For a numerical check of the fixed-time envelope, run check_fixed_time.py. It accumulates the amplitudes of paths up to 20 extra operations after the minimal outward motion, dividing by the leading factorial before taking the overlap. The comparison uses an independent sparse exponential of the source environment. For $p=0.25,t=1$, doubling $d$ from 24 to 48, 96 and 192 reduces the absolute discrepancy in $c_d/\mathcal A_d$ from 0.03967 to 0.02063, 0.01052 and 0.00531. These are numerical checks, with the order-16 vs order-20 difference recorded in fixed_time.csv.
