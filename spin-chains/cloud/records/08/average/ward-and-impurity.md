# What can be proved at late times for the XXX local quench

Use sites numbered from zero, exchange units, and field strength one unless indicated. At the field site let $c_o(t)=\langle S_o^+(t)\rangle$. Complex conjugating this convention makes no difference to any modulus below. The two uniform tilted product states in the paper have conserved energies $E=p=1/2,1/4$.

## A time-window theorem for the actual interacting dynamics

On a locally finite graph take nonnegative exchange strengths $J_e$, the spin-half singlet projector $h_{ij}=(I-P_{ij})/2$ on each edge, and a field $\lambda n_o$ of strength $\lambda>0$ at $o$. Assume the infinite-volume dynamics exists, as it does in the two geometries of the manuscript. A uniformly bounded-degree graph with uniformly bounded exchange suffices for the usual local dynamics. Consider a state with uniform-in-time exchange-energy budget $\sum_eJ_e\langle h_e\rangle_t\le E$, for example the finite-energy postquench states in the paper. For every finitely supported nonnegative $f$ with $f(o)=1$ and every starting time $s\ge0$,
$$
 \lambda\left|\frac1T\int_s^{s+T}c_o(t)\,dt\right|
 \le \frac{\sum_x f(x)}{T}
  +\sqrt{E\sum_{e=(i,j)}J_e\lvert f(i)-f(j)\rvert^2}.                 \tag{1}
$$

Choose a unit vector $v$ in the horizontal plane and $Q_f^v=\sum_i f_i S_i^v$. The Heisenberg derivative consists of the field torque $\pm\lambda S_o^{v_\perp}$ and a sum of bond currents $J_e(f_i-f_j)i[h_e,S_i^v]$, since $h_e$ commutes with $S_i^v+S_j^v$. The hermitian current $i[h_e,S_i^v]$ connects the singlet and triplet subspaces only and has norm $1/2$; $S_i^v$ maps the unit singlet to half a unit triplet. If $s_e=\langle h_e\rangle_t$, Cauchy–Schwarz on these subspaces (or a purification) gives
$$
 |\langle i[h_e,S_i^v]\rangle_t|\le\sqrt{s_e(1-s_e)}\le\sqrt{s_e}.
$$
Use Cauchy–Schwarz over edges. The change in the endpoint expectation of $Q_f^v$ is at most $\sum f$. Integrating the Heisenberg equation and maximizing over $v$ proves (1). The proof uses finite-support observables and applies directly in infinite volume or by finite-volume approximation. It is uniform in $s$.

On the half-line, $f_j=(1-j/L)_+$ gives the upper bound $(L+1)/(2T)+\sqrt{p/L}$. On the full line the corresponding upper bound is $L/T+\sqrt{2p/L}$. Choosing $L=\lceil T^{2/3}\rceil$ gives $O_p(T^{-1/3})$ in both cases. On a weighted network, (1) gives decay whenever the point has zero capacity to infinity, i.e. when the infimum of the displayed Dirichlet energy over such cutoffs is zero. Recurrence of the associated electrical network is the equivalent classical criterion (Lyons and Peres, *Probability on Trees and Networks*, ch. 2). This criterion also covers $\mathbb Z^2$; logarithmic radial cutoffs of radius $L$ have Dirichlet energy $O(1/\log L)$ and mass $O(L^2)$, yielding $O(1/\sqrt{\log T})$ on taking $L=T^{1/4}$. This is sufficient, and its sharpness for these quenches is open.

If $\bar\rho=T^{-1}\int_s^{s+T}\rho_o(t)dt$, one can control the asymmetry of this actual density matrix. For any qubit with modulus of off-diagonal element $c$,
$$
 0\le\Delta(\rho)\le h\left((1-\sqrt{1-4|c|^2})/2\right).
$$
To prove this, fix $z=|c|^2$ and use the entropy integral in the manuscript $C(y,z)=\int_0^z 2\operatorname{artanh}(R)/R\,dv$ with $R^2=(1-2y)^2+4v$. At fixed $z$, the integrand increases with $|1-2y|$. The most extreme physical diagonal is $y=(1-\sqrt{1-4z})/2$, for which the state is pure. Hence $\Delta(\bar\rho)=O_p(T^{-2/3}\log T)$ in either one-dimensional geometry, uniformly in the initial time. Any pointwise limiting density matrix at the field site must be diagonal. This argument does not bound $T^{-1}\int\Delta(\rho_o(t))dt$, pointwise $|c_o(t)|$, or the gap at any site other than $o$.

## An obstruction on precisely the postquench Hamiltonian

On the full line over the all-zero vacuum, the one-magnon operator is
$$
 (H_1u)_j=u_j-(u_{j-1}+u_{j+1})/2+\lambda\delta_{j0}u_0.
$$
For $\lambda=1$ put $r=1-\sqrt2$, $A^2=1/\sqrt2$. Direct substitution gives a normalized eigenmode $b_j=Ar^{|j|}$ with energy $E_b=1+\sqrt2$ above the band. In the coherent superposition of the vacuum and this mode with probabilities $1-a,a$, the local occupation and squared coherence are $a|b_j|^2$ and $a(1-a)|b_j|^2$. At each finite $j$, the asymmetry is strictly positive and independent of time, even though the coherence rotates and its time average vanishes. Taking $a=p/E_b$ gives the same conserved energy $p$ as either preparation in the paper. These states use different preparations.

For the half-line use instead the all-one vacuum, of total energy 1. A hole experiences an attractive end potential. The normalized hole eigenmode $b_j=(\sqrt8/3)3^{-j}$ has energy $1/3$: the boundary onsite term is $1/2$ and the interior onsite term is 2, with hopping $-1/2$. A coherent superposition with the all-one vacuum again gives a strictly positive, time-independent instantaneous asymmetry and a rotating local coherence. These examples preclude any argument from geometry and a bounded energy alone to pointwise restoration throughout the class of states.

## A sector of the uniform tilted preparation amenable to exact solution

Write the local initial vector as $(|0\rangle+\eta|1\rangle)/\sqrt{1+\eta^2}$; then $p=\eta^2/(1+\eta^2)$. In the following choose the local coherence operator $|0\rangle\langle1|$. For fixed time $t$, its derivative at $\eta=0$ is exactly
$$
 g_j(t)=1-i\lambda\int_0^t\langle j|e^{-isH_1}|0\rangle\,ds .
$$
Indeed, rotate each spin so its tilted preparation becomes the fixed vacuum. Exchange is rotation invariant, so the only Hamiltonian derivative is the bounded local operator $\lambda (|0\rangle\langle1|+|1\rangle\langle0|)_0$. Duhamel differentiation creates one magnon. The rotated local observable contributes the constant 1. The argument works in the infinite-volume representation of the all-zero vacuum. It establishes the derivative for each finite time, without interchanging the large-time and fixed-tilt limits.

For the manuscript's half-line field $\lambda=1$, the one-magnon endpoint is the half-cell Dirichlet boundary $u_{-1}=-u_0$. Evolving the initial constant profile by odd extension about $-1/2$ gives, for each fixed $j\ge0$,
$$
 g_j(t)=e^{-it}\left[J_0(t)+2\sum_{n=1}^j i^nJ_n(t)\right]=O_j(t^{-1/2}).
$$
Equivalently this solves the preceding forced equation for $g-1$. At the field it is exactly $e^{-it}J_0(t)$.

On the full line, for $\kappa>0$,
$$
 \langle j|(H_1+\kappa)^{-1}|0\rangle
 =\frac{(1+\kappa-\sqrt{\kappa(\kappa+2)})^{|j|}}{\lambda+\sqrt{\kappa(\kappa+2)}} .
$$
This follows from the free difference equation and the onsite matching condition. The limit at $\kappa\downarrow0$ is $1/\lambda$. The spectral measure from site 0 to site $j$ has an absolutely continuous density on $(0,2)$, of order $O_j(\sqrt E)$ at the lower edge, and the isolated atom of weight $b_jb_0$ at $E_b$. These assertions follow by Stieltjes inversion of the explicit square-root expression; the branch values are bounded at the upper edge as well. Thus its continuum part divided by $E$ is integrable. The resolvent limit cancels the time-independent 1 in $g_j$. Riemann–Lebesgue leaves, for the field strength one,
$$
 g_j(t)=(1-1/\sqrt2)(1-\sqrt2)^{|j|}e^{-i(1+\sqrt2)t}+o(1).
$$
The half-line and full-line linear responses of the same uniform preparation thus have genuinely different late-time behaviour. This calculation takes the tilt derivative first and does not establish the fixed-$p$ gap of either of the paper's two states.

There is also a controlled simultaneous limit. The bounded angle-dependent local field and the rotated one-site observable have uniformly bounded derivatives of orders one through three for $|\eta|\le1/2$. Iterated Duhamel differentiation gives the third derivative of the local expectation at most $C(1+|t|)^3$, independent of system volume and of the observation site. A global charge rotation through $\pi$ changes $\eta$ to its negative and flips the local coherence, so the Taylor series is odd. With the same convention as for $g_j$,
$$
 c_j(\eta,t)=\eta g_j(t)+O\big(|\eta|^3(1+|t|)^3\big).
$$
Consequently for fixed $j$, along any $t\to\infty$, $p\downarrow0$ with $pt^3\to0$, the scaled modulus $|c_j|/\sqrt p$ tends to zero on the half-line and to $(1-1/\sqrt2)|1-\sqrt2|^{|j|}$ on the full line. The allowed time interval grows without bound as the tilt decreases. This also does not establish the limit for fixed $p$.

The companion script `check.py` verifies the normalized particle/hole eigenvectors with double-precision residuals below $5\times10^{-16}$, compares the half-line response to a finite independent exponential at four sites and times, and records the decaying full-line remainder in `linear_response.csv`. The analytical derivations establish the infinite-system estimates.

### Consequence for entanglement asymmetry itself

Let $y_j$ be the physical occupation and $z_j=|c_j|^2$. At fixed $j$,
$$
 y_j(\eta,t)=\eta^2|g_j(t)|^2+O(\eta^4(1+|t|)^4).
$$
To verify the leading coefficient, write $y_j=\| (\langle1|U_\eta)_j \Psi_{\mathrm{rot}}(\eta,t)\|^2$, where the vector on the right lives on the other sites. At zero tilt the projected vector vanishes. Its first derivative is $g_j(t)$ times the remaining vacuum: the derivative of the local bra contributes one and the derivative of the evolved state lies in the one-magnon sector. The occupation is even by the global charge rotation. Four bounded local-field Duhamel derivatives give the stated remainder uniformly in $j$ and volume. Since $g_j(t)$ is bounded for fixed $j$, one has $y_j=O_j(p)$ whenever $pt^4=O(1)$.

For $y<1/2$, monotonicity of the integrand in the entropy identity gives the companion lower bound
$$
 z\frac{\ln((1-y)/y)}{1-2y}
 \le \Delta(y,z)\le h((1-\sqrt{1-4z})/2).
$$
Therefore for any fixed $j$ and every $t\to\infty,p\downarrow0$ satisfying $pt^4=O(1)$,
$$
 \frac{\Delta_j(t)}{p\ln(1/p)}\longrightarrow
 \begin{cases}
 0,&\text{half-line},\\
 (1-1/\sqrt2)^2|1-\sqrt2|^{2|j|},&\text{full line}.
 \end{cases}
$$
On the line, $z_j/p$ tends to the strictly positive constant on the right. Together with $y_j=O(p)$, the two entropy bounds squeeze to the same scaled limit. On the half-line, $z_j=o(p)$, and the upper bound is already $o(p\ln(1/p))$. In particular two full-line preparations $p_A=ap,p_B=bp$, $a>b>0$, have a positive asymmetry gap to leading order throughout this asymptotic window, with gap coefficient $(a-b)(1-1/\sqrt2)^2|1-\sqrt2|^{2|j|}$. At the half-line field $g_0=e^{-it}J_0(t)$ can have zeros, so a nonzero lower-order signed gap is not implied there. No conclusion about permanent ordering at any fixed density follows.
