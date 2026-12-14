# A single fixed charge and the boundary torque

Number the sites of a finite open chain from 0 through $N-1$. Write $s_j^-=|0\rangle\langle1|_j$, $S^-=\sum_j s_j^-$, $h_j=(I-P_{j,j+1})/2$, $K=n_0+\sum_jh_j$, and $\tau_t(X)=e^{itK}Xe^{-itK}$. The normalized Dicke vector with exactly $k$ excitations is $D_k$. All norms on vectors and operators are Hilbert space and operator norms, respectively. The calculations below are independent of the finite-time trajectory archive.

## Exact collective reference

Set $b_k=\sqrt{k(N-k+1)}$, with $1\le k\le N$. A neutral equal-time observable in a single sector gives the row

\[
 C_{k,d}(t)=b_k^{-1}\sum_{l=0}^{N-1}\langle D_k,\tau_t(s_d^+s_l^-)D_k\rangle .
\]

The exchange terms commute with $S^-$, so $[K,S^-]=-s_0^-$. Since $S^-D_k=b_k D_{k-1}$,

\[
 C_{k,d}(t)-\langle D_k,\tau_t(s_d^+)D_{k-1}\rangle
 =\frac{-i}{b_k}\int_0^t\langle D_k,\tau_t(s_d^+)\tau_u(s_0^-)D_k\rangle\,du .       \tag{1}
\]

The error is at most $|t|/b_k$ at all times and sites. The full row includes $l=d$. This summand is the ordinary occupation. The adjacent-sector amplitude carries raising charge one, whereas each term within the row commutes with total charge. In the finite-volume comparison to a tilted product, one uses the adjacent transition $k-1\to k$. For $k=Np$, both sector fractions differ from $p$ by at most $1/N$, so the existing hypergeometric-to-binomial argument applies without change to its constants. The finite-volume/localization error in that comparison is separate from (1).

## Uniform vector estimate

For a normalized vector $\psi$ with $\langle K\rangle_\psi\le E$, any real $s$, any $T\ge0$, and $1\le L<N$, one has

\[
 \left\|\int_s^{s+T}\tau_u(s_0^-)\psi\,du\right\|
 \le \min\left(T,\ L+1+T\left[\frac1{\sqrt2 L}+\sqrt{\frac{2E}{L}}\right]\right).             \tag{2}
\]

Choose $f_j=(1-j/L)_+$, $F=\sum_jf_j s_j^-$, $g_j=f_j-f_{j+1}$. Then $\|F\|\le(L+1)/2$, $\|g\|_2=L^{-1/2}$, and

\[
 [K,F]=-s_0^-+\sum_j g_jJ_j,\qquad J_j=[h_j,s_j^-].
\]

The bond identity \(J_j=(s_j^--s_{j+1}^-)(I-2h_j)/2\) follows by moving the spin lowering through the swap. Since the taper has \(g_j=1/L\) on \(0\le j<L\), the first contribution telescopes. Thus
\[
 \sum_jg_j J_j=\frac{s_0^--s_L^-}{2L}
       -\frac1L\sum_{j<L}(s_j^--s_{j+1}^-)h_j .
\]
For distinct spins \(\|s_i^--s_j^-\|=\sqrt2\), as follows on the two-spin space. On any normalized vector \(v\) of energy at most \(E\), the triangle and Cauchy inequalities bound the second term in norm by \(\sqrt{2E/L}\), since \(\sum_j\|h_jv\|^2\le E\). Integrate the exact Heisenberg equation for \(\tau_u(F)\psi\). All evolved vectors have the same energy. The other bound in the minimum in (2) follows from \(\|s_0^-\|=1\).

In (1) take $E=k/N$. For $L\asymp1+|t|^{2/3}<N$, the error is $O_E((1+|t|^{2/3})/b_k)$. In particular a fixed-fraction Dicke sector retains an accurate collective phase reference on time scales $t=o(N^{3/2})$. This assertion concerns the reference relative to the adjacent-sector amplitude in the same volume. The existing finite-volume comparison with the infinite chain requires independent control. On the infinite chain (2) also implies the positive two-time correlation bound

\[
 0\le \frac1{T^2}\int_s^{s+T}\!\int_s^{s+T}
   \langle \tau_v(s_0^+)\tau_u(s_0^-)\rangle\,du\,dv
 =\left\|T^{-1}\int_s^{s+T}\tau_u(s_0^-)\psi\,du\right\|^2
 =O_E(T^{-2/3}).
\]

The constants are independent of the starting time. For the two original quench states the uniform finite-volume estimate passes to the half-line at fixed $s,T,L$ by local convergence and bounded convergence in the time integral. The estimate controls a time-integrated transverse operator in vector norm. An average of instantaneous squared one-point coherences has different time arguments and is not bounded by this argument.

## A spectral interval of nearly equal energies

Let $I\subset[0,E]$ be an interval of width $w>0$, and write $P=\mathbf{1}_I(K)$. For every $1\le L<N$,

\[
 \|P s_0^-P\|\le (L+1)w/2+\sqrt{2E/L}.                         \tag{3}
\]

Indeed, in the current between any unit vectors $u,v\in\mathrm{Ran}P$, decompose $J_j=h_j s_j^-(1-h_j)-(1-h_j)s_j^-h_j$. Each term has operator norm $1/\sqrt2$, by its action on the two-spin singlet and triplets. Move the left $h_j$ to $u$ in the first term and apply the right $h_j$ to $v$ in the second. The two contributions are bounded in sum by $\sqrt{2E}\,\|g\|_2$. The compressed commutator $P[K,F]P$ has norm at most $w\|F\|$ by subtracting the midpoint of $I$ from $K$ on both sides. This proves (3). In the half-line finite-energy representation, the same identity for the finite-support $F$ holds as a quadratic-form identity on the spectral subspace and permits any $L\ge1$. Taking $L=\lceil(2E/w^2)^{1/3}\rceil$ yields $\|P s_0^-P\|\le\tfrac32 (2Ew)^{1/3}+w$. At the spectral bottom $I=[0,w]$, this is $O(w^{2/3})$. In finite volume every exact equal-energy matrix element of the boundary lowering operator vanishes even in a degenerate eigenspace, by the global commutator. These results control a local boundary operator. They do not by themselves order the two fixed-tilt entropies at late times.

## A sharp boundary estimate at the bottom of the spectrum

For every site \(d\), the exact local quadratic-form inequality
\[
       n_d\ \le\ (2d+1)\left(n_0+\sum_{j<d}h_j\right)
          \ \le\ (2d+1)K                                               \tag{4}
\]
holds even with the finite sum on the right. To prove it, write \(y_j=\langle n_j\rangle\) and \(e_j=\langle h_j\rangle\) in a normalized vector. At sites \(j,j+1\), let \(u,v,w\) be the environment amplitudes for patterns \(10,01,11\). Then
\[
 |\sqrt{y_j}-\sqrt{y_{j+1}}|
 =\big|\,\|(u,w)\|-\|(v,w)\|\,\big|\le\|u-v\|=\sqrt{2e_j}.
\]
Telescoping from the field gives \(\sqrt{y_d}\le\sqrt{y_0}+\sum_{j<d}\sqrt{2e_j}\). Apply Cauchy to all \(d+1\) terms at once to obtain (4). The factor \(2d+1\) is best possible for every \(d\) and every finite length \(N>d\). A one-magnon vector with position amplitudes \(u_l=2\min(l,d)+1\) has numerator \(|u_d|^2=(2d+1)^2\) and unnormalized energy \(1+2d\). In the vacuum representation of the half-line, taper the constant tail to zero over \(M\) bonds and send \(M\) to infinity to approach the same ratio.

The spectral interval \(I\subset[0,E]\) now gives \(\|s_j^-P\|=\|n_jP\|\le\sqrt{(2j+1)E}\). In the compressed commutator use \(P[K,F]P=[(K-{\rm mid}(I))P,PFP]\). With the same weak-current estimate as (3),
\[
 \boxed{\quad\|P s_0^-P\|\ \le\
 \sqrt{E}\left[w\sum_{j=0}^{L-1}(1-j/L)\sqrt{2j+1}
                    +\sqrt{2/L}\right].\quad}                        \tag{5}
\]
This holds for any \(1\le L<N\) and for all \(L\ge1\) on the half-line. Take \(0<w\le1\), \(L=\lceil w^{-1/2}\rceil\). Since \(w^{-1/2}\le L\le 2w^{-1/2}\), bound the sum by \(L\sqrt{2L}\). This yields the explicit half-line estimate \(\|P s_0^-P\|\le(4+\sqrt2)\sqrt{E}\,w^{1/4}\). The sharper finite-\(L\) expression (5) remains available. In particular \(I=[0,w]\) gives exponent \(3/4\).

That exponent cannot be raised in a bound uniform over physical half-line charge sectors. In the vacuum and one-magnon sectors the restriction of \(s_0^-\) between bands \([0,w]\) is the row from the one-magnon spectral band to the vacuum, which has energy zero. The one-magnon hopping is \(-1/2\), its dispersion is \(1-\cos k\), and the field gives a left virtual value \(u_{-1}=-u_0\). Its delta-normalized modes on \(0<k<\pi\) are \(\sqrt{2/\pi}\sin((j+1/2)k)\), by the elementary half-integer sine transform. Thus for \(0<w<2\) this row has exact squared norm
\[
 \frac{2}{\pi}\int_0^{k_w}\sin^2(k/2)\,dk
 =\frac{k_w-\sin k_w}{\pi}
 \sim\frac{\sqrt2}{3\pi}w^{3/2},\qquad k_w=\arccos(1-w).
\]
The same operator-norm lower bound holds in the Hilbert space of each of the two original tilted product representations. The following transfer identifies its scope precisely. Let \(U_R\) be a unitary from the vacuum incomplete infinite tensor product to the one based on \(\Omega_p\). Use the identity rotation through site \(R\), interpolate the one-site spin angle to its final tilt in \(R\) equal steps, and use the full tilt after site \(2R\). The mapped vacuum agrees with \(\Omega_p\) outside a finite interval, so this defines the desired unitary between Hilbert spaces. Under this identification \(s_0^-\) stays the same.

On each fixed finite linear combination of vacuum-basis configurations, \(U_R^*K_pU_R-K_0\) acts only on the distant interpolation for large \(R\). Beyond the support of that linear combination the spins form an independent product. The \(R\) nonzero singlet probabilities on the interpolation are \(e_j=O(R^{-2})\). The squared norm of their sum acting on the product is at most \(3\sum_j e_j+(\sum_j e_j)^2=O(R^{-1})\). Indeed, identical bonds contribute \(\sum_j e_j\), the two orders of adjacent bonds contribute at most \(2\sum_j e_j\), and disjoint bonds factor. These configurations form a core of \(K_0\), since each fixed finite-particle sector is bounded and finite-support lattice vectors are dense in each such sector. The self-adjoint generators therefore converge in the strong resolvent sense under these identifications. This also follows by applying their resolvent identity to the dense set \((K_0+i)\) times the core, using the resolvent norm bound one.

For \(0<\varepsilon<w\) choose a continuous compactly supported \(0\le f\le1\) equal to one on \([0,w-\varepsilon]\) and zero on \([w,\infty)\). All generators are nonnegative. Strong convergence of \(f(U_R^*K_pU_R)\) gives
\[
 \|\mathbf1_{[0,w]}(K_p)s_0^-\mathbf1_{[0,w]}(K_p)\|
 \ge \|f(K_0)s_0^-f(K_0)\|.
\]
Apply the adjoint on the right to the vacuum to recover at least the one-magnon row norm up to energy \(w-\varepsilon\). Then let \(\varepsilon\downarrow0\). This proves the \(3/4\) exponent is sharp for the band operator in each original product representation. Operator norms optimize over vectors in that Hilbert space. The sharpness proof does not establish the same exponent for the particular initial vector \(\Omega_p\), its \(K\)-cyclic subspace, or the instantaneous asymmetry difference.
