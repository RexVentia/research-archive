# Positive correlation and conditional two-phase classification

The following argument uses an actual two-site observable. It avoids applying a current-expectation inequality to an operator-valued spectator on the same bond.

Keep all notation of the adjacent note, with nearest neighbour 1 and $e=e_{01}$. Let $l=|0\rangle\langle1|$, $O=l_0^\dagger l_1$, and $Q=n_0(1-n_1)$. One has $\|O\|=1$, $[n_0,O]=O$, and on these two sites exactly
$$
 h_{01}=(Q+Q^{\rm rev}-O-O^\dagger)/2,\quad
 Q^{\rm rev}=(1-n_0)n_1 .
$$
For every bond intersecting the support of $O$, both terms of the commutator obey
$|\langle h_bO\rangle|,|\langle Oh_b\rangle|\le\sqrt{e_b}$ by Cauchy–Schwarz and $h_b^2=h_b$. There are $m=2$ such bonds in the half-line, $m=3$ on the line. The field frequency is exactly one in the selected units. The Heisenberg equation for $O$ and integration in a window therefore yield
$$
 |\overline{\langle O\rangle}|\le 2/T+2\sqrt{mX}.
$$
Using $Q-Q^{\rm rev}=n_0-n_1$, $|\langle n_0-n_1\rangle|\le2\sqrt{e}$ and the singlet identity, one obtains
$$
 0\le\overline{\langle Q\rangle}\le X+(1+2\sqrt m)\sqrt X+2/T .
$$
The same bound holds for $Q^{\rm rev}$. It controls a positive probability. In particular the time-averaged probability of a physical charge domain wall on the first bond (the sum of both orientations) tends to zero whenever $X\to0$ along increasingly long windows. The positivity of the field-pinned bond correlation is essential here; a bound on the first moment of $c_0$ cannot imply the result.

There is a full conditional classification of the local weak limit. Let $X\to0$, $T\to\infty$ along a sequence of time windows. Any local accumulation point $\omega$ of the window-averaged state has zero expectation for every exchange projector, and is invariant under every finite permutation. Indeed $\omega(h_b)=0$ implies $h_b$ acts as zero on the cyclic GNS vector, so that $P_b=I-2h_b$ fixes the vector; all finite permutations are products of adjacent swaps. The two nonnegative domain-wall projectors have zero expectation in $\omega$ by the estimate above. By exchangeability this holds for every pair of sites. All finite-window density matrices are therefore supported on the span of the all-zero and all-one strings. For an $n$-site marginal, take the partial trace of the $(n+1)$-site density matrix; this kills the off-diagonal cat entries. The field-site mean occupation is $p-X\to p$. Every finite-region window-averaged density matrix hence converges, without selecting a subsequence, to
$$
 (1-p)|0\cdots0\rangle\langle0\cdots0|+p|1\cdots1\rangle\langle1\cdots1|.
$$
No representation theorem for exchangeable states is needed.

This implication has an instantaneous strengthening. For each finite region, enlarge it by one site. The time-averaged probability $\overline{\varepsilon}$ of finding a mixed charge string in the enlarged region tends to zero. For an instantaneous state with leakage $\varepsilon$, projection on the uniform-string span and a partial trace give distance at most $\sqrt{\varepsilon}+\varepsilon$ (in trace-distance convention) from a mixture of the two aligned configurations on the smaller region; the off-diagonal cat term vanishes on tracing the extra site. Jensen and continuity of entropy in fixed dimension then imply that the mean of the *instantaneous* entanglement asymmetry on every fixed block tends to zero along the sequence. Individual mixture weights can vary in the window. This conditional extension applies to finite blocks of arbitrary fixed length.

## A conserved third moment excludes the two-phase alternative

The initial first and second moments of $K$ are $p,p$, exactly as in a mixture of the physical all-zero and all-one eigenstates with energies 0 and 1. The third moment detects the different spectral content. Using the original infinite product Hilbert space, the nonnegative exchange generator $A$ is the direct sum of bounded sector Laplacians. The full $K=A+n$ is self-adjoint on its domain, with $n=n_0$. The product initial state is in $\operatorname{Dom}(K^r)$ for every finite $r$, since applying $K$ finitely many times creates only finitely many defects in a finite region. Its evolution has the same property. Local $n$ preserves $\operatorname{Dom}(K)$ and $[K,n]$ has norm at most $k/2$, since only the $k$ incident exchange terms contribute.

Here all identities may alternatively be obtained on finite chains with constants independent of the chain length and then transferred at every finite $s,T$ by the established thermodynamic limit. The latter route avoids unbounded-operator domain issues. In finite volume $E(t)=\langle A\rangle=p-y_0(t)$ exactly. The following inequalities are uniform over system size and time windows.

The exchange annihilates $\Psi_{\rm in}$, hence $K\Psi_{\rm in}=n\Psi_{\rm in}$, $\|K\Psi(t)\|=\sqrt p$ and
$$
 \langle K^3\rangle_{\rm in}=\langle n\Psi_{\rm in},K n\Psi_{\rm in}\rangle
 =p+\frac{k}{2}p(1-p).
$$
Indeed $nh_{0j}n=Q_{0j}/2$ while remote bonds annihilate $n\Psi_{\rm in}$. Write $\delta_3=kp(1-p)/2$. The conserved norm of $K^2\Psi$ obeys $\|K^2\Psi\|\le D$, by $K^2\Psi_{\rm in}=n\Psi_{\rm in}+\sum_{b\ni0}h_b n\Psi_{\rm in}$ and $\|h_b n\Psi_{\rm in}\|=\sqrt{p(1-p)/2}$. Set
$$ D=\sqrt{p}+k\sqrt{p(1-p)/2}. $$
From $A^2=K^2-2nK-[K,n]+n$ and $\|n\Psi\|\le\sqrt p$ we get $\|A^2\Psi\|\le M=D+3\sqrt p+k/2$. Interpolating nonnegative spectral moments gives
$$
 \|A\Psi\|\le \langle A\rangle^{1/3}\|A^2\Psi\|^{1/3}
 \le M^{1/3}E(t)^{1/3}.
$$
Putting $u=K\Psi$, $v=n\Psi$, subtracting the quadratic forms of $K$ on $u,v$, and using $\|Kv\|\le\sqrt p+k/2$ gives
$$
 |\langle K^3\rangle-\langle n\Psi,K n\Psi\rangle|
 \le C M^{1/3}E(t)^{1/3},\qquad C=D+\sqrt p+k/2 .
$$
For a bond away from $o$, $nh_b n=nh_b\le h_b$. For the field bonds use $nh_{0j}n=Q_{0j}/2$. The numerical $E$ term from the remote bonds cancels $-E$ in $y_0=p-E$. Applying the preceding domain-wall bound at each of the $k$ adjacent sites and taking a time-window mean yields
$$
 \boxed{\displaystyle
 \delta_3\ \le\ {k\over T}+{k\over2}X+
 {k(1+2\sqrt m)\over2}\sqrt X+C M^{1/3}X^{1/3}.}
 \tag{3}
$$
The right-hand side tends to zero if $T\to\infty$ and $X\to0$, a contradiction. More quantitatively, if $x_{\min}$ is the unique positive root of (3) at $T=\infty$, then
$$
 \liminf_{T\to\infty}\inf_{s\ge0}\frac1T
 \int_s^{s+T}(p-y_0(t))\,dt\ \ge x_{\min}>0 .
$$
Thus $y_0$ cannot return to $p$ in the long-window mean, nor can the averaged states enter the two-phase weak limit above. The estimates prove permanent *mean* depletion in the actual fixed-tilt interacting chain. They do not force a limit of $y_0(t)$ or decide the sign of the difference between the two instantaneous entanglement asymmetries.

## Rare near-returns of the instantaneous field-site asymmetry

Let $u=p(1-p)>0$ and let $g=\operatorname{Im}\langle O\rangle$. The Hermitian operator $\operatorname{Im}O=(O-O^\dagger)/(2i)$ is swap-odd and has norm $1/2$, so $|g(t)|\le\sqrt{e_{01}}\le\sqrt{E(t)}$. The same third-moment argument also works at an individual time:
$$
 \delta_3\le\tfrac12\sum_{j\sim0}\langle Q_{0j}\rangle+
 C M^{1/3} E(t)^{1/3}.
$$
Reflection makes the two bond terms equal on the full line. At the end there is only one. For either geometry,
$$
 \langle Q\rangle\ge u-\frac{2C M^{1/3}}k\, E^{1/3}.
$$
From the two-site identity one gets $\operatorname{Re}\langle O\rangle\ge\langle Q\rangle-\sqrt E-E$. The exact Heisenberg equation for $O$ now gives a *direction* of motion whenever the spin field approaches its initial occupation:
$$
 g'(t)\ge u-\frac{2C M^{1/3}}k E(t)^{1/3}
              -(1+2\sqrt m)\sqrt{E(t)}-E(t).                  \tag{4}
$$
Fix $a=u/2$ and choose $\epsilon_0>0$ so the three error terms in (4) sum to at most $u/2$ at $\epsilon_0$. At every time with $E\le\epsilon_0$ we have $g'\ge a$. A norm bound on the double commutator gives $|g''|\le B=4(m+1)(m+3)$. Indeed only $m+1$ Hamiltonian terms contribute to $[K,O]$, including the field, and at most $m+3$ overlap its enlarged support in the outer commutator, with each nested term of norm at most four. These bounds hold directly in the thermodynamic limit. For $0<\epsilon\le\epsilon_0$ partition a window of length $T$ into intervals of length at most $a/(2B)$, using at most $1+2BT/a$ such intervals. On every part containing a point with $E\le\epsilon$, the derivative of $g$ is at least $a/2$ on the whole part. The times of interest also obey $|g|\le\sqrt\epsilon$, so their total length on such a part is at most $4\sqrt\epsilon/a$. Therefore
$$
 \sup_{s\ge0}\frac{\operatorname{meas}\{s\le t\le s+T:
         p-\langle n_0(t)\rangle\le\epsilon\}}{T}
 \le \frac4a\left(\frac{2B}a+\frac1T\right)\sqrt\epsilon .   \tag{5}
$$
This excludes positive asymptotic time density arbitrarily close to the initial occupation. Equality $E=0$, if attained, is confined to isolated times separated by at least $a/(2B)$ by the same argument. Early-time expansion illustrates why a square root occurs in a *uniform finite-window* bound: $E(t)=(k/2)p(1-p)t^2+O(t^3)$, by differentiating $E=\langle A\rangle$ twice at the initial vector killed by $A$. This does not establish that the long-time upper-density exponent is optimal.

Finally, the true instantaneous entanglement asymmetry obeys $\Delta_0(t)\le h(p-E(t))$. At $p=1/4$, $h(p)-h(p-E)\ge(\ln3)E$ by concavity. At $p=1/2$, $h(1/2)-h(1/2-E)\ge2E^2$ by $-h''\ge4$. With $D(t)=h(p)-\Delta_0(t)$, (5) proves
$$
 \limsup_{T\to\infty}\sup_{s\ge0}
 \frac{\operatorname{meas}\{t\in[s,s+T]:D(t)\le\eta\}}{T}
 =
 \begin{cases}
 O(\sqrt\eta),&p=1/4,\\
 O(\eta^{1/4}),&p=1/2
 \end{cases}
 \qquad (\eta\downarrow0).                                    \tag{6}
$$
Thus the *actual* entanglement asymmetry returns arbitrarily close to its starting value only on a set whose upper time fraction vanishes as the resolution improves. No sign relation between the two late-time trajectories follows.
