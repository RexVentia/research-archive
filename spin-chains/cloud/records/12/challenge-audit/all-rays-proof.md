# Uniform late-time recovery on ballistic observation windows

This note concerns the original tilted-product XXX protocol with a single switched longitudinal field. Use the dimensionless Hamiltonian and angular conventions of the manuscript. For each preparation the field-free initial product is the reference vacuum. The quench may populate arbitrarily many defect sectors. The homogeneous model invoked below acts only on recentered limiting states far from the field.

## Statements

Fix \(0<p<1\). Write \(d_j=I-|a_p\rangle\langle a_p|_j\) and \(q_{p,j}(t)=\omega_{p,t}(d_j)\). For either the half-line or the full line, the following are consequences of the proved second-moment estimate in moment-proof.md and the published homogeneous-chain Plancherel theorem.

1. **Every ballistic ray, uniformly over the starting time.** Fix \(v>0\). For the positive branch \(j(t)=\lfloor vt\rfloor\),
\[
 \lim_{L\to\infty}\sup_{s\ge0}\frac1L\int_s^{s+L} q_{p,j(t)}(t)\,dt=0 .
\]
Reflection covers the negative branch of the full-line geometry. Any fixed finite observation block recentered on the ray recovers its own initial product in mean trace distance. In particular the time-averaged **instantaneous** single-site asymmetry difference tends to \(G_0=\ln2-h(1/4)>0\), and the relative amount of time in reverse order tends to zero. The limit holds also for \(v\) equal to the maximal group velocity of any magnon cluster.

2. **Fixed remote detector on a long window.** For any \(C<\infty\), integer distances \(D_n\to\infty\), starting times \(s_n\ge0\) and lengths \(L_n\to\infty\) with \(s_n+L_n\le C D_n\),
\[
 \frac1{L_n}\int_{s_n}^{s_n+L_n} q_{p,D_n}(t)\,dt\to0 .
\]
The same consequences for every fixed-size block and the sign fraction apply. These bounds allow early isolated negative pulses. No restriction at times with \(t/D_n\to\infty\) follows from assertion 2.

## Step 1. Finite defect number after recentering

The moment inequality is \(\sum_j j^2 q_{p,j}(t)\le B_p(t)=\sqrt{2p}\,t+5pt^2/2\). For a window \([D-R,D+R]\) with \(D\ge2R\), its defect mass is therefore bounded by \(4B_p(t)/D^2\). For each fixed \(R\) and outside an initial bounded interval, this is uniformly bounded on either type of window under study, with an upper bound independent of \(R\). For a ray \(D(t)=\lfloor vt\rfloor\) the stationary initial interval, whose length can depend on \(R,v\), has negligible weight in any diverging averaging window. The factor \(2R+1\) bounding the local occupancy at times inside that interval is also fixed before taking the long-window limit.

At any time shift local observables to put the detector at the origin of a copy of \(\mathbb Z\). For the half-line one can first extend the state by a decoupled product on the negative integers. Finite-block states are compact. A diagonal subsequence over block sizes of any sequence of the averaged translated states defines a consistent limiting state \(\omega\) on the quasi-local full-line algebra. From the uniform mass estimate,
\[
  \sup_R\sum_{|j|\le R}\omega(d_j)<\infty .
\]
This implies that \(\omega\) is a normal state in the vacuum representation \(\mathcal H=\ell^2(\{\text{finite subsets of }\mathbb Z\})\). Indeed, its one-site defect tail sum tends to zero as \(R\to\infty\). In any finite larger window \(I\supset[-R,R]\), the probability of a defect somewhere in \(I\setminus[-R,R]\) is bounded by this same tail sum. Projecting there onto the joint vacuum and using the trace-norm disturbance bound \(2\sqrt{\mathrm{tail}}\), together with partial trace contraction and a possible normalization error, shows that the reduced state on the larger window differs by at most \(4\sqrt{\mathrm{tail}}+2\mathrm{tail}\) from the reduced state on the smaller one tensored with vacuum. Thus the sequence of vacuum-padded densities is trace-norm Cauchy on \(\mathcal H\). Its trace-one limit represents \(\omega\). This argument uses a bound for the *limiting* state's tail. Prelimit states need not have uniformly tight total defect mass.

## Step 2. Moving observers give an invariant state

For assertion 1 use sampling times \(t_k=t_0+k/v\), with detector positions \(m_k=m_0+k\). Define \(\omega_k(O)=\omega_{p,t_k}(\tau_{m_k}O)\), where \(\tau_m\) shifts support by \(m\). Let \(\alpha_u^0\) denote the homogeneous full-line Heisenberg automorphism. For any local \(O\),
\[
 \omega_{k+1}(O)-\omega_k(\alpha^0_{1/v}\tau_1 O)\to0
 \quad\text{as the detector position tends to infinity}.
\]
This is norm locality: for the bounded time \(1/v\), changing the field and in the half-line case a single cut bond at diverging distance from \(O\) has vanishing effect; Duhamel plus the finite-range Lieb–Robinson bound proves it. The same estimate is uniform over bounded time increments. It extends to quasi-local \(O\) by approximation in norm. Cesàro sums telescope, so any limit of diverging-length discrete sampling windows is invariant under this homogeneous translated dynamics. The approximation error also vanishes uniformly over window starts, since only a bounded number of sample sites can lie in a fixed neighborhood of the field. Bounded expectations of the first and last terms cost \(O(1/\#\mathrm{samples})\).

To return to continuous-time averages, take an arbitrary sequence of purportedly violating continuous windows \([s_n,s_n+L_n]\). Cover each by complete spatial transit cells \([k/v,(k+1)/v]\), discarding at most \(2/v\) total length. Within each cell integrate the microscopic offset \(u\in[0,1/v)\). At every fixed \(u\), the preceding discrete argument applies, independently of the first cell index. All local \(q\) are bounded by one, so dominated convergence gives the continuous statement with uniformity over \(s_n\).

For assertion 2 average directly at continuous time with the same spatial translation \(\tau_{D_n}\) throughout a window. For a unit time shift, neglect an interval of length at most two at the two ends. Duhamel locality then makes every limiting state invariant under \(\alpha^0_1\). The defect mass bound follows from \(t\le C D_n\) without averaging exceptions. Dependence of \(D_n,s_n\) on the window length causes no difficulty.

## Step 3. The homogeneous moving dynamics has only the vacuum in its point spectrum

In the product representation the shift \(S\) of all defect positions and the homogeneous exchange Hamiltonian \(H_0=\sum h_j\) commute and preserve each \(m\)-defect sector. The vacuum is fixed. The rigorous Babbitt–Thomas Plancherel transform for the infinite uniform isotropic spin-\(1/2\) ferromagnet decomposes each \(m\ge1\) sector into scattering channels corresponding to partitions \(m=\sum_{a=1}^k n_a\), with \(k\ge1\) independent angular variables \(P_a\). Their measure is absolutely continuous with respect to ordinary product Lebesgue measure (or its restriction to a chamber). This includes bound clusters through the partitions with \(n_a>1\). In the present normalization \(H_0\) multiplies by
\[
 E(P)=\sum_{a=1}^k(1-\cos P_a)/n_a,\qquad
 S\text{ multiplies by }\exp(\pm i\sum_a P_a).
\]

The parametrization and normalization can be checked directly from Babbitt–Thomas's PNAS article, eqs. [2]–[5]. Put \(t(z)=2-1/z\) and \(z=(n-1+e^{iP})/n\) on the cluster circle. The \(n\) coordinates of that cluster are \(t^\ell(z)\) for \(0\le\ell<n\). Their product telescopes to \(nz-n+1=e^{iP}\), so simultaneously translating every spin by one gives the stated shift multiplier. The printed energy of one cluster, \(-n(z-1)^2/[2(nz-n+1)]\), simplifies to \((1-\cos P)/n\). The full Plancherel statement with weighted contour measure appears in Corollary 3.2.1 of the longer CMP paper. The exchange normalization can also be fixed without convention dependence by the one-defect dispersion \(1-\cos P\).

Thus \(S^{\pm1}e^{\pm iH_0/v}\) has no eigenvector in any positive defect sector: a fixed phase requires \(\sum_a[\sigma P_a+\sigma'(1-\cos P_a)/(vn_a)]\) to belong to a countable fixed set, where \(\sigma,\sigma'\in\{-1,1\}\). Holding all angles except \(P_1\) fixed leaves a nonconstant real-analytic scalar function, so Fubini gives measure zero. Critical group velocities give isolated stationary points in this scalar phase and no atom. For \(e^{\pm iH_0}\) the same argument uses only the nonconstant cosine. The decomposition is an orthogonal countable sum of sectors, so the only point subspace of either full unitary is the one-dimensional vacuum space.

A normal invariant state has a positive trace-class density matrix \(\rho\) commuting with the corresponding unitary. Each of its nonzero eigenvalues has finite multiplicity. The unitary on each such finite-dimensional eigenspace is diagonalizable, so \(\mathrm{supp}\,\rho\) belongs to its point subspace. Consequently **every** limiting averaged state in Steps 1–2 is the vacuum; this proves the asserted convergence of \(q\). The argument addresses the many-body tilted preparation as given. It imposes no uniform bound on its total defect number near the source.

Finally for a finite block \(I\), its probability of any defect is at most \(\sum_{j\in I}q_j\). The trace distance from the initial pure block product is at most the square root of this probability. Cauchy–Schwarz and finite-dimensional entropy continuity then give convergence of the average of the actual instantaneous local asymmetry to its initial value. A positive initial difference implies vanishing reversed-time fraction. No algebraic time rate follows from weak compactness.

## Scope and independent sources

- D. Babbitt and L. E. Thomas (1977), *Ground state representation of the infinite one-dimensional Heisenberg ferromagnet. II. An explicit Plancherel formula*, Communications in Mathematical Physics **54**, 255–278, Corollary 3.2.1. https://doi.org/10.1007/BF01614088
- D. G. Babbitt and L. E. Thomas (1977), *Explicit Plancherel theorem for ground state representation of the Heisenberg chain*, PNAS **74**, 816–817, formulas [2]–[5]. https://doi.org/10.1073/pnas.74.3.816
- The equilibrium-free hypothesis in the moving comparison is local homogeneity at increasing distance over an \(O(1)\) elapsed time. If the homogeneous finite-defect theory admitted a momentum-affine cluster band, the spectral argument would have an actual exception. The conclusions are Cesàro assertions even for this integrable bulk. They do not exclude instantaneous isolated re-crossings, repeated visits of an arbitrarily thin front, or non-ballistic late time behavior.
