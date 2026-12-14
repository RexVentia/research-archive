# A cross-model charge criterion and permanent reversal in an isotropic interacting spin chain

This note uses the von Neumann asymmetry of the observed block, with natural logarithms. It concerns coherent preparations of vacuum and a finite number of magnons. The initially tilted infinite product states in the original end-field protocol populate a different set of charge sectors.

## 1. Exact reduction for finite charge

Assume that local excitation numbers are nonnegative integers, the zero-excitation space at each site is one-dimensional, and the number-conserving spin Hamiltonian leaves the product vacuum invariant up to phase. Prepare a density matrix on the span of the vacuum and the same normalized n-excitation vector w for both preparations. In this basis its excited population is p and its squared coherence is u. Suppose n is a positive integer and w initially lies entirely in the chosen finite block. At a given time, condition on the branch that started in w and write x for the probability that all n excitations are in the block and m for the probability that the block contains strictly between zero and n excitations. Then x,m≥0 and x+m≤1. Put s=1−pm.

Decompose the evolved n-excitation branch by the charge left outside. Its partial trace is diagonal between distinct block-charge sectors. Only the part with the exterior in the vacuum can retain coherence with the global vacuum. At x>0 choose the normalized all-inside vector as the second basis vector. The only block changed by dephasing is
$$
M=\begin{pmatrix}s-px&b\sqrt{x}\\ \bar b\sqrt{x}&px\end{pmatrix},\qquad |b|^2=u .
$$
An irrelevant phase is absorbed in the basis. The other, intermediate-charge blocks have equal entropy contributions before and after dephasing, even if those sectors are multidimensional. With h the binary entropy and λ the lower eigenvalue of M,
$$
\Delta_{p,u}=s\{h(px/s)-h(\lambda/s)\}.
$$
For fixed admissible parameters 0<p<1, 0≤u≤p(1−p), uniformly in m as x decreases,
$$
\Delta_{p,u}=\frac{u}{1-pm}x\log(1/x)+O_p(x).
$$
Indeed s≥1−p>0, det M=(sp−u)x−p²x² and λ=(p−u/s)x+O_p(x²) uniformly. For a uniformly bounded z≥0 one has h(zx)=zx log(1/x)+O(x), including z=0. Use this with z=λ/(s x), avoiding division by p−u/s when that coefficient vanishes. The O(x² log(1/x)) correction is O(x).

For a pair with 0<p_A<p_B<1, 0≤u_A<u_B and initially positive gap D(0)=Δ_A−Δ_B, the coefficient of −x log(1/x) in D is ≥u_B−u_A, uniformly in m: u_B/s_B−u_A/s_A≥(u_B−u_A)/s_A≥u_B−u_A. Therefore D(t)<0 for every sufficiently late t if x(t) tends to zero while staying strictly positive eventually. No knowledge of the long-time behavior of m is required. With arbitrary x(t)→0 the sign is strictly negative at all sufficiently late times for which x>0, and D vanishes whenever x=0. If the leading term in x has a positive lower bound proportional to 1/t, then −D is of order (log t)/t (for a fixed mismatch). For a concrete preparation one may take p_A=0.1, u_A=0.09, p_B=0.5, u_B=0.1225, as in the original paper. Its D(0)>0 follows either by direct diagonalization or from the certified endpoint sign of the original pair.

## 2. A genuinely interacting XXX example

Take the infinite homogeneous ferromagnetic spin-1/2 chain with exchange per bond h=(I−SWAP)/2 (the manuscript convention, times θ=Jt_phys). Prepare the vacuum/adjacent-pair superposition as above, with w=|0,1>, and observe the same two sites B={0,1}. Before the quench, cutting (-1,0) and (1,2) makes both the vacuum and w stationary. At θ=0 restore the two bonds to uniform exchange. There is no applied on-site field in this protocol. The all-inside sector contains only |0,1>, so x=|<0,1|exp(−iθH)|0,1>|².

On coordinates i<j of the two spin flips, let H_V be the legal nearest-neighbor adjacency (a hop has strength +1 and cannot land on an occupied site) plus V times the projector onto adjacent pairs. In the isotropic case 2H_ex=4I−H_2 exactly on this sector. A separated pair creates four domain walls while an adjacent pair creates two, and each legal hop has exchange matrix element −1/2. It suffices to compute the H_2 return at t=θ/2, since the scalar phase and complex conjugation have no influence on x. The same method applies to the different anisotropic cases V>2.

Fourier transformation of the center coordinate (i+j)/2 gives K∈[−π,π], normalized measure dK/(2π), relative distance r=j−i≥1, relative hopping a=2cos(K/2)≥0 and an endpoint potential V on r=1. The one-particle interpretation of this relative-coordinate fiber is exact. The free endpoint Green function g satisfies g=1/(z−a²g) and g∼1/z. Adding the potential gives g_V=g/(1−Vg). Its absolutely continuous spectral measure at r=1 under E=2a cos q is
$$
\frac{2}{\pi}\frac{a^2\sin^2 q}{V^2-2Va\cos q+a^2}\,dq,\qquad 0<q<\pi.
$$
For V>a there is in addition one normalized geometric eigenvector proportional to (a/V)^{r−1}. Its energy is V+a²/V and its squared amplitude at r=1 is 1−a²/V². At V=a the geometric solution is not square summable; for V=2 this concerns only K=0, a null set. The exceptional fibers a=0 also form a null set. There is no local point spectrum surviving the K average. Each fiber continuum is absolutely continuous in E, hence its K average is as well by Tonelli. The smooth pair dispersion V+2/V+(2/V)cos K has nonzero derivative away from finitely many momenta and its weighted pushforward is also absolutely continuous. In particular the pair may be bound in separation and still disperse in its center coordinate.

For V≥2 all nonexceptional fibers support this dispersing pair band. Averaging the weight against its phase yields the exact pair-band part of the adjacent-pair return amplitude,
$$
A_b(t)=e^{-it(V+2/V)}\left[\left(1-\tfrac{2}{V^2}\right)J_0(2t/V)+i\tfrac{2}{V^2}J_1(2t/V)\right].
$$
The remaining return A_c is the integral of the displayed continuum weights with phase exp(−2iat cos q).

### Uniform control at the isotropic resonance

Write f_a(q)=a²sin²q/[(V−a cos q)²+a² sin²q]. Then 0≤f_a≤1. As a function of z=cos q its derivative has a numerator of degree at most two and its denominator is positive in the interior. Its total variation on [0,π] is bounded independently of a, including the endpoint resonance at V=a by one-sided limits. For any bounded-variation f one has
$$
\left|\int_0^\pi f(q)e^{-i\tau\cos q}\,dq\right|
\le C(\|f\|_\infty+\operatorname{Var}f)(1+|\tau|)^{-1/2}.
$$
To see this, the primitive of the oscillatory factor over any subinterval is uniformly bounded by C(1+|τ|)^{-1/2}. Split [0,π] into endpoint neighborhoods, where the phase has nonvanishing second derivative, and an interior interval, where the derivative is bounded away from zero and monotone on each side of π/2. Integration by parts in the Stieltjes sense transfers this primitive bound to f. For each fixed K with 0<a<V, the weight is smooth and vanishes quadratically at both endpoints. The endpoint stationary-phase expansion then improves the fixed-K bound to O_K(t^{-3/2}). Since a(K)^{-1/2} is integrable even near |K|=π, dominated convergence applied to t^{1/2} times the fiber integral implies A_c=o(t^{-1/2}). This argument does not require a uniform nonresonance gap.

At V=2 the coefficients of J_0(t) and iJ_1(t) are both 1/2. Their leading cosine and sine have the same magnitude, so they cannot cancel. The fixed-order Bessel expansion gives
$$
 |A_b(t)+A_c(t)|^2=\frac{1}{2\pi t}+o(t^{-1}).
$$
In exchange time this is x(θ)=(1+o(1))/(πθ), which is strictly positive for all sufficiently late θ. Section 1 therefore proves an eventual strict reversal for the concrete interacting chain and coherent preparations above. With a fixed preparation mismatch the gap is negative and its magnitude is of order (log θ)/θ. The proof does not identify the first crossing time, a near-degeneracy threshold, or the late fate of the original finite-density end-field protocol.

### The entropy gap has a leading coefficient

In this two-magnon example the probability that the block contains at least one magnon tends to zero. This requires a separate argument because the projector imposing this condition has infinite rank.

For each nonexceptional momentum K the perturbed relative-distance Hamiltonian differs from the free Dirichlet half-line by the rank-one end potential. The Kato–Rosenblum theorem ensures existence and completeness of its wave operators. Thus for the fiberwise scattering component there is a free outgoing state (use the incoming state instead for reversed time) whose free evolution approaches the scattering component in norm. These free states can be taken measurable in K because they are strong limits of measurable fiber evolutions. Dominated convergence in the squared norm gives a single free two-magnon state approximating the scattering branch in the full Hilbert space. The global perturbation itself is not finite rank. The unperturbed hard-core walk is unitarily equivalent to the antisymmetric product of two free line walks. For any two-particle state, the one-particle marginal is trace class, and the expected number in a finite block under the free dynamics tends to zero: each one-particle amplitude at a fixed site vanishes by absolute continuity and the Riemann–Lebesgue lemma; expand the positive trace-class marginal in its eigenvectors and use dominated convergence.

For the pair-band component, truncating the separation to r≤R has an arbitrarily small norm error, uniformly in time, as R→∞. Indeed, its fiber tail norm is that of a normalized geometric sequence times its initial projection, independent of the time-dependent scalar phase; dominated convergence applies in K despite the resonance at K=0. Once r≤R, there are only finitely many pair configurations with at least one particle in B. Each corresponding amplitude tends to zero because the pair band has absolutely continuous spectral measure. Combining the two estimates proves the asserted local escape for their coherent sum.

Consequently m(θ)→0. Divide the expansion in Section 1 by x log(1/x), using the fixed p,u of each of the two preparations and the already proved x(θ)∼1/(πθ). This yields
$$
 \Delta_A(\theta)-\Delta_B(\theta)
 \sim -\frac{u_B-u_A}{\pi}\frac{\log\theta}{\theta}.
$$
In particular both preparations restore charge symmetry locally, and the one with larger initial asymmetry has strictly smaller asymmetry at all sufficiently late times.

### Three certified changes of sign

For the concrete preparation p_A=1/10, u_A=9/100, p_B=1/2 and u_B=49/400, one has D(0)=h(1/10)+h(3/20)−log 2. The infinite-chain enclosures in certify_signs.py give 0.054<D(0)<0.055, −0.000979<D(5)<−0.000977 and 0.002030<D(8)<0.002034. Together with the proved negative late-time tail these enclosures force at least one sign-changing zero in each of (0,5), (5,8) and (8,∞). They bound neither the total number of recrossings nor the first or last passage time exactly.

For each finite-time certificate, use the power series of exp(−iθH₂/2) on the adjacent configuration. H₂ has nonnegative matrix entries and row and column sums at most six. Hence ‖H₂‖≤6. The integral remainder and unitarity imply a state-vector error η≤(3θ)^{L+1}/(L+1)! for the degree-L Taylor polynomial, without the real-exponential factor. Each coefficient is finitely supported because every action of H₂ changes each coordinate by at most one. Backward Horner recurrence with denominator multiplied by 2j at stage j computes every amplitude exactly as a complex integer divided by a shared integer. For each projection giving x or m, an error in its probability is bounded by (2+η)η. The degree choices L=90 at θ=5 and L=110 at θ=8 give η<7.83×10^−34 and η<9.07×10^−28, respectively. The displayed gap intervals follow by passing the resulting x,m intervals through the exact entropy formula with outward rounding at 65 decimal digits. No finite spatial boundary is introduced.

At each fixed V>2 the same calculation gives x(t)=V/(π t)[(1−2/V²)² cos²φ+(2/V²)² sin²φ]+o(t^{-1}) with φ=2t/V−π/4. The lower envelope is positive. Its distinct extrema coalesce precisely at V=2. This is a second consequence of the computation.

## 3. Optional surface-trapping example

For one spin flip with unit hopping on a semi-infinite lattice and an end-site potential v≥0, release the end site and observe the first ℓ sites. The same endpoint Green formula gives a localized eigenstate when v>1. The retained late probability is B=(1−v^{-2})(1−v^{-2ℓ}); all continuum amplitudes decay. Thus the original one-excitation entropy threshold y=x_* separates eventual original ordering for B>y and eventual reversal for 0<B<y. For v≤1 the retention tends to zero; the band edge at v=1 changes the probability decay to ℓ/(πt). For 0≤v<1 and ℓ≥2, the band edges have linearly independent component vectors on the block and only a positive t^{-3} oscillatory envelope remains at late times. In particular, zero retention at late times is excluded in these cases.

There is a unique v_c>1 with B=y. As y→0 at fixed ℓ, v_c−1∼√[y/(4ℓ)]. At equality the gap changes sign infinitely often. Indeed, projecting the band-edge return on the bound component inside B yields nonzero factors at both edges. The continuum orthogonal polynomials at ±2 are j−v(j−1) and (−1)^{j−1}[j+v(j−1)]. Multiplying by v^{−(j−1)} and summing through ℓ telescopes to ℓ(±1/v)^{ℓ−1}. Each spectral density vanishes as a square root at these two nonresonant edges, so x(t)−B has leading term t^{-3/2} times a real nonzero trigonometric polynomial with frequencies v+1/v−2 and v+1/v+2, plus O(t^{-5/2}). Its mean is zero and it is positive and negative on recurrent open sets on the compact frequency torus, proving late sub- and supra-threshold values separated from equality by the leading scale. Continuity gives infinitely many sign changes.

## Background and reproducibility

Fukuhara et al., Nature 502, 76–79 (2013), DOI 10.1038/nature12541, observed propagating free-magnon and bound-magnon components after an adjacent-spin preparation. Their restricted branch has definite charge. The protocol above additionally requires coherence between zero and two magnons to compare the von Neumann asymmetries of two preparations. Bessel integral and large-argument formulas can be found in NIST DLMF §§10.9 and 10.17. For the trace-class scattering theorem see M. Kohlmann, Mathematical Scattering Theory, Theorem 4.25, https://www.uni-math.gwdg.de/mkohlma/Documents/ScatteringTheory_VL9.pdf. Liu and Andrei, Phys. Rev. Lett. 112, 257204 (2014), DOI 10.1103/PhysRevLett.112.257204, explicitly treated the identical adjacent-pair branch, including its bound and scattering parts, to obtain spin and current observables. The elementary spectral computation above is included to permit independent checking, without claiming priority for the pair spectrum or its observation.

Run check.py for direct spectral quadrature, repeated at two resolutions, and a separate finite-chain Hamiltonian calculation. The finite-chain validation is numerical and does not imply late infinite-volume bounds.

A full local-density-matrix check uses check_gap.py on centered 225- and 257-site lattices. It propagates the two-magnon branch with a sparse exponential and diagonalizes the four-dimensional block density matrix with and without dephasing. The numbers in gap_two_site.csv report finite-chain observations, not enclosures.
