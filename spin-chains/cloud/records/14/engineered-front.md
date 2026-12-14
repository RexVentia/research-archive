# An exactly solvable pair in the same interacting half-line chain

The vacuum of this construction is the physical all-|0⟩ state. The initial states specified below have a finite mean excitation number and algebraic spatial tails. They differ from the original uniform product tilts, which have finite excitation density.

## Boundary eigenstates

In the sector of k≥2 ordered excitations 0≤x₁<⋯<x_k, put x₀=−1, g_i=x_i−x_(i−1)−1 and r_i=(2i−3)/(2k−1). The normalized real eigenvector is

\[
 \Phi_k(x)=\prod_{i=1}^k(1-r_i^2)^{1/2}r_i^{g_i},\qquad
 E_k=\frac{2k}{2k-1}.
\]

Normalization is the geometric sum in each gap. Write z_i=r_i/r_(i+1), with r_(k+1)=1. Up to a constant the wave is ∏z_i^(x_i). The free interior energy is Σ[1−(z_i+z_i⁻¹)/2]. At an adjacent occupied pair the two removed hopping terms and diagonal change cancel because z_i+z_(i+1)⁻¹=2. At the left end z₁⁻¹=−1 compensates the missing hop and the field n₀. The energy telescopes to 1−(z₁⁻¹+z_k)/2=2k/(2k−1). Neighboring energies differ by ω_k=2/(4k²−1). The infinite vector solves the sector equation and belongs to the bounded k-sector operator domain.

For s=4 take K₄={k≥2:k≡2 mod 6}; for s=8 take K₈={k≥2:k≡5 mod 6}. Set Z=2Σ_(s,k∈K_s)k^(−s). Compare two fixed initial unit vectors

\[
 \Psi_\pm=Z^{-1/2}
 \left\{\sum_{K_4}k^{-2}(\Phi_k+\Phi_{k+1})
 +\sum_{K_8}k^{-4}(\Phi_k\pm\Phi_{k+1})\right\}.
\]

All selected pairs are disjoint; the only neighboring occupied particle-number sectors lie within a pair. The occupation y_d of each site is the same and time independent in the two states, since number-conserving one-site observables see only a single energy eigenstate per sector. Write M_k(d)=⟨Φ_(k+1)|S⁺_d|Φ_k⟩, with S⁺ adding an excitation, X_s=Σ_(K_s)k^(−s)M_k(d)exp(−iω_kθ). The squared-coherence contrast is 4 Re(X₄ conjugate X₈)/Z². For equal occupation the qubit entropy asymmetry is strictly increasing in squared coherence, by the two explicit eigenvalues. This gives an exact sign test.

## Form factors as a discrete counting process

Set a_q=(2q−1)/(2k−1) for 0≤q≤k (thus a_k=1) and b_q=(2q−1)/(2k+1) for 0≤q≤k. At each site already scanned, q counts particles in the common prefix. Define a birth chain Q₀=0; at q≤k stay with probability a_q b_q and increase by one otherwise; k+1 absorbs. Let H(k+1)=0 and

\[
 H(q)=a_q\sqrt{1-b_q^2}\prod_{i<q}h(a_i,b_i)
                 \prod_{i=q}^{k-1}h(a_i,b_{i+1}),\qquad
 h(a,b)=\frac{\sqrt{(1-a^2)(1-b^2)}}{1-ab}.
\]

Then M_k(d)=E H(Q_d). To see this, a common empty site before d contributes a_q b_q, an occupied one raw weight 1. Converting its weight to birth probability 1−a_q b_q contributes an inverse factor at each completed prefix level. At d only the configuration with k particles is empty and contributes a_q. Sum the shared tail over its gaps to obtain ∏_(i≥q) (1−a_i b_(i+1))⁻¹, ending at k−1. Distributing the two eigenvector normalization factors gives H. A premature (k+1)th shared birth yields zero.

Since h²=1−[(a−b)/(1−ab)]², the right-product ratios are exactly −1/(k+i); the left ones are O_δ(1/k) for i≤(1−δ)k. Consequently both products tend to one uniformly on q/k≤1−δ. For d/k→x>0, Q_d/k→tanh x in probability: on O(k) steps the maximal centered fluctuation divided by k is O_P(k⁻¹/²) by the L² martingale maximal inequality; the one-step drift differs from 1−(q/k)² by O(1/k), including the terminal state. Euler convergence and the discrete Grönwall bound on a finite rescaled time interval give the claim. The prefactor in H therefore converges to g(x)=tanh(x)sech(x).

For an integrable majorant put S=k+1−Q. At q≤k the birth probability is ≥S/(2k), as direct substitution shows. Hence E S_d≤(k+1)exp(−d/(2k)). The bound |H(q)|≤const·√(S/k) and Jensen give |M_k(d)|≤const·exp(−d/(4k)). For the individual Φ_k site occupation the analogous chain has birth probability 1−a_q² for q<k and zero at k. The occupation at site d is the expectation of this birth probability at step d. Taking S=k−q yields exp(−c d/k) domination (1−a_q² is bounded above and below by positive constants times S/k) and the pointwise limit sech²x.

## Limiting sign, time and size of the entropy contrast

For τ=θ/d² in any compact interval,

\[
 d^{s-1}X_s(d,\tau d^2)\to I_s(\tau)/6,\qquad
 I_s(\tau)=\int_0^\infty x^{s-2}g(x)e^{-i\tau x^2/2}\,dx .
\]

This is the residue-class Riemann sum in k/d with spacing 6/d, after x=d/k. On compact x intervals all convergences above hold along every d/k→x, hence uniformly. The exponential bound handles k≪d and integrability of the powers handles k≫d uniformly in τ. Put P=Re(I₄ conjugate I₈). Both integrals at zero are positive. In the variable v=x²/2 the real amplitude is (2v)^(s/2−1)g(√(2v))/√(2v), smooth at zero with its last ratio equal to 1 there, exponentially decaying in √v at infinity with integrable derivatives. Endpoint integration by parts gives I₄~−2/τ², I₈~48/τ⁴, P~−96/τ⁶ as τ→+∞. These signs alone imply crossing between fixed positive multiples of d² for every large d.

The separate outward-arithmetic verifier in constant/ covers the full interval preceding the first limiting zero and brackets that zero using its derivative. There is a simple first positive root τ_*∈(0.159844,0.159847). Uniform convergence and strict positivity on every compact interval [0,τ_*−ε], followed by a strict negative just after τ_*, imply for the actual first entry into negative order, θ_f=inf{θ>0:G_d(θ)<0},

\[
 \theta_f(d)/d^2\longrightarrow\tau_* .
\]

For each sufficiently large fixed d both signs recur arbitrarily late. All ω_k are rational, and each X_s is a uniformly convergent series in time. A finite set of retained modes has common periods going to infinity; the discarded sum is uniformly bounded by its absolute tail. Apply this simultaneously to a point of strict positivity and one of strict negativity. Continuity yields arbitrarily late recrossings. This recurrence depends on pure-point spectral support of the preparation.

The diagonal occupation from K₄ dominates and obeys y_d~π²/(36 Z d³), since each pair contributes two equal continuum limits and ∫x²sech²x dx=π²/12 on [0,∞). Each coherence squared is O(d⁻⁶), uniformly in θ at large d. For u=|c|², the derivative of the asymmetry at fixed y is log[(1−λ)/λ]/√[(1−2y)²+4u] with λ=[1−√((1−2y)²+4u)]/2. It is (3+o(1))log d uniformly between the two u's. The actual entropy gap satisfies, uniformly on compact τ intervals,

\[
 \frac{d^{10}}{\log d}\,[\Delta_{+,d}(\tau d^2)-\Delta_{-,d}(\tau d^2)]
 \longrightarrow P(\tau)/(3Z^2).
\]

The strict far-field sign accordingly has a small physical signal. The constructed states already carry algebraic tails at the initial time; their crossing coefficient is specific to these coherently phased spectra.
