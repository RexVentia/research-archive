# Entanglement of the original uniformly tilted state in the region d ≤ C√θ

All logarithms are natural. Write K=n₀+Σ(I−SWAP)/2 on sites 0,1,…, time θ=Jt, and Ω_p=⊗(√(1−p)|0⟩+√p|1⟩), 0<p<1. The one-site reduction of the evolving pure state is ρ_(p,d). For every fixed finite C>0 there are T_C and a finite B_(p,C)>0 such that for all θ≥T_C and every integer 0≤d≤C√θ,

\[
 \det\rho_{p,d}(\theta)\ \ge\ \exp[-B_{p,C}\theta]\ >0.
\]

For each fixed d and p the set of pure-site times is contained in a discrete set of real times, bounded in the positive time direction. The determinant bound concerns one preparation at a time and may be exponentially smaller than the contrast needed to order two preparations.

## 1. A common complex amplitude and a positive Gram determinant

On a finite open chain let f_θ(η) be the row sum of exp(−iθK) at bit string η. Magnetization conservation implies the evolved amplitude is the initial amplitude at η times f_θ(η), for every p. If ξ and ζ are independent samples of the environment bits, each i.i.d. Ber(p), the two Gram vectors indexed by the bit at d give the Cauchy–Binet identity

\[
 \det\rho_{p,d}=\tfrac12 p(1-p)\,
 E\left|f(0\xi)f(1\zeta)-f(1\xi)f(0\zeta)\right|^2 .
\]

Here bξ means insert b at d; order of all other sites is unchanged. For the half-line f_θ is a continuous function on the compact bit space. To see this use p=1/2 and expand f in Walsh characters, products of ±1, one per configuration of defects in the local |±⟩ basis. The Fourier amplitudes are precisely the normalized evolved-state coefficients in that basis. Let R be the rightmost defect site, with both the vacuum and an isolated defect at 0 assigned R=0. The exchange raising R is −1/2 times a partial isometry and its adjoint lowers R. The boundary field preserves R. Differentiating the weighted norm gives ||exp(μR)Ψ(θ)||₂≤exp(|θ|sinh μ) in every volume. At R=r≥1 there are 2^r characters. Thus the uniform error of omitting all characters with R≥L is at most

\[
 D_L(\theta)=\frac{\exp(|\theta|\sinh 1-(1-\tfrac12\log 2)L)}
 {\sqrt{1-2e^{-2}}},\qquad L\ge1 .
\]

Each fixed coefficient converges as the volume grows. For instance the finite-chain state with the |+⟩ vacuum appended is a half-line approximate solution. The norm of its missing-bond residual is bounded by its weighted tail at the last site. Duhamel gives convergence for every fixed time. The uniform character tail now gives uniform convergence of f_θ and legitimizes the determinant identity for every p. Configurations agreeing on the first L bits give values differing by at most 2D_L(θ).

There is also an exact statement comparing preparations. At given d and θ, either every tilt 0<p<1 has a mixed one-site state, or every such tilt has a pure one-site state. The continuous minor is the same function for all p, and each of the product measures on the two environments has full support. A nonzero value thus implies a strictly positive integral for every p. If it vanishes identically the integral is zero for every p. Equality of these zero sets does not compare the nonzero values.

## 2. Four environments with computable amplitudes

On all-zero and all-one configurations f=1 and exp(−iθ). With a single 1 at d, f=φ⁺_d. With a single 0 at d, f=exp(−iθ)φ⁻_d. These φ are one-particle row sums exp(−iθh_b)1 with b=+1,−1 and h_b=L₀+b|0⟩⟨0|, where L₀ is the path Laplacian with hopping −1/2, diagonal 1 inside and 1/2 at 0. This follows in finite volume by restricting to the one-particle and one-hole sectors and then passing to the half-line. The initial row sums are bounded solutions, equivalently solutions of the bounded Jacobi evolution on ℓ∞. At these extreme environments the absolute minor is |1−φ⁺_d φ⁻_d|.

Put r=1−2b, E(k)=1−cos k. Diagonalizing the constant-coefficient recurrence gives

\[
 \phi_d^{(r)}=\frac{1-r}{\pi}\int_0^\pi e^{-i\theta E(k)}
 \frac{\{\sin[(d+1)k]-r\sin(dk)\}\cot(k/2)}
 {1+r^2-2r\cos k}\,dk
 +{\bf1}_{r=3}(1+1/r)r^{-d} e^{\,2i\theta/3}.
\]

Details of the spectral representation: the free sine functions v_d=sin[(d+1)k]−r sin(dk) satisfy the boundary recurrence with virtual value u_{−1}=ru₀. Solving the decaying recurrence for z outside [0,2], with w+w⁻¹=2(1−z), |w|<1, gives ⟨0|(h_b−z)⁻¹|0⟩=2w/(1−rw). Its cut yields density 2 sin²k/[π(1+r²−2r cos k)] dk, and the real pole for r=3 has normalized eigenvector √(1−r⁻²)r^(−d), energy −2/3. The eigenpolynomial at d is v_d/sin k. Sum the initial uniform vector first with Abel weight a^j, 0<a<1. The summed v_j is sin k(1−ra)/(1−2a cos k+a²), tending to (1−r)cot(k/2)/2. For fixed d the factors v_d=O(k) control the lower endpoint; at r=−1, v_d vanishes at π and cancellation of the common upper endpoint factors gives an integrable bound. Abel convergence of the bounded initial profiles also follows from the absolutely summable rows of the ℓ∞ exponential series.

## 3. Uniform diffusive scaling and nonvanishing

Fix finite C. For s=d/√θ∈[0,C] the continuous parts of both amplitudes converge uniformly, in the sense that their difference from the following function at the actual s goes to zero,

\[
 F(s)=\frac{2}{\pi}\int_0^\infty e^{-iq^2/2}\frac{\sin(sq)}q\,dq
 =\mathrm{erf}(e^{-i\pi/4}s/\sqrt2).
\]

Indeed the spectral integrand decomposes into A_r(k)sin(dk)+B_r(k)cos(dk). Near 0, A_r=2/(πk)+O(k), B_r=O(1). For r=−1 exactly A=cot(k/2)/π, B=1/π. For r=3 the remainder amplitudes are smooth up to the endpoints after subtracting a smooth cutoff of 2/(πk). The regular portions are o(1) uniformly: the phases −θE(k)±dk have second derivative of order θ on small fixed endpoint intervals (the standard second derivative oscillatory integral estimate), and first derivative of order θ on the middle interval. For the singular portion, restrict first to q=k√θ≤R. Taylor expansion converges uniformly on that compact set, including q=0 via |sin(sq)|≤Cq. On R/√θ≤k≤c<π/2, R sufficiently large compared to C, the phase derivative has magnitude ≥const·θk. Integration by parts bounds the tail by O(R⁻²) uniformly. The same argument works for the limiting quadratic phase. The error-function identity follows by differentiating the Gaussian integral with positive damping, then removing the damping.

For every s≥0, 1−F(s)²≠0. At s=0 this is immediate. For s>0, set z=e^(−iπ/4)s/√2 and a=s²/2. With the principal power,

\[
 1-F(s)=\mathrm{erfc}(z)=\frac{e^{ia}}{\sqrt\pi}
 \int_0^\infty e^{-u}(u-ia)^{-1/2}du .
\]

This follows by continuation of the upper incomplete gamma integral from positive real z². Before multiplication by e^(ia), the integrand lies within one open quadrant, hence the integral is nonzero. Its modulus is strictly less than 1 after division by √π, since |u−ia|>u and ∫e^(−u)u^(−1/2)du=√π. These two inequalities exclude F=+1 and F=−1. By compactness m_C=min_[0,C]|1−F²|>0. The r=3 bound-state term cannot spoil the product: sup_(d≤C√θ) 3^(−d)|φ⁺_d|→0, by splitting d at a fixed large D and using F(0)=0 on the finite part. Thus the true extreme minor has magnitude ≥m_C/2 throughout the region at late times.

## 4. Transfer back to the actual tilted state

Choose L=⌈aθ⌉+1 with a>sinh(1)/(1−log(2)/2). This covers d<C√θ for large θ, and D_L decays exponentially. Require the first L environment sites except d to be 0 in ξ, 1 in ζ. Their joint probability is [p(1−p)]^(L−1). The four amplitudes approach the ones just computed uniformly because of the character-tail bound. The extreme amplitudes are uniformly bounded on this region by the spectral limit and the bounded r=3 term. The minor on the entire event is therefore ≥m_C/4 in modulus at late times. Substitution in the Gram formula gives det ρ≥p(1−p)m_C²[p(1−p)]^(L−1)/32. Absorb the prefactor into the claimed exponential lower bound. For fixed d the scalar 1−φ⁺_d φ⁻_d is entire in θ (bounded one-particle generators on ℓ∞) and tends to 1 along positive real time. Its zeros are isolated. At every real time with nonzero extreme minor, a finite cylinder with positive probability makes the determinant strictly positive by continuity. Combined with the region estimate this gives the fixed-site assertion.
