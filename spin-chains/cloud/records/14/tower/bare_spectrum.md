# Exact spectral weight of the explicitly constructed bare edge strings

This result applies to the actual two tilt parameters, via a finite-support realization of the thermodynamic preparation. Put the tilted spin on sites 0,…,N−1 and the physical |0⟩ vacuum beyond. Denote this vector by Ω_(p,N). For any fixed finite time and fixed local observable, its limit agrees with the uniformly tilted half-line quench by locality. The tilted infinite GNS representation and the finite-physical-excitation Hilbert space should not be identified. This is a statement about one explicit collection of eigenstates of the *half-line* Hamiltonian (open end at 0); it does not classify the full localized or scattering spectrum.

Let P project onto the closed span of the mutually orthogonal normalized bare k-strings Φ_k, k≥2. The projection commutes with the Hamiltonian. The gap variables in the ordered coordinates for Φ_k have real amplitude factors r_i=(2i−3)/(2k−1), 1≤i≤k. With G_k=∏(1−r_i²), the normalized signed amplitudes are √G_k∏r_i^{g_i}. Their signs are essential. The total mass is S_N(p)=||PΩ_(p,N)||²=Σ_(k=2)^N w_(N,k), where
\[
 w_{N,k}=(1-p)^{N-k}p^k G_k
 \left([z^{N-k}](1-z)^{-1}\prod_{i=1}^k(1-r_i z)^{-1}\right)^2 .
\]
This follows by summing all gap patterns with Σg_i≤N−k. There is a negative r_1, but r_1=−r_2 so their two factors combine to (1−r_2² z²)⁻¹, which has positive coefficients. Exact integer recurrence and 90-place outward enclosures for the total weight are in tower_mass.py/bare_weight.csv.

Define I(z)=∫₀¹−log(1−zu)du=1+(1−z)log(1−z)/z for 0<z<1. Let z_p be the unique root
\[
 \log[4p/(1-p)]+2\log z+2(1-z)\log(1-z)/z=0 .
\]
For p=1/4,1/2, as N tends to infinity,
\[
 -N^{-1}\log S_N(p)\longrightarrow \gamma_p=\log[z_p^2/(1-p)]>0 .
\]

**Uniform upper exponential bound.** Write B_(N,k) for the coefficient inside brackets. Its coefficients are nonnegative. For any fixed 0<z<1,
\[
 B_{N,k}\le z^{-(N-k)}(1-z)^{-1}\prod_i(1-r_i z)^{-1}.
\]
As k→∞, k⁻¹Σ−log(1−r_i z)→I(z) (smooth Riemann sums). Also k⁻¹log G_k→C=∫₀¹log(1−u²)du=2log2−2. For the latter use r_i=1−2(k−i+1)/(2k−1): the sums of log(1−r_i) are log-factorial sums (Stirling), while log(1+r_i) is integrable with an ordinary bounded Riemann sum. At z=z_p the coefficient multiplying k in
\[
 N[\log(1-p)-2\log z]+
 k[\log(p/(1-p))+C+2I(z)+2\log z]+o(k)
\]
vanishes. Because the o(k) remainder depends on k only for this fixed z, its maximum over k≤N is o(N), including finitely many small k. Summation multiplies the bound by at most N.

**Matching lower bound.** Choose k/N→α=−z_p/log(1−z_p) in (0,1). The generating series without (1−z)⁻¹ defines, at 0<z<1, a normalized product distribution for the total holes H. Sites 1 and 2 together contribute twice a geometric variable of ratio r_2²z²; all other sites contribute independent geometric variables of ratios r_i z. The number of holes divided by k converges in probability to m(z)=∫ zu/(1−zu)du=zI′(z), since each variance is bounded at fixed z and the means are Riemann sums. Since (1−α)/α=m(z_p), take any z<z_p and a small η>0 with m(z)+η<m(z_p). With probability tending to 1 the total is between k(m(z)−η) and N−k. The sum of coefficients up to N−k thus has lower exponential rate at least I(z)−(m(z)−η)log z per k. Send η to zero then z up to z_p to match the upper rate. This argument concerns cumulative coefficients and does not need a local central limit theorem or a claim about a unique maximizing integer.

The left side defining z_p is strictly increasing since its equivalent form is log(p/(1−p))+C+2I(z)+2log z. For both p values its sign changes inside (0,1), and γ_p>0 follows for example from the verified brackets z_(1/4)∈(0.96,0.98), z_(1/2)∈(0.77,0.78). Approximate constants in this order are γ=0.2240200363 and 0.1779561668; α≈0.279705 and 0.521390. These exponential rates concern the **sum over all** string lengths, including k proportional to N.

At time t, ||P exp(−itK)Ω_(p,N)||²=S_N(p). Removing this projection and renormalizing changes any expectation of operator norm ≤1 by at most 2√S_N(p) (pure-state trace-distance identity). Local entropy gaps can consequently be compared by qubit entropy continuity. The exclusion is uniform in t for this projection and in the detector location. Transferring an arbitrary late-time claim about the *remainder* back to the thermodynamic quench still requires an appropriate locality/volume limit. A bound string coexisting with other excitations or dressed by the tilted background is not removed by P.
