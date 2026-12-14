# Dimension-independent reduction to energy differences of size d⁻²

Fix the compact triangular window of half width L=d²/8, center t₀=5d²/8, mass one, and W_d from the report. Corollary: for the purpose of certifying this particular time-averaged reversal test, pairs of two-copy energies separated by more than 16Λ/d² can be suppressed, with total absolute error at most C/Λ, C=3 ln(2)/π. There is no dimension-dependent sum of absolute spectral weights.

**Time kernel.** Use the ordinary angular-frequency convention, sinc(x)=sin(x)/x. The probability density m(x)=3 sinc(x/2)^4/(4π) has Fourier transform supported in [−2,2]. The transform of sinc(x/2) is a constant times the indicator of [−1/2,1/2]; convolution four times gives the support. Plancherel or the square of the tent transform gives ∫sinc(x/2)^4 dx=4π/3. Its first absolute moment is
\[
  \int |x|m(x)\,dx=6\log 2/\pi .
\]
Indeed ∫₀^∞ sin⁴(y)/y³ dy=(1/2)∫₀^∞ (sin⁴y)''/y dy
=∫₀^∞ [cos(2y)−cos(4y)]/y dy=log 2; the final identity follows by adding exp(−ε y) and letting ε decrease to zero. All boundary terms in the two integrations by parts vanish.

Set m_b(x)=bm(bx), b=Λ/L, and replace w by w*m_b. For the triangle, ||w'||₁=2/L. The translation estimate for a function of bounded variation then gives
\[
 \|w-w*m_b\|_1\le\int (2/L)|x|m_b(x)\,dx
      =12\log 2/(\pi\Lambda).
\]
For all real time, each u=|⟨S⁺⟩|² lies in [0,1/4], thus |u_B−u_A|≤1/4. The corresponding scalar time averages differ by at most C/Λ. The smoothed time kernel is no longer compact, so the smoothed average alone is not used as an in-window witness; its lower bound is transferred back to the original compact average by the preceding error.

For the finite chain use the exact spectral sum from challenge-bridge/bridge.md. The mollification multiplies each term by the Fourier transform of m at (E_a−E_b)L/Λ, which vanishes for |E_a−E_b|>2Λ/L. Consequently this **smooth** band, not a sharp spectral projection, suffices. In particular, taking N_d=⌈3d²⌉ and writing the resulting finite smoothed matrix sum as Q_(d,Λ) gives
\[
 |W_d-Q_{d,\Lambda}|\le O(e^{-c d^2})+3\log(2)/(\pi\Lambda).
\]
First compare the compact time window in infinite and finite volume and only then broaden the finite-system kernel. This avoids applying a finite-time cutoff estimate at uncontrolled times.

**Precisely equivalent with a margin.** The sufficient condition liminf_d W_d>δ_c holds if and only if for some fixed finite Λ>0 we have liminf_d Q_(d,Λ)>δ_c+C/Λ. The reverse implication follows by the displayed bound; in the forward direction choose 2C/Λ strictly smaller than the margin. Thus it is sufficient to estimate a fixed scaled strip about zero Bohr frequency, for a bandwidth parameter selected independently of d. This is a statement about signed two-copy weights and energy differences. A one-copy density of states near zero absolute energy does not determine it. No uniform lower bound on these signed weights in the actual quench has been proved.

With Λ=64 the upper error is 0.010343 or smaller. Such bounds remain useful at arbitrarily large d; the finite value of d fixes whether this scaled band is already spectrally narrow in practice.

## Stronger bound from time symmetry and an optimized spectral window

The normalized triangle has distributional second derivative consisting of three atoms with weights +1/L², −2/L², +1/L²; its total variation is 4/L². For an even smoothing kernel m of variance σ², the symmetric second difference is the convolution of the second derivative with (|z|−|x|)₊, whose integral is z². Including the factor 1/2 when averaging the two translations gives
\[
 |W_{d,N}-Q_{d,N,\Lambda}|\le \sigma^2/(2\Lambda^2).
\]
The sinc⁴ kernel above has second moment 3, since ∫_ℝ sin⁴y / y² dy=π/2, giving 3/(2Λ²).

For the same spectral support [−2,2], take the unitary Fourier inverse a of φ(k)=cos(πk/2) on [−1,1], zero elsewhere, and use m(x)=|a(x)|². The normalized φ has zero boundary values. Plancherel gives ∫m=1 and σ²=||φ'||²=π²/4. As the lowest Dirichlet eigenfunction, φ minimizes this variance among normalized H¹₀([−1,1]) amplitudes. The assertion concerns this class of squared kernels and the present variance estimate, rather than the exact worst-case convolution error amongst all filters. This gives the sharper final bound
\[
 |W_d-Q_{d,\Lambda}|\le E_{A,d}+E_{B,d}+\pi^2/(8\Lambda^2),
\]
with the same support |E_a−E_b|≤16Λ/d². Here E_p,d is the original unbroadened finite-volume error from bridge.md. Write the cosine-kernel multiplier as the autocorrelation of φ. For |s|≤2 it is (1−|s|/2)cos(π|s|/2)+sin(π|s|/2)/π, and it vanishes outside; this determines the exact finite spectral sum without further integration.

Example: for d=6 use N=108 and Λ=48. The given rational certificate yields 0.05525898<W₆<0.06252003, the finite-volume errors total less than 10⁻¹⁶ (use the explicit expression from bridge.md), and π²/(8·48²)<0.000536. Even after both transfers the cosine-filtered finite spectral sum exceeds 0.05472298. At this distance the bandwidth is still large on the scale of one exchange. Its narrowing proportional to d⁻² is an asymptotic statement; the values here do not certify an infinite-distance lower bound.

A simple obstruction to a positivity-only proof: for one qubit initially in |0⟩, evolution under σ_x/2 gives u(t)=sin²(t)/4=(1−cos 2t)/8. The Fourier weights at both nonzero frequencies are negative even though u(t)≥0 pointwise. The interacting XXX result cannot follow merely by counting energy-level pairs in the strip; the initial-state and observable matrix elements matter.
