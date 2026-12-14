# Pointwise lower floor on local mixedness inside every strict interior ballistic cone

For the actual tilted-product preparation 0<p<1 in the same half-line field quench, fix 0≤v<1. There are positive constants Cₚ,ᵥ and tᵥ such that
$$
 \det\rho_{p,d}(t)\ge e^{-C_{p,v}|t|}\qquad
 (|t|\ge t_v,\quad 0\le d\le v|t|).                                  \tag{1}
$$
Every site and every time in the indicated region is included. Hence even an isolated sequence of times with determinant exp(−t log t), for example, is excluded in this region. The stronger typical-time bound in imaginary-time-local-mixedness.md serves a different purpose.

### A collision with one site inside and the other outside the cone

Take t>0. Use the actual configuration amplitudes, the one-particle propagator U(t), the adjacent-pair source Bₐ(s) and the identity from new-round/purity/collision.md. For x>d,
$$
 h_{d,x}(t)=-i\int_0^t\sum_{a\ge0}
 [U_{d,a}(u)U_{x,a+1}(u)-U_{d,a+1}(u)U_{x,a}(u)]B_a(s)\,ds,\quad u=t-s.
$$
The real-time source satisfies, with absolute C≥1 and r=2a+2,
$$
 |B_a(s)|\le C e^{Cs}(Cs)^r/r!,\qquad
 |B_0(s)+s^2/2|\le C e^{Cs}s^3.
$$
Indeed the one- and two-particle generators on bounded functions have absolute row sums ≤5, and Leibniz bounds each coefficient in the source's Taylor expansion by C^(k+1)/k!. Its first 2a+2 Taylor coefficients vanish by the hopping-distance calculation in the collision identity. The leading coefficient at a=0 is −1/2. The exact image propagator is
$$
 U_{ij}(u)=e^{-iu}[i^{i-j}J_{i-j}(u)-i^{i+j+1}J_{i+j+1}(u)].
$$

Let x=⌈At⌉ with A≥8 a sufficiently large *fixed* constant depending on v; put m₀=x−1,
$$
 F_n(u)=n!(2/u)^n J_n(u),\qquad
 D_x=\frac{t^{x+2}}{2^{x-1}(x+2)!},\qquad S_x=F_{m_0}(t)D_x .
$$
We prove, with Cᵥ independent of sufficiently large A,
$$
 \left|h_{d,x}(t)-i^x e^{-it}S_x U_{d,0}(t)\right|
 \le S_x\,[C_v A^{-1}t^{-1/2}+o_v(t^{-1/2})].                      \tag{2}
$$
For each fixed A the little-o is uniform in d≤vt. The chosen order-dependent factor Fₘ₀(t) is essential at x proportional to t.

Three estimates used in (2) are as follows.

1. **High orders.** For n≥x/2−2 and 0<u≤t, 0<Yₙ(u)=Jₙ₊₁(u)/Jₙ(u)≤u/n and Yₙ₊₁≤Yₙ. The Riccati equation Y′=1−(2n+1)Y/u+Y², its initial slope 1/(2n+2), and the barriers 0 and u/n prove the assertions for u≤n/2 by first contact, including comparison in n. Consequently 0<Fₙ≤1, Fₙ≤Fₙ₊₁, and −(log Fₙ)′=Yₙ≤C/A. Hence for m=x−a−1 with 0≤a≤x/2,
$$
 F_m(u)\le F_{m_0}(t)e^{Cs/A},\quad
 1\le F_{m_0}(u)/F_{m_0}(t)\le e^{Cs/A},\quad
 F_{m_0}(t)\ge e^{-Ct/A}.
$$
Since all higher Bessels have ratio at most C/A, the absolute values of both Uₓ,ₐ and Uₓ,ₐ₊₁ are bounded by 2Fₘ(u)(u/2)^m/m!. At a=0 the entire Uₓ,₀ has an extra factor C/A, and the reflected Bessel in Uₓ,₁ an extra factor (C/A)³ relative to Jₓ₋₁. For arbitrary m≥0 all orders n≥m satisfy |Jₙ(u)|≤(u/2)^m/m!: use the Poisson integral |Jₙ(u)|≤(u/2)^n/n! when u≤2(m+1), and |Jₙ|≤1 when u≥2(m+1).

2. **Inner propagators.** Choose δ=(1−v)/10. When a,s≤δt and d≤vt, U𝑑,ₐ(t−s), U𝑑,ₐ₊₁(t−s), and their first time derivatives are Oᵥ(t⁻¹ᐟ²). The integral for integer Jⱼ(u) has phase jφ−u sinφ. In the indicated ranges the absolute orders in the images, including a fixed shift of one, are at most (1−cᵥ)u. The two stationary points are uniformly nondegenerate on this compact range of order-to-time ratios; the same stationary-phase estimate applies after a time derivative. On the other hand,
$$
 |U_{d,0}(t)|=(J_d(t)^2+J_{d+1}(t)^2)^{1/2}\ge c_v t^{-1/2}.
$$
Indeed in the same integral for both orders keep the phase for d and put e^{iφ} into the amplitude for d+1. The leading terms are a common factor √[2/(πt sinφ₀)] times cos ψ and cos(ψ+φ₀), with φ₀=arccos(d/t), up to an inconsequential convention for the sign of ψ. The squared cosines sum to at least 1−|cosφ₀|≥1−v. The stationary-phase remainders are oᵥ(t⁻¹ᐟ²), uniformly. Outside a,s≤δt use |U|≤1.

3. **Time convolution.** For s/t distributed as Beta(r+1,m+1), expansion of the exponential yields
$$
 \mathbb E\,e^{Bs}\le[1-Bt/(m+r+2)]^{-(r+1)}
$$
when the bracket is positive. Multiplying by s^k changes the estimate by the beta moment t^k(r+1)⋯(r+k)/[(m+r+2)⋯(m+r+k+1)] and replaces r by r+k in the expectation. These formulas follow by integrating monomials before summing. In the application m+r+2=x+a+3 and B is bounded by an absolute constant independent of A. Taking A sufficiently large makes the exponential factor at most 2^(r+1). For fixed r, every additional power of s thus costs O(1/A). A tail restriction s>δt can be paid for by e^(−δt) upon replacing B by B+1.

**Assembling the expansions.** For 1≤a≤x/2 use estimates 1 and 3 with r=2a+2, m=x−a−1. The integral of the absolute source and the outer propagator, divided by Sₓ, is bounded by C(C′/A)^a. Indeed without e^(Bs) its a-dependent factorial ratio is (x+2)!/(x+a+2)!, its additional time power is t^a, and the remaining constants grow at most geometrically in a. With a≤δt, use also the inner bound Cᵥt⁻¹ᐟ² over s≤δt and the e^(−δt) tail over later s. For a>δt sum the geometric tail. Altogether the a≥1 terms so far are bounded by Sₓ[Cᵥt⁻¹ᐟ²/A+Oᵥ(e^(−cᵥt))].

For x/2<a<x use the absolute factorial bound of estimate 1 and the same beta integral; losing Fₘ₀(t) costs at most exp(Ct/A). The geometric sum starting at x/2 absorbs it. For a≥x use |U|≤1 and the estimate C exp(Ct)∑ₐ≥ₓ (Ct)^(2a+2)t/(2a+3)!. After division by Dₓ its first term is bounded by a polynomial in t,x times exp(Ct)(C′t/x)^x, since (x+2)!/(2x+3)!≤x^(−x−1), and the remaining series is geometric when A is large. This also absorbs the loss exp(Ct/A). All these tails are o(Sₓ t⁻¹ᐟ²).

At a=0 the Uₓ,₀ term and the reflected term in Uₓ,₁ have the extra powers of C/A above. Use the inner and beta bounds for their partners. Replacing B₀(s) by −s²/2 gives another Oᵥ(Sₓ t⁻¹ᐟ²/A) by the extra power of s, plus exponentially small tails. The remaining integral normalized by i^x Sₓ is exactly the expectation under s/t∼Beta(3,x) of
$$
 e^{-i(t-s)}U_{d,0}(t-s)\,F_{m_0}(t-s)/F_{m_0}(t).
$$
On s≤δt the first factor changes from its value at zero by at most Cᵥt⁻¹ᐟ²s. The ratio changes from one by at most (Cs/A)exp(Cs/A). The beta-moment bounds put both changes within Cᵥt⁻¹ᐟ²/A; the s>δt tails are exponentially small. This proves (2).

Choose A large enough in terms of cᵥ,Cᵥ from (2). Then |h𝑑,ₓ(t)|≥cᵥ Sₓ/√t. Since x=⌈At⌉, Fₓ₋₁(t)≥exp(−Ct/A), and (x+2)!≤(x+2)^(x+2), this implies |h𝑑,ₓ(t)|≥exp(−Cᵥt) for all sufficiently large t, uniformly at every interior site.

### Passing from the collision to actual single-site entanglement

For real time fₜ(η), agreement of two configurations up to the first L bits gives a uniform amplitude difference bounded by 2ε_L with ε_L=∑_{k>L}(√2 t)^k/k!. Indeed the successive finite-chain Duhamel estimate in L²(μ₁ᐟ₂) is tᵏ/k!; the supremum norm over k binary sites costs at most 2^(k/2). Also |fₜ(η)|≤C exp(√2 t), uniformly. The two-cylinder construction in the proof of (5) of imaginary-time-local-mixedness.md now uses x rather than d+1, with L=⌈Bt⌉>x. The error in its minor is at most C exp(√2 t) ε_L, because products are now complex. Choosing B large enough compared with A and Cᵥ makes this at most half the just-proved lower bound on |h𝑑,ₓ(t)|: for B>2√2, ε_L≤2(e√2/B)^L. The event has probability p(1−p)^(2L−3), so the real-time Gram determinant gives (1). Negative times follow by conjugation. Compactness in p shows that the constants in (1) may be chosen simultaneously for the two original tilts.

The same rare cylinder also gives a local-measurement protocol which can entangle d with an exterior spin near At by postselection. Formula (1) itself concerns the actual *unconditioned* single-site state; choosing the rare event only estimates a positive integral from below. It does not determine the phase of its coherence or the sign of the entropy-asymmetry difference.
