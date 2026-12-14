# Certified entropy ordering on a continuous finite space-time region

Let the half-line Hamiltonian in units of J be K=n₀+Σⱼ(I−SWAPⱼ,ⱼ₊₁)/2. The initial state of each chain is the uniform product of √(1−p)|0⟩+√p|1⟩. Use p_A=1/2, p_B=1/4. The one-site charge asymmetry is Δ=S(diag ρ)−S(ρ), and G=Δ_A−Δ_B, in nats. For 12≤θ≤20 and 5/4≤λ≤3/2 let d=⌊λ√θ⌋. The certificate tests every real time and every λ in this rectangle. These parameters were selected after inspecting finite-chain data. The proof uses the infinite half-line equations throughout.

## Microscopic enclosures

The supplied half-line integrator was also used for earlier individual-site certificates. It expands the state in the basis of defects relative to the initial spin direction. The retained configurations have Σ of (1+j) over occupied defect positions j at most 60. No term in a column can increase this sum by more than one. The exposed one-shell leakage, local polynomial residual and arithmetic errors bound the norm error against the exact unitary by Duhamel. In this run the time step is 1/16, Taylor degree 14 and grid 2⁻⁴⁶. The integer sparse matrix products and sums in the time step carry overflow checks. At a sample time the trace distance from the true reduced state to its normalized approximate reduction is at most the norm error E: the sine of the angle between the two full state vectors is at most E and partial trace is contractive.

Write the Bloch vector as r and z=Tr(ρZ). Its length and the magnitude of its axial component differ from the approximate values by at most 2E. The moments files enclose m=1−|r|² and z², using that bound before squaring. There are 64 sampled times separated by 1/8, checked for each relevant preparation and both sites in each four-time-unit interval. The approximately solved state never enters the continuum argument outside these nodes.

## Certifying all intervening times

Write F(u)=h((1−√(1−4u))/2), where h is binary entropy. The two one-site entropies equal F(m/4) and F((1−z²)/4). Their monotonicity permits direct interval evaluation after separately enclosing the two moments, with no derivatives of entropy required.

Both moments are expectations of bounded observables on two independent copies: m=4⟨Π_singlet⟩ and z²=⟨Z⊗Z⟩. The Hamiltonian on the two-copy state is K₂=K⊗I+I⊗K. For a bounded self-adjoint O with spectral diameter D and Q=K₂−2pI, the fourth derivative of its expectation has absolute value at most
$$
\frac D2\sum_{j=0}^4 {4\choose j}
   \sqrt{\langle Q^{2j}\rangle\langle Q^{8-2j}\rangle}.
$$
Subtracting the midrange from O bounds its norm by D/2, and the binomial commutator expansion and Cauchy–Schwarz give the expression. All moments are in the initial vector. On a single copy K−p has zero bulk action on the initial product and each further application extends the affected interval by at most one site. Consequently ||(K−p)^k Ω_p|| for k≤4 and their inner products are obtained exactly on four spins, in the ratio representation relative to the initial amplitudes. Tensor independence gives the two-copy moments by the binomial convolution of the one-copy moments. The rational upper bound for D=1 is 10.054916 for A and 11.689364 for B. The observable diameters are 4 for m and 2 for z².

Divide each constant-site segment into blocks of width 1/2. A block has four sample nodes at normalized positions 1/8,3/8,5/8,7/8. The uniform interpolation error in any of the moments is at most its fourth-derivative bound times (1/2)⁴(105/4096)/24, from the product of the four node distances. Indeed the normalized product is (y²−9/64)(y²−1/64) with y=x−1/2 and maximum absolute value 105/4096. For eight closed subintervals per block we enclose the cubic interpolant by the convex hull of its four Bernstein coefficients. Each coefficient is an exact linear combination of the four interval data. Adding the uniform remainder, then evaluating the two entropy intervals using rational square-root and logarithm bounds, yields fan_cells.csv. At θ=16 the two lattice paths jump. The left and right constant-site intervals are certified separately, including their endpoints. On either side the extreme λ values give neighboring integers, and every intermediate λ chooses one of those two sites. At θ=0, G=h(1/2)−h(1/4)>0. For every fixed site seen in the fan, the finite-time negative sign therefore entails an earlier zero of its continuous gap.

## A four-copy experimental upper bound

The same points provide a linear witness that suffices to certify a negative mean entropy difference. For each preparation let m=1−|r|² and z²=⟨Z⟩² as above. Set γ=4 log(31)/15, c=h(1/32)−31γ/256 and define
$$
 W=c-(\log2)m_A+\gamma m_B-\tfrac12 z_A^2+(\log2)z_B^2.
$$
Then G≤W for arbitrary pairs of qubits. For diagonal entropy, expand h((1−|z|)/2)=log 2−Σₖ₌₁^∞ z²ᵏ/[2k(2k−1)]; its first term and the chord in z² give the upper and lower bounds. State entropy as a function of m is concave, with lower chord m log 2 and upper tangent of slope γ at m=31/256. Concavity follows from F′(u)=2∫₀¹[1−z²+4uz²]⁻¹dz. Combining these four inequalities gives the displayed result. The two observables may be measured simultaneously on each pair, by resolving the singlet, the symmetric one-excitation triplet, and equal-bit outcomes.

For the uniform-time mean on either extreme λ, the cubic quadrature weights in each half-unit time block are (13,11,11,13)/48. Integrating the absolute interpolation product on the normalized block gives 17/4096, so the error is at most 17 sup|W⁽⁴⁾|/1572864. The A and B witness operators have spectral diameters 4 log 2 and 4γ respectively, which gives the displayed error column in fan_summary.csv. A single independent experimental shot uses two copies of each preparation at the same chosen time and site. With independent shots uniformly sampling time on the path and ideal preparation/readout, the upper statistical error of the sample mean at confidence 1−β is at most 4(log 2+γ)√[log(1/β)/(2N)]. This estimates W, while the microscopic certificate directly bounds G.

## Reproduction

Run the following from this directory with Python 3, NumPy and SciPy.

```sh
OPENBLAS_NUM_THREADS=1 python certify_ray_mean.py
python certify_fan.py
```

To check the aggregate two-copy witness from the tabulated microscopic enclosures using an independent, weaker second-derivative midpoint bound, run `python certify_ray_mean.py --verify`. This computes the exact row bound for a local ten-spin double commutator in curvature.py. The stronger fourth-order summary and the uniform entropy enclosures come from certify_fan.py. The microscopic kernel and rational entropy arithmetic are included. The finite rectangle concerns the original interacting infinite chain; extension to unbounded distances or times requires additional information.

The separate randomized-estimator.md gives a direct unbiased measurement of the mean G when the witness lacks contrast or the full value is of interest.

## Opposite signs and a moving spatial interface

The same node and interpolation method, applied to every site 3 through 29, certifies the following for every real θ between 12 and 20. Throughout d=⌊λ√θ⌋, 1≤λ≤7/4, the entropy gap satisfies G≤−0.05991680 nats. At d=⌊3√θ⌋ it satisfies G≥0.08732802 nats. Thus between these sites there are adjacent spins with a negative and a nonnegative gap (and adjacent spins with a nonpositive and a positive gap, potentially the same adjacent pair). Spatial monotonicity is unnecessary. For every d≥⌊(9/2)√θ⌋ the stronger tail statement G≥0.03737115 holds. The signs refer to all integer sites in each set. The time interval and coefficients of √θ were chosen after exploratory calculations. These bounds place a spatial change of sign at every time in this finite interval. They do not assert a propagation exponent. In the more restricted band 5/4≤λ≤3/2 the earlier, stronger uniform negative margin also applies.

For the analytic tail, label defect configurations by their rightmost defect site R in coordinates aligned with the initial spin. Assign R=0 to the vacuum. Hopping from a site carrying the rightmost defect to the empty site on its right is the sole term that increases R, and has norm at most 1/2: it is −1/2 times an injective partial permutation on the configuration basis. Its adjoint decreases R. All other terms preserve R, including the boundary field. Conjugating K by exp(μR) and bounding the anti-self-adjoint part (or differentiating the weighted norm in finite volume and then passing to the half-line) gives ||exp(μR)Ψ(θ)||≤exp(|θ|sinh μ). The probability that site d is orthogonal to the initial spin is at most exp(−2μd+2|θ|sinh μ). Its one-site trace distance from the initial pure spin is therefore at most exp(−μd+|θ|sinh μ). For μ=1, d≥30 and θ≤20 this is smaller than 1/400, using sinh 1<6/5 and exp(6)>400. Binary-entropy continuity at trace distance ε and contractivity under dephasing give G≥h(1/2)−h(1/4)−3h(ε). The resulting strict lower bound in outer_verify.py is 0.07838543 nats for the entire infinite tail.

At fixed d=9 the microscopic moments give the following three disjoint brackets, each of which contains at least one zero of G by continuity. Crossing direction refers to the signs at the endpoints.

| Bracket in θ | Left sign | Right sign |
|---|---|---|
| (251/16, 253/16) | + | − |
| (267/16, 271/16) | − | + |
| (291/16, 295/16) | + | − |

The individual entropy enclosures are in recross.csv. These three are lower bounds on the number of distinct crossings; they are not uniqueness assertions.

To reproduce the larger rectangle, the tail bound, and the recrossing brackets, run the following in this directory.

```sh
OPENBLAS_NUM_THREADS=1 python outer_samples.py
python outer_verify.py
python recross.py
```

The per-cell lower bound can be weaker than the sign even when a node is certifiably positive. The exploratory intervals in interface_summary.csv include inconclusive cases with bounds of opposite sign. Only the one-sided bounds above imply the stated signs.

## Refinement at the sites with small positive margins

The coarse open-node interpolation has its largest remainder at the ends of its blocks. To check sites 10,11,12,15,16,17 and 18 more tightly, refined_samples.py runs the half-line residual arithmetic at cutoff 66 and includes padding nodes before θ=12 and after θ=20. It computes the mixedness coordinate s=√(1−|r|²) of the numerical reduction. In the notation of the microscopic bounds, squared fidelity of the full polynomial state with the true vector is at least 1−E². Fidelity increases under partial trace. For qubits the squared fidelity equals (1+r·r′+ss′)/2, so the two extended unit Bloch vectors (r,s) and (r′,s′) differ by at most 2E. Bounding s itself within this distance before squaring considerably tightens the determinant estimate near a pure spin. The original axial-moment bound is maintained.

The four interpolation nodes now slide in increments of 1/8. On each evaluation interval only the central portion of the stencil is used, which in normalized units is x∈[3/8,5/8]. There the absolute node product is at most 9/4096. Its maximum follows by putting y=x−1/2 in the product given above. Adaptive subdivision only changes the Bernstein polynomial enclosure and the entropy evaluation on a cell. Every evaluated interval lies in a fixed-site domain with the same fourth-derivative bound. The original data and wider enclosures are retained. To reproduce, run `python refined_samples.py` followed by `python refined_verify.py`.

Combining the refinements and the exponential tail establishes a uniform positive exterior: for every integer d≥10 and every real θ∈[12,20], G≥0.00181466 nats. The weakest certified site is d=16. The certificate therefore places the outermost simultaneously reversed site at d≤9 throughout this full window. Run `python check_outer.py` to verify coverage of the entire interval for each finite site and combine with the analytic tail; outer_positive.csv records the 20 finite-site bounds and the bound for all sites d≥30. The much larger lower margins on selected outer paths remain valid.

## Exactly three simple time crossings at d=9 on [12,20]

The gap is strictly decreasing on [31/2,255/16], strictly increasing on [133/8,137/8], and strictly decreasing on [145/8,149/8]. The respective derivative enclosures are [−0.08024699,−0.00357850], [0.00864097,0.05920455] and [−0.09128656,−0.02515697] in nats per unit θ. On each of the four complementary time intervals the entropy gap itself has a certified constant strict sign, alternating +,−,+,−. Combined with the opposite endpoint signs in recross.csv this proves exactly three simple zeros on the full [12,20]. It does not count earlier or later zeros.

Here is the derivative check. Put H(m)=h((1−√(1−m))/2) and r=√(1−m). Then H′(m)=atanh(r)/(2r), with limiting value 1/2 at r=0. This is decreasing in m, by the positive series of atanh(r)/r. In every derivative cell the true spectra are certified away from m=0. Thus G′ is evaluable by interval arithmetic from m, z² and their first derivatives using the ordinary chain rule. Both first derivatives come from differentiating cubic polynomials through the four microscopic nodes, with a rigorously integrated remainder.

On the normalized stencil [0,1], let Lᵢ be the four Lagrange cardinal cubics and xᵢ∈{1/8,3/8,5/8,7/8}. The derivative error at x annihilates cubics; Taylor's integral remainder gives the Peano kernel
$$
 \mathcal K(x,u)=\tfrac12(x-u)_+^2-\tfrac16\sum_i L'_i(x)(x_i-u)_+^3.
$$
The error in the physical-time derivative is bounded by the uniform physical fourth-derivative bound multiplied by (1/2)³ and the integral of |𝒦| in u, because the stencil has physical duration 1/2. The kernel vanishes outside [1/8,7/8] when x is in [3/8,5/8]. The verifier partitions u at multiples of 1/32. Away from u=x it bounds the absolute kernel by the largest absolute coefficient of its exact tensor Bernstein polynomial on each (x,u) rectangle. A rectangle intersecting the diagonal bounds the first positive-part square by its range from zero to the maximum square. Summing the bounds times their cell widths encloses the integral. A separate valid bound follows immediately by Taylor expansion about x, bounding each fourth-order nodal error individually. The verifier takes the smaller of the two. Node uncertainties are propagated separately in the derivative of the Lagrange interpolant. Every branch that changes subdivisions checks the union still covers the full interval, and every sign decision is an outward rational interval.

Use `python root_samples.py`, `python unique_roots.py`, and optionally `python root_locations.py`. The sign and derivative data are in root_cells.csv. Tight root brackets and the signed endpoint bounds are in root_locations.csv.
