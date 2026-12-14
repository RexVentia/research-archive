# How rapidly can a fixed spin purify in real time?

Use dimensionless time t and the original infinite half-line Hamiltonian K=n₀+∑(I−SWAP)/2 with its field coefficient equal to one. The initial state Ωₚ is the spatially uniform product with up-spin probability p, 0<p<1. Write ρₚ,𝑑(t) for the state of site d, yₚ,𝑑(t)=Tr(n𝑑ρₚ,𝑑(t)) and Dₚ,𝑑(t)=det ρₚ,𝑑(t). The two eigenvalues have product D, and the linear entropy is 2D. For real time the local von Neumann entropy is at least 2D, since −log x≥1−x.

**Long-time theorem.** For fixed d and T≥2,
$$
 \int_{\mathbb R}\frac{T\,dt}{\pi(t^2+T^2)}\log\frac1{D_{p,d}(t)}
 \le C_{p,d}\sqrt{T\log(2+T)}.                                      \tag{1}
$$
The same estimate with right side Cₚ√T holds for either one-site physical population yₚ,𝑑 or 1−yₚ,𝑑, uniformly in d. Thus on every late dyadic window [T,2T] the proportion of times with Dₚ,𝑑≤exp(−a(T)) is at most 5πCₚ,𝑑√(T log(2+T))/a(T). In particular at any fixed finite list of sites and simultaneously for the *actual* tilts p=1/4 and 1/2, the proportion of times at which any determinant is at most exp(−T^α) tends to zero for every α>1/2. Jensen also gives a lower bound exp(−5πCₚ,𝑑√(T log(2+T))) on the window mean determinant. These respect arbitrary isolated deep troughs, decay at power-law rates, or approach to an impure diagonal. The two entropy asymmetries can vanish at different rates or agree while both local states remain mixed.

### 1. From a positive observable to imaginary time

If H≥0, Ψ has norm one and P is a projection, choose a unit vector v parallel to P exp(−TH)Ψ when this vector is nonzero. The bounded scalar analytic function f(z)=⟨v,P exp(−izH)Ψ⟩ on Im z<0 attains magnitude ‖P exp(−TH)Ψ‖ at z=−iT and satisfies |f(t)|≤‖P exp(−itH)Ψ‖. The half-plane Poisson inequality for log|f| gives
$$
 \int_{\mathbb R}\frac{T\,dt}{\pi(t^2+T^2)}
 \log\frac{1}{\|P e^{-itH}\Psi\|^2}
 \le -\log\|P e^{-TH}\Psi\|^2.                                    \tag{2}
$$
One may first use the bounded subharmonic functions log(|f|+ε) and let ε decrease to zero. On [T,2T] the kernel is at least 1/(5πT). The two-copy Hamiltonian is H=K⊗I+I⊗K, the initial vector is Ωₚ⊗Ωₚ and P projects onto the singlet of the two spins at d. Its real-time expectation equals Dₚ,𝑑. The proof of (1) amounts to giving a lower bound on its *unnormalized* imaginary-time expectation.

### 2. A polynomial imaginary-time two-particle signal

In the physical configuration representation L²(μₚ) with Bernoulli product measure, Ωₚ=1. The finite-volume semigroup e^(−sK)1 equals the average of exp(−∫₀ˢη₀(u)du) over the exchange process started at η. Each edge's rate-1/2 Poisson clock swaps the endpoint labels. These formulas extend to the infinite chain by exhaustion. For a fixed observation time, any discrepancy caused by the far boundary requires a clock path reaching it from site 0. Nearest-neighbour Poisson paths have summable tails. On local cylinder functions convergence also holds for the conservative exchange dynamics and its bounded potential. The associated semigroup in L²(μₚ) is the contraction semigroup of the nonnegative exchange generator plus n₀. Denote the resulting bounded configuration function by fₛ(η), with 0≤fₛ≤1. It obeys fₛ(∅)=1.

With a single physical particle initially at j set gⱼ(s)=fₛ({j}), and for a pair define hᵢⱼ=fₛ({i,j})−gᵢgⱼ. The one-particle generator K₁ has bulk diagonal 1, endpoint diagonal 3/2 and hopping −1/2. With bⱼ=(j,j+1), the exterior sum K_F of two copies of K₁ on ordered distinct pairs satisfies K₂=K_F−∑ⱼ|bⱼ⟩⟨bⱼ|. Direct subtraction of the two heat equations at adjacent sites gives
$$
 -h_{i,j}(s)=\frac12\int_0^s\sum_{r\ge0}
 (e^{-(s-u)K_2})_{(i,j),b_r}\,[g_r(u)-g_{r+1}(u)]^2\,du.           \tag{3}
$$
All terms are nonnegative. The two heat semigroups have nonnegative entries in the ordered chamber, and the Duhamel comparison for the diagonal subtraction gives e^(−vK₂)≥e^(−vK_F) entrywise. Bounded particle-sector generators justify the same identities on bounded functions by their absolutely convergent expansions. At a fixed d the first nonconstant Taylor coefficient of g𝑑 occurs at degree d+1 since K₁1=δ₀ and the shortest 0-to-d hopping path has d steps. Explicitly g𝑑(u)=1−2^(−d)u^(d+1)/(d+1)!+O𝑑(u^(d+2)). Thus ∫[g𝑑−g𝑑₊₁]² over any sufficiently small compact interval at positive u is strictly positive.

The spectral representation of K₁ consists of the normalized sine functions (2/π)^(1/2) sin((j+1/2)k), 0<k<π, with eigenvalue 1−cos k. Orthonormality and completeness are the usual half-integer sine transform. At b𝑑=(d,d+1), the diagonal heat kernel of K_F is
$$
 (2/\pi)^2\!\!\int_{0<k<q<\pi}
 e^{-v(2-\cos k-\cos q)}
 \left|\det\!\begin{pmatrix}
 \sin((d+1/2)k)&\sin((d+1/2)q)\\
 \sin((d+3/2)k)&\sin((d+3/2)q)
 \end{pmatrix}\right|^2\,dk\,dq .
$$
For a=d+1/2, b=d+3/2 the determinant has leading term ab(a²−b²)kq(q²−k²)/6. Integrate only over k∈[1,2]/√v and q∈[3,4]/√v. The remainder there is O𝑑(v⁻³), the leading magnitude is at least c𝑑v⁻² and the area is v⁻¹. Consequently the kernel is ≥c𝑑v⁻⁵ for sufficiently large v. Keeping just the source at r=d on the small u interval in (3) proves
$$
 -h_{d,d+1}(s)\ge c_d s^{-5}                                         \tag{4}
$$
for all sufficiently large s. This lower bound does not require knowing the leading two-particle heat-kernel asymptotic.

### 3. Recovering a positive-probability cylinder in two copies

For two configurations agreeing up to and including L−1, their imaginary-time fₛ values differ by at most the probability that any label initially at j≥L visits the field site by time s. Each label has the trajectory of a rate-1 nearest-neighbour symmetric walk until it first reaches 0. The exponential martingale stopped at first passage gives, for λ>0,
$$
 q(s,L)\le\sum_{j\ge L}\Pr_j(\tau_0\le s)
 \le \frac{\exp[-\lambda L+s(\cosh\lambda-1)]}{1-e^{-\lambda}}.
$$
Set L=⌈d+2+8√(s log(2+s))⌉ and λ=L/(2s). For fixed d and s large, λ≤1, cosh λ−1≤λ². Therefore q(s,L)=O(s⁻¹⁵), more than sufficient compared with (4).

For environment coordinates η,ξ excluding site d put fᵢ(η)=fₛ(η with bit d set to i). The local determinant of the unnormalized imaginary-time state, equivalently the two-copy singlet weight, equals the Gram determinant
$$
 \frac{p(1-p)}{2}\iint
 |f_0(\eta)f_1(\xi)-f_1(\eta)f_0(\xi)|^2
 \,d\mu_{p,\ne d}(\eta)\,d\mu_{p,\ne d}(\xi).                         \tag{5}
$$
In the prefix j<L require all bits except d to be zero in η. In ξ require the single bit at d+1 occupied and all other prefix bits except d zero. This pair of events has probability p(1−p)^(2L−3). Each of the four amplitudes in (5) is then within q(s,L) of the one with a zero tail. Their moduli are ≤1. Thus the minor differs by at most 4q(s,L) from fₛ(∅)fₛ({d,d+1})−g𝑑g𝑑₊₁=h𝑑,𝑑₊₁. For sufficiently large s it has magnitude at least c𝑑s⁻⁵/2. Combining (4) and (5) gives
$$
 \|P e^{-sH}\Omega_p^{\otimes2}\|^2
 \ge c_{p,d}(1-p)^{2L}s^{-10}.                                       \tag{6}
$$
For s in any compact subinterval of (0,∞), (3) and the positive heat-kernel diagonal give a strictly negative minor and the cylinder cutoff can be enlarged to keep its strict sign. The positive imaginary-time projection norm is continuous on that compact interval. Enlarging the constant in (1) covers every T≥2 via (2). The null determinant at t=0 causes no ambiguity in the integral, which is finite.

### 4. The occupation estimate, uniformly in space

For a stirring realization let ℓⱼ be the amount of time in [0,s] for which label j sits at 0, and let R count labels with ℓⱼ>0. For F=e^(−sK)1,
$$
 \langle\mathbf1,n_d F\rangle
 =p\,\mathbb E_{\rm stir}\!\left[e^{-\ell_d}\prod_{j\ne d}
 (1-p+pe^{-\ell_j})\right]
 \ge p\exp[-\mathbb E\ell_d+\log(1-p)\,\mathbb ER].
$$
The last step uses Jensen. A single label is a reflected continuous-time simple random walk with edge rates 1/2. Its half-line transition kernel from d to 0 is the sum of the full-line kernels from d to 0 and to −1, by reflection about −1/2. Fourier inversion of exp[−u(1−cos k)] gives a uniform C/√(1+u) upper bound, whence Eℓ𝑑≤C√s for s≥1. The expected number of labels visiting 0 is the sum over j of their one-walk first-hit probabilities, at most 1 plus the expected running maximum of the full-line walk started at 0. Doob's L² bound gives ER≤1+2√s. Cauchy–Schwarz and ‖n𝑑1‖=√p yield ‖n𝑑F‖²≥|⟨1,n𝑑F⟩|²/p. Replacing n𝑑 with 1−n𝑑 replaces the first factor p by 1−p and removes e^(−ℓ𝑑). This proves the stated uniform population bounds via (2).

### Scope and references

The determinant quantifies single-site entanglement with the rest in this globally pure quench. Its lower bound also constrains the distance to the nearest pure spin, since that trace distance is the smaller eigenvalue and hence ≥D. It supplies no lower bound on relative entropy of coherence: a full-rank diagonal qubit has positive determinant and zero asymmetry. No nonzero positive fixed-copy measurement can have zero expectation on every full-rank diagonal qubit input, since every such tensor power is itself strictly positive. Thus applying (2) directly to the signed entropy difference would require a different argument.

The half-plane bound for positive observables of a semibounded Hamiltonian is classical in quantum decay theory. The model-specific input here is the explicit diffusive/stretched-exponential scale in (1) for the replicated purity observable. See [Facchi and Lonigro, arXiv:2309.03625](https://arxiv.org/abs/2309.03625) and [Karlin and McGregor, *Pacific Journal of Mathematics* 9 (1959), 1141–1164](https://msp.org/pjm/1959/9-4/pjm-v9-n4-p13-s.pdf).

### 5. A uniform version on the diffusive spatial scale

For every fixed M<∞ the constant in (1) can in fact be chosen as Cₚ,ₘ for every integer 0≤d≤M√T and all large T. In particular the same relative-time bound applies if for each late window one chooses a different site at any diffusive distance. Summing the estimates over these sites and dividing by their count gives the corresponding *space–time fraction*. This argument does not bound a site chosen adaptively at every time in response to its measured determinant.

Here is the required two-particle heat-kernel lower bound. For every M<∞ and sufficiently large v,
$$
 (e^{-v K_F})_{b_d,b_0}\ge c_M(d+1)^3 v^{-5},\qquad 0\le d\le M\sqrt v.       \tag{7}
$$
Write Dⱼ(k,q) for the unnormalized 2-by-2 sine determinant in Section 2 and Aⱼ=ab(b²−a²)/6 with a=j+1/2, b=a+1. In the off-diagonal heat-kernel integral the squared determinant is replaced by D₀D𝑑. To control d≤ε√v, let f(x)=sin(x)/x=∫₀¹ cos(ux)du. The estimates |f(x)−1|≤x²/6, |f′(x)|≤x/3 and |f′(x)+x/3|≤x³/30 for x≥0 imply
$$
 |D_j|\le A_j kq(k^2+q^2),\qquad
 |D_j+A_j kq(q^2-k^2)|\le C A_j b^2 kq(k^2+q^2)^2.
$$
Indeed factor abkq and write the remainder as f(ak)[f(bq)−f(aq)]−f(aq)[f(bk)−f(ak)]. The first bracket in square brackets equals −(b²−a²)q²/6 up to (b⁴−a⁴)q⁴/120 by integration, and likewise for k. Consequently D₀D𝑑 differs from the positive leading product A₀A𝑑(kq)²(q²−k²)² by at most C A𝑑(d+2)²(kq)²(k²+q²)³. Use 1−cos k≥2k²/π² to integrate the error (at most C A𝑑(d+2)²v⁻⁶); restricting k,q to the separated bands in Section 2 gives a ≥c A𝑑v⁻⁵ leading contribution. Choosing a sufficiently small absolute ε and taking v large gives (7) in this range.

For ε√v≤d≤M√v set r=(d+1/2)/√v, k=x/√v, q=y/√v. Uniformly for r in the resulting compact interval away from zero, v^(7/2) times the heat kernel converges to the following smooth function evaluated at r:
$$
 -(2/\pi)^2 A_0 [g(r)h'(r)-h(r)g'(r)],\quad
 g(r)=\int_0^\infty x\sin(rx)e^{-x^2/2}dx,\quad
 h(r)=\int_0^\infty x^3\sin(rx)e^{-x^2/2}dx.
$$
Specifically, v²D₀→−A₀xy(y²−x²), while √v D𝑑 tends, with error uniform in r on compact x,y sets, to sin(rx)y cos(ry)−sin(ry)x cos(rx). The latter scaled determinants have the global bound x+y because the difference between b and a is one. The former have the preceding global polynomial bound, and the exponential weight is dominated by exp[−2(x²+y²)/π²]. Dominated convergence with uniform remainders and the 2-by-2 determinant integration identity give the formula. Gaussian Fourier transformation gives g(r)=√(π/2) r exp(−r²/2) and h(r)=−g″(r)=(3−r²)g(r). Thus the limiting function is a strictly positive constant times r³ exp(−r²), uniformly bounded below on the stated compact interval. Since (d+1)^3≤Cₘv^(3/2) this proves (7) throughout.

In (3) retain just the source at r=0 in the same fixed small u interval for all d and use (7) with v=s−u. Uniformly on 0≤d≤M√s this gives −h𝑑,𝑑₊₁(s)≥cₘ(d+1)^3s⁻⁵. In Section 3 take the integer cutoff L=⌈(M+10)√(s log(2+s))⌉. Its two cylinder probabilities, tail error and the margin in (6) now have constants independent of d. This proves the strengthened theorem.

In particular, for any fixed list of diffusive-scale sites (the list may vary between windows), every α>1/2 and both original tilts, their small-det fractions tend to zero simultaneously by a union bound. If the number of sites tested grows like o(T^(α−1/2)/√log T), the proportion of exceptional times still vanishes. For the entire diffusive band, averaging over both the sites and times keeps the single-site fraction bound without this loss.
