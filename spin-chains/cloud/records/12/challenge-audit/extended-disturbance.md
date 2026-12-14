# A sustained remote reversal requires an extended disturbance, at any time scale

Let the distance d_n and length L_n of I_n=[s_n,s_n+L_n] both go to infinity, with no relation between them or s_n. The field is at site 0 of the half-line. Assume a nonvanishing fraction of time in reversed or tied order:
`liminf_n |{t in I_n: G_(d_n)(t)≤0}|/L_n > 0.`
Write q_(p,j) for the probability of finding the spin orthogonal to its initial direction. Then
\[
 \lim_{R\to\infty}\liminf_{n\to\infty}
 \frac1{L_n}\int_{I_n}
 \sum_{p\in\{1/4,1/2\}}\sum_{|j-d_n|\le R}
 q_{p,j}(t)\,dt=+\infty.
\]
Only physical sites are counted. Fixed R is taken before n→∞. In particular a uniformly finite total mass of nearby defects cannot sustain reversal for a positive time fraction. There is no claim of a density bounded away from zero, a definite rate of radial growth, or single-time absence of a localized excitation.

**Proof.** The Bloch-cap estimate in moment-proof.md gives q_(A,d)+q_(B,d)>1/128 whenever G_d≤0; hence the sum of time means at the center has a uniform positive lower bound. If the conclusion failed, choose R_k increasing to infinity and a subsequence n_k tending to infinity (large relative to R_k if necessary) such that the combined mean number in each box [d_(n_k)−R_k,d_(n_k)+R_k] is at most some common finite M. Take subsequential local weak limits of the two time-averaged recentered states. Every fixed finite box has limiting combined expected defect count at most M. By monotone convergence each limiting state has finite mean total defects and is trace-class normal in the corresponding homogeneous tilted-vacuum representation (the padding or gentle projection argument in all-rays-proof.md).

At a fixed remote detector, the difference between full and homogeneous evolution of any fixed local observable for any fixed elapsed time tends to zero in norm as its distance from the field grows. This locality estimate is uniform in the incoming state and requires no upper bound on s_n or L_n. Normalization of the time window makes its boundary terms ≤2|u|/L_n for elapsed time u. Both limiting states are therefore invariant under time-one homogeneous evolution. The homogeneous-chain Plancherel expansion shows that the only normal such state is the respective vacuum. Their two center defects must vanish, contradicting the lower bound. This proves the assertion.

**A converse use of the criterion.** For normalized triangular weights on I_n the maximum weight is 2/L_n. If the two-replica means W_(d_n) exceed the sharp coherence threshold by a uniform margin, the concavity inequality yields ∫w G≤−ε for a uniform ε>0. Since G≥−ln 2, the negative set has unweighted time fraction at least ε/(2 ln 2). The preceding conclusion applies. Thus the proposed d²-window route to remote reversals, if correct, necessarily entails a growing cloud of tilted-basis defects near the detector. It cannot be modeled by a fixed finite collection of translated localized defects reaching each site; it does not rule out broad spin rotations.
