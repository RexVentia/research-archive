# A uniform logarithmic count of resolvable sign reversals

Let $G_d(t)$ be the real difference of the two single-site entropy asymmetries. Count a transition only after values at opposite margins have been reached: $N_{d,a}(I)$ is the maximum number of successive alternating trips between $G_d\ge a$ and $G_d\le-a$ in an interval $I$. In the original half-line model there is an absolute finite constant $C$, independent of the site, the two input states, the start of the observation, and its length $T$, such that
$$
  N_{d,a}(I)\le C(1+T)\,[1+\log(1/a)],\qquad 0<a\le 1/4 .
$$
This applies to the original interacting unitary dynamics, including arbitrarily late fixed-site observations. If a length-$T$ observation contains $n$ complete alternating passages, their common margin can be at most $\exp(1-n/[C(1+T)])$. This controls acceleration of visible oscillations. A bounded density of recrossings continuing forever, or occasional recrossings separated by increasingly long intervals, remains possible. The constant in this structural theorem is intentionally not optimized; the explicit square-root bound in actual-gap.md is more appropriate for moderate margins.

## 1. Local polynomial approximation independent of elapsed time and purity

Each of the four single-site entropies in $G_d$ has the form $F(x)$, where $F(x)=h((1-\sqrt{1-4x})/2)$, $0\le x\le1/4$. The scalar $x$ is either a single-site determinant or $y(1-y)$ for local charge occupation $y$. They are expectations of two-copy single-rung observables of operator norm at most one (the singlet projector and $(1-Z\otimes Z)/4$). The two-copy dynamics has bond terms of norm at most two and an end term of norm at most two. After $k$ commutators the support is contained in an interval of length $1+2k$. At most $2k+3$ terms meet that interval, including the field. The commutator bound gives $\|\delta^k O\|\le12^k k!$, since $4(2k+3)\le12(k+1)$. It follows that $|x^{(k)}(t)|\le12^kk!$ at every $t$, regardless of the state. The same local bounds hold on the half-line by finite range.

Split the observation interval into at most $1+12T$ pieces of length at most $1/12$. At the center of any piece, the degree-$n$ Taylor polynomial $P$ for $x$ has error at most $\delta=2^{-n-1}$. Put
$$
 Q=(P+2\delta)/(1+16\delta).
$$
Then $0<Q<1/4$ on the closed piece, and $|Q-x|\le3\delta$. This affine change allows all logarithms and radicals in the following argument to stay on single real-analytic branches. Since $\sqrt{x}F'(x)=u/\sinh u\le1$ for $u=\operatorname{artanh}\sqrt{1-4x}$, the uniform continuity estimate $|F(x)-F(y)|\le2\sqrt{|x-y|}$ follows. The signed sum $g=\sum_{i=1}^4\epsilon_iF(Q_i)$ approximates $G_d$ there with error at most $8\sqrt{3\delta}$. Take $n=\lceil\log_2(1024/a^2)\rceil$, which ensures error less than $a/2$.

## 2. An elementary zero count for four polynomial entropy trajectories

For any four real polynomials $Q_i$ of degree at most $n$ with $0<Q_i<1/4$ on a closed interval, the function $g=\sum\epsilon_i F(Q_i)$ either is constant or has at most $C_4(n+1)$ distinct real zeros. Fix the analytic square roots $r_i=\sqrt{1-4Q_i}$. Work over the actual field $K=\mathbb C(t,r_1,\ldots,r_4)$ of algebraic functions on the chosen germs, a finite extension of degree at most $16$. A rational algebraic coefficient will be said to have height bound $H$ when it is represented as a quotient of two polynomials in $t,r_i$ of weighted degree at most $H$, assigning weights 1 to $t$ and $n$ to each $r_i$, with nonzero denominator in the actual field.

A nonzero numerator with weighted degree $H$ has at most $16H$ distinct real zeros away from singular branches. Indeed all $r_i$ are integral over $\mathbb C[t]$, so the field norm of this numerator is a nonzero polynomial in $t$. Equivalently, each of its conjugates is integral, their product is rational, and a rational function integral over $\mathbb C[t]$ is a polynomial. Each field embedding sends each $r_i$ to one of its two signs. Thus at complex infinity each conjugate is $O(|t|^H)$, so the norm has degree at most $16H$. Every zero on the chosen finite branch is a zero of the norm because no conjugate of a polynomial in these radicals has a pole at a finite argument. The same argument bounds denominator zeros. Using the genuine field norm handles algebraic dependencies or coincident radicals; multiplying over fictitious independent sign choices need not work.

The sum, product or quotient of finitely many coefficients of height $O(n+1)$ still has height $O(n+1)$ when the number of operations is fixed and divisors are nonzero in $K$. Differentiation has the same property: use $r_i'=-2Q_i'/r_i$ and clear the four radicals and the squared denominator. The implied constants do not depend on $n$ or the polynomials.

Write $z_i=\operatorname{artanh}r_i$. Since $F'(Q_i)=2z_i/r_i$,
$$
 g'=\sum_{i=1}^4 \frac{2\epsilon_i Q_i'}{r_i}\, z_i,\qquad
 z_i'=-\frac{Q_i'}{2r_i Q_i}\in K .
$$
For a current expression $b+\sum_{i=1}^k b_i z_i$ all coefficients lie in $K$. Discard identically zero coefficients. Divide by a nonzero pivot $b_k$ and differentiate. The $z_k$ disappears since its new coefficient is 1 and $z_k'$ lies in $K$. All coefficients are produced by a fixed number of additions, products, quotients and derivatives. After at most four such steps the expression is algebraic, with height $O(n+1)$ at every step. Partition the original piece at the zeros and poles of all nonzero pivots and denominators in this finite calculation. Their total count is $O(n+1)$ by the norm bound.

On each surviving interval, Rolle's theorem bounds the number of zeros at each step by one plus the number at the next step. If a derivative vanishes identically, its antecedent divided by the pivot is constant there. A nonzero constant has no zeros, while a zero identity extends by analytic continuation on the piece after clearing denominators; one stops at the preceding non-identically-zero stage. If the last algebraic expression is nonzero, its total number of zeros across all pieces is $O(n+1)$ by the same norm bound. At most four Rolle steps, one for $g'$ and $O(n+1)$ partition points therefore give an overall $O(n+1)$ count, including the partition points themselves. Constant $g$ has no robust alternating witnesses. This argument is a division-and-differentiation zero count of the kind used in the theory of Chebyshev systems; all degree estimates needed here are given above.

## 3. Returning to actual crossings

Every pair of adjacent opposite-margin witnesses inside a Taylor piece yields a real zero of $g$ between them because the uniform error is less than $a/2$. Such intervening open intervals are disjoint. There can be at most one additional adjacent pair per Taylor-piece boundary in the time-ordered witness sequence. Summation yields the claimed rate. The proof requires neither an asymptotic model for the late trajectory nor uniform analyticity of the entropies themselves near pure states.
