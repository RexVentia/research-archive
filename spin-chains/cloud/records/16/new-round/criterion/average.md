# A sharp criterion for the sign of the time-averaged asymmetry gap

Take the two original preparations A and B and any normalized nonnegative time or space-time sampling measure. All logarithms are natural. On the observed spin let d_A be the determinant of A's state and u_B the squared off-diagonal matrix element of B in the physical charge basis. A single Bell measurement on two independently prepared copies gives d_A as A's singlet probability. B's difference of the probabilities of the symmetric and antisymmetric one-excitation Bell outcomes, divided by two, equals u_B. Define
$$m=d_A+u_B-1/4,\qquad w=\int m\,d\mu.$$

Let $F(x)=h((1-\sqrt{1-4x})/2)$ for $0\le x\le1/4$. The entropy difference at given determinant gives $\Delta_A\le\log2-F(d_A)$. At fixed $u_B$ the least asymmetry of B is attained at equal diagonal populations, giving $\Delta_B\ge\log2-F(1/4-u_B)$. To check the latter extremum, integrate the derivative with respect to squared coherence from 0 to $u_B$ at fixed diagonal occupation y. The derivative is $2\operatorname{artanh}(r)/r$, $r^2=(1-2y)^2+4u$, increasing with $|1-2y|$. Both extrema can be attained independently. Since $F$ is increasing and strictly concave and $F'(x)\ge2$, $m>0$ implies $G\le-2m$. If $w>0$, the set of strict negative gaps has measure at least $4w$ because $m\le1/4$.

## Exact worst-case upper bound from the single reported mean

Writing $b=1/4-u_B$, the bound is $G\le F(b)-F(b+m)$. Concavity shows that at given $m$ its maximum among admissible qubits is
$$
 H(m)=\begin{cases}
 F(-m),&-1/4\le m\le0,\\
 F(1/4-m)-\log2,&0\le m\le1/4 .
 \end{cases}
$$
For $m<0$ choose $d_A=0,b=-m$; for $m>0$ choose $d_A=1/4,b=1/4-m$. Equal diagonal populations in each preparation attain the specified bound in both cases. The two branches are concave with a slope jump at zero. The optimal upper bound on the averaged gap at a given $w$ is the least concave majorant $\widehat H(w)$: Jensen gives the bound and a mixture of the two contact-point states realizes every point on the linear segment. Sharpness concerns arbitrary pairs of qubit states and sampling laws; it does not assert that the actual XXX trajectory realizes all extremizing pairs.

There is a unique $x_0$ with $F'(x_0)=4\log2$. The two contacts are $m_-=-x_0$ and $m_+=1/4-x_0$, because their slopes match and their height difference is precisely $-\log2$ across a width of $1/4$. On this interval,
$$
 \widehat H(w)=4\log2\,(w_c-w),
 \qquad w_c=\frac{F(x_0)}{4\log2}-x_0
 =0.02726267593\ldots .
$$
Outside the interval the majorant equals $H$. The line above is also a supporting upper bound globally. Thus $w>w_c$ certifies a strictly negative mean gap, and the threshold cannot be improved using only this scalar and the general qubit constraints.

## Strict continuous-window application

In the original infinite half-line at $d=3$, use the triangular density on $[8,8.5]$ with center $8.25$. The microscopic residual propagation encloses $d_A$ and $u_B$ at all three quadrature nodes. The centered two-copy observables are the singlet projector minus half the identity for A and the difference of the two one-excitation Bell projectors divided by two for B. Both have operator norm $1/2$. Thus the manuscript's two-copy energy moments bound the fourth time derivative of $m$ by 21.74428. For a normalized symmetric triangle of halfwidth $L$ the weights $(1,10,1)/12$ integrate cubics exactly; the absolute quartic remainder is at most $7L^4\sup|m^{(4)}|/720$. The accompanying code evaluates the microscopic enclosures, these moments and the entropy tangent with outward bounds. It yields
$$
 0.0340345578<w<0.0356862356,\qquad \int G\,d\mu<-0.01877564\ {\rm nat}.
$$
The negative-gap set has more than $13.61\%$ of the sampling measure. This is a certificate on a continuous window from a single two-copy measurement contrast. It does not establish a uniform-in-distance lower bound on $w$.

For independent Bell samples, draw times with law $\mu$ independently for the two preparations. A shot on A contributes a score 0 or 1; a shot on B contributes $-1/2,0$ or $1/2$. The contrast is the sum of the two mean scores minus $1/4$. With $N$ shots for each preparation, independence and Hoeffding's inequality give a one-sided estimation tail at most $\exp(-N\epsilon^2)$ for additive error $\epsilon$. This excludes preparation and readout bias.
