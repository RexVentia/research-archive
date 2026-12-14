# All speeds ahead of the unit-velocity front

The explicitly controlled small wedge can be extended to all $0<\lambda=t/d<1$ at the cost of a dynamical transfer coefficient. The following argument also identifies when the two-term radius formula is guaranteed. Its principal all-speed limit uses any **fixed convergent branch** of tilts near the complementary line; it is uniform in the tilt separation on that branch, including coalescence at $1/2$.

## 1. Space-time transform of the exact interaction current

Use the notation $D,W_a,\alpha$ of equation (4) in `wavefront.md`; the time variable is $s$. Extend the driving sequence $S_j=D\delta_{j0}+\sum_{a\ge0}(\delta_{ja}-\delta_{j,a+1})W_a$ evenly over the missing bond by $S_{-1-j}=S_j$. Write $\widehat S(k,s)=\sum_{j\in\mathbb Z}e^{-ikj}S_j(s)$. On the tilted-vacuum basis grade states by their rightmost defect $R$, putting the empty state and the isolated defect at 0 into level 0. The term that sends level $R$ outwards is $-1/2$ times a partial isometry (the rightmost defect swaps one step with the vacuum). Its adjoint is the inward hop, and all remaining terms commute with $R$. A direct norm derivative of the conjugated propagator on finite chains gives, for $u>0$,
\[
 \|e^{uR}U_p(s)e^{-uR}\|\le e^{s\sinh u},\qquad
 \|e^{uR}\partial_p\Psi_p(s)\|\le C_Ks e^{s\sinh u} .\tag{1}
\]
Indeed the anti-Hermitian part after conjugation has norm at most $\sinh u$; the boundary-field derivative commutes with $R$, so Duhamel gives the second bound in the same tilted frame. Bounds are uniform on compact real inclinations $K\subset(0,1)$ and survive exhaustion. They imply $|W_a|+|\partial_pW_a|\le C_K(1+s)\exp[-2ua+2s\sinh u]$ by exactly the two-site Cauchy–Schwarz argument already used. The origin sources and their first tilt derivatives are $O_K(1+s)$.

Given *any* $\mu>0$ set $\kappa=\sinh\mu$, $\lambda=\mathrm{sech}\,\mu$. Choose
\[
 \mu/2<u<\operatorname{arsinh}(\sinh\mu/2).
\]
This interval is nonempty since $2\sinh(\mu/2)<\sinh\mu$. Therefore $2u>\mu$ and $b=2\sinh u<\kappa$ simultaneously. The spatial source transform and its first tilt derivative exist on $|\operatorname{Im}k|\le\mu+\delta$ and there are bounded by $C_K(1+s)e^{bs}$ for some $\delta>0$. Consequently the complex number
\[
 H_p(\mu)=-i\int_0^\infty e^{(i-\sinh\mu)s}\widehat S(\pi/2+i\mu,s)\,ds\tag{2}
\]
is absolutely convergent. It and $\partial_pH_p$ are holomorphic as functions of $\mu$ near each positive real $\mu$, by the same strict margin and dominated convergence. They depend continuously on $p$ on every compact. This is precisely where the nonlinearity being controlled by a *product* of two defect amplitudes is essential.

## 2. Saddle point of the linear propagation kernel

Exact Fourier variation of constants on the reflected integer line reads
\[
 \alpha_d(t)=\frac{-i e^{-it}}{2\pi}\int_{-\pi}^{\pi} e^{ikd+it\cos k}
      \int_0^t e^{is(1-\cos k)}\widehat S(k,s)\,ds\,dk.
\]
For $t/d=\lambda$, translate the contour to $k=\pi/2+x+i\mu$, $x\in[-\pi,\pi]$, using periodicity. Its modulus factor outside the $s$ integral is $e^{-\mu d+\kappa t\cos x}$; the inner propagator contributes $e^{-\kappa s\cos x}$. On $|x|\ge a>0$ the full absolute integral is bounded by a fixed polynomial in $t$ times $e^{-\mu d+t\max(b,\kappa\cos a)}$, exponentially smaller than its central value. On a sufficiently small $|x|<a$, $\kappa\cos a>b$, so the inner integral may be extended to infinity with exponentially small relative error. Its limiting integrand defines a smooth analytic factor of $x$, with the factor $-i$ included, equal to $H_p(\mu)$ at zero. The outer phase is $d(x-\sin x)$; its real exponential weight divided by the central value is $e^{-\kappa t(1-\cos x)}$. Scaling $x$ by $\sqrt{\kappa t}$ and using Gaussian domination gives
\[
 \alpha_d(t)=i^d e^{-it} E_d(\lambda)[H_p(\mu)+o(1)],\quad
 E_d(\lambda)=\frac{e^{-I(\lambda)d}}{\sqrt{2\pi d\sqrt{1-\lambda^2}}},\quad
 I(\lambda)=\operatorname{arcosh}(1/\lambda)-\sqrt{1-\lambda^2}.\tag{3}
\]
The expansion with $\partial_p\alpha,\partial_pH$ is identical. All errors are uniform for $p$ in compact intervals and $\lambda$ in compact subintervals of $(0,1)$: choose the strict margins on a neighborhood of each $\mu$ and cover its compact range finitely. The Gaussian normalization is the usual $dk/(2\pi)$ normalization. It agrees with the leading Debye asymptotic $J_d(\lambda d)\sim E_d(\lambda)$.

From (1) with $u=\mu$ we obtain $\|n_d\Psi\|\le e^{-I(\lambda)d}$ and $\|n_d\partial_p\Psi\|\le C_Kt e^{-I(\lambda)d}$. The wedge-product estimate of `tilt-derivative.md` makes the local entropy, its first tilt derivative, and the occupation-defect term exponentially smaller than $E_d(\lambda)$. Writing $T_p(\mu)=2\sqrt{p(1-p)}h'(p)H_p(\mu)$ gives on the physical qubit
\[
 C_{p,d}(t)-h(p)=E_d(\lambda)\operatorname{Re}\{i^de^{-it}T_p(\mu)\}+o(E_d(\lambda)),\tag{4}
\]
including a differentiated version with the same accuracy. Uniformity permits division of the difference at two inclinations by their separation, however small. The nonlinear many-body source remains in (2); using the bare one-particle coefficient for all speeds would not follow.

## 3. Near-degenerate reversal radius at every fixed early slope

Let $(p,q)$ vary in the compact interval and tend to $(p_0,1-p_0)$, $0<p_0<1$. Distinct tilts may approach the same value $p_0=1/2$. As before let $\eta=|p+q-1|>0$ and label according to initial strict order. Divided differences of $T$ have the non-identically-zero real-analytic (complex valued) limit
\[
 Z(\mu)=\begin{cases}
 [T_{p_0}(\mu)-T_{1-p_0}(\mu)]/(2p_0-1),&p_0\ne1/2,\\
 \partial_pT_p(\mu)|_{p=1/2},&p_0=1/2 .
 \end{cases}
\]
Indeed at a fixed sufficiently small $\lambda$, matching (3) with (7) in `wavefront.md` and its differentiated form gives $H_p=-i\sigma\lambda+O_K(\lambda^2)$ and $\partial_pH_p=-i\sigma'\lambda+O_K(\lambda^2)$ as $\lambda\downarrow0$. Thus $Z=-i[a]_{p_0,1-p_0}\lambda+O_K(\lambda^2)$, with the strictly nonzero divided slope proved in `tilt-derivative.md`. Its zeros on $\mu>0$ are consequently discrete. They may accumulate at the endpoints of that open interval. The same statement applies to speed $\lambda=\mathrm{sech}\,\mu$ by invertibility.

For **every $0<\epsilon<1$**,
\[
 \lim_{\eta\downarrow0}\frac{R_\epsilon(p,q)}{\log(1/\eta)}=\frac1{I(\epsilon)}.\tag{5}
\]
When $Z(\operatorname{arcosh}(1/\epsilon))\ne0$, also
\[
 R_\epsilon(p,q)=\frac{\log(1/\eta)-\tfrac12\log\log(1/\eta)}{I(\epsilon)}+O(1).\tag{6}
\]
For the upper bound, on $\epsilon d/2\le t\le\epsilon d$ the uniformly differentiated (4) bounds the absolute divided-response by $C E_d(\epsilon)$ (since $I$ decreases, and prefactors are uniformly comparable). For $0\le t<\epsilon d/2$ use (1) with $u=\operatorname{arcosh}(1/\epsilon)$; all tilted defect amplitudes and their first derivatives are bounded by $C_K(1+t)e^{-ud+t\sinh u}$. The entropy derivative is smaller via the wedge-product bound. The additional factor $e^{-\epsilon d\sinh(u)/2}$ compared with $e^{-I(\epsilon)d}$ absorbs all polynomial factors. The positive absolute initial divided gap is $\asymp_K\eta$, giving an all-time necessary threshold $E_d(\epsilon)\ge c\eta$. When the limiting coefficient at $\epsilon$ is nonzero, choose a phase minimum of the correctly oriented divided contrast at a time within $2\pi$ before $\epsilon d$. The small change of the slope on that window changes the limiting transfer by $o(1)$; using the phase of its limiting nonzero complex number suffices. On that window $E_d(t/d)\asymp_\epsilon E_d(\epsilon)$ since $I'$ is bounded near $\epsilon$. This proves a sufficient condition $E_d(\epsilon)\ge C\eta$ and hence (6) and (5). At an exceptional speed choose arbitrary $\epsilon'<\epsilon$ close enough to the specified speed and outside the discrete exceptional set. Apply the nonzero lower bound at $\epsilon'$ and monotonicity in the time budget, and send $\epsilon'\uparrow\epsilon$. This proves (5) even in that case. It does not establish the subleading logarithm at a zero of $Z$.

For a fixed exactly complementary pair $p\ne1/2, 1-p$, there are at least $c_{p,\lambda_1,\lambda_2}d$ genuine order exchanges for each sufficiently large $d$ in **every** time window $\lambda_1d\le t\le\lambda_2d$, $0<\lambda_1<\lambda_2<1$. Select a smaller positive-width slope interval on which $Z$ stays near one fixed nonzero value, choose alternating phase extrema separated by $\pi$, and apply (4) uniformly. For the original pair $1/2,1/4$ the same statement holds with respect to the initial positive level, not zero. For this pair the corresponding transfer difference cannot vanish identically by the same small-speed asymptotic. Formula (1) also shows the true initial gap stays positive throughout $0\le t\le\epsilon d$ for all sufficiently large sites for **each** fixed $\epsilon<1$. No uniform claim at the turning point $t=d$ or beyond it is made.

## An explicit no-inversion bound right up to the cubic turning scale, for the manuscript's fixed pair

Optimizing the first bound (1) over $u$ gives $q_{p,d}(t)\le \exp[-2d I(t/d)]$ for all $0<t<d$. The earlier elementary two-Bloch-ball estimate for precisely $p_A=1/2,p_B=1/4$ gives $G_d>0.013$ nat whenever both defect probabilities are at most $1/128$. Since $-I'(x)=\sqrt{1-x^2}/x\ge\sqrt{2(1-x)}$ for $0<x\le1$, integration yields $I(x)\ge (2\sqrt2/3)(1-x)^{3/2}$. Consequently throughout
\[
 0\le t\le d-a d^{1/3},\qquad a=(3\log128/(4\sqrt2))^{2/3}=1.87778779\ldots,
\]
whenever the interval is nonempty, the **actual**, unshifted entropy gap obeys $G_d(t)>0.013$ nat. There is no asymptotic qualifier on $d$. In particular, any first reversal at the manuscript's ordinary fixed tilts obeys $t_f(d)\ge d-1.878d^{1/3}$. This consequence uses the older rightmost-defect and qubit estimates and sharpens their presentation; it does not imply a late reversal exists. To reproduce the qubit constants independently, $C_A\ge\log2-h(1/128)$ and $C_B\le h((1-z_*)/2)$ with $z_*=(1-2/128)/2-\sqrt{3(1/128)(1-1/128)}$, whose difference exceeds $0.013$ nat.
