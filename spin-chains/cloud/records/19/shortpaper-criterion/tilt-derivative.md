# Tilt susceptibility and the unified detuning of early order reversals

This strengthens `wavefront.md` with one tilt derivative. Define $a(p)=2p(1-p)h'(p)$. Uniformly on any compact $K\subset(0,1)$ and on $1\le t\le\epsilon_0d$, for sufficiently small fixed $\epsilon_0>0$,
\[
 \partial_p [C_{p,d}(t)-h(p)]=a'(p)B_d(t)\cos\phi_d(t)+O_K(B_d(t)[t/d+e^{-cd}]).\tag{A}
\]
Constants can be chosen before choosing any smaller $\epsilon$. In particular dividing differences by $p-q$ causes no loss for coalescing tilts.

## Why a derivative of the small many-body remainder is also small

Represent every tilt in the same rotated-vacuum Fock space as in the proof of (4). The initial state is now the same vacuum. The exchange commutes with simultaneous single-spin rotations, so the entire $p$-dependence of the Hamiltonian in this identification is the *single bounded* origin matrix
\[
 H_{\rm b}(p)=\begin{pmatrix}p&\sqrt{p(1-p)}\\ \sqrt{p(1-p)}&1-p\end{pmatrix}.
\]
It extends holomorphically to a fixed complex neighborhood of $K$, with uniformly bounded norm and imaginary part; choose the positive branch on real $p$. For complex $p=z$ on that neighborhood, propagators on all finite chains have norm $\le e^{C_Ks}$ by their uniformly bounded imaginary parts (the exchange remains Hermitian). In the truncation induction from (5), divide by $e^{C_Ks}$ at each step; the real-time factor $s^n/n!$ remains. Thus for real $p\in K$ and any $s\ge0$,
\[
 \|n_j\Psi_p(s)\|+\|n_j\partial_p\Psi_p(s)\|\le E_j(s):=C_K e^{C_Ks}s^{j+1}/(j+1)! .\tag{B}
\]
The first bound comes by telescoping sizes $n\ge j+1$ and the second by Cauchy's estimate on the same disks of fixed radius. Uniform volume convergence on the neighborhood justifies differentiating the infinite-chain state; the same identification proves $\|\partial_p\Psi_p(s)\|\le C_Ks$ along the real axis by ordinary Duhamel. The number projector in (B) is in the rotated basis and does not itself vary.

On differentiating the source $W_a$ in (4), each term is bounded by products of the two norms in (B) at sites $a$ and $a+1$. For instance $|\langle\partial_p\Psi|n_a b_{a+1}|\Psi\rangle|\le\|n_a\partial_p\Psi\|\,\|b_{a+1}\Psi\|$ and $\|b_{a+1}\Psi\|=\|n_{a+1}\Psi\|$. Thus $|\partial_pW_a|\le C_K e^{C_Ks}(2s)^{2a+3}/(2a+3)!$, just as in (5). The boundary drive has $\partial_pD=\sigma'(p)+O_K(s)$: on $s\le1$ this follows by (B) at site zero and $\|\Psi'_p\|\le C_Ks$, on $s\ge1$ by boundedness of the field coefficients and the linear growth of the differentiated state. Since $L$ is fixed, the identical beta-convolution proof yields the two absolute bounds
\[
 \alpha_d=-i i^d e^{-it} B_d[\sigma+O_K(t/d+e^{-cd})],\quad
 \partial_p\alpha_d=-i i^d e^{-it} B_d[\sigma'+O_K(t/d+e^{-cd})].\tag{C}
\]
This absolute form is well-defined even when $\sigma'(1/2)=0$.

For clarity, differentiating the entropy of an almost pure spin requires more than an upper bound on the entropy itself. Split the total pure state at site $d$ into two (unnormalized) environment vectors $\xi_0,\xi_1$ in the rotated basis. From (B), $\|\xi_1\|,\|\xi'_1\|\le E_d$ and $\|\xi'_0\|\le C_K t$. Write $u=\xi_0\wedge\xi_1$ with the normalization $\|u\|^2=\det\rho=:x$. Then $\|u\|\le E_d$ and $\|u'\|\le C_K(1+t)E_d$. The spin entropy $S=F(x)$, with $F'(x)=O(1+|\log x|)$ near zero, satisfies
\[
 |\partial_p S|\le C_K(1+t)E_d^2[1+|\log E_d|].
\]
Indeed $|x'|\le2\|u\|\|u'\|$ and $v(1+|\log v|)$ is increasing near zero. At a possible zero the same derivative follows by continuity with the quadratic estimate, or from the established full-rank theorem for $t>0$. We likewise have $|q'_d|\le 2 E_d^2$. For small enough $\epsilon_0$, Stirling and the Bessel lower bound in `wavefront.md` make each of these terms $O_K(B_d e^{-cd})$ uniformly for $1\le t\le\epsilon_0d$; $E_d$ and its explicit logarithm may be used since the entropy bound is monotone in the small argument. For the physical $y=p+(1-2p)q_d+2\sigma\operatorname{Re}\alpha_d$, (C) now controls both $y-p$ and its derivative. Taylor expand $h(y)$ and differentiate: the quadratic remainder contributes $O_K(B_d^2)$ since $y-p=O_K(B_d)$ and $\partial_p(y-p)=O_K(B_d)$. The linear term is $a(p) B_d\cos\phi_d$ with the error from (C) and its derivative. This proves (A).

## Strict-order reversal radius near the entire complementary line

Fix a compact symmetric interval $K=[p_*,1-p_*]\subset(0,1)$, $p_*<1/2$. Take distinct $p,q\in K$ with $\eta=|p+q-1|>0$, and label the preparations so $h(p)>h(q)$. Fix $\epsilon>0$ sufficiently small in terms of $K$. Denote by $R_\epsilon(p,q)$ the largest integer $d\ge1$ for which $C_{p,d}(t)<C_{q,d}(t)$ at some $0<t\le\epsilon d$. Then, uniformly over all such pairs as $\eta\downarrow0$,
\[
 R_\epsilon(p,q)=\frac{\log(1/\eta)-\tfrac12\log\log(1/\eta)}{I(\epsilon)}+O_{K,\epsilon}(1),\qquad
 I(\epsilon)=\operatorname{arcosh}(1/\epsilon)-\sqrt{1-\epsilon^2} .\tag{D}
\]
**Both preparations are exactly uniform product states.** The statement permits $|p-q|$ to decay as quickly as desired, independently of $\eta$, so long as they remain distinct. At the originally chosen inclination $p=1/2$ the variable $q=1/2-\eta$ gives an initial gap $\delta=h(1/2)-h(q)\sim2\eta^2$. Thus the leading coefficient of $\log(1/\delta)$ equals $1/(2I)$; along a complementary pair separated by fixed nonzero angle it equals $1/I$. The fixed manuscript pair $1/2,1/4$ is not an asymptotic application of (D).

To prove (D), write $[f]_{p,q}=(f(p)-f(q))/(p-q)$, extended continuously by $f'$ on the diagonal. Keeping the half-difference fixed and moving the midpoint $m=(p+q)/2$, $[h]$ is an average of $h'$ across the pair. Its midpoint derivative is an average of $h''<0$, bounded above and below in magnitude on $K$. It vanishes for $m=1/2$ by symmetry. Consequently $c_K\eta\le|[h]_{p,q}|\le C_K\eta$. The path between $m$ and $1/2$ stays in $K$ because it is symmetric. On $q=1-p$, $[a]_{p,1-p}=2a(p)/(2p-1)<0$ for $p\ne1/2$, and at $p=1/2$, $a'(1/2)=-2$. By compactness this divided response is uniformly below a negative constant when $\eta$ is small. By (A), the difference of (1) divided by $p-q$ has error $O_K(B_d[t/d+e^{-cd}])$ uniformly, including pairs arbitrarily close to the diagonal. At all times a reversal therefore requires $B_d(t)\ge c_K\eta$ if $t\ge1$. Conversely at a phase crest with $\cos\phi=1$ or $-1$ of the sign opposite the initial **ordered** contrast (choose according to $p-q$), $B_d(t)\ge C_K\eta$ suffices upon choosing $\epsilon$ small enough.

Over $0\le t\le1$, (B), the wedge derivative, and $|\alpha'_d|\le\|\Psi'_p\|\sqrt{q_d}+\|b_d\partial_p\Psi_p\|$ yield a uniform $O_K(d\log(d+1)/(d+1)!)$ bound for the divided-change of the gap. This is $o(B_d(\epsilon d))$. Over $1\le t\le\epsilon d$, $(\log B_d)'=(d+1)/t-J_{d+1}(t)/J_d(t)>0$. For the final $2\pi$ of this time interval, $(\log B_d)'\le3/\epsilon$ at sufficiently large $d$. A crest of either prescribed sign exists there; the corresponding $B_d$ is at least $e^{-6\pi/\epsilon}B_d(\epsilon d)$. We conclude that for all sufficiently large integer $d$, $B_d(\epsilon d)\ge C_{K,\epsilon}\eta$ suffices and $B_d(\epsilon d)<c_{K,\epsilon}\eta$ excludes reversal anywhere on $0<t\le\epsilon d$. This is a whole-interval assertion and takes no monotonicity of the spatial sign for granted.

The standard subturning Debye asymptotic gives $B_d(\epsilon d)=c(\epsilon)d^{-1/2}\exp[-I(\epsilon)d](1+O_\epsilon(1/d))$, with $c(\epsilon)=\epsilon/[\sqrt{2\pi}(1-\epsilon^2)^{1/4}]>0$. Taking logarithms of the two threshold inequalities yields (D). On any interior time wedge $\epsilon d/2\le t\le\epsilon d$, for all sufficiently large $d\le c_{K,\epsilon}\log(1/\eta)$ with $c_{K,\epsilon}$ sufficiently small, $B_d(t)\gg\eta$. The alternating phase extrema then imply at least $c'_{K,\epsilon}d$ genuine order changes for the strictly ordered pair. The proof gives no authorisation to extend $t\le\epsilon d$ to the numerically suspected diffusive scale.

## Finite strict-order checks independent of the asymptotic formula

`verify_strict_examples.py` uses the accompanying integer polynomial and rational entropy routines on $N=16$ followed by a Duhamel bound for the missing half-line. At $t=2$, degree 128, the error to the unnormalized finite vector is at most $E=t^{17}/17!/(1-t/18)+(16t)^{129}/129!<4.2\,10^{-10}$ at every real tilt. The local purity distance to the normalized approximation is at most $E$. The folded augmented Bloch coordinates are $(|z|,\sqrt{x^2+y^2},\sqrt{1-|\boldsymbol r|^2})$ on the unit sphere. Their geodesic distance is at most $2\arcsin E$ by fidelity and partial trace. For each of the two entropy terms the spherical gradient norm is at most $\sup_{u\ge0}u/\cosh u\le1$ (differentiate the coordinate entropy). Thus one contrast has error at most $4\arcsin E\le5E$, and the gap between two preparations has error at most $10E$. All angle and entropy bounds in the output have outward rational endpoints. Both preparations are pure uniform products, with no finite-chain substitution in the reported gap bounds.

* $p=1/4$, $q=0.7500001$, initial gap between $1.098612\,10^{-7}$ and $1.098613\,10^{-7}$ nat. At $d=8$, $t=2$, the half-line gap is between $-3.818995\,10^{-6}$ and $-3.810703\,10^{-6}$ nat.
* $p=1/2$, $q=0.4999$, initial gap between $2.00000\,10^{-8}$ and $2.00001\,10^{-8}$ nat. At $d=6$, $t=2$, the half-line gap is between $-5.02783\,10^{-8}$ and $-4.19869\,10^{-8}$ nat.

These certify actual finite-distance reversals, independently of whether the sample slopes lie in the asymptotic wedge. `check_detuning.py` separately tests the inversion of the scalar Bessel envelope for 18 parameter pairs and is not a second microscopic sign certificate.
