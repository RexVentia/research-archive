# Fixed-tilt theorem for the XXX quench at the field site

Let $p=1/4$ or $1/2$, let $\theta=Jt$ and set the longitudinal field strength to one in exchange units. On either infinite geometry let $k=1$ at a half-line end and $k=2$ in the full line. Write $c_j=\langle |0\rangle\langle1|_j\rangle$, $y_j=\langle n_j\rangle$, $e_b=\langle h_b\rangle$, $E(t)=p-y_0(t)$. Each $e_b$ is nonnegative and $\sum_b e_b\le E(t)$. The latter inequality suffices and follows by positivity and finite-volume approximation with conserved energy $p$.

For $s\ge0$ and $T>0$ write $\overline{a}=T^{-1}\int_s^{s+T}a(t)\,dt$. Define $X=\bar E$, $A=\overline{|c_0|^2}$, $C_k=1+(\sqrt2+\sqrt{k})/2$. Then
$$
 A\le\min\{\, (p-X)(1-p+X),\ (2T)^{-1}+C_k\sqrt X\,\}. \tag{1}
$$
This uses the average squared modulus, so phase cancellation does not affect it.

**Proof.** The one-site current bound $|\langle i[h_{ij},S_i^v]\rangle|\le\sqrt{e_{ij}}$ holds along every real unit transverse direction $v$. This bounds the modulus of the full complex current by the same quantity, since the norm of a two-dimensional expectation vector is its largest directed projection. The spatial estimate for the complex coherence is $|c_0-c_1|\le2\sqrt{e_{01}}$. At the adjacent site 1 there is no field and its degree is two. The Heisenberg equations therefore have the form
$$
 \dot c_0=\pm i c_0+I_0,\qquad \dot c_1=I_1,\qquad
 |I_0|\le\sqrt{kE},\qquad |I_1|\le\sqrt{2E}.
$$
Multiply the first equation by $c_1^*$. The bound on $|\overline{c_0 c_1^*}|$ follows by integrating $\dot c_0 c_1^*$ by parts. The endpoint term is at most $1/(2T)$, since $|c_j|\le1/2$. The two remaining terms are bounded by $(\sqrt2+\sqrt k)\overline{\sqrt E}/2$. Replacing $c_0c_1^*$ by $|c_0|^2$ incurs at most $\overline{\sqrt E}$. Jensen's inequality gives the second component of (1). For the first apply positivity $|c_0|^2\le y_0(1-y_0)$ and concavity of $y(1-y)$.

Let $x_*=x_*(p,k)\in(0,p)$ denote the unique solution of $C_k\sqrt x=(p-x)(1-p+x)$. The two sides are increasing and decreasing, respectively, and their endpoint inequalities are strict. It follows that
$$
 \limsup_{T\to\infty}\sup_{s\ge0}\ \overline{|c_0|^2}
 \le (p-x_*)(1-p+x_*)<p(1-p).
$$
For nonnegative $z\le1/4$, let $F(z)=h((1-\sqrt{1-4z})/2)$ with binary entropy $h$. For any qubit $\Delta(\rho)\le F(|c|^2)$, as proved in the companion force-balance note. The function $F$ is increasing and concave. In the interior, with $r=\sqrt{1-4z}$, one has $F''(z)=4[\operatorname{artanh}r-r/(1-r^2)]/r^3<0$. Consequently $\overline{\Delta(\rho)}\le F(\overline{|c|^2})$. In particular the true time average of the instantaneous field-site asymmetry satisfies
$$
 \limsup_{T\to\infty}\sup_{s\ge0}\ \frac1T\int_s^{s+T}\Delta(\rho_{p,0}(t))\,dt
 \ \le h(p-x_*)<h(p)=\Delta(\rho_{p,0}(0)). \tag{2}
$$
Decimal values in the following table are rounded downwards for the lower bound on loss. To certify the quoted digits independently, bracket the unique scalar root by bisection. Qualitative strictness follows analytically.

| Geometry | $p$ | $x_*$, approximate | Initial minus upper limit, nats |
|---|---:|---:|---:|
| half-line | 1/4 | 0.00694836946 | > 0.00776 |
| full line | 1/4 | 0.00584318627 | > 0.00651 |
| half-line | 1/2 | 0.01281335070 | > 0.000328 |
| full line | 1/2 | 0.01071346054 | > 0.000229 |

Since $y_0(t)\le p\le1/2$, one has $0\le \Delta(\rho_{p,0}(t))\le h(p)$ for every time. Let $\delta=h(p)-h(p-x_*)>0$. Equivalently, every sufficiently long time window has a positive minimum fraction of times with actual asymmetry at most $h(p)-\delta/2$. The limiting lower time fraction, uniform over the start time, is at least $\delta/[2h(p)-\delta]$, by averaging the bounded nonnegative deficit. A finite-time guarantee follows by replacing the asymptotic deficit by its finite-$T$ analogue from (1).

The criterion also propagates conditionally to every fixed distance. Spatial Cauchy–Schwarz yields $|c_d-c_0|\le2\sqrt{dE}$, whence
$$
 \sqrt{\overline{|c_d|^2}}\le\sqrt{(2T)^{-1}+C_k\sqrt X}+2\sqrt{dX}.
$$
If $T\to\infty$ and $X\to0$ on some windows, then $\overline{|c_d|^2}$ and $\overline{\Delta(\rho_{p,d})}$ both tend to zero at every fixed $d$ on those windows. The hypothesis concerns the observed field-site occupation, $X=p-\overline{y_0}$. The proof does not establish this hypothesis. Nor do these independent upper bounds on two asymmetries determine the sign of their difference.

A proposed shortcut from the single Fourier component $\overline{e^{\mp it}c_0(t)}$ fails. Integrating the exact rotating-frame equation controls the matching Fourier component of the *current* instead. The mixed-neighbour integration by parts in (1) avoids that problem and controls a positive quantity.
