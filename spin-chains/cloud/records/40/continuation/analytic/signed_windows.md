# Signed constraints for the two original preparations

Write $G_d(t)=\Delta_{1/2,d}(t)-\Delta_{1/4,d}(t)$, $g_0=\log2-h(1/4)>0$, and $q_{p,d}(t)=1-\langle a_p,\rho_{p,d}(t)a_p\rangle$. The original chain and both tilts are kept throughout.

## A sharp distinction between ordinary and exceptional rays

For $2/3<\beta\le1$, put $d_v(t)=\lfloor vt^\beta\rfloor$ at $v>0$. Then
\[
  \dim_{\rm H}\left\{v>0:\frac1T\int_0^T |G_{d_v(t)}(t)-g_0|\,dt
                      \ \hbox{does not tend to zero}\right\}\le {2\over\beta}-2 .             \tag{1}
\]
In particular the exceptional set has Hausdorff dimension zero for ballistic rays. Outside this set the time average of the actual gap tends to the strictly positive initial value. The residence time in reversed or tied order has zero density. This strengthens the previous almost-everywhere ballistic result. The exponent in (1) becomes uninformative at the diffusive scale $\beta=1/2$.

Here is the dyadic covering argument. Local continuity on the compact pair of Bloch balls gives $\kappa_\epsilon>0$ such that $|G_d-g_0|\ge\epsilon$ requires $q_{A,d}+q_{B,d}\ge\kappa_\epsilon$; zero sum fixes both starting states. The existing microscopic moment inequality is $\sum_d d^2(q_{A,d}+q_{B,d})\le(3/2)t^2$. Restrict $v$ to any $[a,b]\subset(0,\infty)$ and $t$ to $[T,2T]$. The number of sites in the observable annulus with an $\epsilon$-deviation is at most $C_{a,\beta,\epsilon}T^{2-2\beta}$ at every time for $T$ sufficiently large; the floor changes the lower radius by at most one. If velocities in a family are $T^{-\beta}$ apart, their sites are distinct for all such $t$. A velocity accumulating at least $\delta T^\gamma$ of deviation time in the interval costs this much from a combined time budget $O(T^{3-2\beta})$. A maximal separated subfamily has $\le C\delta^{-1}T^{3-2\beta-\gamma}$ members. Balls of radius $T^{-\beta}$ around these velocities cover all eligible velocities. Put $T=2^n$ and sum their $s$-diameters. The series converges for $s>(3-2\beta-\gamma)/\beta$. For (1) use $\gamma=1$. Failure of convergence of the nonnegative bounded average requires a positive fraction of $\epsilon$-deviations on infinitely many dyadic intervals for some positive rational $\epsilon,\delta$, since otherwise summing the interval contributions gives convergence. Countably many annuli cover all positive velocities.

In more detail, let $A_v(T)=\int_1^T {\bf 1}_{\{G_{d_v(t)}(t)\le0\}}\,dt$ and let $0<\gamma\le1$. For the set with $\limsup_{T\to\infty} \log(1+A_v(T))/\log T\ge\gamma$, use every $\gamma'<\gamma$ in the covering argument, then send $\gamma'\uparrow\gamma$. Sites with $G\le0$ are a special case of deviations since $g_0>0$. The dimension is at most $\min(1,(3-2\beta-\gamma)/\beta)$. For $\beta=1$ this gives $1-\gamma$. At ballistic scaling, the set of velocities with *positive lower* reversal density is even countable. For any finite list of distinct velocities in $[a,b]$, their sites are distinct at all sufficiently large times and are at least $at-1$. The existing bound $\sum_{G_d(t)\le0}d^2\le82t^2$ bounds the sum of lower residence densities over that list by $82/a^2$. Exhaust by rational positive thresholds of lower density and by annuli.

## How often can many fixed sites switch sign?

Let $V_d([s,s+H])$ be the total variation of the real-valued instantaneous gap over one window. Uniformly for all start times and window lengths,
\[
 \sum_{d\ge0}V_d([s,s+H])^2
 \ \le\ 16\big(\sqrt{1/2}+\sqrt{1/4}\big)^2H^2=(12+8\sqrt2)H^2.                    \tag{2}
\]
One may use this to bound complete swings between thresholds $-\gamma$ and $+\gamma$. At most $(3+2\sqrt2)H^2/\gamma^2$ sites can continue to reach both thresholds in *every* sufficiently late length-$H$ window. Individual sites can have different onset times. The minimum spacing between swings need not itself grow at any specified fixed site. A general rate formulation uses $N_{d,\gamma}(T)$ equal to the maximum number of successive opposite-threshold passages completed before $T$. Fatou and (2) imply $\sum_d(\liminf_{T\to\infty}N_{d,\gamma}(T)/T)^2\le(3+2\sqrt2)/\gamma^2$.

We give the proof with the constant. For a single spin $\Delta$ obeys the speed bound $|d\Delta|\le2\,ds_{\rm FS}$ along any purification, as shown in the existing spatial comparison in large/work/theory.md. At fixed $d$, all Hamiltonian terms supported on the complement give zero first-order change of the reduced state. The onsite longitudinal field, if present, rotates the state around its dephasing axis and leaves $\Delta$ invariant. Therefore only the at most two incident exchange projections contribute to the entropy speed. If $e_{p,j}=\langle h_j\rangle_{p,t}$ and $e_{p,-1}=0$, then
\[
 |\partial_t\Delta_{p,d}(t)|\le
 2\big(\sqrt{e_{p,d-1}}+\sqrt{e_{p,d}}\big) .
\]
For a proof covering a pure reduced state, on a finite chain use the interaction picture for all nonincident terms and the possible onsite field. The reference unitary acts separately on the spin and its complement and leaves its asymmetry invariant. The instantaneous purified speed along the remaining evolution is bounded by the sum of the two square roots. Integrate the purified speed on each subinterval. This gives total variation bounded by the integral on every finite chain. Sum over sites by the $\ell^2$ triangle inequality, use $\sum_j e_{p,j}\le p$, then add the two preparations. For the thermodynamic limit, the variation on each finite time partition converges by local convergence. Total variation is lower semicontinuous, so finite sums of squared variations and then the infinite sum share the same bound. A passage between opposite thresholds costs variation at least $2\gamma$.

## A uniform phase-motion test for a fixed-sign endpoint

If $G_0(t)\le-\gamma<0$ eventually, the $p=1/4$ transverse coherence $m_0(t)$ of preparation B is nonzero and must keep changing its argument. If $G_0(t)\ge\gamma>0$ eventually, the same conclusion applies to the $p=1/2$ coherence of preparation A. To quantify it, let $x_\gamma\in(0,1/2]$ solve $h(x_\gamma)=\gamma$ and set $a_\gamma=\sqrt{x_\gamma(1-x_\gamma)}$. The upper envelope $\Delta\le h((1-\sqrt{1-4|m|^2})/2)$ requires $|m_0(t)|\ge a_\gamma$ for the winning tilt. The known scalar torque bound gives
\[
 \left|T^{-1}\int_s^{s+T}m_0(t)\,dt\right|\le
 \frac{L+1}{2T}+\sqrt{p/L}.
\]
Choose any $L$ and $T$ making the right side less than $a_\gamma/2$, such as $L=\lceil16p/a_\gamma^2\rceil$ and $T>2(L+1)/a_\gamma$. On every sufficiently late interval of that duration the phase must visit directions outside any arc of width $2\pi/3$. Otherwise projection along the arc's midpoint bounds the average from below by $a_\gamma/2$. A continuous lift of the phase therefore accumulates variation greater than $2\pi/3$ per such window. This need not imply net winding, since the phase can retrace its path. The premise concerns a uniform nonzero late margin, which has not been proved for either sign.
