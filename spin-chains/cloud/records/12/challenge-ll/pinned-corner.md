# Pinned classical corner and the far-field quantum sign

Consider the half-line ferromagnetic XXX exchange with the end field of strength one and uniform initial tilts $p_A=1/2,p_B=1/4$. The spin direction makes angle $\beta_p=\arccos(1-2p)$ with the vacuum north pole. For numerical comparison use $x=(d+1/2)/\sqrt{\theta}$, $\theta=Jt$. The half-site offset is the microscopic reflection centre of the exact dilute linear problem. No parameters were fitted to choose the diffusivity or curvature. The comparison intervals and sufficient-bound thresholds were chosen after inspecting the finite-time data.

## A classical boundary-value problem

The candidate unit-vector model is the undamped Landau–Lifshitz equation $\partial_\theta \mathbf n=D\,\mathbf n\times\partial_r^2\mathbf n$ on the half-line, with $\mathbf n(0,\theta)=\hat z$ and constant tilted initial/far orientation. The spin convention can change handedness while preserving $n_z$. The bulk one-magnon energy $1-\cos k=k^2/2+O(k^4)$ fixes $D=1/2$. Direction pinning and purity are modelling hypotheses. A slowly varying unit classical end spin must commute to leading order with the end field. An asymptotically pure south pole is excluded by $y_0\le p$. This argument does not prove a pure north pole for the quantum system.

Reflect space and rotate spins by $\pi$ about $z$. The full-line far-field tangents are separated by $2\beta_p$ for $p\le1/2$. In the variable $s=r/\sqrt{D\theta}$ the similarity equation is $\mathbf n\times\mathbf n''=-(s/2)\mathbf n'$. It implies constant curvature $|\mathbf n'|=a$. Take $\mathbf T(0)=\hat z$, an equatorial initial normal and the standard orthogonal frame:
$$
 \mathbf T'=a\mathbf N,\qquad \mathbf N'=-a\mathbf T+\tfrac{s}{2}\mathbf B,\qquad
 \mathbf B'=-\tfrac{s}{2}\mathbf N .
$$
The vortex-filament corner connection relation is
$$
 \exp(-\pi a^2/2)=\cos\beta_p=1-2p .
$$
The spin angle between tangents is the supplement of the filament angle between outgoing geometric rays. The spin convention and formula appear in Misguich, Pavloff and Pasquier, *SciPost Phys.* **7**, 025 (2019), in the paragraph containing “corner angle”. Their quantum protocol joins two half-chains. The mathematical source is Gutiérrez, Rivas and Vega, *Commun. Partial Differ. Equ.* **28** (2003), doi:10.1081/PDE-120021181.

For $B$, $a_B=\sqrt{2\log(2)/\pi}$ is finite. One ODE determines the unadjusted profiles $y_B^{\rm LL}=(1-T_z(\sqrt2\,x))/2$ and $|c_B^{\rm LL}|=\sqrt{y_B^{\rm LL}(1-y_B^{\rm LL})}$. For $A$, $\cos\beta_A=0$. No finite-curvature solution in this class represents the datum. A logarithmic modification, short-distance regularization or a distribution of orientations could matter. Existing domain-wall results do not determine which possibility the quantum end-field quench selects.

## Numerical comparison and quantum sign test

At $\theta=210,d=18$, the classical $B$ result $y_B^{\rm LL}=0.2999$ compares with $y_B=0.2960$ in the $N=260$, bond-dimension 24, step $1/8$ simulation. The pure LL asymmetry is 0.6107 nats versus the numerical 0.5295. On $0.6\le x\le2.5$, $B$ occupation root-mean-square errors at times 30, 80, 150, 210 are 0.0382, 0.0249, 0.0181, 0.0154. Entropy errors are 0.1385, 0.1166, 0.0946, 0.0814 nats. A linear pure-dispersion comparator evolves the stereographic coordinate as $w=(1/\sqrt3)\operatorname{erf}(e^{-i\pi/4}x/\sqrt2)$, $y=|w|^2/(1+|w|^2)$; its occupation errors are 0.0482, 0.0426, 0.0426, 0.0445.

For the quantum spins let $R_p=\sqrt{(1-2y_p)^2+4|c_p|^2}$. Directly from the qubit spectrum and $h(y_A)\le\ln2$,
$$
 G_d\le \ln2-h((1-R_A)/2)-h(y_B)+h((1-R_B)/2).
$$
Thus $0.24\le y_B\le0.76$, $R_B\ge0.90$, $R_A\le0.72$ ensure $G_d\le-0.06438098$ nats. The 631 sampled time/site pairs with $40\le\theta\le210$ and $1.17\le x\le1.34$ all pass. In that subset $y_B$ ranges from 0.25195 to 0.32955, $R_B\ge0.92990$, and $R_A\le0.70803$. The largest numerical gap is $-0.20279$ nats, and the largest orientation-independent upper bound is $-0.18408$. These samples cover a region of the same deterministic simulation. They are neither independent trials nor rigorous enclosures.

It would suffice to prove the three inequalities at $\theta_d=((d+1/2)/1.25)^2$ for all sufficiently large $d$ to show the actual interacting half-line has a negative gap at every such distance. Bounds only along a subsequence give unbounded witnessed distances. Negative averaged gaps on a sequence of spatial intervals escaping to infinity also give unbounded witnessed distances, provided one averages the *individual* gaps, since the gap is nonlinear in the density matrices.

## Rigorous coarse-graining fact for the quantum model

Take an interior interval of $L_t\to\infty$ lattice sites and average translated local states over that interval. For every fixed bond offset the average singlet weight is at most $p/L_t$ by total exchange energy conservation. Any subsequential local limit has zero singlet expectation at every bond. Its cyclic GNS state vector is fixed by each adjacent swap, hence by every finite permutation. The quantum de Finetti theorem represents the state as an average of powers $\rho^{\otimes\infty}$. Zero bond-singlet density forces $\rho$ pure almost surely, since $\operatorname{tr}[(\rho\otimes\rho)h]=(1-\operatorname{tr}\rho^2)/2$. The zero-order spatial limit is therefore a distribution of aligned spin orientations. Concentration on one direction and control of an individual site's asymmetry require more. Taking $L_t/\sqrt t\to0$ permits probing one ray without averaging regions with differing macroscopic orientations.

The exact quantum mean-spin current contains $\langle\mathbf S_j\times\mathbf S_{j+1}\rangle$. Factorization into the two one-spin means discards a connected term. In a length-$L$ belt, the uniform energy budget guarantees only mean bond-current magnitude $O(L^{-1/2})$, while on the similarity scale the predicted classical gradient is $O(1/L)$ for $L\sim\sqrt t$. A quantum derivation must control that connected term at the finer scale, or its cancellation against test-function gradients, and justify the boundary condition. The three-observable test could settle the sign with less information than full convergence.

The script check.py reads the two local-observable CSVs from the previous long-time scan. It reproduces ODE predictions and all quantum sign tests. The summary tables are errors.csv and ray.csv. The 631 individual checks are in ray_points.csv, with selected-time profiles in slices.csv.

An elementary local identity quantifies which quantum correlations can survive at vanishing singlet density. Define $K_j=\langle\mathbf S_j\cdot\mathbf S_{j+1}\rangle-\langle\mathbf S_j\rangle\cdot\langle\mathbf S_{j+1}\rangle$ and $e_j=\langle h_j\rangle$. Then
$$
 \left|K_j-\frac{1-R_j^2}{4}\right|
 \le e_j+|\langle\mathbf S_j\rangle|\,
       |\langle\mathbf S_j\rangle-\langle\mathbf S_{j+1}\rangle|
 \le e_j+\sqrt{e_j}.
$$
The mean of the absolute error on a length-$L$ interval is at most $p/L+\sqrt{p/L}$. A persistent loss of polarization at positive spatial density therefore directly implies a connected nearest-neighbour scalar correlation despite a vanishing average exchange energy. This identity does not determine the antisymmetric connected current in the LL equation.

The three-observable sign test also passes throughout the same ray interval in all six available simulations, spanning chain lengths 144 and 260, bond dimensions 8, 16 and 24, and steps from 1/4 to 1/12. The shorter runs end at 108, the longer ones at 210. Over all six runs, $R_A\le0.70904$, $R_B\ge0.92907$, and the *least negative* sampled gap is about $-0.20269$ nats. See runs.csv. The numerical range is an internal consistency check and does not control systematic asymptotic errors.
