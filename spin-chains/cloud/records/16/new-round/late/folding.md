# Exact folded domain wall for the two original preparations

Apply a Hadamard unitary at every logical spin, so the terminal field becomes $(1-X_0)/2$ while all exchange terms retain their form. Encode a logical rung by the isometry $W|0\rangle=|\uparrow_+\downarrow_-\rangle$, $W|1\rangle=|\downarrow_+\uparrow_-\rangle$. Let $P_{\pm,j}$ exchange sites $j,j+1$ of each arm, $h_{\pm,j}=(1-P_{\pm,j})/2$, and $h_c$ be the singlet projector on the two field-end sites. Swapping the entire adjacent rungs swaps both arms at once; swapping the two sites of the first rung acts as logical $X_0$. The exact folded Hamiltonian is therefore
$$
 K_{\rm fold}=h_c+\sum_{j\ge0}\left(h_{+,j}+h_{-,j}-2h_{+,j}h_{-,j}\right).
$$
The subspace with one spin excitation on every mirror pair is invariant. This equality holds on every finite chain and hence for finite-time local observables in the thermodynamic limit. The folded model has a four-spin correction; it is not the additive uniform Heisenberg wire. The composite rungs can equivalently be viewed as a permutation model, so the folding is not by itself a solution of its dynamics.

The original tilted product becomes a product over mirror pairs of
$$
 u_p|\uparrow_+\downarrow_-\rangle+v_p|\downarrow_+\uparrow_-\rangle,\qquad
 u_p=(\sqrt{1-p}+\sqrt p)/\sqrt2,\quad
 v_p=(\sqrt{1-p}-\sqrt p)/\sqrt2 .
$$
For $p_A=1/2$ this is exactly the sharp all-up versus all-down domain wall. At $p_B=1/4$ opposite-arm mirror partners in every pair are entangled. The original local spin is reconstructed in the folded dynamics by
$$
 \langle\sigma^x_j\rangle=\langle\sigma^z_{+,j}\rangle,\qquad
 \langle\sigma^y_j\rangle=2\langle(\mathbf S_{+,j}\times\mathbf S_{-,j})^z\rangle,\qquad
 \langle\sigma^z_j\rangle=\langle P_{+,j;-,j}\rangle .
$$
In particular $y_j$ is the singlet probability on the mirror pair. Thus ordinary one-arm domain-wall magnetization supplies only one of the three quantities needed for the actual local asymmetry.

If the four-spin corrections are omitted, the new Hamiltonian, $K_{\rm add}$, is the ordinary full-line XXX exchange with a central bond. In the two logical rung space,
$$
 W^\dagger h_{+,j}h_{-,j}W=\tfrac12|\psi^+\rangle\langle\psi^+|,
 \qquad |\psi^+\rangle=(|01\rangle+|10\rangle)/\sqrt2 .
$$
This follows by expanding $(1-P_+)(1-P_-)/4$: projected onto the code, either lone swap is the projector onto the equal-bit states, and the paired swap is the logical swap. In the homogeneous initial state the expectation of the product projection is $u_p^2v_p^2=(1-2p)^2/4$ per bond. At $p_B=1/4$ it is exactly $1/16$, so the additive replacement changes the energy by $1/8$ per bulk bond. This term need not be gradient-suppressed even for a smooth logical profile: it contributes on any locally uniform pure logical state with both amplitudes nonzero.

At $p_A=1/2$ the quartic term initially kills the wall. Denote the wall by $|D\rangle$ and the state with the first rung flipped by $|F\rangle$. Both Hamiltonians satisfy $K|D\rangle=(|D\rangle-|F\rangle)/2$. With $V=K_{\rm fold}-K_{\rm add}$, only the first arm-bond pair contributes to $V|F\rangle$. Since its product projector has expectation $1/4$ on that local bit string, $\|V|F\rangle\|=1$. It follows that
$$
 \|(K_{\rm fold}^2-K_{\rm add}^2)|D\rangle\|=1/2,\qquad
 \|e^{-itK_{\rm fold}}|D\rangle-e^{-itK_{\rm add}}|D\rangle\|
   =t^2/4+O(t^3).
$$
For this finite-excess-energy wall the small-time statement also holds in its infinite incomplete tensor product: finite powers acting initially have finite support. The correction is thus dynamically present even in the clean domain-wall case. These identities neither exclude nor establish a common long-distance exponent, but specify the precise term which a proposed continuum comparison must control.

For a finite folded chain, any encoded pure state has the form $\sum_X c_X |X\rangle_+ |\overline X\rangle_-$, where each bit string labels an arm and $\overline X$ is its complement. The two global arms therefore have exact Schmidt probabilities $|c_X|^2$ at every time. In particular the reduced state of either complete arm is diagonal in the physical $z$ basis. The transverse response and the physical field energy involve correlations between arms, reinforcing the need to measure rung observables if one implements the wall representation.

An algebraic treatment of integrability for an XXX chain with a magnetic boundary already appears in A. De La Rosa Gomez, N. MacKay and V. Regelskis, *How to fold a spin chain: Integrable boundaries of the Heisenberg XXX and Inozemtsev hyperbolic models*, Phys. Lett. A (2017), [arXiv:1610.01523](https://arxiv.org/abs/1610.01523). Their Eq. (2.6) maps monomials in Pauli matrices on the full line to a half-line algebra using model-dependent coefficients. Their Sec. 3 constructs the boundary Hamiltonian and conserved charges this way. The present rung isometry goes in the reverse direction and intertwines state dynamics and joint probabilities on a prescribed invariant subspace. It gives an explicit term that distinguishes the resulting dynamics from the ordinary full-line wall.
