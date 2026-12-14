"""Pauli expectations in the polar-corrected right-canonical reference state.

readout(state, d)[axis] returns four Fractions (x, dx, ex, edx).
Here x estimates <O>, dx estimates +i<[Q,O]>, and ex and edx enclose
their absolute readout errors. For exp(-i alpha Q) applied to the state,
use x + alpha*dx with error ex + abs(alpha)*edx, then add the Taylor
remainder, state error and finite-volume effects separately.

Reproduction check with WORK from forward28 (no new evolution):

    with np.load(WORK.parent / "anchor_108_1.npz") as state:
        center = readout(state, 28)
        print([float(center[k][0]) for k in "XYZ"])

This gives approximately (0.793252479, 0.220178326, 0.513586442).

Numerical bound under the original binary64 assumptions
------------------------------------------------------
The exact reference uses the normalized first tensor and the row polar
isometries U of the other saved tensors. Only the prefix through the last
Pauli letter matters. For a row isometry U and a Hermitian Pauli P the map

    T(D) = sum_st P_st (U* D U)_st

contracts trace norm by duality, since its adjoint inserts a unit-norm
Pauli (transposed) alongside a test matrix. This works even when D has
both signs. The initial D is [1]. The following bounds apply inductively
while the trace error is <1e-6, hence ||D_computed||_F <= 1.000001.

Use standard complex GEMM, with error in Frobenius norm bounded by
4 gamma(8k) ||A||_F ||B||_F, gamma(j)=j/(2**53-j), inner dimension k.
Indeed each real or imaginary output sums 2k real products, so the
componentwise dot-product bound followed by Cauchy-Schwarz suffices.
The generous last digits below also cover gradual underflow (even 10**10
operations with operands below 20 contribute <1e-290). The checked norms
imply true ||W||_F < 12.4 and computed Gram defect < 3.2e-12, allowing
for norm evaluation and diagonal subtraction. Thus the true Gram defect
is < 3.2e-12 + 4 gamma(2400) 12.4**2 < 1.68e-10. Consequently
||W-U||_2 < 9e-11, also covering first-site normalization (at most 300
entries, norm between .99 and 1.01). Replacing U by W in this step
costs < 1.81e-10 in trace norm by the product inequality.

For H = W* D W both GEMMs have k <= 150. The first product has Frobenius
norm <= 1.000002, since ||W||_2 <= 1+9e-11. Each GEMM costs < 6.62e-12
in Frobenius norm, so even after propagating the first error the total
is < 1.34e-11. Hermitian projection is contractive. Multiplication by
sqrt(300) converts to trace norm before applying the contractive Pauli
block sum. Rounding the projection, block sum and final real trace adds
< 1e-12 in total (unit-norm-scale matrices, block addition in Frobenius
norm followed by sqrt(150), trace sum at most 150 terms with absolute
diagonal sum bounded by trace norm). Hence 4.3e-10 per site suffices.
Through 114 sites this is below 5e-8, closing the induction. Fractions
preserve the computed binary64 centers and all coefficient sums exactly.
"""

from fractions import Fraction as F

import numpy as np


STEP_ERROR = F("4.3e-10")
WORD_ERROR = F("5e-8")


def _transfer(w, env, axis):
    h = w.conj().T @ env @ w
    h = (h + h.conj().T) / 2
    n = len(h) // 2
    if axis == "I":
        return h[:n, :n] + h[n:, n:]
    if axis == "Z":
        return h[:n, :n] - h[n:, n:]
    if axis == "X":
        return h[:n, n:] + h[n:, :n]
    if axis == "Y":
        # h_01 is the conjugate of rho_01 after tracing out the bond.
        # Standard Y gives +2 Im(h_01) = -2 Im(rho_01).
        return -1j * (h[:n, n:] - h[n:, :n])
    raise ValueError(f"Invalid Pauli letter {axis!r}")


class _Prefix:
    """Reuse the identity contractions to the left of each local word."""

    def __init__(self, state, stop):
        if not 1 <= stop <= 114:
            raise ValueError("The certified prefix spans 1 to 114 sites.")
        self.tensors = []
        self.env = [np.ones((1, 1), dtype=complex)]
        for j in range(stop):
            site = state[f"site_{j}"]
            left = len(self.env[j])
            if (site.dtype != np.complex128 or site.ndim != 3
                    or site.shape[:2] != (left, 2) or not 1 <= site.shape[2] <= 150):
                raise ValueError(f"Unexpected tensor at site {j}")
            w = site.reshape(left, -1)
            if j == 0:
                norm = np.linalg.norm(w)
                if not 0.99 < norm < 1.01:
                    raise ValueError("First tensor norm outside the certified range")
                w = w / norm
            if not (np.linalg.norm(w) < 12.39 and
                    np.linalg.norm(w @ w.conj().T - np.eye(left)) < 3.1e-12):
                raise ValueError(f"Right-canonical check failed at site {j}")
            self.tensors.append(w)
            if j + 1 < stop:
                self.env.append(_transfer(w, self.env[j], "I"))

    def expectation(self, start, word):
        if not word or start < 0 or start + len(word) > len(self.tensors):
            raise ValueError("Pauli support outside the loaded prefix")
        env = self.env[start]
        for j, axis in enumerate(word, start):
            env = _transfer(self.tensors[j], env, axis)
        return F(float(np.trace(env).real))


def word_expectation(state, start, word):
    """Fraction center with absolute error <= WORD_ERROR, zero-based sites."""
    return _Prefix(state, start + len(word)).expectation(start, word)


def readout(state, d):
    """Read a saved np.load checkpoint. See the module for signs and bounds."""
    from dress_operators import first

    terms = {axis: first(d, axis) for axis in "XYZ"}
    stop = d + 1
    for polynomial in terms.values():
        for start, word in polynomial:
            stop = max(stop, start + len(word))
    prefix = _Prefix(state, stop)
    result = {}
    for axis, polynomial in terms.items():
        x = prefix.expectation(d, axis)
        dx = edx = F(0)
        for (start, word), coeff in polynomial.items():
            dx += coeff * prefix.expectation(start, word)
            edx += abs(coeff) * (start + len(word)) * STEP_ERROR
        result[axis] = (x, dx, (d + 1) * STEP_ERROR, edx)
    return result
