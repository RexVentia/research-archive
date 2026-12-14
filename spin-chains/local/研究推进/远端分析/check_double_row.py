"""Check the double-row reduction directly with the unreduced R matrices."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np


def swap(n, i, j):
    """Swap sites in a basis with the leftmost site most significant."""
    a, b = 1 << (n-1-i), 1 << (n-1-j)
    cols = np.arange(2**n)
    rows = np.where((cols & a != 0) == (cols & b != 0), cols, cols ^ (a+b))
    return np.eye(2**n)[rows]


def transfer(n, s, z):
    """Return T(z), T'(z), keeping the inhomogeneity s and K slope fixed."""
    eye = np.eye(2**(n+1), dtype=complex)
    value, deriv = eye, np.zeros_like(eye)
    for j in reversed(range(n)):
        p = swap(n+1, 0, j+1)
        shift = s if j == 0 else 0
        left, right = p + (z-shift)*eye, p + (z+shift)*eye
        deriv = value @ right + left @ deriv @ right + left @ value
        value = left @ value @ right
    k = 2/(1+s*s)
    m = 2**n
    plus, minus = 1+k*(z+1), 1-k*(z+1)
    traced = plus*value[:m, :m] + minus*value[m:, m:]
    slope = (plus*deriv[:m, :m] + minus*deriv[m:, m:]
             + k*(value[:m, :m]-value[m:, m:]))
    return traced, slope


def check(n, step):
    eye = np.eye(2**n)
    f = np.diag(np.repeat([0., 1.], 2**(n-1)))
    bonds = [(eye-swap(n, j, j+1))/2 for j in range(n-1)]
    physical = f + sum(bonds)
    boundary = f + bonds[0]
    d = -1.5*boundary + 6*f @ bonds[0] @ f
    s = 1j*np.tan(step/4)
    conserved = physical + (2*s*s*d/3 + s**4*boundary)/(1-s**4)

    # The original step has two half field phases and two sweeps of half gates.
    phase = np.exp(-0.5j*step)-1
    half = eye + phase*f
    scan = half
    for bond in bonds + bonds[::-1]:
        scan = scan @ (eye + phase*bond)
    scan = scan @ half

    t, _ = transfer(n, s, s)
    zero, deriv = transfer(n, s, 0)
    other, _ = transfer(n, s, 0.07j)
    scale = (1+s*s)/(2*(1+s)**(2*n+1))
    from_transfer = scale * half @ t @ half.conj().T
    generator = -half @ deriv @ half.conj().T / (8*(1-s*s))
    generator -= generator[0, 0]*eye

    # Independent one-magnon check of field sign and site numbering.
    indices = [1 << (n-1-j) for j in range(n)]
    block = physical[np.ix_(indices, indices)]
    momenta = (2*np.arange(n)+1)*np.pi/(2*n)
    waves = np.sin(np.outer(np.arange(n)+0.5, momenta))
    norm = np.linalg.norm
    errors = [
        norm(zero-2*(1-s*s)*eye),
        norm(scan-from_transfer),
        norm(t @ other-other @ t),
        norm(generator-conserved),
        norm(scan @ conserved-conserved @ scan),
        norm(block @ waves-waves*(1-np.cos(momenta))),
    ]
    if not max(errors) < 1e-11:
        raise ArithmeticError((n, step, errors))
    return errors, norm(scan @ physical-physical @ scan)


if __name__ == "__main__":
    print("step   max Frobenius errors for N=2..6")
    print("       T(0)  scan  [T,T]  generator  [scan,H_s]  waves    | min [scan,K]")
    for step in (1/32, 0.7):
        cases = [check(n, step) for n in range(2, 7)]
        errors = np.max([e for e, _ in cases], axis=0)
        print(step, *(f"{e:.3e}" for e in errors), "|", f"{min(r for _, r in cases):.3e}")
