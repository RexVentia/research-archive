"""Exact matrix checks of the field and prefix identities used in the report."""
from itertools import product
from math import factorial

import sympy as sp


def comm(left, right):
    return left * right - right * left


def check_prefixes(n):
    basis = list(product((0, 1), repeat=n))
    dim = len(basis)
    index = {x: i for i, x in enumerate(basis)}
    eye = sp.eye(dim)

    def diag(test):
        return sp.diag(*(int(test(x)) for x in basis))

    def exchange(j):
        swap = sp.zeros(dim)
        for i, x in enumerate(basis):
            y = x[:j] + (x[j + 1], x[j]) + x[j + 2:]
            swap[index[y], i] = 1
        return (eye - swap) / 2

    h = [exchange(j) for j in range(n - 1)]
    field = diag(lambda x: x[0])
    total = sum(h, sp.zeros(dim))
    H = total + field
    residual = comm(H, comm(H, field)) - (
        2 * (H**3 - H**2)
        + 2 * total * (eye - field) * total
        - H**2 * total - total * H**2
    )
    assert residual.is_zero_matrix
    c0, c1 = comm(field, h[0]), comm(h[1], h[0])
    mismatch = [diag(lambda x: x[j] != x[j+1]) for j in range(n - 1)]
    d0 = (
        h[0] - mismatch[0]/2 + comm(h[0], c0) + 2*comm(h[1], c0)
        + comm(h[0], c1) + comm(h[1], c1) + comm(comm(h[2], h[1]), h[0])
    )
    assert (d0 - comm(H, comm(H, h[0]))).is_zero_matrix
    aligned = [diag(lambda x: len(set(x[:j+1])) == 1) for j in range(n)]
    for j in range(1, n - 2):
        P = aligned[j]
        R = eye - P
        D = -comm(H, comm(H, R))
        Q = mismatch[j]
        assert (P * h[j] * R * h[j] * P - P * Q/4).is_zero_matrix
        assert (P * D * P - P * Q/2).is_zero_matrix
        assert (R + P*Q - (eye-aligned[j+1])).is_zero_matrix
        assert (D * aligned[j+2]).is_zero_matrix
    print(f'Passed field and aligned-prefix operator identities with {n} spins.')


if __name__ == '__main__':
    check_prefixes(5)
    # h(x) <= x[1+log(1/x)]. For x=1/2500, log(2500)<8 by the partial sum.
    assert sum(sp.Rational(8**k, factorial(k)) for k in range(18)) > 2500
    assert sp.Rational(9, 2500) < 2*sp.Rational(443, 10000)**2
    # For the moments-only threshold x=1/5000, log(5000)<9, h(x)<.002.
    assert sum(sp.Rational(9**k, factorial(k)) for k in range(18)) > 5000
    assert sp.Rational(10, 5000) < sp.Rational(1, 450)
    print('Passed rational entropy thresholds for 2e-4 and 1e-4 witness tolerances.')
