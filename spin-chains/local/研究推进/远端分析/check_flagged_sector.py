"""Check charge-balanced readouts against direct dynamics, with and without cut bonds."""

from itertools import combinations
from math import comb, sqrt

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply


def generator(states, n, cuts):
    index = {x: i for i, x in enumerate(states)}
    rows, cols, data = [], [], []
    for i, x in enumerate(states):
        diag = float(x & 1)
        for j in range(n - 1):
            if j not in cuts and ((x >> j) ^ (x >> (j + 1))) & 1:
                rows.append(index[x ^ (3 << j)])
                cols.append(i)
                data.append(-0.5)
                diag += 0.5
        rows.append(i)
        cols.append(i)
        data.append(diag)
    return coo_matrix((data, (rows, cols)), shape=(len(states), len(states))).tocsr()


def observe(states, psi, d, ref=None, flag=None, label=None):
    index = {x: i for i, x in enumerate(states)}
    occ, mag = 0.0, 0j
    for i, x in enumerate(states):
        if flag is not None and ((x >> flag) & 1) != label:
            continue
        if (x >> d) & 1:
            occ += abs(psi[i]) ** 2
        elif ref is None or (x >> ref) & 1:
            raised = x ^ (1 << d)
            if ref is not None:
                raised ^= 1 << ref
            mag += psi[index[raised]].conjugate() * psi[i]
    return occ, mag


def run(a, b, d, t, connected):
    f = 2 * b + 1
    r, k = a + f, a + 2 * f
    n = 2 * k
    ref, flag = a + b, r + b
    states = [sum(1 << i for i in bits) for bits in combinations(range(n), k)]
    initial = np.zeros(len(states))
    for i, x in enumerate(states):
        j = (x & ((1 << r) - 1)).bit_count()
        bits = (x >> r) & ((1 << f) - 1)
        for label, p in enumerate([0.5, 0.25]):
            if bits == label * ((1 << f) - 1):
                q = k - j - f * label
                initial[i] = sqrt(p**j * (1-p)**(r-j) / (2 * comb(k, q)))
    assert abs(initial @ initial - 1) < 1e-12
    cuts = set() if connected else {a - 1, r - 1, k - 1}
    evolved = expm_multiply((-1j * t) * generator(states, n, cuts), initial)
    originals = list(range(1 << a))
    h = generator(originals, a, set())
    errors = []
    for label, p in enumerate([0.5, 0.25]):
        phi = np.array([sqrt(p**x.bit_count() * (1-p)**(a-x.bit_count())) for x in originals])
        y, m = observe(originals, expm_multiply((-1j*t)*h, phi), d)
        u, v = observe(states, evolved, d, ref, flag, label)
        errors.append((abs(2*u-y), abs(2*v/sqrt(p*(1-p))-m)))
    print(f"a={a} b={b} d={d} t={t} connected={connected} N={n} k={k}")
    for label, (dy, dm) in zip("AB", errors):
        print(f"  {label}  |dy|={dy:.10g}  |dm|={dm:.10g}")
    return max(max(pair) for pair in errors)


if __name__ == "__main__":
    assert run(4, 0, 1, 2.5, False) < 1e-12
    assert run(2, 1, 0, 0.02, False) < 1e-12
    # The theoretical bound in the note is larger than these observed errors.
    run(2, 1, 0, 0.02, True)
