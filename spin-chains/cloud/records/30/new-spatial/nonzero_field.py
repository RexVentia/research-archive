"""Four-site polynomial minors and the exceptional exact five-site ranks."""
from itertools import product

import sympy as s
from sympy.polys.matrices import DomainMatrix


def tests(n, k, field):
    configs = [x for x in product(range(2), repeat=n) if sum(x) == k]
    loc = {x: i for i, x in enumerate(configs)}
    K = s.diag(*[field * x[0] for x in configs])
    for j in range(n - 1):
        perm = s.zeros(len(configs))
        for i, x in enumerate(configs):
            y = list(x)
            y[j], y[j + 1] = y[j + 1], y[j]
            perm[loc[tuple(y)], i] = 1
        bond = (s.eye(len(configs)) - perm) / 2
        K += bond
        if j == 0:
            A = bond
    terms = [A]
    for _ in range(n - 2):
        A = (K*A - A*K).applyfunc(s.expand)
        terms.append(A)
    return configs, s.Matrix.vstack(*terms)


def cut_mode(n, energy):
    vals = [1, 1]
    while len(vals) < n:
        vals.append(s.expand(2*(1 - energy)*vals[-1] - vals[-2]))
    return vals


field = s.symbols("lambda", real=True)
for k in (1, 3):
    xs, mat = tests(4, k, field)
    particle = int(k == 1)
    vals = cut_mode(4, field if particle else -field)
    mode = s.Matrix([vals[x.index(particle)] for x in xs])
    assert (mat*mode).applyfunc(s.expand) == s.zeros(mat.rows, 1)
_, mat = tests(4, 1, field)
minor = mat.extract([2, 6, 10], [0, 1, 2]).det(method="domain-ge")
assert s.factor(minor) == -s.Rational(1, 64)
_, mat = tests(4, 2, field)
minor = mat.extract([1, 2, 7, 8, 13, 14], range(6)).det(method="domain-ge")
assert s.expand(minor - field**2*(2*field**2 - 1)/512) == 0
print("Four-site polynomial minors verified.")

for n in (4, 5):
    dims = []
    for k in range(n + 1):
        xs, mat = tests(n, k, s.sqrt(2)/2)
        if k in (1, n - 1):
            particle = int(k == 1)
            vals = cut_mode(n, s.sqrt(2)/2 if particle else -s.sqrt(2)/2)
            mode = s.Matrix([vals[x.index(particle)] for x in xs])
            assert (mat*mode).applyfunc(s.expand) == s.zeros(mat.rows, 1)
        dims.append(len(xs) - DomainMatrix.from_Matrix(mat, extension=True).rank())
    expected = [1, 1, 1, 1, 1] if n == 4 else [1, 1, 0, 0, 1, 1]
    assert dims == expected
    print(f"lambda=1/sqrt(2), n={n}, exact nullities {dims}")
