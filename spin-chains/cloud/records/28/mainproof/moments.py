"""Recompute the first five spectral moments in the three-spin configuration basis."""
from fractions import Fraction
from itertools import product

import sympy as sp

p = sp.symbols('p')
configs = list(product((0, 1), repeat=3))


def swapped(config, j):
    return config[:j] + (config[j + 1], config[j]) + config[j + 2:]


def act(values):
    result = {}
    for x in configs:
        jumps = sum(values[x] - values[swapped(x, j)] for j in (0, 1))
        result[x] = x[0] * values[x] + jumps / 2
    return result


def expectation(values):
    return sp.factor(sum(
        values[x] * p**sum(x) * (1-p)**(3-sum(x)) for x in configs
    ))


values = {x: sp.Integer(1) for x in configs}
moments = []
for k in range(6):
    moments.append(expectation(values))
    values = act(values)

v = p * (1-p)
expected = [1, p, p, p+v/2, p+3*v/2, (35*p-27*p*p)/8]
assert all(sp.simplify(x-y) == 0 for x, y in zip(moments, expected))
print('M0 through M5:', moments)

alpha = sp.Rational(4, 15)
lb = sp.factor(2*alpha*(moments[3]-moments[2]) - alpha**2*(moments[5]-moments[4]))
assert sp.simplify(lb-2*v/15) == 0
print('Asymptotic deficit lower bound:', lb)

for tilt in (Fraction(1, 2), Fraction(1, 4)):
    variance = tilt * (1-tilt)
    m5 = (35*tilt-27*tilt**2)/8
    finite = max(Fraction(0), variance-Fraction(1, 200))**2/(4*m5)
    print(f'p={tilt}: L=200 gives {finite}, long windows give {2*variance/15}.')
