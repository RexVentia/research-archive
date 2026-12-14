"""Exact finite-chain independent verification of the marked SSEP and kick identities."""
from fractions import Fraction as F
import numpy as np


def check(n, p):
    states = np.arange(2**n)
    denominator, numerator = p.denominator, p.numerator
    ones = np.ones(len(states), dtype=object)
    counts = np.array([int(x).bit_count() for x in states])
    weights = np.array([
        numerator**int(count)*(denominator-numerator)**(n-int(count))
        for count in counts
    ], dtype=object)
    exchanges = [
        states ^ ((((states >> j) ^ (states >> (j+1))) & 1) * (3 << j))
        for j in range(n-1)
    ]

    def twice_h(function):
        result = 2*(states & 1)*function
        for target in exchanges:
            result += function-function[target]
        return result

    def twice_generator(function):
        result = 2*(function[states | 1]-function)
        for target in exchanges:
            result += function[target]-function
        return result

    # (-2H)^k 1, the Euclidean spin-chain Taylor numerators.
    spin = ones.copy()
    # All (1-p)^|S| have the same denominator denominator**n.
    marks = np.array([
        (denominator-numerator)**int(count)*denominator**(n-int(count))
        for count in counts
    ], dtype=object)
    rhs = [(states >> d & 1)*marks for d in range(n)]
    for k in range(13):
        for d in range(n):
            spin_numer = weights @ ((denominator*((states >> d) & 1)-numerator)*spin)
            classical_numer = -numerator*rhs[d][0]
            assert spin_numer == classical_numer, (n, p, d, k)
        rhs = [twice_generator(f) for f in rhs]
        spin = -twice_h(spin)

    # Test all p including ordinary tilted norms and site n=1 finite boundary.
    deviation = twice_h(twice_h(ones)) - 2*twice_h(ones)
    norm = F(int(weights @ (deviation*deviation)), 16*denominator**n)
    assert norm == (p*(1-p)/2 if n > 1 else 0)


if __name__ == '__main__':
    for n in range(1, 8):
        for p in [F(1,4), F(1,2), F(2,3)]:
            check(n, p)
    print('Finite chains 1–7 sites, all probe positions, 3 rational tilts, Taylor orders 0–12 and the kick variance all agree exactly.')
