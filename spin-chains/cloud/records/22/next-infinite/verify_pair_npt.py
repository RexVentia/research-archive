"""Check the filtered two-site amplitude Taylor coefficients using exact integers."""
from math import comb, factorial
from fractions import Fraction
from pathlib import Path
import csv
import numpy as np


def coefficient_vectors(order):
    # The Taylor recurrence through order n sees only spins 0 through n-1.
    rows = np.arange(2**order, dtype=np.int64)
    swaps = [
        rows ^ ((((rows >> j) ^ (rows >> (j+1))) & 1) * (3 << j))
        for j in range(order-1)
    ]
    diagonal = (2*(rows & 1) + order-1).astype(object)
    powers = [np.ones(len(rows), dtype=object)]
    for _ in range(order):
        old = powers[-1]
        new = diagonal*old
        for swap in swaps:
            new -= old[swap]
        powers.append(new)
    return rows, powers


def product(left, right):
    # Products of derivative arrays before dividing by k!, in variable -it/2.
    return [
        sum(comb(n, j)*left[j]*right[n-j] for j in range(n+1))
        for n in range(len(left))
    ]


def binomial(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def check(d, x, rows, powers):
    w = d+x+2
    env = rows[(rows & ((1<<d) | (1<<x))) == 0]

    def fixed(bits):
        return [v[env | bits] for v in powers[:w+1]]

    a, f01, f10, f11 = [fixed(bits) for bits in (0, 1<<x, 1<<d, (1<<d)|(1<<x))]
    gd = [v[1<<d] for v in powers[:w+1]]
    gx = [v[1<<x] for v in powers[:w+1]]
    b = [v-u for v,u in zip(f01, product(gx,a))]
    c = [v-u for v,u in zip(f10, product(gd,a))]
    e = [v-u-z for v,u,z in zip(f11, product(gd,f01), product(gx,c))]
    assert all(np.all(v == 0) for v in b[:max(1,x)+2])
    assert all(np.all(v == 0) for v in c[:max(1,d)+2])
    assert all(np.all(v == 0) for v in e[:w])

    ballot = 0
    for anchor in range(d+1):
        steps = d+x-2*anchor-1
        count = binomial(steps, d-anchor) - binomial(steps, d-anchor-1)
        ballot += comb(2*anchor+2, anchor+1)*count
    derivative = (-1)**(d+x+1)*4*ballot
    assert np.all(e[w] == derivative) and derivative != 0
    amplitude = Fraction(abs(derivative), 2**w*factorial(w))
    return d,x,len(env),w,str(amplitude),2*w,str(-(amplitude**2))


if __name__ == "__main__":
    result = []
    for order in range(3,14):
        rows, powers = coefficient_vectors(order)
        for d in range(order):
            x = order-d-2
            if 0 <= d < x:
                result.append(check(d,x,rows,powers))
    with Path(__file__).with_name("pair-npt-checks.csv").open("w") as handle:
        writer = csv.writer(handle)
        writer.writerow(("d","x","environment_rows","amplitude_power","abs_amplitude",
                         "partial_transpose_minor_power","minor_coefficient"))
        writer.writerows(result)
    print(f"Exact Taylor recurrence agreed for {len(result)} pairs and all Bernoulli weights.")
