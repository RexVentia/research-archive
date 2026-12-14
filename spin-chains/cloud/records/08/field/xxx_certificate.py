"""Certified one-site entropy gaps after a field quench in the half-line XXX chain.

All decisions and all enclosures use integer or rational arithmetic. Numpy
object arrays accelerate the integer-vector operations. Output bounds are
rounded outwards. Site 1 carries the field; d=1 denotes site 2.
"""
from fractions import Fraction as F
from math import factorial, isqrt
from pathlib import Path
import csv
import numpy as np

OUT = Path(__file__).resolve().parents[1] / 'data'
N = 14
K = 192
GRID = 10**32
TIMES = (F(5, 2), F(7, 2))
DISTANCES = (1, 2, 3)


def sqrt_bounds(x, scale=GRID):
    lower_integer = isqrt(x.numerator * scale**2 // x.denominator)
    return F(lower_integer, scale), F(lower_integer+1, scale)


def log_on_one_to_two(x):
    # log(x) = 2 atanh((x-1)/(x+1)). For x in [1,2], |z| <= 1/3.
    z = (x-1) / (x+1)
    power = z
    result = F(0)
    count = 40
    for j in range(count):
        result += power / (2*j+1)
        power *= z*z
    return 2*result, 2*(result + power/((2*count+1)*(1-z*z)))


LOG2 = log_on_one_to_two(F(2))


def log_bounds(x):
    assert 0 < x <= 1
    n = 0
    while x < 1:
        x *= 2
        n += 1
    lo, hi = log_on_one_to_two(x)
    return lo-n*LOG2[1], hi-n*LOG2[0]


def entropy_at(x):
    if x == 0 or x == 1:
        return F(0), F(0)
    lo, hi = log_bounds(x)
    clo, chi = log_bounds(1-x)
    return -x*hi-(1-x)*chi, -x*lo-(1-x)*clo


def grid_down(x):
    return F(x.numerator*GRID//x.denominator, GRID)


def grid_up(x):
    return -grid_down(-x)


def increasing_entropy(lo, hi):
    # Entropy is increasing on [0,1/2]. Grid reduction keeps the log series small.
    assert 0 <= lo <= hi <= F(1, 2)
    return entropy_at(grid_down(lo))[0], entropy_at(grid_up(hi))[1]


def twice_hamiltonian(n):
    labels = np.arange(1 << n)
    # Site 1 is bit zero. Only unequal neighboring bits contribute to I-SWAP.
    links = []
    for j in range(n-1):
        active = labels[(((labels >> j) ^ (labels >> (j+1))) & 1) == 1]
        partner = active ^ (3 << j)
        links.append((active, partner))

    def apply(vector):
        result = (2*(labels & 1)).astype(object) * vector
        for active, partner in links:
            result[active] += vector[active] - vector[partner]
        return result
    return apply


def taylor_vectors(n, degree, times):
    # Each basis amplitude is its initial amplitude times a common factor
    # within this calculation; use number conservation to strip the initial weight.
    apply = twice_hamiltonian(n)
    powers = np.ones(1 << n, dtype=object)
    denom = {t: (2*t.denominator)**degree*factorial(degree) for t in times}
    current = denom.copy()
    real = {t: np.zeros(1 << n, dtype=object) for t in times}
    imag = {t: np.zeros(1 << n, dtype=object) for t in times}
    for k in range(degree+1):
        for t in times:
            target = real[t] if k % 2 == 0 else imag[t]
            sign = 1 if k % 4 in (0, 3) else -1
            target += sign * current[t] * powers
            if k < degree:
                current[t], rem = divmod(current[t]*t.numerator, 2*t.denominator*(k+1))
                assert rem == 0
        if k < degree:
            powers = apply(powers)
    return {t: (real[t], imag[t]) for t in times}


def asymmetry_interval(real, imag, p, d, n):
    a, b = p.numerator, p.denominator
    counts = [k.bit_count() for k in range(1 << n)]
    D0, D1, cr, ci = 0, 0, 0, 0
    for i in range(1 << n):
        if i & (1 << d):
            continue
        j = i | (1 << d)
        w = a**counts[i] * (b-a)**(n-1-counts[i])
        r0, i0, r1, i1 = real[i], imag[i], real[j], imag[j]
        D0 += w*(b-a)*(r0*r0+i0*i0)
        D1 += w*a*(r1*r1+i1*i1)
        cr += w*(r0*r1+i0*i1)
        ci += w*(i0*r1-r0*i1)
    tot = D0+D1
    z = F(min(D0,D1), tot)
    r2 = F((D0-D1)**2 + 4*a*(b-a)*(cr*cr+ci*ci), tot**2)
    assert 0 <= r2 <= 1
    lo_r, hi_r = sqrt_bounds(r2)
    hdiag = increasing_entropy(z, z)
    hstate = increasing_entropy(max(F(0), (1-hi_r)/2), (1-lo_r)/2)
    return hdiag[0]-hstate[1], hdiag[1]-hstate[0]


def gap_error(t, n, degree):
    # First term is bounded by a geometric series once n+2 > t.
    tail = t**(n+1)/factorial(n+1)/(1-t/(n+2))
    eta = (n*t)**(degree+1)/factorial(degree+1)
    error = F(0)
    for p in (F(1,2), F(1,4)):
        delta = sqrt_bounds(p)[1]*tail + 2*eta
        error += 2*increasing_entropy(delta, delta)[1]
    return error


def decimal_outward(x, up=False, digits=8):
    scale = 10**digits
    v = -((-x.numerator*scale)//x.denominator) if up else x.numerator*scale//x.denominator
    sign = '-' if v < 0 else ''
    v = abs(v)
    return f'{sign}{v//scale}.{v%scale:0{digits}d}'


def main():
    OUT.mkdir(exist_ok=True)
    waves = taylor_vectors(N, K, TIMES)
    rows = []
    for t in TIMES:
        error = gap_error(t, N, K)
        for d in DISTANCES:
            a = asymmetry_interval(*waves[t], F(1,2), d, N)
            b = asymmetry_interval(*waves[t], F(1,4), d, N)
            lo, hi = a[0]-b[1], a[1]-b[0]
            left, right = lo-error, hi+error
            assert left > 0 or right < 0
            rows.append((str(t),d,decimal_outward(lo),decimal_outward(hi,True),
                         decimal_outward(error,True),decimal_outward(left),
                         decimal_outward(right,True)))
    initial_lo, initial_hi = entropy_at(F(1,2)), entropy_at(F(1,4))
    assert initial_lo[0]-initial_hi[1] > F(13,100)
    with (OUT/'xxx_halfline_certificate.csv').open('w',newline='') as f:
        w = csv.writer(f)
        w.writerow(('Jt','distance','polynomial_gap_lo','polynomial_gap_hi',
                    'total_gap_error_upper','halfline_gap_lo','halfline_gap_hi'))
        w.writerows(rows)
    for row in rows:
        print(*row)


if __name__ == '__main__':
    main()
