"""Integer Taylor certificate for a relational qubit in a fixed Dicke sector.

The computed observables belong to the full open N-site XXX chain.  The M
active sites determine a truncated state whose Hilbert norm error is bounded
uniformly in N.  Polynomial arithmetic, binomial multiplicities and the
final entropy enclosures use integers and rational numbers throughout.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt
from pathlib import Path
import csv

import numpy as np


GRID = 10**13
HERE = Path(__file__).resolve().parent


def downward(x):
    return F((x * GRID).__floor__(), GRID)


def upward(x):
    return -downward(-x)


def decimal(x, digits, upper=False):
    n = -(-x * 10**digits).__floor__() if upper else (x * 10**digits).__floor__()
    return ('-' if n < 0 else '') + f'{abs(n)//10**digits}.{abs(n)%10**digits:0{digits}d}'


def square_root(x):
    assert x >= 0
    s = isqrt((x * GRID**2).__floor__())
    return F(s, GRID), F(s + 1, GRID)


def minus_log_unit(x):
    # -log(x) = 2 atanh((1-x)/(1+x)) on [1/2,1].
    assert F(1, 2) <= x <= 1
    z = (1 - x) / (1 + x)
    terms = 23
    lo = 2 * sum(z**(2*j+1) / (2*j+1) for j in range(terms))
    rem = 2*z**(2*terms+1) / ((2*terms+1)*(1-z*z))
    return lo, lo + rem


LOG2 = minus_log_unit(F(1, 2))


def x_minus_log(x):
    if not x:
        return F(0), F(0)
    y = x
    e = 0
    while 2*y < 1:
        y *= 2
        e += 1
    lo, hi = minus_log_unit(y)
    return x*(lo+e*LOG2[0]), x*(hi+e*LOG2[1])


def entropy_point(x):
    a, b = x_minus_log(x), x_minus_log(1-x)
    return downward(a[0]+b[0]), upward(a[1]+b[1])


def entropy_range(lo, hi):
    assert 0 <= lo <= hi <= 1
    a, b = entropy_point(lo), entropy_point(hi)
    return min(a[0], b[0]), (upward(LOG2[1]) if lo <= F(1, 2) <= hi else max(a[1], b[1]))


def enclose_asymmetry(y, u, obs_norm, state_error):
    # y = unnormalised Taylor occupation, u = squared Taylor coherence.
    e = 2*state_error + state_error**2
    ylo, yhi = max(F(0), downward(y-e)), min(F(1), upward(y+e))
    mlo, mhi = square_root(u)
    mlo = max(F(0), downward(mlo-obs_norm*e))
    mhi = upward(mhi+obs_norm*e)
    qv = min(ylo*(1-ylo), yhi*(1-yhi)), (F(1,4) if ylo <= F(1,2) <= yhi else max(ylo*(1-ylo), yhi*(1-yhi)))
    det = downward(qv[0]-mhi*mhi), upward(qv[1]-mlo*mlo)
    assert 0 < det[0] <= det[1] <= F(1,4)
    llo = downward((1-square_root(1-4*det[0])[1])/2)
    lhi = upward((1-square_root(1-4*det[1])[0])/2)
    hd, hs = entropy_range(ylo, yhi), entropy_range(llo, lhi)
    return {'q': (ylo, yhi), 'u': (downward(mlo*mlo), upward(mhi*mhi)),
            'small_eigenvalue': (llo, lhi), 'asymmetry': (hd[0]-hs[1], hd[1]-hs[0])}


def integer_polynomial(m, time, degree):
    x = np.arange(1 << m, dtype=np.int32)
    # J=2K_m-mI lies between -mI and mI.  Each off-diagonal entry is -1.
    bits = x & 1
    diagonal = 2*bits - m
    edges = []
    for j in range(m-1):
        src = x[(((x >> j) ^ (x >> (j+1))) & 1) != 0]
        dst = src ^ (3 << j)
        edges.append((src, dst))
        diagonal[src] += 1
    diagonal = diagonal.astype(object)
    factor = time / 2
    base, denom_step = factor.numerator, factor.denominator
    power = np.ones(len(x), dtype=object)
    real, imag = power.copy(), np.zeros(len(x), dtype=object)
    denom = 1
    for order in range(1, degree+1):
        nxt = diagonal * power
        for src, dst in edges:
            nxt[src] -= power[dst]
        power = base * nxt
        scale = denom_step * order
        real *= scale
        imag *= scale
        denom *= scale
        target = real if order % 2 == 0 else imag
        if order % 4 in (0, 3):
            target += power
        else:
            target -= power
    return x, real, imag, denom


def grouped_signals(m, d, x, re, im):
    sector = np.array([int(s).bit_count() for s in x], dtype=np.int32)
    masses = re*re + im*im
    bit = 1 << d
    empty = (x & bit) == 0

    def complex_sum(src, dst):
        # Sum of conj(f[dst]) f[src].
        if len(src) == 0:
            return 0, 0
        return (np.dot(re[dst], re[src]) + np.dot(im[dst], im[src]),
                np.dot(re[dst], im[src]) - np.dot(im[dst], re[src]))

    groups = []
    for s in range(m+1):
        mask = sector == s
        src = x[mask & empty]
        remote = complex_sum(src, src ^ bit)
        lr, li = 0, 0
        for j in range(m):
            if j != d:
                v = src[(src & (1 << j)) != 0]
                a, b = complex_sum(v, v ^ bit ^ (1 << j))
                lr += a
                li += b
        groups.append((sum(masses[mask]), sum(masses[mask & ~empty]), *remote, lr, li))
    return groups


def moments(n, k, m, denom, groups):
    def choose(a, b):
        return comb(a, b) if 0 <= b <= a else 0

    norm = occ = rr = ri = lr = li = 0
    for s, (mass, occupied, rs, ims, ls, ims_local) in enumerate(groups):
        w = choose(n-m, k-s)
        wr = choose(n-m-1, k-s-1)
        norm += w*mass
        occ += w*occupied
        rr += wr*rs
        ri += wr*ims
        lr += w*ls
        li += w*ims_local
    unit = comb(n, k)*denom**2
    y = F(occ, unit)
    remote_u = F((rr*rr+ri*ri)*n*n, unit**2*k*(n-k))
    ar, ai = lr+(n-m)*rr, li+(n-m)*ri
    collective_u = F(ar*ar+ai*ai, unit**2*k*(n-k))
    return F(norm, unit), y, remote_u, collective_u


def compute(n, m, time, sites, degree=92):
    assert n % 4 == 0 and m < n and time < m+2
    x, re, im, denom = integer_polynomial(m, time, degree)
    taylor = (time*m/2)**(degree+1) / factorial(degree+1)
    chain_tail = time**(m+1) / factorial(m+1) / (1-time/(m+2))
    state_error = chain_tail + taylor
    rows = []
    for d in sites:
        groups = grouped_signals(m, d, x, re, im)
        by_method = {'all_sites': {}, 'spectator': {}}
        for label, k in [('A', n//2), ('B', n//4)]:
            norm, y, remote_u, collective_u = moments(n, k, m, denom, groups)
            assert abs(norm-1) <= 2*taylor+taylor**2
            # ||s_d^+ Σ_(j≠d) s_j^- / √[k(N-k)]||≤1 within sector k.
            # ||s_d^+ s_M^- / c_p||≤1/c_p; 7/3 exceeds 4/√3.
            for method, u, obs_norm in [('all_sites', collective_u, F(1)),
                                        ('spectator', remote_u, F(2) if label == 'A' else F(7,3))]:
                obs = enclose_asymmetry(y, u, obs_norm, state_error)
                by_method[method][label] = obs['asymmetry']
                rows.extend((n, m, str(time), d, label, method, key, decimal(lo, 9), decimal(hi, 9, True))
                            for key, (lo, hi) in obs.items())
        for method, pair in by_method.items():
            a, b = pair['A'], pair['B']
            lo, hi = a[0]-b[1], a[1]-b[0]
            rows.append((n, m, str(time), d, 'A-B', method, 'asymmetry_gap', decimal(lo,9), decimal(hi,9,True)))
            print(*rows[-1], flush=True)
    print('vector error <=', decimal(state_error, 12, True), flush=True)
    return rows


if __name__ == '__main__':
    rows = compute(240, 14, F(5,2), [1])
    rows += compute(240, 14, F(7,2), [2,3])
    assert all(F(row[-1]) < 0 for row in rows if row[4] == 'A-B')
    with (HERE/'fixed_dicke_certificate.csv').open('w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(('N', 'active_sites', 'theta', 'd', 'state', 'reference', 'observable', 'lower', 'upper'))
        writer.writerows(rows)
