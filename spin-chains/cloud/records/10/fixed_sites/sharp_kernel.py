"""Certified one-site asymmetry gaps for a longitudinal field at 0 on the line or half-line.

The reference spin is the initial tilted spin. Basis labels mark the finite
set of spins orthogonal to it. The error includes all discarded sets on Z.
Run with Python 3.10+, NumPy and SciPy, from any directory.
"""
import argparse
import csv
from fractions import Fraction as F
from math import isqrt
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix

from xxx_certificate import decimal_outward, increasing_entropy, sqrt_bounds

OUT = Path(__file__).resolve().parents[1] / 'data'
GRID = 1 << 46
STEP_DEN = 4
DEGREE = 14
BULK_CASES = {F(k, 2): (1, 2, 3, 4, 5) for k in (5, 7, 9, 11, 13)}
HALF_CASES = {F(5,2): (1,2,3), F(7,2): (1,2,3), F(5): (4,), F(13,2): (5,),
              F(17,2): (6,), F(10): (6,7), F(11): (6,), F(23,2): (7,), F(13): (7,), F(29,2): (8,)}
INTMAX = int(np.iinfo(np.int64).max)


def position(b):
    """Bit positions 0,1,2,3,... encode sites 0,+1,-1,+2,..."""
    return -(b//2) if b % 2 == 0 else (b+1)//2


def bit(j):
    return 1 << (2*j-1 if j > 0 else -2*j)


def configurations(cutoff, half_line):
    bits = [b for b in range(2*cutoff) if not half_line or position(b) >= 0]
    items = []
    def extend(start, budget, mask):
        items.append((mask, cutoff-budget))
        for i in range(start, len(bits)):
            b = bits[i]
            w = 1 + abs(position(b))
            if w > budget:
                break
            extend(i+1, budget-w, mask | (1 << b))
    extend(0, cutoff, 0)
    return sorted(items, key=lambda item: item[1])


def transitions(mask, p, half_line):
    """Column of 8 H in coordinates psi_C=(2 sqrt(p(1-p)))^|C| z_C."""
    field = 8*(1-p if mask & 1 else p)
    multiplier = 16*p*(1-p) if mask & 1 else F(4)
    assert multiplier.denominator == field.denominator == 1
    yield mask ^ 1, int(multiplier)
    diagonal = int(field)
    remaining = mask
    while remaining:
        occupied = remaining & -remaining
        j = position(occupied.bit_length()-1)
        remaining -= occupied
        for neighbour_site in (j-1, j+1):
            if half_line and neighbour_site < 0:
                continue
            neighbour = bit(neighbour_site)
            if not mask & neighbour:
                diagonal += 4
                yield mask ^ occupied ^ neighbour, -4
    yield mask, diagonal


def graph(items, p, cutoff, half_line):
    index = {mask: j for j, (mask, _) in enumerate(items)}
    n = sum(weight <= cutoff for _, weight in items)
    row, col, values = [], [], []
    for j, (mask, _) in enumerate(items[:n]):
        for target, value in transitions(mask, p, half_line):
            row.append(index[target]); col.append(j); values.append(value)
    M = coo_matrix((np.array(values, dtype=np.int64), (row, col)), shape=(len(items), n)).tocsr()
    maxrow = int(np.asarray(abs(M).sum(axis=1)).max())
    shell = sum(weight < cutoff for _, weight in items)
    assert M[n:, :shell].nnz == 0
    return M[:n], M[n:, shell:], maxrow, shell


def ceil_sqrt(n):
    root = isqrt(n)
    return root + (root*root != n)


def norm_upper(real, imag):
    """Integer upper bound on Euclidean norm. Coarsen only if required for int64 sums."""
    a, b = np.abs(real), np.abs(imag)
    bound = max(int(a.max()), int(b.max()))
    cap = isqrt(INTMAX // (2*len(real)))
    shift = 0
    while (bound + (1 << shift)-1) >> shift > cap:
        shift += 1
    unit = 1 << shift
    if shift:
        a, b = (a+unit-1) >> shift, (b+unit-1) >> shift
    return unit*ceil_sqrt(int(a @ a) + int(b @ b))


def timestep(state, inside, exterior, maxrow, shell, norm_h):
    """Integrate a polynomial's residual against the exact unitary on Z."""
    zr, zi = state
    end_r, end_i = zr.copy(), zi.copy()
    n = len(zr)
    # Each floor in each lower coefficient contributes <1/GRID per real component.
    error = F(DEGREE*ceil_sqrt(2*n), GRID)
    for k in range(DEGREE+1):
        peak = max(int(np.max(np.abs(zr))), int(np.max(np.abs(zi))))
        assert peak*maxrow < INTMAX//2
        br = exterior @ zr[shell:]
        bi = exterior @ zi[shell:]
        error += F(norm_upper(br, bi), 8*GRID*STEP_DEN*(k+1))
        if k == DEGREE:
            error += F(norm_h*norm_upper(zr, zi), GRID*STEP_DEN*(k+1))
            break
        denominator = 8*STEP_DEN*(k+1)
        zr, zi = (inside @ zi)//denominator, -(inside @ zr)//denominator
        # The positive safety margin also covers abs and endpoint sums.
        assert int(np.max(np.abs(end_r))) + int(np.max(np.abs(zr))) < INTMAX//2
        assert int(np.max(np.abs(end_i))) + int(np.max(np.abs(zi))) < INTMAX//2
        end_r += zr
        end_i += zi
    return (end_r, end_i), error


def asymmetry(state, items, p, sites, delta):
    """Reduced states of the normalized polynomial, with rational spectral enclosures."""
    labels = [x for x, _ in items]
    idx = {x:i for i,x in enumerate(labels)}
    w = 4*p*(1-p)
    max_count = max(x.bit_count() for x in labels)
    weights = [w.numerator**k * w.denominator**(max_count-k) for k in range(max_count+1)]
    re, im = state[0].tolist(), state[1].tolist()
    mass = [weights[x.bit_count()]*(r*r+s*s) for x,r,s in zip(labels,re,im)]
    total = sum(mass)
    assert total > 0
    result = {}
    for d in sites:
        b = bit(d)
        occ = wr = wi = 0
        for j,x in enumerate(labels):
            if x & b:
                i = idx[x ^ b]
                wk = weights[(x ^ b).bit_count()]
                occ += mass[j]
                wr += wk*(re[i]*re[j]+im[i]*im[j])
                wi += wk*(re[i]*im[j]-im[i]*re[j])
        q = F(occ, total)
        # Original-basis occupation, and basis-independent squared Bloch length.
        z = p*(1-q)+(1-p)*q + w*F(wr,total)
        length2 = (1-2*q)**2 + 4*w*F(wr*wr+wi*wi,total*total)
        assert 0 <= z <= 1 and 0 <= length2 <= 1
        sb = sqrt_bounds(length2)
        z_min = min(z,1-z)
        hdiag = increasing_entropy(max(F(0),z_min-delta),min(F(1,2),z_min+delta))
        hstate = increasing_entropy(max(F(0),(1-sb[1])/2-delta),min(F(1,2),(1-sb[0])/2+delta))
        # Intersect with a joint Bloch-coordinate enclosure. The contrast
        # C(a,b)=f(a)-f(hypot(a,b)), f(x)=h((1-x)/2), increases
        # in a=|r_z| and b=|r_perp| throughout the Bloch disk.
        a0=abs(1-2*z)
        b0=sqrt_bounds(length2-a0*a0)
        a_lo,a_hi=max(F(0),a0-2*delta),min(F(1),a0+2*delta)
        b_lo,b_hi=max(F(0),b0[0]-2*delta),min(F(1),b0[1]+2*delta)
        def coordinate_corner(a,b):
            rad=sqrt_bounds(a*a+b*b)
            s0=increasing_entropy((1-a)/2,(1-a)/2)
            s1=increasing_entropy(max(F(0),(1-rad[1])/2),(1-rad[0])/2)
            return s0[0]-s1[1],s0[1]-s1[0]
        lo=max(hdiag[0]-hstate[1],coordinate_corner(a_lo,b_lo)[0])
        hi=hdiag[1]-hstate[0]
        if a_hi*a_hi+b_hi*b_hi<=1:
            hi=min(hi,coordinate_corner(a_hi,b_hi)[1])
        assert lo<=hi
        result[d] = lo,hi
    return result


def certify(p, all_items, cutoff, cases, half_line):
    inside, exterior, maxrow, shell = graph(all_items, p, cutoff, half_line)
    n = inside.shape[0]; kept = all_items[:n]
    assert kept[0] == (0,0)
    # k defects have at most 2k unequal bonds. The sector exchange norm is <= 2k.
    norm_h = 2*max(x.bit_count() for x,_ in kept)+1
    state = np.zeros(n,dtype=np.int64), np.zeros(n,dtype=np.int64)
    state[0][0] = GRID
    error = F(0); result = {}
    for step in range(1, int(max(cases)*STEP_DEN)+1):
        state, increment = timestep(state, inside, exterior, maxrow, shell, norm_h)
        error += increment
        theta = F(step, STEP_DEN)
        if theta in cases:
            # For the exact unit state v and unnormalized numerical w,
            # sin(angle(v,w)) <= ||v-w|| because projection on span(w) minimizes distance.
            # Partial trace contracts this distance; qubit eigenvalues and z are Lipschitz.
            delta = error
            assert delta < F(1,2)
            entropy_error = F(0) # Error is included at the two individual eigenvalues inside asymmetry().
            result[theta] = asymmetry(state, kept, p, cases[theta], delta), error, entropy_error
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--half-line', action='store_true', help='field at an open end; verify the extended distance range')
    half_line = parser.parse_args().half_line
    cutoff = 52 if half_line else 30
    cases = HALF_CASES if half_line else BULK_CASES
    items = configurations(cutoff+1, half_line)
    runs = [certify(p, items, cutoff, cases, half_line) for p in (F(1,2), F(1,4))]
    rows = []
    for theta in sorted(cases):
        (a, ea, sa), (b, eb, sb) = [one[theta] for one in runs]
        for d in cases[theta]:
            lo, hi = a[d][0]-b[d][1]-sa-sb, a[d][1]-b[d][0]+sa+sb
            assert lo > 0 or hi < 0, (theta,d)
            rows.append((str(theta),d,decimal_outward(ea,True,12),decimal_outward(eb,True,12),
                         decimal_outward(sa+sb,True,10),decimal_outward(lo),decimal_outward(hi,True)))
            print(str(theta),d,rows[-1][-2:],flush=True)
    OUT.mkdir(exist_ok=True)
    filename = 'xxx_extended_halfline.csv' if half_line else 'xxx_bulk_certificate.csv'
    with (OUT/filename).open('w',newline='') as out:
        writer = csv.writer(out)
        writer.writerow(('theta','distance','state_error_A','state_error_B','gap_error_upper',
                         'line_gap_lo','line_gap_hi'))
        writer.writerows(rows)

if __name__ == '__main__':
    main()
