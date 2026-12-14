"""Numerical cross-check using the full 19-spin physical basis, with a bulk or an end field."""
import argparse
import csv
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.special import entr

DATA = Path(__file__).resolve().parents[1] / 'data'


def finite_gaps(n, field_site, sites_by_time, step):
    labels = np.arange(1 << n, dtype=np.int32)
    # Tensor axis zero is the most significant binary digit.
    diagonal = ((labels >> (n-1-field_site)) & 1).astype(float)
    rows, cols = [], []
    for j in range(n-1):
        unequal = labels[(((labels >> j) ^ (labels >> (j+1))) & 1) != 0]
        diagonal[unequal] += 0.5
        rows.append(unequal)
        cols.append(unequal ^ (3 << j))
    row = np.concatenate(rows)
    col = np.concatenate(cols)
    h = coo_matrix((np.full(len(row), -0.5), (row, col)), shape=(len(labels), len(labels))).tocsr()
    h.setdiag(diagonal)
    generator = (-1j)*h
    del row, col, rows, cols, h
    start, stop = min(sites_by_time), max(sites_by_time)
    count = int((stop-start)/step)+1
    out = {}
    for p in (0.5, 0.25):
        spin = np.sqrt([1-p, p])
        initial = np.ones(1)
        for _ in range(n):
            initial = np.kron(initial, spin)
        states = expm_multiply(generator, initial, start=float(start), stop=float(stop), num=count,
                               traceA=-1j*diagonal.sum())
        for theta, sites in sites_by_time.items():
            i = (theta-start)/step
            assert i.denominator == 1
            state = states[int(i)].reshape((2,)*n)
            for d in sites:
                local = np.moveaxis(state, field_site+d, 0).reshape(2,-1)
                rho = local @ local.conj().T
                asymmetry = entr(rho.diagonal().real).sum() - entr(np.linalg.eigvalsh(rho)).sum()
                out[p,theta,d] = asymmetry
        del states
    return {(t,d):out[0.5,t,d]-out[0.25,t,d] for t,sites in sites_by_time.items() for d in sites}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--half-line', action='store_true')
    half_line = parser.parse_args().half_line
    name = 'xxx_extended_halfline' if half_line else 'xxx_bulk_certificate'
    output = 'xxx_extended_halfline_crosscheck' if half_line else 'xxx_bulk_crosscheck'
    with (DATA/f'{name}.csv').open() as src:
        rows = list(csv.DictReader(src))
    cases = {}
    for row in rows:
        cases.setdefault(Fraction(row['theta']),[]).append(int(row['distance']))
    data = finite_gaps(19, 0 if half_line else 9, cases, Fraction(1,2) if half_line else Fraction(1))
    with (DATA/f'{output}.csv').open('w', newline='') as dst:
        out = csv.writer(dst)
        out.writerow(('theta','distance','N19_gap','inside_infinite_interval'))
        for row in rows:
            t = Fraction(row['theta'])
            d = int(row['distance'])
            value = data[t,d]
            lo, hi = float(row['line_gap_lo']), float(row['line_gap_hi'])
            assert (value > 0) == (lo > 0)
            out.writerow((str(t), d, value, lo <= value <= hi))

if __name__ == '__main__':
    main()
