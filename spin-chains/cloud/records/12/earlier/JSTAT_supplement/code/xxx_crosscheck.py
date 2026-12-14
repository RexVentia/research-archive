"""Independent sparse propagation for the six finite-space polynomial enclosures."""
import csv
from fractions import Fraction
from pathlib import Path
import sys
import numpy as np
from scipy.sparse.linalg import expm_multiply
from scipy.special import entr

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'baseline'))
from interacting import hamiltonian

N = 14
H = -1j*hamiltonian(N)
cases = list(csv.DictReader((ROOT/'data/xxx_halfline_certificate.csv').open()))
times = sorted({Fraction(row['Jt']) for row in cases})
result = {}
for p in (.5,.25):
    spin = np.sqrt([1-p,p])
    initial = np.array([1.])
    for _ in range(N):
        initial = np.kron(initial, spin)
    for t in times:
        op = float(t)*H
        state = expm_multiply(op, initial, traceA=op.diagonal().sum())
        for d in (1,2,3):
            vectors = np.moveaxis(state.reshape((2,)*N),d,0).reshape(2,-1)
            rho = vectors@vectors.conj().T
            result[p,t,d] = entr(rho.diagonal().real).sum()-entr(np.linalg.eigvalsh(rho)).sum()

with (ROOT/'data/xxx_independent_propagation.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow(['Jt','distance','finite_N14_gap','inside_printed_polynomial_interval'])
    for row in cases:
        t,d=Fraction(row['Jt']),int(row['distance'])
        val=result[.5,t,d]-result[.25,t,d]
        ok=float(row['polynomial_gap_lo'])<val<float(row['polynomial_gap_hi'])
        assert ok
        w.writerow([str(t),d,val,ok])
