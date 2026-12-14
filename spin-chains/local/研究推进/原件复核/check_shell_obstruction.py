"""Check the simultaneous far-site countermodel at theta=120."""

import csv
import importlib.util
import io
import os
from fractions import Fraction as F
from itertools import product
from math import isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np
import sympy as sp
from mpmath import iv

SRC = Path(__file__).resolve().parents[2] / "资料库原件"
MILLION = 10**6


def coordinates(tensor):
    n = len(tensor) // 2
    a, b, c = tensor[:n, :n], tensor[:n, n:], tensor[n:, n:]
    return (a+c, b+b.conj().T, 1j*(b.conj().T-b), a-c)


def pair_readout(bt, chain):
    density = np.ones((1, 1), complex)
    for j, w in enumerate(chain[:29]):
        if j <= 24:
            t = bt.herm(bt.qmm(bt.qmm(w.conj().T, density), w))
            if j < 24:
                density = bt.herm(coordinates(t)[0])
                continue
            contractions = [bt.herm(a) for a in coordinates(t)]
            continue
        evolved = [bt.herm(bt.qmm(bt.qmm(w.conj().T, d), w)) for d in contractions]
        if j != 28:
            contractions = [bt.herm(coordinates(t)[0]) for t in evolved]
        else:
            return [F(round(float(np.trace(a).real)*MILLION), MILLION)
                    for t in evolved for a in coordinates(t)]


def rotated_bloch(moments):
    ident = sp.eye(2)
    pauli = [ident, sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.diag(1, -1)]
    u = sp.Rational(1, 74)
    c, s = (1-u*u)/(1+u*u), 2*u/(1+u*u)
    gate = sp.diag(1, 1, 1, 1)
    gate[1,1], gate[2,2], gate[1,2], gate[2,1] = c, c, -s, s
    v = []
    for b in pauli[1:]:
        obs = gate.H*sp.kronecker_product(ident, b)*gate
        coeff = [F(sp.trace(sp.kronecker_product(a, d)*obs)/4) for a, d in product(pauli, repeat=2)]
        assert sum(abs(x) for x in coeff) <= 4
        v.append(sum(x*y for x,y in zip(coeff, moments)))
    return tuple(v)


def sqrt_bounds(x):
    grid = 10**12
    k = isqrt((x*grid**2).__floor__())
    return F(k, grid), F(k+1, grid)


def binary_entropy(r):
    assert 0 <= r <= 1
    if r == 1:
        return iv.mpf(0)
    a = iv.mpf(r.numerator)/r.denominator
    return -((1+a)/2)*iv.log((1+a)/2) - ((1-a)/2)*iv.log((1-a)/2)


def asymmetry_bounds(v, error):
    # Each coordinate has absolute error <= error; 2*error bounds its Euclidean error.
    lo, hi = sqrt_bounds(sum(x*x for x in v))
    z = abs(v[2])
    lower = binary_entropy(min(F(1), z+error))-binary_entropy(max(F(0), lo-2*error))
    upper = binary_entropy(max(F(0), z-error))-binary_entropy(min(F(1), hi+2*error))
    return lower, upper


def main():
    iv.dps = 40
    with TemporaryDirectory() as tmp, ZipFile(SRC/"XXX_Fixed_Sector_Replay.zip") as z, ZipFile(SRC/"XXX_Proofs_and_Data.zip") as raw, ZipFile(SRC/"XXX_Extension_Replay.zip") as ext:
        path = Path(tmp)/"block_tensor.py"
        path.write_bytes(z.read("XXX_Fixed_Sector_Replay/continuation/block_tensor.py"))
        spec = importlib.util.spec_from_file_location("archived_block_tensor", path)
        bt = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(bt)
        at100 = {}
        for p in (1,2):
            name = next(n for n in z.namelist() if n.endswith(f"/checkpoint_{p}_100.npz"))
            chain = bt.chain(io.BytesIO(z.read(name)),114)
            assert max(max(w.shape) for w in chain) <= 160
            at100[p] = bt.local_vectors(chain,28)
        at100_lower = [asymmetry_bounds(a,F(5,MILLION))[0]-asymmetry_bounds(b,F(5,MILLION))[1]
                       for a,b in zip(at100[2],at100[1])]
        assert len(at100_lower)==86 and all(x>bt.nn("0.0405") for x in at100_lower)
        print("At 100: all G28,...,G113 in reference centers > 0.0405.")
        margins = {}
        for p in (1, 2):
            data = raw.read(f"work24/checkpoint_{p}_120.npz")
            chain = bt.chain(io.BytesIO(data), 114)
            assert max(max(w.shape) for w in chain) <= 160
            margins[p] = bt.local_vectors(chain, 28)
            if p == 1:
                rotated = rotated_bloch(pair_readout(bt,chain))
        assert len(margins[1]) == len(margins[2]) == 86
        near = asymmetry_bounds(margins[2][0],F(5,MILLION))[0] - asymmetry_bounds(rotated,F(20,MILLION))[1]
        other = [asymmetry_bounds(a,F(5,MILLION))[0]-asymmetry_bounds(b,F(5,MILLION))[1]
                 for a,b in zip(margins[2][1:],margins[1][1:])]
        assert near > bt.nn("0.0009")
        assert all(x > bt.nn("0.0299") for x in other)
        row = next(csv.DictReader(io.StringIO(ext.read("XXX_Extension_Replay/large/results/bridge_120_1.csv").decode())))
        assert F(2,74) < F(row["transferred_radius"])
        print("Contraction bounds: G28 > 0.0009; G29,...,G113 > 0.0299.")
        print("Checked lower endpoints:", float(near.a), min(float(x.a) for x in other))
        print("B-state perturbation norm <= 2/74, inside archived 120 B radius.")


if __name__ == "__main__":
    main()
