"""Test the fixed-length classical spin approximation at the quantum sign windows."""
import csv
import gzip
import json
import math
import os
from pathlib import Path
from zipfile import ZipFile

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import entr

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "资料库原件" / "Arrival_and_Order_Evidence.zip"
WINDOWS = {16: (6, 7), 50: (11, 14), 100: (15, 20), 200: (22, 28), 400: (30, 40)}


def entropy(q):
    return entr(q) + entr(1-q)


def derivative(t, state):
    spin = state.reshape(-1, 3)
    field = np.zeros_like(spin)
    field[:-1] -= spin[1:]/2
    field[1:] -= spin[:-1]/2
    field[0, 2] -= 1
    return np.cross(field, spin).ravel()


def evolve(p, size, tolerance):
    initial = np.tile([2*math.sqrt(p*(1-p)), 0, 1-2*p], size)
    run = solve_ivp(derivative, (0, max(WINDOWS)), initial, t_eval=list(WINDOWS),
                    method="DOP853", rtol=tolerance, atol=tolerance/100)
    assert run.success
    spins = run.y.T.reshape(len(WINDOWS), size, 3)
    error = np.max(np.abs(np.linalg.norm(spins, axis=2)-1))
    return {t: float(entropy((1-spin[left:right+1, 2])/2).mean())
            for spin, (t, (left, right)) in zip(spins, WINDOWS.items())}, float(error)


def quantum_means(z, member):
    rows = {t: [] for t in WINDOWS}
    with z.open(member) as raw, gzip.open(raw, "rt") as table:
        for row in csv.DictReader(table):
            t = float(row["theta"])
            if t not in WINDOWS:
                continue
            left, right = WINDOWS[t]
            if left <= int(row["d"]) <= right:
                rows[t].append([entropy(float(row["occupation"])),
                                entropy(float(row["small_eigenvalue"])), float(row["asymmetry"])])
    return {t: np.mean(entries, axis=0) for t, entries in rows.items()
            if len(entries) == WINDOWS[t][1] - WINDOWS[t][0] + 1}


def main():
    classical = []
    for size, tol in [(520, 1e-9), (640, 1e-11)]:
        a, ea = evolve(0.5, size, tol)
        b, eb = evolve(0.25, size, tol)
        classical.append(dict(size=size, rtol=tol, length_error=max(ea, eb),
                              mean_gap={t: a[t]-b[t] for t in WINDOWS}))
    quantum = {t: [] for t in WINDOWS}
    with ZipFile(SOURCE) as z:
        for name in sorted(z.namelist()):
            if not name.startswith("horizon-front/") or not name.endswith("_p50.csv.gz"):
                continue
            a = quantum_means(z, name)
            b = quantum_means(z, name.replace("_p50", "_p25"))
            for t in a.keys() & b.keys():
                diagonal, mixed, gap = a[t]-b[t]
                assert abs(diagonal-mixed-gap) < 1e-8
                quantum[t].append(dict(run=Path(name).name.removesuffix("_p50.csv.gz"),
                                       diagonal=diagonal, mixed=mixed, gap=gap))
    result = dict(sites=WINDOWS, classical=classical, quantum=quantum)
    (HERE/"classical_comparison.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf8")
    print(classical)
    for t, rows in quantum.items():
        if rows:
            print(t, len(rows), {key: (min(r[key] for r in rows), max(r[key] for r in rows))
                                 for key in ("diagonal", "mixed", "gap")})


if __name__ == "__main__":
    main()
