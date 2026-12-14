"""Read the saved 114-site checkpoints at d=28,29,30. No evolution is run."""

import argparse
import csv
import hashlib
import os
import sys
from fractions import Fraction as F
from pathlib import Path

os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")

import numpy as np

from forward28 import HERE, WORK, prepare
from watch28 import STEPS, destination, rows

SITES = (28, 29, 30)
TIMES = (F(132), F(267, 2), F(134), F(135))
BASE_CERTIFICATE = HERE / "highrank_certificate.csv"


def profile(state):
    """Right-canonical readout with coordinate errors below the archive's 1e-6.

    For rank <=150 and ||W||_F <13, complex binary64 matmul has Frobenius
    error <=4 gamma_(8k) ||A||_F ||B||_F (unit roundoff 2^-53). For k<=300
    the checked Gram defect therefore implies ||W-polar(W)||_2 <2e-10.
    Normalizing the two-entry center costs <1e-13. For positive trace-one D,
    ||W*D||_F <=1+2e-10. While the running trace error is <1e-6, the two
    products producing W*DW cost <2e-11 in Frobenius norm (<3.5e-10 in
    trace norm). Polar replacement adds <4.1e-10 in trace norm. The exact
    isometry and partial trace contract Hermitian trace error; symmetrizing,
    block addition and final scalar sums fit within 2e-9 total per step.
    Thus 31 steps leave <1e-7 in either occupation or coherence magnitude.
    """
    env = np.ones((1, 1), complex)
    result = {}
    for d in range(max(SITES)+1):
        site = state[f"site_{d}"]
        assert site.dtype == np.complex128 and site.shape[:2] == (len(env), 2)
        assert 0 < site.shape[2] <= 150
        w = site.reshape(len(env), -1)
        if d == 0:
            norm = np.linalg.norm(w)
            assert 0.99 < norm < 1.01
            w = w / norm
        assert np.linalg.norm(w) < 13
        assert np.linalg.norm(w @ w.conj().T - np.eye(len(env))) < 3.1e-12
        full = w.conj().T @ env @ w
        full = (full + full.conj().T)/2
        n = site.shape[2]
        if d in SITES:
            y = float(np.trace(full[n:, n:]).real)
            u = float(abs(np.trace(full[:n, n:])))
            assert 0 < y < 1 and 0 <= u and (1-2*y)**2 + (2*u)**2 < 1
            result[f"y{d}"], result[f"u{d}"] = str(y), str(u)
        env = full[:n, :n] + full[n:, n:]
        assert abs(np.trace(env)-1) < 1e-7
    return result


def read_checkpoint(p, t, ledger):
    path = destination(p, t)
    with path.open("rb") as f:
        assert hashlib.file_digest(f, "sha256").hexdigest() == path.with_suffix(".sha256").read_text().split()[0]
    record = rows(p)[t]
    with np.load(path) as state:
        step, inc, disc = map(int, state["bookkeeping"])
        assert F(step, STEPS) == t and len(state.files) == 115
        assert F(inc, 10**13) == F(record["range_error"])
        assert F(disc, 10**13) == F(record["discard_error"])
        local = profile(state)
    name = "A" if p == 2 else "B"
    for field in ("y28", "u28"):
        assert abs(F(local[field])-F(record[field])) < F(1, 10**8)
    assert 1-2*F(record["y28"]) == F(ledger[f"{name}_center_z"])
    assert 2*F(record["u28"]) == F(ledger[f"{name}_center_b"])
    radius = F(ledger[f"{name}_high_radius"])
    assert 0 < radius < F(1,10)
    return local, radius


def bounds(old, t, d, p, local, radius):
    volume = min(old.cf.volume(114, d, t, p, b=b) for b in (6,7,8))
    assert 0 <= volume < F(1,2)
    prior_e, _, prior_row, _ = old.choose(p, t, d)
    caps = []
    for row, error in ((local, radius), (prior_row, prior_e)):
        old.cf.core.fine.radius = lambda *args: error
        low, high = old.cf.core.fine.asym(row, 114, 1, d, pieces=800)
        pad = old.cf.entropy_padding(row, p, d, error, volume)
        caps.append((low-pad, high+pad))
    low = max(x[0] for x in caps)
    high = min(x[1] for x in caps)
    assert low <= high
    return low, high, volume


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--times", nargs="+", type=F, choices=TIMES, help="e.g. --times 132 133.5")
    parser.add_argument("--certificate", type=Path, default=BASE_CERTIFICATE,
                        help="Radius CSV, e.g. highrank_tight.csv. Results go beside this file.")
    args = parser.parse_args()
    times = args.times or TIMES
    if not __debug__:
        raise SystemExit("Run without -O; assertions verify the inputs.")
    table = args.certificate.resolve()
    if not table.exists():
        raise SystemExit(f"Waiting for {table}.")
    with table.open() as f:
        ledger = {F(r["t"]):r for r in csv.DictReader(f) if r.get("B_center_b")}
    available = [t for t in times if t in ledger and all(
        destination(p,t).with_suffix(".sha256").exists() for p in (1,2))]
    if not available:
        raise SystemExit("No requested time has both verified checkpoints and a radius ledger yet.")
    if not (WORK/"continuation/prefix.py").exists():
        prepare()
    sys.path.insert(0,str(WORK/"continuation"))
    import prefix as old

    output = table.with_name("neighbours.csv" if table == BASE_CERTIFICATE.resolve()
                             else f"neighbours_{table.stem}.csv")
    fields = ["t","d","G_lower","G_upper","sign","A_y","A_u","B_y","B_u",
              "A_radius","B_radius","A_volume","B_volume"]
    results = {}
    if output.exists():
        with output.open() as f:
            results = {(F(r["t"]),int(r["d"])):r for r in csv.DictReader(f)}
    for t in available:
        a, ea = read_checkpoint(2,t,ledger[t])
        b, eb = read_checkpoint(1,t,ledger[t])
        for d in SITES:
            al, ah, va = bounds(old,t,d,2,a,ea)
            bl, bh, vb = bounds(old,t,d,1,b,eb)
            lo, hi = old.down(al-bh), old.up(ah-bl)
            if d == 28:
                # Collar widths and subdivisions may differ. Both enclosures
                # must contain the same physical value, so require overlap.
                assert max(lo,F(ledger[t]["G_lower"])) <= min(hi,F(ledger[t]["G_upper"]))
            sign = "negative" if hi < 0 else "positive" if lo > 0 else "unresolved"
            vals = [str(t),d,old.decimal(lo),old.decimal(hi),sign,a[f"y{d}"],a[f"u{d}"],
                    b[f"y{d}"],b[f"u{d}"],str(ea),str(eb),str(va),str(vb)]
            results[t,d] = dict(zip(fields, vals))
            print(*vals[:5],flush=True)
    temp = output.with_suffix(".new")
    with temp.open("w",newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(results[k] for k in sorted(results))
    temp.replace(output)
    print("Saved",output,"pending times:",[str(t) for t in times if t not in available])


if __name__ == "__main__":
    main()
