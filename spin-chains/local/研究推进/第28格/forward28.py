"""Forward Strang/TEBD continuation from the archived theta=100 checkpoints."""
import argparse
import csv
import hashlib
import os
import sys
import zipfile
from fractions import Fraction as F
from math import ceil, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
ARCHIVE = PROJECT / "资料库原件/XXX_Fixed_Sector_Replay.zip"
WORK = PROJECT.parent / "tmp/xxx_site28/XXX_Fixed_Sector_Replay"
STEPS = 24
RANKS = {1: 60, 2: 72}


def prepare():
    with ARCHIVE.open("rb") as source:
        digest = hashlib.file_digest(source, "sha256").hexdigest()
    # Accept the original archive and the deterministic public rebuild from cloud/restore.py.
    if digest not in {
        "8147ba1dff2a59a6c8c6a30afde9309ea8833ff6b6f39c7a8b0daf8264508ef7",
        "303b6eee7c67bfbf5ca831abf9aeb2fd774a896569b5f735c9eb8b9f65f9e59b",
    }:
        raise ValueError("Unexpected source archive SHA-256")
    with zipfile.ZipFile(ARCHIVE) as archive:
        for item in archive.infolist():
            name = Path(item.filename)
            if (name.suffix in (".py", ".csv", ".json", ".txt") or
                    name.name in ("checkpoint_1_100.npz", "checkpoint_2_100.npz")):
                target = WORK.parent / name
                if not target.exists():
                    archive.extract(item, WORK.parent)


def evolve(p, stop):
    os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
                      XXX_BASE=str(WORK / "large"))
    sys.path.insert(0, str(WORK / "continuation"))
    # Load the original checkpoint, gate and measurement functions with their
    # supported CLI signature. Only the supplied reverse driver is replaced.
    sys.argv = ["back100.py", str(p), "114", str(STEPS), str(RANKS[p]), "98"]
    import back100 as original
    original.ex = original.ex.conjugate()
    original.g0 = original.g0.conjugate()
    original.g1 = original.g1.conjugate()
    inc = disc = 0
    with (HERE / f"forward_{p}.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["t", "range_error", "discard_error", "y28", "u28"])
        for step in range(1, (stop - 100)*STEPS + 1):
            original.a[0][:, 1, :] *= original.ex
            for right, bonds in ((True, range(113)), (False, range(112, -1, -1))):
                squared = 0
                for j in bonds:
                    residual, projection = original.gate(j, right)
                    squared += (ceil(residual*10**13) + 1)**2
                    inc += ceil(projection*10**13) + 1
                disc += isqrt(squared) + 1
            original.a[0][:, 1, :] *= original.ex
            t = 100 + F(step, STEPS)
            if t >= F(415, 4):
                writer.writerow([str(t), str(F(inc, 10**13)), str(F(disc, 10**13)),
                                 *original.observe(28)])
                f.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("operation", choices=["prepare", "evolve"])
    parser.add_argument("--p", type=int, choices=[1, 2])
    parser.add_argument("--stop", type=int, default=106)
    args = parser.parse_args()
    if args.operation == "prepare":
        prepare()
    else:
        evolve(args.p, args.stop)

