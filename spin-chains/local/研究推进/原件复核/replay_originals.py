"""Run an archived replay unmodified in its own temporary directory."""

import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile


def run(stem):
    originals = Path(__file__).resolve().parents[2] / "资料库原件"
    with TemporaryDirectory(prefix="spin_replay_") as scratch:
        with ZipFile(originals / f"{stem}.zip") as archive:
            archive.extractall(scratch)
        root = Path(scratch) / stem
        env = {**os.environ, "PYTHONUTF8": "1", "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"}
        # Python integer coefficients and Fraction denominators can exceed the
        # default string conversion cap in a long rational certificate.
        env["PYTHONINTMAXSTRDIGITS"] = "0"
        if stem == "JSTAT_supplement":
            research = Path(scratch) / "research"
            destination = Path(__file__).resolve().parent
            for args, output in [
                (["xx_crossover/check_joint.py"], "xx_crossover/joint_checks.csv"),
                (["diagnostic/continuous_order.py", "--d", "26", "--out", "pointwise26.csv"],
                 "pointwise26.csv"),
            ]:
                subprocess.run([sys.executable, "-X", "utf8", *args], cwd=research, env=env, check=True)
                shutil.copyfile(research / output, destination / Path(output).name)
            return
        subprocess.run([sys.executable, "-X", "utf8", "replay.py"], cwd=root, env=env, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", choices=["XXX_Extension_Replay", "XXX_Fixed_Sector_Replay", "JSTAT_supplement"])
    run(parser.parse_args().archive)
