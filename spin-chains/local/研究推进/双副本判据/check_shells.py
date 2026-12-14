"""Evaluate a linear two-copy witness on the archived fixed-tilt XXX trajectories."""
import csv
import gzip
import json
import math
from collections import defaultdict
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1] / "资料库原件" / "Arrival_and_Order_Evidence.zip"
LN2 = math.log(2)
S = 24 / 25
K = math.atanh(S) / (2 * S)


def entropy(p):
    return -sum(x * math.log(x) for x in (p, 1 - p) if x > 0)


def read_table(z, member):
    with z.open(member) as raw, gzip.open(raw, "rt", encoding="utf-8") as stream:
        return {(float(row["theta"]), int(row["d"])): row for row in csv.DictReader(stream)}


def det(row):
    eigen = float(row["small_eigenvalue"])
    return eigen * (1 - eigen)


def collect(z):
    groups = defaultdict(list)
    scan = defaultdict(list)
    for member in sorted(z.namelist()):
        if not member.startswith("horizon-front/") or not member.endswith("_p50.csv.gz"):
            continue
        a = read_table(z, member)
        b = read_table(z, member.replace("_p50", "_p25"))
        mode = Path(member).name.removesuffix("_p50.csv.gz")
        for t in (50, 100, 200, 400, 800, 1000):
            bands = [(name, math.ceil(lo * math.sqrt(t)), math.floor(hi * math.sqrt(t)))
                     for name, lo, hi in (("inner", 1.5, 2), ("outer", 2.8, 3.1))]
            bands += [("scan", d, d+3) for d in range(28, 98)]
            for belt, start, end in bands:
                sites = [(float(t), d) for d in range(start, end + 1)]
                if not sites or any(key not in a or key not in b for key in sites):
                    continue
                x = sum(4 * det(a[key]) for key in sites) / len(sites)
                y = 0.0
                g = 0.0
                for key in sites:
                    q = float(b[key]["occupation"])
                    y += 4 * (q * (1 - q) - det(b[key]))
                    g += float(a[key]["asymmetry"]) - float(b[key]["asymmetry"])
                y /= len(sites)
                g /= len(sites)
                assert 0 <= x <= 1 and 0 <= y <= 1
                sharp = entropy((1 - math.sqrt(y)) / 2) - LN2 * x
                linear = entropy((1 - S) / 2) + K * (S*S - y) - LN2 * x
                assert g <= sharp + 5e-9 and sharp <= linear + 5e-12
                record = dict(mode=mode, start=start, end=end,
                    X=x, Y=y, mean_gap=g, moment_upper=sharp, linear_upper=linear,
                    w=(x+y-1)/4)
                if belt == "scan":
                    scan[t,start].append(record)
                else:
                    groups[t,belt].append(record)
    return groups, scan


if __name__ == "__main__":
    with ZipFile(SOURCE) as z:
        groups, scan = collect(z)
    results = []
    for (t, belt), rows in sorted(groups.items()):
        upper = max(r["linear_upper"] for r in rows)
        results.append(dict(theta=t, belt=belt, sites=[rows[0]["start"], rows[0]["end"]],
            n_runs=len(rows), max_mean_gap=max(r["mean_gap"] for r in rows),
            worst_linear_upper=upper, common_moment_error_to_zero=max(0, -upper / (LN2 + K)),
            runs=rows))
        print(t, belt, results[-1]["sites"], len(rows), f"{upper:+.6f}")
    (HERE / "shell_results.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    # Exploratory only. Require the full complement of runs available at this time.
    # Round the archived one-scalar threshold downward to keep borderline rows out.
    candidates = [dict(theta=t, sites=[d,d+3], n_runs=len(rows),
                       largest_w=max(r["w"] for r in rows),
                       largest_two_moment_upper=max(r["moment_upper"] for r in rows),
                       largest_linear_upper=max(r["linear_upper"] for r in rows))
                  for (t,d),rows in sorted(scan.items())
                  if len(rows)==len(groups[t,"inner"]) and max(r["w"] for r in rows)<0.02726267
                  and max(r["moment_upper"] for r in rows)<0]
    print("Additional windows selected by the two-moment bound:", candidates)
    (HERE/"additional_windows.json").write_text(json.dumps(candidates,indent=2)+"\n",encoding="utf-8")
