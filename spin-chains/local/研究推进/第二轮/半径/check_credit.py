"""Replay the radius improvements and the theta=135, d=29 cap comparison."""
import csv
import sys
from fractions import Fraction as F
from pathlib import Path

sys.dont_write_bytecode = True
from radius_credit import OLD, credit135, distance_credit, early_credit, extra_credit

sys.path.insert(0,str(OLD))
from forward28 import WORK
from improve50 import getrow, single_thread
from spherical28 import bound

single_thread()
sys.path.insert(0,str(WORK/"continuation"))
import prefix as old


def decimal(x):
    return old.decimal(old.up(x))


def check_totals(row):
    assert all(0 < F(row[key]) < F("0.09") for key in ("range_error","discard_error"))


def replay(p,interval):
    label = "A" if p == 2 else "B"
    def entry(key):
        return F(interval[label+"_"+key])

    source = old.PRIOR/"next-certs/next-shell"
    for steps,rank,t in ((144,36,40),(192,48,50)):
        check_totals(getrow(source/f"run_{p}_72_{steps}_{rank}.csv",t))
    check_totals(getrow(OLD/f"improve50_{p}.csv",100))
    late = getrow(OLD/f"high28_{p}.csv",135)
    check_totals(late)
    with (OLD/f"transfer100_{p}.csv").open() as f:
        bridge = {k:F(v) for k,v in next(csv.DictReader(f)).items()}

    projection = F(late["range_error"])-35*32*2*113*F("2.499e-9")
    discard = F(late["discard_error"])
    # The split entry also absorbs the published 1e-10 upward rounding.
    split = entry("base_radius")-bridge["transferred_upper"]-projection-discard-F("2e-6")
    assert projection > 0 and split > 0
    radius = entry("radius")-credit135(p)
    row = {"y29":entry("occupation"),"u29":entry("coherence_abs")}
    # Reuse the larger cap's half-line entropy allowance by set inclusion.
    value = bound(row,radius,p==2,29)
    signed = (value if p==2 else -value)+entry("entropy_pad")
    parts = dict(
        inherited50=bridge["start_50_upper"],
        split50_100=bridge["split_upper"],projection50_100=bridge["range_upper"],
        discard50_100=bridge["discard_upper"],transfer100=bridge["distance_upper"],
        split100_135=split,projection100_135=projection,discard100_135=discard,
        segment_pads=F("4e-6"),rotation=-entry("saving"),readout=entry("center_cost"),
    )
    assert abs(sum(parts.values())-entry("radius")) < F("1e-9")
    parts.update(original_radius=entry("radius"),early_credit=early_credit(),
                 sweep_credit=extra_credit(50*36+35*32),transfer_credit=distance_credit(p),
                 new_radius=radius,volume_entropy=entry("entropy_pad"),signed_upper=signed)
    return {"state":label,**{k:decimal(v) for k,v in parts.items()}}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    with (OLD/"dressed_intervals.csv").open() as f:
        node = next(r for r in csv.DictReader(f) if F(r["t"])==135 and int(r["d"])==29)
    results = [replay(p,node) for p in (2,1)]
    with Path(__file__).with_name("budget135.csv").open("w",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=results[0])
        writer.writeheader()
        writer.writerows(results)
    print("G_upper",node["G_upper"],"->",decimal(sum(F(r["signed_upper"]) for r in results)))
