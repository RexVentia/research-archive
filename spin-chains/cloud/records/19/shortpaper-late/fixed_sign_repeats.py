"""Re-evaluate common-time entropy-gap sign changes using all nine retained runs."""
from pathlib import Path
import pandas as pd

here = Path(__file__).resolve().parent
folder = here.parent / "horizon-front"
gaps = []
for f in sorted(folder.glob("*_p50.csv.gz")):
    bfile = f.with_name(f.name.replace("_p50", "_p25"))
    a, b = (pd.read_csv(name).set_index(["d", "theta"]).asymmetry for name in (f, bfile))
    gaps.append((a - b).rename(f.name.split("_p50")[0]))
assert len(gaps) == 9
grid = pd.concat(gaps, axis=1, join="inner")
rows = []
for site, margin in [(0, .001), (1, .001), (2, .001), (3, .002)]:
    part = grid.xs(site, level="d").loc[400:800]
    for t, vals in part.iterrows():
        lo, hi = vals.min(), vals.max()
        sign = 1 if lo > margin else (-1 if hi < -margin else 0)
        rows.append((site, t, margin, len(vals), lo, hi, sign))
df = pd.DataFrame(rows, columns="d theta margin runs gap_low gap_high sign".split())
df.to_csv(here / "fixed_sign_repeats.csv", index=False)
for site, group in df[df.sign != 0].groupby("d"):
    print(group.loc[group.sign.diff() != 0].to_string(index=False))
