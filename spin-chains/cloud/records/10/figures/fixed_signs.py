"""Plot certified signs only. The horizontal axis gives witness times."""
import csv
from fractions import Fraction
from pathlib import Path
import sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

figdir = Path(__file__).resolve().parent
source = Path(sys.argv[1]) if len(sys.argv)>1 else figdir.parent / 'fixed_sites' / 'fixed_site_signs.csv'
measurements = [(0, 0.0, 1), (1, 0.0, 1)]
with source.open() as f:
    for row in csv.DictReader(f):
        lo, hi = Fraction(row['gap_lo']), Fraction(row['gap_hi'])
        assert lo > 0 or hi < 0
        measurements.append((int(row['distance']), float(Fraction(row['theta'])), 1 if lo > 0 else -1))
fig, ax = plt.subplots(figsize=(7.3,1.5),layout='constrained')
for y in (0,1):
    ax.hlines(y,0,29,color='#c7d0d3',linewidth=.8)
for sign,marker,color,label in [(1,'^','#256073','positive gap'),(-1,'v','#a23e29','negative gap')]:
    group=[(t,1-d+.16*sign) for d,t,s in measurements if sign==s]
    ax.scatter(*zip(*group),marker=marker,s=42,color=color,label=label,zorder=5)
ax.set(yticks=[0,1],yticklabels=['$d=1$','$d=0$'],xlim=(-.4,30),ylim=(-.5,1.6),
       xticks=list(range(0,31,5)),xlabel=r'Dimensionless time $\theta=Jt$')
for side in ['left','top','right']:
    ax.spines[side].set_visible(False)
ax.tick_params(axis='y',length=0)
ax.legend(loc='upper center',bbox_to_anchor=(.5,1.33),ncol=2,frameon=False,fontsize=9)
fig.savefig(figdir/'fixed_signs.png',dpi=230)
