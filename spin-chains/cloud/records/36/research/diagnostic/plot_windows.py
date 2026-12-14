"""Rebuild the manuscript figure from real-time enclosures."""
from pathlib import Path
from fractions import Fraction as F
import os,sys,csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from simpson_error import moments,add_independent,upper_sqrt
here=Path(__file__).resolve().parent
evidence=Path(os.environ.get("XXX_EVIDENCE",str(here.parent/"latest_evidence")))
target=Path(sys.argv[1]) if len(sys.argv)>1 else here/"late-windows.pdf"
with (evidence/'study'/'d27_cells.csv').open() as f:r=list(csv.DictReader(f))
with (here/'pointwise26.csv').open() as f:p=list(csv.DictReader(f))
fig,axes=plt.subplots(1,2,figsize=(7.6,2.65),layout='constrained')
plt.rcParams['pdf.fonttype']=42
for ax in axes:
    ax.axhline(0,color='0.34',lw=.8);ax.spines[['top','right']].set_visible(False)
    ax.set_xlabel(r'$\theta=Jt$');ax.tick_params(labelsize=8)
ax=axes[0]
edges=[float(F(q['left'])) for q in r]+[float(F(r[-1]['right']))]
ax.stairs([float(q['G_upper']) for q in r],edges,color='#204e78',lw=.9)
for a,b in [(132,132.25),(134.5,135)]:
    ax.axvspan(a,b,color='#d5eee5',zorder=-3)
ax.set_xlim(130,135);ax.set_xticks(range(130,136));ax.set_ylabel(r'Upper bound on $G_{27}$ (nat)',fontsize=9)
ax=axes[1]
times=np.array([float(F(n['theta'])) for n in p])
m2=2*upper_sqrt(F(21,8))+F(7,4)
for c,key,color,name in [(F(1,3),'U_upper_integer','#137462',r'$W(1/3)$'),(F(1),'V_upper_integer','#a05a25',r'$W(1)$')]:
    vals=np.array([int(n[key])/1e6 for n in p])
    eps=float(4*(1+c)*m2/(8*24**2))
    ax.plot(times,vals+eps,lw=1.55,color=color,label=name)
ax.set_xlim(133,135);ax.set_xticks([133,133.5,134,134.5,135]);ax.set_ylim(-.09,.005)
ax.set_ylabel(r'Upper bound at $d=26$',fontsize=9);ax.legend(frameon=False,fontsize=8,loc='lower right')
fig.savefig(target)
