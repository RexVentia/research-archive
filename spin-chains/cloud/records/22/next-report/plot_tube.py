import csv
from fractions import Fraction
from pathlib import Path
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
from matplotlib.patches import Rectangle
from matplotlib.colors import Normalize, LinearSegmentedColormap
root=Path(__file__).resolve().parent
rows=list(csv.DictReader((root.parent/"next-shell/tight_tube.csv").open()))
fig,ax=plt.subplots(figsize=(6.75,2.35),layout="constrained")
patches=[];colors=[]
for row in rows:
    a,b=[float(Fraction(row[k])) for k in ("left","right")]
    if not 247/16<=a<b<=51.5: continue
    sign=float(row["m_lo"]);assert sign>0
    for j in range(int(row["first"]),int(row["last"])+1):
        lo=max(a,(j+.5)**2/4);hi=min(b,(j+.5)**2)
        if hi>lo:
            patches.append(Rectangle((lo,j-.38),hi-lo,.76))
            colors.append(2*sign)
cmap=LinearSegmentedColormap.from_list("blue",["#D2E6E6","#6AADA9","#207674","#0E4046"])
p=PatchCollection(patches,cmap=cmap,norm=Normalize(0,.065),linewidths=0)
p.set_array(np.array(colors));ax.add_collection(p)
ax.set(xlim=(15,52),ylim=(3.25,14),xticks=[16,20,25,30,35,40,45,50],yticks=[4,6,8,10,12,14],xlabel=r'$\theta=Jt$',ylabel=r'$d$')
ax.spines[['top','right']].set_visible(False)
ax.grid(axis='x',color='#dde3e4',lw=.55);ax.set_axisbelow(True)
bar=fig.colorbar(p,ax=ax,pad=.02,shrink=.90);bar.set_label(r'$-G_d$ (nat), lower bound',size=8);bar.ax.tick_params(labelsize=8)
fig.savefig(root/'moving-band.pdf',bbox_inches='tight',pad_inches=.02)
