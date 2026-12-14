from pathlib import Path
import csv
from fractions import Fraction
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from matplotlib import font_manager
here=Path(__file__).resolve().parent
font=next(f.fname for f in font_manager.fontManager.ttflist if f.name=='Noto Sans CJK JP')
fp=font_manager.FontProperties(fname=font)
with (here/'d27_cells.csv').open() as f: rows=list(csv.DictReader(f))
x=[float(Fraction(r['left'])) for r in rows]+[135.]
y=[float(r['G_upper']) for r in rows]
fig,ax=plt.subplots(figsize=(7.5,1.68))
ax.stairs(y,x,baseline=None,color='#13585f',lw=1.15)
ax.axhline(0,color='#a14237',lw=.95)
ax.axvspan(132,132.25,color='#dbece6',lw=0,zorder=-2);ax.axvspan(134.5,135,color='#dbece6',lw=0,zorder=-2)
ax.set(xlim=(130,135));ax.yaxis.set_major_locator(MaxNLocator(4));ax.grid(axis='y',alpha=.15)
ax.set_ylabel('熵差上界（nat）',fontproperties=fp,fontsize=8)
ax.set_xlabel(r'无量纲时间  $\theta=Jt$',fontproperties=fp,fontsize=8,labelpad=0)
ax.tick_params(labelsize=8);ax.spines[['right','top']].set_visible(False)
fig.subplots_adjust(left=.10,right=.985,bottom=.26,top=.96)
fig.savefig(here/'tex'/'d27.png',dpi=190);plt.close(fig)
