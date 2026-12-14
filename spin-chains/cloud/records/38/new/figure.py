"""Figures only use the outward-rounded tables in this directory."""
from pathlib import Path
import csv,json
from fractions import Fraction as F
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
here=Path(__file__).resolve().parent
plt.rcParams.update({'font.size':9.3,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
fig,axes=plt.subplots(1,2,figsize=(8.1,2.05),gridspec_kw={'width_ratios':[1.07,1]},layout='constrained')
teal='#0c6263';rust='#b34d35'
a=axes[0];tab=list(csv.DictReader((here/'shells.csv').open()))
x=np.array([int(r['R']) for r in tab]);lo=np.array([float(r['mean_lower']) for r in tab]);hi=np.array([float(r['mean_upper']) for r in tab])
for i in range(len(x)):
 c=teal if hi[i]<0 else rust
 a.vlines(x[i],lo[i],hi[i],color=c,linewidth=1.9);a.plot([x[i],x[i]],[lo[i],hi[i]],'_',ms=7,c=c)
a.axhline(0,color='#656565',lw=.7);a.set_xticks(x);a.set(xlabel=r'Shell start $R$',ylabel=r'Mean $G$ (nat)',title=r'(a) Whole shells at $\theta=135$');a.title.set_fontsize(10)
a=axes[1];tab=json.loads((here/'cap28.json').read_text())
q=[(float(F(s)),float(hi)) for s,lo,hi in tab['intervals'] if F(s)>=F(7,10)]
a.axhline(0,color='#656565',lw=.7);a.scatter(*zip(*q),s=19,c=teal,label='Certified upper bound',zorder=4)
w=[(float(F(i[0])),float(i[6])) for i in tab['witnesses'] if F(i[0]) in [F(77,100),F(78,100)]]
a.scatter(*zip(*w),s=28,c=rust,marker='x',label='Positive state pair',zorder=5)
a.set(xlabel='Fraction of current radii',ylabel=r'$G_{28}$ (nat)',title=r'(b) One-site error test at $\theta=133.5$');a.title.set_fontsize(10)
a.set_xticks([.70,.75,.80,.9,1.]);a.legend(frameon=False,fontsize=7.4,loc='upper left')
fig.savefig(here.parent/'paper'/'shell_and_precision.pdf',bbox_inches='tight')
