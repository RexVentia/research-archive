"""Figures for the research synthesis, using certified intervals and archived simulations."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

base=Path(__file__).resolve().parent
root=base.parent.parent
if not (root/'challenge-ray').exists():
    root=base.parent
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
df=pd.read_csv(root/'challenge-ray'/'certified_split.csv')
w=pd.read_csv(root/'challenge-bridge'/'coherence_window.csv')
fig,(a,b)=plt.subplots(1,2,figsize=(8.2,3.0),layout='constrained')
for name,marker,label,color in [('diag','o','population term','#1b7087'),('mix','s','mixing term','#b57524'),('gap','D','actual gap','#853e4a')]:
    lo,hi=df[name+'_low'].to_numpy(),df[name+'_high'].to_numpy()
    md=(lo+hi)/2
    a.errorbar(df.d,md,yerr=(hi-lo)/2,fmt=marker,markersize=5,lw=1.1,capsize=3,label=label,color=color)
a.axhline(0,color='#777777',lw=.8)
a.set(title=r'Certified, $\theta=d^2/4$',xlabel='Distance $d$ (bonds)',ylabel='Entropy difference (nats)',xticks=list(range(4,10)))
a.legend(fontsize=8,frameon=False,loc='lower left')
for case,marker,color in [('N260_D16_step6','x','#b47a25'),('N260_D24_step8','.','#1b7087')]:
    v=w[w.iloc[:,0]==case].copy()
    y=v.iloc[:,5]-v.iloc[:,4]
    b.plot(v.iloc[:,1],y,marker=marker,lw=1,ms=4,color=color,label='MPS $D='+case.split('_D')[1].split('_')[0]+'$')
b.axhline(.054156533029,color='#853e4a',ls='--',lw=1.2,label='analytic threshold')
b.set(title=r'Numerical time average, $\theta\sim d^2$',xlabel='Distance $d$ (bonds)',ylabel=r'$\langle u_B-u_A\rangle$',xticks=[2,4,6,8,10,12,14,16])
b.legend(loc='lower right',frameon=False,fontsize=8)
fig.savefig(base/'comparison.pdf',bbox_inches='tight')
fig.savefig(base/'comparison.png',dpi=180,bbox_inches='tight')
