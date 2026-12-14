from pathlib import Path
from fractions import Fraction as F
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

here=Path(__file__).resolve().parent
src=here.parent
plt.rcParams.update({'font.size':10,'pdf.fonttype':42,'axes.spines.top':False,
                     'axes.spines.right':False})
z=pd.read_csv(src/'entropy'/'interface_cells.csv')
z['t']=[float(F(str(x))) for x in z.from_theta]
z['code']=np.select([z.G_upper<0,z.G_lower>0],[-1,1],default=0)
exterior=pd.read_csv(src/'entropy'/'outer_positive.csv',dtype=str)
assert len(exterior)==21 and (exterior.G_lower_on_12_to_20.astype(float)>0).all()
z.loc[z.site>=10,'code']=1
matrix=z.pivot(index='site',columns='t',values='code').sort_index(axis=1).sort_index()
colors=['#a7442b','#dedcd4','#5b9d9e']
fig,ax=plt.subplots(figsize=(7.2,2.95),layout='constrained')
ax.imshow(matrix.iloc[:17].values,origin='lower',aspect='auto',interpolation='nearest',
          cmap=ListedColormap(colors),extent=[12,20,2.5,19.5],vmin=-1.5,vmax=1.5)
ax.scatter([16,17.5,19.125],[9,8,9],color='#101b22',marker='o',s=20,linewidths=.55,
           edgecolors='white',label='exact outermost negative site')
ax.set(xlim=(12,20),ylim=(2.5,19.5),xlabel=r'$\theta=Jt$',ylabel='Distance $d$',
       yticks=[3,5,7,9,11,13,15,17,19])
ax.legend(handles=[Patch(color=v,label=n) for v,n in zip(colors,
    ['negative','unresolved','positive'])]+[ax.collections[0]],loc='upper center',
    bbox_to_anchor=(.5,-.20),frameon=False,ncol=4,fontsize=8)
fig.savefig(here/'signs.pdf');plt.close(fig)
f=pd.read_csv(src/'grid-to-1000.csv')
fig,ax=plt.subplots(figsize=(7.1,2.15),layout='constrained')
f=f[(f.d>=1)&(f.d<=95)]
ax.fill_between(f.d,f.lower_across_runs,f.upper_across_runs,color='#77a7ae',
                label='range of seven runs')
ax.plot(f.d,f.upper_across_runs,color='#25555e',lw=1.2,label='largest of seven gaps')
ax.axhline(-.02,c='#9e492e',ls='--',lw=1,label=r'$-0.02$ nat')
ax.axvline(87,c='#555',ls=':',lw=.8)
ax.set(xlabel='Distance $d$',ylabel='Selected gap (nat)',xlim=(1,95))
ax.legend(frameon=False,fontsize=8,loc='lower left')
fig.savefig(here/'grid.pdf')
