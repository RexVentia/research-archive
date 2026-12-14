from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from profile_report import gap, radii
w=Path(__file__).parent
g=gap((260,24,8));r=radii(g)
fig,(a,b)=plt.subplots(1,2,figsize=(9,3.5),gridspec_kw={'width_ratios':[1.25,1]},layout='constrained')
vmax=.135
im=a.imshow(g.loc[:,0:60].T,extent=(.25,g.index[-1]+.25,-.5,60.5),aspect='auto',origin='lower',
            cmap='RdBu_r',norm=TwoSlopeNorm(vmin=-.36,vcenter=0,vmax=vmax),interpolation='nearest')
a.set(xlabel='Dimensionless time $Jt$',ylabel='Distance from field (bonds)',ylim=(-.5,60.5))
tt=np.linspace(1,g.index[-1],300)
a.plot(tt,1.2*np.sqrt(tt),color='black',ls='--',lw=.9,label=r'$d=1.2\sqrt{Jt}$')
a.legend(loc='upper left',fontsize=8,framealpha=.93)
fig.colorbar(im,ax=a,label='One-site gap (nats)',fraction=.05)
for k,col,lab in [('ever005','#458caf','0.005'),('ever02','#413553','0.020'),('ever05','#bc4f31','0.050')]:
 b.plot(r.index,r[k],color=col,linewidth=1.3,label=lab)
b.set(xlabel='Time horizon $T$',ylabel='Largest sampled distance',xlim=(0,g.index[-1]))
b.legend(title='Negative margin (nats)',fontsize=8)
for ax in (a,b):
 ax.spines[['top','right']].set_visible(False)
fig.savefig(w/'xxx_negative_front.png',dpi=180)
