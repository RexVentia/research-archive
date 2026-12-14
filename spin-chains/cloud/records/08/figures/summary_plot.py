"""Plots accompanying the research note. Run in its directory. Natural logarithms."""
from pathlib import Path
import numpy as np
from scipy.special import jv,jvp,xlogy
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
p=Path(__file__).resolve().parent
fig,axes=plt.subplots(1,2,figsize=(7.35,2.75),layout='constrained')
for ax in axes:
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.22)
t=np.geomspace(.055,2.4,80)
ax=axes[0]
B=1/(140*np.pi*t**7)+3/(5*np.pi*t**5)
ax.loglog(t,B,color='k',lw=1.6,label='Joint limit')
for ell,c,s in [(16,'#d75c33','o'),(64,'#166b86','s')]:
    u=t*ell**2
    j=np.arange(1,ell+1)[:,None]
    f=j*((j*j+2)*jv(j,2*u)-6*u*jvp(j,2*u))/(np.sqrt(10)*u**3)
    ax.loglog(t[::4],((f*f).sum(axis=0)*float(ell**7))[::4],s,color=c,ms=2.6,alpha=.85,label=f'{ell} sites')
ax.set(xlabel=r'$\theta/\ell^2$',ylabel=r'$\ell^7 x_\ell$',title='Growing observation block')
ax.legend(fontsize=7,frameon=False)
def gap(x,p,u,alpha):
    z=x*(p-u-p*p*x)
    root=2*z/(1+np.sqrt(1-4*z))
    def h(q):
        return np.log1p(np.expm1(alpha*np.log1p(-q))+q**alpha)/(1-alpha)
    return h(p*x)-h(root)
ax=axes[1]
x=np.linspace(.012,1,500)
dg=gap(x,.1,.09,7/6)-gap(x,.5,.1225,7/6)
ax.axhline(0,color='0.45',lw=.7)
ax.plot(x,1000*dg,color='#236985')
for v in (.179777017804,.740645723739):ax.plot(v,0,'o',color='#d75c33',ms=4)
ax.invert_xaxis()
ax.set(xlabel='Retention $x$ (decreasing)',ylabel=r'$10^3 D_{7/6}$ (nats)',title='Two changes of order')
fig.savefig(p/'summary.pdf');plt.close(fig)
