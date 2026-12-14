from pathlib import Path
import numpy as np
from scipy.special import jv
from scipy.linalg import eigh_tridiagonal
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = Path(__file__).resolve().parent
t = np.linspace(0, 80, 1201)
r = 1/3
def kernel(n):
    return np.exp(-1j*t) * (1j**n) * jv(n,t)
def curves(d):
    particle = kernel(0) + sum(2*kernel(j) for j in range(1,d+1))
    hole = (4/3)*r**d*np.exp(2j*t/3) + particle - (4/3)*sum(
        r**j*kernel(d-j) for j in range(38))
    return particle, hole

fig,axes=plt.subplots(1,2,figsize=(7.5,2.45),layout='constrained')
largest=0
for d,ax in enumerate(axes):
    particle,hole=curves(d)
    for sign,ref in [(1,particle),(-1,hole)]:
        diag=np.ones(240)
        diag[0]=.5+sign
        diag[-1]=.5
        eig,vec=eigh_tridiagonal(diag,np.full(239,-.5))
        ts=t[::25]
        exact=(vec[d]*vec.sum(axis=0))@np.exp(-1j*eig[:,None]*ts)
        largest=max(largest,float(np.max(abs(exact-ref[::25]))))
    ax.plot(t,abs(hole)**2,label='Hole',color='#0b756d',lw=1.4)
    ax.plot(t,abs(particle)**2,label='Particle',color='#bb6329',lw=1.2)
    level=(16/9)*9**(-d)
    ax.axhline(level,color='#42494d',ls='--',lw=.95,label='Bound-mode limit')
    ax.set(xlabel=r'$\theta$',title=f'$d={d}$',xlim=(0,80),ylim=(0,2.8 if d==0 else 1.9))
    ax.spines[['right','top']].set_visible(False)
    ax.grid(axis='y',alpha=.15)
axes[0].set_ylabel(r'$|f_d|^2$')
axes[1].legend(loc='upper right',frameon=False,fontsize=8)
fig.savefig(out/'response.png',dpi=240,facecolor='white')
print("max modulus discrepancy at checked points:",largest)
assert largest<2e-12
