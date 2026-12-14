from pathlib import Path
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import erf, roots_legendre

here = Path(__file__).resolve().parent
figs = here / 'figures'
figs.mkdir(exist_ok=True)
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False,
                     'axes.spines.right': False, 'pdf.fonttype': 42})
ink, blue, ochre = '#234b55', '#207f92', '#a45b2e'
def axes():
    fig, axs = plt.subplots(1, 2, figsize=(7.3, 2.65), layout='constrained')
    for ax in axs:
        ax.grid(axis='y', alpha=.17)
    return fig, axs

fig, (a,b) = axes()
v = pd.read_csv(here/'common_negative_times.csv').query('1 <= d <= 85')
z = v.drop(columns=['d','theta','max_across_modes'])
a.fill_between(v.d.to_numpy(), z.min(axis=1).to_numpy(), z.max(axis=1).to_numpy(),
               color=blue, alpha=.30, label='six settings')
a.plot(v.d, v.max_across_modes, color=ink, lw=1.2)
a.axhline(-.02, color=ochre, lw=1, ls='--')
a.axvline(77, color='gray', lw=.8, ls=':')
a.set(xlabel='Distance $d$', ylabel='Entropy gap at selected time (nat)')
a.legend(frameon=False, fontsize=8)
w = pd.read_csv(here/'original_d2_windows.csv')
for m,mark,col,lbl in [('D12_h025_full','o',blue,'$D=12$, $h=1/4$'),
                     ('D16_h1over3_full','s',ochre,'$D=16$, $h=1/3$')]:
    f = w[w['mode']==m]
    b.plot(f.d, f.coherence_witness, marker=mark, markersize=3, color=col, label=lbl)
b.axhline(.05415653303, color=ink, ls='--', lw=1, label='sufficient threshold')
b.set(xlabel='Distance $d$',ylabel='Window mean of $u_B-u_A$',ylim=(.045,.142))
b.legend(frameon=False, fontsize=8)
fig.savefig(figs/'original.pdf')
plt.close(fig)

fig, (a,b) = axes()
s = np.linspace(0,4,300)
f = erf(np.exp(-1j*np.pi/4)*s/np.sqrt(2))
a.plot(s, np.abs(1-f*f), color=blue)
a.set(xlabel=r'Scaled distance $s=d/\sqrt{\theta}$',ylabel=r'$|1-F(s)^2|$',ylim=(0,1.1))
q,wq = roots_legendre(640)
x = 24*(q+1)
weights = 24*wq*np.tanh(x)/np.cosh(x)
t = np.linspace(.13,.20,260)
phase = np.exp(-.5j*np.outer(t,x*x))
p = ((phase@(weights*x*x))*(phase@(weights*x**6)).conjugate()).real
b.plot(t,p,color=ochre)
b.axhline(0,color=ink,lw=.8)
b.axvline(.1598455293,ls=':',color=ink,lw=1)
b.set(xlabel=r'Scaled time $\tau=\theta/d^2$',ylabel=r'$P(\tau)$')
fig.savefig(figs/'spectra.pdf')
