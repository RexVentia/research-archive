"""Regenerate the normalized rank-two branch bounds used in both manuscripts."""
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({'font.family':'DejaVu Serif', 'font.size':11, 'mathtext.fontset':'cm',
                     'pdf.fonttype':42, 'axes.spines.top':False, 'axes.spines.right':False})
fig, ax = plt.subplots(figsize=(5.0, 2.55), layout='constrained')
x = [0, 0.5]
ax.axvline(1/3, ymin=0, ymax=(5/6-.47)/(.53+.03), color='#708085', lw=.9, ls=':')
ax.hlines(5/6, 0, 1/3, color='#708085', lw=.9, linestyles=':')
ax.plot(x, [1, 3/4], color='#15535e', lw=2.3, label='1 − x/2')
ax.plot(x, [1/2, 1], color='#975021', lw=2.2, ls=(0,(4,2)), label='1/2 + x')
ax.plot([1/3], [5/6], 'o', ms=5, color='#1b292b', zorder=4)
ax.legend(loc='lower center', bbox_to_anchor=(.5,1.0), ncol=2, frameon=False,
          handlelength=2.5, columnspacing=2.3, borderaxespad=.05)
ax.set(xlim=(0,.51), ylim=(.47,1.03), xlabel='x = A/T', ylabel='w/T')
ax.set_xticks([0,1/6,1/3,1/2], ['0','1/6','1/3','1/2'])
ax.set_yticks([1/2,2/3,5/6,1],['1/2','2/3','5/6','1'])
ax.tick_params(width=.7,length=3,pad=4)
for side in ('left','bottom'):
    ax.spines[side].set_color('#526269'); ax.spines[side].set_linewidth(.8)
fig.savefig(Path(__file__).with_name('branch-bounds.pdf'), bbox_inches='tight', pad_inches=.055)
