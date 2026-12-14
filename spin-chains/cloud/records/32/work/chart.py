"""Plot outward upper bounds from the two fixed moving-window families."""
from pathlib import Path
from fractions import Fraction as F
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import FixedLocator,FormatStrFormatter
root=Path(__file__).resolve().parent;res=root.parent/'results';font=FontProperties(fname='/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc'); vals={}
for name in ('windows_first','windows_other','windows_outer','windows_rim','invariant_windows_small','invariant_windows_middle','windows_final','overlap26'):
    f=res/f'{name}.csv'
    if not f.exists():continue
    for r in csv.DictReader(f.open()):
        d=int(r['d']);p=r['power'];v=F(r['halfline_average_upper']);vals[d,p]=min(v, vals.get((d,p),v))
with (res/'window_summary.csv').open('w') as fp:
    w=csv.writer(fp);w.writerow(['d','power','halfline_average_upper']);w.writerows((d,p,f'{float(v):.8f}') for (d,p),v in sorted(vals.items()))
fig,ax=plt.subplots(figsize=(6.7,1.95));ax.axhline(0,color='#647176',linewidth=.9);ax.yaxis.grid(True,alpha=.23,linewidth=.7);ax.set_axisbelow(True)
for p,marker,dx,color,lab in [('3/2','o',-.10,'#155f64',r'$d^{3/2}$'),('2','s',.10,'#aa582b',r'$d^2/5$')]:
    xy=sorted((d,float(v)) for (d,l),v in vals.items() if l==p);ax.scatter([d+dx for d,v in xy],[v for d,v in xy],marker=marker,s=24,color=color,label=lab,linewidths=.5,zorder=2)
ax.set_xlim(11.5,26.5);ax.set_xticks(range(12,27,2));ax.set_xlabel('格点 d',fontproperties=font,fontsize=9,labelpad=1);ax.set_ylabel('窗均值上界（nat）',fontproperties=font,fontsize=9,labelpad=3);ax.set_ylim(-.102,.051);ax.yaxis.set_major_locator(FixedLocator([-.10,-.05,0,.05]));ax.yaxis.set_major_formatter(FormatStrFormatter('%.2f'));ax.tick_params(labelsize=8,length=2,pad=2);ax.legend(loc='upper right',frameon=False,ncol=2,fontsize=8.5,handletextpad=.15,borderpad=.15);ax.spines[['top','right']].set_visible(False);ax.spines[['bottom','left']].set_color('#9ba9a8');fig.tight_layout(pad=.25);fig.savefig(((root/'report') if (root/'report').is_dir() else root.parent/'report')/'windows.png',dpi=240,facecolor='white');plt.close(fig)
