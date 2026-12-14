"""Draw the exploratory results for the middle spatial interval."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
D=Path(__file__).resolve().parent
def rows(file,run=None):
    with (D/file).open() as f:
        return [r for r in csv.DictReader(f) if r['band']=='middle' and (not run or r['run']==run)]
def v(data,key):return np.array([float(x[key]) for x in data])
a=rows('分支演化/bands.csv','N431_D16_s2');c=rows('分支演化/bands.csv','N251_D24_s3')
q=rows('单键/bands.csv');u=rows('端场/scores.csv')
dark,grey,green,blue,orange='#173042','#4e6678','#007c72','#3268b0','#b75728'
plt.rcParams.update({'font.family':['Microsoft YaHei','DejaVu Sans'],'font.size':10.5,
                     'text.color':dark,'axes.labelcolor':dark,'xtick.color':grey,'ytick.color':grey,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
                     'axes.edgecolor':'#c1ced6','axes.unicode_minus':False})
fig=plt.figure(figsize=(12,7))
fig.text(.046,.92,'A 态为什么变混合，哪些读数最值得追踪？',fontsize=20,weight='bold')
fig.text(.046,.864,'中带取 1.45 ≤ (d + 1/2) / √θ ≤ 1.70。以下均为有限链估计，尚未扣完远区误差。',fontsize=12)
axs=[fig.add_axes([x,.235,.415,.495]) for x in [.075,.565]]
for ax in axs:
    ax.set_axisbelow(True);ax.grid(axis='y',color='#e2e9ec');ax.set(xlim=(25,400),xticks=[25,100,200,300,400],xlabel='无量纲时间 θ')
l,r=axs
l.set_title('分支各自的混合贡献随时间增加',fontsize=13,weight='bold',loc='left',pad=18)
t=v(a,'t');x=v(a,'internal');y=v(a,'separation')
l.stackplot(t,x,y,colors=['#c7e7df','#f3d4b6'])
l.plot(t,x,color=green);l.plot(t,x+y,color=orange)
l.plot(v(c,'t')[::3],(v(c,'internal')+v(c,'separation'))[::3],'.',ms=6,color=dark,label='较高键维的合计')
l.set(ylim=(0,.65),ylabel='对 A 混合度的贡献')
l.text(235,.24,'两个分支各自的混合',ha='center',color=green,weight='bold')
l.text(291,.47,'分支方向不同',ha='center',color='#89401b',weight='bold')
l.legend(loc='upper left',frameon=False)
r.set_title('三个判据在中带的估计余量',fontsize=13,weight='bold',loc='left',pad=18)
r.axhline(0,color=dark,lw=.9)
for data,key,label,color in [(q,'two_readings','相邻 ZZ 与 B 投影',green),(a,'plane','分支纵向差的线性判据',blue),(u,'affine','辅助端场判据',orange)]:
    r.plot(v(data,'t'),v(data,key),label=label,lw=1.8,color=color)
r.set(ylabel='未扣误差的余量（nat）',ylim=(-.17,.097))
r.legend(frameon=False,loc='lower right',fontsize=10)
fig.text(.048,.095,'左图按两个守恒分支的混合态计算。到 θ = 400，支内贡献约 0.436，方向差贡献约 0.100。',fontsize=11)
fig.text(.048,.047,'右图的正值用于筛选证明路线。橙线的辅助演化止于 200。不同时间包含的整数格点会变化。',fontsize=10,color=grey)
fig.savefig(D/'分支与判据.png',dpi=120)
