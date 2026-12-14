"""Rebuild the evidence overview from the four result tables."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

D=Path(__file__).resolve().parent
def rows(file):
    with (D/file).open(encoding='utf-8-sig') as f:return list(csv.DictReader(f))
teal,ink,blue,grey,red='#007967','#162d40','#3269b1','#637988','#ae542a'
plt.rcParams.update({'font.family':['Microsoft YaHei','DejaVu Sans'],'font.size':10.5,
                     'text.color':ink,'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
                     'axes.edgecolor':'#d8e0e6','axes.unicode_minus':False})
fig,axs=plt.subplots(2,2,figsize=(13,8.5))
fig.subplots_adjust(left=.075,right=.972,top=.795,bottom=.130,wspace=.235,hspace=.68)
fig.text(.045,.934,'半无限 XXX 链  /  反转证据推进到哪里',fontsize=20,weight='bold')
fig.text(.045,.883,'区间起点 R 代表第 R 至 2R−1 格。上排给出半线下界，正值保证区间内至少一格曾反转。下排为数值估计。',fontsize=12)
for ax in axs.ravel():
    ax.set_axisbelow(True)
    ax.grid(axis='y',color='#e5ebee')
    ax.axhline(0,color=ink,lw=.85)
    ax.tick_params(length=0,pad=6)
    ax.yaxis.set_major_locator(MaxNLocator(5))
def title(ax,s):
    ax.set_title(s,loc='left',weight='bold',fontsize=13,pad=12)
ax=axs[0,0]
r=[p for p in rows('严格比较/bounds.csv') if p['test']=='real' and int(p['R'])<=10]
x=[int(p['R']) for p in r];y=[float(p['normalized_lower']) for p in r]
ax.bar(x,y,color=[teal if v>0 else grey for v in y],width=.65)
ax.set_xticks(x)
ax.set_xlabel('区间起点 R')
title(ax,'01   原实频差的归一化下界')
ax.annotate('仍未判定',xy=(10,y[-1]),xytext=(8.45,y[-1]*.92),color=grey)
ax.text(9,y[-2]+.003,f'{y[-2]:.4f}',ha='center',color=teal,weight='bold')
ax=axs[0,1]
r=[p for p in rows('窄窗/band.csv') if p['b']=='32' and int(p['R'])<=16]
x=[int(p['R']) for p in r];y=[float(p['lower']) for p in r]
ax.bar(x,y,width=.68,color=teal)
ax.set_xticks(x);ax.set_xlabel('区间起点 R')
title(ax,'02   三角频窗下界，12 个区间均为正')
ax.text(16,y[-1]+.004,f'{y[-1]:.4f}',ha='center',color=teal,weight='bold')
ax=axs[1,0]
r=[p for p in rows('窄窗/remote_band.csv') if p['b']=='32' and int(p['R'])>=17]
x=[int(p['R']) for p in r];y=[float(p['worst']) for p in r];z=[float(p['best']) for p in r]
ax.fill_between(x,y,z,color='#99bfe4',label='九组估计范围')
ax.plot(x,y,color=blue,lw=2)
ax.set_xticks([17,21,25,29,33]);ax.set_ylim(-.01,.30);ax.set_xlabel('区间起点 R')
title(ax,'03   同一三角频窗，远区历史轨迹')
ax.legend(frameon=False,loc='lower right')
ax=axs[1,1]
for run,color,mark in [('D32s4',grey,'o'),('D48s8',blue,'x')]:
    r=[p for p in rows('长链/readings.csv') if p['run']==run and float(p['t'])==180 and 27<=int(p['d'])<=38]
    assert len(r)>=10
    x=[int(p['d']) for p in r];y=[float(p['G']) for p in r]
    ax.plot(x,y,color=color,marker=mark,markerfacecolor='white',label='键维 '+run[1:3],lw=1.3)
ax.set_xticks([d for d in range(27,39) if min(x)<=d<=max(x)])
ax.set_xlabel('单个格点 d');ax.legend(frameon=False,loc='upper left')
title(ax,'04   151 格链在时间 180 的单格熵差 G（nat）')
fig.text(.045,.038,'两种时间权重分开判号。单格熵差为负表示反转。严格逐格证据仍到第 28 格。',color=grey,fontsize=11)
fig.savefig(D/'第三轮结果.png',dpi=165)
