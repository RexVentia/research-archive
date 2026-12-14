"""Evidence overview from checked tables."""
import csv
from pathlib import Path
import math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

D=Path(__file__).resolve().parent
def read(f):
    with (D/f).open(encoding='utf-8-sig') as h:return list(csv.DictReader(h))
teal,ink,blue,grey,red='#007565','#152e42','#2661a4','#546e7c','#aa4829'
plt.rcParams.update({'font.family':['Microsoft YaHei','DejaVu Sans'],'font.size':10.5,
                     'text.color':ink,'axes.labelcolor':ink,'xtick.color':grey,'ytick.color':grey,
                     'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,
                     'axes.edgecolor':'#b9c9cc','axes.unicode_minus':False})
fig=plt.figure(figsize=(12.4,7.35))
fig.text(.047,.925,'半无限 XXX 链的熵排序反转',fontsize=21,weight='bold')
fig.text(.047,.873,'左图沿用归档半线误差界。右图把有误差界的结果与九组历史轨迹的估计分开列出。',fontsize=11.8)
a=fig.add_axes([.077,.2,.415,.54]);b=fig.add_axes([.576,.535,.387,.205]);c=fig.add_axes([.576,.15,.387,.205])
for ax in (a,b,c):
    ax.set_axisbelow(True);ax.grid(axis='y',color='#e2ebed')
def title(ax,s):
    ax.set_title(s,loc='left',pad=15,fontsize=13,weight='bold')
title(a,'整段绿色时间内，格点始终反转')
for d in range(6,19):
    l=max(25.5,((d+.5)/1.6)**2);u=min(139,((d+.5)/1.2)**2)
    a.plot([l,u],[d]*2,color=teal,lw=8,solid_capstyle='butt')
    if d==12:a.text((l+u)/2,12.4,'61.04 至 108.50',ha='center',fontsize=10,color=teal)
a.set(xlim=(19,145),ylim=(5.4,18.7),xlabel='无量纲时间 θ',ylabel='格点 d',xticks=[25.5,50,75,100,125,139],yticks=range(6,19))
a.set_xticklabels(['25.5','50','75','100','125','139'])
fig.text(.05,.086,'带内 G < −0.00140157 nat。空白处的符号不由这条带判断。',fontsize=10,color=grey)
fig.text(.05,.047,'每个区间起点 R 对应第 R 至 2R−1 格。区间平均为正，至少有一格曾反转。',fontsize=10,color=grey)
title(b,'同一组三个实频率给出的严格下界')
rows=read('实频/bounds.csv')[:7]
x=[int(v['R']) for v in rows];y=[float(v['lower']) for v in rows]
b.bar(x,y,color=[grey]+[teal]*6,width=.61);b.axhline(0,color=ink,lw=.8)
b.set(ylim=(-.019,.055),xticks=x,yticks=[0,.02,.04],xlabel='区间起点 R')
for i,h in zip(x,y):
    b.text(i,h+.001 if h>0 else .002,f'{math.floor(h*10000)/10000:.4f}' if h>0 else '未判定',ha='center',fontsize=9)
title(c,'相同三项式在更远区间的数值估计')
rows=[v for v in read('尺度/distance.csv') if v['test']=='three']
x=[int(v['R']) for v in rows];y=[float(v['low']) for v in rows];z=[float(v['high']) for v in rows]
c.fill_between(x,y,z,color='#c6ddf0',label='九组范围')
c.plot(x,y,color=blue,lw=2,label='最低估计');c.axhline(0,color=ink,lw=.8)
c.scatter([31],[y[-3]],s=22,color=red,zorder=5);c.text(30.1,.018,'R = 31',color=red,ha='right',fontsize=9)
c.set(xlim=(5,33),ylim=(-.135,.245),xticks=[5,10,15,20,25,31],yticks=[-.1,0,.1,.2],xlabel='区间起点 R')
c.legend(loc='upper left',frameon=False,fontsize=9)
fig.savefig(D/'本轮结果.png',dpi=155)
