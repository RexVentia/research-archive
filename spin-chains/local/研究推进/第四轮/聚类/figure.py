"""Recreate the optional figure with matplotlib and Microsoft YaHei."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

P=Path(__file__).resolve().parent
plt.rcParams.update({'font.family':'Microsoft YaHei','axes.unicode_minus':False,
                     'font.size':11,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#b7c2ce','text.color':'#142f4d',
                     'xtick.color':'#40566e','ytick.color':'#40566e'})
C=['#1a7781','#b45a28','#514799','#687585']
def rows(name,split):
    with (P/name).open() as fp:return [r for r in csv.DictReader(fp) if r['split']==split]
fig,(a,b)=plt.subplots(1,2,figsize=(11.2,4.8),gridspec_kw={'width_ratios':[1.24,1]})
fig.subplots_adjust(left=.075,right=.98,top=.74,bottom=.22,wspace=.25)
fig.text(.065,.926,'同一个 B 纵向读数，可以对应两种不同的反转余量',fontsize=18,weight='bold')
data=rows('sites.csv','late')
keys=sorted({(r['run'],r['t']) for r in data})
x=np.linspace(.4,2.75,120)
a.axvspan(1.2,1.6,color='#dcefe7')
a.axhline(.4,color='#8393a5',lw=.9,ls=':')
a.axhline(0,color='#8393a5',lw=.7)
for k,name,col in zip(['MA','YB','W','zB'],['A 混合度','B 横向平方','余量 W','B 纵向'],C):
    y=[]
    for key in keys:
        v=[r for r in data if (r['run'],r['t'])==key]
        y.append(np.interp(x,[float(r['x']) for r in v],[float(r[k]) for r in v],left=np.nan,right=np.nan))
    a.plot(x,np.nanmean(y,0),label=name,lw=2.2,color=col,ls='--' if k=='zB' else '-')
a.legend(loc='upper left',bbox_to_anchor=(-.01,-.18),ncol=4,frameon=False,fontsize=9,columnspacing=1.0,handlelength=1.6)
a.set_title('晚时空间剖面，浅绿色为候选区间',loc='left',pad=10)
a.set_xlabel(r'$x=(d+1/2)/\sqrt{t}$')
v=[r for r in rows('paired.csv','late') if r['zB']=='0.4']
for i in ['in','out']:
    xx=np.mean([float(r[i+'_x']) for r in v])
    a.scatter([xx],[.4],facecolor='white',edgecolor=C[3],zorder=5,s=44)
    a.text(xx+.07,.37 if i=='in' else .47,'内支' if i=='in' else '外支',ha='left' if i=='in' else 'right',va='top' if i=='in' else 'bottom',color=C[3],bbox=dict(facecolor='white',alpha=.85,edgecolor='none',pad=1))
b.set_title('逐切片配对，固定 B 纵向为 0.40',loc='left',pad=10)
for n,key in enumerate(['MA','YB','W']):
    for j,side in enumerate(['in','out']):
        vals=[float(r[side+'_'+key]) for r in v]
        y=np.mean(vals)
        xx=n-.18+.36*j
        b.bar(xx,y,width=.32,color=C[n],alpha=1 if not j else .4)
        b.vlines(xx,min(vals),max(vals),lw=1.6,color='#142f4d')
        b.text(xx,max(vals)+.025,f'{y:.3f}',ha='center',fontsize=10)
b.set_xticks([0,1,2],['A 混合度','B 横向平方','余量 W'])
b.set_ylim(-.06,1.)
b.axhline(0,lw=.7,color='#8393a5')
fig.text(.625,.063,'深色为内支，浅色为外支。黑线为 45 个切片的范围。',fontsize=9)
fig.text(.065,.862,'九组归档轨迹，时间 400 至 800。插值用于比较剖面，图中数据没有半线误差界。',fontsize=10)
fig.savefig(P/'branches.png',dpi=160)
