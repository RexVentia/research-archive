"""Visual comparison of two spatial bands, exploratory estimates only."""
from analyse import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':['Microsoft YaHei','DejaVu Sans'],'font.size':10,'axes.unicode_minus':False,
'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':'#c2cbd0','text.color':'#24354a'})
teal,blue,red='#007762','#275fb1','#b74d29'
fig,axs=plt.subplots(1,2,figsize=(11.4,4.9))
fig.subplots_adjust(left=.08,right=.97,bottom=.23,top=.72,wspace=.21)
fig.text(.05,.89,'端点投票在两个位置的作用不同',fontsize=18,weight='bold')
fig.text(.05,.81,'521 格链，键维 16。每个时间切片对指定区域的整数格点等权平均，均为数值估计。',fontsize=11)
rows=list(read(D/'spatial.csv'))
for a,zone,title in zip(axs,['inner','shoulder'],['内侧  1.20 ≤ x ≤ 1.60','邻近区域  1.60 < x < 1.85']):
    a.axhline(0,color='#637783',lw=.9)
    for rule,key,color,label,style in [('nine','vote_W',teal,'九格投票的混合度判据','-'),('nine','fixed',red,'九格投票的线性判据','-'),('x08','fixed',blue,'扩大投票区的线性判据','--')]:
        r=[v for v in rows if v['run']=='N521_D16_s2' and v['zone']==zone and v['rule']==rule]
        a.plot([int(v['t']) for v in r],[float(v[key]) for v in r],style,color=color,label=label,lw=1.9)
    a.set(title=title,xlabel='无量纲时间',ylim=(-.27,.245))
    a.grid(axis='y',alpha=.17)
fig.legend(*axs[0].get_legend_handles_labels(),loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(.5,.065))
fig.text(.06,.035,'两种判据只比较各自与零的关系。扩大方案使用最接近 0.8√t 的奇数个端点自旋。',fontsize=9)
fig.savefig(D/'投票对照.png',dpi=140)
