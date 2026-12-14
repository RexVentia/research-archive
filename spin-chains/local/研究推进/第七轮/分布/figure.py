from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
dark,grey,green,blue,orange='#183349','#506477','#007b72','#3862a1','#bb5324'
plt.rcParams.update({'font.family':['Microsoft YaHei','DejaVu Sans'],'font.size':10.5,'text.color':dark,
    'xtick.color':grey,'ytick.color':grey,'axes.labelcolor':dark,'axes.unicode_minus':False,
    'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#c9d6dd'})
fig=plt.figure(figsize=(12.3,6.6))
fig.text(.05,.91,'原低频比较能推到哪里，哪些关联最有辨别力？',fontsize=20,weight='bold')
fig.text(.05,.844,'两图均为有限链估计，尚未控制演化与采样的全部误差。左图比较频率，右图比较同一批九格窗口。',fontsize=11)
a,b=[fig.add_axes([x,.255,.402,.45]) for x in (.09,.565)]
a.set_title('两个实频率的归一差值',loc='left',pad=15,fontsize=14)
a.grid(axis='y',color='#e0e8eb');a.set_axisbelow(True);a.axhline(0,color=dark,lw=1)
for rank,c,label,lim in [(16,green,'键维 16，算至 750',27),(24,orange,'键维 24，算至 400',20)]:
    z=[r for r in read(D/'partial.csv') if int(r['rank'])==rank and r['step']=='5' and int(r['R'])<=lim]
    x=[int(r['R']) for r in z];y=[float(r['lower']) for r in z]
    a.plot(x,y,'o-',ms=3.5,lw=1.9,color=c,label=label)
    j=max(i for i,t in enumerate(y) if t>0)
    a.annotate(str(x[j]),(x[j],y[j]),(x[j]+.2,y[j]+.04),color=c,weight='bold')
a.set_xticks([6,9,12,16,20,23,27]);a.set_xlabel('区间起点 R，覆盖第 R 至 2R−1 格')
a.legend(frameon=False,loc='lower left')
b.set_title('按 A 的纵向分布归类后，判正的窗口数',loc='left',pad=15,fontsize=14)
z=list(read(D/'tensor.csv'));b.set_axisbelow(True);b.grid(axis='x',color='#e0e8eb')
for j,field in enumerate(('fixed','ellipsoid')):
    for i in range(4):
        q=[r for r in z if int(r['group'])==i+1 and r['phase']=='late']
        k=sum(float(r[field])>0 for r in q);y=3-i+.165-j*.33
        b.barh(y,k/len(q),height=.255,color=[blue,green][j],label=['纵向计数','完整关联'][j] if not i else None)
        b.text(k/len(q)+.026,y,f'{k}/{len(q)}',va='center',fontsize=9)
b.set_yticks(range(4),['第 4 类','第 3 类','第 2 类','第 1 类'])
b.set_xlim(0,1.32);b.set_xticks([0,.25,.5,.75,1],['0','25%','50%','75%','100%'])
b.legend(frameon=False,loc='upper right',ncol=2,fontsize=9)
b.set_xlabel('各类内部的判正比例')
fig.text(.05,.102,'左图已按最不利符号计入未覆盖时间。曲线降到零以下时，现有覆盖不足以判号。',fontsize=10,color=grey)
fig.text(.05,.060,'右图使用时间 425 至 750 的 540 个重叠窗口。类别来自早期数据，判正表示估计的平均相干差支持反转。',fontsize=10,color=grey)
fig.savefig(D.parent/'低频与聚类.png',dpi=155)
