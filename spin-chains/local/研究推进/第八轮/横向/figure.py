from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
D=Path(__file__).resolve().parent
def read(name):
    with (D/name).open() as f:return [{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
navy,teal,red='#183247','#037973','#bc5325'
plt.rcParams.update({'font.family':['Microsoft YaHei','DejaVu Sans'],'font.size':10,'text.color':navy,'axes.labelcolor':navy,'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#c4ced2'})
fig=plt.figure(figsize=(12,5.8))
fig.text(.055,.91,'两个横向读数在哪一段最有用？',fontsize=20,weight='bold')
fig.text(.055,.842,'两图均为有限链估计。纵轴是 1.6 倍 B 的 X，减去 A 的相邻 XX 和常数 0.64。远区若保持正余量，就足以推出反转。',fontsize=10.8)
a,b=[fig.add_axes([x,.255,.402,.445]) for x in (.09,.568)]
for ax in (a,b):
    ax.grid(axis='y',color='#e3eaed')
    ax.axhline(0,color=navy,lw=1)
a.set_title('按扩散位置分组，外侧中带最强',loc='left',pad=14,fontsize=13)
b.set_title('同一批区间，收窄时间窗后更易判正',loc='left',pad=14,fontsize=13)
bands=read('bands.csv')
for r,t,c,marker,ls,l in [(24,225,navy,'o','--','短档 225–400'),(16,225,red,'x',':','长档 225–400'),(16,425,teal,'s','-','长档 425–750')]:
    u=[v for v in bands if v['rank']==r and v['first']==t]
    a.plot(range(5),[v['Xonly'] for v in u],marker=marker,ls=ls,c=c,label=l,ms=6,mfc='white',lw=1.8)
a.set_xticks(range(5),['0.60–0.95','0.95–1.25','1.25–1.60','1.60–1.90','1.90–2.25'],fontsize=9)
a.set_xlabel('位置  (格号 + 0.5) / √t',labelpad=8)
a.axvspan(2.62,3.38,color=teal,alpha=.07)
a.set_ylim(-.24,.4)
freq=read('kernels.csv')
for k,c,l in [(0,navy,'原两点核'),(4,red,'Gamma 4'),(8,teal,'Gamma 8')]:
    u=[v for v in freq if v['rank']==16 and v['step']==5 and v['shape']==k and v['R']<=24]
    b.plot([v['R'] for v in u],[v['Xonly'] for v in u],color=c,label=l,lw=2,marker='.',ms=5)
b.set_xticks(range(6,25,3));b.set_xlabel('区间起点 R',labelpad=8)
for ax in (a,b):ax.legend(loc='upper center',bbox_to_anchor=(.5,-.27),ncol=3,frameon=False,fontsize=9,columnspacing=1.1)
fig.text(.055,.038,'左图逐时刻等权，短档和长档在重叠时段几乎重合。右图用长档，缺测按最坏值扣除。两图均未扣张量演化误差及有限长度判据误差。',fontsize=9.6)
fig.savefig(D/'compare.png',dpi=145)
