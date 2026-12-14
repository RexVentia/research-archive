"""Compare both archived trajectories against the parameter-free B limit."""
from pathlib import Path
import sys,numpy as np
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parents[1]/'第七轮'/'分布'))
from common import D,tags,read,raw,h,C,save
q=np.sqrt(np.log(2)/np.pi)
u=solve_ivp(lambda s,y:[-q*y[1],q*y[0]-1j*s*y[1]],(0,3),[1+0j,0j],
            dense_output=True,method='DOP853',atol=1e-14,rtol=1e-13)
def z(s):return 2*abs(u.sol(s)[0])**2-1
rows=[];curves={};series={}
for rank in (16,24):
    a=raw(rank,2);b=raw(rank,1)
    xx={(int(r['t']),int(r['d'])):float(r['XX']) for r in read(D/(tags[rank]+'_p2.csv'))}
    pts=[]
    for t in sorted({t for t,j in a if t>=75}):
        R=t**.5;ds=np.arange(int(np.floor(2.8*R+.5)));s=(ds+.5)/R
        A,B=[np.array([g[t,d][:3] for d in ds]) for g in (a,b)]
        T=np.array([xx[t,d] for d in ds])
        err=B[:,2]-z(s);cerr=C(B)-h(z(s))
        mid=(s>=1.85)&(s<=2.05)
        assert mid.any()
        row=[rank,t,len(ds),sum(mid),np.sqrt(np.mean(err**2)),np.sqrt(np.mean(cerr**2)),
             T[mid].mean(),(A[mid,0]**2).mean(),C(A[mid]).mean(),C(B[mid]).mean(),
             h(z(s[mid])).mean(),min((C(B)-C(A))[mid])]
        rows.append(row);pts.append(row)
        if (rank,t) in ((24,400),(16,750)):curves[rank]=(s,B[:,2])
    series[rank]=np.array(pts)
save(here/'profile.csv','rank t n band_n rmsZ rmsC XX Xsq CA CB limitCB minGap',rows)
for r in rows:
    if r[1] in (100,200,400,750):print(' '.join('%.5f'%v for v in r))
navy,teal,orange='#16334a','#007d73','#c05023'
plt.rcParams.update({'font.family':['Microsoft YaHei','DejaVu Sans'],'font.size':10,'text.color':navy,'axes.labelcolor':navy,'axes.unicode_minus':False,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#c4ced2'})
fig=plt.figure(figsize=(12,5.9))
fig.text(.05,.91,'B 的极限曲线给出了检验 A 的位置',fontsize=20,weight='bold')
fig.text(.05,.844,'浅绿色区间为 1.85–2.05。若 A 的相邻 XX 在这段的均值沿无界时间低于虚线并留有余量，就能推出任意远反转。',fontsize=11)
a,b=[fig.add_axes([x,.25,.399,.46]) for x in (.088,.57)]
for ax in (a,b):ax.grid(axis='y',color='#e3eaed')
a.set_title('B 的纵向磁化，极限方程没有拟合参数',loc='left',pad=13,fontsize=13)
a.axvspan(1.85,2.05,color=teal,alpha=.115)
s=np.linspace(0,2.8,401);a.plot(s,z(s),lw=2.3,color=navy,label='解析极限')
for rank,col,marker,label in [(24,orange,'x','短档 t=400'),(16,teal,'o','长档 t=750')]:
    a.plot(*curves[rank],marker=marker,mfc='none',ms=4,ls='none',c=col,label=label)
a.set(xlim=(0,2.8),ylim=(0,1.05),xlabel='扩散位置  (格号 + 0.5) / √t')
b.set_title('A 在同一位置带内的相邻 XX 均值',loc='left',pad=13,fontsize=13)
b.axhline(.996004,color=navy,ls='--',lw=1.7,label='充分门槛 0.996004')
for rank,col,label,style in [(16,teal,'长档','-'),(24,orange,'短档','--')]:
    v=series[rank];b.plot(v[:,1],v[:,6],lw=1.65,c=col,ls=style,label=label)
b.set(xlim=(70,755),ylim=(.43,1.04),xlabel='时间 t')
for ax in (a,b):ax.legend(loc='upper center',bbox_to_anchor=(.5,-.24),ncol=3,frameon=False,fontsize=9,columnspacing=1.2)
fig.text(.05,.036,'散点和右图实测曲线来自已有有限链模拟。左图的收敛按区间平均理解，右图的有限时间结果尚不能证明无界时间上的不等式。',fontsize=9.6)
fig.savefig(here/'profile.png',dpi=150)
