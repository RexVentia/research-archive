"""Draw the graphs used in the PDF from simulation outputs."""
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from boundary import STATES, MIRROR, asym, retention, crossing, difference, cumulative_velocity
from scipy.optimize import brentq
from simulate import ROOT

DEST=ROOT/'build'
DEST.mkdir(exist_ok=True)
# Matplotlib indexes only the first face in many CJK font collections.
ttc=Path('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
if ttc.is_file() and 'Noto Sans CJK SC' not in {f.name for f in font_manager.fontManager.ttflist}:
    from fontTools.ttLib import TTCollection
    extracted=DEST/'chart_font_sc.otf'
    if not extracted.exists():
        fonts=TTCollection(ttc,lazy=True)
        for face in fonts.fonts:
            family=face['name'].getDebugName(1)
            if family=='Noto Sans CJK SC':
                face.save(extracted)
                break
        fonts.close()
    if extracted.exists():
        font_manager.fontManager.addfont(str(extracted))
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Noto Sans CJK SC','Noto Sans CJK JP','Microsoft YaHei','PingFang SC','DejaVu Sans'],
                     'font.size':9.5,'axes.labelsize':9.5,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.edgecolor':'#bcc7c5','axes.labelcolor':'#253838','xtick.color':'#42595b',
                     'ytick.color':'#42595b','text.color':'#172e30','axes.unicode_minus':False,
                     'legend.frameon':False,'svg.fonttype':'path','lines.solid_capstyle':'round'})
TEAL='#087e78'; INK='#163c55'; RUST='#bd5938'; GOLD='#a87c24'
def finish(fig,name):
    fig.savefig(DEST/name,format='svg',bbox_inches='tight',pad_inches=.035,metadata={'Date':None})
    fig.savefig(DEST/Path(name).with_suffix('.png'),dpi=230,bbox_inches='tight',pad_inches=.035)
    plt.close(fig)
def horizontal(ax):
    ax.grid(axis='y',color='#e4eae8',lw=.65)
    ax.set_axisbelow(True)
def loadrows():
    with (ROOT/'results'/'summary.csv').open() as f:return list(csv.DictReader(f))
def rowval(rows,n,t0,t1,metric,duration):
    return next(r for r in rows if int(r['N'])==n and int(r['t0'])==t0 and int(r['t1'])==t1
                and r['metric']==metric and int(r['duration'])==duration and float(r['dt'])==.04)
def sound():
    points=np.genfromtxt(ROOT/'results'/'sound_profiles.csv',delimiter=',',skip_header=1)
    fig,ax=plt.subplots(figsize=(7.4,2.06))
    for t,color in zip((128,512,2048),(INK,TEAL,RUST)):
        selected=points[points[:,0]==t]
        ax.plot(selected[:,1],selected[:,2],color=color,lw=1.6,label=f't = {t}')
    horizontal(ax);ax.legend(ncol=3,loc='upper right',handlelength=1.8)
    ax.set_xlabel('相对于声速预测位置的距离  $j-ct$（格）')
    ax.set_ylabel('动量关联  $C_{pp}(j,t)$')
    ax.margins(x=.01);finish(fig,'sound_profiles.svg')
    rows=loadrows()
    fig,ax=plt.subplots(figsize=(7.4,2.55))
    for metric,color,shape,shift,label in [('H',INK,'o',.96,'声峰高度'),('I',RUST,'s',1.04,'全链平方和')]:
        xs=[];ys=[];errs=[]
        for t0 in (64,128,256,512,1024,2048):
            r=rowval(rows,65536,t0,4*t0,metric,16384)
            xs.append(2*t0);ys.append(float(r['estimate']));errs.append(1.96*float(r['se']))
        ax.errorbar(np.array(xs)*shift,ys,yerr=errs,fmt=shape+'-',color=color,lw=1.25,ms=4.3,capsize=3,label=label)
    ax.axhline(.6,color=TEAL,ls='--',lw=1);ax.axhline(.5,color='#68777a',ls=':',lw=1.2)
    ax.text(4750,.602,'3/5',color=TEAL,fontsize=9,va='bottom',ha='left')
    ax.text(4750,.501,'1/2',color='#536365',fontsize=9,va='bottom',ha='left')
    ax.set_xscale('log',base=2);ax.set_xticks(xs,[str(x) for x in xs])
    ax.set_xlim(95,6200);ax.set_ylabel('有效衰减指数')
    ax.set_xlabel('四倍时间窗的几何中心');ax.legend(loc='upper right',ncol=2,fontsize=8.5)
    horizontal(ax);finish(fig,'sound_exponents.svg')
def quantum():
    fig,(ax,ax2)=plt.subplots(1,2,figsize=(7.4,2.45),gridspec_kw={'wspace':.34})
    ts=np.linspace(0,1.25,260)
    x=np.array([retention(1,t) for t in ts])
    for state,color,label in zip(STATES,[TEAL,RUST],['A，纯态','B，混态']):
        ax.plot(ts,asym(x,state),lw=2,color=color,label=label)
    c=crossing(1); y=asym(retention(1,c),STATES[0])
    ax.scatter(c,y,color=INK,s=19,zorder=4);ax.annotate('首次交叉',xy=(c,y),xytext=(.45,.293),
        arrowprops={'arrowstyle':'-','color':INK,'lw':.8},fontsize=8)
    ax.set_xlabel('无量纲时间  $Jt$');ax.set_ylabel('端点不对称度（nat）');ax.legend(fontsize=8)
    horizontal(ax)
    ells=[1,2,4,8,16,32,64,128]
    for state,color,marker,label in [(STATES[0],TEAL,'o','A 对 B'),(MIRROR,RUST,'s','A′ 对 B')]:
        vals=[crossing(l,state)/l for l in ells]
        r=brentq(lambda v:difference(v,state),1e-8,1)
        vel=brentq(lambda s:cumulative_velocity(s)-r,0,1)
        ax2.axhline(.5/vel,color=color,lw=.9,ls='--',alpha=.7)
        ax2.plot(ells,vals,marker+'-',lw=1.25,ms=3.7,color=color,label=label)
    ax2.set_xscale('log',base=2);ax2.set_xticks([1,4,16,64,128],['1','4','16','64','128'])
    ax2.set_ylim(0,2.55);ax2.set_xlabel(r'从端点开始的区块长度  $\ell$');ax2.set_ylabel(r'首次交叉时间  $Jt_\mathrm{x}/\ell$')
    ax2.legend(fontsize=8,loc='center right');horizontal(ax2);finish(fig,'xx_boundary.svg')
def tilted():
    a=np.genfromtxt(ROOT/'results'/'tilted.csv',delimiter=',',skip_header=1)
    fig,ax=plt.subplots(figsize=(7.4,2.4))
    for d,col in zip((1,2,3,4),(INK,TEAL,RUST,GOLD)):
        b=a[(a[:,0]==16)&(a[:,2]==d)&(a[:,1]<=10)]
        ax.plot(b[:,1],b[:,5]-b[:,4],lw=1.7,color=col,label=f'd = {d}')
    ax.axhline(0,color='#45565c',lw=.85,ls='--')
    ax.set_xlabel('无量纲时间  $Jt$');ax.set_ylabel('局部不对称度之差（nat）')
    horizontal(ax);ax.legend(loc='upper right',ncol=4,fontsize=8.4);ax.set_xlim(0,10)
    finish(fig,'tilted_sites.svg')
if __name__=='__main__':
    quantum();tilted();sound()
