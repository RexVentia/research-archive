"""Two distinct finite-chain entropy witnesses, in natural log units."""
import csv, math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
D=Path(__file__).resolve().parent
def read(path):
    with (D/path).open() as f:return list(csv.DictReader(f))
a=read('纵向/bands.csv');b=read('整段磁化/linear.csv')
dark,gray,green,blue,orange='#173042','#506477','#00796d','#3864a8','#b65126'
plt.rcParams.update({'font.family':['Microsoft YaHei','DejaVu Sans'],'font.size':10.5,'text.color':dark,
    'xtick.color':gray,'ytick.color':gray,'axes.labelcolor':dark,'axes.unicode_minus':False,
    'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#c9d6dd'})
fig=plt.figure(figsize=(12.4,6.6))
fig.text(.047,.91,'两种判据在什么位置能看出反转？',fontsize=20,weight='bold')
fig.text(.047,.845,'纵轴是反转余量（nat）。真值大于零即可判定区间里有反转。图中使用有限链估计，尚无半线误差保证。',fontsize=11)
ax,bx=[fig.add_axes([x,.245,.407,.465]) for x in (.085,.572)]
for z in (ax,bx):
    z.grid(axis='y',color='#e0e8eb');z.set_axisbelow(True);z.axhline(0,color=dark,lw=1)
    z.set_xlabel('时间  θ');z.set_xlim(98,330);z.set_xticks([100,150,200,250,300,325])
ax.set_title('近邻两格判据   ·   中带各键的平均',loc='left',pad=15,fontsize=13)
for n,c,ls in [('16',orange,'--'),('24',green,'-')]:
    data=[r for r in a if r['rank']==n and r['band']=='middle' and 100<=int(r['t'])<=325]
    ax.plot([int(r['t']) for r in data],[float(r['linear']) for r in data],ls,color=c,label='键维 '+n,lw=1.9)
ax.axvline(185,color=gray,ls=':',lw=1)
ax.text(190,.073,'从 185 起两档采样均为正',color=green,fontsize=10)
ax.set_ylim(-.115,.095);ax.legend(frameon=False,loc='lower right')
bx.set_title('整段磁化平方判据   ·   改变区间长度',loc='left',pad=15,fontsize=13)
for n,c in [('5',green),('9',blue),('17',orange)]:
    tt=list(range(100,326,25))
    data=[min((r for r in b if int(r['t'])==t and r['length']==n),key=lambda r:abs((int(r['center'])+.5)/math.sqrt(t)-1.575)) for t in tt]
    bx.plot(tt,[float(r['margin']) for r in data],'-o',color=c,label=n+' 格',ms=4,lw=1.7)
bx.legend(frameon=False,ncol=3,loc='lower right');bx.set_ylim(-.30,.066)
fig.text(.047,.101,'左图按 1.45 ≤ (d + 0.5) / √θ ≤ 1.70 选择键。右图取最接近 1.575 的中心格，使用键维 24 的轨迹。',fontsize=10,color=gray)
fig.text(.047,.057,'两图都随时间移动区间。低频检验另用固定区间。余量为负时，这条判据无法确定熵的排序。',fontsize=10,color=gray)
fig.savefig(D/'两种判据.png',dpi=155)
