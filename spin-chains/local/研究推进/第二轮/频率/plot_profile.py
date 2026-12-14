"""Rebuild the comparison of certified and exploratory time averages."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent


def table(name,shift):
    with (HERE/name).open() as stream:
        return {int(row['d']):row for row in csv.DictReader(stream)
                if row[shift]=='5' and row['k']=='256'}


def main():
    exact=table('严格核验/gamma_results.csv','mean_shift')
    trial=table('remote.csv','shift')
    ink,teal,blue,orange='#182e43','#00796d','#2866a7','#a8491f'
    plt.rcParams.update({'font.family':['Microsoft YaHei','DejaVu Sans'],
                         'axes.unicode_minus':False,'font.size':10,'text.color':ink,
                         'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(1,2,figsize=(12.2,4.7),gridspec_kw={'width_ratios':[1,1.35]})
    fig.subplots_adjust(left=.08,right=.975,bottom=.22,top=.76,wspace=.23)
    fig.text(.035,.926,'同一时间分布下，反转信号能走多远？',size=17,weight='bold')
    fig.text(.035,.852,'Gamma 形状参数为 256，平均时刻为 d²/5 + 5。纵轴为加权判据，严格下界大于零即可确认该格反转。',size=11)
    for ax in axes:
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#e3e9ed')
        ax.axhline(0,color=ink,lw=1)
        ax.set_xlabel('距边界的格数 d')
    left,right=axes
    left.set_title('半线严格下界，第 24 格仍大于 0.000844',loc='left',weight='bold')
    sites=range(2,25)
    vals=[float(exact[d]['average_lower']) for d in sites]
    left.bar(sites,vals,color=teal,width=.68)
    left.set_xticks([2,6,10,14,18,22,24])
    left.set_ylim(-.002,.069)
    right.set_title('九组有限链估计，尚待误差核验',loc='left',weight='bold')
    sites=range(25,63)
    low=[float(trial[d]['worst']) for d in sites]
    high=[float(trial[d]['best']) for d in sites]
    right.fill_between(sites,low,high,color='#c8dff5',label='九组范围')
    right.plot(sites,low,color=blue,lw=2,label='九组最小值')
    right.set_xticks([25,30,35,40,45,50,55,61])
    right.set_ylim(-.15,.34)
    right.scatter([29],[low[4]],color=blue,zorder=3)
    right.annotate('第 29 格约 0.138',xy=(29,low[4]),xytext=(31,.05),
                   arrowprops={'arrowstyle':'->','color':ink},fontsize=9)
    right.annotate('缺测权重增大',xy=(61,low[-2]),xytext=(46,-.057),
                   arrowprops={'arrowstyle':'->','color':orange},color=orange,fontsize=9)
    right.legend(loc='upper left',frameon=False,fontsize=9,ncol=2)
    fig.text(.035,.045,'两图纵轴刻度不同。右图将未覆盖时段按最坏值 −1 计入，曲线下降也受轨迹截止时间影响。第 25 格另有一组通过严格核验的参数。',size=9)
    fig.savefig(HERE/'时间平均.png',dpi=170)
    plt.close(fig)


if __name__=='__main__':
    main()
