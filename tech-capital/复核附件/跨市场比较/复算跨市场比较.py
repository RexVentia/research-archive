"""重建 2026-07-31 至 10-30 的十三家公司横向比较。从本研究包目录内的行情取数。"""
import csv
import json
from math import prod
from pathlib import Path
from statistics import median


HERE = Path(__file__).resolve().parent
DATA = HERE.parent
START, END = '2026-07-31', '2026-10-30'
MONTHS = ['2026-08-31','2026-09-30','2026-10-30']
# 分组为展示角度。研制模型的综合企业也可能销售下游应用。
SAMPLE = [
    ('芯片与制造','688256','寒武纪'),('芯片与制造','688795','摩尔线程'),('芯片与制造','688981','中芯国际'),
    ('大模型及综合平台','02513','智谱'),('大模型及综合平台','00100','MiniMax'),('大模型及综合平台','00020','商汤'),
    ('大模型及综合平台','002230','科大讯飞'),('大模型及综合平台','300418','昆仑万维'),
    ('行业 AI 应用','688111','金山办公'),('行业 AI 应用','300624','万兴科技'),('行业 AI 应用','01357','美图'),
    ('行业 AI 应用','06682','第四范式（范式智能）'),('行业 AI 应用','02158','医渡科技')]

def read(path):
    with path.open(encoding='utf-8-sig') as src:
        return list(csv.DictReader(src))

def pct(a,b):
    return 100*(b/a-1)

def endpoints(rows, code_key, date_key, value_key):
    values = {}
    for r in rows:
        d, code = r[date_key], r[code_key]
        if d in (START, END):
            assert d not in values.setdefault(code,{})
            values[code][d] = float(r[value_key])
    return {code:(pts[START],pts[END]) for code,pts in values.items()}

def calculate():
    a_dir = DATA/'A股扩展'/'原始'
    a_codes = {'002230':'sz002230','300418':'sz300418','688111':'sh688111','300624':'sz300624'}
    a = {}
    for code, file in a_codes.items():
        history = json.loads((a_dir/f'{file}.json').read_bytes())
        dates = {r['day']:float(r['close']) for r in history if r['day'] in (START,END)}
        a[code] = dates[START], dates[END]
    assert not any(START < r['除权日'] <= END for r in read(DATA/'A股扩展'/'送转调整.csv'))
    official = json.loads((a_dir/'中证指数_全区间.json').read_bytes())['data']
    csi = {r['tradeDate']:r['close'] for r in official}
    bench_a = pct(csi[START.replace('-','')],csi[END.replace('-','')])
    hk = endpoints(read(DATA/'港股扩展'/'日收市.csv'),'证券','港股日期','收市')
    bench_hk = pct(*hk['hkHSI'])
    tech = pct(*hk['hkHSTECH'])
    raw_resset = read(DATA/'锐思'/'RESSET_STIBMONRET_1.csv')
    resset = {}
    for r in raw_resset:
        if r['Date'] in MONTHS:
            code = r['StkCd']; d = r['Date']
            assert d not in resset.setdefault(code,{})
            resset[code][d] = (float(r['MonRet']),float(r['MRetEq']))
    assert all(set(daily) == set(MONTHS) for daily in resset.values())
    r3 = {code:100*(prod(1+daily[d][0] for d in MONTHS)-1) for code,daily in resset.items()}
    star = 100*(prod(1+resset['688111'][d][1] for d in MONTHS)-1)
    results = []
    for group, code, company in SAMPLE:
        is_hk = len(code) == 5
        benchmark = bench_hk if is_hk else bench_a
        if is_hk:
            levels = hk['hk'+code]; calc = pct(*levels); source = '腾讯证券两端收市价'; alternate, alt_name = tech,'恒生科技'
        elif code in a:
            levels = a[code]; calc = pct(*levels); source = '新浪财经A股日线（本窗无送转）'; alternate, alt_name = (star,'锐思科创板等权') if code in resset else (None,'')
        else:
            levels = ('',''); calc = r3[code]; source = '锐思STIBMONRET三个月MonRet连乘'; alternate, alt_name = star,'锐思科创板等权'
        results.append(dict(组别=group,名称=company,证券代码=code,本地市场='港股' if is_hk else 'A股',币种='HKD' if is_hk else 'CNY',
            起始收盘日=START,结束收盘日=END,起始收盘价=levels[0],结束收盘价=levels[1],个股收益_pct=calc,
            本地宽基='恒生指数' if is_hk else '沪深300',宽基收益_pct=benchmark,相对宽基_百分点=calc-benchmark,
            补充比较基准=alt_name,补充基准收益_pct=alternate,相对补充基准_百分点=(calc-alternate if alternate is not None else None),
            取数方式=source,锐思月字段连乘_pct=r3.get(code),主口径减锐思_百分点=(calc-r3[code] if code in resset else None)))
    assert len(results) == len(set(r['证券代码'] for r in results)) == 13
    with (HERE/'十三家企业同窗比较.csv').open('w',newline='',encoding='utf-8-sig') as f:
        w = csv.DictWriter(f,fieldnames=results[0].keys()); w.writeheader()
        for r in results:
            w.writerow({k:round(v,6) if isinstance(v,float) else v for k,v in r.items()})
    print('公司数',len(results),'下跌数',sum(r['个股收益_pct']<0 for r in results),'跑输本地宽基数',sum(r['相对宽基_百分点']<0 for r in results))
    print('收益中位数',round(median(r['个股收益_pct'] for r in results),4),'本地相对收益中位数',round(median(r['相对宽基_百分点'] for r in results),4),'沪深300、恒指、恒生科技、科创等权',*(round(v,4) for v in (bench_a,bench_hk,tech,star)))
    return results

def plot(rows):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    from matplotlib.lines import Line2D
    from matplotlib.ticker import FuncFormatter
    fonts = {font.name for font in font_manager.fontManager.ttflist}
    family = next((font for font in ['Microsoft YaHei','Noto Sans CJK SC','SimHei'] if font in fonts),None)
    if family:
        plt.rcParams['font.family'] = family
    plt.rcParams['axes.unicode_minus'] = False
    colors={'芯片与制造':'#AB522A','大模型及综合平台':'#126B69','行业 AI 应用':'#3C5F90'}
    ink='#213849'
    fig, ax = plt.subplots(figsize=(8.12,5.55))
    fig.subplots_adjust(left=.231,right=.96,bottom=.15,top=.894)
    y = 0; previous = None; ticks = []; labels = []
    for row in rows:
        g = row['组别']; c = colors[g]; stock = row['个股收益_pct']; bench = row['宽基收益_pct']
        if previous is not None and g != previous:
            ax.axhline(y-.46, color='#D6DEE0',lw=.7)
            y += .38
        ax.plot([stock,bench],[y,y],c=c,lw=1.65,alpha=.64,solid_capstyle='round')
        ax.plot(stock,y,marker='o',ms=6.3,c=c,zorder=3)
        ax.plot(bench,y,marker='D',ms=4.9,markerfacecolor='white',markeredgewidth=1.1,markeredgecolor=ink,zorder=4)
        ax.annotate(f'{stock:.2f}%',(stock,y),xytext=(-6,0),textcoords='offset points',va='center',ha='right',color=c,fontsize=8.5)
        display = row['名称'].replace('第四范式（范式智能）','第四范式')
        labels.append(f"{display}  ·  {row['本地市场']}"); ticks.append(y); previous=g; y+=1
    ax.set(yticks=ticks,yticklabels=labels,xlim=(-62,-5),ylim=(ticks[-1]+.6,-.65),xticks=[-55,-45,-35,-25,-15,-5]);ax.tick_params(axis='both',length=0,labelsize=9.25,colors=ink)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:.0f}%'));ax.grid(axis='x',color='#DFE5E5',lw=.65);ax.set_axisbelow(True)
    for s in ax.spines.values(): s.set_visible(False)
    handles=[Line2D([0],[0],marker='o',color=c,ls='',markersize=6.3,label=g) for g,c in colors.items()]
    handles.append(Line2D([0],[0],marker='D',ls='',markerfacecolor='white',markeredgecolor=ink,markersize=5.4,label='当地宽基'))
    fig.legend(handles=handles,ncol=4,loc='upper center',bbox_to_anchor=(.51,1.01),frameon=False,fontsize=9,columnspacing=1.45,handletextpad=.15)
    fig.text(.055,.052,'2026 年 7 月 31 日至 10 月 30 日，本币计价。沪深 300 同期为 −13.14%、恒生指数为 −10.01%。',fontsize=8.2,color=ink)
    fig.text(.055,.014,'芯片三家使用锐思月收益连乘。金山办公使用 A 股日线，与锐思连乘相差约 0.003 个百分点。',fontsize=8.2,color=ink)
    fig.savefig(HERE/'图5_十三家企业与本地宽基.png',dpi=230,facecolor='white');plt.close(fig)

if __name__=='__main__':
    plot(calculate())
