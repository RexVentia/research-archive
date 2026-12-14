"""从随包的中证指数原始 JSON 和 Nasdaq 日收盘复算。可选 --plot 生成正文插图。"""
import argparse
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def read_index(code):
    records = json.loads((HERE / f'{code}.json').read_bytes())['data']
    dates = [r['tradeDate'] for r in records]
    assert dates == sorted(set(dates))
    return {r['tradeDate']: float(r['close']) for r in records}


def save_csv(filename, header, rows):
    with (HERE / filename).open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def first_cross(dates, closes, year, fraction):
    for i in range(252, len(dates)):
        if not dates[i].startswith(year):
            continue
        high = max(closes[i-251:i+1])
        prev_high = max(closes[i-252:i])
        if closes[i] <= high * (1-fraction) and closes[i-1] > prev_high * (1-fraction):
            peak = max(range(i-251, i+1), key=closes.__getitem__)
            return i, peak
    raise ValueError((year, fraction))


def pct(end, start):
    return round(100*(end/start-1), 4)


def plot(paths):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.sans-serif':['Microsoft YaHei','Noto Sans CJK SC','SimHei'],
                         'axes.unicode_minus':False, 'font.size':11})
    fig, ax = plt.subplots(figsize=(8.8, 4.35), layout='constrained')
    for name, color in [('1998 纳指','#3e6d97'), ('2000 纳指','#9c543e'), ('2026 中证人工智能','#007366')]:
        values = paths[name]
        ax.plot(range(len(values)),values,label=name,color=color,lw=2.25)
        ax.scatter(len(values)-1,values[-1],color=color,s=19)
    ax.axhline(0, lw=.8,color='#8a9598')
    ax.set_xlabel('触发后交易日'); ax.set_ylabel('自触发日收盘起累计涨跌幅（%）')
    ax.set_xticks([0,21,63,126,189,252]); ax.grid(axis='y',alpha=.18)
    ax.spines[['right','top']].set_visible(False)
    ax.legend(frameon=False, loc='upper left')
    ax.annotate('截至 11 月 20 日',xy=(76,paths['2026 中证人工智能'][-1]),xytext=(86,-40),
                fontsize=9,color='#007366',arrowprops={'arrowstyle':'-','color':'#007366'})
    fig.savefig(HERE/'图4_首次下跌两成后的路径.png',dpi=220)
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--plot', action='store_true')
    opt=parser.parse_args()
    mainland={k:read_index(k) for k in ['000300','930713','000688']}
    calendar=sorted(mainland['000300'])
    assert set(mainland['930713'])-set(calendar)=={'20180618'}
    with (HERE.parent/'历史'/'nasdaq_daily.csv').open(encoding='utf-8-sig') as stream:
        usa={r['date'].replace('-',''):float(r['close']) for r in csv.DictReader(stream)}
    save_csv('中证逐日收盘.csv',['日期','中证人工智能','沪深300','科创50'],
             [[d,mainland['930713'][d],mainland['000300'][d],mainland['000688'].get(d,'')] for d in calendar])
    events=[('1998 纳指','1998',usa),('2000 纳指','2000',usa),
            ('2026 中证人工智能','2026',mainland['930713']),('2026 科创50','2026',mainland['000688']),
            ('2026 沪深300','2026',mainland['000300'])]
    paths={}; matched=[]; summaries=[]
    for name, year, data in events:
        ds=sorted(data) if data is usa else [d for d in calendar if d in data]
        prices=[data[d] for d in ds]
        for threshold in (.15,.20,.25):
            try:
                i, peak=first_cross(ds,prices,year,threshold)
            except ValueError:
                continue
            horizon=min(252,len(ds)-i-1)
            v=prices[i]
            steps=[pct(n,v) for n in prices[i:i+horizon+1]]
            recovery=next((k for k in range(1,horizon+1) if prices[i+k]>=prices[peak]),'')
            benchmark=pct(mainland['000300'][ds[i+horizon]],mainland['000300'][ds[i]]) if data is not usa else ''
            summaries.append([name,int(threshold*100),ds[peak],prices[peak],ds[i],v,pct(v,prices[peak]),
                              horizon,ds[i+horizon],steps[-1],pct(prices[i+horizon],prices[peak]),recovery,benchmark]+
                             [steps[k] if k <= horizon else '' for k in (21,63,76,126,252)])
            if threshold==.20:
                paths[name]=steps
                matched.extend([[name,k,ds[i+k],steps[k]] for k in range(horizon+1)])
    save_csv('事件窗口与阈值敏感性.csv',['序列','阈值百分比','参照高点日期','参照点位','触发日期','触发收盘','触发日距峰百分比','可见交易日上限252','终点日期','终点自触发百分比','终点距旧峰百分比','窗口内首次收复所需交易日','同期沪深300百分比','第21日','第63日','第76日','第126日','第252日'],summaries)
    save_csv('图4事件日序列.csv',['序列','触发后交易日','交易日期','累计价格涨跌幅百分比'],matched)
    # 过去一年观察窗充足后启动。事件后的252日不再纳入，避免重复计算持有期。
    ai=[mainland['930713'][d] for d in calendar]
    episodes=[]
    last_event=-253
    for i in range(252,len(ai)):
        if i<=last_event+252:
            continue
        old_peak=max(ai[i-252:i])
        peak=max(ai[i-251:i+1])
        if ai[i-1] <= .8*old_peak or ai[i] > .8*peak:
            continue
        last_event=i
        end=min(252,len(ai)-i-1)
        recovery=next((k for k in range(1,end+1) if ai[i+k]>=peak),'')
        episodes.append([calendar[i],ai[i],peak,end,recovery]+
                        [pct(ai[i+k],ai[i]) if k<=end else '' for k in (63,126,252)])
    save_csv('中国AI不重叠事件.csv',['触发日期','触发收盘','此前252交易日高点','可见交易日上限252','窗口内首次收复所需交易日','第63日','第126日','第252日'],episodes)
    if opt.plot:
        plot(paths)
    for row in summaries:
        if row[1]==20: print(row)

if __name__=='__main__':
    main()
