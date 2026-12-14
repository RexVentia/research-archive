"""从归档日线与权益记录计算拆送转调整后的价格收益。仅依赖标准库。"""
import csv
import json
import re
from datetime import datetime, timedelta, timezone
from pathlib import Path
from math import prod
from statistics import median

ROOT = Path(__file__).resolve().parent
RAW = ROOT / '原始'
NAMES = {'sz002230':'科大讯飞','sz300418':'昆仑万维','sz300624':'万兴科技','sh688111':'金山办公','sh000300':'沪深300'}
END = '2026-11-20'
BENCH = 'sh000300'
WINDOWS = [
    ('最早完整共同窗口','2019-11-18',END), ('2019年末以来','2019-12-31',END),
    ('ChatGPT公开发布日以来','2022-11-30',END), ('2022年末以来','2022-12-30',END),
    ('2024年末以来','2024-12-31',END), ('2026年初至今','2025-12-31',END),
    ('两家港股模型商均有收盘后','2026-01-09',END), ('6月12日以来','2026-06-12',END),
    ('8至10月三个完整月','2026-07-31','2026-10-30'), ('8月起至今','2026-07-31',END),
    ('9月起至今','2026-08-31',END), ('10月末以来','2026-10-30',END),
]

def write_csv(name, header, data):
    with (ROOT / name).open('w', newline='', encoding='utf-8-sig') as out:
        writer = csv.writer(out)
        writer.writerow(header)
        writer.writerows(data)

def read_splits(code):
    if code == BENCH:
        return {}
    body = (RAW / f'公司行动_{code[2:]}.html').read_bytes().decode('gbk', errors='replace')
    table = re.search(r'<table[^>]*id="sharebonus_1".*?</table>', body, re.S).group()
    splits = {}
    for tr in re.findall(r'<tr[^>]*>(.*?)</tr>', table, re.S):
        td = [re.sub('<[^>]+>', '', value).strip() for value in re.findall(r'<td[^>]*>(.*?)</td>', tr, re.S)]
        if len(td) < 6 or td[4] != '实施':
            continue
        extra = float(td[1])+float(td[2])
        if extra:
            splits[td[5]] = 1 + extra/10
    if code == 'sz300418':
        # 2015 年年度报告实际执行精度，10 转 29.244754，行情网页显示至四位。
        splits['2015-11-11'] = 3.9244754
    return splits

def ret(data, start, end):
    return 100*(data[end]/data[start]-1)

def drawdown(data, start, end):
    series = sorted((k, v) for k, v in data.items() if start <= k <= end)
    high_date, high_price = series[0]
    worst = 0.0
    peak = trough = high_date
    for d, val in series:
        if val > high_price:
            high_date, high_price = d, val
        dd = 100*(val/high_price-1)
        if dd < worst:
            worst, peak, trough = dd, high_date, d
    return worst, peak, trough

def load_price(code):
    bars = json.loads((RAW / f'{code}.json').read_bytes())
    raw = {q['day']:float(q['close']) for q in bars if q['day'] <= END and (code != BENCH or q['day'] >= '2008-05-12')}
    assert list(raw) == sorted(raw) and len(raw) == sum(1 for q in bars if q['day'] <= END and (code != BENCH or q['day'] >= '2008-05-12'))
    if code == BENCH:
        official = json.loads((RAW / '中证指数_全区间.json').read_bytes())['data']
        official_prices = {datetime.strptime(q['tradeDate'],'%Y%m%d').date().isoformat():q['close'] for q in official}
        assert list(raw) == list(official_prices) and max(abs(raw[d]-v) for d,v in official_prices.items()) < 0.005001
        raw = official_prices
    factors = read_splits(code)
    # 科大讯飞曾在停牌期间实施送转，权益日无需有成交记录。
    assert all(min(raw) <= d <= END for d in factors) and list(raw)[-1] == END
    prices = {d:v/prod(f for ex, f in factors.items() if ex > d) for d, v in raw.items()}
    if code != BENCH:
        # 第二供应商仅用于核验最后收盘及送转。境外端早期日期、停牌填值可能不同。
        suffix = 'SS' if code.startswith('sh') else 'SZ'
        yahoo = json.loads((RAW / f'{code[2:]}.{suffix}.json').read_bytes())['chart']['result'][0]
        local_day = lambda t: datetime.fromtimestamp(t, timezone(timedelta(hours=8))).date().isoformat()
        assert local_day(yahoo['timestamp'][-1]) == END
        assert abs(yahoo['indicators']['quote'][0]['close'][-1] - raw[END]) < 0.001
        other_close = dict(zip(map(local_day,yahoo['timestamp']),yahoo['indicators']['quote'][0]['close']))
        for day in {d for _, left, right in WINDOWS for d in (left,right) if d >= '2024-12-31'}:
            assert abs(other_close[day]-prices[day]) < 0.001
        secondary = {local_day(e['date']):e['numerator']/e['denominator'] for e in yahoo.get('events',{}).get('splits',{}).values()}
        assert secondary.keys() == factors.keys() and all(abs(secondary[d]-factors[d]) < 0.00001 for d in factors)
    return raw, prices, factors

def main():
    data = {}
    daily, actions, months = [], [], []
    for code, name in NAMES.items():
        raw, prices, factors = load_price(code)
        data[code] = prices
        actions.extend([code,name,d,round(f,8)] for d,f in sorted(factors.items()))
        daily.extend([code,name,d,raw[d],round(v,8)] for d,v in prices.items())
        last = {}
        for day in prices:
            last[day[:7]] = day
        months.extend([code,name,d,raw[d],round(prices[d],8),('未结束' if d==END else '已结束')] for d in last.values())
    write_csv('送转调整.csv',['代码','公司','除权日','每股送转后股数'],actions)
    write_csv('日收盘.csv',['代码','名称','交易日','原始收盘','仅送转调整收盘_以末期股数为单位'],daily)
    write_csv('月度截面.csv',['代码','名称','实际交易日','原始收盘','仅送转调整收盘_以末期股数为单位','日历月'],months)
    benchmark = data[BENCH]
    windows, breadth, longest, stress = [], [], [], []
    for name, start, end in WINDOWS:
        base = ret(benchmark,start,end)
        stock_returns = []
        for code, prices in data.items():
            result = ret(prices,start,end)
            windows.append([name,start,end,code,NAMES[code],round(result,5),round(base,5),round(result-base,5)])
            if code != BENCH:
                stock_returns.append(result)
        breadth.append([name,start,end,len(stock_returns),sum(v>0 for v in stock_returns),sum(v>base for v in stock_returns),round(sum(stock_returns)/len(stock_returns),5),round(median(stock_returns),5),round(base,5)])
    for code, prices in data.items():
        first = min(prices)
        longest.append([code,NAMES[code],first,END,len(prices),round(ret(prices,first,END),5),round(ret(benchmark,first,END),5)])
        for start in ['2019-11-18','2022-11-30','2025-12-31','2026-06-12','2026-07-31']:
            worst, peak, trough = drawdown(prices,start,END)
            high = max((d for d in prices if start <= d <= END),key=prices.get)
            low = min((d for d in prices if high <= d <= END),key=prices.get)
            healed = 100*(prices[END]-prices[low])/(prices[high]-prices[low]) if prices[high]>prices[low] else None
            stress.append([code,NAMES[code],start,END,round(worst,5),peak,trough,high,round(ret(prices,high,END),5),low,round(ret(prices,low,END),5),round(healed,5) if healed is not None else ''])
    write_csv('固定窗口收益.csv',['窗口','起始收盘','终止收盘','代码','名称','价格收益_pct','沪深300价格收益_pct','领先沪深300_百分点'],windows)
    write_csv('固定窗口广度.csv',['窗口','起始收盘','终止收盘','股票家数','收益为正家数','跑赢沪深300家数','等初始资金持有收益_pct','中位数价格收益_pct','沪深300价格收益_pct'],breadth)
    write_csv('最长历史.csv',['代码','名称','首个交易日_指数为比较起点','终止日','实际观察数','首日至末日价格收益_pct','同期沪深300价格收益_pct'],longest)
    write_csv('回撤与修复.csv',['代码','名称','起点','终点','区间内最大收盘回撤_pct','最大回撤峰日','最大回撤谷日','区间最高收盘日','期末距区间高点_pct','区间高点后最低收盘日','高点后谷底到期末反弹_pct','高点后已收复跌幅_pct'],stress)
    for row in breadth:
        print(*row)
    print('实际日线数', {code:len(series) for code,series in data.items()})

if __name__ == '__main__':
    main()
