"""离线计算芯片 A 股上市史及十三家企业各个共同区间。仅使用 Python 标准库。"""
import csv
import json
import re
from datetime import datetime, timedelta, timezone
from math import prod
from pathlib import Path
from statistics import median


HERE = Path(__file__).resolve().parent
ATTACH = HERE.parent
RAW = HERE/'芯片原始'
END = '2026-11-20'
CHIPS = {'688256':'寒武纪','688795':'摩尔线程','688981':'中芯国际'}
PERIODS = [('最早共同收盘','2026-01-09',END),('6月中以来','2026-06-12',END),
           ('8至10月三个完整月','2026-07-31','2026-10-30'),('8月以来','2026-07-31',END),('11月至20日','2026-10-30',END)]

def read(path):
    with path.open(encoding='utf-8-sig') as src:
        return list(csv.DictReader(src))

def save(name, header, rows):
    with (HERE/name).open('w',encoding='utf-8-sig',newline='') as output:
        w=csv.writer(output);w.writerow(header)
        for row in rows:
            w.writerow([round(v,6) if isinstance(v,float) else v for v in row])

def gain(prices,start,end):
    return 100*(prices[end]/prices[start]-1)

def load_chips():
    prices={}; history=[]; firsts={}
    for code,name in CHIPS.items():
        bars=json.loads((RAW/f'{code}_行情.json').read_bytes()); raw={r['day']:float(r['close']) for r in bars}
        assert len(raw)==len(bars) and max(raw)==END
        rights=(RAW/f'{code}_权益.html').read_bytes().decode('gbk',errors='replace')
        table=re.search(r'<table[^>]*id="sharebonus_1".*?</table>',rights,re.S).group()
        splits={}
        for tr in re.findall(r'<tr[^>]*>(.*?)</tr>',table,re.S):
            cols=[re.sub('<[^>]+>','',c).strip() for c in re.findall(r'<td[^>]*>(.*?)</td>',tr,re.S)]
            if len(cols)>5 and cols[4]=='实施' and float(cols[1])+float(cols[2])>0:
                splits[cols[5]]=1+(float(cols[1])+float(cols[2]))/10
        assert splits == ({'2026-05-08':1.49} if code=='688256' else {})
        other_paths=[RAW/f'{code}_腾讯未复权.json']
        if code!='688795': other_paths.append(RAW/f'{code}_腾讯上市月.json')
        checked={}
        for path in other_paths:
            for row in json.loads(path.read_bytes())['data']['sh'+code]['day']:
                checked[row[0]]=float(row[2])
        watch={min(raw),END}|{d for _,a,b in PERIODS for d in (a,b)}
        assert watch.issubset(checked) and all(abs(raw[d]-checked[d])<.00001 for d in checked if d in raw)
        y=json.loads((RAW/f'{code}_雅虎.json').read_bytes())['chart']['result'][0]
        local=lambda t:datetime.fromtimestamp(t,timezone(timedelta(hours=8))).date().isoformat()
        recorded={local(e['date']):e['numerator']/e['denominator'] for e in y.get('events',{}).get('splits',{}).values()}
        assert recorded==splits and abs(y['indicators']['quote'][0]['close'][-1]-raw[END])<.001
        adj={d:v/prod(f for ex,f in splits.items() if ex>d) for d,v in raw.items()}
        prices[code]=adj; firsts[code]=min(raw)
        for d,v in raw.items():
            history.append([code,name,d,v,adj[d]])
    save('芯片三家日收盘.csv',['代码','名称','交易日','原始收盘','末期股数标准化收盘_仅送转'],history)
    return prices,firsts

def main():
    stocks, firsts = load_chips()
    meta={r['证券代码']:r for r in read(HERE/'十三家企业同窗比较.csv')}
    ashares=read(ATTACH/'A股扩展'/'日收盘.csv')
    csi = {}
    for r in ashares:
        if r['代码']=='sh000300': csi[r['交易日']]=float(r['仅送转调整收盘_以末期股数为单位'])
        else: stocks.setdefault(r['代码'][2:],{})[r['交易日']]=float(r['仅送转调整收盘_以末期股数为单位'])
    hsi = {}; hstech = {}
    for r in read(ATTACH/'港股扩展'/'日收市.csv'):
        k=r['证券']; d=r['港股日期']; v=float(r['收市'])
        if k=='hkHSI': hsi[d]=v
        elif k=='hkHSTECH': hstech[d]=v
        else: stocks.setdefault(k[2:],{})[d]=v
    assert stocks.keys()==meta.keys() and max(min(rows) for rows in stocks.values())=='2026-01-09'
    details=[]; summary=[]
    for label,start,end in PERIODS:
        stock_gains=[]; margins=[]
        for code,m in meta.items():
            local=csi if m['本地市场']=='A股' else hsi
            stock=stocks[code]; sr=gain(stock,start,end); br=gain(local,start,end)
            details.append([label,start,end,code,m['名称'],m['组别'],m['本地市场'],m['币种'],stock[start],stock[end],sr,m['本地宽基'],br,sr-br])
            stock_gains.append(sr);margins.append(sr-br)
            if (start,end)==('2026-07-31','2026-10-30'):
                assert abs(sr-float(m['个股收益_pct'])) < (0.02 if code in CHIPS else .00001)
        summary.append([label,start,end,len(stock_gains),sum(v<0 for v in stock_gains),sum(v<0 for v in margins),median(stock_gains),median(margins),gain(csi,start,end),gain(hsi,start,end)])
    save('十三家共同窗口收益.csv',['窗口','起始收盘日','结束收盘日','代码','公司','产业组别','市场','货币','起点可比价格','终点可比价格','个股价格收益_pct','当地宽基','本地宽基收益_pct','个股减当地宽基_百分点'],details)
    save('十三家共同窗口广度.csv',['窗口','起始收盘日','结束收盘日','公司数','下跌家数','跑输本地宽基家数','个股价格收益中位数_pct','相对本地宽基中位数_百分点','沪深300收益_pct','恒生指数收益_pct'],summary)
    longest=[]
    for code,first in firsts.items():
        p=stocks[code];result=gain(p,first,END);bench=gain(csi,first,END)
        longest.append([code,CHIPS[code],first,END,len(p),p[first],p[END],result,bench,result-bench])
    save('芯片三家上市以来.csv',['代码','名称','上市首个交易日','最后日','实际日线数','首日可比收盘','最后收盘','价格收益_pct','同期沪深300收益_pct','相对本地宽基_百分点'],longest)
    for row in summary: print(row[:6],round(row[6],2),round(row[7],2))

if __name__=='__main__':main()
