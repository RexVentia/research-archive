"""独立从雅虎行情核对重合日期，输出最大偏差和两个独立样本的覆盖。需要 requests。"""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime,timedelta,timezone
import csv
from pathlib import Path
from urllib.parse import quote
from time import sleep
import requests
from 复算港股 import calc,save

ROOT=Path(__file__).resolve().parent
TICKERS={'hk02513':'2513.HK','hk00100':'0100.HK','hk00020':'0020.HK','hk01357':'1357.HK',
         'hk06682':'6682.HK','hk02158':'2158.HK','hkHSI':'^HSI','hkHSTECH':'HSTECH.HK'}

def get(url,params):
    for attempt in range(5):
        try:
            r=requests.get(url,params=params,headers={'User-Agent':'Mozilla/5.0'},timeout=(8,12));r.raise_for_status();return r
        except requests.RequestException:
            if attempt==4:raise
            sleep(2)

def download(item):
    code,sym=item;table=prices[code]
    start=1104537600
    end=int(datetime(2026,11,21,tzinfo=timezone.utc).timestamp())
    u='https://query2.finance.yahoo.com/v8/finance/chart/'+quote(sym)
    r=get(u,{'period1':start,'period2':end,'interval':'1d','events':'div,splits,capitalGains'})
    r.raise_for_status(); data=r.json()['chart']['result'][0]
    if 'close' not in data['indicators']['quote'][0] and code=='hkHSTECH':
        r=get(u,{'range':'1mo','interval':'1d'})
        r.raise_for_status();data=r.json()['chart']['result'][0]
    if 'close' not in data['indicators']['quote'][0] and code=='hkHSTECH':
        return ((code,len(table),0,'','','','','','','',r.url),[])
    q=data['indicators']['quote'][0]['close']
    d={datetime.fromtimestamp(t,timezone(timedelta(hours=8))).date().isoformat():x for t,x in zip(data['timestamp'],q) if x is not None}
    overlap=sorted(set(table)&set(d))
    if not overlap and code=='hkHSTECH':
        return ((code,len(table),0,'','','','','','','',r.url),[])
    assert overlap and overlap[-1]=='2026-11-20'
    # 绝对差以港元/指数点表示，近零微差源于浮点报价。逐一披露超过一个常见最小报价位的偏差。
    mismatches=[(code,k,table[k],round(d[k],6),round(d[k]-table[k],6)) for k in overlap if abs(d[k]-table[k])>0.01001]
    largest=max(overlap,key=lambda k:abs(table[k]-d[k]))
    return ((code,len(table),len(overlap),overlap[0],overlap[-1],round(d[overlap[-1]],5),
             len(mismatches),largest,round(abs(d[largest]-table[largest]),6),len(data.get('events',{}).get('splits',{})),r.url),mismatches)

if __name__=='__main__':
    prices=calc()
    with ThreadPoolExecutor(5) as pool: checked=list(pool.map(download,TICKERS.items()))
    save('独立行情重合日核对.csv','证券 腾讯观测数 可对照日期数 首个共同日 最后共同日 对照末日收市 差超0.01的日期数 绝对差最大日期 绝对差最大值 供应商拆并事件数 雅虎数据地址'.split(),[x[0] for x in checked])
    save('跨源价差超0.01.csv','证券 日期 腾讯收市 雅虎收市 雅虎减腾讯'.split(),[r for x in checked for r in x[1]])
