"""按研究截止日期在线提取腾讯港股日线。需要 requests。已保存日线可独立用于离线复算。"""
from concurrent.futures import ThreadPoolExecutor
import csv
import json
from pathlib import Path
from time import sleep
import requests

ROOT=Path(__file__).resolve().parent
END='2026-11-20'
ASSETS={'hk02513':('智谱','2026-01-08'),'hk00100':('MiniMax','2026-01-09'),
        'hk00020':('商汤','2021-12-30'),'hk01357':('美图','2016-12-15'),
        'hk06682':('第四范式（范式智能）','2023-09-28'),'hk02158':('医渡科技','2021-01-15'),
        'hkHSI':('恒生指数','2016-12-15'),'hkHSTECH':('恒生科技指数','2020-07-27')}

def get(ticker,start,end,mode):
    url='https://web.ifzq.gtimg.cn/appstock/app/fqkline/get'
    param=f'{ticker},day,{start},{end},640,{mode}'
    for attempt in range(3):
        try:
            response=requests.get(url,params={'param':param},headers={'User-Agent':'Mozilla/5.0'},timeout=(10,20))
            response.raise_for_status()
            payload=response.json()['data'][ticker]
            return payload.get(mode+'day',payload.get('day',[])),response.url
        except (requests.RequestException,ValueError,KeyError):
            if attempt==2: raise
            sleep(1.5)

def fetch(inputs):
    ticker,year,endyear=inputs
    name,debut=ASSETS[ticker]
    start=max(debut,f'{year}-01-01'); end=min(END,f'{endyear}-12-31')
    raw,u=get(ticker,start,end,'')
    sources=[(ticker,start,end,'不复权收盘',u)]
    adjusted={}; actions=[]
    if ticker in ['hk01357','hk02158','hk06682','hk00020','hk00100','hk02513']:
        q,v=get(ticker,start,end,'qfq')
        adjusted={r[0]:r[2] for r in q}
        sources.append((ticker,start,end,'补充行情及公司行动参数 qfq，接口可回落为 day',v))
        for r in q:
            if len(r)>6:
                actions.append((ticker,r[0],json.dumps(r[6:],ensure_ascii=False),v))
    rows=[(ticker,name,r[0],r[2],adjusted.get(r[0],''),'腾讯证券') for r in raw if start<=r[0]<=end]
    assert rows and len(rows)<640
    print(ticker,start,end,len(rows),flush=True)
    return rows,sources,actions

def write(name,fields,rows):
    with (ROOT/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(fields);w.writerows(rows)

if __name__=='__main__':
    segments=[]
    for k,(_,start) in ASSETS.items():
        for year in range(int(start[:4]),2027,2): segments.append((k,year,min(2026,year+1)))
    with ThreadPoolExecutor(6) as p: parts=list(p.map(fetch,segments))
    rows=[x for piece in parts for x in piece[0]]
    assert len(rows)==len(set((x[0],x[2]) for x in rows))
    for ticker,(_,start) in ASSETS.items():
        days=[x[2] for x in rows if x[0]==ticker]
        assert days[0]==start and days[-1]==END,(ticker,days[:1],days[-1:])
    write('日收市.csv',['证券','名称','港股日期','收市','补充接口收市_不作复权','来源'],rows)
    write('日线来源.csv',['证券','起始日','截止日','口径','数据地址'],(x for p in parts for x in p[1]))
    write('供应商除权标记.csv',['证券','日期','行情事件原字段','来源'],(x for p in parts for x in p[2]))
