"""使用已随附的日收市重算，同日对比不向前填充。仅使用标准库。"""
from collections import defaultdict
import csv
from pathlib import Path

ROOT=Path(__file__).resolve().parent
END='2026-11-20'
WINDOWS=[('生成式AI以来','2022-11-30',END),('过去约一年','2025-11-20',END),('年末以来','2025-12-31',END),
         ('共同挂牌后','2026-01-09',END),('6月中以来','2026-06-12',END),
         ('8—10月','2026-07-31','2026-10-30'),('8月至11月20日','2026-07-31',END),
         ('11月截至20日','2026-10-30',END)]

def save(name,columns,rows):
    with (ROOT/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f); w.writerow(columns);w.writerows(rows)

def pct(a,b): return (b/a-1)*100

def calc():
    prices=defaultdict(dict); names={}
    with (ROOT/'日收市.csv').open(encoding='utf-8-sig') as f:
        for r in csv.DictReader(f):
            code=r['证券'];day=r['港股日期']; value=float(r['收市'])
            assert value>0 and day not in prices[code]
            prices[code][day]=value; names[code]=r['名称']
    short=[];long=[]
    for code,table in prices.items():
        days=sorted(table);assert days[-1]==END
        for label,start,end in WINDOWS:
            if start not in table or end not in table: continue
            change=pct(table[start],table[end])
            spreads=[]
            for bench in ['hkHSI','hkHSTECH']:
                b=prices[bench]
                spreads.append(round(change-pct(b[start],b[end]),4) if start in b and end in b else '')
            short.append([code,names[code],label,start,end,table[start],table[end],round(change,4),*spreads])
        high=0;worst=0; highday=peak=trough=days[0]
        for day in days:
            x=table[day]
            if x>=high: high=x; highday=day
            drawdown=pct(high,x)
            if drawdown<worst: worst=drawdown;peak=highday;trough=day
        long.append([code,names[code],days[0],END,len(days),table[days[0]],table[END],
                     round(pct(table[days[0]],table[END]),4),round(worst,4),peak,trough])
    save('统一窗口.csv','证券 名称 窗口 起始日 截止日 起始收市 截止收市 价格收益_百分比 相对恒指_百分点 相对恒生科技_百分点'.split(),short)
    save('最长日线.csv','证券 名称 起始日 截止日 观测数 首日收市 截止收市 价格收益_百分比 最大回撤_百分比 回撤峰值日 回撤谷底日'.split(),long)
    events=[]
    for code in ['hk02513','hk00100']:
        table=prices[code]; days=sorted(table);peak=max(days,key=lambda k:table[k]);i=days.index(peak)
        for lag in sorted(set([0,40,80,100,len(days)-i-1])):
            day=days[i+lag];events.append([code,names[code],peak,table[peak],lag,day,table[day],round(pct(table[peak],table[day]),4)])
    save('大模型峰后日程.csv','证券 名称 最高收市日 最高收市 峰后报价日数 对照日 收市 距峰_百分比'.split(),events)
    cash_rows=[]
    for code,cash,source in [
        ('hk01357',0.067,'https://www1.hkexnews.hk/listedco/listconews/sehk/2026/0826/2026082600820_c.pdf'),
        ('hk02158',0.04,'https://www.hkexnews.hk/listedco/listconews/sehk/2026/1122/2026112200030_c.pdf')]:
        for end in ['2026-10-30',END]:
            begin='2026-07-31';p=prices[code][begin];e=prices[code][end]
            cash_rows.append([code,names[code],begin,end,p,e,cash,round(pct(p,e),4),round(pct(p,e+cash),4),round(100*cash/p,4),source])
    save('现金股息敏感性.csv','证券 名称 起始日 截止日 起始收市 期末收市 每股到手前现金_港元 价格收益_百分比 税前股息不再投资收益_百分比 差额_百分点 公告'.split(),cash_rows)
    return prices

if __name__=='__main__': calc()
