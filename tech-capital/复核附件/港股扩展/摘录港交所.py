"""从港交所英文日报截取样本的两行价格原文与指数行，保存小型摘录供复核。"""
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import re
import requests

ROOT=Path(__file__).resolve().parent
DAYS=['2016-12-15','2023-09-28','2026-01-09','2026-06-12','2026-07-31','2026-10-30','2026-11-20']
CODES={'20':'0020.HK','100':'0100.HK','1357':'1357.HK','2158':'2158.HK','2513':'2513.HK','6682':'6682.HK'}

def collect(day):
    suffix=day[2:].replace('-','')
    url=f'https://www.hkex.com.hk/eng/stat/smstat/dayquot/d{suffix}e.htm'
    results=[]
    # 日报很大，只读股份区的前段。旧日报个别日期已从网页撤下。
    with requests.get(url,headers={'User-Agent':'Mozilla/5.0','Range':'bytes=0-750000'},
                      stream=True,timeout=(12,35)) as response:
        if response.status_code not in {200,206}: return []
        buf=bytearray()
        for block in response.iter_content(131072):
            buf.extend(block)
            if len(buf)>=750000: break
    lines=buf.decode('latin1').splitlines()
    for i,line in enumerate(lines[:-1]):
        match=re.match(r'^\s*(20|100|1357|2158|2513|6682)\s+([^\n]+?)\s+HKD\s+',line)
        if match:
            sentence=lines[i+1].strip()
            fields=sentence.replace(',','').split()
            if fields and re.fullmatch(r'\d+(\.\d+)?',fields[0]):
                results.append((day,CODES[match[1]],match[2].strip(),fields[0],url,line.strip(),sentence))
        elif re.search(r'\bHANG SENG INDEX\s+\d',line):
            nums=line.split('HANG SENG INDEX',1)[1].replace(',','').split()
            results.append((day,'^HSI','HANG SENG INDEX',nums[1],url,line.strip(),''))
    print(day,len(results),flush=True)
    return results

if __name__=='__main__':
    with ThreadPoolExecutor(4) as pool: records=list(pool.map(collect,DAYS))
    with (ROOT/'港交所日报摘录.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.writer(f);w.writerow(['日期','证券','当日名称','收市','港交所日报','原行1','原行2']);w.writerows(v for rec in records for v in rec)
