from fractions import Fraction as F
from pathlib import Path
from math import factorial
import csv,gzip
d=Path(__file__).resolve().parent
for h,line in zip((F(1,2),F(1,80),F(1,64)),(d/'phase.txt').read_text().splitlines()):
 re,im=map(F,[float.fromhex(v) for v in line.split()]);t=h/2
 for val,j in [(re,0),(-im,1)]:
    p=sum((-1)**(k//2)*t**k/factorial(k) for k in range(j,35,2))
    assert abs(p-val)+t**35/factorial(35)<F(1,10**15)
print('phase constants checked')
base=d.parent/'next-certs'
if not base.exists():base=d.parent/'turn-base/next-certs'
for tag,p in [('A',50),('B',25)]:
 rows=list(csv.DictReader((d/(tag+'.csv')).open()))
 candidate=base/f'horizon-front/D24_h05_p{p}.csv.gz'
 if not candidate.exists():candidate=d/f'D24_h05_p{p}.csv.gz'
 with gzip.open(candidate,'rt') as f:
    old={(r['theta'],r['d']):r for r in csv.DictReader(f)}
 diff=max(abs(F(a[k])-F(old[a['theta'],a['d']][k])) for a in rows for k in ['occupation','small_eigenvalue','discarded_weight'])
 print(tag,len(rows),'max archived deviation',float(diff))
