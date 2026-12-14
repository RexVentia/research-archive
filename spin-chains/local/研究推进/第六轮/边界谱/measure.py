"""Summarize the pre-existing fifth-round windows."""
from pathlib import Path
import math,csv
D=Path(__file__).resolve().parent
with (D/'windows.csv').open('w',newline='') as h:
    out=csv.writer(h)
    out.writerow('file t lo hi d0 d1 M X2 Im2 overlap loss_u loss_v point_bound'.split())
    for file in sorted(D.glob('cross_*.csv')):
        with file.open() as f:
            rows=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
        for t in range(25,151,25):
            for lo,hi in [(1.2,1.6),(1.45,1.7),(1.6,1.85)]:
                a=[r for r in rows if r['t']==t and lo<=(r['d']+.5)/math.sqrt(t)<=hi]
                if not a:continue
                r=a[0]
                rec=[file.stem,t,lo,hi,int(r['d']),int(a[-1]['d']),*(sum(v[k] for v in a)/len(a) for k in ['M','X2','Im2']),math.hypot(r['overlap_re'],r['overlap_im']),r['loss_u'],r['loss_v']]
                bound=[]
                for v in a:
                    err=abs(v['overlap_re'])+abs(v['overlap_im'])
                    b=max(0,abs(math.sqrt(v['X2'])-math.sqrt(v['Im2']))-err)**2/(1-rec[9]**2)
                    assert b<=v['M']+1.e-10
                    bound.append(b)
                rec.append(sum(bound)/len(bound))
                out.writerow(rec)
                if lo==1.45 and t in (100,150):print(*rec)
