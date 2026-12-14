from gram_cert import *
from pathlib import Path
known={}
for fn in ['first_cells.csv','early_cells.csv','mid_cells.csv','outer_cells.csv','further_cells.csv']:
    for r in csv.DictReader((here/'next-time'/fn).open()):
        key=int(r['d']),F(r['from']);known[key]=max(known.get(key,-2),F(r['G_lower']))
for r in csv.DictReader((here/'extended_cells.csv').open()):known[int(r['site']),F(r['from'])]=F(r['G_lower'])
with (here/'gram_cells.csv').open('w') as f:
    w=csv.writer(f);w.writerow('site,from,to,G_lower,method'.split(','))
    for d,start in [(23,F(563,16)),(24,F(293,8)),(22,F(1075,16)),(21,F(501,8)),(20,F(923,16)),(25,F(16)),(26,F(16)),(27,F(16))]:
        t=start;low=F(2)
        while t<F(171,2):
            j=int(t*2);base=F(j,2);k=int((t-base)*16);v=known.get((d,t),F(-2));method='archived'
            if v<=0:
                v=check(d,base,k)[0];method='moments'
            if v<=0:
                bins=64;out=[fullgap(d,base,g,bins) for g in range(k*bins//8,(k+1)*bins//8)];v=min(out);method='amplitude_gram'
            if v<=0:break
            w.writerow([d,t,t+F(1,16),c.outlo(v),method]);low=min(low,v);t+=F(1,16)
        f.flush();print(d,str(t),c.outlo(low),c.outlo(v),flush=True)
