"""Strict alternating sign witnesses of the actual entropy difference, near the field."""
from pathlib import Path
from fractions import Fraction as F
import csv,sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'next-distance'))
import check as ck
from fine import asym
def source(p):
    path=here.parent/'next-shell'/f'run_{p}_72_144_36.csv'
    return {F(r['t']):dict(r,p=F(p,4)) for r in csv.DictReader(path.open())}
def main():
    a,b=source(2),source(1)
    header=('d','theta','G_lower','G_upper')
    with (here/'near_end_nodes.csv').open('w',newline='') as f,(here/'near_end_alternations.csv').open('w',newline='') as sel:
        w=csv.writer(f);w.writerow(header);pick=csv.writer(sel);pick.writerow(header)
        for d in range(4):
            # G(0)=log 2-h(1/4), positive and between the following rational endpoints.
            seq=[(F(0),F(130811,1000000),F(130813,1000000))]
            for t in sorted(a.keys()&b.keys()):
                al,ah=asym(a[t],72,144,d,pieces=60);bl,bh=asym(b[t],72,144,d,pieces=60)
                seq.append((t,al-bh,ah-bl))
            sign=1;best=seq[0];chosen=[]
            for t,l,h in seq:
                w.writerow([d,str(t),ck.outlo(l),ck.outhi(h)])
                s=1 if l>0 else (-1 if h<0 else 0)
                if not s:continue
                if s!=sign:
                    chosen.append(best);best=(t,l,h);sign=s
                elif (s==1 and l>best[1]) or (s==-1 and h<best[2]):best=(t,l,h)
            chosen.append(best)
            for t,l,h in chosen:pick.writerow((d,str(t),ck.outlo(l),ck.outhi(h)))
            print(d,len(chosen)-1,[(str(t),round(float(l if l>0 else h),5)) for t,l,h in chosen],flush=True)
if __name__=='__main__':main()
