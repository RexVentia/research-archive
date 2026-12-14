"""Integer verification of the preparation-independent energy-moment obstruction."""
import csv,sys,math
from fractions import Fraction as F
from pathlib import Path
from cert import S,ROOT,OUT,box,read_rows,down,up,rtlo,rthi
def lift(coords,adversary):
    zl,zh,bl,bh,sl,sh=box(coords)
    side=1 if F(coords[0])<F(1,2) else -1
    if adversary and adversary[0]!='center':
        zl=zh=int(adversary[0]);bl=bh=int(adversary[1])
        sl=rtlo(S*S-zl**2-bl**2);sh=rthi(S*S-zl**2-bl**2)
    if side<0:zl,zh=-zh,-zl
    return ((bl,bh),(sl,sh),(zl,zh))
def cost(a,b):
    return F(sum(max(abs(l-h2),abs(h-l2))**2 for (l,h),(l2,h2) in zip(a,b)),8*S*S)
def check():
    rows=read_rows(ROOT)
    out=[]
    cases=list(csv.DictReader((OUT/'thresholds.csv').open()))
    refined=OUT/'thresholds_refined.csv'
    if refined.exists():
        cases.extend(csv.DictReader(refined.open()))
    for r in cases:
        name=r['obstruction_series'];d=int(r['d'])
        group=[row for row in rows if row[0]==name]
        for p in ('A','B'):
            prep=F(1,2) if p=='A' else F(1,4)
            pairs=[]
            for _,site,a,b in group:
                center=a if p=='A' else b
                point=(r[f'z{p}_num'],r[f'b{p}_num']) if site==d else None
                pairs.append(lift(center,point))
            assert pairs[0][2][0]*2>=-S
            shell=sum(cost(a,b) for a,b in zip(pairs,pairs[1:]))
            # π² < 10. Left arc angle ≤2π/3, 14 bonds. Two right arcs of 256 bonds.
            E0=F(10,252)+F(10,1024)+shell+F(1,1000)  # charge-compensation block
            curve=1+(1-2*prep)**2/(prep*(1-prep))
            low=2*E0+(prep*prep*curve/2+F(3,2)*prep)/256
            dmin=prep-E0
            high=F(3,2)*dmin-dmin*dmin
            goal=prep*(1-prep)
            assert E0<prep and low<goal<high
            out.append([r['metric'],r['fixed_A_millionths'],name,p,
                        F((shell*10**7).__ceil__(),10**7),F((E0*10**7).__ceil__(),10**7),
                        F((low*10**7).__ceil__(),10**7),F((high*10**7).__floor__(),10**7)])
    with (OUT/'energy_embedding.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['metric','fixed_A','series','preparation','shell_energy_upper','base_energy_upper','low_variance_upper','high_variance_lower']);w.writerows(out)
    for p in ('A','B'):
        t=[row for row in out if row[3]==p]
        print(p, 'E(shell), Ebase, Var_low, Var_high:', *(float(v) for v in [max(row[4] for row in t),max(row[5] for row in t),max(row[6] for row in t),min(row[7] for row in t)]))
if __name__=='__main__':check()
