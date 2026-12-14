"""Positive signs attainable at d=24 under the independent certified center radii, even with exact populations and phases."""
from pathlib import Path
from fractions import Fraction as F
import sys,csv
from math import isqrt
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'work24'))
from latecheck import read,radius
from decide import phi,sqrtb
witness={F('108.5'):('0.926550','0.903783'), F('111.5'):('0.926353','0.906473'), F('115'):('0.927330','0.911122'),F(118):('0.927279','0.912620')}
def rowbound(row,p,t,s):
    e=radius(row,t,p)
    eps=F(2,10**6)
    a=abs(1-2*F(row['y24']));b=2*F(row['u24']);bp=F(s)
    al,ah,bl,bh=a-eps,a+eps,b-eps,b+eps
    # Same unknown true a and same transverse direction; bp has six exact decimals.
    cp=sqrtb(1-ah*ah-bp*bp)[0];c=sqrtb(1-ah*ah-bh*bh)[0]
    db=max(abs(bl-bp),abs(bh-bp))
    dc=db*(bh+bp)/(c+cp)
    f=sqrtb(1-(db*db+dc*dc)/4)[0]
    dist=sqrtb(2-2*f)[1]
    assert dist<e
    r0=sqrtb(al*al+bp*bp)[0];r1=sqrtb(ah*ah+bp*bp)[1]
    return [dist,e,phi(ah)[0]-phi(r0)[1],phi(al)[1]-phi(r1)[0]]
def dec(x,ceil):
    d=10**9; n= -((-x*d).__floor__()) if ceil else (x*d).__floor__()
    return ('-' if n<0 else '')+str(abs(n)//d)+'.'+str(abs(n)%d).zfill(9)
def main():
    rs=[read(2),read(1)]
    with (folder/'cap_witness.csv').open('w') as out:
        w=csv.writer(out);w.writerow(('t','bA_trial','bB_trial','dA_upper','radius_A_lower','dB_upper','radius_B_lower','G_lower','G_upper'))
        for t,bt in witness.items():
            a,b=[rowbound(r[t],p,t,s) for r,p,s in zip(rs,(2,1),bt)]
            lo=a[2]-b[3];hi=a[3]-b[2];assert lo>0
            line=[str(t),*bt,dec(a[0],True),dec(a[1],False),dec(b[0],True),dec(b[1],False),dec(lo,False),dec(hi,True)]
            print(*line);w.writerow(line)
if __name__=='__main__':main()
