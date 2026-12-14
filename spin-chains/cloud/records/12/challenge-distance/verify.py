"""Enclose entropy differences of two rounded polynomials using exact integer moments."""
import argparse
from collections import defaultdict
import csv
from fractions import Fraction as F
from pathlib import Path
from xxx_certificate import sqrt_bounds, increasing_entropy, decimal_outward

def enclosure(moments, p):
    vals=defaultdict(int); w=4*p*(1-p)
    radii={int(r['error_grid']) for r in moments}
    assert len(radii)==1
    error=F(radii.pop(),2**46); assert error<F(1,2)
    for r in moments:
        k=int(r['n'])
        for key in ('mass','occ','wr','wi'):vals[key]+=w**k*int(r[key])
    mass=vals['mass']
    occ,wr,wi=(vals[key]/mass for key in ('occ','wr','wi'))
    z=p*(1-occ)+(1-p)*occ+w*wr
    r2=(1-2*occ)**2+4*w*(wr**2+wi**2)
    a=abs(1-2*z); blo,bhi=sqrt_bounds(r2-a*a)
    assert r2<=1
    # Trace distance <= error gives a Bloch-vector perturbation <=2*error.
    def corner(a,b):
        rlo,rhi=sqrt_bounds(a*a+b*b)
        assert rlo<=1
        u=increasing_entropy((1-a)/2,(1-a)/2)
        v=increasing_entropy(max(F(0),(1-rhi)/2),(1-rlo)/2)
        return u[0]-v[1],u[1]-v[0]
    lower=corner(max(F(0),a-2*error),max(F(0),blo-2*error))[0]
    ah,bh=min(F(1),a+2*error),min(F(1),bhi+2*error)
    if ah*ah+bh*bh<=1:
        upper=corner(ah,bh)[1]
    else:
        u=min(z,1-z)
        rlo,rhi=sqrt_bounds(r2)
        b1=increasing_entropy(max(F(0),u-error),min(F(1,2),u+error))
        b2=increasing_entropy(max(F(0),(1-rhi)/2-error),min(F(1,2),(1-rlo)/2+error))
        upper=b1[1]-b2[0]
    # Fidelity contraction controls the three-vector (a,b,c), c=sqrt(1-|r|^2).
    # It is at Euclidean distance <=2*error from the computed three-vector.
    # In coordinates (a,c), C=f(a)-f(sqrt(1-c*c)) decreases in both arguments.
    c0,c1=sqrt_bounds(1-r2)
    def face(a,c):
        rl,rh=sqrt_bounds(1-c*c)
        da=increasing_entropy((1-a)/2,(1-a)/2)
        st=increasing_entropy(max(F(0),(1-rh)/2),max(F(0),(1-rl)/2))
        return da[0]-st[1],da[1]-st[0]
    width=2*error
    amin,amax=max(F(0),a-width),min(F(1),a+width)
    pieces=10
    lows=[]; highs=[]
    for i in range(pieces):
        al=amin+(amax-amin)*i/pieces;ah=amin+(amax-amin)*(i+1)/pieces
        delta_a=max(F(0),al-a,a-ah)
        dc=sqrt_bounds(max(F(0),width**2-delta_a**2))[1]
        cl=max(F(0),c0-dc); ch=min(F(1),c1+dc)
        lows.append(face(ah,ch)[0]);highs.append(face(al,cl)[1])
    lower=max(lower,min(lows));upper=min(upper,max(highs))
    assert lower<=upper
    return lower,upper,error

def read(path):
    out=defaultdict(list)
    with path.open() as f:
        for r in csv.DictReader(f):out[(int(r['step']),int(r['d']))].append(r)
    return out

def main():
    px=argparse.ArgumentParser()
    px.add_argument('--tilt4',type=Path,default=Path('train_p4.csv'))
    px.add_argument('--tilt2',type=Path,default=Path('train_p2.csv'))
    px.add_argument('--output',type=Path,default=Path('new_distances.csv'))
    args=px.parse_args()
    a,b=read(args.tilt4),read(args.tilt2)
    with args.output.open('w',newline='') as out:
        wr=csv.writer(out);wr.writerow(('theta','distance','error_A','error_B','gap_lo','gap_hi'))
        for s,d in sorted(set(a)&set(b)):
            alo,ahi,ea=enclosure(a[s,d],F(1,2));blo,bhi,eb=enclosure(b[s,d],F(1,4))
            lo,hi=alo-bhi,ahi-blo
            row=(str(F(s,4)),d,decimal_outward(ea,True,9),decimal_outward(eb,True,9),decimal_outward(lo),decimal_outward(hi,True))
            wr.writerow(row);print(*row)
if __name__=='__main__':main()
