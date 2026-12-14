"""Certify continuous positive ordering by calibrated time-shifted density interpolation."""
import csv,sys,math,functools
from pathlib import Path
from fractions import Fraction as F
from gram import make,root,sqrtlo,sqrtup,down,up
sys.path.insert(0,str(root/'next-time'))
from first_wait import node,entropy,Fdet
from check import source,radius
SCALE=10**7
A=32 # subdivide a half unit into 32 closed subintervals
NODES=8
def main():
    dbs=[source(p,False) for p in (2,1)]
    ws={}
    for p in (2,1):
        for c in (1,2):
            for k in range(A):
             for sh in range(1):
                weights,err=make(p,NODES,F(2*k+1,2*A),c,sh)
                ws[p,c,k,sh]=[int(w*SCALE) for w in weights],int(up(err,SCALE)*SCALE)
    # Node channels 0 for occupation and 1 for determinant.
    rads=[{t:radius(row,n,s) for t,row in db.items()} for n,s,db in dbs]
    for d in [20]:
        channels=[]
        for (n,s,db),rad in zip(dbs,rads):
            channels.append({int(2*t):[[int(down(lo,SCALE)*SCALE),int(up(hi,SCALE)*SCALE)] for lo,hi in node(db[t],d,e)] for t,e in rad.items()})
        best=1.0
        fname=Path(__file__).with_name(f'm_nonpositive_{d}.csv')
        with fname.open('w',newline='') as f:
            w=csv.writer(f);w.writerow(('d','l','r','minus_m_lower'))
            for it in range(116,135):
                sh=max(0,it+NODES//2-176)
                valid=True
                for k in range(A):
                    # At center store interval for y,D of each tilt. MS energy deviations are exact.
                    vals=[]
                    for p,data in zip((2,1),channels):
                        rr=[]
                        for c in (1,2):
                            weights,err=ws[p,c,k,sh]
                            need=[data[it+z-sh][c-1] for z in range(1-NODES//2,NODES//2+1)]
                            mn=F(sum(min(a*l,a*h) for a,(l,h) in zip(weights,need)),SCALE**2)-F(err,SCALE)
                            mx=F(sum(max(a*l,a*h) for a,(l,h) in zip(weights,need)),SCALE**2)+F(err,SCALE)
                            # exact energy speed applies to all original sites and their two-copy singlet observables
                            half=F(1,4*A)
                            sd=sqrtup(c*F(p,4)*(1-F(p,4)))
                            if c==1:
                                mn=max(0,mn-sd*half);mx=min(1,mx+sd*half)
                            else:
                                mn=max(F(0),sqrtlo(max(0,mn))-sd*half)**2
                                mx=min(F(1,4),(sqrtup(max(0,mx))+sd*half)**2)
                            rr.append((down(mn,SCALE),up(mx,SCALE)))
                        vals.append(rr)
                    (ya,ma),(yb,mb)=vals
                    al=min(entropy(x)[0] for x in ya)-Fdet(ma[1])[1]
                    bh=(entropy(F(1,2))[1] if yb[0]<=F(1,2)<=yb[1] else max(entropy(x)[1] for x in yb))-Fdet(mb[0])[0]
                    yopt=min(max(F(1,2),yb[0]),yb[1])
                    g=down(F(1,4)-ma[1]-yopt*(1-yopt)+mb[0],SCALE)
                    left=F(it,2)+F(k,2*A);right=left+F(1,2*A)
                    w.writerow((d,left,right,float(g)))
                    if g<=0:
                        print(d,'positive through',left,'weakest positive',best,flush=True);valid=False;break
                    best=min(best,float(g))
                if not valid:break
if __name__=='__main__':main()
