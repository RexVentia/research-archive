"""A single exact readout on preparation B sufficient for a d=24 reversal."""
import csv
from pathlib import Path
from fractions import Fraction as F
import sys
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'work24'))
import latecheck as lc
from decide import phi,sqrtb,entropy,ceilD
from cap_witness import dec
targets={'108.5':'0.916','111.5':'0.918','115':'0.921','118':'0.923'}
def main():
    A,B=lc.read(2),lc.read(1)
    with (folder/'single_observable.csv').open('w') as f:
        wr=csv.writer(f);wr.writerow(['t','bB_sufficient','matching_Bell_expectation','center_bB','aB_lower','A_entropy_upper_infinite','G_conditional_upper'])
        for v,beta in targets.items():
            t=F(v);beta=F(beta);eps=F(2,10**6)
            rA=lc.radius(A[t],t,2);rB=lc.radius(B[t],t,1)
            cut=lc.localcut(t,24)
            lc.fine.radius=lambda *args:rA
            upperA=lc.fine.asym(A[t],114,50,24,pieces=256)[1]+2*entropy(ceilD(cut))[1]
            a0=abs(1-2*F(B[t]['y24']))
            a=max(F(0),a0-eps-2*rB-2*cut)
            r=sqrtb(a*a+beta*beta)[0]
            g=upperA-(phi(a)[0]-phi(r)[1]);assert g<0
            row=[str(t),str(beta),str(beta**2/2),dec(2*F(B[t]['u24']),False),dec(a,False),dec(upperA,True),dec(g,True)]
            print(*row);wr.writerow(row)
if __name__=='__main__':main()
