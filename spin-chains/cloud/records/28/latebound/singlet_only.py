"""Sufficient condition from the A singlet frequency alone, using original B bounds."""
from pathlib import Path
from fractions import Fraction as F
import sys,csv
folder=Path(__file__).resolve().parent
sys.path.insert(0,str(folder.parent/'work24'))
import latecheck as lc
from decide import ceilD,sqrtb,phi,entropy
from cap_witness import dec
def main():
    A,B=lc.read(2),lc.read(1)
    with (folder/'singlet_only.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['t','singlet_probability_sufficient','A_center_singlet','B_entropy_lower','G_conditional_upper'])
        for time,prob in [('108.5','.038'),('111.5','.038'),('115','.037'),('118','.037')]:
            t=F(time);s=F(prob);er=lc.radius(B[t],t,1)
            lc.fine.radius=lambda *args:er
            blo=lc.fine.asym(B[t],114,50,24,pieces=256)[0]-2*entropy(ceilD(lc.localcut(t,24)))[1]
            rmax=sqrtb(1-4*s)[1]
            ahi=phi(F(0))[1]-phi(rmax)[0]
            y=F(A[t]['y24']);u=F(A[t]['u24'])
            assert ahi<blo
            line=(str(t),str(s),dec(y*(1-y)-u*u,False),dec(blo,False),dec(ahi-blo,True))
            print(*line);w.writerow(line)
if __name__=='__main__':main()
