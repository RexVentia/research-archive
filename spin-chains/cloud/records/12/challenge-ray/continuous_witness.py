"""Use the rigorous site intervals and a local speed bound to enclose a time window."""
from fractions import Fraction as F
from pathlib import Path
import csv
from xxx_certificate import increasing_entropy, decimal_outward
def main():
    grid=10**7
    root=Path(__file__).resolve().parent
    output=[]
    for r in csv.DictReader((root/'certified_split.csv').open()):
        low,high,jlow=(F(r[k]) for k in ('gap_low','gap_high','diag_low'))
        eps=min(abs(low),abs(high))
        assert low*high>0 and jlow>0
        lo,hi=0,grid//2
        while hi-lo>1:
            k=(lo+hi)//2
            h=increasing_entropy(F(k,grid),F(k,grid))[1]
            if 4*h<eps and 2*h<jlow:lo=k
            else:hi=k
        eta=F(lo,grid);t=F(r['t'])
        output.append((int(r['d']),str(t),str(eta),decimal_outward(t-eta),decimal_outward(t+eta,True),-1 if high<0 else 1))
    with (root/'continuous_witness.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('d','center','certified_radius','time_lower','time_upper','gap_sign'));w.writerows(output)
    for x in output:print(x)
if __name__=='__main__':main()
