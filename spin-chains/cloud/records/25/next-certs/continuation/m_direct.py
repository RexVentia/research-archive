"""Direct two-copy component interpolation for the actual first positive m on d20."""
from gram import make,up,down,sqrtlo,sqrtup,root
from fractions import Fraction as F
from pathlib import Path
import csv,sys
sys.path.insert(0,str(root/'next-distance'))
from check import radius,source
import bell_sites as bell
def run():
    bins=64;n=8;grid=10**8;d=20;ws={}
    for p in [2,1]:
        for k in range(bins):
            weights,err=make(p,n,F(2*k+1,2*bins),2)
            ws[p,k]=weights,err
    rr={}
    for p in [2,1]:
        nn,s,db=source(p,False)
        for t,row in db.items():
            if not 55<=t<=74:continue
            e=radius(row,nn,s)
            if p==2:x,y=bell.mixed_coord(row,d,e)
            else:
                b=2*F(row[f'u{d}']);er=F(2,10**6);x,y=bell.arc_interval(max(F(0),b-er),min(F(1),b+er),e)
            rr[p,int(2*t)]=(down(x*x/4,grid),up(y*y/4,grid))
    with Path(__file__).with_name('m_direct.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('left','right','m_upper'))
        for it in range(116,141):
            for k in range(bins):
                mx=[]
                for p in [2,1]:
                    weights,err=ws[p,k];hi=err
                    for j,a in enumerate(weights):
                        l,h=rr[p,it-3+j];hi+=max(a*l,a*h)
                    half=F(1,4*bins)
                    # T -> √D by norm of projected two-copy, T -> |rho01| by one-qubit trace contraction.
                    speed=sqrtup((2 if p==2 else 1)*F(p,4)*(1-F(p,4)))
                    mx.append((sqrtup(hi)+speed*half)**2)
                l=F(it,2)+F(k,2*bins);h=l+F(1,2*bins);mup=up(sum(mx)-F(1,4),grid)
                w.writerow((l,h,float(mup)))
                if mup>=0:
                    print('m certainly strictly negative through',l,'failed upper bound',float(mup),flush=True);return
if __name__=='__main__':run()
