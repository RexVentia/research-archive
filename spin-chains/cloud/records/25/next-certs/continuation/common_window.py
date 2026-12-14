"""Common continuous negative interval using the independent energy speed of each tilt."""
from fractions import Fraction as F
from pathlib import Path
import csv,sys
from echo_witness import bounds,entropy,ceilD
from continue_witness import fine,errors
from gram import sqrtup
def node(t,half,d,n):
    assert t+half<=101 and d<=24
    r=4*entropy(ceilD(F(1,10**11)))[1]
    z=[]
    for p in [2,1]:
        row,parts=errors(p,t,True);q=F(p,4)
        radius=sum(parts)+F(1,10**12)+half*sqrtup(q*(1-q))
        fine.radius=lambda rr,nn,ss:radius
        z.append(fine.asym(row,114,60,d,pieces=n))
    lo=z[0][0]-z[1][1]-r;hi=z[0][1]-z[1][0]+r
    return (d,str(t),str(half),float(F((lo*10**8).__floor__(),10**8)),float(F((hi*10**8).__ceil__(),10**8)))
if __name__=='__main__':
    with Path(__file__).with_name('common_window.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(('d','center','half_width','G_lower','G_upper'))
        for d in range(19,24):
            r=node(F(195,2),F(1,512),d,240);print(*r,flush=True);w.writerow(r)
