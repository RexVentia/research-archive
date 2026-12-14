"""Select strongest sampled upper enclosures, also save direct unlocalized checks."""
import csv,math,sys
from fractions import Fraction as F
from pathlib import Path
import decide as q
from local_bounds import strang,local_strang,verify_commutators
folder=Path(__file__).parent
from multiprocessing import Pool
def h(z):return -z*math.log(z)-(1-z)*math.log1p(-z) if 0<z<1 else 0
def ca(r,d):
    y=float(r[f'y{d}']);u=float(r[f'u{d}'])
    z=(1-math.sqrt((1-2*y)**2+4*u*u))/2
    return h(y)-h(z)
def outward(x,up,places=7):
    g=10**places;n=-((-x.numerator*g)//x.denominator) if up else x.numerator*g//x.denominator
    return f'{"-" if n<0 else ""}{abs(n)//g}.{abs(n)%g:0{places}d}'
def trial(args):
    mode,n,s,rank,d,t=args
    q.strang=strang if mode=='whole' else local_strang
    lo,hi,ea,eb=q.test(n,s,rank,d,t)
    return mode,n,s,rank,d,t,lo,hi,ea,eb
def main():
    verify_commutators();tasks=[]
    for n,s,rank in [(70,112,32),(92,136,36)]:
        a,b=[q.rows(p,n,s,rank) for p in (2,1)]
        av=set(a)&set(b)
        for d in range(15,17 if n==70 else 23):
            ts=sorted((t for t in av if t>=40),key=lambda t: ca(a[t],d)-ca(b[t],d)+1.4*sum(float(a[t][f])+float(b[t][f]) for f in ['range_error','discard_error'])+.00065*float(t))[:5]
            tasks.extend((mode,n,s,rank,d,t) for mode in ('whole','local') for t in ts)
    best={}
    for value in map(trial,tasks):
        mode,n,s,rank,d,t,lo,hi,ea,eb=value
        k=mode,n,d
        if k not in best or hi<best[k][7]:best[k]=value
    with (folder/'certificates.csv').open('w') as f:
        w=csv.writer(f);w.writerow(('split_bound','N','steps_per_unit','rank','d','theta','G_lo','G_hi','error_A','error_B'))
        for row in best.values():
            mode,n,s,rank,d,t,lo,hi,ea,eb=row
            w.writerow([mode,n,s,rank,d,t,outward(lo,False),outward(hi,True),outward(ea,True),outward(eb,True)])
            if hi<0:print(mode,n,d,t,outward(hi,True),flush=True)
if __name__=='__main__':main()
