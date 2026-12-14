"""Positive, finite-bandwidth time kernel applied to the original entropy difference.
Weights and all final sign checks use rational bounds. Frequency units match dimensionless time.
"""
from windows import *
from math import factorial
L=F(186603,100000); LN2=F(693148,10**6)
@cache
def sinc6(x):
    assert 0<=x<=3
    even=sum((-1)**k*x**(2*k)/factorial(2*k+1) for k in range(15))
    odd=even-x**30/factorial(31)
    return max(F(0),odd)**6,min(F(1),even)**6

def calc(d,center,half,inc,pieces):
    alpha=F(3)/half;l,r=center-half,center+half
    common=set.intersection(*(set().union(*(set(t for t,row in z[2].items() if f'u{d}' in row and not (z[0]=='init' and t>82)) for z in sources(p,inc))) for p in (2,1)))
    ts=sorted(t for t in common if l<=t<=r and ((120 if inc else 20)*t).denominator==1)
    assert ts[0]==l and ts[-1]==r and max(u-t for t,u in zip(ts,ts[1:]))<=F(1,2)
    nd={t:single(2,t,d,pieces,inc)[1]-single(1,t,d,pieces,inc)[0] for t in ts}
    # sinc^6 is monotone for 0<=|alpha(t-center)|<=3, and integral over R is 11*pi/(20 alpha).
    total=F(0);N=10**15
    def up(x):return F((x*N).__ceil__(),N)
    for t,u in zip(ts,ts[1:]):
        h=u-t;K=lower_curvature(t,u,d,inc);g,w=nd[t],nd[u];sub=4
        for i in range(sub):
            a,b=F(i,sub),F(i+1,sub);x,y=t+h*a,t+h*b
            high=min(g+L*h*b,w+L*h*(1-a))
            if K is not None:
                mid=min(b,max(a,F(1,2)))
                high=min(high,max((1-a)*g+a*w,(1-b)*g+b*w)+K*h*h*mid*(1-mid)/2)
            zr=alpha*max(abs(x-center),abs(y-center));zl=alpha*max(F(0),x-center,center-y)
            weight=sinc6(zr)[0] if high<=0 else sinc6(zl)[1]
            total+=up((y-x)*weight*high)
    mass_lo=F(11,20)*F(314159,100000)/alpha;mass_hi=F(11,20)*F(314160,100000)/alpha
    tail_mass=F(2,5)/(alpha*3**5);eta=tail_mass/mass_lo
    raw=total+LN2*tail_mass;G=raw/(mass_hi if raw<0 else mass_lo)
    # G_M differs by <=1/(4M), as does the full-state reconstruction from the truncated band integral.
    smallest=next((M for M in range(1,6001) if G+F(1,2*M)+LN2*eta<0),0)
    cheb=next((m for m in range(1,1001) if G+F(4,(2*m+1)**2)+LN2*eta<0),0)
    return [d,str(center),str(half),str(6*alpha),len(ts),cf.core.outward(eta,True,10**10),cf.core.outward(G,True),smallest,cheb]
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('tag');parser.add_argument('source',choices=('new','old'))
    parser.add_argument('windows',nargs='+');parser.add_argument('--pieces',type=int,default=36)
    args=parser.parse_args();tag=args.tag;inc=args.source=='new';tasks=[v.split(',') for v in args.windows]
    with (OUT/f'spectrum_{tag}.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['d','center','halfwidth','max_energy_difference','nodes','leakage_upper','filtered_G_upper','sufficient_order','sufficient_chebyshev_order']);
        for d,t,h in tasks:
            o=calc(int(d),F(t),F(h),inc,args.pieces);w.writerow(o);f.flush();print(o,flush=True)
