"""Enclose the two finite-copy window moments, permitting an arbitrary positive weight on V.
At each node, use intervals for W(1/3) and W(1); square bounds and sums enclose common-time products.
"""
from fractions import Fraction as F
from functools import cache
from pathlib import Path
import csv
import order_cert as oc
oc.SHARPEN=True
from order_cert import cap,up,down,decimal,sqrtb
def interval(a,b,k,c):
    # W(c) = [(u_A/(1-cs_A))-(u_B/(1-cs_B))]*(1-cs_A)*(1-cs_B)
    dl,dh=a[k][0]-b[k][1],a[k][1]-b[k][0]
    fl,fh=(1-c*a[4][1])*(1-c*b[4][1]),(1-c*a[4][0])*(1-c*b[4][0])
    prods=[d*f for d in (dl,dh) for f in (fl,fh)]
    return down(min(prods)),up(max(prods))
def direct(a,b,k0,k1):
    # k0*W0 + k1*(u_A*s_B-u_B*s_A) as a single low-degree polynomial.
    def product(x,y):
        vals=[t*(k0+k1*z) for t in x for z in y]
        return min(vals),max(vals)
    l,r=product(a[0],b[4]);h,j=product(b[0],a[4])
    return l-j,r-h
def run():
    out=[]
    ts=[F(133)+F(i,24) for i in range(49)]
    for d in range(18,29):
        ss=[]
        for t in ts:
            a,b=[cap(p,t,d,F(1,48),48) for p in (2,1)]
            u=interval(a,b,5,F(1,3));v=interval(a,b,1,F(1))
            ss.append((u,v,a,b))
        # Voronoi weights: endpoint cells have half the length on [133,135].
        weights=[F(1,96)]+[F(1,48)]*47+[F(1,96)]
        assert sum(weights)==1
        best=None
        for k in range(1,101):
            beta=F(k,20)
            av=F(0);sq=F(0)
            for w,(u,v,a,b) in zip(weights,ss):
                hi=min(u[1]+beta*v[1],direct(a,b,1+beta,-F(1,3)-beta)[1])
                lo1,hi1=direct(a,b,1-beta,beta-F(1,3))
                lo1=max(lo1,u[0]-beta*v[1]);hi1=min(hi1,u[1]-beta*v[0])
                assert lo1<=hi1
                av+=w*hi;sq+=w*max(abs(lo1),abs(hi1))**2
            gap=up(av+sqrtb(sq)[1])
            if best is None or gap<best[0]:best=(gap,beta,up(av),up(sq))
        out.append([d,str(best[1]),decimal(best[2]),decimal(best[3]),decimal(best[0]),decimal(max(u[1] for u,v,a,b in ss)),decimal(max(v[1] for u,v,a,b in ss))])
    with Path(__file__).with_name('four_copy.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['d','beta','mean_U_plus_betaV_upper','squared_difference_mean_upper','signed_sum_plus_sqrt_upper','U_pointwise_upper','V_pointwise_upper']);w.writerows(out)
if __name__=='__main__':run()
