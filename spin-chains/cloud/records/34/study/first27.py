"""Earliest certified open crossing bracket, with no gaps in the positive-time prefix."""
import csv
from fractions import Fraction as F
from math import factorial
from retime import HERE,BASE,decimal,down,up,proof,choose
from windows import vol,sqrtb,mass,atanh_up,mixed_coord
from window_retest import common

def prior():
    # Rotated defects at >=d can only enter through hopping matrix element 1/2.
    # G is within 2*pi*(t/2)^d/d! of G(0); pi<22/7, g0>1/8.
    assert F(44,7)*F(9,2)**27/factorial(27)<F(1,8)
    stop=F(9)
    for filename in ('next-certs/continuation/first_new_27.csv','new25-run/prefix27_final.csv'):
        with (BASE/'input'/'prior'/filename).open() as f:
            for x in csv.DictReader(f):
                l=F(x.get('l',x.get('left')));r=F(x.get('r',x.get('right')))
                if r<=stop or F(x['G_lower'])<=0:continue
                assert l<=stop,(l,stop)
                stop=r
    assert stop==88
def curvature(t,u):
    caps=[]
    for p in (2,1):
        rs=[]
        for x in (t,u):
            e,name,row,_=choose(p,x,27)
            e+=(u-t)*sqrtb(F(p,4)*(1-F(p,4)))[1]/2
            c=mixed_coord(row,27,e)[0]
            rs.append(min(F(1),sqrtb(1-c*c)[1]+2*vol(114,27,u.__ceil__(),p)))
        caps.append(max(rs))
    a,b=caps
    if not (0<a<1 and 0<b<1):return None
    return up(mass(2)*atanh_up(a)+mass(1)*atanh_up(b)+atanh_up(a)/a)
def run():
    prior()
    t=F(88);v0=F(proof(t,27,F(0),192)[3]);nodes=[x for x in common(27) if 88<x<=105 and (120*x).denominator==1]
    with (HERE/'first27_prefix.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['left','right','G_lower'])
        for u in nodes:
            v1=F(proof(u,27,F(0),192)[3]);K=curvature(t,u);h=u-t
            if K is None:
                def lower(x):return v0-F(186603,100000)*x
            else:
                vertex=max(F(0),min(h,h/2-(v1-v0)/(h*K)))
                def lower(x):
                    b=min(vertex,x)
                    return max(v0+(v1-v0)*b/h-K*b*(h-b)/2,v0-F(186603,100000)*x)
            if lower(h)<F(1,10**7):
                n=0
                for k in range(1,1001):
                    if lower(h*k/1000)<=F(1,10**7):break
                    n=k
                stop=t+h*n/1000
                if stop>t:w.writerow([str(t),str(stop),decimal(down(lower(stop-t)))])
                print('positive prefix reached',stop,float(stop));return
            w.writerow([str(t),str(u),decimal(down(lower(h)))]);f.flush()
            t=u;v0=v1
        print('positive prefix reached',t,float(t))
if __name__=='__main__':run()
