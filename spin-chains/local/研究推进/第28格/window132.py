"""Enclose G_28 on each real-time cell covered by the 133.5 checkpoint replay."""
import csv
import sys
from fractions import Fraction as F
from functools import cache

from certify_high28 import advance_radius
from forward28 import HERE, WORK
from high28 import STEPS
from transfer100 import transferred_radius
from spherical28 import bound


def main():
    sys.path.insert(0,str(WORK/'continuation'))
    import prefix as old
    data={}
    times=[132+F(j,32) for j in range(49)]
    for p in (1,2):
        with (HERE/f'dense132_{p}.csv').open() as f:
            data[p]={F(r['t']):r for r in csv.DictReader(f)}
        assert sorted(data[p])==times

    @cache
    def node(p,t):
        r=data[p][t]
        e=advance_radius(old,p,transferred_radius(p),r,100,t,STEPS,True)
        assert 0<e<F(1,10)
        v=min(old.cf.volume(114,28,t,p,b=b) for b in (6,7,8))
        pad=old.cf.entropy_padding(r,p,28,e,v)
        det=old.node(r,28,e)[1][0]-v
        value=bound(r,e,p==2)
        endpoint=old.up(value+pad) if p==2 else old.down(value-pad)
        return endpoint,old.down(det)

    def upper(t):
        return node(2,t)[0]-node(1,t)[0]

    def bloch(p,t,u):
        det=min(node(p,t)[1],node(p,u)[1])-old.dd(2,F(p,4),'D')*(u-t)**2/8
        assert 0<det<F(1,4)
        return old.sqrtb(1-4*det)[1]

    with (HERE/'window132.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['left','right','G0_upper','G1_upper','rA_upper','rB_upper','K_upper','G_upper','mean_upper'])
        for t,u in zip(times,times[1:]):
            g0,g1=upper(t),upper(u)
            a,b=bloch(2,t,u),bloch(1,t,u)
            assert 0<a<1 and 0<b<1
            fa,fb=old.atanh_up(a),old.atanh_up(b)
            k=old.up(old.mass(2)*fa+old.mass(1)*fb+F(3,4)*fb/b)
            h=u-t
            x=max(F(0),min(h,h/2+(g1-g0)/(h*k)))
            peak=g0+(g1-g0)*x/h+k*x*(h-x)/2
            mean=(g0+g1)/2+k*h*h/12
            w.writerow([t,u,*[old.decimal(old.up(z)) for z in (g0,g1,a,b,k,peak,mean)]])
            f.flush()


if __name__=='__main__':
    main()
