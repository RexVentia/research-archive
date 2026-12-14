"""Replay the missing 1/32 nodes to test continuous positivity through the 108.25 minimum."""
import csv
import importlib.util
import sys
from fractions import Fraction as F
from functools import cache

from certify_high28 import advance_radius
from forward28 import HERE, WORK
from high28 import RANK, STEPS, step
from improve50 import single_thread
from spherical28 import bound
from transfer100 import transferred_radius
from watch28 import anchor_path, rows


def evolve(p):
    single_thread()
    import numpy as np
    from dress_readout import readout
    path=WORK/'large/work/refined/evolve.py'
    sys.argv=[str(path),str(p),'114',str(STEPS),str(RANK),'100','135']
    spec=importlib.util.spec_from_file_location('valley_engine',path)
    engine=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(engine)
    with np.load(anchor_path(p,106)) as z:
        start,inc,disc=map(int,z['bookkeeping'])
        engine.a=[z[f'site_{j}'] for j in range(114)]
    assert start==106*STEPS
    previous=rows(p)
    with ((HERE/f'valley_{p}.csv').open('w',newline='') as f,
          (HERE/f'dress110_{p}.csv').open('w',newline='') as g,
          (HERE/f'dense110_{p}.csv').open('w',newline='') as h):
        w=csv.writer(f)
        dress=csv.writer(g)
        dense=csv.writer(h)
        fields=['t','range_error','discard_error','y28','u28']
        w.writerow(fields)
        dense.writerow(fields)
        dress.writerow(['t',*(f'{axis}_{k}' for axis in 'XYZ' for k in ('x','dx','ex','edx'))])
        for i in range(start+1,110*STEPS+STEPS//2+1):
            inc,disc=step(engine,inc,disc)
            t=F(i,STEPS)
            if t<107:
                continue
            data=engine.read_profile()
            values=(F(inc,10**13),F(disc,10**13),data[56],data[57])
            if (t*4).denominator==1:
                ref=previous[t]
                assert values==(F(ref['range_error']),F(ref['discard_error']),float(ref['y28']),float(ref['u28']))
            if t==108:
                with np.load(anchor_path(p,108)) as z:
                    assert all(np.array_equal(a,z[f'site_{j}']) for j,a in enumerate(engine.a))
            w.writerow((t,*values))
            f.flush()
            if t>=110:
                obs=readout({f'site_{j}':a for j,a in enumerate(engine.a)},28)
                dense.writerow((t,*values))
                dress.writerow([t,*(v for axis in 'XYZ' for v in obs[axis])])
                g.flush()
                h.flush()


def verify():
    sys.path.insert(0,str(WORK/'continuation'))
    import prefix as old
    data={}
    for p in (1,2):
        with (HERE/f'valley_{p}.csv').open() as f:
            data[p]={F(r['t']):r for r in csv.DictReader(f)}
    times=sorted(data[1].keys() & data[2].keys())
    assert times[0]==107 and all(u-t==F(1,32) for t,u in zip(times,times[1:]))

    @cache
    def node(p,t):
        r=data[p][t]
        e=advance_radius(old,p,transferred_radius(p),r,100,t,STEPS,True)
        assert 0<e<F(1,10)
        v=old.cf.volume(114,28,t,p)
        value=bound(r,e,p==1)
        pad=old.cf.entropy_padding(r,p,28,e,v)
        det=old.node(r,28,e)[1][0]-v
        return old.down((value if p==2 else -value)-pad),old.down(det)

    def lower(t):
        return node(2,t)[0]+node(1,t)[0]

    def bloch(p,t,u):
        det=min(node(p,t)[1],node(p,u)[1])-old.dd(2,F(p,4),'D')*(u-t)**2/8
        assert 0<det<F(1,4)
        return old.sqrtb(1-4*det)[1]

    with (HERE/'valley_cells.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['left','right','covered_to','G0_lower','G1_lower','rA_upper','rB_upper','K_upper','G_lower'])
        for t,u in zip(times,times[1:]):
            g0,g1=lower(t),lower(u)
            a,b=bloch(2,t,u),bloch(1,t,u)
            assert 0<a<1 and 0<b<1
            fa,fb=old.atanh_up(a),old.atanh_up(b)
            k=old.up(old.mass(2)*fa+old.mass(1)*fb+fa/a)
            h=u-t
            def minimum(x):
                return old.minimum(t,u,g0,g1,x,k)
            x=h
            if minimum(h)<=F('1e-7'):
                yes,no=0,10000
                while no-yes>1:
                    mid=(yes+no)//2
                    if minimum(h*F(mid,10000))>F('1e-7'):
                        yes=mid
                    else:
                        no=mid
                x=h*F(yes,10000)
            w.writerow([t,u,t+x,old.decimal(g0),old.decimal(g1),old.decimal(old.up(a)),
                        old.decimal(old.up(b)),old.decimal(k),old.decimal(minimum(x))])
            f.flush()
            if x<h:
                break
    print('contiguous endpoint',t+x,float(t+x))


if __name__=='__main__':
    if sys.argv[1]=='verify':
        verify()
    else:
        evolve(int(sys.argv[1]))
