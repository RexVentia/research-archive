"""Recompute d=28 using the refined trajectory radius, Q moments and collar kernel."""
import csv
from fractions import Fraction as F
from functools import cache
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
SECOND = HERE.parent
OLD = SECOND.parent/'第28格'
sys.dont_write_bytecode = True
sys.path[:0] = [str(OLD),str(SECOND/'半径'),str(SECOND/'回波')]
from dress_certificate import advance_radius, destination, np, old, readout, rotation, transferred_radius, upper
from dress_operators import second_bound
from dress_window import curvature
from improve50 import getrow
from spherical28 import bound
from charge import matrices, moments
from radius_credit import credit135, distance_credit, early_credit, extra_credit
from volume import volume


def lower(x):
    return old.decimal(old.down(x))


def root(x):
    return old.sqrtb(x)[1]


def totals(row):
    assert all(0 < F(row[key]) < F('.09') for key in ('range_error','discard_error'))


def credit(p,t):
    return early_credit()+distance_credit(p)+extra_credit(50*36+(t-100)*32)


@cache
def check_history(p):
    assert credit(p,F(135)) == credit135(p)
    source = old.PRIOR/'next-certs/next-shell'
    for steps,rank,t in ((144,36,40),(192,48,50)):
        totals(getrow(source/f'run_{p}_72_{steps}_{rank}.csv',t))
    totals(getrow(OLD/f'improve50_{p}.csv',100))
    totals(getrow(OLD/f'high28_{p}.csv',135))


@cache
def true_double(p):
    # (Q-mean)^2 Omega has support on the first six sites.
    probability = F(p,4)
    mean,second = moments(probability)
    fourth = F(0)
    for k in range(7):
        _,q,_ = matrices(6,k)
        centered = q.astype(object)/F(8)-np.eye(len(q),dtype=int)*mean
        v = centered@centered.sum(axis=1)
        fourth += (v@v)*probability**k*(1-probability)**(6-k)
    assert fourth == {2:F(239,256),1:F(429,512)}[p]
    return 2*(root(fourth)+second-mean*mean)


def center(info,alpha,e,p):
    xyz = []
    errors = []
    for axis in 'XYZ':
        x,dx,ex,edx = info[axis]
        xyz.append(x+alpha*dx)
        errors.append(ex+alpha*edx)
    x,y,z = xyz
    double = min(second_bound(),true_double(p)+2*e*second_bound())
    delta = root(sum(v*v for v in errors))+double*alpha**2/2
    limit = root(x*x+y*y+z*z)+delta
    assert limit < 1
    cost = delta/(2*old.sqrtb(1-limit**2)[0])
    row = {'y28':upper((1-z)/2),'u28':upper(root(x*x+y*y)/2)}
    return row,cost,double


@cache
def table(file):
    with (OLD/file).open() as f:
        return {F(r['t']):r for r in csv.DictReader(f)}


def inputs(p,t,start):
    if start in (110,130,132):
        raw = table(f'dense{start}_{p}.csv')[t]
        measured = table(f'dress{start}_{p}.csv')[t]
        info = {a:tuple(F(measured[a+'_'+k]) for k in ('x','dx','ex','edx')) for a in 'XYZ'}
    else:
        import hashlib
        raw = table(f'high28_{p}.csv')[t]
        path = destination(p,t)
        with path.open('rb') as f:
            assert hashlib.file_digest(f,'sha256').hexdigest()==path.with_suffix('.sha256').read_text().split()[0]
        with np.load(path) as state:
            i,inc,disc = map(int,state['bookkeeping'])
            assert i == 32*t and F(inc,10**13)==F(raw['range_error']) and F(disc,10**13)==F(raw['discard_error'])
            info = readout(state,28)
    totals(raw)
    assert abs(info['Z'][0]-(1-2*F(raw['y28'])))<F('2e-6')
    assert abs(root(info['X'][0]**2+info['Y'][0]**2)-2*F(raw['u28']))<F('2e-6')
    return raw,info


def point(p,t,start):
    check_history(p)
    raw,info = inputs(p,t,start)
    base = advance_radius(old,p,transferred_radius(p),raw,100,t,32,improved=True)
    alpha,saving = rotation(p,t)
    e = base-saving-credit(p,t)
    assert 0 < e < F(1,10)
    row,cost,double = center(info,alpha,e,p)
    radius = e+cost
    v = volume(t,p,d=28,spans=(12,)*7)
    pad = old.cf.entropy_padding(row,p,28,radius,v)
    lo = bound(row,radius,False,refinements=70)-pad
    hi = bound(row,radius,True,refinements=70)+pad
    return dict(lower=lower(lo),upper=upper(hi),base=upper(base),rotation=lower(saving),
                credit=lower(credit(p,t)),double=upper(double),readout_cost=upper(cost),
                radius=upper(radius),volume=upper(v),entropy_pad=upper(pad),
                occupation=row['y28'],coherence_abs=row['u28'])


def compute():
    records = []
    cells = []
    h = F(1,32)
    for start,count in ((130,25),(110,17),(132,49),(134,1),(135,1)):
        prev = None
        for j in range(count):
            t = start+j*h
            caps = {p:point(p,t,start) for p in (2,1)}
            lo = F(caps[2]['lower'])-F(caps[1]['upper'])
            hi = F(caps[2]['upper'])-F(caps[1]['lower'])
            assert lo <= hi
            record = dict(t=t,G_lower=lower(lo),G_upper=upper(hi))
            for label,p in [('A',2),('B',1)]:
                record.update({label+'_'+k:v for k,v in caps[p].items()})
            records.append(record)
            print(t,record['G_lower'],record['G_upper'],flush=True)
            sign = 1 if start==110 else -1
            v = lo if sign==1 else -hi
            if prev is not None:
                k = curvature(prev,caps,sign==1)
                cells.append(dict(left=t-h,right=t,sign=sign,left_signed_lower=lower(last),
                                  right_signed_lower=lower(v),curvature=upper(k)))
            prev,last = caps,v
    for name,data in [('nodes',records),('cells',cells)]:
        with (HERE/(name+'.csv')).open('w',newline='') as f:
            writer = csv.DictWriter(f,fieldnames=data[0])
            writer.writeheader()
            writer.writerows(data)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    compute()
