"""Certify uninterrupted d=28 intervals from the refined nodes and local derivatives."""
import csv
from functools import cache
from fractions import Fraction as F

from recompute import HERE, inputs, lower, old, root, rotation, upper, volume
from edge_population import split_bound

H = F(1,32)
B1,B2,B3,B4 = F('1.415'),F(3),F('7.08'),F('18.08')


def rows(name):
    with (HERE/f'{name}.csv').open() as f:
        return list(csv.DictReader(f))


nodes = {F(row['t']):row for row in rows('nodes')}
rates = {(F(r['t']),int(r['p']),int(r['order'])):F(r['norm_upper']) for r in rows('rates')}


def value(t,p,key):
    return F(nodes[t][('A_' if p==2 else 'B_')+key])


@cache
def radial(t,p):
    row = {'y28':value(t,p,'occupation'),'u28':value(t,p,'coherence_abs')}
    c = old.mixed_coord(row,28,value(t,p,'radius'))[0]
    return root(1-c*c)


@cache
def direct_rates(anchor,p,duration):
    # Undo the Q rotation by comparison to the original finite truth.
    # The triangle inequality adds alpha*sigma_Q to the comparison radius.
    alpha,_ = rotation(p,anchor)
    sigma = F(3,4) if p==2 else root(F(9,32))
    e = value(anchor,p,'radius')+alpha*sigma
    v,a,j = [rates[anchor,p,k] for k in (1,2,3)]
    h = duration
    return (v+a*h+j*h*h/2+B4*h**3/6+2*e*B1,
            a+j*h+B4*h*h/2+2*e*B2)


@cache
def sample(t,p):
    raw,info = inputs(p,t,110 if t<120 else 130 if t<132 else 132)
    alpha,_ = rotation(p,t)
    center = [x+alpha*dx for x,dx,_,_ in info.values()]
    error = root(sum((ex+alpha*edx)**2 for _,_,ex,edx in info.values()))
    error += value(t,p,'double')*alpha**2/2
    ledger = F(raw['range_error'])+F(raw['discard_error'])
    assert value(t,p,'base')<F('.1')
    return center,error,ledger


@cache
def backward_speed(t,p):
    # Second-order backward difference for the exact finite reference
    # trajectory based at the final dense sample.
    x,ex,lx = sample(t-2*H,p)
    y,ey,ly = sample(t-H,p)
    z,ez,lz = sample(t,p)
    assert lx<ly<lz
    split = split_bound(32,F(3,2)*H,H)
    short = 2*(lz-ly+split+F('2e-6'))/F('.9')
    long = 2*(lz-lx+2*split+F('2e-6'))/F('.9')
    norm = root(sum((3*c-4*b+a)**2 for a,b,c in zip(x,y,z)))
    # Taylor at t, taking absolute bounds for both cubic remainders.
    estimate = (norm+3*ez+4*(ey+short)+ex+long)/(2*H)+B3*H*H
    return estimate+2*value(t,p,'radius')*B1


@cache
def from_samples(t,p):
    # Bound derivatives of the exact finite-chain trajectory launched from
    # the inverse-rotated normalized reference at t, using nearby samples.
    left,right = (F(110),F('110.5')) if t<120 else (F(132),F('133.5'))
    h = min(t-left,right-t,4*H)
    assert h>=2*H
    x,ex,lx = sample(t-h,p)
    y,ey,ly = sample(t,p)
    z,ez,lz = sample(t+h,p)
    assert lx<ly<lz
    split = split_bound(32,F(3,2)*h,h)
    drift = 2*(lz-lx+2*(split+F('2e-6')))/F('.9')
    v = (root(sum((c-a)**2 for a,c in zip(x,z)))+ex+ez+drift)/(2*h)+B3*h*h/6
    a = (root(sum((c-2*b+a)**2 for a,b,c in zip(x,y,z)))+ex+2*ey+ez+drift)/h**2+B4*h*h/12
    # Cover the nearest half-cell, charging the uniform finite truth error
    # directly on each differentiated observable, once.
    e = value(t,p,'radius')
    return v+a*H/2+B3*H**2/8+2*e*B1,a+B3*H/2+2*e*B2


def sharpen(t,sign):
    # The original endpoint bounds already hold on the finite chain.
    # Interpolate there, then add a uniform collar correction.
    u = t+H
    k = pad = F(0)
    for p in (2,1):
        if 130<=t<F('130.1'):
            v,a = direct_rates(F(130),p,u-130)
        else:
            v,a = [max(values) for values in zip(from_samples(t,p),from_samples(u,p))]
        r = root(max(radial(t,p),radial(u,p))**2+6*H*H/8)
        volume_upper = value(u,p,'volume')
        assert r+2*volume_upper<1
        k += old.atanh_up(r)*a
        if (p==2)==(sign==1):
            k += v*v/(1-r*r)
        pad += 2*volume_upper*old.atanh_up(r+2*volume_upper)
    return F(upper(k)),F(upper(pad))


def minimum(a,b,k,h,left,right):
    x = min(right,max(left,h/2-(b-a)/(k*h)))
    return a+(b-a)*x/h-k*x*(h-x)/2


def improved_cells():
    records = []
    for item in rows('cells'):
        t,u,sign,a,b,k = (F(item[key]) for key in item)
        pad = F(0)
        if (F('110.34375')<=t<F('110.40625') or
            130<=t<F('130.09375') or F('132.53125')<=t<F('132.59375')):
            k,pad = sharpen(t,sign)
        a,b = a-pad,b-pad
        records.append(dict(left=t,right=u,sign=sign,left_signed_lower=lower(a),
                            right_signed_lower=lower(b),curvature=upper(k),collar_extra=upper(pad),
                            cell_signed_lower=lower(minimum(a,b,k,H,0,H))))
    return records


def extension(anchor,h):
    # Direct finite-chain speed bounds hold on both sides of anchor.
    # The endpoint half-line upper bound also covers the finite-chain value.
    result = F(nodes[anchor]['G_upper'])
    stop = F(((anchor+h)*32).__ceil__(),32)
    for p in (2,1):
        if anchor==F('130.75'):
            v = backward_speed(anchor,p)+B2*h
        else:
            v,_ = direct_rates(anchor,p,h)
        r = radial(anchor,p)+v*h
        vol = volume(stop,p,d=28,spans=(12,)*7)
        assert r+2*vol<1
        result += old.atanh_up(r)*v*h+2*vol*old.atanh_up(r+2*vol)
    return result


def main():
    records = improved_cells()
    with (HERE/'local_cells.csv').open('w',newline='') as f:
        writer = csv.DictWriter(f,fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)
    widths = [('130','.000215'),('130.75','.00244'),('133.5','.02537'),
              ('134','.02249'),('135','.00616')]
    with (HERE/'extensions.csv').open('w',newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['anchor','left','right','G_upper'])
        for t,w in widths:
            anchor,h = F(t),F(w)
            result = upper(extension(anchor,h))
            assert F(result)<0
            writer.writerow([anchor,anchor-h,anchor+h,result])
            print(anchor,h,result,flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    main()
