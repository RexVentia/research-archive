"""Rational final check. The earlier archive supplies positivity through theta=110."""
from fractions import Fraction as F
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent


def rows(name):
    with (HERE/f'{name}.csv').open() as f:
        return list(csv.DictReader(f))


def segments(start,end,sign):
    for r in rows('local_cells'):
        t,u = F(r['left']),F(r['right'])
        l,h = max(start,t),min(end,u)
        if int(r['sign']) != sign or h<=l:
            continue
        a,b,k = (F(r[key]) for key in ('left_signed_lower','right_signed_lower','curvature'))
        assert k>0 and u>t
        width = u-t
        x = min(h-t,max(l-t,width/2-(b-a)/(k*width)))
        yield l,h,a+(b-a)*x/width-k*x*(width-x)/2
    if sign == -1:
        for r in rows('extensions'):
            l,h = max(start,F(r['left'])),min(end,F(r['right']))
            if h>l:
                yield l,h,-F(r['G_upper'])


def verify(left,right,sign,minimum):
    start,end = F(left),F(right)
    cursor = start
    margins = []
    for l,h,value in sorted(segments(start,end,sign),key=lambda v:(v[0],-v[1])):
        if h<=cursor:
            continue
        assert l<=cursor and value>F(minimum), (l,h,value)
        margins.append(value)
        cursor = h
    assert cursor==end and margins
    print(left,right,'sign',sign,'margin at least',float(min(margins)))


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Enable assertions.')
    verify('110','110.38857',1,'0.0000001344')
    verify('129.999785','130.75244',-1,'0.0000005526')
    verify('132.54665','133.52537',-1,'0.00000004295')
    verify('133.97751','134.02249',-1,'0.0000024517')
    verify('134.99384','135.00616',-1,'0.0000017905')
    verify('130','130.75',-1,'0.00006566')
    verify('132.5625','133.5',-1,'0.00031')
    verify('133','133.5',-1,'0.00612137')
    nodes = {F(r['t']):r for r in rows('nodes')}
    assert F(nodes[130]['G_upper'])<=F('-0.0000864754')
    assert F(nodes[F('133.5')]['G_upper'])<=F('-0.0106712784')
