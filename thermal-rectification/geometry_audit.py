"""Check two counterexamples directly from their layer heat fluxes."""
from fractions import Fraction as F
from math import e, exp, log

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

LV_C = (1, 1, 2, 1, 2, 1)
LV_A = (2, 1, 1, 2, 1, 1)
CENTERS = (F(15,64), F(1,2), F(47,64))
HEIGHTS = (F(1,32), F(1,64), F(1,32))
WIDTH = F(1,10)
BUMPS = tuple((float(x), float(y)) for x, y in zip(CENTERS, HEIGHTS))


def record(r, p, q, forward, reverse):
    keys = ("r","p","q","J_forward","J_reverse","R")
    return dict(zip(keys,map(str,(r,p,q,forward,reverse,forward/reverse))))


def lv_table_check():
    edges = [F(i,6) for i in range(7)]

    def integral(values,t):
        return sum(value*max(F(0),min(t,hi)-lo) for value,lo,hi in zip(values,edges,edges[1:]))

    total_c, total_a = integral(LV_C,1), integral(LV_A,1)
    assert total_c == total_a == F(4,3)
    diff = [(integral(LV_A,t)-integral(LV_C,t))/total_a for t in edges]
    assert diff == [0,F(1,8),F(1,8),0,F(1,8),0,0]

    def interface(r, target):
        levels = [integral(LV_C,t)+r*integral(LV_A,t) for t in edges]
        for i,(low,high) in enumerate(zip(levels,levels[1:])):
            if low <= target <= high:
                return edges[i]+(edges[i+1]-edges[i])*(target-low)/(high-low)
        raise ArithmeticError("Interface outside the material table")

    rows = []
    for r,expected in [(F(1),(F(1,2),F(1,2),F(2,3),F(2,3))),
                       (F(5,2),(F(11,42),F(2,3),F(3,7),F(1,3)))]:
        p,q = interface(r,total_c),interface(r,r*total_a)
        jf,jr = integral(LV_A,p),total_a-integral(LV_A,q)
        assert (p,q,jf,jr) == expected
        assert jf == (total_c-integral(LV_C,p))/r and jr == integral(LV_C,q)/r
        rows.append(record(r,p,q,jf,jr))
    return {"source_equation":21,"C":LV_C,"A":LV_A,"normalized_difference":list(map(str,diff)),"states":rows}


def height(x):
    for center,amplitude in BUMPS:
        s = (x-center)*10
        if abs(s) < 1:
            return amplitude*exp(-s*s/(1-s*s))
    return 0.


def slope(x):
    for center,amplitude in BUMPS:
        s = (x-center)*10
        if abs(s) < 1:
            z = 1-s*s
            return -20*amplitude*s*exp(-s*s/z)/(z*z)
    return 0.


def smooth_state(r):
    def balance(x):
        return (1+r)*x+(r-1)*height(x)
    p = brentq(lambda x:balance(x)-1,0,1,xtol=1e-15)
    q = brentq(lambda x:balance(x)-r,0,1,xtol=1e-15)
    return p,q,p+height(p),1-q-height(q)


def integrated_state(r,ka,kb,breaks):
    def integral(k,lo,hi):
        knots = [t for t in breaks if lo < t < hi]
        return quad(k,lo,hi,points=knots,epsabs=4e-12,epsrel=1e-11,limit=130)[0]
    p = brentq(lambda x:integral(ka,x,1)/r-integral(kb,0,x),0,1,xtol=3e-14)
    q = brentq(lambda x:integral(ka,0,x)/r-integral(kb,x,1),0,1,xtol=3e-14)
    return p,q,integral(kb,0,p),integral(kb,q,1)


def smooth_check():
    assert 5/(2*e)<1
    assert CENTERS[0]>WIDTH and CENTERS[-1]+WIDTH<1
    assert all(b-a>2*WIDTH for a,b in zip(CENTERS,CENTERS[1:]))
    states = []
    # At a peak or a support boundary the physical fluxes are rational.
    for r,p,q,hp,hq in [(F(2,3),F(3,5),F(2,5),F(0),F(0)),
                        (F(1),CENTERS[1],CENTERS[1],HEIGHTS[1],HEIGHTS[1]),
                        (F(3,2),F(2,5),F(3,5),F(0),F(0)),
                        (F(3),CENTERS[0],CENTERS[2],HEIGHTS[0],HEIGHTS[2])]:
        for x,hx in ((p,hp),(q,hq)):
            if x in CENTERS:
                assert hx==HEIGHTS[CENTERS.index(x)]
            else:
                assert hx==0 and all(abs(x-c)>=WIDTH for c in CENTERS)
        jf,jr=p+hp,1-q-hq
        assert jf==(1-p+hp)/r and jr==(q-hq)/r
        states.append(record(r,p,q,jf,jr))
    assert [row["R"] for row in states]==["1","33/31","1","17/15"]
    breaks=sorted(float(c+offset) for c in CENTERS for offset in (-WIDTH,0,WIDTH))
    ratios=np.unique(np.r_[np.geomspace(.35,5,13),2/3,1.,1.5,3.])
    errors=[]
    for r in ratios:
        actual=integrated_state(r,lambda x:1-slope(x),lambda x:1+slope(x),breaks)
        errors.extend(abs(a-b) for a,b in zip(actual,smooth_state(r)))

    # On the new physical temperature axis T=b(x), material B has conductivity one.
    def constant_b_ka(t):
        x=brentq(lambda u:u+height(u)-t,0,1,xtol=1e-15)
        return (1-slope(x))/(1+slope(x))

    new_breaks=[x+height(x) for x in breaks]
    transformed=[]
    for r in (F(2,3),F(1),F(5,4),F(3,2),F(5,2),F(3)):
        p,q,jf,jr=smooth_state(float(r))
        found=integrated_state(float(r),constant_b_ka,lambda t:1.,new_breaks)
        expected=(p+height(p),q+height(q),jf,jr)
        transformed.extend(abs(a-b) for a,b in zip(found,expected))
    assert max(errors)<1e-9 and max(transformed)<1e-9

    def log_ratio(log_r):
        _,_,jf,jr=smooth_state(exp(log_r))
        return log(jf/jr)
    delta=1e-4
    curvature=(log_ratio(delta)-2*log_ratio(0)+log_ratio(-delta))/delta**2
    assert abs(curvature-float(F(-25,32)))<2e-6
    return {"states":states, "matched_neighborhood":["2/3","3/2"],
            "matched_log_curvature":"-25/32","finite_difference_curvature":curvature,
            "quadrature_length_count":len(ratios),"quadrature_max_abs_error":max(errors),
            "constant_B_length_count":6,"constant_B_max_abs_error":max(transformed)}


def geometry_checks():
    return {"lv":lv_table_check(),"strict_local":smooth_check()}


if __name__=="__main__":
    import json
    print(json.dumps(geometry_checks(),indent=2))
