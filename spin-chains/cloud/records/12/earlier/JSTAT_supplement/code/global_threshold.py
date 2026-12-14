"""Complete the interval proof of uniqueness for the finite parameter example."""
from fractions import Fraction as F
from pathlib import Path
import sys
import csv
from mpmath import iv
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'baseline'))
from verify_threshold import (PA,PB,UA,UB,enclosure,entropy_at,entropy_from_det,
                              det_bounds,gap_lower,delta_derivative)
iv.dps=45


def upper_gap(a,b):
    return (entropy_at(PA*b)-entropy_at(PB*a)
            -entropy_from_det(det_bounds(a,b,PA,UA)[0])
            +entropy_from_det(det_bounds(a,b,PB,UB)[1]))


def check_sign(a,b,positive):
    pending=[(a,b)]
    count=0
    while pending:
        left,right=pending.pop()
        if (gap_lower(left,right)>0 if positive else upper_gap(left,right)<0):
            count+=1
        else:
            if right-left<F(1,10**15):
                raise ArithmeticError('subdivision unresolved')
            mid=(left+right)/2
            pending.extend([(left,mid),(mid,right)])
    return count


def k(p,u):
    p,u=enclosure(p),enclosure(u)
    return u-p*iv.ln(p)+(p-u)*iv.ln(p-u)


def main():
    cutoff=F(1,10000)
    lo,hi=F('0.00533373'),F('0.00533374')
    # For x <= cutoff the proof gives |G-(K-eps*Y)| <= x*(Y+7).
    Y=-iv.ln(enclosure(cutoff))
    small_upper=k(PA,UA)-k(PB,UB)-enclosure(UB-UA)*Y+enclosure(cutoff)*(Y+7)
    assert small_upper < enclosure(F(-12,100))
    nneg=check_sign(cutoff,lo,False)
    npos=check_sign(hi,F(1),True)
    x=iv.mpf([enclosure(lo).a,enclosure(hi).b])
    derivative=delta_derivative(x,PA,UA)-delta_derivative(x,PB,UB)
    assert upper_gap(lo,lo)<0<gap_lower(hi,hi) and derivative>0
    with (ROOT/'data/threshold_certificate.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['root_lo','root_hi','negative_intervals','positive_intervals','small_G_upper','derivative_lo','derivative_hi'])
        w.writerow([str(lo),str(hi),nneg,npos,'-0.12','0.03021','0.03022'])
    assert derivative>enclosure(F('0.03021')) and derivative<enclosure(F('0.03022'))
    print(nneg,npos,small_upper,derivative)


if __name__=='__main__':
    main()
