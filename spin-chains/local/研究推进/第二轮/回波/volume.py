"""Finite-to-half-line bounds. All scalar convolutions round outward."""
import csv
from fractions import Fraction as F
from functools import cache
from math import factorial
from pathlib import Path
import sys

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'第28格'))
from forward28 import WORK
sys.path.insert(0,str(WORK/'large/input/prior/new-tail'))
import collar as old

GRID=32
D=old.D
MAX=150


@cache
def kernel(span):
    if span in (6,7,8):
        return old.kernels(span,GRID)
    with (HERE/f'derivatives_{span}.csv').open() as f:
        rows=[[F(int(x),10**14) for x in row] for row in csv.reader(f)]
    h=F(1,GRID)
    ans=[0]
    total=F(0)
    for j,(left,right) in enumerate(zip(rows,rows[1:]),1):
        # The tenth derivative has at most 10! nested overlapping terms.
        deriv=F(factorial(10),2)
        for k in range(4,0,-1):
            deriv=max(left[k],right[k])+deriv*h*h/8
        avg=(left[0]+right[0])/2+deriv*h*h/12
        exact_short=((j*h)**(span-1)-((j-1)*h)**(span-1))/(2*h*factorial(span-1))
        total+=2*h*min(F(1,2),avg,exact_short)
        ans.append(min(D,old.ceil_frac(total,D)))
        if ans[-1]==D:
            return tuple(ans)
    raise ValueError('Need a longer kernel table')


@cache
def path(remainder,spans,horizon):
    if not spans:
        return old._resp(remainder,0,8,GRID,horizon)
    return old.one_fold(path(remainder,spans[:-1],horizon),kernel(spans[-1]),GRID)


@cache
def back(n,d,spans,horizon):
    gap=n-2-d-sum(spans)
    assert gap>=0
    return old.one_fold(path(gap,spans,horizon),(D,),GRID)


def volume(t,p,d=29,n=114,spans=(12,)*6+(8,)):
    t=F(t)
    assert t>=0 and (t*GRID).denominator==1
    horizon=max(MAX,((t.__ceil__()+49)//50)*50)
    stop=int(t*GRID)
    a=old.forward(n,GRID,horizon,p)
    b=back(n,d,tuple(spans),horizon)
    return F(old.ceil(sum(a[j]*b[stop-j+1] for j in range(1,stop+1)),GRID*D),D)


if __name__=='__main__':
    for spans in [(8,)*10,(12,)*6+(8,),(12,)*5+(7,8,8)]:
        for t in [135,138.25,141.5,144.5,147.75]:
            print(spans,t,float(volume(t,2,spans=spans)),flush=True)
