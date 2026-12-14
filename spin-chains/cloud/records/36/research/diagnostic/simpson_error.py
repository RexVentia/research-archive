"""Exact energy moments and a uniform fourth-derivative bound for the joint witness."""
from fractions import Fraction as F
from math import comb, isqrt
from functools import lru_cache
from pathlib import Path
import csv, argparse

def moments(p):
    # 2K preserves charge. Divide each sector by its constant initial amplitude.
    n=9
    bits=range(1<<n); state=[1]*(1<<n)
    weights=[p**b.bit_count()*(1-p)**(n-b.bit_count()) for b in bits]
    raw=[F(1)]
    for k in range(1,9):
        nxt=[]
        for b in bits:
            v=2*(b&1)*state[b]
            for j in range(n-1):
                if ((b>>j)^(b>>(j+1)))&1:
                    v+=state[b]-state[b^(3<<j)]
            nxt.append(v)
        state=nxt
        raw.append(sum(w*v for w,v in zip(weights,state))/2**k)
    return [sum(comb(k,j)*(-p)**(k-j)*raw[j] for j in range(k+1)) for k in range(9)]

def add_independent(a,b):
    return [sum(comb(k,j)*a[j]*b[k-j] for j in range(k+1)) for k in range(9)]

def upper_sqrt(f):
    n,d=f.numerator,f.denominator
    return F(isqrt((n*10**24)//d)+1,10**12)

@lru_cache(None)
def derivative_bound():
    total=[F(1)]+[F(0)]*8
    for p in (F(1,2),F(1,4)):
        local=moments(p)
        assert local[1]==0 and local[2]==p*(1-p)
        for j in range(4):total=add_independent(total,local)
    return sum(comb(4,j)*upper_sqrt(total[2*j]*total[8-2*j]) for j in range(5))

def error(k,m):
    beta=F(k,100);a=F(m,10**6);c=F(1,3)
    # Sum of absolute Pauli-product coefficients, with identities on unused copies.
    s=4*((1+beta)+(c+beta))
    d=4*(abs(1-beta)+abs(beta-c))
    return (s+d*d/(2*a))*derivative_bound()/(180*24**4)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('data');args=ap.parse_args()
    with Path(args.data).open() as f: rows=list(csv.DictReader(f))
    assert len(rows)==49
    print('Fourth derivative for unit operator bound:',float(derivative_bound()))
    for col in list(rows[0])[1:]:
        k,m=map(int,col.split('_'))
        v=sum(F((1 if i in (0,48) else 4 if i%2 else 2)*int(row[col]),144*10**6) for i,row in enumerate(rows))
        err=error(k,m)
        print(col,'Simpson_upper',float(v),'remainder_upper',float(err),'window_upper',float(v+err),flush=True)
if __name__=='__main__':main()
