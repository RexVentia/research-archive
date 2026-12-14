"""Independent configuration-path sums for the uniform-in-time far precursor.
Half-line data only. No floating point subtraction of two nearly equal entropies.
"""
from pathlib import Path
from functools import lru_cache
from math import prod
import csv
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

p=.25
s=np.sqrt(p*(1-p))

@lru_cache(maxsize=30000)
def column(mask):
    """Original tilted-basis H-pI, with unscaled orthonormal configurations."""
    ret=[(mask^1,s)]
    diag=(1-2*p) if mask&1 else 0.
    bits=mask
    while bits:
        b=bits&-bits; bits-=b
        for nbr in ((b<<1), (b>>1)):
            if nbr and not (nbr&mask):
                ret.append((mask^b^nbr,-.5))
                diag+=.5
    if diag:ret.append((mask,diag))
    return ret

def environment(times,cut):
    states=[]
    def append(mask,pos,budget):
        states.append(mask)
        for j in range(pos,budget):
            append(mask|(1<<j),j+1,budget-1-j)
    append(0,0,cut)
    index={m:i for i,m in enumerate(states)}
    rr=[];cc=[];v=[]
    for i,m in enumerate(states):
        for dest,coef in column(m):
            if dest in index: rr.append(index[dest]);cc.append(i);v.append(coef)
    H=coo_matrix((v,(rr,cc)),shape=(len(states),)*2).tocsr()
    init=np.zeros(len(states));init[0]=1
    return {t:dict(zip(states,expm_multiply((-1j*t)*H,init))) for t in times}

def calculate(K,ds,times,env):
    # At order m (after the first creation), m-R cannot decrease under any
    # action. Discarding m-R>K is therefore exact for every retained coefficient.
    out={(t,d):0j for t in times for d in ds}
    layer={1:1.}
    for m in range(1,max(ds)+K+1):
        nxt={}
        minr=m-K
        for mask,amp in layer.items():
            for target,val in column(mask):
                r=max(0,target.bit_length()-1)
                if r>=minr:
                    nxt[target]=nxt.get(target,0.)-2*amp*val
        layer=nxt
        for d in ds:
            k=m-d
            if not (0<=k<=K):continue
            for t in times:
                mult=(.5j*t)**k/prod(range(d+2,d+k+2))
                mic=sum(np.conj(env[t].get(mask^(1<<d),0))*amp for mask,amp in layer.items() if mask&(1<<d))
                out[t,d]+=mult*mic
    return out
def main():
    ds=[24,48,96,192]
    times=[.5,1.,2.]
    env=environment(times,27)
    coarse=calculate(16,ds,times,env)
    fine=calculate(20,ds,times,env)
    path=Path(__file__).with_name('fixed_time.csv')
    with path.open('w') as f:
        w=csv.writer(f);w.writerow(['half_line_p','t','d','K','ratio_real','ratio_imag','complex_limit_error','change_from_K16'])
        for t in times:
            for d in ds:
                ratio=fine[t,d]
                w.writerow([p,t,d,20,ratio.real,ratio.imag,abs(ratio-np.exp(-1j*t)),abs(ratio-coarse[t,d])])
if __name__=='__main__':main()
