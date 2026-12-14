"""Exact short-chain certificate for the local conserved charge and its moments."""
from fractions import Fraction as F
from functools import lru_cache
import numpy as np
from energy import psd_integer,sqceil

def matrices(n,weight=None):
    ix=np.array([i for i in range(1<<n) if weight is None or i.bit_count()==weight])
    where={int(s):k for k,s in enumerate(ix)}
    eye=np.eye(len(ix),dtype='int64')
    field=np.diag(2*(ix&1))
    bonds=[]
    for j in range(n-1):
        shift=(((ix>>j)^(ix>>(j+1)))&1)*(3<<j)
        bonds.append(eye-eye[[where[int(a)] for a in ix^shift]])
    def comm(x,y):return x@y-y@x
    a=[field]+bonds
    c=np.zeros_like(field)
    for i in range(n-1):
        x,y=a[i:i+2];z=a[i+2] if i+2<n else 0*y
        c-=comm(x,comm(x,y))
        c+=2*comm(y+z,comm(y,x))
    d=-6*(field+bonds[0])+6*field@bonds[0]@field
    return sum(a),c-d,d

@lru_cache(maxsize=None)
def verify_charge():
    for n in range(2,10):
        for s in range(n+1):
            h,q,d=matrices(n,s)
            assert not np.any(h@q-q@h)
    _,_,d=matrices(2)
    assert psd_integer(144*np.eye(4,dtype=int)-d@d)
    total=[];first=[]
    for s in range(4):
        _,q,_=matrices(3,s)
        # All-bulk C terms annihilate every uniform-product input.
        v=q.sum(axis=1)
        total.append(F(int(v@v),64))
        first.append(F(int(v.sum()),8))
    return first,total

def moments(p):
    a,b=verify_charge()
    return [sum(x*p**k*(1-p)**(3-k) for k,x in enumerate(w)) for w in [a,b]]

def charge_constant(p):
    # A scalar phase may be removed, but using the uncentered moment is enough.
    return F(3,2)+sqceil(moments(p)[1])

if __name__=='__main__':
    print('local shell expectation, square:',verify_charge())
    for p in [F(1,2),F(1,4)]: print(p,moments(p),charge_constant(p))
