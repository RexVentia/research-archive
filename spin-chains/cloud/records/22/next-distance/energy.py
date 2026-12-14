"""State-dependent product-formula error for the field-driven ferromagnet."""
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt
import numpy as np

def psd_integer(a):
    """Fraction-free positive-pivot Schur complements, including singular cases."""
    from math import gcd
    a=np.array(a,dtype=object)
    assert np.array_equal(a,a.T)
    while a.size:
        diag=list(a.diagonal())
        if min(diag)<0:return False
        i=next((k for k,x in enumerate(diag) if x>0),None)
        if i is None:return not a.any()
        move=[i]+[j for j in range(a.shape[0]) if j!=i]
        a=a[np.ix_(move,move)]
        a=a[0,0]*a[1:,1:]-np.outer(a[1:,0],a[0,1:])
        factor=0
        for x in a.flat:factor=gcd(factor,int(x))
        if factor:a=a//factor
    return True

@lru_cache(maxsize=1)
def verify():
    ix=np.arange(16)
    eye=np.eye(16,dtype=int)
    # Each integer local projector below has been multiplied by 2.
    bonds=[eye-eye[ix^(((((ix>>j)^(ix>>(j+1)))&1))*(3<<j))] for j in range(3)]
    def comm(x,y):return x@y-y@x
    for last in (bonds[2],0*bonds[2]):
        a,b=bonds[:2]; y=b+last;h=a+y
        c=-comm(a,comm(a,b))+2*comm(y,comm(y,a))
        # h=2E, c=8C
        for signed in (c,-c):
            assert psd_integer(118*4*h-100*signed)
        assert psd_integer(208*32*h-100*c@c)
    return True

def sqceil(x):
    scale=10**15
    return F(isqrt(x.numerator*scale**2//x.denominator)+1,scale)

def energy_strang(n,s,t,p,charge=None):
    assert verify()
    M=F(1555,1000)+sqceil((21*F(208,100)+18*F(118,100)**2)*p)
    if charge is not None:M=min(M,charge)
    fourth=(n-2)*(F(435,192000)+F(844,48000))+F(501,192000)+F(940,48000)
    fourth+=((n-2)*F(1148,1000)+F(1555,1000))/16
    fourth+=n*F(45,1000)   # compares tail split vs exact on one projector
    return t*(M/(24*s**2)+fourth/s**3)

if __name__=='__main__':
    for p in [F(1,2),F(1,4)]:
        print('split', p, float(energy_strang(102,86,F(85),p)))
