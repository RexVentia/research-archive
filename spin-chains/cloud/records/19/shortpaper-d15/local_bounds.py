from fractions import Fraction as F
from math import factorial
import numpy as np

def comm(a,b):
    return a@b-b@a
def verify_commutators():
    dim=16; idx=np.arange(dim); eye=np.eye(dim,dtype=int).astype(object)
    bonds=[]
    for j in range(3):
        unequal=((idx>>j)^(idx>>(j+1)))&1
        swapped=idx^(unequal*(3<<j))
        bonds.append(eye-eye[swapped])
    field=np.diag(2*(idx&1)).astype(object)
    # Each matrix stores twice its term. Three commutators contribute a net factor of eight.
    for a,b,c,u,v in ((bonds[0],bonds[1],bonds[2],434,584),(field,bonds[0],bonds[1],501,652),(bonds[0],bonds[1],0*bonds[2],434,584)):
        for z,bound in ((comm(a,comm(a,b)),u),(comm(b+c,comm(a,b)),v)):
            assert np.array_equal(z,z.T)
            k=2048
            powered=np.linalg.matrix_power(z,k)
            norm=int(max(abs(powered).sum(axis=1)))
            assert norm*1000**k < (8*bound)**k
def exp_pos(x, k=230):
    term=total=F(1)
    for j in range(1,k+1):
        term=term*x/j;total+=term
    assert x<k+2
    return total,total+term*x/(k+1)/(1-x/(k+2))
def tail(N,T):
    # rational variational weight exp(mu) = 2, sinh(mu)=3/4.
    beta=F(3,4)
    return F(1,2**(N-1))*F(354,1000)*(exp_pos(beta*T)[1]-1-beta*T)/beta**2
def strang(N,S,T):
    return T/S**2*((N-2)*(F(434,24000)+F(584,12000))+F(501,24000)+F(652,12000))

from functools import lru_cache
@lru_cache(maxsize=None)
def _ampl(t):
    beta=F(3,4)
    e=exp_pos(beta*t)[1]
    return F(2,3)*(e-1),F(354,1000)*(e-1-beta*t)/beta**2
@lru_cache(maxsize=None)
def _growth(S,steps):
    w=F(1,4*S)
    fac=(1/(1-2*w)+w/2)*(1/(1-w/2)+2*w)
    # A rational ceiling keeps subsequent powers and sums small.
    scale=10**18
    raw=fac**steps
    return F(-((-raw.numerator*scale)//raw.denominator),scale)
@lru_cache(maxsize=None)
def _slice(N,S,t0,t1):
    delta=t1-t0
    k=delta*S
    assert k.denominator==1
    k=k.numerator
    A0,U0=_ampl(t0);_,U1=_ampl(t1)
    Ubound=U0+U1
    Dbound=delta*(A0+F(k+1,2*S))*_growth(S,k+1)
    assert verify_sharp_commutators()
    best=min(sharp_strang(N,S,delta),cluster_strang(N,S,delta));rbest=N
    for r in range(4,N):
        value=(Ubound+Dbound)/2**(r-1)+min(sharp_strang(r,S,delta),cluster_strang(r,S,delta))
        if value<best:
            best=value;rbest=r
    grid=10**15;return F(-((-best.numerator*grid)//best.denominator),grid),rbest
@lru_cache(maxsize=None)
def local_strang(N,S,T):
    total=F(0)
    t0=F(0)
    while t0<T:
        t1=min(T,t0+1)
        val,r=_slice(N,S,t0,t1)
        total+=val;t0=t1
    return total

def sharp_strang(N,S,T):
    # Third-order cancellation is kept before the operator norm.
    return T/S**2*((N-2)*F(1148,24000)+F(1555,24000))+T/S**3*((N-2)*(F(435,192000)+F(844,48000))+F(501,192000)+F(940,48000))
@lru_cache(maxsize=1)
def verify_sharp_commutators():
    dim=32; ix=np.arange(dim); eye=np.eye(dim,dtype=int).astype(object)
    bonds=[]
    for j in range(4):
        changed=((ix>>j)^(ix>>(j+1)))&1
        bonds.append(eye-eye[ix^(changed*(3<<j))])
    for a,others,constants in [(bonds[0],bonds[1:],(1148,435,844)),(np.diag(2*(ix&1)).astype(object),bonds[:3],(1555,501,940))]:
        for count in (1,2,3):
            y=sum(others[:count])
            aa=comm(a,comm(a,y));bb=comm(y,comm(y,a))
            for z,sc,cap in zip((-aa+2*bb,comm(a,aa),comm(y,bb)),(8,16,16),constants):
                gram=z.T@z
                k=512
                row=int(max(abs(np.linalg.matrix_power(gram,k)).sum(axis=1)))
                assert row*1000**(2*k)<(sc*cap)**(2*k)
    return True

@lru_cache(maxsize=1)
def verify_cluster():
    # Four neighboring bulk contacts occupy seven sites and conserve number.
    n=7; L=1<<n; cap=2260
    for m in range(n+1):
        labels=np.array([i for i in range(L) if i.bit_count()==m]);where={int(v):j for j,v in enumerate(labels)}
        eye=np.eye(len(labels),dtype=int).astype(object);bonds=[]
        for j in range(n-1):
            ix=labels^((((labels>>j)^(labels>>(j+1)))&1)*(3<<j))
            bonds.append(eye-eye[[where[int(i)] for i in ix]])
        z=0
        for j in range(4):
            a,b,c=bonds[j:j+3];z=z-comm(a,comm(a,b))+2*comm(b+c,comm(b,a))
        assert np.array_equal(z,z.T)
        k=2048
        row=int(max(abs(np.linalg.matrix_power(z,k)).sum(axis=1)))
        assert row*1000**k < (8*cap)**k
    return True
def cluster_strang(N,S,T):
    assert N>=4 and verify_cluster()
    groups,left=divmod(N-3,4)
    bulk=F(1148,1000);edge=F(1555,1000)
    together=groups*F(2260,1000)+left*bulk+edge+bulk
    fourth=(N-2)*(F(435,192000)+F(844,48000))+F(501,192000)+F(940,48000)
    fourth+=((N-2)*bulk+edge)/16
    tail_rate=bulk/24+(F(435,192000)+F(844,48000))/S
    fourth+=tail_rate*(N-1)*(N-2)/8
    return T*(together/(24*S**2)+fourth/S**3)

if __name__=='__main__':
    verify_commutators()
    verify_sharp_commutators()
    verify_cluster()
    for n,s,t in [(70,112,54),(92,136,75)]:
        print(n,s,t,'half-line',float(tail(n,F(t))),'ordinary fixed-chain split',float(strang(n,s,F(t))),
              'collected fixed-chain split',float(cluster_strang(n,s,F(t))),'localized split',float(local_strang(n,s,F(t))))
