"""Independent small-system and saved-statistics checks."""
import sys
sys.dont_write_bytecode=True
from certificate import walsh
from integrate import moments
from window import stats,fields,axis
from screen import HERE,S
import numpy as np
from scipy.special import entr
import csv

def dense():
    # Matrix construction independent of the integer recurrence.
    n=6
    pauli=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
    K=np.kron(np.eye(2**(n-1)),np.diag([0.,1.]))
    h=(np.eye(4)-sum(np.kron(p,p).real for p in pauli))/4
    for j in range(n-1):
        K+=np.kron(np.eye(2**j),np.kron(h,np.eye(2**(n-j-2))))
    for num in [1,2]:
        a=np.sqrt([1-num/4,num/4])
        v=np.array([1.])
        for _ in range(n):v=np.kron(v,a)
        mu=moments(num,n)
        for m in range(1,n+1):
            nxt=K@v
            assert abs(v@nxt-float(mu[2*m-1]))<1e-11
            assert abs(nxt@nxt-float(mu[2*m]))<1e-11
            v=nxt
    # Walsh reconstruction of the majority observable, all signs.
    for m in (5,7):
        p=list(walsh(m))
        for z in range(2**m):
            assert sum(c*(-1)**sum((z>>i)&1 for i,t in enumerate(w) if t=='Z') for w,c in p)==(-1)**(z.bit_count()>m//2)

def saved():
    with (HERE/'screen.csv').open() as f:rows=list(csv.DictReader(f))
    assert len(rows)==11*8*19
    with np.load(S/'high_2_138.25.npz') as z:a=[z[f'site_{j}'] for j in range(30)]
    a[0]/=np.linalg.norm(a[0])
    import window
    window.D=20
    p=stats(a)
    assert np.max(abs(np.round(.5*np.log(p[:,:,0]/p[:,:,1]),1)-fields))<1e-12
    for n in [32,48]:
        raw=np.genfromtxt(HERE/f'window_{n}.csv',delimiter=',',skip_header=1)
        r=next(r for r in rows if r['run']==f'fresh{n}' and (r['d'],r['start'],r['m'])==('24','0','9'))
        assert abs(raw[0,5]-float(r['c']))<1e-11 and abs(raw[0,6]-float(r['b_fixed']))<1e-11
        P=raw[:,8:].reshape(-1,2,7,2)
        assert np.max(abs(P.sum(axis=(1,2,3))-1))<1e-11
        H=entr(P).sum(axis=(1,2,3))-entr(P.sum(axis=3)).sum(axis=(1,2))
        assert np.all(raw[:,7]<=1.8*raw[:,6]-np.log(np.cosh(1.8))-H+1e-12)
        assert np.max(abs(raw[:,1:3]+raw[:,3:5]-raw[0,1:3]))<1e-8
if __name__=='__main__':
    dense()
    saved()
    print('Small-chain moments, votes, calibration, snapshot agreement and trajectory checks passed.')
