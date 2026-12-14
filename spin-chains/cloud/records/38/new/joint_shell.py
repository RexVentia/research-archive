"""Block spin means and second moment from archived MPS, with dyadic matrix arithmetic.
The tail matrix for every right-canonical tensor is the identity.  All bond sizes <= 78.
Run with OPENBLAS_NUM_THREADS=1. The CSV radius inputs are upper bounds from bridge120.
"""
from pathlib import Path
from fractions import Fraction as F
import os, json, csv
import numpy as np
from mpmath import iv
from cert28 import out,root,cf
iv.dps=38
Q=2**42;B=2**14
R=18
def nn(v):
    v=F(v);return iv.mpf(int(v.numerator))/int(v.denominator)
def grid(a):
    return (np.rint(a.real*Q)+1j*np.rint(a.imag*Q))/Q
def digits(a):
    x=grid(a)*Q
    assert np.max(np.abs(x.real)) <2**48 and np.max(np.abs(x.imag))<2**48
    ds=[]
    for _ in range(3):
        y=np.floor(x.real/B)+1j*np.floor(x.imag/B)
        ds.append(x-B*y);x=y
    return ds+[x]
def qmm(a,b):
    # The sum of each limb product, in each real or imaginary component, is an
    # integer smaller than 2^40. Binary64 matrix products therefore add exactly.
    A,D=digits(a),digits(b)
    assert a.shape[1]==b.shape[0] and a.shape[1]<=160
    c=[np.zeros((a.shape[0],b.shape[1]),complex) for _ in range(7)]
    for j,x in enumerate(A):
        for k,y in enumerate(D):c[j+k]+=x@y
    for k in range(6):
        carry=np.floor(c[k].real/B)+1j*np.floor(c[k].imag/B)
        c[k]-=B*carry;c[k+1]+=carry
    ans=c[6]
    for k in (5,4,3):ans=ans*B+c[k]
    assert max(np.max(abs(ans.real)),np.max(abs(ans.imag)))<2**48
    return ans/Q
def herm(a):
    return grid((a+a.conj().T)*0.5)
def chain(path):
    dat=np.load(path);ws=[]
    for j in range(36):
        a=dat[f'arr_{j}'];a=a.reshape(a.shape[0],-1)
        assert max(a.shape)<=160
        if j==0:
            norm=np.linalg.norm(a);assert .99<norm<1.01;a=a/norm
        w=grid(a)
        gram=qmm(w,w.conj().T)-np.eye(w.shape[0])
        # Certify Frobenius norm without taking a floating square root.
        re=np.rint(gram.real*Q).astype(np.int64);im=np.rint(gram.imag*Q).astype(np.int64)
        gg=sum(int(x)**2 for x in re.flat)+sum(int(x)**2 for x in im.flat)
        assert gg*10**18<Q*Q
        ws.append(w)
    return ws
def local_vectors(ws):
    D=np.ones((1,1),complex);outv=[]
    for j,w in enumerate(ws):
        T=herm(qmm(qmm(w.conj().T,D),w));n=T.shape[0]//2
        a,b,c=T[:n,:n],T[:n,n:],T[n:,n:]
        off=np.trace(b)
        v=[2*off.real,2*off.imag,(np.trace(a)-np.trace(c)).real]
        # T represents the input of future isometries.  Its (s,s') factor is
        # sum conjugate(A_s) A_s', the transpose of the physical density.
        if j>=R:outv.append(tuple(F(round(float(val)*10**6),10**6) for val in v))
        D=herm(a+c)
    return outv
def entropy(z):
    x=(1+z)/2;y=(1-z)/2
    return -x*iv.log(x)-y*iv.log(y)
def approx_tensor(ws,gs):
    M=V=np.zeros((ws[-1].shape[1]//2,ws[-1].shape[1]//2),complex)
    for j in reversed(range(len(ws))):
        w=ws[j];n=M.shape[0];I=np.eye(n)
        x,y,z=gs[j-R] if j>=R else (0,0,0)
        o=np.array([[z,x-1j*y],[x+1j*y,-z]])
        # Transpose compensates the bra-on-left convention of the stored MPS.
        o=o.T
        o2=x*x+y*y+z*z
        Y=grid(np.kron(np.eye(2),V)+2*np.kron(o,M)+o2*np.eye(2*n))
        X=grid(np.kron(np.eye(2),M)+np.kron(o,I))
        V=herm(qmm(qmm(w,Y),w.conj().T));M=herm(qmm(qmm(w,X),w.conj().T))
    return F(round(M[0,0].real*Q),Q),F(round(V[0,0].real*Q),Q)
def data(p):
    path=Path(os.environ.get('XXX_BASE',str(root/'large')))/'input'/'prior'/'work24'/f'checkpoint_{p}_120.npz'
    if not path.is_file():
        path=out/'inputs'/f'prefix_{p}_120.npz'
    ws=chain(path);vs=local_vectors(ws);gs=[];base=nn(0);gmax=nn(0);kavg=nn(0)
    for vv in vs:
        v=list(map(nn,vv));r=iv.sqrt(sum(i*i for i in v));z=v[2]
        assert r<nn('0.994') and r>0
        K=iv.log((1+r)/(1-r))/(2*r);h=iv.log((1+z)/(1-z))/2
        g=[K*v[0],K*v[1],K*v[2]-h]
        base+=(entropy(z)-entropy(r))/R;kavg+=K/R
        gmax+=iv.sqrt(sum(x*x for x in g))/R
        gs.append(tuple(round(float(q.mid)*Q/R)/Q for q in g))
        assert all(abs(q/R-nn(F.from_float(gg)))<nn(F(2,Q)) for q,gg in zip(g,gs[-1]))
    assert gmax<3 and kavg<4
    m,v=approx_tensor(ws,gs);mt=nn(m);v2=nn(v);eps=nn('0.0001')
    mu=mt+iv.mpf([-1,1])*eps
    variance=v2+eps-mu**2
    assert variance>0
    path=Path(os.environ.get('XXX_BASE',str(root/'large')))/'results'/f'bridge_120_{p}.csv'
    with path.open() as f:e=F(next(csv.DictReader(f))['transferred_radius'])
    e=nn(e);sign=1 if p==2 else -1
    # sigma is within 5e-6 in Bloch distance of the true MPS marginal.
    # Its purified distance is <= 0.00003 at r < 0.994.
    small=nn('0.000005'); pdis=nn('0.00003')
    bound=sign*base+small*gmax+nn('0.00000001')+2*e*iv.sqrt(variance)+e**2*(gmax-sign*mu+nn('0.00000001'))
    if p==2:bound+=2*kavg*(e+pdis)**2
    # A uniform finite-to-half-line correction, independent of site purity.
    from decide import ceilD,entropy as ent
    E=F(0)
    for j in range(R,2*R):
        delta=cf.volume(114,j,F(120),p)
        E+=2*ent(ceilD(delta))[1]/R
    hi=bound+nn(E)
    print(p,'base',base,'m',float(m),'v2',float(v),'sd_hi',iv.sqrt(variance),'pad',float(E),'bound',hi,flush=True)
    return hi
if __name__=='__main__':
    hi=data(2)+data(1);print('TOTAL',hi,flush=True)
    assert hi<nn('-0.005')
