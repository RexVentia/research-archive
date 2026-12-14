"""Dyadic verification of first and second moments on a contiguous MPS block.
Adapted from the audited 120 snapshot contraction, allowing up to 200 columns.
"""
from fractions import Fraction as F
import numpy as np
from mpmath import iv
iv.dps=38
Q=2**42;B=2**14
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
    assert a.shape[1]==b.shape[0] and a.shape[1]<=200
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
def chain(path, stop):
    dat=np.load(path);ws=[]
    for j in range(stop):
        a=dat[f'arr_{j}'];a=a.reshape(a.shape[0],-1)
        assert max(a.shape)<=200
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
def local_vectors(ws, first):
    D=np.ones((1,1),complex);outv=[]
    for j,w in enumerate(ws):
        T=herm(qmm(qmm(w.conj().T,D),w));n=T.shape[0]//2
        a,b,c=T[:n,:n],T[:n,n:],T[n:,n:]
        off=np.trace(b)
        v=[2*off.real,2*off.imag,(np.trace(a)-np.trace(c)).real]
        # T represents the input of future isometries.  Its (s,s') factor is
        # sum conjugate(A_s) A_s', the transpose of the physical density.
        if j>=first:outv.append(tuple(F(round(float(val)*10**6),10**6) for val in v))
        D=herm(a+c)
    return outv
def entropy(z):
    x=(1+z)/2;y=(1-z)/2
    return -x*iv.log(x)-y*iv.log(y)
def approx_tensor(ws,gs,first):
    M=V=np.zeros((ws[-1].shape[1]//2,ws[-1].shape[1]//2),complex)
    for j in reversed(range(len(ws))):
        w=ws[j];n=M.shape[0];I=np.eye(n)
        x,y,z=gs[j-first] if j>=first else (0,0,0)
        o=np.array([[z,x-1j*y],[x+1j*y,-z]])
        # Transpose compensates the bra-on-left convention of the stored MPS.
        o=o.T
        o2=x*x+y*y+z*z
        Y=grid(np.kron(np.eye(2),V)+2*np.kron(o,M)+o2*np.eye(2*n))
        X=grid(np.kron(np.eye(2),M)+np.kron(o,I))
        V=herm(qmm(qmm(w,Y),w.conj().T));M=herm(qmm(qmm(w,X),w.conj().T))
    return F(round(M[0,0].real*Q),Q),F(round(V[0,0].real*Q),Q)
