"""Local power moments. Run python -X utf8 check.py. Requires numpy and scipy."""
import json
from pathlib import Path
from fractions import Fraction as F
import numpy as np


def swap(n, a, b):
    shift=(1 << a) | (1 << b)
    return np.eye(2**n,dtype=np.int64)[[
        (i ^ shift) if ((i>>a) ^ (i>>b)) & 1 else i for i in range(2**n)]]


def psd(A):
    # Positive pivot Schur elimination, exact even when singular.
    M=[[F(int(x)) for x in row] for row in A]
    assert np.array_equal(A,A.T)
    piv=[]
    while M:
        d=M[0][0]
        assert d>=0
        piv.append(str(d))
        if d==0:
            assert all(x==0 for x in M[0])
        else:
            for i in range(1,len(M)):
                for j in range(1,len(M)):
                    M[i][j]-=M[i][0]*M[0][j]/d
        M=[r[1:] for r in M[1:]]
    return piv


def exact():
    # E,T,H are twice their mathematical values. A is four times A.
    I=np.eye(32,dtype=np.int64)
    h=lambda a,b:I-swap(5,a,b)
    E=h(1,2)+h(2,3)
    H=h(0,1)+E+h(3,4)
    T=E-h(1,3)
    A=T@T+T@H-H@T
    assert not np.any(T@T-T-2*E)
    return {k:psd(m) for k,m in {
        'T2_low_x4':T@T-E,
        'T2_up_x4':3*E-T@T,
        'A2_up_x16':26*H-A.T@A,
        'fourth_minus_half_third_up_x32':36*H-2*A.T@A+A.T@T+T@A
    }.items()}


def reorder(n,j):
    U=np.zeros((2**n,2**n))
    for x in range(2**n):
        low=x & ((1 << j)-1)
        y=low | ((x>>(j+1))<<j) | (((x>>j)&1)<<(n-1))
        U[y,x]=1
    return U


def energy(n):
    I=np.eye(2**n)
    return np.diag(np.arange(2**n)%2)+sum(
        (I-swap(n,j,j+1))/2 for j in range(n-1))


def identities():
    # Integer or binary rational coefficients, represented exactly by float64.
    n=7
    I=np.eye(2**n)
    K=energy(n)
    Kdel=np.kron(np.eye(2),energy(n-1))
    h=lambda a,b:(I-swap(n,a,b))/2
    for j in range(2,n-2):
        U=reorder(n,j)
        E=h(j-1,j)+h(j,j+1)
        T=E-h(j-1,j+1)
        D=U@K-Kdel@U
        assert not np.any(D-U@T)
        assert not np.any(D-swap(n,j-1,j)@(U-(reorder(n,j-1)+reorder(n,j+1))/2))
        assert not np.any(D@K-Kdel@D-U@(T@T+T@K-K@T))
        assert not np.any(D.T@D-U.T@D/2-E)
        # Single weakened bond. First and second power moments.
        for d in (1.,.5,.125):
            Kd=K-d*h(j,j+1)
            assert not np.any((K-Kd)@(K-Kd)-d*(K-Kd))
    return {'n':n,'interior_positions':list(range(2,n-2)),
            'single_bond_strengths_removed':[1.,.5,.125]}


def echoes():
    from scipy.linalg import expm
    from math import pi, tan, sin
    rows=[]
    for n,j,s,tau in [(3,1,.3,1.4),(4,2,1.2,3.7),(5,1,0.,8.)]:
        K=energy(n)
        h=(np.eye(2**n)-swap(n,j,j+1))/2
        phi=expm(-1j*s*K)@np.full(2**n,2**(-n/2))
        final=expm(-1j*tau*K)@phi
        def F(d):
            return np.vdot(phi,expm(1j*tau*(K-d*h))@final)
        w,Q=np.linalg.eigh(K)
        c=Q.T@phi
        x=(w[:,None]-w[None,:])*tau/2
        B=np.sum(c.conj()[:,None]*(Q.T@h@Q)*c[None,:]*np.sinc(x/pi)*np.exp(1j*x)).real*tau
        for y in [.01,.3,pi/2,2.8]:
            d=y/tau
            assert abs(-F(d).imag-d*B)<=y*d*B/pi+2e-12
        g=tan(1.)
        z=expm(-1j*tau*K-g*h)@phi
        A=1-np.vdot(z,z).real
        assert sin(2)*B/tau-2e-12<=A<=2*g*B/tau+2e-12
        N=48
        partial=sum((1-F((2*m+1)*pi/tau).real)/(2*m+1)**2
                    for m in range(-N,N))*2/pi**2
        assert -2e-12<=B/tau-partial<=2/(pi*pi*N)+2e-12
        rows.append(dict(n=n,j=j,start=s,duration=tau,B=round(B,10),
                         minus_imag=round(-F(pi/(2*tau)).imag,10),
                         absorption=round(A,10),pairs=N,
                         series_partial=round(partial,10),
                         series_error=round(B/tau-partial,10)))
    return rows


out={'echoes':echoes(),'pivots':exact(),'relabel':identities(),
     'echo_limit_sufficient':(1-13/48)*.45079}
Path(__file__).with_name('checks.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
print('PASS',out['echo_limit_sufficient'])
