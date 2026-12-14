"""Exact local matrix identities in the unnormalized symmetric basis of bit strings."""
from pathlib import Path
import json
import sympy as s
D=Path(__file__).resolve().parent
I=s.eye
k=s.kronecker_product
P=I(4)[[0,2,1,3],:]
z=s.Symbol('z')
one=I(2)
def pair(M):
    # Basis e_j = sum of all bit strings with j down spins.
    R=s.zeros(2*(M+1))
    for j in range(M+1):
        R[2*j,2*j]=1+M-2*j
        R[2*j+1,2*j+1]=1-M+2*j
        if j:R[2*j-1,2*j]=2*(M-j+1)
        if j<M:R[2*j+2,2*j+1]=2*(j+1)
    return R/(M+1)
def check(M,weak=False):
    u=s.Rational(M-1,2) if not weak else s.Rational(7,5)
    c=s.Rational(1,M+1)
    J=I(M+1)
    Q=I(2*M+2)
    R=pair(M)
    if not weak:
        metric=k(s.diag(*[s.binomial(M,j) for j in range(M+1)]),one)
        assert R.T*metric*R==metric and R*R==Q
        n=k(J,s.diag(1,0))
        e=c*(R-Q)-n*R/(M-1)-c*R*n
        assert e[:,-2:]==s.zeros(2*M+2,2)
        a=k(R,one)
        h=k(J,(I(4)-P)/2)
        w=k(J,P)
        b=w*a*w
        assert h*b*a-b*a*h==c*(a-b)
    # Verify L Y R = R Y L and L R X = X R L as polynomial identities.
    v=u if weak else 0
    Z=R*(M+1)/2
    X=Z+(v-z)*Q
    Y=Z+(v+z)*Q
    x=(M+1)/s.Integer(2)+v-z
    y=(M+1)/s.Integer(2)+v+z
    if not weak:assert (X*Y).expand()==(x*y*Q).expand()
    w=k(J,P)
    a=w*k(Z+v*Q,one)*w
    L=k(J,P+z*I(4))
    for e in [L*k(Y,one)*a-a*k(Y,one)*L,L*a*k(X,one)-k(X,one)*a*L]:
        assert e.expand().is_zero_matrix
    d=(u-z)/(u+z)
    f=(u+1-z)/(u+1+z)
    tau=Q[:,:2] if weak else Q[:,-2:]
    end=s.diag(1,f) if weak else d*s.diag(f,1)
    term=x*k(J,s.diag(1,d))*Y*tau-y*X*tau*end
    assert all(s.cancel(g)==0 for g in term)
for M in range(2,13):check(M)
check(1,True)
print(json.dumps(dict(exact_spin_checks=list(range(2,13)),weak_parameter='7/5',spectral_parameter='symbolic'),indent=2))
