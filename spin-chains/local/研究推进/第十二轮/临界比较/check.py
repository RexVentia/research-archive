"""Constant bounds in rational arithmetic and small-matrix identity checks."""
import json
from fractions import Fraction as F
from pathlib import Path
import numpy as np
def arctan(x):
    a=sum((-1)**i*x**(2*i+1)/(2*i+1) for i in range(18))
    return a,a+x**37/37
l,h=arctan(F(1,5)); L,H=arctan(F(1,239))
pl,ph=16*l-4*H,16*h-4*L
k=64
ku=F(2,k)*(1+4*k/pl)**2
# Four alternating terms bound log(1+1/ku) from below.
ll=sum(F((-1)**(j+1),j)/ku**j for j in range(1,5))
def C(b):return 3*b/(2*pl*k*ll)
c=F(39894228,10**8)
assert c*c<1/(2*ph)
a,b=F('1.85'),F('2.05')
assert C(b)<F('3.259561')
assert 2*C(b)/a < F('3.52385')
def check(b,v,gap):
    assert 2*c>gap and 8*C(b)*v<(2*c-gap)**2
    return round(float(2*c)-float(8*C(b)*v)**.5,8)
rows=[check(b,F('.003996')/(b-a),F('.075')),
      check(b,1/(2*pl*a*F('5.53228')),F('.160')),
      check(F('2.30'),1/(2*pl*F('1.60')*F('12.79817')),F('.31'))]
def matrix(n):
    X=np.array([[0,1],[1,0]])
    Y=np.array([[0,-1j],[1j,0]])
    Z=np.diag([1,-1])
    S=[[np.kron(np.eye(2**j),np.kron(p,np.eye(2**(n-1-j))))
        for j in range(n)] for p in (X,Y,Z)]
    x,y,z=S
    t=(np.arange(n)-(n-1)/2)/n
    w=n*n*(n*n-1)/12
    T=sum((j-i)*(y[i]@z[j]-z[i]@y[j]) for i in range(n) for j in range(i+1,n))/w
    hx,hy,hz=[sum(a*b for a,b in zip(t,p))/n for p in S]
    exact=12*n/(n*n-1)*((sum(y)@hz-sum(z)@hy)/n-2j*hx/n)
    assert np.linalg.norm(T-exact)<1e-12
    A=np.triu(np.ones((n,n)),1)
    assert np.linalg.norm(A,2)<2*n/np.pi+1
for n in range(2,8):matrix(n)
result=dict(kappa=k,C_205_upper=3.259561,effective_upper=3.52385,
            signed_current_lower_if_failure=rows,asserted_strict=[.075,.160,.31],
            block_sizes=list(range(2,8)))
print(result)
Path(__file__).with_name('checks.json').write_text(json.dumps(result,indent=2)+'\n',encoding='utf8')
