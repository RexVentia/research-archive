"""Check the two columns of the RH jump and reconstruction for arbitrary unitary products."""
from pathlib import Path
import json
import numpy as np
from check import prod,fac
m=.5
b=np.sqrt(1-m*m)
D=np.array([[m,b],[b,-m]])
J=np.array([[0,-1],[1,0]])
def run(rng):
    x=rng.uniform(-4,4)
    h=rng.integers(1,9,17); R=20
    r=rng.normal(size=(17,3)); r/=np.maximum(1,np.linalg.norm(r,axis=1))[:,None]
    n=rng.integers(0,17);s=h[:n].sum()/R
    def U(y,i,j):return prod(fac(v,l,y,R) for v,l in zip(r[i:j],h[i:j]))
    def d(y):return U(-y,0,n).conj().T@D@U(y,0,n)
    def w(y):return U(y,n,None)[:,0]
    def v(y):return J@w(-y).conj()
    def residual(y):
        q=np.exp(-.5j*y*y+1j*y*s)
        return d(y)@w(y)-m*w(-y)-b*q*v(y)
    A=np.linalg.inv(d(x));e=np.exp(2j*x*s)
    plus=np.column_stack([w(x),e*A@v(x)])
    minus=np.column_stack([A@w(-x),-v(-x)])
    z=np.exp(-.5j*x*x-1j*x*s)
    G=np.array([[1,-b*z.conjugate()],[-b*z,1]])/m
    predicted=np.column_stack([-A@residual(x),J@residual(-x).conj()])
    # J conj(residual(-x)) = -e A v(x)-m v(-x)+b conj(z) w(x)
    def F(u):return np.column_stack([u,J@u.conj()])
    rec=F(U(x,0,None)[:,0])@np.diag([1,np.exp(1j*x*s)])@np.linalg.inv(F(w(x)))
    return max(np.max(abs(m*(minus-plus@G)-predicted)),abs(np.linalg.det(G)-1),
               np.max(abs(rec-U(x,0,n))),abs(np.linalg.det(d(x))+e))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    rng=np.random.default_rng(92007)
    err=max(run(rng) for _ in range(96));assert err<1e-11,err
    out={'seed':92007,'trials':96,'errors_below':1e-11}
    Path(__file__).with_name('jump.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf-8')
    print(err)
