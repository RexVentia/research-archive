"""Independent small-system checks of transfer, crossing, Parseval and sum rules."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
import numpy as np,json
from scipy.sparse import csr_matrix,eye,diags
from scipy.sparse.linalg import expm_multiply
from pathlib import Path
def swap(n,i,j):
    x=np.arange(2**n);d=((x>>i)^(x>>j))&1
    return csr_matrix((np.ones(len(x)),(x,x^(d<<i)^(d<<j))),shape=(len(x),len(x)))
def ham(n,h):
    return diags(h*(np.arange(2**n)&1))+sum((eye(2**n)-swap(n,i,i+1))/2 for i in range(n-1))
def spin(p):
    a=np.sqrt([1-p,p]);return a,np.array([a[1],-a[0]])
def act(q,z,P):
    for s in P:z=q*z+(1-q)*(s@z)
    return z
def double(q,u,z,P):
    z=act(q,z,P[::-1]);z[len(z)//2:]*=(u*(1-q)-q)/(u*(1-q)+q)
    return act(q,z,P)
def block(z,b):return b@z.reshape(2,-1)
def verify():
    rng=np.random.default_rng(802)
    worst={}
    def err(key,x):worst[key]=max(worst.get(key,0),np.max(abs(x)))
    for n in (2,3,4,5):
        d=2**n;P=[swap(n+1,n,j) for j in range(n)]
        v=rng.normal(size=d)+1j*rng.normal(size=d);v/=np.linalg.norm(v)
        for p in (.25,.5):
            a,b=spin(p)
            D=0.
            for j in range(n):D+=np.linalg.norm(np.einsum('b,abc->ac',b,v.reshape(-1,2,2**j)))**2
            terms=[]
            for m in range(2*n):
                z=np.exp(2j*np.pi*(m+.5)/(2*n));q=(1+z)/2;av=np.kron(a,v)
                terms.append(np.linalg.norm((act(q,av,P[::-1])-av)/(z-1))**2)
            err('parseval',np.mean(terms)-D/2)
            for q in (.37,np.exp(.3j),.8+.18j):
                err('crossing',block(act(q,np.kron(b,v),P),b)-q**n*block(act(1/q,np.kron(a,v),P[::-1]),a))
                for h in (1.,1/3):
                    u=.5/h;K=np.kron(np.eye(2),ham(n,h).toarray())
                    I=np.eye(2*d,dtype=complex);M=double(q,u,I,P);M0=double(q,u,I,P[:-1])
                    L=act(q,I,P[-1:])
                    err('commutator',K@M-M@K-(1-q)/2*(M0@L-L@M0))
                    w=np.kron(a,np.kron(a,v[:d//2]))
                    err('compact_ba',block((M-q*M0)@w,b))
    assert max(worst.values())<1.e-11
    return {k:float(np.ceil(x*1.e13)*1.e-13) for k,x in worst.items()}
def dynamics(n,h,p,t,k):
    d=2**n;K=ham(n,h);a,b=spin(p);omega=a
    for _ in range(n-1):omega=np.kron(a,omega)
    psi=expm_multiply(-1j*t*K,omega)
    q=np.exp(1j*k);u=.5/h;P=[swap(n+1,n,j) for j in range(n)]
    goal=b@np.diag([1,(u*(1-q)-q)/(u*(1-q)+q)])@a*np.exp(1j*t*(np.cos(k)-1))
    residual=np.linalg.norm(q**(-n)*block(double(q,u,np.kron(a,psi),P),b)-goal*psi)
    m=1-2*p;beta=2*np.sqrt(p*(1-p))
    x=np.arange(d);prefix=np.ones(d)/h;y=z=0.
    for j in range(n):
        sign=1-2*((x>>j)&1);xx=psi[x^(1<<j)]
        y+=np.vdot(psi,prefix*(-1j*sign*xx)).real
        z+=np.vdot(psi,prefix*(beta*sign*psi-m*xx)).real
        prefix+=2*sign
    return dict(n=n,h=h,p=p,t=t,k=k,ba=round(float(residual),13),imag=round(float(abs(y+beta*t)),13),real=round(float(abs(z)),13))
if __name__=='__main__':
    out=dict(algebra=verify(),short=[dynamics(n,h,p,1.,.23) for p in (.25,.5) for h in (1.,1/3) for n in (6,10,14)])
    assert all(max(r['ba'],r['imag'],r['real'])<1.e-9 for r in out['short'] if r['n']==14)
    s=json.dumps(out,indent=2)+'\n'
    Path(__file__).with_name('checks.json').write_text(s)
    print(out['algebra'])
    for r in out['short']:
        if r['p']==.5 and r['h']==1:print(r)

