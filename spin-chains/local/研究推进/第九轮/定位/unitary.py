"""Small-chain tests for the unitary-circle bound. Basis order (a,b)."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
from pathlib import Path
import numpy as np,json
from scipy.sparse import eye,kron
from scipy.sparse.linalg import expm_multiply

def perm(n,i,j):
    x=np.arange(2**n)
    d=((x>>i)^(x>>j))&1
    return x^(d<<i)^(d<<j)

def setup(n,p,h):
    d=2**n
    m=1-2*p;beta=2*np.sqrt(p*(1-p))
    Z=np.array([[m,beta],[beta,-m]])
    K=kron(eye(d//2),h*(np.eye(2)-Z)/2)
    for i in range(n-1):
        K+=(eye(d)-eye(d,format='csr')[perm(n,i,i+1)])/2
    P=[perm(n+1,n,i) for i in range(n)]
    return Z,K.tocsr(),P

def traverse(P,q,x):
    for permute in P:x=q*x+(1-q)*x[permute]
    return x

def pair(M,x):return (M@x.reshape(2,-1)).reshape(-1)
def boundary(u,q,Z):
    r=(u*(1-q)-q)/(u*(1-q)+q)
    return Z+(1+r)*(np.eye(2)-Z)/2

def example(n,p,h,random):
    d=2**n
    Z,K,P=setup(n,p,h);m,beta=Z[0];u=.5/h
    v=np.zeros(d,complex);v[0]=1
    if random:
        rng=np.random.default_rng(77+n)
        v=rng.normal(size=d)+1j*rng.normal(size=d);v/=np.linalg.norm(v)
    else:v=expm_multiply(-1.3j*K,v)
    a=np.r_[v,np.zeros(d)];b=np.r_[np.zeros(d),v]
    err={}
    def check(k,delta):
        err[k]=max(err.get(k,0),float(np.max(np.abs(delta))))
    dev=sum(int(i).bit_count()*abs(y)**2 for i,y in enumerate(v))
    zsum=sum(np.vdot(v,np.einsum('bc,acd->abd',Z,v.reshape(-1,2,2**j)).reshape(-1)).real for j in range(n))
    if not random:check('conservation',zsum-n*m)
    za=pair(Z,a)
    dM=pair(-u*(np.eye(2)-Z)/2,a)
    for s in P:dM+=((za-za[s])+pair(Z,a-a[s]))/2
    check('ba_derivative',dM[d:]-(n+u)*beta/2*v)
    fprime=(n*m-zsum)/2-u*p
    check('aa_derivative',np.vdot(v,dM[:d])-fprime)
    modes=[];poisson=[];norm=[]
    # Shift the grid by half a step to avoid k=0. Analytic Poisson integrals
    # here are approximated spectrally. Only the even part survives the symmetric grid.
    for k in np.pi*((np.arange(256)+.5)/256-.5):
        z=np.exp(2j*k);q=(1+z)/2
        D=boundary(u,q,Z)
        Va=traverse(P[::-1],q,a)
        Vma=traverse(P[::-1],q.conjugate(),a)
        M=traverse(P,q,pair(D,Va))
        check('unitarity',np.vdot(M,M)-1)
        poisson.append((m-np.vdot(v,M[:d]).real)/np.sin(k)**2)
        norm.append((np.linalg.norm(M[:d]-m*v)**2-beta**2+np.linalg.norm(M[d:])**2)/np.sin(k)**2)
        Wa=traverse(P,q,a);Wb=traverse(P,q,b)
        column=np.r_[-Wb[:d],Wa[:d]]
        pos=(pair(Z,Va)-m*a-beta*column)/(z-1)
        neg=(Vma-a)/(z-1)
        modes.append((np.vdot(pos,neg),np.vdot(neg,neg),np.vdot(pos-m*neg,pos-m*neg)-np.vdot(pos,pos)))
        if abs(k)<.6:
            r=1/q.conjugate()
            c=np.r_[-traverse(P,r,b)[:d],traverse(P,r,a)[:d]]
            check('crossing',np.exp(1j*n*k)*traverse(P[::-1],q.conjugate(),b)-np.cos(k)**n*c)
    check('poisson',np.mean(poisson)-2*fprime)
    check('norm_integral',np.mean(norm)-4*m*fprime)
    inner,negative,difference=np.mean(modes,axis=0)
    check('orthogonal',inner);check('parseval',negative-dev/2)
    check('pythagoras',difference-m**2*dev/2)
    return err

def transfer(n,p,h,t,k):
    Z,K,P=setup(n,p,h);d=2**n
    v=np.zeros(d);v[0]=1;v=expm_multiply(-1j*t*K,v)
    q=(1+np.exp(2j*k))/2;D=boundary(.5/h,q,Z)
    x=traverse(P[::-1],q,np.r_[v,np.zeros(d)])
    x=traverse(P,q,pair(D,x))[d:]
    target=q**n*D[1,0]*np.exp(1j*t*(1-q)**2/(2*q))*v
    return round(float(np.ceil(np.linalg.norm(x-target)*1e13)*1e-13),13)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    worst={};count=0
    for n in (2,3,5):
        for p in (.25,.5,.8):
            for h in (1.,1/3):
                for random in (True,False):
                    count+=1
                    for key,x in example(n,p,h,random).items():worst[key]=max(worst.get(key,0),x)
    assert max(worst.values())<1e-10
    out=dict(cases=count,absolute_error_ceil={k:round(float(np.ceil(x*1e12)*1e-12),12) for k,x in worst.items()})
    out['short_transfer']=[dict(n=n,k=k,t=1,p=.25,h=1,error=transfer(n,.25,1.,1.,k)) for n in (3,6,9,12) for k in (.07,-.28)]
    assert max(r['error'] for r in out['short_transfer'] if r['n']==12)<1e-9
    s=json.dumps(out,indent=2)+'\n'
    Path(__file__).with_name('unitary.json').write_text(s,encoding='utf-8')
    print(s)
