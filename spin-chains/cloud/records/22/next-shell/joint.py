"""One enclosing ellipsoid keeps the linear and quadratic perturbations correlated."""
import itertools,csv,sys
import numpy as np
from scipy.optimize import minimize_scalar
import sympy as sp
from fractions import Fraction as F
import covariance as cv
import verify as v
from verify_refined import radius
def spd(A):
    for i in range(1,A.rows+1):
        assert A[:i,:i].det()>0
def calc(t,dt=F(0),fine=False):
    ds=v.shell(F(t));n=len(ds);k=F(10*(n-1)*(2*n-1),6*n)
    rad=[radius(p,t) if fine else v.c.radius(v.load(p)[t],72,144) for p in (2,1)]
    Es=[F(v.b.outward(e+dt*z,True)) for e,z in zip(rad,(F(1,2),cv.root(F(3,16))))]
    zz=[cv.build(t,p,ds,E,192 if fine else 144,48 if fine else 36) for p,E in zip((2,1),Es)]
    C1,C2=[sp.Matrix(C)+sp.eye(n)*n*ce for _,C,ce,eta,lam in zz]
    x0=sp.Matrix([(b-a)/4 for a,b in zip(zz[0][0],zz[1][0])])
    B=sp.zeros(n-1,n)
    for j in range(n-1):B[j,j]=-1;B[j,j+1]=1
    Q=k*B.T*B;ell=sp.ones(n,1)/n-2*Q*x0
    L0=sum(x0)/n-F(1,40)-(x0.T*Q*x0)[0]
    eta=sum(row[3] for row in zz)
    # Optimize the scalar dual bound numerically, then verify the selected pair in exact rationals.
    candidates=[]
    bs=np.array(list(itertools.product((-float(eta),float(eta)),repeat=n)))
    en=np.asarray(ell,float)[:,0]; qn=np.asarray(Q,float); centers=bs@en*-1+np.einsum('ij,ij->i',bs@qn,bs)
    line=en[None,:]-2*bs@qn
    for alpha in [F(x,8) for x in range(2,17)]:
        C=(1+alpha)*Es[0]**2*C1+(1+1/alpha)*Es[1]**2*C2
        root=np.linalg.cholesky(np.asarray(C,float))
        eig,U=np.linalg.eigh(root.T@qn@root)
        coeff=(line@root@U)**2/4
        def f(y):return y+np.max(centers+np.sum(coeff/(y-eig),axis=1))
        opt=minimize_scalar(f,bounds=(eig[-1]+1e-10,eig[-1]+.1),method='bounded',options={'xatol':1e-10})
        candidates.append((opt.fun,alpha,F(int(np.ceil(opt.x*10**8)),10**8)))
    _,alpha,y=min(candidates)
    C=(1+alpha)*Es[0]**2*C1+(1+1/alpha)*Es[1]**2*C2
    spd(C)
    dual=y*C.inv()-Q
    spd(dual)
    M=dual.inv()/4
    # Expand polynomial in the box signs before enumerating 2^n vertices.
    shift=y+(ell.T*M*ell)[0]
    lin=-ell-4*Q*M*ell
    quad=Q+4*Q*M*Q
    sign=list(itertools.product((-1,1),repeat=n))
    vals=[]
    for row in sign:
        z=sp.Matrix(row)*eta
        vals.append(shift+(z.T*lin)[0]+(z.T*quad*z)[0])
    err=max(vals)
    return [t,str(dt),int(fine),str(alpha),str(y),v.b.outward(F(L0),False),v.b.outward(F(err),True),v.b.outward(F(L0-err),False)]
if __name__=='__main__':print(calc(50),flush=True)
