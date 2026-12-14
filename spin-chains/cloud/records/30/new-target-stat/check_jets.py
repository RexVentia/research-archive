"""Exact Taylor series for the endpoint determinant; no floating arithmetic."""
from math import factorial
from fractions import Fraction as Q
import numpy as np

def local_generator(n,field):
    ix=np.arange(1<<n);f00,f01,f11=field
    def h(u):
        out=np.array([f00 if not i&1 else f11 for i in ix],dtype=object)*u+f01*u[ix^1]
        for j in range(n-1):
            v=ix^((((ix>>j)^(ix>>(j+1)))&1)*(3<<j))
            out+=(u-u[v])*Q(1,2)
        return out
    return h

def jets(n,field,psi,degree):
    # expansion amplitudes have phase (-i)^k and real rational payload.
    h=local_generator(n,field)
    us=[psi]
    for k in range(1,degree+1):
        us.append(h(us[-1])/k)
    sector=[[u[e::2] for u in us] for e in (0,1)]
    def matjet(a,b):
        # rho_ab(t) has coefficients (-i)^k times rational.
        return [sum((-1)**(k-r)*np.dot(sector[a][r],sector[b][k-r])
                    for r in range(k+1)) for k in range(degree+1)]
    uu,bb,ub,bu=(matjet(a,b) for a,b in ((0,0),(1,1),(0,1),(1,0)))
    return [sum(uu[r]*bb[k-r]-ub[r]*bu[k-r] for r in range(k+1)) for k in range(degree+1)]

def pure_vector(n,entries):
    x=np.full(1<<n,Q(0),dtype=object)
    for j,val in entries:x[j]=val
    return x

if __name__=='__main__':
    # In a basis rotated by rational amplitudes 3/5,4/5.
    n=7;p=Q(16,25);v=p*(1-p)
    c=jets(n,(p,Q(12,25),1-p),pure_vector(n,[(0,Q(1))]),6)
    assert c[:6]==[0]*6 and -c[6]==v*v/36
    print("uniform tilt: coefficient",str(-c[6]),"=v^2/36")
    for j in range(1,6):
        n=j+2
        # site j mixed by entanglement with j+1, q_j=16/25 and det=q(1−q)
        x=pure_vector(n,[(0,Q(3,5)),(3<<j,Q(4,5))])
        c=jets(n,(Q(0),Q(0),Q(1)),x,2*j)
        assert c[:2*j]==[0]*(2*j)
        coef=(-1)**j*c[2*j]
        assert coef==p/(4**j*factorial(j)**2)
        print("polar prefix",j,"mixed tail coefficient",str(coef))
