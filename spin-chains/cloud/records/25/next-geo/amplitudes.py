import numpy as np
from scipy.optimize import minimize
from math import sqrt
from operator import itemgetter
from finer import *
from operator_interp import moments
from energy import sqceil
@cache
def ch(p,t):
    neg=t<0;t=abs(t);assert t<=F(5,2)
    mu=moments()[0 if p==F(1,2) else 1];power=F(1);a=b=F(0)
    for j in range(52):
        x=mu[j]*power
        if j%2: b+=x if j%4==1 else -x
        else: a+=x if j%4==0 else -x
        power*=t/(j+1)
    x=(a,b if neg else -b);g=[F((v*10**22).__floor__(),10**22) for v in x];e=mu[52]*power+c.tail(14,F(5,2),p)+F(2,10**22)
    # Two-copy overlap, using |g_true|<=1.
    return (g[0]*g[0]-g[1]*g[1],2*g[0]*g[1]),(2+e)*e

def gram(ts,p):
    gg=np.array([[complex(*ch(p,t-s)[0]) for t in ts] for s in ts]);return gg

def solve(ts,amps,p):
    gg=gram(ts,p);g=gg[1:,0];G=gg[1:,1:];n=len(g)
    def obj(x,gr=False):
        A=x[:n]+1j*x[n:];ac=np.sqrt(abs(A)**2+1e-17);rr=np.sqrt(max(1-2*np.vdot(A,g).real+np.vdot(A,G@A).real,1e-18))
        val=amps@ac+rr;gr=(G@A-g)/rr+amps*(A/ac)
        return val,np.r_[gr.real,gr.imag]
    init=np.zeros(2*n);idx=np.argmin([abs(float(t-ts[0])) for t in ts[1:]]);init[idx]=.98
    res=minimize(obj,init,jac=True,method='L-BFGS-B',options={'ftol':1e-13,'maxiter':600});v=res.x[:n]+1j*res.x[n:];
    return res.fun,v

if __name__=='__main__':
 p=F(1,2);t=F(35);xt=F(7,32);ds=[t+i*F(1,2) for i in range(-2,4)];ts=[t+xt]+ds
 for nm,p in [('Anew',F(1,2)),('Bnew',F(1,4))]:
    rows=db(nm,23);amps=np.array([sqrt(float(rows[z][1][1])) for z in ds]);v,cs=solve(ts,amps,p);print(nm,amps,v,v*v,cs)
