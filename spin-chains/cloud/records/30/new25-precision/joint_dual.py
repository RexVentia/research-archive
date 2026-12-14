"""Construct local support certificates; numerical candidates subsequently checked independently."""
from joint_explore import *
from pathlib import Path
import json
from scipy.optimize import minimize
def certificate(rho,Q,w,e,sign):
    ev,V=np.linalg.eigh(rho);phi=(V*np.sqrt(np.maximum(ev,0)))@V.conj().T;X=phi
    for it in range(100):
        R=X@X.conj().T;v=np.einsum('nqij,ji->nq',Q,R).real;rr=np.linalg.norm(v,axis=-1)
        kappa=np.arctanh(rr)/rr
        g=kappa[:,None]*v;g[:,2]-=np.arctanh(v[:,2]);O=sign*np.einsum('n,nq,nqij->ij',w,g,Q)
        Y=O@X;eta=np.vdot(phi,Y).real;D=Y-eta*phi;L=np.linalg.norm(D)/e
        nu=L*np.sqrt(1-e*e)-eta
        T=np.linalg.inv(L*np.eye(len(O))-O);T/=np.sqrt(np.trace(rho@(T@T)).real)
        NX=T@phi
        if np.linalg.norm(NX-X)<1e-14:break
        X=NX
    x=X@X.conj().T
    delta=np.array([h(z)-h(r) for z,r in zip(v[:,2],rr)])
    curvature=2*w@kappa if sign==1 else 0
    gap=L-np.sum(w*np.linalg.norm(g,axis=1))-curvature
    residual=np.linalg.norm((O-L*np.eye(len(O)))@T+nu*np.eye(len(O)))
    print('sign, cap, gradient gap between L and upper, curvature, residual, nu, lhs',sign,e,gap,curvature,residual,nu,sign*w@delta,flush=True)
    return {'sign':sign,'L':L,'nu':nu,'e':e,'rT':T.real.tolist(),'iT':T.imag.tolist(),'value':sign*w@delta}
if __name__=='__main__':
 ds=[25,26,27];A=getrho(2,ds);B=getrho(1,ds);Q=getQ(3);w=np.array([17,10,5])/32
 eA=.068733;eB=.034722
 d=[certificate(A,Q,w,eA,1),certificate(B,Q,w,eB,-1)]
 print('finite weighted cap',sum(x['value'] for x in d))
 (here/'dual_input.json').write_text(json.dumps(d)+'\n')
