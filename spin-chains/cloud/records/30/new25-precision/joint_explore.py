"""Estimate exact multi-site weighted gap extremum in a purified-state cap."""
from spatial import *
from scipy.linalg import sqrtm
from scipy.optimize import minimize_scalar
def getrho(p,ds,t=120,source=None):
 a=np.load(here.parent/'work24'/f'checkpoint_{p}_{t}.npz' if source is None else source)
 E=np.ones((1,1),complex)
 start=min(ds); n=len(ds);assert ds==list(range(start,start+n))
 for j in range(start):E=apply(E,a[f'arr_{j}'],np.eye(2))
 x=a[f'arr_{start}'];m=x.shape[0]
 for j in range(start+1,start+n):
  y=a[f'arr_{j}'];x=(x@y.reshape(y.shape[0],-1)).reshape(m,-1,y.shape[-1])
 es,V=np.linalg.eigh(E)
 y=(V.conj().T@x.reshape(m,-1)).reshape(x.shape)*np.sqrt(np.maximum(es,0))[:,None,None]
 y=y.transpose(1,0,2).reshape(2**n,-1);z=y@y.conj().T
 return z/z.trace()
def extremum(rho,Q,w,e,sign):
 es,V=np.linalg.eigh(rho);phi=(V*np.sqrt(np.maximum(es,0)))@V.conj().T;X=phi
 for it in range(80):
  R=X@X.conj().T;v=np.einsum('nqij,ji->nq',Q,R).real;rr=np.linalg.norm(v,axis=-1)
  g=np.arctanh(rr)[:,None]*v/rr[:,None];g[:,2]-=np.arctanh(v[:,2])
  A=np.einsum('n,nq,nqij->ij',w,g,Q);Y=A@X;D=sign*(Y-np.vdot(phi,Y).real*phi);D/=np.linalg.norm(D)
  T=phi*np.sqrt(1-e*e)+D*e
  if np.linalg.norm(T-X)<1e-12:break
  X=T
 return np.dot(w,[h(z)-h(r) for z,r in zip(v[:,2],rr)])
def getQ(n):return np.array([[np.kron(np.eye(2**j),np.kron(s,np.eye(2**(n-1-j)))) for s in pauli] for j in range(n)])
if __name__=='__main__':
 for d in range(22,28):
  ds=[d,d+1];n=2;A=getrho(2,ds);B=getrho(1,ds);Q=getQ(n)
  def fn(z):
   w=np.array([z,1-z]);return extremum(A,Q,w,.0687,1)-extremum(B,Q,w,.034,-1)
  res=minimize_scalar(fn,method='bounded',bounds=(0,1))
  print(d,res.x,res.fun,fn(1),fn(.5),flush=True)
