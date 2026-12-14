"""Direct product-state check for the instantaneous-current obstruction."""
import numpy as np, math, json
from pathlib import Path
r=lambda p:np.array([2*math.sqrt(p*(1-p)),0.,1-2*p])
r0=r(.25)
v=np.array([12.,-5.,0.])/13
e=np.array([1/math.sqrt(6),-1/math.sqrt(3),1/math.sqrt(2)])
c=r0@e
def run(K):
    R=2**(10+K)
    profiles=[]
    theory=0.
    for k in range(K):
        l=2**(10+k)
        a=(2*math.pi/l)*np.arange(l)[:,None]
        profiles.append(c*e+np.cos(a)*(r0-c*e)+np.sin(a)*np.cross(e,r0))
        theory+=l*(1-c*c)*math.sin(2*math.pi/l)
    s=np.vstack(profiles+[r0])
    wave_E=np.sum(np.diff(s,axis=0)**2)/8
    def extra(d):
        head=np.stack((r(.25-d),r(.25+d),r0))
        return -d+wave_E+np.sum(np.diff(head,axis=0)**2)/8
    lo,hi=0.,.02
    assert extra(lo)>0>extra(hi)
    for _ in range(64):
        d=(lo+hi)/2
        if extra(d)>0:lo=d
        else:hi=d
    val=float(np.cross(s[:-1],s[1:]).sum(axis=0)@v/2)
    err=abs(val-theory*(v@e)/2)
    assert abs(extra(d))<1e-14 and abs((s[:,2]-.5).sum())<1e-9 and err<1e-9
    # The double-row observable on a product reduces to a two-dimensional map.
    # Store the Hermitian auxiliary matrix as h I + x X + y Y + t Z.
    u=2**(11+K//2)
    z,q=1/(1+u),u/(1+u)
    h,x,y,t=1/(1+2*u),0.,0.,2*u/(1+2*u)
    prefix=np.broadcast_to(r0,(R-2,3))
    for a,b,c0 in np.vstack((r(.25-d),r(.25+d),prefix,s)):
        h,x,y,t=(q+z*z)*h+z*(a*x+b*y+c0*t),q*x+q*z*h*a,q*y+q*z*h*b,q*t+q*z*h*c0
    conserved_test=float(h+r0@[x,y,t])
    conserved_B=(1+u)/(1+2*u)
    assert conserved_test<conserved_B
    return dict(K=K,R=R,d=d,energy_error=float(extra(d)),net_z_error=float((s[:,2]-.5).sum()),scaled_derivative=val/K,current_formula_error=float(err),u=u,conserved_test=conserved_test,conserved_B=conserved_B)
if __name__=='__main__':
    out=dict(limit=float(math.pi*(1-c*c)*(v@e)),tests=[run(K) for K in range(1,9)])
    Path(__file__).with_name('loop_checks.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out['limit'],out['tests'][-1])

