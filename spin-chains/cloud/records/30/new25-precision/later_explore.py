"""Three-site cap explorations on alternative archived evolution files."""
from joint_explore import *
from scipy.optimize import minimize
import argparse
sys.path.insert(0,str(here.parent/'new25-run'))
from confirm import branch,volume as single_volume,entropy_padding,records,sharp,center_start,verified_start
def volume(n,d,t,p):
    menu=(6,7,8) if t>=132 else (6,)
    return min(single_volume(n,d,t,p,b=b) for b in menu)
import audit
def data(t,p,kind):
    if kind=='short':
        rank=100 if p==2 else 84
        r=records(here/f'run_132_{p}_114_22_{rank}.csv');t=F(t);row=r[t]
        rad=center_start(132,p)+F(row['range_error'])+F(row['discard_error'])+F(2,10**6)+sharp(114,22,t-132,F(p,4))
        return here/f'prefix_{p}_{int(2*t)}.npz',rad,row
    if kind=='high':
        r=audit.read(p);rad=audit.rad(r[F(t)],F(t),p)-audit.start(p)+verified_start(p)
        return here/f'center_{p}_{t}.npz',rad,r[F(t)]
    if kind=='old':
        a,fun=branch('old',p)
        return here.parent/'work24'/f'checkpoint_{p}_{t}.npz',fun(a[F(t)],F(t)),a[F(t)]
    a,fun=branch(int(kind),p)
    return here.parent/'new25-run'/f'state_{kind}_{p}_{t}.npz',fun(a[F(t)],F(t)),a[F(t)]
def getopt(t,d,kind,si=3):
    ds=list(range(d,d+si));Q=getQ(si)
    a,eA,ra=data(t,2,kind);b,eB,rb=data(t,1,kind)
    A=getrho(2,ds,t,a); B=getrho(1,ds,t,b)
    pads=np.array([float(sum(entropy_padding(row,p,j,e,volume(114,j,F(t),p)) for p,e,row in [(2,eA,ra),(1,eB,rb)])) for j in ds])
    ea,eb=map(float,(eA,eB));best=None
    def obj(z,show=False):
        w=np.append(z,1-sum(z))
        a=extremum(A,Q,w,ea,1);b=extremum(B,Q,w,eb,-1)
        return np.dot(w,pads)+a-b
    res=minimize(obj,np.ones(si-1)/si,method='SLSQP',constraints=[{'type':'ineq','fun':lambda x:1-sum(x)}],bounds=[(0,1)]*(si-1),options={'ftol':1e-10})
    print(t,kind,ds,'e',ea,eb,'optimal',res.fun,np.append(res.x,1-sum(res.x)),'pads',pads,flush=True)
if __name__=='__main__':
    t=F(sys.argv[1]);kind=sys.argv[2];n=int(sys.argv[3]);ds=map(int,sys.argv[4].split(','))
    for d in ds:getopt(t,d,kind,n)
