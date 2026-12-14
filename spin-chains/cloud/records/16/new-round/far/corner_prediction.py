"""Check the previously fixed Landau-Lifshitz B corner at later quantum times."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar,brentq
from scipy.special import erf, entr
here=Path(__file__).resolve().parent
archive=here.parents[1]/'horizon-front'
a=np.sqrt(2*np.log(2)/np.pi)
def rhs(s,frame):
    u,v,w=frame.reshape(3,3)
    return np.asarray([a*v,-a*u+s*w/2,-s*v/2]).ravel()
def h(q):
    return entr(q)+entr(1-q)
def F(v):
    return h((1-np.sqrt(np.maximum(0,1-4*v)))/2)
sol=solve_ivp(rhs,(0,12),[0,0,1,1,0,0,0,1,0],rtol=3e-12,atol=2e-14,method='DOP853',dense_output=True)
assert sol.success
def qll(x):
    return (1-sol.sol(np.sqrt(2)*x)[2])/2
res=minimize_scalar(lambda x: -qll(x),bounds=(1.5,2.3),method='bounded')
xpk,ypk=res.x,-res.fun
alpha=brentq(lambda t2:F(t2/4)-(np.log(2)-h(ypk)),0,1)
print('first peak xi,occupation,critical environment T_A squared (pure B):',xpk,ypk,alpha)
out=[]
for pb in sorted(archive.glob('*_p25.csv.gz')):
    mode=pb.name.split('_p25')[0]
    b=pd.read_csv(pb)
    bb=b[b.theta.isin([50,100,200,400,600,800,1000])].copy()
    xx=(bb.d+.5)/np.sqrt(bb.theta)
    bb['xi']=xx
    region=bb[bb.xi.between(.6,2.5)].copy()
    region['ll']=qll(region.xi.to_numpy())
    w=erf(np.exp(-1j*np.pi/4)*region.xi.to_numpy()/np.sqrt(2))/np.sqrt(3)
    region['linear']=abs(w)**2/(1+abs(w)**2)
    for t,group in region.groupby('theta'):
        def err(actual,pred):
            return np.sqrt(np.mean((actual-pred)**2))
        out.append([mode,t,len(group),err(group.occupation,group.ll),
                    err(group.occupation,group.linear),err(group.asymmetry,h(group.ll))])
tbl=pd.DataFrame(out,columns=['mode','theta','n','q_ll_rmse','q_linear_rmse','asymmetry_pure_ll_rmse'])
tbl.to_csv(here/'corner_heldout.csv',index=False)
print(tbl.groupby('theta')[tbl.columns[3:].tolist()].agg(['min','max']).to_string())
out=[]
for pb in sorted(archive.glob('*_p25.csv.gz')):
    mode=pb.name.split('_p25')[0]
    b=pd.read_csv(pb)
    a_data=pd.read_csv(pb.with_name(mode+'_p50.csv.gz'))
    z=b.merge(a_data,on=['theta','d'],suffixes=('_b','_a'))
    z['xi']=(z.d+.5)/np.sqrt(z.theta)
    z=z[z.xi.between(1.85,2.05)].copy()
    for prep in 'ab':
        q=z['occupation_'+prep]
        lam=z['small_eigenvalue_'+prep]
        z['T2_'+prep]=lam*(1-lam)/(q*(1-q))
    z['G']=z.asymmetry_a-z.asymmetry_b
    z['G_upper']=np.log(2)-F(z.T2_a/4)-z.asymmetry_b
    for first in (100,200,500):
        r=z[z.theta>=first]
        out.append([mode,first,r.theta.max(),len(r),r.occupation_b.min(),r.occupation_b.max(),
                    r.T2_b.max(),r.T2_a.min(),r.G.max(),r.G_upper.max()])
belt=pd.DataFrame(out,columns='mode theta_min theta_max n qB_min qB_max TB2_max TA2_min G_max G_upper_max'.split())
belt.to_csv(here/'first_peak_belt.csv',index=False)
print('First-peak belt')
print(belt.groupby('theta_min').agg(dict(n='sum',qB_min='min',qB_max='max',TB2_max='max',TA2_min='min',G_max='max',G_upper_max='max')).to_string())
