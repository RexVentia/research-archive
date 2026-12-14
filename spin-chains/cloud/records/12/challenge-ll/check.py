import numpy as np, pandas as pd
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.special import entr
root=Path(__file__).resolve().parent
source=root.parent/'retry-numerics'
a=np.sqrt(2*np.log(2)/np.pi)
K=.5
def tri(x,F):
    u,v,w=F.reshape(3,3)
    return np.array([a*v,-a*u+(x/2)*w,-(x/2)*v]).ravel()
sol=solve_ivp(tri,(0.,23.),[0,0,1,1,0,0,0,1,0],method='DOP853',rtol=3e-12,atol=2e-14,dense_output=True)
def profile(x):
    x=np.atleast_1d(x)
    z=sol.sol(x*np.sqrt(2.))[2]
    y=(1-z)/2
    return y,np.sqrt(np.maximum(y*(1-y),0)),entr(y)+entr(1-y)
dfs=[]
for p in (25,50):
    D=pd.read_csv(source/f'N260_D24_step8_p{p}.csv')
    for col in D.columns[2:]: D=D.rename(columns={col:col+str(p)})
    dfs.append(D)
df=dfs[0].merge(dfs[1],on=['theta','d'])
df['xi']=(df.d+.5)/np.sqrt(df.theta)
df=df[(df.xi<=10)&(df.theta>=20)].copy()
df['pred_yB'],df['pred_cB'],df['pred_deltaB']=profile(df.xi)
for p in (25,50):
    df[f'r{p}']=np.hypot(1-2*df[f'occupation{p}'],2*df[f'coherence_abs{p}'])
df['G']=df.asymmetry50-df.asymmetry25
df['strict_margin']=df.pred_deltaB-np.log(2)+entr((1-df.r50)/2)+entr((1+df.r50)/2)
df['G_ub_r']=np.log(2)-entr((1-df.r50)/2)-entr((1+df.r50)/2)-df.asymmetry25
df['actual_margin']=(-df.G_ub_r)
at=df[df.theta.isin([30,50,80,120,150,180,210])]
at.to_csv(root/'slices.csv',index=False)
for t in [30,80,150,210]:
    sel=df[(df.theta==t)&(df.xi>=.6)&(df.xi<=2.5)]
    print(t, 'rmse y,c,Delta', [round(np.sqrt(np.mean((sel[obs]-sel[theory])**2)),4) for obs,theory in [('occupation25','pred_yB'),('coherence_abs25','pred_cB'),('asymmetry25','pred_deltaB')]])
    for x in [1,1.25,1.5,2]:
        row=sel.iloc[np.argmin(abs(sel.xi-x))]
        print(' xi %.4f d %d yB %.4f ell %.4f ΔB %.4f ell %.4f RA %.4f G %.4f Gbound %.4f'%(row.xi,row.d,row.occupation25,row.pred_yB,row.asymmetry25,row.pred_deltaB,row.r50,row.G,row.G_ub_r))
from scipy.special import erf
from csv import DictWriter
statistics=[]
for theta in (30,80,150,210):
    sel=df[(df.theta==theta)&df.xi.between(.6,2.5)].copy()
    w=erf(np.exp(-1j*np.pi/4)*sel.xi/np.sqrt(2))/np.sqrt(3)
    y=abs(w)**2/(1+abs(w)**2)
    rms=lambda x:float(np.sqrt(np.mean(np.asarray(x)**2)))
    statistics.append(dict(theta=theta,n=len(sel),y_ll_rmse=rms(sel.occupation25-sel.pred_yB),y_linear_rmse=rms(sel.occupation25-y),c_ll_rmse=rms(sel.coherence_abs25-sel.pred_cB),asymmetry_ll_rmse=rms(sel.asymmetry25-sel.pred_deltaB)))
pd.DataFrame(statistics).to_csv(root/'errors.csv',index=False)
ray=df[(df.theta>=40)&df.xi.between(1.17,1.34)]
pd.DataFrame([dict(count=len(ray),min_yB=ray.occupation25.min(),max_yB=ray.occupation25.max(),min_RB=ray.r25.min(),max_RA=ray.r50.max(),worst_gap=ray.G.max(),worst_orientation_free_upper=ray.G_ub_r.max())]).to_csv(root/'ray.csv',index=False)
ray[['theta','d','xi','occupation25','r25','r50','G','G_ub_r']].to_csv(root/'ray_points.csv',index=False)
for case in ('N144_D8_step4','N144_D16_step4','N144_D16_step8','N144_D24_step12','N260_D16_step6','N260_D24_step8'):
    case_rows=[]
    for pp in (25,50):
        tab=pd.read_csv(source/f'{case}_p{pp}.csv')
        tab['R']=np.hypot(1-2*tab.occupation,2*tab.coherence_abs)
        tab=tab[['theta','d','R','occupation','asymmetry']].rename(columns={key:key+str(pp) for key in ('R','occupation','asymmetry')})
        case_rows.append(tab)
    grid=case_rows[0].merge(case_rows[1],on=['theta','d'])
    ray=grid[(grid.theta>=40)&(((grid.d+.5)/np.sqrt(grid.theta)).between(1.17,1.34))]
    out=dict(case=case,count=len(ray),first=ray.theta.min(),last=ray.theta.max(),min_yB=ray.occupation25.min(),max_yB=ray.occupation25.max(),min_RB=ray.R25.min(),max_RA=ray.R50.max(),max_gap=(ray.asymmetry50-ray.asymmetry25).max())
    pd.DataFrame([out]).to_csv(root/'runs.csv',mode=('w' if case=='N144_D8_step4' else 'a'),header=(case=='N144_D8_step4'),index=False)
