"""Separate branch contribution, internal mixing, interference, and fixed-plane test."""
import numpy as np,csv
from pathlib import Path
from scipy.special import entr
D=Path(__file__).resolve().parent
def sq(v):return np.sum(v*v,axis=-1)
def h(x):return entr((1+x)/2)+entr((1-x)/2)
def C(r):return h(r[...,2])-h(np.sqrt(sq(r)))
def save(name,rows):
    with (D/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def read(tag,p):
    v=np.loadtxt(D/f'{tag}_p{p}.csv',delimiter=',',skiprows=1)
    # branch 1 is F Omega (CSV suffix 0 denotes the zero eigenspace).
    w=(p/4)**2
    mix=w*v[:,6:9]+(1-w)*v[:,9:12]
    e=2*np.sqrt(w*(1-w))
    pure=(mix+e*v[:,12:15])/(1+e*v[:,4,None])
    assert np.max(sq(pure))<1+1e-10
    name=tag.replace('N251','N431')
    other=np.genfromtxt(D.parent/'远区关联'/f'{name}_p{p}.csv',names=True,delimiter=',')
    tab={(r['t'],r['d']):[2*r['cre'],-2*r['cim'],1-2*r['y']] for r in other}
    ref=np.array([tab.get((t,d),[np.nan]*3) for t,d in v[:,:2]])
    return v,mix,pure,ref
def analyze(tag,end):
    A,a,ac,ar=read(tag,2);B,b,bc,br=read(tag,1)
    assert np.array_equal(A[:,:2],B[:,:2]) and A[-1,0]==end
    sep=3/16*sq(A[:,6:9]-A[:,9:12])
    inside=.25*(1-sq(A[:,6:9]))+.75*(1-sq(A[:,9:12]))
    assert np.max(abs(inside+sep+sq(a)-1))<1e-12
    flat=.22983*A[:,8]-.41181*A[:,11]+b@np.array([1.65913,-.68317,.23257])-1.94984
    result=[]
    for t in range(25,end+1,5):
        for band,l,r in [('inner',1.2,1.6),('middle',1.45,1.70),('outer',1.60,1.85)]:
            k=(A[:,0]==t)&(A[:,1]+.5>=l*np.sqrt(t))&(A[:,1]+.5<=r*np.sqrt(t))
            assert np.any(k) and np.isfinite(ar[k]).all() and np.isfinite(br[k]).all()
            u,v=A[k,8].mean(),A[k,11].mean()
            z=.25*u+.75*v
            ideal=C(b[k].mean(0))-h(z)+h(np.sqrt(1-3/16*(u-v)**2))
            err=lambda x,y:np.sqrt(sq(x[k]-y[k])).mean()
            result.append(dict(run=tag,t=t,band=band,d_min=int(A[k,1].min()),d_max=int(A[k,1].max()),
                A1z=u,A0z=v,Bx=b[k,0].mean(),By=b[k,1].mean(),Bz=b[k,2].mean(),
                separation=sep[k].mean(),internal=inside[k].mean(),lossB=1-sq(b[k,:2]).mean(),
                M1=1-sq(A[k,6:9]).mean(),M0=1-sq(A[k,9:12]).mean(),
                plane=flat[k].mean(),nonlinear=ideal,actual_center=(C(bc[k])-C(ac[k])).mean(),
                crossA=err(ac,a),crossB=err(bc,b),referenceA=err(ac,ar),referenceB=err(bc,br),
                overlapA=np.linalg.norm(A[k,4:6][0]),overlapB=np.linalg.norm(B[k,4:6][0]),
                max_loss=max(A[k,2:4].max(),B[k,2:4].max())))
            assert ideal>=result[-1]['plane']-1e-10
    return result, A,flat

def windows(tag,A,flat):
    # Smooth positive window, center t=4R²/9, half-bandwidth kappa/R².
    # Diagnostics from sampled central times, missing samples penalized.
    out=[]
    from scipy.integrate import quad
    norm=151*np.pi/315
    for R in range(12,30):
        ds=np.arange(R,R+max(1,int(np.floor(R/8))))
        for kappa in (240,480,960):
            a=kappa/(8*R*R);center=4*R*R/9
            def q(t):return a*np.sinc(a*(t-center)/np.pi)**8/norm
            est=seen=0.
            for t in range(25,int(A[-1,0])+1,5):
                k=(A[:,0]==t)&np.isin(A[:,1],ds)
                if k.sum()!=len(ds):continue
                v=quad(q,t-2.5,t+2.5,epsabs=1e-14)[0]
                est+=v*flat[k].mean();seen+=v
            # uniform pointwise lower bound -4.4 by vector norm
            assert 0<=seen<1+1e-10
            out.append(dict(run=tag,R=R,last=ds[-1],kappa=kappa,seen=seen,estimate=est-4.4*(1-seen)))
    return out

if __name__=='__main__':
    rows=[];cols=[]
    for tag,end in [('N431_D16_s2',400),('N251_D24_s3',200)]:
        data,A,flat=analyze(tag,end);rows.extend(data)
        win=windows(tag,A,flat);cols.extend(win)
        for b in ['inner','middle','outer']:
            v=[r for r in data if r['band']==b and r['t']>=100]
            print(tag,b,'min, max, last',min(r['plane'] for r in v),max(r['plane'] for r in v),v[-1]['plane'])
        for k in [240,480,960]:print(tag,k,[r['R'] for r in win if r['kappa']==k and r['estimate']>0])
    save('bands.csv',rows);save('windows.csv',cols)

