"""Small-matrix checks, plus new summaries of existing B trajectories. No time evolution."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from pathlib import Path
import numpy as np, math, json, csv
D=Path(__file__).resolve().parent
prev=D.parents[1]/'第五轮'
def swap(n,i,j):
    k=np.arange(2**n)
    x=((k>>i)^(k>>j))&1
    return np.eye(2**n)[k^(x<<i)^(x<<j)]
def deficiency(n,sites):
    I=np.eye(2**n)
    return sum(4*(I-swap(n,i,j))/len(sites)**2 for i in sites for j in sites if i<j)
def bound(L,u):
    return (2+2/L)*(u+1)**2/(L*u)*(1+2*(L-1)/(u+1))**2
def checks():
    records=[]
    for n in (4,5,6):
      I=np.eye(2**(n+1));J=np.vstack((np.eye(2**n),np.zeros((2**n,2**n))))
      # Local basis a,b throughout, auxiliary = high bit. B changes total defect number by at most one.
      for u in (.3,1.,3.,15.,120.):
        Ls=[(u*I+swap(n+1,j,n))/(u+1) for j in range(n)]
        B=(np.eye(2)+2*u*np.array([[.5,math.sqrt(.75)],[math.sqrt(.75),-.5]]))/(1+2*u)
        V=np.linalg.multi_dot(Ls); A=J.T@V.T@np.kron(B,np.eye(2**n))@V@J
        mu=B[0,0]
        for r in (0,1,2):
            cols=[j for j in range(2**n) if j.bit_count()<=r]
            assert np.linalg.norm((A-mu*np.eye(2**n))[:,cols],2)<=4*math.sqrt((r+1)/(u+1))+1e-11
        for L in (2,3):
            W=np.linalg.multi_dot(Ls[:L][::-1]);K=bound(L,u)
            H=deficiency(n+1,range(L))
            block=np.linalg.eigvalsh(K*(I-W.T@W)-W.T@H@W).min()
            cost=sum(deficiency(n,range(i,i+L)) for i in range(0,n-L+1,L))
            sandwich=np.linalg.eigvalsh(A@cost@A).max()/K
            bulk=sum((np.eye(2**n)-swap(n,i,i+1))/2 for i in range(n-1))
            energy=np.linalg.eigvalsh(8*L*bulk-cost).min()
            assert block>=-1e-9 and sandwich<=1+1e-9 and energy>=-1e-9
            records.append(dict(n=n,u=u,L=L,min_block=float(block),sandwich_ratio=float(sandwich),min_energy=float(energy)))
    return records

def g(v):
    h=(1+math.sqrt(min(1,max(0,v))))/2
    return -h*math.log(h)-(1-h)*math.log(1-h) if h<1 else 0.
def threshold(T):
    lo,hi=0.,1.
    for _ in range(60):
        v=(lo+hi)/2
        if g(v)+g(T)>math.log(2):lo=v
        else:hi=v
    return hi
def read(path):
    with path.open() as f:return list(csv.DictReader(f))
def bands():
    A={(int(q['t']),int(q['d'])):float(q['ZZ']) for q in read(prev/'单键'/'N431_D16_s2.csv')}
    rows=[]
    for tag in ('N431_D16_s2','N431_D24_s3','N521_D16_s2'):
        data=read(prev/'远区关联'/(tag+'_p1.csv'))
        for t in sorted({int(q['t']) for q in data if int(q['t'])>=100}):
            sites={int(q['d']):np.array([2*float(q['cre']),-2*float(q['cim']),1-2*float(q['y'])]) for q in data if int(q['t'])==t}
            for name,lo,hi in [('inner',1.2,1.6),('middle',1.45,1.7),('outer',1.6,1.85),('wide',1.2,1.85)]:
                ds=[j for j in sites if lo<=(j+.5)/math.sqrt(t)<hi]
                if not ds:continue
                r=np.array([sites[j] for j in ds]);xy=r[:,:2];b=xy.mean(axis=0)
                opt=float(np.linalg.norm(b));u=float((xy**2).sum()/len(ds));z=float((r[:,2]**2).mean())
                split=float(sum(len(v)*np.linalg.norm(v.mean(axis=0))**2 for v in np.array_split(xy,min(2,len(ds))))/len(ds))
                row=dict(tag=tag,t=t,band=name,first=min(ds),last=max(ds),n=len(ds),fixed=float(b@[12/13,-5/13]),rotated=opt,angle_deg=math.degrees(math.atan2(b[1],b[0])),transverse_sq=u,one_block_loss=u-opt**2,two_block_loss=u-split,zmean_sq=z,local_mixedness=1-u-z)
                if tag=='N431_D16_s2' and all((t,j) in A for j in ds):
                    T=float(np.mean([A[t,j] for j in ds]))
                    row.update(T_A=T,required_sq=threshold(T),asymptotic_score=math.log(2)-g(T)-g(opt**2))
                rows.append(row)
    with (D/'axes.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
    for q in rows:
        if q['band']=='middle' and q['t'] in (325,400,600):print(q)
if __name__=='__main__':
    tests=checks()
    summary=dict(T03_threshold=threshold(.30),cases=len(tests),max_sandwich_ratio=max(q['sandwich_ratio'] for q in tests),min_block=min(q['min_block'] for q in tests),min_energy=min(q['min_energy'] for q in tests))
    print(summary)
    (D/'operator_checks.json').write_text(json.dumps(dict(summary=summary,tests=tests),indent=2)+'\n')
    bands()

