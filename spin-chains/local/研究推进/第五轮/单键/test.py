"""Check the asymptotic nearest-Z criterion and finite block predictors."""
import csv
from pathlib import Path
import numpy as np
from scipy.special import entr
D=Path(__file__).resolve().parent
tag='N431_D16_s2'
def h(x):return entr((1-x)/2)+entr((1+x)/2)
def C(r):return h(r[...,2])-h(np.linalg.norm(r,axis=-1))
def save(name,rows):
    with (D/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def loss(R,m):
    assert m>=2 and m&(m-1)==0
    s=np.sqrt(.5/R)
    return (m-1)/(2*R)+2/m+1/m**2+sum((l+1)/R+s*(2*np.sqrt(l)+4*l*l*s+4/l)
            for l in [2**j for j in range(1,m.bit_length()-1)])
def table():
    data=np.genfromtxt(D/(tag+'.csv'),delimiter=',',names=True)
    def load(p):
        v=np.genfromtxt(D.parent/'远区关联'/f'{tag}_p{p}.csv',delimiter=',',names=True)
        lut={(r['t'],r['d']):[2*r['cre'],-2*r['cim'],1-2*r['y']] for r in v}
        return np.array([lut[r['t'],r['d']] for r in data])
    A,B=load(2),load(1)
    diff=np.max(abs(A-np.stack([data[k] for k in 'XYZ'],axis=1)))
    print('independent run, max A difference',diff)
    assert diff<1e-5
    T=np.stack([data[x+y] for x in 'XYZ' for y in 'XYZ'],axis=1)
    f=(1-np.sum(T*T,axis=1))/2
    blocks={}
    for row in np.genfromtxt(D/(tag+'_blocks.csv'),delimiter=',',names=True):
        t,d,m,k,p=row
        blocks.setdefault((t,d,int(m)),np.zeros(int(m)+1))[int(k)]=p
    rows=[];local=[]
    for t in range(25,401,5):
        for band,l,r in [('inner',1.2,1.6),('middle',1.45,1.70),('outer',1.60,1.85)]:
            k=(data['t']==t)&(data['d']+.5>=l*np.sqrt(t))&(data['d']+.5<=r*np.sqrt(t))
            q=data['ZZ'][k].mean()
            CB=C(B[k].mean(0))
            b=(12*B[k,0]-5*B[k,1]).mean()/13
            # Include right endpoints for the pair-averaged test.
            idx=np.flatnonzero(k);assert np.all(data['d'][idx+1]==data['d'][idx]+1)
            bl=np.mean([np.sum(B[j,:2]**2,axis=1).mean() for j in (idx,idx+1)])
            rows.append(dict(t=t,band=band,n=int(k.sum()),ZZ=q,CB=CB,b=b,two_readings=np.log(2)-h(b)-h(np.sqrt(max(0.,q))),
                limiting_score=CB-h(np.sqrt(max(0.,q))),pair_score=f[k].mean()+bl-1,
                half_frob=f[k].mean(),B_loss=1-bl,G=(C(A[k])-C(B[k])).mean()))
            if t%25:continue
            for m in (2,4,8,16):
                v=np.mean([blocks[t,d,m] for d in data['d'][k]],axis=0)
                u=np.arange(m)
                # Uniform random target within the block. Predict from other m-1 outcomes' count.
                p=v[:-1]*(m-u)/m;n=v[1:]*(u+1)/m
                assert abs((p+n).sum()-1)<1e-9
                H=(entr(p)+entr(n)-entr(p+n)).sum()
                Q=sum((p-n)**2/(p+n))
                m2=v@((1-2*np.arange(m+1)/m)**2)
                assert Q+1e-10>=(1+2/m)*m2-2/m-1/m**2
                if m==2:assert abs(2*m2-1-q)<1e-8
                L=loss(int(k.sum()),m)
                assert m2+L+1e-8>=q
                local.append(dict(t=t,band=band,m=m,count_second=m2,explained=Q,conditional_entropy=H))
    save('bands.csv',rows);save('blocks.csv',local)
    for b in ['inner','middle','outer']:
        v=[r for r in rows if r['band']==b and r['t']>=100]
        print(b,v[-1],min(r['limiting_score'] for r in v),min(r['pair_score'] for r in v))
    err=[]
    for R in [10**k for k in range(1,13)]:
        e,m=min((loss(R,2**j),2**j) for j in range(1,22))
        err.append(dict(R=R,m=m,error=e))
    save('cost.csv',err)
if __name__=='__main__':table()
