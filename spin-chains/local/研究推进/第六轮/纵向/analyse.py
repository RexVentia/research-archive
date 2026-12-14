"""Finite trajectories only. Positive margins certify reversal if inputs are exact."""
import math,csv
from pathlib import Path
import numpy as np
from scipy.special import entr
from scipy.integrate import quad
D=Path(__file__).resolve().parent
P=D.parents[1]/'第五轮'
g=np.array([1.912225,-.738814,.265597])
ng=np.linalg.norm(g)
bands=[('inner',1.2,1.6),('middle',1.45,1.70),('outer',1.60,1.85)]
def save(name,rows):
    with (D/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def read(path):return np.genfromtxt(path,names=True,delimiter=',')
def load(path):
    return {(int(r['t']),int(r['d'])):np.array([2*r['cre'],-2*r['cim'],1-2*r['y']]) for r in read(path)}
def h(x):return entr((1+x)/2)+entr((1-x)/2)
def C(a):return h(a[...,2])-h(np.linalg.norm(a,axis=-1))
def bound(T,b):return .629698*T+b@g-2.177545
def sites(t,l,u):return range(math.ceil(l*math.sqrt(t)-.5),math.floor(u*math.sqrt(t)-.5)+1)
def run(rank,s):
    tag=f'N431_D{rank}_s{s}'
    a,b=[load(P/'远区关联'/f'{tag}_p{p}.csv') for p in [2,1]]
    raw=read(D/'pairs.csv' if rank==24 else P/'单键'/(tag+'.csv'))
    err=max(np.max(abs(a[int(r['t']),int(r['d'])]-[r['X'],r['Y'],r['Z']])) for r in raw)
    print(tag,'A single-site repeat max difference',err,'last loss',raw[-1]['loss'])
    assert err<1e-6
    z={(int(r['t']),int(r['d'])):r['ZZ'] for r in raw}
    end=int(raw[-1]['t']);rows=[];windows=[]
    def test(t,d):return bound(z[t,d],(b[t,d]+b[t,d+1])/2)
    for t in range(25,end+1,5):
        for name,l,u in bands:
            ds=list(sites(t,l,u));T=np.mean([z[t,d] for d in ds])
            A,B=[np.array([x[t,d+k] for d in ds for k in (0,1)]) for x in (a,b)]
            b0=B[::2].mean(0)@np.array([12,-5,0])/13
            Bm=B.mean(0);w=Bm@g/ng;v=bound(T,Bm)
            gap=(C(B)-C(A)).mean()
            assert gap>=v-1e-10
            rows.append(dict(rank=rank,t=t,band=name,first=ds[0],last=ds[-1],T=T,
              old_b=b0,old_pass=int(T>=.30 and b0>=.94),old_limit=np.log(2)-h(b0)-h(np.sqrt(max(0.,T))),
              Bx=Bm[0],By=Bm[1],Bz=Bm[2],projection=w,new_pass=int(T>=.30 and w>=.963),linear=v,
              pair_minus_G=gap,positive_bonds=sum(test(t,d)>0 for d in ds)))
    for name,_,_ in bands:
        a0=[q for q in rows if q['band']==name and q['t']<=325]
        print(rank,name,'last',a0[-1])
        for key in ['old_pass','new_pass','linear']:
            print(key,'last nonpositive t',max([q['t'] for q in a0 if q[key]<=0],default=0))
    # Same integration end for both ranks. Bin-center diagnostic, no interpolation bound here.
    for R in range(12,31):
        for K in (80,160,240,480,960):
            a0=K/(8*R*R);tc=(R/1.57)**2
            def q(t):return a0*np.sinc(a0*(t-tc)/np.pi)**8/(151*np.pi/315)
            est=seen=0.
            for t in range(25,min(325,end)+1,5):
                if (t,R) not in z:continue
                w=quad(q,t-2.5,t+2.5,epsabs=1e-14)[0]
                est+=w*test(t,R);seen+=w
            assert 0<=seen<=1+1e-9
            windows.append(dict(rank=rank,d=R,kappa=K,center=tc,seen=seen,estimate=est-4.875*(1-seen)))
    for K in (80,160,240,480,960):
        print(rank,K,[q['d'] for q in windows if q['kappa']==K and q['estimate']>0])
    return rows,windows,a,b
def blocks(a,b,end):
    tab={};rows=[]
    for t,d,r,y,k,v in read(D/'blocks.csv'):
        tab.setdefault((int(t),int(d),int(r)),np.zeros((2,2*int(r)+1)))[int(y),int(k)]=v
    for t in range(25,end+1,25):
        for name,l,u in bands:
            for r in (2,4,8):
                ds=[d for d in sites(t,l,u) if (t,d,r) in tab]
                if not ds:continue
                p=np.mean([tab[t,d,r] for d in ds],axis=0).clip(0)
                assert abs(p.sum()-1)<1e-9
                H=entr(p).sum()-entr(p.sum(0)).sum()
                A=np.mean([C(a[t,d]) for d in ds]);B=C(np.mean([b[t,d] for d in ds],axis=0))
                assert H>=A-1e-9
                rows.append(dict(t=t,band=name,radius=r,n=len(ds),total=len(sites(t,l,u)),conditional=H,mean_CA=A,CB_of_mean=B,margin=B-H))
    save('conditional.csv',rows)
if __name__=='__main__':
    r,w,_,_=run(16,2);s,v,a,b=run(24,3)
    save('bands.csv',r+s);save('windows.csv',w+v)
    blocks(a,b,s[-1]['t'])
    x={(q['t'],q['band']):q for q in r}
    diff=[dict(t=q['t'],band=q['band'],**{k:q[k]-x[q['t'],q['band']][k] for k in
      ['T','old_b','projection','linear','pair_minus_G']}) for q in s]
    save('drift24minus16.csv',diff)
    for k in ['T','old_b','projection','linear','pair_minus_G']:
        print(k,'max abs middle drift over t>=100',max(abs(q[k]) for q in diff if q['band']=='middle' and q['t']>=100))
