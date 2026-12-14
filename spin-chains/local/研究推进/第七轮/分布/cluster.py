"""Cluster A's Z histograms only. Reuse early fixed predictors on later times."""
from common import *
def records(rank):
    a,b=raw(rank,2),raw(rank,1)
    for r in read(D/(tags[rank]+'_p2_blocks.csv')):
        t,j,n=map(int,(r['t'],r['d'],r['length']))
        d=j+n//2;x=(d+.5)/math.sqrt(t)
        if n!=9 or not (.65<=x<=2.25) or t<75:continue
        p=np.array([float(r[f'p{k}']) for k in range(10)]).clip(0);p/=p.sum()
        u,v=[np.array([g[t,i][:3] for i in range(j,j+n)]) for g in (a,b)]
        assert abs(p@(1-2*np.arange(10)/9)-u[:,2].mean())<1e-7
        yield rank,t,d,x,p,C(v.mean(0)),C(u).mean(),C(v).mean()-C(u).mean()
def table(p):
    x=np.arange(10)/9.
    return np.stack([(p*(1-x))[:-1],(p*x)[1:]])
data=list(records(24))+list(records(16))
train=[r for r in data if r[0]==24 and r[1]<=200]
def fit(k):
    y=np.sqrt([r[4] for r in train])
    c=[y.mean(0)]
    while len(c)<k:c.append(y[np.argmax(np.min(((y[:,None]-c)**2).sum(2),1))])
    for _ in range(100):
        labels=np.argmin(((y[:,None]-c)**2).sum(2),1)
        new=np.array([y[labels==j].mean(0) for j in range(k)])
        if np.array_equal(new,c):break
        c=new
    else:raise AssertionError()
    ids=sorted(range(k),key=lambda j:np.median([row[3] for i,row in enumerate(train) if labels[i]==j]))
    groups=[[row[4] for i,row in enumerate(train) if labels[i]==j] for j in ids]
    return c[ids],np.array([np.mean(x,0) for x in groups])
out=[];centers=[];summary=[]
for k in (3,4,5):
    c,ps=fit(k)
    for j,(v,p) in enumerate(zip(c,ps),1):centers.append([k,j,*v,*p])
    agg={}
    for rank,t,d,x,p,cb,ca,actual in data:
        j=np.argmin(((p**.5-c)**2).sum(1))
        q=table(p);u=table(ps[j])+1e-15;logprob=np.log(u/u.sum(0))
        fixed=cb+(q*logprob).sum()
        best=cb-entr(q).sum()+entr(q.sum(0)).sum()
        assert fixed<=best+1e-9 and best<=actual+1e-8
        phase='early' if t<=200 else 'overlap' if t<=400 else 'late'
        out.append([k,rank,t,d,x,j+1,phase,np.linalg.norm(np.sqrt(p)-c[j]),cb,ca,fixed,best,actual])
        agg.setdefault((rank,phase,j+1),[]).append([x,fixed,best,actual])
    for key,values in sorted(agg.items()):
        x,f,b,r=np.array(values).T
        summary.append([k,*key,len(x),*np.quantile(x,[.1,.5,.9]),np.median(f),sum(f>0),sum(b>0),np.median(r),sum(r>0)])
        if k==4 and key[1]=='late':print(key,len(x),np.round(np.quantile(x,[.1,.5,.9]),3),round(np.median(f),5),sum(f>0),sum(b>0),round(np.median(r),4),sum(r>0))
save(D/'centers.csv','k group '+' '.join(f'{s}{i}' for s in ['root','p'] for i in range(10)),centers)
save(D/'cluster.csv','k rank t center x group phase distance CBmean CA fixed best minusG',out)
save(D/'groups.csv','k rank phase group windows x10 x50 x90 fixed_median fixed_positive best_positive actual_median actual_positive',summary)
a={(r[2],r[3]):r[5] for r in out if r[0]==4 and r[1]==24 and r[6]=='overlap'}
z=[a[r[2],r[3]]==r[5] for r in out if r[0]==4 and r[1]==16 and r[6]=='overlap' and (r[2],r[3]) in a]
print('held times, rank label agreement',sum(z),len(z))
