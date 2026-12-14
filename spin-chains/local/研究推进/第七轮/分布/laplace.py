"""Original normalized F(2.3)-F(2.7). Integrate the kernel exactly over bins."""
from common import *
from ellipsoid import basis
def survival(s):
    return (2.7*np.exp(-2.3*s)-2.3*np.exp(-2.7*s))/.4
def weightsR(t,R,step):
    return survival((t-step/2)/R**2)-survival((t+step/2)/R**2)
def field(u,v):return (v[...,:2]**2).sum(-1)-(u**2).sum(-1)
def run(rank):
    a,b=raw(rank,2),raw(rank,1);end=min(max(k[0] for k in g) for g in [a,b])
    assert end=={16:750,24:400}[rank]
    corr={(int(r['t']),int(r['d'])):np.array([float(r[x+y]) for x in 'XYZ' for y in 'XYZ']).reshape(3,3) for r in read(D/(tags[rank]+'_p2.csv'))}
    out=[]
    for R in range(6,33):
        for step in (5,10):
            ts=np.array([t for t in range(step,end+1,step) if (t,2*R-1) in a and (t,2*R-1) in b])
            if len(ts)==0:continue
            u,v=[np.array([[g[t,j][:3] for j in range(R,2*R)] for t in ts]) for g in (a,b)]
            T=np.array([[corr[t,j] for j in range(R,2*R)] for t in ts])
            w=weightsR(ts,R,step)
            start=1-survival((ts[0]-step/2)/R**2);tail=survival((ts[-1]+step/2)/R**2)
            assert min(w)>0 and abs(w.sum()+start+tail-1)<1e-12
            full=w@field(u,v).mean(1)
            for n in sorted(set([1,2,4,math.ceil(math.log(2*R)**1.25),R])):
                if n>R:continue
                cu=cv=spec=0.
                for ix in np.array_split(np.arange(R),n):
                    Y=T[:,ix].mean(1)
                    rho=(np.eye(4)+np.einsum('tij,ijab->tab',Y,basis))/4
                    det=np.linalg.det(rho).real
                    lam=np.linalg.eigvalsh(Y@Y.transpose(0,2,1))[:,-1]+(1-(Y*Y).sum((1,2)))/2+8*np.sqrt(det.clip(0))
                    assert ((u[:,ix].mean(1)**2).sum(1)<=lam+1e-7).all()
                    spec+=len(ix)/R*(w@((v[:,ix,:2].mean(1)**2).sum(1)-lam))
                    for z,isA in [(u[:,ix],True),(v[:,ix,:2],False)]:
                        var=((z-z.mean(1,keepdims=True))**2).sum(2).mean(1)
                        if isA:cu+=len(ix)/R*(w@var)
                        else:cv+=len(ix)/R*(w@var)
                coarse=full+cu-cv
                out.append([rank,R,step,n,ts[0],ts[-1],start,tail,full,full-start-tail,full+start+tail,coarse,cu,cv,spec-start-tail])
    print(rank,'positive with missing weight penalty',runs(r[1] for r in out if r[2]==5 and r[3]==r[1] and r[9]>0))
    return out
if __name__=='__main__':
    save(D/'laplace.csv','rank R step blocks start end missing_early missing_late measured lower upper coarse varA varB spectral_minus_tail',run(16)+run(24))
