"""Compare profile dilation laws normalized at t=175; report rank drift separately."""
from common import *
def profile(r,t,x):
    y=sorted((d,v) for (tt,d),v in r.items() if tt==t)
    d,v=zip(*y);u=(np.array(d)+.5)/math.sqrt(t)
    assert min(x)>=u[0] and max(x)<=u[-1]
    return np.stack([np.interp(x,u,z) for z in np.array(v).T],1)
def summarize():
    grid=np.linspace(.9,1.95,85);out=[];drift=[]
    for p in (2,1):
        a=raw(24,p);b=raw(16,p)
        for t in range(100,401,25):
            d=np.abs(profile(a,t,grid)-profile(b,t,grid))
            drift.append([p,t,np.max(d[:,:3]),np.max(d[:,3])])
        for rank,x,stop in [(16,b,750),(24,a,400)]:
            for t in range(225,stop+1,25):
                obs=profile(x,t,grid)
                for power in (-.5,0,.5,1):
                    pred=profile(x,175,grid*(math.log(175)/math.log(t))**power)
                    err=np.sqrt(np.mean((pred-obs)**2,axis=0))
                    out.append([p,rank,t,power,*err])
    save(D/'scale.csv','p rank t exponent X Y Z ZZ',out)
    save(D/'drift.csv','p t max_component max_ZZ',drift)
    for p in (2,1):
        print('p, drift',p,np.max([r[2:] for r in drift if r[0]==p],0))
        for power in (-.5,0,.5,1):
            print(power,np.round(np.mean([r[4:] for r in out if r[0]==p and r[2]>400 and r[3]==power],0),5))
if __name__=='__main__':summarize()
