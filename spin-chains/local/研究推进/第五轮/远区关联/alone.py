"""A-only measurements are still meaningful beyond the paired horizon."""
from analyse import *
def main():
    rows=[]
    for run in labels():
        a,_,v,paired=load(run)
        for t in sorted({t for t,d in a if t>=100}):
            for zone,(lo,hi) in list(zones.items())[:2]:
                ds=[d for u,d in a if u==t and lo<=(d+.5)/math.sqrt(t)<hi]
                for rule,scale in rules.items():
                    m=9 if scale is None else odd(scale*math.sqrt(t))
                    p=np.array([v[t,d,m] for d in ds])
                    x=np.array([a[t,d] for d in ds])
                    det=4*(np.sqrt(p[:,0]*p[:,3])-np.sqrt(p[:,1]*p[:,2]))**2
                    ma=4*x[:,3]*(1-x[:,3])
                    assert np.max(det-ma)<1e-8
                    c=np.mean(-p[:,0]+p[:,1]+p[:,2]-p[:,3])
                    rows.append(dict(run=run,t=t,paired=int(t<=paired),zone=zone,rule=rule,m=m,first=min(ds),last=max(ds),MA=ma.mean(),c=c,hit=(1+c)/2,vote_floor=det.mean()))
    save('A_only.csv',rows)
if __name__=='__main__':main()
