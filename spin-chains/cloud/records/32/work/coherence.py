"""Continuous-time enclosure of the leading even Chebyshev term on the original chain."""
from windows import F, OUT, cf, csv, select, sqrtb, vol
from bell_sites import arc_interval, clip

def term(d,t,half):
    ranges=[]
    for p in (2,1):
        _,n,row,e=select(p,t,d,True)
        e+=half*sqrtb(F(p,4)*(1-F(p,4)))[1]
        center=2*F(row['u'+str(d)]);eps=F(2,10**6)
        lo,hi=arc_interval(clip(center-eps),clip(center+eps),e)
        pad=2*vol(n,d,(t+half).__ceil__(),p)
        ranges.append((clip(lo-pad),clip(hi+pad)))
    (al,ah),(bl,bh)=ranges
    return (F(2,3)*(al*al-bh*bh),F(2,3)*(ah*ah-bl*bl))

if __name__=='__main__':
    with (OUT/'first_term.csv').open('w') as f:
        out=csv.writer(f);out.writerow(['d','theta','halfwidth','first_term_lower','first_term_upper'])
        for t in map(F,('117','497/4','265/2','135')):
            for d in (23,24,25,26,27):
                h=F(1,2048);lo,hi=term(d,t,h)
                out.writerow([d,str(t),str(h),cf.core.outward(lo,False,10**8),cf.core.outward(hi,True,10**8)])
