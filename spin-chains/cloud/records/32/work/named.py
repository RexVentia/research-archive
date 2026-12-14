"""Find a candidate using a floating search, then certify its whole time interval independently."""
from windows import *

def picks(d,start,stop,tag,pieces,half,manual=()):
    available=set.intersection(*(set().union(*(set(r) for _,_,r,_ in sources(p,True))) for p in (2,1)))
    times=sorted(t for t in available if start<=t<=stop and (4*t).denominator==1)
    opts=[]
    for t in times:
        a,b=[select(p,t,d,True) for p in (2,1)]
        high=optimize(a[2],d,float(a[3]),True)-optimize(b[2],d,float(b[3]),False)
        opts.append((float(high),t))
    ts=sorted(set(manual)|{v for _,v in sorted(opts)[:3]})
    with (OUT/f'named_{d}_{tag}.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['A','B','theta','d','halfwidth','G_lo','G_hi','A_radius','B_radius','A_volume','B_volume','A_padding','B_padding'])
        for t in ts:
            setup=[];names=[]
            for p in (2,1):
                name,n,row,e=select(p,t,d,True);assert n==114
                names.append(name);setup.append(({t:row},lambda row,t,e=e:e))
            ans=names+cf.calculate(*setup,t,d,half,pieces);w.writerow(ans);f.flush();print(ans,flush=True)
if __name__=='__main__':
    d,lo,hi,tag,pieces,h,*times=sys.argv[1:];picks(int(d),F(lo),F(hi),tag,int(pieces),F(h),list(map(F,times)))
