"""Half-line node data on all sites needed to locate a time-dependent sign interface."""
from fractions import Fraction as F
from pathlib import Path
import csv
import split_kernel as k
from xxx_certificate import decimal_outward,sqrt_bounds
here=Path(__file__).resolve().parent
def solve(p,items,sites,cases):
    cache={}
    def moments(state,kept,unused,sites,delta):
        if not cache:
            labels=[x for x,_ in kept];ix={x:i for i,x in enumerate(labels)}
            w=4*p*(1-p);top=max(x.bit_count() for x in labels)
            wt=[w.numerator**n*w.denominator**(top-n) for n in range(top+1)]
            weights=[wt[x.bit_count()] for x in labels]
            pairs={}
            for d in sites:
                b=k.bit(d)
                pairs[d]=[(j,ix[x^b],wt[x.bit_count()-1]) for j,x in enumerate(labels) if x&b]
            cache.update(w=w,weights=weights,pairs=pairs)
        w,weight,pairs=cache['w'],cache['weights'],cache['pairs']
        r,i=map(lambda a:a.tolist(),state)
        mass=[v*(x*x+y*y) for v,x,y in zip(weight,r,i)]
        total=sum(mass);obs={}
        for d in sites:
            o=x=y=0
            for j,l,v in pairs[d]:
                o+=mass[j];x+=v*(r[l]*r[j]+i[l]*i[j]);y+=v*(r[l]*i[j]-i[l]*r[j])
            q=F(o,total);qphys=p*(1-q)+(1-p)*q+w*F(x,total)
            r2=(1-2*q)**2+4*w*F(x*x+y*y,total**2)
            assert 0<=qphys<=1 and 0<=r2<=1
            rl,rh=sqrt_bounds(r2);z=abs(1-2*qphys)
            sl,sh=sqrt_bounds(1-r2)
            obs[d]=max(0,sl-2*delta)**2,min(1,sh+2*delta)**2,max(0,z-2*delta)**2,min(1,z+2*delta)**2,delta
        return obs
    k.asymmetry=moments
    u=k.certify(p,items,66,cases,True)
    fp=here/f'refined_{p.denominator}.csv'
    with fp.open('w',newline='') as f:
        out=csv.writer(f);out.writerow(('time','d','mixed_lo','mixed_hi','axial2_lo','axial2_hi','trace_error_hi'))
        for t in sorted(u):
            for d,(a,b,c,e,err) in u[t][0].items():out.writerow((t,d,decimal_outward(a),decimal_outward(b,True),decimal_outward(c),decimal_outward(e,True),decimal_outward(err,True)))
    print(fp,flush=True)
def main():
    k.STEP_DEN=16;sites=(10,11,12,15,16,17,18);cases={F(j,16):sites for j in range(189,326,2)}
    items=k.configurations(67,True)
    for p in [F(1,2),F(1,4)]:solve(p,items,sites,cases)
if __name__=='__main__':main()
