"""Certified fixed windows via the original curvature budget and sharpened node enclosures."""
import csv,sys
from fractions import Fraction as F
from retime import HERE,proof,choose,decimal,up
from windows import sources,curvature
from propose import optimize

def common(d):
    return sorted(set.intersection(*(set().union(*(set(t for t,r in rs.items() if 'u'+str(d) in r) for name,n,rs,fn in sources(p,True) if n==114)) for p in (2,1))))
def run(tag):
    if tag=='scan':
        for d in range(26,32):
            trial=[]
            for t in common(d):
                if not (120<=t<=140 and (4*t).denominator==1):continue
                aa,bb=[choose(p,t,d) for p in (2,1)]
                trial.append((optimize(aa[2],d,float(aa[0]),True)-optimize(bb[2],d,float(bb[0]),False),t))
            print(d,[(str(t),round(v,6)) for v,t in sorted(trial)[:5]],flush=True)
        return
    d=26
    ts=[t for t in common(d) if 127<=t<=140 and (120*t).denominator==1]
    # Include nodes from both direct and transferred branches for the end of the window.
    assert {F(127),F(130),F(137),F(140)}<=set(ts)
    assert max(r-l for l,r in zip(ts,ts[1:]))<=F(1,2)
    gs={}
    with (HERE/'window_nodes.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['theta','G26_upper'])
        for t in ts:
            gs[t]=F(proof(t,26,F(0),112)[4])
            w.writerow([str(t),decimal(gs[t])]);f.flush()
    with (HERE/'moving_windows.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['d','start','end','nodes','trapezoid','curvature_budget','average_upper'])
        for l,r in ((127,137),(130,140)):
            use=[t for t in ts if l<=t<=r];raw=extra=F(0)
            for t,u in zip(use,use[1:]):
                raw+=(u-t)*(gs[t]+gs[u])/2
                extra+=(u-t)*curvature(t,u,26,True)
            result=[26,l,r,len(use),decimal(up(raw/(r-l))),decimal(up(extra/(r-l))),decimal(up((raw+extra)/(r-l)))]
            print(result,flush=True);w.writerow(result)
if __name__=='__main__':run(sys.argv[1])
