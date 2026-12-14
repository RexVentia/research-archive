"""Screen archived late nodes, then recompute top candidates by outward caps."""
import csv,sys
from fractions import Fraction as F
from forward28 import HERE,WORK
import numpy as np
from scipy.special import xlogy

def main():
    sys.path.insert(0,str(WORK/"continuation"))
    import prefix as old
    angles=np.linspace(-np.pi,np.pi,361)
    def entropy(p):
        return -xlogy(p,p)-xlogy(1-p,1-p)
    def extreme(row,err,sign):
        z,b=1-2*float(row["y28"]),2*float(row["u28"])
        v=np.array([z,b,np.sqrt(1-z*z-b*b)])
        tangent=np.array([b,-z,0])/np.hypot(z,b)
        normal=np.cross(v,tangent)
        a=2*np.arcsin(float(err))
        pts=v[:,None]*np.cos(a)+np.sin(a)*(tangent[:,None]*np.cos(angles)+normal[:,None]*np.sin(angles))
        g=entropy((1-pts[0])/2)-entropy((1-np.sqrt(np.maximum(0,1-pts[2]**2)))/2)
        return np.max(g) if sign==1 else np.min(g)
    sets=[{t for _,n,rows,_ in old.sources(p,True) if n==114 for t,row in rows.items()
           if "y28" in row and 120<=t<=140} for p in (2,1)]
    ts=sorted(sets[0]&sets[1])
    candidates=[]
    for t in ts:
        cap=[]
        for p,sign in ((2,1),(1,-1)):
            e,branch,row,_=old.choose(p,t,28)
            cap.append(extreme(row,e,sign))
        candidates.append((cap[0]-cap[1],t))
    with (HERE/"time_screen.csv").open("w",newline="") as f:
        writer=csv.writer(f);writer.writerow(["t","screen_upper_estimate","certified_G_upper"])
        for idx,(value,t) in enumerate(sorted(candidates)):
            certified=""
            if idx<8:
                cap=[]
                for p in (2,1):
                    e,branch,row,_=old.choose(p,t,28)
                    old.cf.core.fine.radius=lambda *_:e
                    lo,hi=old.cf.core.fine.asym(row,114,1,28,pieces=600)
                    volume_time=F((32*t).__ceil__(),32)
                    v=old.cf.volume(114,28,volume_time,p)
                    if t>=134:v=min(v,old.cf.volume(114,28,volume_time,p,b=8))
                    pad=old.cf.entropy_padding(row,p,28,e,v)
                    cap.append((lo-pad,hi+pad))
                certified=old.decimal(old.up(cap[0][1]-cap[1][0]))
            writer.writerow([str(t),value,certified]);f.flush()


if __name__=="__main__":
    main()
