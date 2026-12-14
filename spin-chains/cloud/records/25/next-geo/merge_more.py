from gram_cert import *
from first_interp import gap
from fractions import Fraction as F
sys.path.insert(0,str(here.parent/'next-certs'/'continuation'))
import gram as gh
@cache
def wm(num,k,bins,j,cp):
    w,e=gh.make(num,8,F(2*k+1,2*bins),cp,j);return w,e
@cache
def hsbox(d,t,k,bins,p):
    data=db('Anew' if p==F(1,2) else 'Bnew',d);j=max(0,int(t*2)+4-176);out=[]
    for cp,kind in enumerate(['y','D'],1):
        w,e=wm(int(4*p),k,bins,j,cp);nodes=[data[t+F(i-j,2)][cp-1] for i in range(-3,5)];mn=sum(min(wi*a,wi*b) for wi,(a,b) in zip(w,nodes))-e;mx=sum(max(wi*a,wi*b) for wi,(a,b) in zip(w,nodes))+e
        shift=sqceil(cp*p*(1-p))/(4*bins)
        if cp==1:out.append((max(F(0),mn-shift),min(F(1),mx+shift)))
        else:out.append((max(F(0),sqrtb(max(F(0),mn))[0]-shift)**2,min(F(1,4),(sqrtb(max(F(0),mx))[1]+shift)**2)))
    return out

def bothgap(d,t,k,bins):
    vals=[]
    for nm,p,back in [('Anew',F(1,2),False),('Bnew',F(1,4),True)]:
        rr=hsbox(d,t,k,bins,p);a=oldboxes(d,t,k*8//bins,nm) if t<=F(171,2) else [(0,1),(0,F(1,4))];x=cuts(d,t,k,bins,p,back)
        yy=(max(rr[0][0],a[0][0]),min(rr[0][1],a[0][1]));dd=(max(rr[1][0],a[1][0],x if back else 0),min(rr[1][1],a[1][1],x if not back else F(1,4)));vals.append([yy,dd]);assert yy[0]<=yy[1] and dd[0]<=dd[1]
    return gap(*vals)
if __name__=='__main__':
    with (here/'combined_prefix.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['d','from','to','G_lower']);
        for d,start in [(23,F(4621,64)),(24,F(4907,64)),(25,F(5193,64)),(22,F(1107,16)),(21,F(2069,32)),(20,F(1863,32))]:
            t=start;bins=64;small=F(2)
            while t<F(85):
                base=F(int(t*2),2);k=int((t-base)*2*bins);lower=bothgap(d,base,k,bins)
                if lower<=0:break
                w.writerow([d,t,t+F(1,2*bins),c.outlo(lower)]);small=min(small,lower);t+=F(1,2*bins)
            f.flush();print(d,start,t,c.outlo(small),c.outlo(lower),flush=True)
