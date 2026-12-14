from hermitian import *
import merge_more as base_merge
@cache
def specbox(d,t,k,bins,p):
    data=db('Anew' if p==F(1,2) else 'Bnew',d);j=max(0,int(t*2)+4-176);out=[]
    for cp,kind in enumerate(['y','D'],1):
        if cp==1:w,e=wm(int(4*p),k,bins,j,cp);eh=el=e
        else:w,eh,el=errors(p,cp,k,bins,j)
        nodes=[data[t+F(i-j,2)][cp-1] for i in range(-3,5)];mn=sum(min(wi*a,wi*b) for wi,(a,b) in zip(w,nodes))-el;mx=sum(max(wi*a,wi*b) for wi,(a,b) in zip(w,nodes))+eh
        shift=sqceil(cp*p*(1-p))/(4*bins)
        if cp==1:out.append((max(F(0),mn-shift),min(F(1),mx+shift)))
        else:out.append((max(F(0),sqrtb(max(F(0),mn))[0]-shift)**2,min(F(1,4),(sqrtb(max(F(0),mx))[1]+shift)**2)))
    return out
base_merge.hsbox=specbox
if __name__=='__main__':
    with (here/'signed_prefix.csv').open('w') as f:
        wtr=csv.writer(f);wtr.writerow(['d','from','to','G_lower']);
        for d,start in [(23,F(2359,32)),(20,F(481,8)),(24,F(1227,16)),(25,F(2597,32)),(21,F(1035,16)),(22,F(2215,32))]:
            t=start;bins=128;small=F(2)
            while t<F(85):
                j=F(int(t*2),2);k=int((t-j)*2*bins);lower=bothgap(d,j,k,bins)
                if lower<=0:break
                wtr.writerow([d,t,t+F(1,2*bins),c.outlo(lower)]);small=min(small,lower);t+=F(1,2*bins)
            print(d,start,t,c.outlo(small),c.outlo(lower),flush=True);f.flush()
