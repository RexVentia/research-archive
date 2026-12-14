from amplitudes import *
from first_interp import gap
from energy import sqceil
from decide import sqrtb

def up(v,den=10**12):return F((v*den).__ceil__(),den)
def dn(v,den=10**12):return -up(-v,den)
def absbounds(z):return sqrtb(z[0]*z[0]+z[1]*z[1])

def certified(ts,pri,p):
    _,coef=solve(ts,np.array(pri),p);v=[(F(1),F(0))]+[(F(-int(round(x.real*10**7)),10**7),F(-int(round(x.imag*10**7)),10**7)) for x in coef];aa=[absbounds(z) for z in v];quad=sum(z[0]*z[0]+z[1]*z[1] for z in v)
    for i in range(len(v)):
        ar,ai=v[i]
        for j in range(i+1,len(v)):
            br,bi=v[j];(gr,gi),eps=ch(p,ts[j]-ts[i]);quad+=2*((ar*br+ai*bi)*gr-(ar*bi-ai*br)*gi+aa[i][1]*aa[j][1]*eps)
    assert quad>=0
    return list(zip([dn(a) for a,b in aa[1:]],[up(b) for a,b in aa[1:]])),up(sqceil(quad))
@cache
def template(k,bins,p,back):
    xs=[F(j,2) for j in range(-2,4)];x=F(2*k+1,4*bins);idx=2 if x<F(1,4) else 3
    if back:
        ts=[xs[idx],x]+[v for j,v in enumerate(xs) if j!=idx];pri=[.052]+[.075]*5
    else: ts=[x]+xs;pri=[.085]*6
    weights,res=certified(ts,pri,p);return weights,res,idx
@cache
def nodes(d,t,p):
    nm='Anew' if p==F(1,2) else 'Bnew';rs=db(nm,d);return [(dn(sqrtb(rs[t+F(j,2)][1][0])[0]),up(sqrtb(rs[t+F(j,2)][1][1])[1])) for j in range(-2,4)]
def cuts(d,t,k,bins,p,back):
    weights,res,idx=template(k,bins,p,back);am=nodes(d,t,p);speed=sqceil(2*p*(1-p))/(4*bins)
    if not back:return min(F(1,4),up((sum(wh*ah for (wl,wh),(al,ah) in zip(weights,am))+res+speed)**2))
    cl,ch=weights[0];assert cl>F(1,100)
    lo=am[idx][0]-res-sum(wh*ah for (wl,wh),(al,ah) in zip(weights[1:],[v for j,v in enumerate(am) if idx!=j]));return max(F(0),dn(max(F(0),lo/ch-speed)**2))
@cache
def oldboxes(d,t,part,nm):
    p=F(1,2) if nm=='Anew' else F(1,4);rs=db(nm,d);qs=[]
    for typ in ('y','D'):
        a=[fw.interval(rs,t,p,o,part,typ) for o in [4,6,8,10]];qs.append((max(a0 for a0,b0 in a),min(b0 for a0,b0 in a)))
    return qs

def fullgap(d,t,k,bins):
    part=8*k//bins;a=oldboxes(d,t,part,'Anew');b=oldboxes(d,t,part,'Bnew');a=[a[0],(a[1][0],min(a[1][1],cuts(d,t,k,bins,F(1,2),False)))];b=[b[0],(max(b[1][0],cuts(d,t,k,bins,F(1,4),True)),b[1][1])];return gap(a,b)
if __name__=='__main__':
    bins=64
    for t,q in [(F(35),3),(F(72),3)]:
        vals=[fullgap(23,t,k,bins) for k in range(bins*q//8,bins*(q+1)//8)];print(float(t),c.outlo(min(vals)),flush=True)
