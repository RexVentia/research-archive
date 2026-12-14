"""Rational low-rank trace-norm bound for signed sums of spectral trajectory projectors."""
from merge_more import *
from math import factorial
SC=10**12; SD=10**10
@cache
def chars(p,t,nc):
    neg=t<0;t=abs(t);assert t<=F(4)
    mu=moments()[0 if p==F(1,2) else 1];power=F(1);a=b=F(0)
    for j in range(52):
        x=mu[j]*power
        if j%2:b+=x if j%4==1 else -x
        else:a+=x if j%4==0 else -x
        power*=t/(j+1)
    a,b=dn(a,10**20),dn(b if neg else -b,10**20);e=mu[52]*power+2*c.tail(14,t/2,p)+F(2,10**20) if t else F(2,10**20)
    if nc==2:a,b=a*a-b*b,2*a*b;e=e*(2+e)
    return (dn(a,SC),dn(b,SC)),up(e+F(2,SC),SC)

def rational_factor(L):return np.array([[int(round(v.real*SD)) for v in row] for row in L],dtype=object),np.array([[int(round(v.imag*SD)) for v in row] for row in L],dtype=object)

def sqcov(K):
    a,b=rational_factor(K);return a@a.T+b@b.T,b@a.T-a@b.T

def specbound(ts,p,cp,weights):
    n=len(ts);G=[[chars(p,t-s,cp) for t in ts] for s in ts];M=np.array([[complex(*v) for v,e in row] for row in G]);M=(M+M.conj().T)/2
    vals,V=np.linalg.eigh(M);V=V*np.sqrt(np.maximum(vals,1e-7));Mrt=(V@np.linalg.inv(np.diag(np.sqrt(np.maximum(vals,1e-7))))@V.conj().T);Mrt=(Mrt+Mrt.conj().T)/2
    # D=Cplus−Cminus proposal from the spectral decomposition of sqrt(G) D sqrt(G).
    d=np.array(weights,dtype=float);V2,U=np.linalg.eigh((Mrt*d)@Mrt);R=np.linalg.solve(Mrt,U)
    ar,ai=sqcov(R[:,V2>0]*np.sqrt(V2[V2>0]));br,bi=sqcov(R[:,V2<0]*np.sqrt(-V2[V2<0]));den=SD**2
    err=max(sum(abs(ar[i,j]-br[i,j]-(weights[i]*den if j==i else 0))+abs(ai[i,j]-bi[i,j]) for j in range(n)) for i in range(n))/F(den)
    # True Gram G determines each proposed PSD piece's exact trace, here bounded from above.
    def tr(Ci,Di):
        z=F(0)
        for i in range(n):
            for j in range(n):
                (a,b),r=G[i][j];z+=Ci[i,j]*a+Di[i,j]*b+(abs(Ci[i,j])+abs(Di[i,j]))*r
        return z/F(den)
    return up(tr(ar,ai)+n*err),up(tr(br,bi)+n*err)
@cache
def errors(p,cp,k,bins,sh):
    ws,old=wm(int(p*4),k,bins,sh,cp);ts=[F(2*k+1,4*bins)]+[F(j-sh,2) for j in range(-3,5)];x,y=specbound(ts,p,cp,[F(1)]+[-a for a in ws]);return ws,min(x,old),min(y,old)

if __name__=='__main__':
 for cp in [1,2]:
    w,old=wm(2,31,64,0,cp);_,u,v=errors(F(1,2),cp,31,64,0);print(cp,float(old),float(u),float(v),flush=True)
